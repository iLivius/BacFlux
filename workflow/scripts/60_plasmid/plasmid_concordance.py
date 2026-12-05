#!/usr/bin/env python3
"""Join Platon and geNomad plasmid calls into one confidence-tiered table.

This script implements the Platon/geNomad plasmid concordance: the per-contig
table BacFlux builds only when geNomad was opted in as the phage caller.

BacFlux v2 calls plasmids with TWO independent tools and reports where they
agree, instead of trusting either one alone:

- Platon (rule plasmid_search) classifies every assembly contig as plasmid or
  chromosome from replicon-distribution scores (RDS). BacFlux also keeps a v1
  "supplementary" check: for each Platon-plasmid contig it greps the general
  contamination-screen BLAST hits for the word "plasmid" in the subject title.
  That check is a weak, non-authoritative signal (both it and Platon can be
  fooled by the same mobile element on a chromosomal contig), so it rides along
  as one visible column, never as the decision.
- geNomad (rule genomad_end_to_end) classifies contigs with a completely
  different, gene-content/marker-based method, so its errors are less likely to
  share Platon's specific confound. Genuine Platon/geNomad agreement is stronger
  evidence than Platon agreeing with a re-purposed screening BLAST.

This script reads both tools' outputs for ONE sample and writes a per-contig
concordance TSV. Confidence is driven by Platon/geNomad AGREEMENT:

    both tools call plasmid              -> both                high
    only Platon calls plasmid            -> platon_only         medium
    only geNomad calls plasmid           -> genomad_only        medium
    Platon says chromosome and geNomad   -> conflict            low
      says plasmid: a real clash, kept and flagged
    Platon crashed, so there is no       -> platon_unavailable  low
      second opinion to agree or disagree with

Disagreements are FLAGGED, never discarded. The file itself is the audit trail
(the agreement / confidence / platon_blast_hit columns are the per-contig
reason), matching BacFlux's existing contig_taxonomy_decisions.tsv convention.

Inputs (all produced upstream on the SAME contigs_final.fasta, so contig IDs
match directly — the front-end trims FASTA headers to their first token):
- Platon per-plasmid table  <prefix>.tsv                -> plasmid-called contigs + RDS
- Platon chromosome FASTA    <prefix>.chromosome.fasta   -> chromosome-called contig IDs
                                                            (read so only for 1 kb to
                                                            500 kb; see
                                                            PLATON_MAX_CONTIG_LENGTH)
- verified_plasmids.txt      (the kept v1 BLAST-text check)
- geNomad plasmid summary    <prefix>_plasmid_summary.tsv -> geNomad-called contigs + score/fdr
- the assembly itself        contigs_final.fasta          -> contig lengths

Output: {sample}_plasmid_concordance.tsv, one row per plasmid CANDIDATE contig
(the union of the two tools' plasmid calls); every column is described on
OUTPUT_COLUMNS below. It is written into 06.plasmids/{sample}/ and is the
terminal plasmid deliverable whenever geNomad was opted in as the phage caller.
With geNomad off, rule plasmid_concordance is never defined, this script never
runs, and Platon's verified_plasmids.txt stays the deliverable instead.

A standalone CLI (argparse), stdlib only — which is how rule
plasmid_concordance (shared/60_plasmid.smk) can borrow Platon's own conda env
to run it and add no dependency. Exercised by
workflow/scripts/60_plasmid/test_plasmid_concordance.py with no tool or database
installed.
"""

import argparse
import csv
import os
import sys


# ── The report's columns, and what each one comes from ──────────────────────

# The columns of the deliverable TSV, in the exact order they are written. Kept
# as one list so the header and every row use the same field names and order.
# The platon_* columns come from Platon's own three files (.tsv,
# .chromosome.fasta, verified_plasmids.txt), the genomad_* columns from
# geNomad's plasmid summary, and the last two are worked out here by classify().
# Every value is written as a string, "NA" included: this table is meant to be
# read and sorted, not computed on.
OUTPUT_COLUMNS = [
    "sample",
    "contig",
    "platon_call",       # plasmid | chromosome | not_called | not_assessed
    "platon_rds",        # Platon replicon-distribution score, or NA
    "platon_blast_hit",  # hit | no_hit | NA  (the kept v1 check — supplementary)
    "genomad_call",      # plasmid | absent
    "genomad_score",     # geNomad plasmid_score, or NA
    "genomad_fdr",       # geNomad fdr, often NA (see parse_genomad_plasmids)
    # both | platon_only | genomad_only | conflict | platon_unavailable |
    # undetermined — assigned by classify() from the two calls above.
    "agreement",
    "confidence",        # high | medium | low
]


# ── The fixed sentences this script matches in verified_plasmids.txt ────────

# Two of the sentences rule plasmid_search (shared/60_plasmid.smk) writes into
# verified_plasmids.txt, one line per Platon-plasmid contig. Matching on these
# exact trailing phrases is how the per-contig BLAST-text state is recovered,
# and keeping them as named constants means the parser here and the rule that
# writes them can be checked against each other at a glance.
VERIFIED_SUFFIX_HIT = " is a plasmid."
VERIFIED_SUFFIX_NO_HIT = " was not verified by BLAST search."

# The third sentence: what plasmid_search writes when Platon itself exited
# non-zero — "{sample}: Platon exited with status {rc}; see the log." That line
# is the ONLY reliable signal that Platon crashed.
#
# What is deliberately NOT treated as a failure: a Platon directory without
# result files. A completed, exit-0 Platon run writes only its log when no contig
# is 1,000 to 499,999 bp long, the only lengths it classifies — which is the
# NORMAL case for a closed genome without small plasmids (rule plasmid_search
# still writes verified_plasmids.txt). Reading "no result files" as "Platon
# failed" would therefore mislabel exactly the assemblies we most want to be
# right about.
PLATON_CRASH_MARKER = "Platon exited with status"


# ── Platon's size filter ─────────────────────────────────────────────────────

# Platon skips every contig this long or longer, and every contig shorter than
# 1,000 bp (platon/constants.py: MAX_CONTIG_LENGTH = 500000, MIN_CONTIG_LENGTH =
# 1000; platon.py skips a contig when length >= MAX_CONTIG_LENGTH or length <
# MIN_CONTIG_LENGTH), and never classifies it. When at least one contig
# of the genome passes the filter, Platon still writes the skipped long contigs
# into <prefix>.chromosome.fasta, because that file holds every input contig it
# did not call plasmid. So for a contig over 500 kb, being in that FASTA is not
# a chromosome call: a 1.1 Mb megaplasmid of a genome that also carries a small
# plasmid sits there. build_rows() therefore reports such a contig as
# not_called, and a geNomad plasmid call on it as genomad_only, not as a
# conflict with a Platon call that was never made. The same reading is used by
# platon_replicons.py in the mobilome module. A contig under 1,000 bp lands in
# that FASTA the same way and is read the same way.
PLATON_MIN_CONTIG_LENGTH = 1000
PLATON_MAX_CONTIG_LENGTH = 500000


# ── Small shared readers: FASTA IDs, TSV tables, column lookup ──────────────


def first_token(header_line):
    """Return the contig ID from a FASTA header line.

    A FASTA header like ">contig_1 length=1234" refers to the contig as
    "contig_1" everywhere else in the pipeline. Splitting on whitespace and
    taking the first token gives the same ID Platon and geNomad use, so all
    three sources join on identical strings.
    """
    without_marker = header_line.lstrip(">").strip()
    if not without_marker:
        return ""
    return without_marker.split()[0]


def _read_table(path):
    """Read a tab-separated file into (header_list, list_of_row_lists).

    Returns ([], []) for a missing or empty file so an isolate with no plasmids
    (Platon or geNomad writing only a header, or nothing) degrades gracefully
    instead of crashing. Any real content is parsed with the csv module so
    embedded quoting is handled the same way every tool writes it.
    """
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return [], []
    with open(path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        rows = [row for row in reader if row]
    if not rows:
        return [], []
    header = [cell.strip() for cell in rows[0]]
    data_rows = rows[1:]
    return header, data_rows


def _column_index(header, name, source):
    """Find one required column by name, or fail with a clear message.

    Matching by NAME (not by fixed position) keeps the parsers robust if a tool
    reorders or adds columns between versions. A missing required column means
    the upstream output format changed and the join can no longer be trusted, so
    we stop loudly rather than silently produce wrong tiers.
    """
    if name not in header:
        raise ValueError(
            f"Expected column '{name}' not found in {source} header: {header}"
        )
    return header.index(name)


# ── Platon's side: plasmid calls, chromosome calls, and crashes ─────────────


def parse_platon_tsv(path):
    """Read Platon's per-plasmid table into {contig_id: rds}.

    Platon writes one row PER PLASMID-CALLED contig (chromosome contigs are not
    listed here — they go to the .chromosome.fasta instead). We keep each
    plasmid contig's ID and its RDS (replicon-distribution score) for the report.
    The RDS is kept as its raw string; it is shown for review, not thresholded
    here.

    Input:  <prefix>.tsv from rule plasmid_search.
    Output: dict mapping plasmid contig ID -> RDS string. Empty when Platon found
            no plasmids.
    """
    header, data_rows = _read_table(path)
    if not header:
        return {}
    id_index = _column_index(header, "ID", "Platon .tsv")
    rds_index = _column_index(header, "RDS", "Platon .tsv")

    platon_plasmids = {}
    for row in data_rows:
        # Guard against a short/ragged row rather than indexing past its end.
        # Log it, don't drop it silently: a malformed row that skips a real
        # plasmid contig would change that contig's concordance tier invisibly.
        if len(row) <= max(id_index, rds_index):
            sys.stderr.write(f"[plasmid_concordance] WARNING: skipping ragged Platon .tsv row: {row!r}\n")
            continue
        contig_id = row[id_index].strip()
        rds_value = row[rds_index].strip()
        if not contig_id:
            continue
        platon_plasmids[contig_id] = rds_value if rds_value else "NA"
    return platon_plasmids


def parse_fasta_ids(path):
    """Read a FASTA file and return the set of contig IDs in it.

    Used on Platon's <prefix>.chromosome.fasta to learn which contigs Platon
    actively called CHROMOSOME. That set lets the concordance distinguish a real
    Platon/geNomad clash (Platon chromosome vs geNomad plasmid -> "conflict")
    from a contig Platon simply never scored as a plasmid ("not_called").
    The file also holds the contigs Platon skipped for their size (500 kb or
    more, or under 1,000 bp), so build_rows() checks each contig's length
    against both limits before reading it as a call.

    Input:  a FASTA path (may be empty).
    Output: set of contig IDs (first header token each).
    """
    chromosome_ids = set()
    if not path or not os.path.exists(path):
        return chromosome_ids
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                contig_id = first_token(line)
                if contig_id:
                    chromosome_ids.add(contig_id)
    return chromosome_ids


def platon_run_failed(verified_plasmids_path):
    """Did Platon actually CRASH for this sample? -> True/False.

    Input:  verified_plasmids.txt, written by rule plasmid_search and already an
            input to this script.
    Does:   look for the one line that rule writes when Platon exits non-zero.
    Output: True only for a real crash. A Platon directory without result files
            is NOT a crash — see the reason recorded on PLATON_CRASH_MARKER.
    """
    if not verified_plasmids_path or not os.path.exists(verified_plasmids_path):
        return False
    with open(verified_plasmids_path, "r", encoding="utf-8") as handle:
        for line in handle:
            if PLATON_CRASH_MARKER in line:
                return True
    return False


def parse_verified_plasmids(path):
    """Read the kept v1 BLAST-text check into {contig_id: "hit"|"no_hit"}.

    verified_plasmids.txt is written by rule plasmid_search with one line per
    Platon-plasmid contig:
        "{sample}: {contig} is a plasmid."                    -> hit
        "{sample}: {contig} was not verified by BLAST search." -> no_hit
    plus a single "Platon found no plasmid ..." line when there were none, which
    carries no per-contig state and is skipped.

    Sample names cannot contain ':' (rejected by BacFlux's BAD_CHARS), so the
    text before the first ": " is always the sample prefix and never part of the
    contig ID. Contig IDs are single tokens (no spaces), so stripping the fixed
    trailing phrase leaves exactly the ID.

    Input:  verified_plasmids.txt.
    Output: dict mapping contig ID -> "hit" | "no_hit". Only Platon-plasmid
            contigs appear (the check is never run for other contigs).
    """
    blast_states = {}
    if not path or not os.path.exists(path):
        return blast_states
    with open(path, "r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or ": " not in line:
                continue
            # Everything after the first ": " is "{contig} <fixed phrase>".
            after_sample = line.split(": ", 1)[1]
            if after_sample.endswith(VERIFIED_SUFFIX_HIT):
                contig_id = after_sample[: -len(VERIFIED_SUFFIX_HIT)].strip()
                state = "hit"
            elif after_sample.endswith(VERIFIED_SUFFIX_NO_HIT):
                contig_id = after_sample[: -len(VERIFIED_SUFFIX_NO_HIT)].strip()
                state = "no_hit"
            else:
                # The Platon-crash line lands here: it has the ": " but neither
                # phrase. (The "Platon found no plasmid ..." line carries no ": "
                # at all and was already skipped above.) Neither says anything
                # about an individual contig.
                continue
            if contig_id:
                blast_states[contig_id] = state
    return blast_states


def read_contig_lengths(path):
    """Read the assembly FASTA into {contig_id: length in bp}.

    Input:  contigs_final.fasta, the file Platon ran on (rule plasmid_search).
    Output: dict mapping contig ID (first header token, as Platon reports it)
            to its length. Empty for a missing file.
    Needed because Platon's own files do not say how long a skipped contig
    was, and that length decides whether a chromosome-FASTA entry is a call
    (same reader as in platon_replicons.py).
    """
    lengths = {}
    if not path or not os.path.exists(path):
        return lengths
    current = None
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                current = first_token(line)
                lengths[current] = 0
            elif current is not None:
                lengths[current] += len(line.strip())
    return lengths


def platon_could_classify(contig, contig_lengths):
    """Did Platon look at this contig at all? -> True/False.

    False only when the contig's length is known and outside Platon's size
    filter: 500 kb or more, or under 1,000 bp (see PLATON_MAX_CONTIG_LENGTH).
    With no length known, the answer is True, so the chromosome FASTA is read as
    a call.
    """
    length = (contig_lengths or {}).get(contig)
    return length is None or PLATON_MIN_CONTIG_LENGTH <= length < PLATON_MAX_CONTIG_LENGTH


# ── geNomad's side: the contigs it calls plasmids ───────────────────────────


def parse_genomad_plasmids(path):
    """Read geNomad's plasmid summary into {seq_name: (plasmid_score, fdr)}.

    geNomad lists one row per contig it calls a plasmid. Plasmid seq_names are
    whole-contig IDs (geNomad appends a "|provirus_..." suffix only to VIRUS
    fragments, never to plasmids), so seq_name joins directly to the Platon IDs.

    The fdr column is only populated when geNomad ran with score calibration; by
    default it is "NA" (or the column may be absent entirely). We therefore treat
    fdr as OPTIONAL and never filter on it — it is informational only.

    Input:  <prefix>_plasmid_summary.tsv from rule genomad_end_to_end.
    Output: dict mapping plasmid contig ID -> (plasmid_score, fdr) as strings.
            Empty when geNomad found no plasmids.
    """
    header, data_rows = _read_table(path)
    if not header:
        return {}
    seq_index = _column_index(header, "seq_name", "geNomad plasmid summary")
    score_index = _column_index(header, "plasmid_score", "geNomad plasmid summary")
    # fdr is optional (see docstring): use it only if geNomad emitted the column.
    fdr_index = header.index("fdr") if "fdr" in header else None

    genomad_plasmids = {}
    for row in data_rows:
        if len(row) <= max(seq_index, score_index):
            sys.stderr.write(f"[plasmid_concordance] WARNING: skipping ragged geNomad summary row: {row!r}\n")
            continue
        seq_name = row[seq_index].strip()
        if not seq_name:
            continue
        score_value = row[score_index].strip() or "NA"
        if fdr_index is not None and len(row) > fdr_index:
            fdr_value = row[fdr_index].strip() or "NA"
        else:
            fdr_value = "NA"
        genomad_plasmids[seq_name] = (score_value, fdr_value)
    return genomad_plasmids


# ── Agreement becomes confidence: the concordance rules ─────────────────────

# Pure rules, and the whole point of this script. Two callers that fail in
# different ways agreeing is much better evidence than either one alone:
#   - both call plasmid                     -> strongest evidence     (high)
#   - one calls plasmid, the other silent   -> single-tool evidence   (medium)
#   - Platon chromosome vs geNomad plasmid  -> a real clash, kept     (low)
#
# LIMITATION (still open) — the comparison is not symmetric yet:
# the geNomad input here is only its plasmid_summary (POSITIVE plasmid calls),
# so genomad_call="absent" conflates "geNomad actively called it chromosome or
# virus" with "geNomad never scored it". The FORWARD conflict (Platon chromosome
# vs geNomad plasmid) IS flagged low; the REVERSE clash (Platon plasmid vs
# geNomad-NOT-plasmid) is currently reported "platon_only"/medium, not
# "conflict"/low. Reading geNomad's per-contig aggregated_classification.tsv
# would make this symmetric. Nothing is discarded either way; only the tier label
# of that reverse case is conservative.
def classify(platon_call, genomad_call):
    """Turn a (Platon, geNomad) call pair into (agreement, confidence).

    Input:  platon_call in {plasmid, chromosome, not_called, not_assessed},
            genomad_call in {plasmid, absent}.
    Output: (agreement, confidence) strings for the report row.
    """
    # Platon crashed: there is no second opinion to agree or disagree with. Saying
    # "genomad_only / medium" here would claim a two-tool comparison that never
    # happened, so the failure is named instead.
    if platon_call == "not_assessed":
        return "platon_unavailable", "low"

    if platon_call == "plasmid" and genomad_call == "plasmid":
        return "both", "high"
    if platon_call == "plasmid" and genomad_call == "absent":
        return "platon_only", "medium"
    if platon_call == "not_called" and genomad_call == "plasmid":
        return "genomad_only", "medium"
    if platon_call == "chromosome" and genomad_call == "plasmid":
        return "conflict", "low"
    # The row set is the union of the two tools' plasmid calls, so no other
    # combination should reach here. Return an explicit sentinel rather than
    # crash, so an unexpected pairing is visible in the table, not fatal.
    return "undetermined", "low"


# ── One row per plasmid candidate contig, then write the table ──────────────


def build_rows(sample, platon_plasmids, chromosome_ids, blast_states, genomad_plasmids,
               platon_assessed=True, contig_lengths=None):
    """Assemble one output row per plasmid CANDIDATE contig.

    The candidate set is the UNION of Platon-plasmid and geNomad-plasmid contigs.
    Contigs both tools agree are chromosome are intentionally left out — they are
    not plasmid candidates, matching v1's verified_plasmids.txt scope.

    Input:  the four parsed structures plus the sample name, and
            platon_assessed=False when Platon crashed for this sample (from
            platon_run_failed), which turns every Platon call into not_assessed,
            and contig_lengths ({contig: bp}, from read_contig_lengths), which
            tells a Platon chromosome call apart from a contig Platon skipped for
            its size. Without lengths the chromosome FASTA is taken at its
            word.
    Output: a list of dicts keyed by OUTPUT_COLUMNS, sorted by contig ID so the
            table is deterministic across runs.
    """
    plasmid_candidate_ids = set(platon_plasmids) | set(genomad_plasmids)

    rows = []
    for contig in sorted(plasmid_candidate_ids):
        # ── Platon side: plasmid, chromosome, or simply never called ────────
        if not platon_assessed:
            # Platon crashed for this sample, so it has no opinion on any contig.
            # Calling this "not_called" would read as "Platon looked and passed
            # over it", which is exactly the false two-tool claim being fixed.
            platon_call = "not_assessed"
            platon_rds = "NA"
        elif contig in platon_plasmids:
            platon_call = "plasmid"
            platon_rds = platon_plasmids[contig]
        elif contig in chromosome_ids and platon_could_classify(contig, contig_lengths):
            platon_call = "chromosome"
            platon_rds = "NA"
        else:
            # Never scored as a plasmid: either absent from both Platon files, or
            # a contig outside Platon's size filter that Platon skipped and wrote
            # to its chromosome FASTA without classifying it.
            platon_call = "not_called"
            platon_rds = "NA"

        # The kept v1 BLAST-text signal — only ever set for Platon-plasmid contigs.
        platon_blast_hit = blast_states.get(contig, "NA")

        # ── geNomad side: plasmid or absent ─────────────────────────────────
        if contig in genomad_plasmids:
            genomad_call = "plasmid"
            genomad_score, genomad_fdr = genomad_plasmids[contig]
        else:
            genomad_call = "absent"
            genomad_score = "NA"
            genomad_fdr = "NA"

        # ── The concordance tier, from the two independent calls ────────────
        agreement, confidence = classify(platon_call, genomad_call)

        rows.append({
            "sample": sample,
            "contig": contig,
            "platon_call": platon_call,
            "platon_rds": platon_rds,
            "platon_blast_hit": platon_blast_hit,
            "genomad_call": genomad_call,
            "genomad_score": genomad_score,
            "genomad_fdr": genomad_fdr,
            "agreement": agreement,
            "confidence": confidence,
        })
    return rows


def write_rows(path, rows):
    """Write the concordance rows as a tab-separated table with a header.

    Input:  output path + the list of row dicts from build_rows.
    Output: the TSV file consumed by the user / report. Always has the header,
            even when there are zero plasmid candidates (an explicit "no
            candidates" table is more useful than a missing file).
    """
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=OUTPUT_COLUMNS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


# ── Command line, the join, and the join-key sanity check ───────────────────


def main():
    # Arguments are supplied by rule plasmid_concordance in shared/60_plasmid.smk.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True,
                        help="Sample name, written into the first column.")
    parser.add_argument("--platon-tsv", required=True,
                        help="Platon <prefix>.tsv (plasmid-called contigs + RDS).")
    parser.add_argument("--platon-chromosome", required=True,
                        help="Platon <prefix>.chromosome.fasta (chromosome contig IDs).")
    parser.add_argument("--verified-plasmids", required=True,
                        help="verified_plasmids.txt (kept v1 BLAST-text check).")
    parser.add_argument("--genomad-plasmid-summary", required=True,
                        help="geNomad <prefix>_plasmid_summary.tsv (score + fdr).")
    parser.add_argument("--contigs", required=True,
                        help="The assembly Platon ran on (contigs_final.fasta), for "
                             "contig lengths: a contig of 500 kb or more, or under "
                             "1 kb, was skipped by Platon even when it sits in the "
                             "chromosome FASTA.")
    parser.add_argument("--output", required=True,
                        help="Destination concordance TSV.")
    args = parser.parse_args()

    # Load each source into a tidy Python structure.
    platon_plasmids = parse_platon_tsv(args.platon_tsv)
    chromosome_ids = parse_fasta_ids(args.platon_chromosome)
    blast_states = parse_verified_plasmids(args.verified_plasmids)
    platon_assessed = not platon_run_failed(args.verified_plasmids)
    genomad_plasmids = parse_genomad_plasmids(args.genomad_plasmid_summary)
    contig_lengths = read_contig_lengths(args.contigs)

    # Join-key audit — the whole agreement mechanism rests on byte-identical
    # contig IDs across the three sources. If both tools called something but NONE
    # of the IDs overlap, the join has almost certainly broken (a header not
    # trimmed to one token upstream, a geNomad seq_name suffix, a Platon rename),
    # and every genuine "both/high" would silently split into two single-tool
    # rows — a plausible-looking all-medium table. Warn loudly rather than hide it.
    platon_ids = set(platon_plasmids) | set(chromosome_ids)
    genomad_ids = set(genomad_plasmids)
    matched = len(genomad_ids & platon_ids)
    if genomad_ids and platon_ids and matched == 0:
        sys.stderr.write(
            "[plasmid_concordance] WARNING: geNomad called "
            f"{len(genomad_ids)} plasmid(s) and Platon classified {len(platon_ids)} "
            "contig(s), but NONE of their contig IDs match. The two tools' IDs "
            "likely disagree, so the concordance tiers are UNRELIABLE for this "
            "sample. Check that upstream FASTA headers are trimmed to one token.\n"
        )

    # Platon crashed: say so once, loudly. Every row below carries
    # not_assessed / platon_unavailable, and a reader must not take that for
    # "Platon looked and found no plasmids".
    if not platon_assessed:
        sys.stderr.write(
            "[plasmid_concordance] WARNING: Platon exited non-zero for sample "
            f"{args.sample} (see verified_plasmids.txt and the Platon log). This is "
            "a FAILED two-tool comparison, NOT a 'Platon found no plasmids' result: "
            "every row is reported platon_call=not_assessed / "
            "agreement=platon_unavailable / confidence=low, and geNomad's calls "
            "stand alone and unconfirmed.\n"
        )

    # Join the two callers into the confidence-tiered table and write it.
    rows = build_rows(
        args.sample, platon_plasmids, chromosome_ids, blast_states, genomad_plasmids,
        platon_assessed=platon_assessed, contig_lengths=contig_lengths,
    )
    write_rows(args.output, rows)

    # A short, honest summary for the log (never used for filtering). The match
    # count surfaces the join-key health in the run log even when it is non-zero.
    both = sum(1 for row in rows if row["agreement"] == "both")
    conflicts = sum(1 for row in rows if row["agreement"] == "conflict")
    print(
        f"Sample {args.sample}: {len(rows)} plasmid candidate contig(s)"
        f"{'' if platon_assessed else ' [PLATON FAILED - single-tool evidence only]'}; "
        f"{both} high-confidence (both tools), {conflicts} flagged conflict(s); "
        f"{matched} geNomad-plasmid ID(s) matched a Platon contig ID."
    )


if __name__ == "__main__":
    main()
