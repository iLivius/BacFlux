#!/usr/bin/env python3
"""Keep the assembly contigs that belong to the isolate, drop the rest, and record
a reason for every contig either way.

Runs as rule select_contigs (shared/10_decontam.smk), the last step of the
contamination screen. Two legs feed that screen — this sample's own reads mapped
back to its own draft (per-contig depth) and megablast against NCBI nt (per-contig
taxonomy) — and BlobTools joins them into one table. Only the taxonomy half
matters here: the genus is blobtools' bestsum call, i.e. the taxon with the
highest summed BLAST bitscore. Depth sits in the same table and this script never
looks at it. The step runs BEFORE annotation because a contaminant contig left in
inflates CheckM's contamination estimate, pulls GTDB-Tk off the right lineage, and
pollutes every gene, AMR and plasmid call after it.

What it reads
-------------
  --bestscore  BLOB_TABLE, written by rule blob_table — one row per contig with
               its best-scoring taxon at every rank. The genus is column 22.
  --contigs    DRAFT_CONTIGS, the same contigs BlobTools judged. Their lengths
               are what auto mode adds up per genus (see below).
  the policy   eight flags carrying parameters.decontamination from
               config/config.yaml, resolved once by _decontam_settings() in
               shared/00_common.smk so a whole batch follows one policy: mode
               (auto | include | exclude | off), auto_vote (bp | contigs),
               discard_no_hit, and the five genus-list and override paths.

What it writes
--------------
  --output-fasta  DECONTAM_CONTIGS — the kept sequences, wrapped at 80 columns.
                  Which rule consumes them depends on the mode; the per-mode
                  table in shared/10_decontam.smk's header says which.
  --output-list   the kept contig IDs, one per line. No other rule reads it.
  --composition   COMPOSITION — each genus's share of the assembly, for people to
                  read; see write_composition.
  --kept-genus    KEPT_GENUS — one line naming the genus that holds most of the
                  KEPT contigs, measured the same way as the auto vote, or an
                  empty file when no kept contig has a genus. Rule annotation in
                  shared/40_annotation.smk gives it to Bakta as the organism
                  name. Optional: the long-read final screen does not ask for it.
  --decisions     CONTIG_DECISIONS — the audit trail the project convention asks
                  for, four columns:
                    contig          first whitespace token of the contig name
                                    source: column 1 of the BlobTools table
                    assigned_genus  the genus BlobTools settled on, or the
                                    literal "no-hit"
                                    source: column 22 of the BlobTools table
                    action          keep | remove
                                    source: decide()
                    reason          one token saying why — decide() carries the
                                    full vocabulary
                                    source: decide()
  --check-only    set only by rule screen_final_contigs, the hybrid second screen,
                  which is a check. The mode stays the one given with --mode even
                  when a sample's override row names another, and a policy that
                  would remove every contig ends normally instead of stopping the
                  run. The FASTA and list it writes are read by nothing.

When it stops the run
---------------------
Two problems found after the audit table and the composition report are written
stop the run, with a message that begins with [BacFlux] and names the sample:
  * no contig is kept, in a normal screen (with --check-only this is reported
    and the script ends normally);
  * none of the BlobTools contigs is in the FASTA, so the two inputs do not
    describe the same assembly (with --check-only too).
Snakemake deletes every output of a failed job, so before it stops, the script
copies the audit table and the composition report into its log
(copy_audit_to_log()), and the message names that log (job_log_name()).

One problem found earlier, while the contigs are being judged, stops the run
too, with a [BacFlux] message that names the sample and says where to give a
genus (include_without_genus_message()): mode include with no genus to keep for
this sample. Nothing is copied into the log then: the fault is a setting, and
the audit table is not finished.

How auto mode picks the genus
-----------------------------
Auto mode keeps one genus, plus its aliases (GENUS_EQUIVALENCE_ALIASES), and
removes the rest. Which genus is set by parameters.decontamination.auto_vote:

  bp       (the default) the genus whose contigs add up to the most base pairs.
  contigs  the genus with the most contigs.

On a clean isolate the two give the same answer. They differ when one genus
sits in a few long contigs and another in many short ones. That is the normal
shape of a long-read assembly: a chromosome and a few plasmids, where plasmids
that BLAST assigns to a different genus would outnumber the chromosome in a
contig count. Counting base pairs keeps the genus that holds most of the
assembly.

Contigs BLAST could not place ("no-hit") never vote, whatever discard_no_hit
says: they name no organism, so they can never be the genus auto mode keeps.
When together they outweigh the kept genus, warn_if_unplaced_outweigh_kept_genus()
says so in the log, because they may then be most of the organism.

BLAST can also spread ONE organism across several related genus names when the
isolate is thinly represented in nt, and either vote then keeps only part of it.
The aliases fold the commonest of these splits back into one target, and the two
warnings in warn_if_selection_looks_wrong() flag the rest for a human to check.

In HYBRID mode a dropped contig can take its ONT reads with it and disappear from
the assembly, not merely from the taxonomy table. The worked case and the fixes
are in the decontamination block of config/config.yaml.

Standard library only. Rule select_contigs runs it in workflow/envs/python.yaml,
a pinned Python with nothing else in it.
"""

import argparse
import csv
import os
import sys
from collections import Counter, OrderedDict


# The four values parameters.decontamination.mode accepts:
#   auto     keep the genus that wins the vote set by auto_vote (below)
#   include  keep only the genera the user listed
#   exclude  drop only the genera the user listed
#   off      keep everything (the audit files are still written)
VALID_MODES = {"auto", "include", "exclude", "off"}

# The two values parameters.decontamination.auto_vote accepts: what auto mode
# counts per genus before keeping the genus with the largest number.
#   bp       the total length of the genus's contigs, in base pairs (default)
#   contigs  the number of contigs assigned to the genus
VALID_AUTO_VOTES = {"bp", "contigs"}

# Booleans reach this script as text — a YAML value Snakemake stringified, a TSV
# cell, or a word on the command line. The accepted spellings are listed here
# rather than guessed at; parse_bool() says what happens to anything else.
FALSE_VALUES = {"false", "0", "no", "off"}
TRUE_VALUES = {"true", "1", "yes", "on"}

# The header line of the audit table (--decisions); its four columns are
# described in the opening text of this file. Written once here because main()
# needs it twice: for the table, and for the copy that copy_audit_to_log()
# prints when the script stops the run.
DECISIONS_HEADER = "contig\tassigned_genus\taction\treason\n"

# Genus names that BLAST and BlobTools routinely split ONE organism across,
# treated here as a single target so a genuine isolate contig is not thrown out
# as a contaminant.
#
# Peribacillus and Priestia are 2020 splits of Bacillus sensu lato, so hits for a
# single genome can come back under any of the three names, and which name a
# given contig gets can change between two assemblies of the same reads. Without
# these aliases, whichever part of the genome lost the vote would be removed as
# contamination — possibly the chromosome.
#
# Pseudoarthrobacter (with the 'o') is deliberately absent: it is not a validly
# published name. LPSN lists only Pseudarthrobacter (Busse 2016) — the extra 'o'
# is what you get from concatenating pseudo- and arthrobacter without the Latin
# elision. It was removed on purpose and should not be added back.
#
# This is a safeguard against false removal, not taxonomic reconciliation.
GENUS_EQUIVALENCE_ALIASES = {
    "paenibacillus": ("bacillus",),
    "peribacillus": ("bacillus",),
    "priestia": ("bacillus",),
    "pseudarthrobacter": ("arthrobacter",),
    "paenarthrobacter": ("arthrobacter",),
    "paraburkholderia": ("burkholderia",),
}

# The same idea, blunter: strip a leading prefix to reach the parent genus.
# Bradyrhizobium/Mesorhizobium/Neorhizobium/Sinorhizobium collapse to rhizobium,
# Aeribacillus/Caldibacillus/Geobacillus to bacillus. Carried over from the
# empirical regex the original BacFlux selector used, and kept because it covers
# splits the curated table above has no entry for.
GENUS_EQUIVALENCE_PREFIXES = (
    "brady",
    "meso",
    "neo",
    "sino",
    "aeri",
    "caldi",
    "geo",
)


# ── Normalise genus names and fold known genus splits into one ───────────────

def normalize(value):
    """Return value as a stripped string; None and empty TSV cells become ""."""
    return str(value or "").strip()


def normalize_genus(value):
    """Lower-case a genus name so "Pseudomonas" as BlobTools writes it and
    "pseudomonas" as someone typed it into the config compare equal."""
    return normalize(value).lower()


def genus_aliases(value):
    """Return every name a genus is allowed to match.

    Always the genus itself, lower-cased, plus whatever the curated table maps it
    to, plus the parent left after stripping a known prefix:

    - Peribacillus -> peribacillus, bacillus
    - Paraburkholderia -> paraburkholderia, burkholderia
    - Bradyrhizobium -> bradyrhizobium, rhizobium

    A prefix is stripped only when four or more characters survive it, so a short
    name is never cut down to a stub that would match half the database.

    Used by auto and include matching only. Exclude stays exact, because a
    too-broad alias there removes contigs rather than rescuing them.
    """
    genus = normalize_genus(value)
    aliases = {genus} if genus else set()
    aliases.update(GENUS_EQUIVALENCE_ALIASES.get(genus, ()))
    for prefix in GENUS_EQUIVALENCE_PREFIXES:
        if genus.startswith(prefix) and len(genus) > len(prefix) + 3:
            aliases.add(genus[len(prefix):])
    return aliases


def genus_matches(genus, targets):
    """Return True when a genus matches any target directly or by alias."""
    genus_keys = genus_aliases(genus)
    return any(genus_keys & genus_aliases(target) for target in targets)


# ── Read the keep/drop policy from config, genus files and overrides ─────────

def parse_bool(value, default=False):
    """Parse a config-style boolean: true/false, yes/no, on/off, 1/0.

    An empty value falls back to default. Anything unrecognised raises, because
    a misspelling would otherwise become False and silently flip whether
    unclassified contigs are discarded.
    """
    text = normalize(value).lower()
    if not text:
        return default
    if text in TRUE_VALUES:
        return True
    if text in FALSE_VALUES:
        return False
    raise ValueError(f"Cannot parse boolean value '{value}'.")


def split_genera(value):
    """Split one genus list into individual genus names.

    The same string may arrive in any shape the config and the override tables
    allow — a single genus, "GenusA;GenusB", "GenusA,GenusB", or a tab-separated
    TSV cell — so every separator is turned into a tab first, then empty items
    are dropped.
    """
    text = normalize(value)
    if not text:
        return []
    for separator in [",", ";"]:
        text = text.replace(separator, "\t")
    return [item.strip() for item in text.split("\t") if item.strip()]


def read_lines_file(path):
    """Read the one-genus-per-line file behind --exclude-genera-file.

    Blank lines and lines starting with # are skipped so the file can be
    commented; a line may still hold several genera in any of split_genera's
    shapes. An empty path means the option was not configured, and returns [].
    """
    if not path:
        return []
    genera = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            genera.extend(split_genera(line))
    return genera


def read_overrides(path):
    """Read per-sample settings from the --sample-overrides TSV, keyed by sample.

    Optional. Columns sample and mode are required; include_genera,
    exclude_genera and discard_no_hit may follow. A row replaces the global
    setting for that one sample and leaves every other sample alone — the usual
    case is one run-wide policy plus one awkward isolate.

    The trap: an EMPTY include/exclude cell means "keep the global list", NOT
    "match nothing". A row must therefore still carry the full set of tabs even
    where fields are blank, or the columns shift and the wrong value is read.
    """
    if not path:
        return {}
    with open(path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "mode"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"Override file '{path}' must contain at least columns: sample, mode."
            )
        overrides = {}
        for row in reader:
            sample = normalize(row.get("sample"))
            if not sample or sample.startswith("#"):
                continue
            mode = normalize(row.get("mode")).lower()
            if mode and mode not in VALID_MODES:
                raise ValueError(
                    f"Invalid mode '{mode}' for sample '{sample}' in '{path}'."
                )
            # The two genus columns are parsed into lists here, but discard_no_hit
            # stays raw TEXT. Parsing it now would need a default, and the natural
            # False would make a blank cell look like an explicit "false" and
            # quietly override the run-wide setting. Keeping the raw string lets
            # main() tell "not specified" from "specified as false".
            overrides[sample] = {
                "mode": mode,
                "include": split_genera(row.get("include_genera")),
                "exclude": split_genera(row.get("exclude_genera")),
                "discard_no_hit": row.get("discard_no_hit"),
            }
    return overrides


def read_include_by_sample(path, sample):
    """Read this sample's include genera from the --include-genera-by-sample TSV.

    Two columns, sample and genus, and a sample may appear on several rows. The
    compact alternative to a full override table when many samples each need
    their own include list but nothing else differs.
    """
    if not path:
        return []
    with open(path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not {"sample", "genus"}.issubset(reader.fieldnames):
            raise ValueError(
                f"Include file '{path}' must contain columns: sample, genus."
            )
        genera = []
        for row in reader:
            if normalize(row.get("sample")) == sample:
                genera.extend(split_genera(row.get("genus")))
        return genera


# ── Read the BlobTools genus table and the assembly FASTA ────────────────────

def read_bestscore(path):
    """Read the BlobTools table into [(contig, genus), ...] plus a per-genus count.

    Row order is preserved so the decisions file lists contigs in the order
    BlobTools reported them. The counts are what auto mode votes on and what the
    composition report's contig column is built from.

    Raises rather than returning an empty list, and raises HERE rather than
    letting main() fail later on "no contigs were kept" — that message sends the
    reader to the decontamination policy, when the real fault is an unreadable or
    truncated BlobTools table.
    """
    records = []
    counts = Counter()
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 22:
                continue
            contig = fields[0].strip()

            # The genus sits in column 22 of `blobtools view --rank all`, i.e.
            # fields[21] counting from zero — which is also why a row with fewer
            # than 22 fields is skipped above rather than half-read. An empty
            # cell means BLAST placed nothing, and is folded into "no-hit" so the
            # rest of the script has one spelling to test for.
            genus = fields[21].strip() or "no-hit"
            if not contig:
                continue

            records.append((contig, genus))
            counts[genus] += 1
    if not records:
        raise ValueError(f"No contig taxonomy records could be parsed from '{path}'.")
    return records, counts


def read_fasta(path):
    """Read the assembly into {full header: sequence}, in the input record order.

    Order is kept so the filtered FASTA comes out in the same layout as the
    assembly it came from. Sequence lines are accumulated and joined at the end,
    which is what lets this read WRAPPED FASTA directly — v1 FastaFlux
    re-linearised the file into contigs_filt_lin.fasta before calling the
    selector, and that step was dropped in v2 as redundant.
    """
    records = OrderedDict()
    header = None
    seq_chunks = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                # A new header closes the previous record.
                if header is not None:
                    records[header] = "".join(seq_chunks)
                header = line[1:].strip()
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())
    if header is not None:
        # The last record has no following header to close it, so store it here.
        records[header] = "".join(seq_chunks)
    if not records:
        raise ValueError(f"No FASTA records could be parsed from '{path}'.")
    return records


def fasta_key(header):
    """Return the first whitespace token of a FASTA header, which is the contig ID.

    A header can carry description text after the ID — ">contig_1 length=1234" —
    while the BlobTools table names only "contig_1". The first token is what the
    two are joined on, here and everywhere else in BacFlux.
    """
    return header.split()[0]


# ── Decide keep or remove, one contig at a time ──────────────────────────────

def is_no_hit(genus):
    """Return True for a contig BLAST could not place.

    A substring test, not an equality test: read_bestscore() folds an empty genus
    cell into the bare "no-hit", but BlobTools' own label is not guaranteed to be
    exactly that string, and every variant carrying it means the same thing here.
    """
    return "no-hit" in normalize_genus(genus)


def choose_auto_genus(votes):
    """Pick the genus auto mode keeps: the one with the largest vote.

    votes maps each genus to one number: the total length of its contigs in base
    pairs (auto_vote: bp, the default) or its number of contigs (auto_vote:
    contigs). main() builds both from the BlobTools table and the FASTA.

    "no-hit", the label of contigs BLAST could not place, never takes part in the
    vote, whatever discard_no_hit says: an unplaced contig names no organism, so
    it can never be the genus auto mode keeps. Even when unplaced contigs hold
    most of the assembly, the genus with the largest vote among the placed
    contigs wins.

    When two genera have exactly the same vote, the one first in alphabetical
    order wins, so the same input always gives the same answer. With base-pair
    votes an exact tie practically never happens.

    Returns None when there is no genus left to vote for, i.e. when every contig
    is no-hit. Auto mode then keeps nothing (reason auto_no_genus).
    """
    candidates = [
        (genus, vote)
        for genus, vote in votes.items()
        if not is_no_hit(genus)
    ]
    if not candidates:
        return None

    candidates.sort(key=lambda item: (-item[1], normalize_genus(item[0])))
    return candidates[0][0]


def choose_label_genus(kept_votes):
    """Pick the genus the kept assembly is named after, for Bakta.

    kept_votes is built like the auto vote, but only from the contigs that were
    KEPT, so a genus that was filtered out can never name the genome. Contigs
    BLAST could not place ("no-hit") never count. In auto mode the answer is the
    genus that won the vote; in include, exclude and off mode it is the kept
    genus that wins the same count (most kept bp with the default auto_vote: bp).

    Returns None when no kept contig has a genus, for example when every kept
    contig is no-hit. Bakta then runs without an organism name.
    """
    return choose_auto_genus(kept_votes)


class IncludeListIsEmpty(ValueError):
    """Raised by decide() when mode include has no genus to keep.

    A ValueError with a name of its own, so that main() can tell this one stop
    from any other error and end the script with a message that names the
    sample and the settings to fix (include_without_genus_message()), instead
    of Python's error report. Code that calls decide() directly, such as the
    tests, still gets a ValueError, because this is one.
    """


def include_without_genus_message(sample, check_only):
    """Write the message that stops the run when mode include has no genus for a sample.

    How a run gets here. The start-up check in shared/00_common.smk stops an
    include policy that names no genus anywhere. When include_genera is empty
    but an include_genera_by_sample or sample_overrides file is set, that check
    passes, because the files can give genera per sample; a sample the files
    leave without a genus then reaches this script with an empty list.

    The message lists the three places a genus to keep can come from, the same
    three main() reads: the run-wide list, this sample's rows in the
    include_genera_by_sample file, and the include_genera cell of its row in
    the sample_overrides file.

    Input:  the sample name, and whether --check-only was given. With it, this
            is the hybrid second screen, whose mode is always
            parameters.decontamination.long_read_mode, and the message names
            that key. Without it, the mode is parameters.decontamination.mode or
            the mode column of the sample's row in the sample_overrides file,
            and the message says "the decontamination mode for this sample".
    Output: the message, beginning with [BacFlux]; main() ends the script with
            it (exit status 1).
    """
    if check_only:
        which_mode = "parameters.decontamination.long_read_mode is include"
    else:
        which_mode = "the decontamination mode for this sample is include"
    return (
        f"[BacFlux] contamination screen, sample {sample}: {which_mode}, but no genus "
        "to keep is given for this sample. Name at least one genus in "
        "parameters.decontamination.include_genera (used for every sample), in a row "
        f"for {sample} in the parameters.decontamination.include_genera_by_sample file, "
        "or in the include_genera column of its row in the "
        "parameters.decontamination.sample_overrides file."
    )


def decide(contig, genus, mode, include, exclude, discard_no_hit, auto_genus):
    """Return ("keep"|"remove", reason) for one contig.

    reason becomes the fourth column of contig_taxonomy_decisions.tsv and is the
    only record of why a contig went. The full vocabulary, so an audit file can
    be read without opening this function:

      mode_off               mode is off; nothing is filtered
      discarded_no_hit       unplaced by BLAST, and discard_no_hit is true
      auto_genus:<G>         auto mode, this is the winning genus
      auto_genus_alias:<G>   auto mode, an alias of the winning genus
      not_auto_genus:<G>     auto mode, some other genus
      auto_no_genus          auto mode found no genus at all to keep
      included_genus         named in include_genera
      included_genus_alias   an alias of something in include_genera
      not_included_genus     absent from include_genera
      excluded_genus         named in exclude_genera (exact match only)
      not_excluded_genus     survived exclude mode
    """
    genus_key = normalize_genus(genus)
    include_keys = {normalize_genus(item) for item in include}
    exclude_keys = {normalize_genus(item) for item in exclude}

    # Mode off is an explicit bypass: keep everything, including no-hit contigs.
    if mode == "off":
        return "keep", "mode_off"

    # discard_no_hit is applied BEFORE the mode logic, so it removes unclassified
    # contigs in auto, include and exclude alike — the only escape is mode off.
    # An unplaced contig is often short and low-coverage, but it can equally be a
    # small plasmid nt has no near neighbour for, which is why the option exists
    # rather than being hard-coded.
    if is_no_hit(genus) and discard_no_hit:
        return "remove", "discarded_no_hit"

    # Auto mode keeps only the winning genus chosen by choose_auto_genus(), and
    # is the convenience setting for a clean single-organism culture. Aliases are
    # allowed here: a genome split across Bacillus and Peribacillus should come
    # through whole, not half.
    if mode == "auto":
        if auto_genus is None:
            return "remove", "auto_no_genus"
        if genus_key == normalize_genus(auto_genus):
            return "keep", f"auto_genus:{auto_genus}"
        if genus_matches(genus, [auto_genus]):
            return "keep", f"auto_genus_alias:{auto_genus}"
        return "remove", f"not_auto_genus:{auto_genus}"

    # Include mode is strict: the genus list is mandatory and everything outside
    # it goes. Empty here means the user asked for include and gave no genus, so
    # raise rather than delete the whole assembly. main() catches this error
    # (IncludeListIsEmpty) and stops with a message that names the sample.
    if mode == "include":
        if not include_keys:
            raise IncludeListIsEmpty("Mode 'include' requires at least one genus.")
        if genus_key in include_keys:
            return "keep", "included_genus"
        if genus_matches(genus, include):
            return "keep", "included_genus_alias"
        return "remove", "not_included_genus"

    # Exclude mode is the inverse: only the named contaminant genera go, and
    # anything else stays. Matching here is EXACT, with no alias expansion — a
    # broad alias in include mode rescues a contig, but the same alias here would
    # delete contigs the user never named.
    if mode == "exclude":
        if genus_key in exclude_keys:
            return "remove", "excluded_genus"
        return "keep", "not_excluded_genus"
    raise ValueError(f"Unsupported decontamination mode '{mode}'.")


# ── Write the composition report and warn when the call looks wrong ──────────

def write_composition(path, counts, total, bp_by_genus=None, total_bp=0):
    """Write each genus's share of the assembly, for a person to read.

    One line per genus, with two figures:

      bp       the share of the assembly's base pairs in that genus's contigs
      contigs  the share of the contigs assigned to that genus

    e.g. "Bacillus: bp 0.97  contigs 0.90". Both figures cover EVERY contig in
    the BlobTools table, kept or dropped, so the file shows what the policy chose
    from. On a clean isolate one genus is close to 1.00 in both columns. When
    the two columns rank the genera differently, the auto_vote setting decides
    which genus is kept, and the decisions file is worth a look. Lines are sorted
    by bp. No rule reads this file; the genus Bakta is given comes from
    --kept-genus.
    """
    with open(path, "w", encoding="utf-8") as handle:
        if bp_by_genus and total_bp:
            for genus, bp in sorted(bp_by_genus.items(), key=lambda item: (-item[1], item[0])):
                handle.write(
                    f"{genus}: bp {bp / total_bp:.2f}  "
                    f"contigs {counts.get(genus, 0) / total:.2f}\n"
                )
        else:
            # No contig of the BlobTools table was found in the FASTA, so there
            # are no lengths to share out. The contig shares are still written,
            # and main() then stops the run, because the two inputs do not
            # describe the same assembly (with or without --check-only).
            for genus, count in sorted(counts.items(), key=lambda item: (-item[1], item[0])):
                handle.write(f"{genus}: contigs {count / total:.2f}\n")


# A genus must hold at least this share of the assembly's base pairs before it
# counts as a "major" assignment, and at least this many major genera make the
# sample worth a second look. Both are REPORTING thresholds: they change no
# keep/remove decision, they only decide whether a warning is printed.
#
# Two is deliberate. A clean isolate has ONE genus holding essentially all of its
# base pairs, so a second genus above the threshold is already abnormal. The
# warning names two possible causes, and CheckM tells them apart:
#   - one genome scattered across several related genera by BLAST, where the
#     filter then discards part of it: the kept assembly looks incomplete but not
#     contaminated;
#   - a genuine two-organism culture where both genomes are kept: the kept
#     assembly looks complete and heavily contaminated, i.e. two genomes in one.
# Treat these numbers as a starting point, not a calibrated cutoff.
MAJOR_GENUS_BASE_FRACTION = 0.05
CONFUSED_GENUS_COUNT = 2

# Removing more than this share of the assembly is worth announcing. A genuinely
# contaminated culture can legitimately exceed it; so can a filter that has just
# thrown away the target genome. The warning does not distinguish them — it asks
# a human to look.
LARGE_REMOVAL_BASE_FRACTION = 0.20


def warn_if_selection_looks_wrong(bp_by_genus, total_bp, removed_bp,
                                  decisions_name="contig_taxonomy_decisions.tsv",
                                  check_only=False):
    """Print a warning when the genus assignment, or the amount being discarded,
    suggests the keep/remove call should be checked by a human.

    Why this exists. Auto mode assumes one genus dominates and everything else is
    contamination. That assumption breaks when BLAST spreads ONE genome across
    several related genera, which happens when the organism is thinly
    represented in the nucleotide database, so different contigs match different
    relatives. The selector cannot tell that apart from real contamination, and
    without this warning it proceeds silently either way.

    Two warnings, each printed only when its condition holds:
      * CONFUSED_GENUS_COUNT (2) or more genera each hold at least
        MAJOR_GENUS_BASE_FRACTION (5%) of the assembly's base pairs. Contigs
        BLAST could not place ("no-hit") are not counted as a genus here;
      * more than LARGE_REMOVAL_BASE_FRACTION (20%) of the assembly's base
        pairs are being removed.

    Input:  base pairs per genus, the assembly total, and how much is being
            removed (all in bp); the name of the decisions file to point the
            reader at; and whether this run is only a check (--check-only), in
            which case the removal warning says what the policy WOULD discard.
    Output: nothing; prints to stdout, which the Snakemake rule captures into
            logs/select_contigs_{sample}.log.
    """
    if not total_bp:
        return

    # The genera that each hold at least MAJOR_GENUS_BASE_FRACTION of the
    # assembly's base pairs. Contigs BLAST could not place ("no-hit") are left
    # out of this list: no-hit names no organism, so it is not a second genus,
    # and counting it would call an isolate with one genus a possible mixed
    # culture as soon as its unplaced contigs reach that share.
    # Their base pairs still count in total_bp, so each share below is a share
    # of the whole assembly, as the message says. Unplaced contigs are judged
    # elsewhere: when discarded, they count in the removal warning below, and
    # in auto mode warn_if_unplaced_outweigh_kept_genus() says when they
    # outweigh the kept genus.
    major = []
    for genus, bp in bp_by_genus.items():
        if is_no_hit(genus):
            continue
        if bp / total_bp >= MAJOR_GENUS_BASE_FRACTION:
            major.append(genus)
    removed_fraction = removed_bp / total_bp

    if len(major) >= CONFUSED_GENUS_COUNT:
        listed = ", ".join(
            f"{g} {bp_by_genus[g] / total_bp:.0%}"
            for g in sorted(major, key=lambda g: -bp_by_genus[g])
        )
        print(
            f"WARNING: {len(major)} genera each hold at least "
            f"{MAJOR_GENUS_BASE_FRACTION:.0%} of this assembly ({listed}). "
            "Either the sample is a mixed culture, or one genome is being split "
            "across related genera by the BLAST assignment. Check the kept/removed "
            f"split in {decisions_name} before trusting this assembly."
        )

    if removed_fraction > LARGE_REMOVAL_BASE_FRACTION and check_only:
        print(
            f"WARNING: this policy would discard {removed_fraction:.0%} of the "
            f"assembly ({removed_bp:,} of {total_bp:,} bp). Nothing is removed: "
            "this screen is a check. Read the verdicts before acting on them."
        )
    elif removed_fraction > LARGE_REMOVAL_BASE_FRACTION:
        print(
            f"WARNING: decontamination is discarding {removed_fraction:.0%} of the "
            f"assembly ({removed_bp:,} of {total_bp:,} bp). If the kept "
            "assembly then looks incomplete but NOT contaminated, the filter has "
            "most likely removed genome rather than contamination."
        )


def warn_if_unplaced_outweigh_kept_genus(votes, auto_genus, auto_vote,
                                         decisions_name="contig_taxonomy_decisions.tsv",
                                         check_only=False):
    """Print a warning when contigs BLAST could not place hold more of the vote
    than the genus auto mode keeps.

    Why this exists. Unplaced contigs ("no-hit") never win the auto vote
    (choose_auto_genus), so auto mode removes them even when, together, they
    outweigh the genus it keeps. Usually they are short scraps of contamination
    or low-coverage sequence. But a genome with few close relatives in nt can be
    largely unplaced, and auto mode then keeps the small placed part of the
    organism and removes the rest. The warning names that case, so a human can
    check it before trusting the assembly. Purely advisory: no decision depends
    on it.

    Input:  votes, the number per genus the vote used (base pairs or contigs,
            as auto_vote says); auto_genus, the genus the vote kept (None when
            no contig was placed: the run then stops anyway, so nothing is
            printed); auto_vote, for the message; the name of the decisions file
            to point the reader at; and whether this run is only a check
            (--check-only), in which case nothing is actually removed.
    Output: nothing; prints to stdout, which the Snakemake rule captures into
            its log, like the warnings above.
    """
    if not auto_genus:
        return

    # Add up the vote of every unplaced label (is_no_hit accepts variants of
    # "no-hit"), and compare it with the vote of the kept genus, measured the
    # same way. The vote is taken before genus aliases are applied, so the
    # comparison is too.
    unplaced_vote = 0
    for genus, vote in votes.items():
        if is_no_hit(genus):
            unplaced_vote += vote
    kept_vote = votes.get(auto_genus, 0)
    if unplaced_vote <= kept_vote:
        return

    total_vote = sum(votes.values())
    if check_only:
        what_happens = "This check marks them remove"
    else:
        what_happens = "They are removed"
    print(
        f"WARNING: contigs BLAST could not place hold more of this assembly than "
        f"{auto_genus}, the genus auto mode keeps (share by {auto_vote}: no-hit "
        f"{unplaced_vote / total_vote:.2f}, {auto_genus} {kept_vote / total_vote:.2f}). "
        f"{what_happens}, because unplaced contigs never win the vote. If they are "
        "this isolate's genome (one with few close relatives in nt), keep them with "
        "mode: off, or with mode: exclude and discard_no_hit: false. Check "
        f"{decisions_name} before trusting this assembly."
    )


# ── Keep the audit in the log when this script stops the run ─────────────────

def job_log_name(sample, check_only):
    """Name the log, inside the output folder, that holds everything this script prints.

    Both rules that run this script send its output and its errors into a log of
    their own (`> {log} 2>&1` in shared/10_decontam.smk):
      rule select_contigs        logs/select_contigs_<sample>.log
      rule screen_final_contigs  logs/screen_final_contigs_<sample>.log
    Only screen_final_contigs passes --check-only, so that flag tells the two
    apart. If the log: line of either rule changes, change it here too.

    Input:  the sample name and whether --check-only was given.
    Output: the log's path relative to the output folder, e.g.
            "logs/select_contigs_SAMPLE1.log".
    Used by the stop messages in main(). They name the log rather than point
    "above" in it, because the summary BacFlux prints when a run ends repeats
    each [BacFlux] line of a failed job's log on the console, far from the log.
    """
    if check_only:
        rule_name = "screen_final_contigs"
    else:
        rule_name = "select_contigs"
    return f"logs/{rule_name}_{sample}.log"


def copy_audit_to_log(audit_lines, decisions_path, composition_path):
    """Print the audit table and the composition report, just before this script stops the run.

    Why this exists. When the script stops the run on purpose (no contig kept, or
    the two inputs describe different assemblies), the job fails, and Snakemake
    deletes every output of a failed job, the audit table and the composition
    report among them. The reason written for each contig would be lost exactly
    when it is needed. Everything this script prints goes into the rule's log
    (job_log_name()), and Snakemake keeps the log of a failed job, so the copy
    printed here is the one that is left.

    Input:  the lines of the audit table, header first, as main() wrote them to
            --decisions; and the paths of the two files, to name them in the
            copy. The composition report is read back from its file, which main()
            has written by then (write_composition()).
    Output: nothing; prints to stdout. The flush at the end sends the copy to the
            log at once, so that it stands before the stop message, which Python
            writes to stderr.
    """
    decisions_name = os.path.basename(decisions_path)
    composition_name = os.path.basename(composition_path)
    print(
        f"The contamination screen stops this job here, and Snakemake then deletes "
        f"its outputs, {decisions_name} and {composition_name} among them. Their "
        "content follows."
    )
    print(f"--- {decisions_name}: one line per contig")
    print("".join(audit_lines), end="")
    print(f"--- {composition_name}: each genus's share of the assembly")
    with open(composition_path, "r", encoding="utf-8") as handle:
        print(handle.read(), end="")
    print("--- end of the copy")
    sys.stdout.flush()


# ── Apply the policy and write the four output files ─────────────────────────

def main():
    # Every flag is filled in by rule select_contigs in shared/10_decontam.smk
    # from parameters.decontamination.
    #
    # The seven optional flags use nargs="?" with a const value (empty string, or
    # "true" for --discard-no-hit): an unset YAML key reaches the shell as an
    # empty word, and without const argparse would stop the run with "expected one
    # argument" instead of reading it as "not configured". This is why leaving
    # include_genera blank in the config is safe. --discard-no-hit left out, or
    # given empty, means true: the same as leaving discard_no_hit out of the config
    # (_decontam_settings() in shared/00_common.smk), so the script run by hand
    # behaves like the workflow.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bestscore", required=True)
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--mode", choices=sorted(VALID_MODES), default="auto")
    parser.add_argument("--auto-vote", choices=sorted(VALID_AUTO_VOTES), default="bp")
    parser.add_argument("--include-genera", nargs="?", const="", default="")
    parser.add_argument("--include-genera-by-sample", nargs="?", const="", default="")
    parser.add_argument("--exclude-genera", nargs="?", const="", default="")
    parser.add_argument("--exclude-genera-file", nargs="?", const="", default="")
    parser.add_argument("--sample-overrides", nargs="?", const="", default="")
    parser.add_argument("--discard-no-hit", nargs="?", const="true", default="true")
    parser.add_argument("--output-list", required=True)
    parser.add_argument("--output-fasta", required=True)
    parser.add_argument("--composition", required=True)
    parser.add_argument("--kept-genus", nargs="?", const="", default="")
    parser.add_argument("--decisions", required=True)
    # Set by rule screen_final_contigs, the hybrid second screen, which is a CHECK:
    # it writes a verdict per delivered contig and changes nothing. Two things
    # differ from a normal screen. The mode is the one passed with --mode
    # (parameters.decontamination.long_read_mode), even for a sample whose
    # override row names a mode for the first screen; the row's genus lists and
    # discard_no_hit still apply, as they do there. And a policy that would remove
    # every contig does not stop the run: nothing reads this script's FASTA in
    # that rule, so the verdicts are written and the script ends normally.
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()

    # Start from the run-wide policy. Each genus list is the inline config value
    # PLUS whatever the optional file adds, so a long shared exclude list can live
    # in a file while one or two genera stay visible in config.yaml.
    mode = args.mode
    include = split_genera(args.include_genera)
    include.extend(read_include_by_sample(args.include_genera_by_sample, args.sample))
    exclude = split_genera(args.exclude_genera)
    exclude.extend(read_lines_file(args.exclude_genera_file))
    discard_no_hit = parse_bool(args.discard_no_hit, default=True)

    # Then let this sample's override row REPLACE what it names, and only that.
    # A blank cell falls through and the run-wide value stands — which is how one
    # awkward isolate gets its own genus list without disturbing the batch.
    overrides = read_overrides(args.sample_overrides)
    if args.sample in overrides:
        override = overrides[args.sample]
        if not args.check_only:
            mode = override["mode"] or mode
        if override["include"]:
            include = override["include"]
        if override["exclude"]:
            exclude = override["exclude"]
        if override["discard_no_hit"] is not None and normalize(override["discard_no_hit"]):
            discard_no_hit = parse_bool(override["discard_no_hit"], default=discard_no_hit)

    # The two real inputs. They are joined on the contig ID, so a rename anywhere
    # upstream shows up as the missing-contig warning at the end of this function.
    records, counts = read_bestscore(args.bestscore)
    fasta_records = read_fasta(args.contigs)

    # Index the sequences by the short contig ID BlobTools uses, but carry the
    # FULL original header alongside so the filtered assembly keeps the
    # length/coverage metadata the assembler wrote into it.
    fasta_by_id = {fasta_key(header): (header, sequence) for header, sequence in fasta_records.items()}
    total = sum(counts.values())

    # How many base pairs each genus holds, over every contig BlobTools judged.
    # The lengths come from the FASTA already in memory. A contig missing from
    # the FASTA adds nothing here; the warning at the end reports those.
    bp_by_genus = Counter()
    for contig, genus in records:
        if contig in fasta_by_id:
            bp_by_genus[genus] += len(fasta_by_id[contig][1])
    total_bp = sum(bp_by_genus.values())

    # The auto vote, on base pairs or on contig counts as configured. Only auto
    # mode has a vote; the other modes keep or remove by the genus lists.
    # Unplaced contigs ("no-hit") never vote (choose_auto_genus).
    if args.auto_vote == "bp":
        votes = bp_by_genus
    else:
        votes = counts
    auto_genus = choose_auto_genus(votes) if mode == "auto" else None

    # One pass over the BlobTools rows: decide, write the audit line, and collect
    # the survivors. Alongside, count what is leaving (for the warnings) and
    # what is staying (for the genus Bakta is given). Every line of the audit
    # table is also kept in memory (audit_lines), for the copy that
    # copy_audit_to_log() prints if this script has to stop the run.
    kept = []
    seen = set()
    removed_bp = 0
    kept_bp_by_genus = Counter()
    kept_contigs_by_genus = Counter()
    audit_lines = [DECISIONS_HEADER]
    with open(args.decisions, "w", encoding="utf-8") as decisions:
        decisions.write(DECISIONS_HEADER)
        for contig, genus in records:
            # Mode include with no genus to keep stops the run, at the first
            # contig that reaches the include test (decide() raises
            # IncludeListIsEmpty). The message names the sample and where to give
            # a genus. Nothing is copied into the log, unlike the two stops at
            # the end of this function: the audit table is not finished, the
            # composition report is not written yet, and the fault is a setting,
            # not a contig.
            try:
                action, reason = decide(contig, genus, mode, include, exclude,
                                        discard_no_hit, auto_genus)
            except IncludeListIsEmpty:
                sys.exit(include_without_genus_message(args.sample, args.check_only))
            audit_line = f"{contig}\t{genus}\t{action}\t{reason}\n"
            decisions.write(audit_line)
            audit_lines.append(audit_line)

            # A contig with no FASTA record has no sequence to count or keep;
            # the missing-contig warning further down reports those.
            if contig not in fasta_by_id:
                continue
            length = len(fasta_by_id[contig][1])
            if action != "keep":
                removed_bp += length

            # Kept, and not already collected. The `seen` test guards against a
            # BlobTools table that lists the same contig on more than one row:
            # writing it twice would hand Bakta and CheckM a duplicated sequence.
            if action == "keep" and contig not in seen:
                kept.append(contig)
                seen.add(contig)
                kept_bp_by_genus[genus] += length
                kept_contigs_by_genus[genus] += 1

    # The composition report describes the assembly BlobTools saw, kept and
    # dropped contigs alike, which is what makes it useful for judging whether
    # the policy was right. Written here, after the loop, so it exists even when
    # almost nothing survived.
    write_composition(args.composition, counts, total, bp_by_genus, total_bp)

    # Announce a taxonomically confused sample, or an unusually large removal,
    # before the run moves on. Purely advisory: no decision above depends on it.
    warn_if_selection_looks_wrong(bp_by_genus, total_bp, removed_bp,
                                  os.path.basename(args.decisions), args.check_only)

    # In auto mode, also announce unplaced contigs that outweigh the kept genus:
    # they never win the vote, so they go even when they may be most of the
    # organism. Advisory as well.
    if mode == "auto":
        warn_if_unplaced_outweigh_kept_genus(votes, auto_genus, args.auto_vote,
                                             os.path.basename(args.decisions),
                                             args.check_only)

    # The genus Bakta is given as the organism name: the kept genus that wins
    # the same vote, counted over the kept contigs only. One line, or an empty
    # file when no kept contig has a genus. Only rule select_contigs asks for it.
    label_genus = None
    if args.kept_genus:
        if args.auto_vote == "bp":
            label_genus = choose_label_genus(kept_bp_by_genus)
        else:
            label_genus = choose_label_genus(kept_contigs_by_genus)
        with open(args.kept_genus, "w", encoding="utf-8") as handle:
            if label_genus:
                handle.write(f"{label_genus}\n")

    # The kept IDs as plain text. It is a declared output of rule select_contigs,
    # but no other rule reads it — the filtered FASTA written next is what
    # everything downstream consumes.
    with open(args.output_list, "w", encoding="utf-8") as handle:
        for contig in kept:
            handle.write(f"{contig}\n")

    # The filtered assembly itself, wrapped at 80 columns. Where it goes next
    # depends on the mode — the per-mode table in shared/10_decontam.smk's header
    # says whether this file is already the delivered genome or an intermediate
    # that Medaka or Polypolish still has to polish.
    with open(args.output_fasta, "w", encoding="utf-8") as handle:
        for contig in kept:
            header, sequence = fasta_by_id[contig]
            handle.write(f">{header}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")

    # Contigs BlobTools judged that are not in the FASTA at all. The join is on
    # the contig ID, so this is the detector for a mismatched pair of inputs or
    # for an upstream step having rewritten the headers. It goes to stderr, which
    # rule select_contigs folds into logs/select_contigs_{sample}.log.
    missing = sorted({contig for contig, _ in records if contig not in fasta_by_id})
    if missing:
        print(
            f"WARNING: {len(missing)} contigs from BlobTools table were not found in FASTA.",
            file=sys.stderr,
        )
    # The two stops below come after every file above is written, but Snakemake
    # deletes all the outputs of a failed job, the audit table and the
    # composition report among them. So each stop first copies both into the log
    # (copy_audit_to_log()), then ends the script with sys.exit(message): Python
    # prints the message to stderr, which the rule also sends to the log, and
    # the exit status is 1. The [BacFlux] at the start of the message lets the
    # summary at the end of the run repeat it on the console, which is why the
    # message names the log (job_log_name()) instead of pointing "above".
    log_name = job_log_name(args.sample, args.check_only)

    # None of BlobTools' contigs is in the FASTA: the two inputs do not describe
    # the same assembly. That is a wiring problem, so it stops the run even in a
    # check, rather than being reported as a policy that removes everything.
    if not any(contig in fasta_by_id for contig, _ in records):
        copy_audit_to_log(audit_lines, args.decisions, args.composition)
        sys.exit(
            f"[BacFlux] contamination screen, sample {args.sample}: none of the contigs "
            f"in '{args.bestscore}' is in '{args.contigs}', so the two inputs do not "
            "describe the same assembly. Snakemake deletes this job's outputs, so the "
            "contigs of the BlobTools table, each with its genus and verdict, are copied "
            f"into {log_name} in the output folder; compare their names with the "
            "headers of the FASTA."
        )
    if not kept and args.check_only:
        # A check: report it and carry on. The verdicts above are the result, and
        # the empty FASTA beside them is read by nothing (see --check-only).
        print(
            f"Check only: the '{mode}' policy would remove every contig of sample "
            f"'{args.sample}'. Nothing is removed; the verdicts are in {args.decisions}."
        )
    elif not kept:
        # Nothing survived. Stop rather than write an empty FASTA: Snakemake
        # would otherwise mark the rule complete and every stage from annotation
        # onwards would run on zero sequence. The audit table is the first place
        # to look: every contig there carries the reason it went, which separates
        # a policy that names the wrong genus from a sample the taxonomy screen
        # could not place at all. Its copy in the log is the one that is left.
        copy_audit_to_log(audit_lines, args.decisions, args.composition)
        sys.exit(
            f"[BacFlux] contamination screen, sample {args.sample}: no contigs were kept "
            f"with mode '{mode}'. Snakemake deletes this job's outputs, so the reason "
            f"for each contig and the genus composition are copied into {log_name} in "
            "the output folder; check the taxonomy assignments there against the "
            "decontamination settings (parameters.decontamination)."
        )
    print(f"Sample {args.sample} decontamination mode: {mode}")
    if mode == "auto":
        print(f"Auto vote by {args.auto_vote}: kept genus {auto_genus or 'none'}.")
    if args.check_only:
        print(f"Would keep {len(kept)} of {len(records)} contig assignments; "
              "nothing is removed (check only).")
    else:
        print(f"Kept {len(kept)} of {len(records)} contig assignments.")
    if args.kept_genus:
        print(f"Genus given to Bakta: {label_genus or 'none'}.")


if __name__ == "__main__":
    main()
