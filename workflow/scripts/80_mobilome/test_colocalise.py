"""Unit tests for colocalise.py — the AMR x mobile-element co-localisation step.

colocalise.py writes the module's deliverable: one row per AMR gene saying which
mobile element the gene sits in or beside, and how far that element could carry
it. The rungs of the mobility ladder are spelled out in colocalise.py's own
docstring and in docs/mobilome/mobility-ladder.md; the sections below walk them
in order, tier 1 to tier 6, and then the special cases.

Everything here runs on SYNTHETIC tables written into a temp directory: no
ISEScan, no AMRFinderPlus, no Platon, no database, no network. The point is to
pin down the ladder rules and the graceful-degradation behaviour so they cannot
drift silently.

Each test builds a tiny genome-on-paper — a contig of a known length with an AMR
gene at known coordinates and mobile elements placed around it — and asserts the
tier, the context, the measured distance and the confidence that come back.

Two answers are kept apart throughout, and most of the tests that look pedantic
are holding that line: the TIER says what the evidence would mean if it is right,
the CONFIDENCE says how much of that evidence survived a fragmented assembly. A
tier is never quietly lowered because the assembly was poor, and a confidence is
never left high because the tier looked good.

Run: python -m pytest \
        workflow/scripts/80_mobilome/test_colocalise.py -q
"""

import csv
import os

import pytest

import colocalise as co


# ── Fixture builders: every input table, written by hand ─────────────────────
#
# run_colocalise() writes each input into tmp_path and then drives main() with
# the same arguments rule amr_mge_colocalisation passes in the workflow, so a
# test failing here is a statement about the real invocation.

# The AMRFinderPlus 4.2.7 header, verbatim (22 columns). Written into every
# synthetic AMR table so the tests exercise the real parser contract, including
# the 4.x column names that differ from the 3.x names in the older docs.
AMRFINDER_HEADER = [
    "Protein id", "Contig id", "Start", "Stop", "Strand", "Element symbol",
    "Element name", "Scope", "Type", "Subtype", "Class", "Subclass", "Method",
    "Target length", "Reference sequence length", "% Coverage of reference",
    "% Identity to reference", "Alignment length", "Closest reference accession",
    "Closest reference name", "HMM accession", "HMM description",
]


def amr_row(contig="contig_1", start=10000, stop=11000, strand="+",
            symbol="blaTEM-116", method="ALLELEX", amr_class="BETA-LACTAM",
            coverage="100.00"):
    """One AMRFinderPlus row with sensible defaults; override what a test needs.

    `coverage` fills "% Coverage of reference". Real AMRFinderPlus output gives
    every PARTIAL and PARTIAL_CONTIG_END hit less than 90 there, so a test about
    a partial hit should set it rather than keep the full-length default.
    """
    return [
        "s1_00001", contig, str(start), str(stop), strand, symbol,
        "broad-spectrum class A beta-lactamase", "core", "AMR", "AMR",
        amr_class, amr_class, method, "286", "286", coverage, "100.00", "286",
        "AAA1.1", "beta-lactamase TEM-116", "NA", "NA",
    ]


def write_tsv(path, header, rows):
    """Write a header + rows as a tab-separated file."""
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)
    return str(path)


def read_tsv(path):
    """Read a tab-separated file back into a list of dicts (one per data row)."""
    with open(path, "r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# Column order used by every synthetic mobile-element table below. It matches
# what the module's loader is expected to hand over: one row per called element.
# Column names here must be the ones isescan_to_table.py ACTUALLY writes. This
# header used to say "family", which no real BacFlux table has ever contained —
# the real one is "is_family" — and because colocalise matches columns by name and
# silently ignores a name it cannot find, every test below passed against a
# contract that did not exist while is_family came out NA on real data and the
# IS26/IS6 tests never fired. If you add a column here, copy the name from a real
# {sample}_is_elements.tsv rather than inventing one.
IS_HEADER = ["contig", "start", "end", "strand", "is_family", "cluster",
             "is_complete", "is_id", "element_type", "name"]


def is_row(contig="contig_1", start=8000, end=9000, strand="+", family="IS3",
           cluster="IS3_1", complete="c", is_id=None, element_type="",
           name=""):
    """One mobile-element row. Defaults describe a complete IS3 on contig_1."""
    if is_id is None:
        is_id = f"{contig}_IS_{start}"
    return [contig, str(start), str(end), strand, family, cluster, complete,
            is_id, element_type, name]


REPLICON_HEADER = ["contig", "replicon", "replicon_id", "plasmid_mobility",
                   "mobility_evidence"]
LENGTH_HEADER = ["contig", "length"]

# The ICE/IME table is a SEPARATE element source, passed as a second --is-table
# exactly as rule amr_mge_colocalisation does. Column names copied from a real
# {sample}_ice_candidates.tsv. The last four are the quality judgements
# conjscan_to_ice.py makes about the element and that the mobility row must
# inherit — they do not exist in the IS table.
ICE_HEADER = ["contig", "start", "end", "strand", "mge_id", "mge_name",
              "element_type", "mobility", "machinery_intact", "degraded_reason",
              "spans_contigs", "confidence",
              # The typed machinery columns conjscan_to_ice.py also writes. These
              # are what let a plasmid's mobility be corroborated against Platon's
              # counts, and what fills relaxase_type/mpf_type in the deliverable.
              "has_relaxase", "has_t4ss", "has_t4cp", "relaxase_type",
              "mpf_type", "mpf_typed_system", "boundary_method", "attL", "attR"]


def ice_row(contig="contig_1", start=5000, end=25000, strand=".",
            mge_id="ICE_1", mge_name="ICEEc2-like", element_type="ice",
            mobility="self-transmissible", machinery_intact="TRUE",
            degraded_reason="NA", spans_contigs="FALSE", confidence="high",
            has_relaxase="TRUE", has_t4ss="TRUE", has_t4cp="TRUE",
            relaxase_type="MOBF", mpf_type="T", mpf_typed_system="TRUE",
            boundary_method="none", att_left="NA", att_right="NA"):
    """One ICE/IME candidate row; defaults describe a clean, intact ICE with a
    complete typed conjugative system."""
    return [contig, str(start), str(end), strand, mge_id, mge_name,
            element_type, mobility, machinery_intact, degraded_reason,
            spans_contigs, confidence,
            has_relaxase, has_t4ss, has_t4cp, relaxase_type,
            mpf_type, mpf_typed_system, boundary_method, att_left, att_right]


def run_colocalise(tmp_path, amr_rows, is_rows=None, replicon_rows=None,
                   length_rows=(("contig_1", 50000),), max_span=20000,
                   is_table="write", replicon_table="write", ice_rows=None):
    """Write the inputs, run the CLI end to end, return (report_rows, audit_rows).

    `is_table` / `replicon_table` accept the string "absent" to test the path
    where the file was never created at all (ISEScan writes nothing when it finds
    no IS), as opposed to being written but empty.
    """
    amr_path = write_tsv(tmp_path / "amr.tsv", AMRFINDER_HEADER, amr_rows)

    if is_table == "absent":
        is_path = str(tmp_path / "missing_is.tsv")
    else:
        is_path = write_tsv(tmp_path / "is.tsv", IS_HEADER, is_rows or [])

    if replicon_table == "absent":
        replicon_path = str(tmp_path / "missing_replicons.tsv")
    else:
        replicon_path = write_tsv(tmp_path / "replicons.tsv", REPLICON_HEADER,
                                  replicon_rows or [])

    length_path = write_tsv(tmp_path / "lengths.tsv", LENGTH_HEADER,
                            [[name, str(length)] for name, length in length_rows])

    out_table = str(tmp_path / "mobility.tsv")
    out_audit = str(tmp_path / "audit.tsv")

    argv = [
        "--sample", "sampleA",
        "--amrfinder", amr_path,
        "--is-table", is_path,
    ]
    # Second element source, same as the real rule: --is-table is repeatable.
    if ice_rows is not None:
        argv += ["--is-table", write_tsv(tmp_path / "ice.tsv", ICE_HEADER, ice_rows)]
    argv += [
        "--replicons", replicon_path,
        "--contig-lengths", length_path,
        "--max-composite-span", str(max_span),
        "--out-table", out_table,
        "--out-audit", out_audit,
    ]
    co.main(argv)
    return read_tsv(out_table), read_tsv(out_audit)


def audit_reasons(audit_rows, gene=None):
    """Collect the reason keywords from the audit file, optionally for one gene."""
    return {row["reason"] for row in audit_rows
            if gene is None or row["amr_gene"] == gene}


# ── Pure helpers, on which every rung of the ladder rests ────────────────────

def test_overlap_and_gap_arithmetic_is_1_based_inclusive():
    # 100-200 and 150-300 share 150..200 = 51 bases.
    assert co.overlap_bp(100, 200, 150, 300) == 51
    # Non-overlapping intervals share nothing.
    assert co.overlap_bp(100, 200, 201, 300) == 0
    # A feature ending at 100 and the next starting at 151: bases 101..150 = 50.
    assert co.gap_bp(1, 100, 151, 300) == 50
    # Directly adjacent, and overlapping, both read as zero distance.
    assert co.gap_bp(1, 100, 101, 300) == 0
    assert co.gap_bp(1, 200, 150, 300) == 0


def test_family_matching_uses_family_then_cluster():
    """A composite transposon is two copies of the SAME element, so this decides
    whether a flanking pair can be called one at all."""
    is3_a = {"family": "IS3", "cluster": "IS3_1", "name": ""}
    is3_b = {"family": "is3", "cluster": "IS3_2", "name": ""}
    is21 = {"family": "IS21", "cluster": "IS21_1", "name": ""}
    assert co.families_match(is3_a, is3_b) == (True, "family")
    assert co.families_match(is3_a, is21) == (False, "family")

    # ISEScan's "new" means "could not be classified": two such elements are NOT
    # automatically the same element, so the finer cluster decides.
    new_same = {"family": "new", "cluster": "IS_cl_9", "name": ""}
    new_other = {"family": "new", "cluster": "IS_cl_4", "name": ""}
    assert co.families_match(new_same, dict(new_same)) == (True, "cluster")
    assert co.families_match(new_same, new_other) == (False, "cluster")

    # Nothing informative at all → the two copies must not be called the same
    # element on no evidence.
    blank = {"family": "", "cluster": "", "name": ""}
    assert co.families_match(blank, blank) == (False, "unknown")


def test_is6_family_is_exempt_from_the_orientation_rule():
    """The exemption has to fire on either spelling of the same element: ISEScan
    writes the family as IS6, while an element table that names its rows may
    carry IS26 in the `name` column instead."""
    assert co.is_orientation_exempt({"family": "IS6", "name": ""}) is True
    assert co.is_orientation_exempt({"family": "is26", "name": ""}) is True
    # Family uninformative ("new" counts as blank) but the table names it IS26.
    assert co.is_orientation_exempt({"family": "new", "name": "IS26"}) is True
    assert co.is_orientation_exempt({"family": "IS3", "name": ""}) is False


def test_upstream_depends_on_the_genes_reading_direction():
    plus_gene = {"start": 1000, "end": 2000, "strand": "+"}
    minus_gene = {"start": 1000, "end": 2000, "strand": "-"}
    left_element = {"start": 500, "end": 900}
    right_element = {"start": 2100, "end": 2500}
    # A + strand gene is read left to right, so its upstream side is the LOWER
    # coordinates; for a `-` strand gene it is the other way round.
    assert co.is_upstream_of_gene(left_element, plus_gene) is True
    assert co.is_upstream_of_gene(right_element, plus_gene) is False
    assert co.is_upstream_of_gene(right_element, minus_gene) is True
    assert co.is_upstream_of_gene(left_element, minus_gene) is False
    # Unknown gene strand: neither side is upstream, so neither is claimed.
    assert co.is_upstream_of_gene(left_element, {"start": 1000, "end": 2000,
                                                 "strand": "NA"}) is False


def test_confidence_can_only_be_capped_downwards():
    """Caps are one-way. Several rules cap the same row — a contig edge, a
    partial hit, a missing input — and none of them may hand certainty back that
    an earlier one took away."""
    assert co.apply_confidence_caps("high", []) == "high"
    assert co.apply_confidence_caps("high", [("medium", "r", "d")]) == "medium"
    assert co.apply_confidence_caps("high", [("medium", "r", "d"),
                                             ("low", "r2", "d2")]) == "low"
    # A "cap" that is looser than the current level must not raise it.
    assert co.apply_confidence_caps("low", [("high", "r", "d")]) == "low"


# ── Ladder tier 1: chromosomal, nothing mobile nearby ────────────────────────
#
# The intrinsic candidate — a gene that is part of the species' own chromosomal
# repertoire. It is the default answer, so it must be reached by looking rather
# than by failing to look: every tier-1 row carries an audit line saying what was
# checked, and drops to medium confidence when an input was missing.


def test_tier1_chromosomal_no_context(tmp_path):
    """AmpC-like gene in the middle of a chromosomal contig, no IS anywhere."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="ampC", amr_class="BETA-LACTAM")],
        is_rows=[is_row(contig="contig_1", start=40000, end=41000)],  # 29 kb away
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert len(report) == 1
    row = report[0]
    assert row["mobility_tier"] == "1"
    assert row["mobility_tier_label"] == "intrinsic_candidate"
    assert row["mge_context"] == "none"
    assert row["replicon"] == "chromosome"
    assert row["confidence"] == "high"
    assert row["is_inside_amr_cds"] == "no"
    # The no-call must be explained, and the measured distance must be in it.
    assert "nearest_mobile_element_too_far" in audit_reasons(audit, "ampC")


def test_tier1_reports_the_measured_distance_to_a_nearby_but_unqualified_is(tmp_path):
    """An IS 999 bp DOWNSTREAM: real context, but not the tier-2 mechanism."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[is_row(start=12000, end=13000, strand="+")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "1"          # downstream IS is not mobilisation
    assert row["mge_context"] == "is_adjacent"  # but it IS reported as context
    assert row["distance_bp"] == "999"          # the number, next to the tier
    assert row["confidence"] == "medium"
    assert "nearby_is_not_upstream_or_not_oriented" in audit_reasons(audit)


# ── Ladder tier 2: an IS upstream, reading into the gene ─────────────────────
#
# An IS carries an outward-facing promoter, so a copy landing just upstream on
# the gene's own strand can drive transcription of it — the classic ISEcp1 /
# blaCTX-M architecture. That is EXPRESSION MODULATION, not mobilisation: the
# gene itself still cannot move. The mechanism is inferred from coordinates
# alone, which is why tier 2 never earns high confidence.


def test_tier2_upstream_oriented_is_gives_expression_modulation(tmp_path):
    """ISEcp1-like: IS 199 bp upstream, same strand → hybrid promoter candidate."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="blaCTX-M-15", start=10000, stop=11000, strand="+")],
        is_rows=[is_row(start=8500, end=9800, strand="+", family="ISEcp1_like")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "2"
    assert row["mobility_tier_label"] == "expression_modulation_not_mobilisation"
    assert row["mge_context"] == "is_adjacent"
    assert row["distance_bp"] == "199"
    assert row["orientation"] == "same"
    # The mechanism is inferred from coordinates only, so never "high".
    assert row["confidence"] == "medium"
    assert "promoter_inferred_from_position_only" in audit_reasons(audit)


def test_tier2_needs_the_is_on_the_genes_own_strand(tmp_path):
    """Same position, opposite strand: the IS cannot read into the gene."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[is_row(start=8500, end=9800, strand="-")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "1"
    assert row["mge_context"] == "is_adjacent"   # context, not mechanism
    assert row["orientation"] == "opposite"


def test_tier2_respects_the_promoter_distance_window(tmp_path):
    """Upstream and correctly oriented, but 1499 bp away — too far to assume it."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[is_row(start=7500, end=8500, strand="+")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "1"
    assert row["distance_bp"] == "1499"
    assert "upstream_oriented_is_beyond_promoter_window" in audit_reasons(audit)


def test_a_distant_upstream_is_does_not_clutter_the_audit(tmp_path):
    """An IS 29 kb away is not a "near miss" — that line would be pure noise."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=30000, stop=31000, strand="+")],
        is_rows=[is_row(start=500, end=1000, strand="+")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert report[0]["mobility_tier"] == "1"
    reasons = audit_reasons(audit)
    assert "upstream_oriented_is_beyond_promoter_window" not in reasons
    assert "nearest_mobile_element_too_far" in reasons


def test_tier2_on_a_minus_strand_gene_looks_at_the_other_side(tmp_path):
    """For a `-` strand gene, 'upstream' means the HIGHER coordinates."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="-")],
        is_rows=[is_row(start=11200, end=12000, strand="-")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "2"
    assert row["distance_bp"] == "199"


# ── Ladder tier 3: composite transposon, and the IS26 exception ──────────────
#
# Two copies of the same IS bracketing the gene can move the whole block as one
# unit. The generic rule asks for the same family, the same orientation (both
# strands known and equal) and a span within --max-composite-span. IS6/IS26 is
# exempted from the orientation test: its copies around resistance genes occur
# both directly repeated and inverted, so its pairs are accepted direct,
# inverted or with a strand missing. Direct pairs would pass anyway; the
# exemption adds the other two, and every composite call that relies on it is
# written to the audit.


def test_tier3_composite_same_family_same_orientation(tmp_path):
    """Two complete IS3 copies in the same orientation, gene between them."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="aph(3')-Ia", start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=8000, end=9000, strand="+", family="IS3", is_id="ISleft"),
            is_row(start=12000, end=13000, strand="+", family="IS3", is_id="ISright"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "3"
    assert row["mobility_tier_label"] == "composite_mobilisable_within_cell"
    assert row["mge_context"] == "composite"
    assert row["mge_id"] == "ISleft+ISright"
    assert row["is_family"] == "IS3"
    assert row["same_orientation"] == "yes"
    assert row["flanking_span_bp"] == "5001"     # 8000..13000 inclusive
    assert row["distance_bp"] == "999"           # nearest of the two flanks
    assert row["n_flanking_is"] == "2"
    assert row["confidence"] == "high"


def test_composite_rejected_when_the_two_copies_are_different_families(tmp_path):
    """Two unrelated IS happening to sit either side of a gene are not a
    transposon: only copies of one element recombine to move the block."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=8000, end=9000, strand="+", family="IS3", cluster="IS3_1"),
            is_row(start=12000, end=13000, strand="+", family="IS21", cluster="IS21_1"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert report[0]["mobility_tier"] == "1"
    assert "flanking_is_different_family" in audit_reasons(audit)


def test_composite_rejected_when_the_span_is_too_long(tmp_path):
    """Same element both sides, but 30 kb apart — beyond the configured span."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=1000, end=2000, strand="+", family="IS3"),
            is_row(start=29000, end=30000, strand="+", family="IS3"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        max_span=20000,
    )
    assert report[0]["mobility_tier"] == "1"
    assert "flanking_is_pair_span_too_long" in audit_reasons(audit)
    # ...and raising the limit turns exactly the same data into a composite call.
    report_relaxed, _ = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=1000, end=2000, strand="+", family="IS3"),
            is_row(start=29000, end=30000, strand="+", family="IS3"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        max_span=40000,
    )
    assert report_relaxed[0]["mobility_tier"] == "3"
    assert report_relaxed[0]["flanking_span_bp"] == "29001"


def test_is26_direct_orientation_is_still_called_a_composite(tmp_path):
    """A direct IS26 pair, the pseudo-compound-transposon arrangement, is called
    a composite. It would pass the generic same-orientation test anyway; IS6
    pairs go through the exemption branch instead, and this checks that the
    branch keeps them and says in the audit that the test did not matter."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="blaSHV-12", start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=9000, end=9800, strand="+", family="IS6",
                   cluster="IS6_1", is_id="IS26_a", name="IS26"),
            is_row(start=11200, end=12000, strand="+", family="IS6",
                   cluster="IS6_1", is_id="IS26_b", name="IS26"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "3"
    assert row["mge_context"] == "composite"
    assert row["is_family"] == "IS6"
    assert row["same_orientation"] == "yes"
    detail = [line["detail"] for line in audit
              if line["reason"] == "is26_orientation_exemption_applied"][0]
    assert "direct orientation" in detail
    assert "would have passed the test anyway" in detail


def test_is26_is_exempt_from_the_orientation_rule_in_either_arrangement(tmp_path):
    """The exception itself: an INVERTED IS26 pair must still call composite.

    The generic rule asks for both copies in the same orientation. IS6/IS26 is
    exempted from that test altogether, so the call does not depend on which way
    round the two copies sit; same_orientation reports which way they do, and
    the audit says the pair passed only because of the exemption.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="blaSHV-12", start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=9000, end=9800, strand="+", family="IS6", is_id="IS26_a"),
            is_row(start=11200, end=12000, strand="-", family="IS6", is_id="IS26_b"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "3"
    assert row["mge_context"] == "composite"
    assert row["same_orientation"] == "no"      # reported honestly, not hidden
    assert "is26_orientation_exemption_applied" in audit_reasons(audit)
    detail = [line["detail"] for line in audit
              if line["reason"] == "is26_orientation_exemption_applied"][0]
    assert "inverted orientation" in detail
    assert "only because of the exemption" in detail
    # The reason given must not contradict the rule: direct pairs pass the
    # generic test anyway, so "direct orientation" cannot be why this one passed.
    assert "direct orientation" not in detail


@pytest.mark.parametrize("missing_strand", ["NA", ""])
def test_is26_pair_with_a_missing_strand_is_accepted_and_says_so(tmp_path, missing_strand):
    """The exemption's third case: an IS6 pair with one strand missing is still
    a composite, same_orientation is NA rather than a guess, and the audit says
    the pair passed only because of the exemption.

    ISEScan leaves the strand blank for an IS with no predicted transposase;
    isescan_to_table.py writes NA in its place, and that NA is what
    {sample}_is_elements.tsv hands colocalise.py in the workflow. A raw ISEScan
    table still carries the blank, so both spellings must count as missing.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="aadA2", start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=9000, end=9800, strand=missing_strand, family="IS6",
                   is_id="IS26_a"),
            is_row(start=11200, end=12000, strand="-", family="IS6", is_id="IS26_b"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "3"
    assert row["same_orientation"] == "NA"
    detail = [line["detail"] for line in audit
              if line["reason"] == "is26_orientation_exemption_applied"][0]
    assert "no strand" in detail
    assert "only because of the exemption" in detail


@pytest.mark.parametrize("missing_strand", ["NA", ""])
def test_non_is6_pair_with_a_missing_strand_is_rejected_and_audited(tmp_path, missing_strand):
    """Control for the test above: the same geometry in family IS3 is turned
    down with flanking_is_strand_unknown, because the generic rule cannot
    check an orientation it does not have. Both spellings of a missing strand
    (NA from isescan_to_table.py, a blank from raw ISEScan) are covered."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=8000, end=9000, strand=missing_strand, family="IS3",
                   is_id="ISleft"),
            is_row(start=12000, end=13000, strand="-", family="IS3", is_id="ISright"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert report[0]["mobility_tier"] == "1"
    assert "flanking_is_strand_unknown" in audit_reasons(audit)


def test_is26_exemption_by_name_says_so_in_the_audit(tmp_path):
    """The exemption can also come from an element table that names its rows:
    here both copies have the uninformative family "new" and the same ISEScan
    cluster, and one is named IS26. The pair is inverted, so it passes only
    because of the exemption, and the audit names the copy and says it was its
    name, not its family, that made the pair exempt."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=9000, end=9800, strand="+", family="new",
                   cluster="IS_cl_9", is_id="X_a", name="IS26"),
            is_row(start=11200, end=12000, strand="-", family="new",
                   cluster="IS_cl_9", is_id="X_b"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "3"
    assert row["same_orientation"] == "no"
    detail = [line["detail"] for line in audit
              if line["reason"] == "is26_orientation_exemption_applied"][0]
    assert "X_a is IS6/IS26 by its name (IS26)" in detail
    assert "only because of the exemption" in detail


def test_non_is6_inverted_pair_is_rejected_and_the_reason_is_audited(tmp_path):
    """Control for the exception: the same geometry in family IS3 is turned down.

    This is where the convention bites. Some genuine composite transposons (Tn10,
    Tn5) do carry their flanking IS in INVERTED orientation, so this rejection is
    a deliberately conservative convention, not a biological law — which is
    exactly why the rejected pair is written to the audit file with its measured
    coordinates instead of being dropped.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=8000, end=9000, strand="+", family="IS3", is_id="ISleft"),
            is_row(start=12000, end=13000, strand="-", family="IS3", is_id="ISright"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert report[0]["mobility_tier"] == "1"
    reasons = audit_reasons(audit)
    assert "flanking_is_pair_inverted_orientation" in reasons
    detail = [row["detail"] for row in audit
              if row["reason"] == "flanking_is_pair_inverted_orientation"][0]
    assert "ISleft" in detail and "ISright" in detail


def test_partial_flanking_is_lowers_composite_confidence(tmp_path):
    """A partial (fragmentary) IS call still counts, but only at medium."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=8000, end=9000, strand="+", family="IS3", complete="c"),
            is_row(start=12000, end=13000, strand="+", family="IS3", complete="p"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert report[0]["mobility_tier"] == "3"
    assert report[0]["confidence"] == "medium"
    assert "flanking_is_partial" in audit_reasons(audit)


def test_the_tightest_flanking_pair_wins(tmp_path):
    """With nested candidate pairs, the innermost boundary is the call."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=2000, end=3000, strand="+", family="IS3", is_id="far_left"),
            is_row(start=9000, end=9500, strand="+", family="IS3", is_id="near_left"),
            is_row(start=11500, end=12000, strand="+", family="IS3", is_id="near_right"),
            is_row(start=18000, end=19000, strand="+", family="IS3", is_id="far_right"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mge_id"] == "near_left+near_right"
    assert row["flanking_span_bp"] == "3001"    # 9000..12000
    assert row["n_flanking_is"] == "4"          # all four are reported as context


# ── Ladder tier 4: a curated named element overrides the pattern ─────────────
#
# A TnCentral hit brings the real architecture with it, so a named transposon or
# integron wins over a composite inferred from IS geometry. The naming layer is
# opt-in (no URL configured, no names), so tier 4 never appears on most runs.


def test_tier4_named_unit_transposon_overrides_the_composite_pattern(tmp_path):
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="blaTEM-1", start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=8000, end=9000, strand="+", family="IS3", is_id="ISleft"),
            is_row(start=12000, end=13000, strand="+", family="IS3", is_id="ISright"),
            is_row(start=7500, end=14000, strand="+", family="", cluster="",
                   is_id="Tn3_hit", element_type="unit_transposon", name="Tn3"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "4"
    assert row["mge_context"] == "unit_transposon"
    assert row["mge_name"] == "Tn3"
    assert row["mge_id"] == "Tn3_hit"
    assert row["confidence"] == "high"
    # The pattern-based call it displaced is recorded rather than discarded.
    assert "named_element_overrides_composite_pattern" in audit_reasons(audit)


def test_tier4_integron_cassette(tmp_path):
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="aadA2", start=10000, stop=10800, strand="+")],
        is_rows=[is_row(start=9000, end=15000, family="", cluster="",
                        is_id="In2_hit", element_type="integron", name="In2")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "4"
    assert row["mge_context"] == "integron"
    assert row["mge_name"] == "In2"


def test_unrecognised_element_type_is_ignored_and_audited(tmp_path):
    """An element type we do not understand must not quietly drive a tier."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        is_rows=[is_row(start=9000, end=15000, is_id="odd",
                        element_type="something_new")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert report[0]["mobility_tier"] == "1"
    assert report[0]["mge_context"] == "none"
    assert "unknown_element_type" in audit_reasons(audit)


# ── Ladder tiers 5 and 6: the replicon, and ICE/IME ──────────────────────────
#
# The top two rungs are about moving between CELLS: tier 5 needs a helper
# element, tier 6 does not. Platon's replicon call drives them for plasmids and
# conjscan_to_ice.py's element call drives them on the chromosome — which is the
# whole point of the ICE branch, since "chromosomal therefore not transferable"
# is exactly the assumption an ICE breaks.


def test_tier5_on_a_mobilisable_plasmid(tmp_path):
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", symbol="tetA", start=3000, stop=4000)],
        is_rows=[],
        replicon_rows=[["contig_7", "plasmid", "pA", "mobilisable", "MOBQ"]],
        length_rows=(("contig_7", 40000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "5"
    assert row["mobility_tier_label"] == "mobilisable_needs_helper"
    assert row["mge_context"] == "plasmid"
    assert row["replicon"] == "plasmid"
    assert row["mge_id"] == "pA"
    assert row["plasmid_mobility"] == "mobilisable"
    assert row["mobility_evidence"] == "MOBQ"


def test_tier5_untyped_plasmid_is_capped_at_medium(tmp_path):
    """A plasmid with no CONJscan typing is ACQUIRED but not shown transferable."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", start=3000, stop=4000)],
        is_rows=[],
        replicon_rows=[["contig_7", "plasmid", "pA", "NA", "NA"]],
        length_rows=(("contig_7", 40000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "5"
    assert row["plasmid_mobility"] == "unknown"
    assert row["confidence"] == "medium"
    assert "plasmid_mobility_untyped" in audit_reasons(audit)


def test_tier6_conjugative_plasmid_is_predicted_self_transmissible(tmp_path):
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", symbol="blaCTX-M-15",
                          start=3000, stop=4000)],
        is_rows=[],
        replicon_rows=[["contig_7", "plasmid", "pB", "conjugative",
                        "MOBF;T4SS_typeF"]],
        length_rows=(("contig_7", 90000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"
    # Language discipline: "predicted", never a bare "transmissible".
    assert row["mobility_tier_label"] == "predicted_self_transmissible"
    assert row["mge_context"] == "plasmid"
    assert row["plasmid_mobility"] == "conjugative"
    # NOT high. This tier rests on Platon's conjugation HMM hit COUNT, which does
    # not establish that a complete mating apparatus is present — and on the
    # chromosome the same evidence is refused an ICE call and marked "machinery
    # incomplete". The tier stands; the certainty is capped, and audited.
    assert row["confidence"] == "medium"
    assert "plasmid_conjugation_from_hit_counts_only" in audit_reasons(_audit)


def test_tier6_ice_on_a_chromosome_beats_the_naive_chromosomal_assumption(tmp_path):
    """An ICE carries its own conjugation machinery: chromosomal is not safe."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="tetM", start=10000, stop=11000)],
        is_rows=[is_row(start=5000, end=25000, family="", cluster="",
                        is_id="ICE_1", element_type="ice", name="ICEEc2-like")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"
    assert row["mge_context"] == "ice"
    assert row["mge_name"] == "ICEEc2-like"
    assert row["replicon"] == "chromosome"      # chromosomal AND tier 6


def test_ime_is_tier5_not_tier6(tmp_path):
    """An IME has a relaxase but no conjugation machinery — it needs a helper."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        is_rows=[is_row(start=5000, end=25000, family="", cluster="",
                        is_id="IME_1", element_type="ime", name="IME-1")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "5"
    assert row["mge_context"] == "ime"


def test_ice_wins_over_a_conjugative_plasmid_when_both_apply(tmp_path):
    """Same tier, but the interval-level call is the more specific answer."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", start=10000, stop=11000)],
        is_rows=[is_row(contig="contig_7", start=5000, end=25000, family="",
                        cluster="", is_id="ICE_1", element_type="ice")],
        replicon_rows=[["contig_7", "plasmid", "pB", "conjugative", "MOBF"]],
        length_rows=(("contig_7", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"
    assert row["mge_context"] == "ice"


# ── The inactivation special case, kept off the ladder ───────────────────────
#
# An IS that landed INSIDE the coding sequence has probably broken the gene, so
# the strain may be susceptible despite the hit. It gets its own column rather
# than a tier: "is it broken" and "can it move" are separate questions, and a
# broken gene inside a composite transposon still answers yes to both.


def test_is_inside_the_amr_cds_is_flagged_as_inactivation_not_mobilisation(tmp_path):
    """An IS that landed inside the gene usually breaks it: report it separately."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="blaTEM", start=10000, stop=11000, strand="+")],
        # 10200-10900 = 701 bp of the gene's 1001 bp → above the 0.5 threshold.
        is_rows=[is_row(start=10200, end=10900, strand="+", family="IS1",
                        is_id="IS_in_gene")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "yes"
    assert row["is_amr_overlap_bp"] == "701"
    # Crucially: this did NOT raise the mobility tier or set a mobilisation context.
    assert row["mobility_tier"] == "1"
    assert row["mge_context"] == "none"
    assert "is_inside_amr_cds_likely_inactivation" in audit_reasons(audit)


def test_small_overlap_is_reported_but_not_called_a_disruption(tmp_path):
    """Below the 0.5 overlap threshold: show the number, do not make the call."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        # 10900-11500 overlaps only 101 bp of the 1001 bp gene.
        is_rows=[is_row(start=10900, end=11500, strand="+", family="IS1")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "no"
    assert row["is_amr_overlap_bp"] == "101"


def test_a_disrupted_gene_can_still_sit_in_a_mobile_block(tmp_path):
    """The two questions are independent: 'is it broken' and 'can it move'.

    A resistance gene knocked out by an IS insertion can still be flanked by a
    composite transposon, so the inactivation flag must not suppress the tier,
    and the tier must not hide the inactivation.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="blaTEM", start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=10200, end=10900, strand="+", family="IS1",
                   cluster="IS1_1", is_id="IS_in_gene"),
            is_row(start=8000, end=9000, strand="+", family="IS3", is_id="ISleft"),
            is_row(start=12000, end=13000, strand="+", family="IS3", is_id="ISright"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "yes"
    assert row["mobility_tier"] == "3"
    assert row["mge_context"] == "composite"
    assert "is_inside_amr_cds_likely_inactivation" in audit_reasons(audit)


def test_stress_and_virulence_rows_are_kept_and_labelled(tmp_path):
    """Mercury resistance (STRESS) inside a transposon is classic Tn21 cargo.

    Those rows are reported alongside AMR rows rather than dropped, with the
    AMRFinderPlus Type in its own column so a reader can filter to AMR only.
    """
    stress = amr_row(symbol="merA", start=10000, stop=11000)
    stress[8] = "STRESS"          # the "Type" column
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="ampC"), stress],
        is_rows=[],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    types = {row["amr_gene"]: row["amr_element_type"] for row in report}
    assert types == {"ampC": "AMR", "merA": "STRESS"}


# ── Short-read honesty signals: contig ends and partial hits ─────────────────
#
# IS copies are what break a short-read assembly, so the structure being detected
# is the structure that destroyed the evidence for it. A gene or element sitting
# at a contig edge, an AMRFinderPlus PARTIAL_CONTIG_END hit, or an element
# reported on two contigs all cap the row at low confidence — the tier stands,
# the certainty does not.


def test_gene_near_a_contig_end_is_flagged_and_capped_at_low(tmp_path):
    """The gene sits 50 bp from the contig end, so a missing flanking IS may be
    a missing contig rather than an absent element."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="ampC", start=900, stop=1150, strand="+")],
        is_rows=[],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 1200),),
    )
    row = report[0]
    assert row["dist_to_contig_end"] == "50"
    assert row["is_at_contig_boundary"] == "yes"
    assert row["confidence"] == "low"
    assert "amr_gene_near_contig_end" in audit_reasons(audit)


def test_partial_at_contig_end_method_caps_confidence_at_low(tmp_path):
    """AMRFinderPlus's PARTIAL_CONTIG_ENDX: the gene runs off the assembly."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="blaTEM", start=10000, stop=11000,
                          method="PARTIAL_CONTIG_ENDX")],
        is_rows=[],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["amr_partial_at_contig_end"] == "yes"
    assert row["confidence"] == "low"
    assert "amr_hit_partial_at_contig_end" in audit_reasons(audit)


def test_a_bare_partial_method_is_not_the_contig_end_flag(tmp_path):
    """PARTIALX means truncated but INTERNAL — a pseudogene, not fragmentation."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(method="PARTIALX")],
        is_rows=[],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert report[0]["amr_partial_at_contig_end"] == "no"


def test_an_element_touching_a_contig_end_caps_the_call_at_low(tmp_path):
    """The composite is called, but one flank sits at the edge of the assembly."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="+")],
        is_rows=[
            is_row(start=8000, end=9000, strand="+", family="IS3", is_id="ISleft"),
            is_row(start=12000, end=12400, strand="+", family="IS3", is_id="ISright"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 12500),),   # ISright ends 100 bp from the end
    )
    row = report[0]
    assert row["mobility_tier"] == "3"
    assert row["confidence"] == "low"
    assert "context_element_at_contig_end" in audit_reasons(audit)


def test_an_element_reported_on_two_contigs_is_capped_at_low(tmp_path):
    """Anything spanning contigs is capped at low regardless of everything else."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        is_rows=[
            is_row(contig="contig_1", start=5000, end=25000, family="", cluster="",
                   is_id="ICE_1", element_type="ice"),
            is_row(contig="contig_2", start=1, end=4000, family="", cluster="",
                   is_id="ICE_1", element_type="ice"),
        ],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000), ("contig_2", 4000)),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"
    assert row["spans_contigs"] == "yes"
    assert row["confidence"] == "low"
    assert "mge_spans_contigs" in audit_reasons(audit)


def test_unknown_contig_length_caps_confidence_and_is_audited(tmp_path):
    """Without a length we cannot check the main short-read caveat at all."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_99", start=10000, stop=11000)],
        is_rows=[],
        replicon_rows=[["contig_99", "chromosome", "contig_99", "NA", "NA"]],
        length_rows=(("contig_1", 50000),),   # contig_99 is not in the table
    )
    row = report[0]
    assert row["dist_to_contig_end"] == "NA"
    assert row["is_at_contig_boundary"] == "NA"
    assert row["confidence"] == "medium"
    assert "contig_length_unknown" in audit_reasons(audit)


# ── Graceful degradation: only the AMR table is required ─────────────────────
#
# ISEScan writes no files at all when a genome has no IS, and plenty of isolates
# have no plasmid, so a missing or empty input is an ordinary result. It must
# still cost confidence and leave an audit line, because "not looked at" is not
# the same finding as "looked at and found nothing".


def test_empty_is_table_still_produces_rows_and_says_why(tmp_path):
    """ISEScan found no IS (it then writes no files at all): not an error."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="ampC"), amr_row(symbol="mexE", start=20000,
                                                  stop=21000)],
        is_rows=[],   # header only
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert len(report) == 2
    for row in report:
        assert row["mobility_tier"] == "1"
        assert row["mge_context"] == "none"
        # "No context" here means "not looked at", so it cannot be high confidence.
        assert row["confidence"] == "medium"
    reasons = audit_reasons(audit)
    assert "is_table_absent_or_empty" in reasons
    assert "no_is_calls_available" in reasons


def test_absent_is_file_behaves_like_an_empty_one(tmp_path):
    """The path does not exist at all — the ISEScan no-output case."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row()],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        is_table="absent",
    )
    assert report[0]["mobility_tier"] == "1"
    assert report[0]["confidence"] == "medium"
    assert "is_table_absent_or_empty" in audit_reasons(audit)


def test_empty_replicon_table_leaves_the_replicon_unknown(tmp_path):
    """No Platon call: we must NOT default the gene to 'chromosomal, intrinsic'."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="ampC")],
        is_rows=[],
        replicon_rows=[],   # header only
    )
    row = report[0]
    assert row["replicon"] == "unknown"
    assert row["plasmid_mobility"] == "NA"
    assert row["mobility_tier"] == "1"
    assert row["confidence"] == "medium"     # never "high" without a replicon call
    reasons = audit_reasons(audit)
    assert "replicon_table_absent_or_empty" in reasons
    assert "replicon_call_unavailable" in reasons


def test_absent_replicon_file_behaves_like_an_empty_one(tmp_path):
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row()],
        is_rows=[],
        replicon_table="absent",
    )
    assert report[0]["replicon"] == "unknown"
    assert "replicon_table_absent_or_empty" in audit_reasons(audit)


def test_every_no_context_gene_has_at_least_one_audit_reason(tmp_path):
    """The BacFlux audit convention, checked directly."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[
            amr_row(symbol="ampC", start=10000, stop=11000),
            amr_row(symbol="mexE", start=30000, stop=31000),
            amr_row(symbol="emhB", start=40000, stop=41000),
        ],
        is_rows=[],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    no_context_genes = {row["amr_gene"] for row in report
                        if row["mge_context"] == "none"}
    assert no_context_genes == {"ampC", "mexE", "emhB"}
    explained = {row["amr_gene"] for row in audit
                 if row["decision"] == "no_mge_context"}
    assert no_context_genes <= explained


def test_outputs_always_have_a_header_even_with_no_amr_genes(tmp_path):
    """An isolate with no AMR hits gets empty tables, not missing files."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[],
        is_rows=[],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert report == []
    # The audit still carries the "which inputs were empty" lines.
    assert any(row["decision"] == "input_missing" for row in audit)
    with open(tmp_path / "mobility.tsv", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    assert header == co.OUTPUT_COLUMNS


# ── Parser robustness: bad rows, old headers, other spellings ────────────────

def test_amr_row_without_coordinates_is_not_assessable(tmp_path):
    """Protein-only AMRFinderPlus output has no contig: say so, do not guess."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="NA", start=0, stop=0)],
        is_rows=[],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["mobility_tier"] == "NA"
    assert row["mobility_tier_label"] == "not_assessable"
    assert row["confidence"] == "low"
    assert "no_contig_coordinates" in audit_reasons(audit)


def test_legacy_amrfinderplus_3x_header_is_rejected_loudly(tmp_path):
    """A 3.x file would silently parse as 'no AMR genes' — stop instead."""
    legacy_header = list(AMRFINDER_HEADER)
    legacy_header[legacy_header.index("Element symbol")] = "Gene symbol"
    path = write_tsv(tmp_path / "legacy.tsv", legacy_header, [amr_row()])
    with pytest.raises(ValueError, match="3.x"):
        co.parse_amrfinder(path)


def test_missing_amrfinder_file_is_a_hard_error(tmp_path):
    """The AMR table defines the rows: without it there is nothing to report."""
    with pytest.raises(ValueError, match="required"):
        co.parse_amrfinder(str(tmp_path / "does_not_exist.tsv"))


def test_mobile_element_rows_with_unusable_coordinates_are_skipped(tmp_path):
    """One bad line must not take the whole sample down."""
    path = write_tsv(tmp_path / "is.tsv", IS_HEADER, [
        is_row(start=8000, end=9000),
        ["contig_1", "not_a_number", "9000", "+", "IS3", "IS3_1", "c", "bad", "", ""],
    ])
    elements = co.parse_mobile_elements(path)
    assert len(elements) == 1
    assert elements[0]["start"] == 8000


def test_isescan_native_column_names_are_accepted(tmp_path):
    """seqID/isBegin/isEnd and the c/p `type` column, straight from ISEScan."""
    path = write_tsv(tmp_path / "isescan.tsv",
                     ["seqID", "family", "cluster", "isBegin", "isEnd", "strand", "type"],
                     [["contig_1", "IS3", "IS3_1", "8000", "9000", "+", "c"],
                      ["contig_1", "IS6", "IS6_1", "12000", "13000", "-", "p"]])
    elements = co.parse_mobile_elements(path)
    assert [element["start"] for element in elements] == [8000, 12000]
    assert [element["complete"] for element in elements] == ["complete", "partial"]
    # No element_type column → everything is read as an insertion sequence.
    assert {element["element_type"] for element in elements} == {"insertion_sequence"}
    # ...and the parser records that the column was absent, so main() can audit it.
    assert all(not element["element_type_column_present"] for element in elements)


def test_a_table_with_no_element_type_column_is_audited(tmp_path):
    """Reading a whole table as insertion sequences is an assumption, not a fact,
    so it must leave a trace in the audit file.

    This is the documented default that lets a hand-trimmed contig/start/end
    table still run. It cannot fire in the shipped workflow — every table the
    rule passes to --is-table carries a type column — but if someone points the
    script at their own file, the audit has to say that any transposon, integron
    or ICE rows in it were demoted to plain IS.
    """
    amr_path = write_tsv(tmp_path / "amr.tsv", AMRFINDER_HEADER, [amr_row()])
    # A minimal element table: coordinates only, no type column of any spelling.
    bare_path = write_tsv(tmp_path / "bare.tsv", ["contig", "start", "end"],
                          [["contig_1", "8000", "9000"],
                           ["contig_1", "12000", "13000"]])
    length_path = write_tsv(tmp_path / "lengths.tsv", LENGTH_HEADER,
                            [["contig_1", "50000"]])
    replicon_path = write_tsv(tmp_path / "replicons.tsv", REPLICON_HEADER,
                              [["contig_1", "chromosome", "contig_1", "NA", "NA"]])
    co.main([
        "--sample", "sampleA",
        "--amrfinder", amr_path,
        "--is-table", bare_path,
        "--replicons", replicon_path,
        "--contig-lengths", length_path,
        "--out-table", str(tmp_path / "mobility.tsv"),
        "--out-audit", str(tmp_path / "audit.tsv"),
    ])
    audit = read_tsv(str(tmp_path / "audit.tsv"))

    assumed = [row for row in audit if row["decision"] == "input_assumed"]
    assert len(assumed) == 1
    assert assumed[0]["reason"] == "no_element_type_column"
    # The detail names the file and says how many rows were affected.
    assert "bare.tsv" in assumed[0]["detail"]
    assert "all 2 of its rows" in assumed[0]["detail"]


def test_a_table_that_has_an_element_type_column_is_not_audited_as_assumed(tmp_path):
    """The counterpart: the normal case must stay quiet, or the audit fills with
    a line that says nothing on every real run."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row()],
        is_rows=[is_row(start=8000, end=9000)],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    assert not [row for row in audit if row["decision"] == "input_assumed"]


def test_contig_lengths_accept_a_headerless_samtools_fai(tmp_path):
    """A samtools .fai works in place of the two-column table. The workflow
    always passes rule contig_lengths' table; this is for running the script by
    hand against an assembly that already has a samtools index."""
    fai_path = tmp_path / "contigs.fasta.fai"
    fai_path.write_text("contig_1\t50000\t12\t60\t61\ncontig_2\t4000\t51000\t60\t61\n",
                        encoding="utf-8")
    lengths = co.parse_contig_lengths(str(fai_path))
    assert lengths == {"contig_1": 50000, "contig_2": 4000}


def test_reversed_element_coordinates_are_repaired(tmp_path):
    """Here a reversed interval is swapped rather than dropped, because by this
    point the element table is someone else's output and the row still places an
    element on a contig. isescan_to_table.py, which owns the IS calls
    themselves, is the layer that drops such a record with a reason."""
    path = write_tsv(tmp_path / "is.tsv", IS_HEADER,
                     [is_row(start=9000, end=8000)])
    element = co.parse_mobile_elements(path)[0]
    assert (element["start"], element["end"]) == (8000, 9000)


# ── Regression anchor: a typical Pseudomonas intrinsic set ───────────────────
#
# Runs only when the shared fixture is present. It holds a typical Pseudomonas
# intrinsic set: five chromosomal, intrinsic-looking AMR genes (efflux pumps +
# AmpC) and nothing acquired, in a real AMRFinderPlus column layout — so the
# honest answer is five tier-1 rows. The identifiers and coordinates are invented;
# only the shape of the table and the gene symbols are real.

REAL_AMRFINDER = os.path.join(os.path.dirname(__file__), "testdata",
                              "amrfinderplus_synthetic.tsv")


@pytest.mark.skipif(not os.path.exists(REAL_AMRFINDER),
                    reason="shared testdata/amrfinderplus_synthetic.tsv not present")
def test_five_chromosomal_efflux_genes_are_five_intrinsic_candidates(tmp_path):
    out_table = str(tmp_path / "mobility.tsv")
    out_audit = str(tmp_path / "audit.tsv")
    lengths = write_tsv(tmp_path / "lengths.tsv", LENGTH_HEADER,
                        [["contig_1", "5000000"]])
    replicons = write_tsv(tmp_path / "replicons.tsv", REPLICON_HEADER,
                          [["contig_1", "chromosome", "contig_1", "NA", "NA"]])
    co.main([
        "--sample", "sampleA",
        "--amrfinder", REAL_AMRFINDER,
        "--replicons", replicons,
        "--contig-lengths", lengths,
        "--out-table", out_table,
        "--out-audit", out_audit,
    ])
    report = read_tsv(out_table)
    assert len(report) == 5
    assert {row["amr_gene"] for row in report} == {"emhC", "emhB", "mexE",
                                                   "aac(6')", "ampC"}
    assert {row["mobility_tier"] for row in report} == {"1"}
    assert {row["replicon"] for row in report} == {"chromosome"}
    # No IS table was supplied at all, so none of these may claim high confidence.
    assert {row["confidence"] for row in report} == {"medium"}


# ── The ICE/IME element's own verdict must reach the AMR row ─────────────────
#
# conjscan_to_ice.py already decides whether a candidate's machinery is intact,
# whether it straddles a contig break, and what confidence it deserves. Those
# judgements used to be computed and then dropped here, so an AMR gene sitting in
# a half-broken, contig-spanning element was still reported as tier 6 at high
# confidence — the strongest claim the module can make, resting on an element the
# module itself had flagged as doubtful. These tests pin that shut.


def test_degraded_ice_machinery_caps_the_genes_confidence(tmp_path):
    """A decayed ICE must not yield a high-confidence self-transmissible call."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="tetM", start=10000, stop=11000)],
        ice_rows=[ice_row(machinery_intact="FALSE",
                          degraded_reason="low_system_wholeness",
                          mobility="self-transmissible - machinery incomplete",
                          confidence="medium")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"          # the tier itself is still right
    assert row["confidence"] != "high"          # but the certainty is not
    assert "mge_machinery_not_intact" in audit_reasons(audit)


def test_ice_spanning_contigs_is_capped_at_low_and_says_so(tmp_path):
    """Phase 6 rule: spanning contigs caps at low, whatever else is true.

    The generic cross-contig detector cannot see this case — an ICE id embeds its
    contig and each element is one row — so the element's own flag is the only
    evidence there is.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="tetM", start=10000, stop=11000)],
        ice_rows=[ice_row(spans_contigs="TRUE", confidence="low")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["confidence"] == "low"
    assert row["spans_contigs"] == "yes"        # must not claim "no"
    assert "mge_spans_contigs" in audit_reasons(audit)


def test_a_clean_intact_ice_still_earns_high_confidence(tmp_path):
    """The counterpart: the caps must not fire on a good element."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="tetM", start=10000, stop=11000)],
        ice_rows=[ice_row()],                   # intact, single contig, high
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"
    assert row["mobility_tier_label"] == "predicted_self_transmissible"
    assert row["confidence"] == "high"
    assert row["spans_contigs"] == "no"


# pytest runs this test once for each value in the list (parametrize). The two
# values are the two spellings a replicon table can hold for a plasmid with no
# conjugation genes, relaxase or oriT: "non_mobilisable" is what
# platon_replicons.py writes, and "non-mobilisable" is what replicon tables made
# by earlier releases hold. colocalise.py must read both as the same value
# (PLASMID_MOBILITY_SYNONYMS).
@pytest.mark.parametrize("written_mobility", ["non_mobilisable", "non-mobilisable"])
def test_a_non_mobilisable_plasmid_is_not_labelled_mobilisable(tmp_path, written_mobility):
    """Tier 5 is 'on a plasmid'; its generic label must not contradict the typing.

    The gene IS acquired (that is the regulatory question), so the tier stays 5,
    but calling a plasmid we just typed non-mobilisable "mobilisable_needs_helper"
    contradicts our own evidence in the column most people read.

    Both spellings of the value in the replicon row (see the comment above)
    must give tier 5 with the label on_plasmid_typed_non_mobilisable.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        replicon_rows=[["contig_1", "plasmid", "p1", written_mobility,
                        "no mobility genes detected by Platon"]],
        length_rows=(("contig_1", 50000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "5"
    assert row["mobility_tier_label"] != "mobilisable_needs_helper"
    assert row["mobility_tier_label"] == "on_plasmid_typed_non_mobilisable"
    assert "plasmid_typed_non_mobilisable" in audit_reasons(audit)


def test_an_is_partly_overlapping_the_gene_is_not_reported_as_clean_context(tmp_path):
    """Below the disruption threshold, an overlapping IS used to vanish entirely.

    It is not a disruption call, and the nearest-IS search skips anything that
    overlaps, so the row read "intrinsic candidate, nothing nearby" at high
    confidence while an IS was physically sitting on the gene.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],          # 1001 bp gene
        is_rows=[is_row(start=9800, end=10200)],              # ~20% overlap
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "no"     # correctly NOT a disruption call
    assert int(row["is_amr_overlap_bp"]) > 0    # the overlap is still measured
    assert row["confidence"] != "high"          # but the context is not clean
    assert "is_partially_overlaps_amr_gene" in audit_reasons(audit)


# ── "Nothing found" must never mean "did not look" ───────────────────────────
#
# Four real defects, one test each: an element type nobody had mapped, a
# nearest-element scan that looked only at insertion sequences, a confidence
# check satisfied by rows from the wrong table, and an audit line that claimed
# more had been checked than was. The first three all ended the same way — a
# gene reported as an intrinsic candidate at high confidence while the evidence
# against that sat unread in an input file.


def test_an_ice_row_does_not_stand_in_for_missing_is_calls(tmp_path):
    """One ICE row used to make the module believe ISEScan had run.

    ISEScan legitimately writes nothing when a genome has no IS, so the module
    caps confidence when no IS calls exist. That check counted the POOLED rows of
    both element tables, so a single unrelated ICE row silently satisfied it and
    the same genome jumped from medium to high confidence on identical IS
    evidence (none).
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        is_rows=[],                                   # ISEScan found no IS
        ice_rows=[ice_row(start=400000, end=420000)],  # unrelated, far away
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 500000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "1"
    assert row["confidence"] != "high"
    assert "no_is_calls_available" in audit_reasons(audit)


def test_a_gene_inside_a_conjugative_region_is_not_an_intrinsic_candidate(tmp_path):
    """conjugative_region / genomic_island were unrecognised and vanished.

    They deliberately do not raise the tier (the Phase 4 rules — a conjugative
    region with no integrase has no established boundaries). But being unmapped
    made them invisible to every test, so the gene came back "intrinsic candidate,
    high confidence" with a contradictory "unrecognised element_type" audit line.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        ice_rows=[ice_row(start=5000, end=25000, mge_id="REGION_1",
                          element_type="conjugative_region",
                          mobility="conjugative region, boundaries not established")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "1"              # correctly NOT raised
    assert row["mge_context"] == "conjugative_region"
    assert row["mge_id"] == "REGION_1"
    assert row["confidence"] != "high"
    assert "inside_context_only_element" in audit_reasons(audit)


def test_a_gene_inside_an_aice_is_context_only_and_correctly_described(tmp_path):
    """The first test of the AICE branch — there were none until now.

    An AICE (actinomycete integrative and conjugative element, from the ICEscan
    model set) integrates into the chromosome like an ICE and does transfer into
    another cell, but as double-stranded DNA through an FtsK/SpoIIIE-family
    translocase, with no relaxase and no mating-pair apparatus. Tiers 5 and 6 are
    defined by that machinery, so neither describes it and the tier stays at 1 —
    the same context-only handling a conjugative region and a genomic island get.

    The rest of the test is about the sentence, because a wrong explanation in
    the audit is worse than none. The old shared wording told AICE rows that "a
    conjugative region without an integrase has no established boundaries" — an
    AICE is not one, and has an integrase by definition — called it "a aice", and
    said the gene was not mobilisable, which is the one thing an AICE certainly
    is.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        ice_rows=[ice_row(start=5000, end=25000, mge_id="AICE_1",
                          mge_name="NA", element_type="aice",
                          mobility=("predicted transferable as double-stranded DNA; "
                                    "not on the conjugation mobility ladder"),
                          has_relaxase="FALSE", has_t4ss="FALSE", has_t4cp="FALSE",
                          relaxase_type="NA", mpf_type="NA",
                          mpf_typed_system="FALSE")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "1"          # never 5 or 6: no conjugation machinery
    assert row["mge_context"] == "aice"
    assert row["mge_id"] == "AICE_1"
    assert row["confidence"] != "high"
    assert "inside_context_only_element" in audit_reasons(audit)

    detail = [line["detail"] for line in audit
              if line["reason"] == "inside_context_only_element"][0]
    assert "an AICE" in detail                  # the article, and the usual spelling
    assert "a aice" not in detail
    assert "conjugative region" not in detail   # it is not one, and has an integrase
    assert "does transfer" in detail            # it moves; the ladder just cannot score it
    assert "not enough to call it mobilisable" not in detail


def test_a_gene_just_outside_an_ime_is_reported_with_its_distance(tmp_path):
    """The nearest-element scan was insertion-sequence-only.

    The interval an ICE/IME carries is the span of its machinery genes, not a
    resolved boundary, so a gene sitting just outside it may still be carried by
    the element. It used to read "intrinsic candidate, nothing nearby".
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        ice_rows=[ice_row(start=13000, end=33000, mge_id="IME_9",
                          element_type="ime")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "1"
    assert row["mge_id"] == "IME_9"
    assert int(row["distance_bp"]) > 0              # the measured gap is reported
    assert row["confidence"] != "high"
    assert "near_but_outside_element_machinery_span" in audit_reasons(audit)


def test_the_no_context_audit_line_only_claims_what_was_checked(tmp_path):
    """It said "no mobile element on this contig" having checked only IS calls."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        is_rows=[is_row(start=300000, end=301000)],   # far away, so no context
        ice_rows=[ice_row(start=400000, end=420000, mge_id="ICE_FAR")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 500000),),
    )
    reasons = audit_reasons(audit)
    assert "no_mobile_element_on_this_contig" not in reasons


# ── The IS-into-gene architecture, as the data really shows it ───────────────
#
# The tidy version of an insertion — an IS overlapping half the coding sequence —
# is not what arrives. AMRFinderPlus reports only the surviving fragment, so the
# gene's coordinates STOP where the IS begins and the two features barely
# overlap. Reading that geometry as "IS upstream of an intact gene" inverts the
# conclusion: expression raised, rather than gene destroyed.


def test_an_is_abutting_a_partial_hit_is_called_inactivation_not_expression(tmp_path):
    """The canonical architecture the >=50% overlap test could never catch.

    When an IS lands in a resistance gene, AMRFinderPlus reports only the
    surviving fragment, so the gene's coordinates STOP where the IS starts and the
    overlap is ~0. The case modelled here is a PARTIALX
    aac(3)-IIa fragment with an IS26 flush against its upstream side. This used to
    come out as tier 2 "expression modulation" — the opposite conclusion (gene
    working harder) from the true one (gene broken).
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="aac(3)-IIa", start=10000, stop=10450,
                          strand="-", method="PARTIALX")],
        is_rows=[is_row(start=10451, end=11670, strand="-", family="IS6",
                        cluster="IS6_1", is_id="IS26_a")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "yes"
    assert row["mobility_tier"] != "2"          # NOT expression modulation
    assert "is_abuts_partial_amr_hit_likely_inactivation" in audit_reasons(audit)


def test_a_partial_hit_truncated_by_the_contig_end_is_not_called_inactivation(tmp_path):
    """The guard: AMRFinderPlus says when the ASSEMBLY, not an IS, did the
    cutting."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="aac(3)-IIa", start=10000, stop=10450,
                          strand="-", method="PARTIAL_CONTIG_END")],
        is_rows=[is_row(start=10451, end=11670, strand="-", family="IS6")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "no"
    assert "is_abuts_partial_amr_hit_likely_inactivation" not in audit_reasons(audit)


def test_a_contig_end_hit_with_low_coverage_is_not_called_inactivation(tmp_path):
    """The same guard, at the coverage a real contig-end hit always has.

    AMRFinderPlus only calls a hit PARTIAL_CONTIG_END when it covers under 90%
    of its reference, so every real one also has a low coverage. Modelled here:
    a PARTIAL_CONTIG_ENDX aac(3)-IIa fragment at 62.5% coverage that runs off
    the start of its contig, with an IS26 flush against its other end. The
    contig end cut this gene short, not the IS, so it must not be flagged as
    inactivation, and the IS stays available to the other context tests.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="aac(3)-IIa", start=1, stop=450, strand="-",
                          method="PARTIAL_CONTIG_ENDX", coverage="62.50")],
        is_rows=[is_row(start=451, end=1670, strand="-", family="IS6",
                        cluster="IS6_1", is_id="IS26_a")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "no"
    assert "is_abuts_partial_amr_hit_likely_inactivation" not in audit_reasons(audit)
    # The IS26 sits upstream of this minus-strand gene and on its strand, so once
    # the gene is not called broken the IS is read as a possible promoter (tier
    # 2), as it would be next to any other gene.
    assert row["mobility_tier"] == "2"
    assert row["mge_id"] == "IS26_a"
    # The contig end is still reported, and still caps the row at low.
    assert row["amr_partial_at_contig_end"] == "yes"
    assert row["confidence"] == "low"


def test_an_is_abutting_a_low_coverage_hit_is_called_inactivation(tmp_path):
    """Coverage alone still marks a fragment when the method does not say
    PARTIAL: an HMM hit covering 61.5% of its reference, flush against an IS26,
    in the middle of its contig. The contig-end guard must not switch this
    signal off.
    """
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="bla", start=10000, stop=10450, strand="-",
                          method="HMM", coverage="61.48")],
        is_rows=[is_row(start=10451, end=11670, strand="-", family="IS6",
                        cluster="IS6_1", is_id="IS26_a")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "yes"
    assert row["mobility_tier"] != "2"          # NOT expression modulation
    assert "is_abuts_partial_amr_hit_likely_inactivation" in audit_reasons(audit)


def test_the_contig_end_guard_wins_over_the_coverage_test():
    """find_truncating_abutting_is called directly, on the three cases that
    decide it. One IS starts right after the end of each hit (a 0 bp gap)."""
    flush_is = [{"id": "IS26_a", "start": 451, "end": 1670}]

    # Cut short by the contig end: excluded, even at a low coverage.
    contig_end_hit = {"start": 1, "end": 450, "method": "PARTIAL_CONTIG_ENDX",
                      "pct_coverage": "62.50"}
    assert co.find_truncating_abutting_is(contig_end_hit, flush_is) == (None, None, None)

    # Truncated inside the contig: the IS is found, 0 bp from the hit's end.
    internal_partial = {"start": 1, "end": 450, "method": "PARTIALX",
                        "pct_coverage": "62.50"}
    element, gap, which_end = co.find_truncating_abutting_is(internal_partial, flush_is)
    assert (element["id"], gap, which_end) == ("IS26_a", 0, "end")

    # Low coverage with a method that does not say PARTIAL: still a fragment.
    low_coverage_hmm = {"start": 1, "end": 450, "method": "HMM",
                        "pct_coverage": "61.48"}
    element, gap, which_end = co.find_truncating_abutting_is(low_coverage_hmm, flush_is)
    assert (element["id"], gap, which_end) == ("IS26_a", 0, "end")


def test_a_complete_gene_next_to_an_is_is_still_ordinary_context(tmp_path):
    """The other guard: a full-coverage hit beside an IS is not an inactivation."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000, strand="-", method="EXACTX")],
        is_rows=[is_row(start=11001, end=12200, strand="-", family="IS6")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["is_inside_amr_cds"] == "no"
    assert "is_abuts_partial_amr_hit_likely_inactivation" not in audit_reasons(audit)


# ── Plasmid mobility: Platon COUNTS genes, CONJscan TYPES them ───────────────
#
# Platon decides the tier (it is the replicon-level call). CONJscan corroborates
# or contradicts it, which moves the CONFIDENCE and gets named in the row. The
# motivating real case: K. pneumoniae ATCC BAA-2146 plasmid pNDM-US, where
# Platon counted 8 conjugation hits and CONJscan independently typed a complete
# F-type system with a MOBH relaxase — yet blaNDM-1 was still reported at medium
# confidence with an audit line claiming the apparatus "was not verified".


def test_verified_machinery_lets_a_conjugative_plasmid_keep_high_confidence(tmp_path):
    """The blaNDM-1 case: Platon says conjugative AND CONJscan typed a complete
    system on the same contig, so the count-based caveat does not apply."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", symbol="blaNDM-1", start=3000, stop=4000)],
        ice_rows=[ice_row(contig="contig_7", start=40000, end=70000,
                          mge_id="REGION_1", element_type="conjugative_region",
                          relaxase_type="MOBH", mpf_type="F",
                          has_relaxase="TRUE", mpf_typed_system="TRUE",
                          machinery_intact="TRUE")],
        replicon_rows=[["contig_7", "plasmid", "pNDM", "conjugative",
                        "conjugation=8;mobilization=1;oriT=1"]],
        length_rows=(("contig_7", 140000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"
    assert row["mobility_tier_label"] == "predicted_self_transmissible"
    assert row["confidence"] == "high"
    assert "plasmid_conjugation_machinery_verified" in audit_reasons(audit)
    # And the old, now-false caveat must NOT be emitted.
    assert "plasmid_conjugation_from_hit_counts_only" not in audit_reasons(audit)


def test_the_machinery_is_named_in_the_deliverable(tmp_path):
    """The table reports relaxase_type / mpf_type / machinery_intact,
    so a reader can see WHICH machinery justifies the claim without opening the
    ICE file. machinery_source says whether it surrounds the gene or merely
    shares the replicon."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", symbol="blaNDM-1", start=3000, stop=4000)],
        ice_rows=[ice_row(contig="contig_7", start=40000, end=70000,
                          mge_id="REGION_1", element_type="conjugative_region",
                          relaxase_type="MOBH", mpf_type="F")],
        replicon_rows=[["contig_7", "plasmid", "pNDM", "conjugative", "conjugation=8"]],
        length_rows=(("contig_7", 140000),),
    )
    row = report[0]
    assert row["relaxase_type"] == "MOBH"
    assert row["mpf_type"] == "F"
    assert row["machinery_intact"] == "yes"
    # The gene is NOT inside the element — the machinery is elsewhere on the
    # same plasmid — and the row must say so rather than imply containment.
    assert row["machinery_source"].startswith("same_replicon:")


def test_no_typed_machinery_keeps_the_count_based_cap(tmp_path):
    """Platon says conjugative but CONJscan typed nothing: the original caveat is
    still correct and must still fire."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", symbol="blaKPC-3", start=3000, stop=4000)],
        replicon_rows=[["contig_7", "plasmid", "pKPC", "conjugative", "conjugation=1"]],
        length_rows=(("contig_7", 90000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"
    assert row["confidence"] == "medium"
    assert "plasmid_conjugation_from_hit_counts_only" in audit_reasons(audit)
    assert row["relaxase_type"] == "NA"


def test_degraded_machinery_does_not_count_as_verified(tmp_path):
    """A truncated system is exactly what the ICE step flags as degraded; it must
    not be accepted as proof of a working apparatus."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", symbol="blaNDM-1", start=3000, stop=4000)],
        ice_rows=[ice_row(contig="contig_7", start=40000, end=70000,
                          mge_id="REGION_1", element_type="conjugative_region",
                          machinery_intact="FALSE", degraded_reason="truncated_core_hit")],
        replicon_rows=[["contig_7", "plasmid", "pNDM", "conjugative", "conjugation=8"]],
        length_rows=(("contig_7", 140000),),
    )
    row = report[0]
    assert row["confidence"] == "medium"
    assert "plasmid_conjugation_from_hit_counts_only" in audit_reasons(audit)
    assert row["machinery_intact"] == "no"


def test_relaxase_only_is_not_a_complete_system(tmp_path):
    """MOBC alone (the real pHg case) is a relaxase with no mating apparatus —
    mobilisable at best, and certainly not proof of self-transmissibility."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", symbol="blaOXA-1", start=3000, stop=4000)],
        ice_rows=[ice_row(contig="contig_7", start=40000, end=70000,
                          mge_id="REGION_1", element_type="conjugative_region",
                          has_relaxase="TRUE", relaxase_type="MOBC",
                          has_t4ss="FALSE", mpf_typed_system="FALSE", mpf_type="NA")],
        replicon_rows=[["contig_7", "plasmid", "pHg", "conjugative", "conjugation=2"]],
        length_rows=(("contig_7", 90000),),
    )
    row = report[0]
    assert row["confidence"] == "medium"
    assert "plasmid_conjugation_from_hit_counts_only" in audit_reasons(audit)


def test_tools_disagreeing_about_plasmid_mobility_is_flagged_not_promoted(tmp_path):
    """CONJscan typed a complete system but Platon did not call the plasmid
    conjugative. The tier follows Platon and is NOT quietly promoted, but the
    conflict is reported and the confidence drops — one of the two is wrong and
    we cannot say which."""
    report, audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(contig="contig_7", symbol="blaCTX-M-15", start=3000, stop=4000)],
        ice_rows=[ice_row(contig="contig_7", start=40000, end=70000,
                          mge_id="REGION_1", element_type="conjugative_region",
                          relaxase_type="MOBH", mpf_type="F")],
        replicon_rows=[["contig_7", "plasmid", "pX", "mobilisable", "mobilization=1"]],
        length_rows=(("contig_7", 90000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "5"          # NOT promoted to 6
    assert row["confidence"] != "high"
    assert "conjscan_typed_system_but_platon_did_not" in audit_reasons(audit)


def test_a_containing_ice_supplies_the_machinery_fields_directly(tmp_path):
    """When the gene sits INSIDE an ICE, that element is the more specific
    source and must be preferred over anything else on the replicon."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(symbol="tetM", start=10000, stop=11000)],
        ice_rows=[ice_row(start=5000, end=25000, mge_id="ICE_1",
                          relaxase_type="MOBQ", mpf_type="T")],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
        length_rows=(("contig_1", 200000),),
    )
    row = report[0]
    assert row["mobility_tier"] == "6"
    assert row["relaxase_type"] == "MOBQ"
    assert row["mpf_type"] == "T"
    assert row["machinery_source"].startswith("containing_element:")


def test_machinery_columns_stay_NA_when_there_is_no_machinery(tmp_path):
    """An ordinary chromosomal gene must not acquire machinery fields from
    nowhere — absence of evidence has to look like absence."""
    report, _audit = run_colocalise(
        tmp_path,
        amr_rows=[amr_row(start=10000, stop=11000)],
        replicon_rows=[["contig_1", "chromosome", "contig_1", "NA", "NA"]],
    )
    row = report[0]
    assert row["relaxase_type"] == "NA"
    assert row["mpf_type"] == "NA"
    assert row["machinery_intact"] == "NA"
    assert row["machinery_source"] == "NA"
