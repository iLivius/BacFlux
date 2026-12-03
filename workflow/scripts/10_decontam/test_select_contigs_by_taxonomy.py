#!/usr/bin/env python3
"""Unit tests for workflow/scripts/10_decontam/select_contigs_by_taxonomy.py.

The script under test decides which assembly contigs belong to the isolate and
which are contamination, so a mistake here removes genome or keeps a
contaminant before anything else runs. These tests cover the parts that pick a
genus:

  * the auto vote, on base pairs (auto_vote: bp, the default) and on contig
    counts (auto_vote: contigs), in which contigs BLAST could not place
    ("no-hit") never take part, whatever discard_no_hit says;
  * what happens to unplaced contigs when discard_no_hit is not given;
  * the genus written to the kept-genus file, which Bakta receives as the
    organism name;
  * the composition report's line shape;
  * --check-only, the hybrid second screen: its mode is not replaced by a
    sample's override row, and removing every contig does not stop the run;
  * a stop after the files are written (no contig kept; the two inputs do not
    describe the same assembly): the audit table and the composition report
    are copied into the log first, because Snakemake deletes the outputs of a
    failed job, and the message begins with [BacFlux] and names the log;
  * mode include with no genus to keep for this sample (an
    include_genera_by_sample or sample_overrides file that leaves it out): the
    run stops with a [BacFlux] message that names the sample and says where
    to give a genus;
  * the warning about several genera each holding 5% of the assembly, which
    does not count unplaced contigs ("no-hit") as a genus.

No tools and no databases: a made-up BlobTools table and FASTA are written to a
temporary folder and the script is run on them, the way rule select_contigs
runs it.

Run either way:
    pytest workflow/scripts/10_decontam/test_select_contigs_by_taxonomy.py
    python workflow/scripts/10_decontam/test_select_contigs_by_taxonomy.py
"""

import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest

# Import the module under test regardless of where the runner starts from.
import select_contigs_by_taxonomy as sel  # noqa: E402

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "select_contigs_by_taxonomy.py")


# ── A made-up assembly: one long chromosome, three short plasmids ────────────
# The shape of a closed long-read genome. BLAST assigns the chromosome to
# GenusK and the three plasmids to GenusE, so the two votes disagree:
#   by bp:      GenusK 5,000 bp  vs  GenusE 3 x 100 = 300 bp   -> GenusK
#   by contigs: GenusK 1 contig  vs  GenusE 3 contigs          -> GenusE
CONTIGS = {
    "chrom_1": ("GenusK", 5000),
    "plasmid_1": ("GenusE", 100),
    "plasmid_2": ("GenusE", 100),
    "plasmid_3": ("GenusE", 100),
}


def blobtools_row(contig, genus):
    """One line of a `blobtools view --rank all` table: the contig name in
    column 1 and the genus in column 22. The other columns are filler, because
    the selector reads only those two."""
    fields = ["0"] * 24
    fields[0] = contig
    fields[21] = genus
    return "\t".join(fields)


def write_inputs(folder, contigs):
    """Write the BlobTools table and the FASTA for a {name: (genus, length)}
    dict, and return their two paths."""
    table = os.path.join(folder, "bestscore.table.txt")
    fasta = os.path.join(folder, "contigs.fasta")
    with open(table, "w", encoding="utf-8") as handle:
        handle.write("# name\tlength\t...\n")
        for name, (genus, _) in contigs.items():
            handle.write(blobtools_row(name, genus) + "\n")
    with open(fasta, "w", encoding="utf-8") as handle:
        for name, (_, length) in contigs.items():
            handle.write(f">{name} length={length}\n{'A' * length}\n")
    return table, fasta


def run_selector(folder, contigs, extra_args):
    """Run the script as rule select_contigs does and return the output paths
    plus the completed process, so a test can read whichever file it checks."""
    table, fasta = write_inputs(folder, contigs)
    out = {
        "list": os.path.join(folder, "contigs.list"),
        "fasta": os.path.join(folder, "kept.fasta"),
        "composition": os.path.join(folder, "composition.txt"),
        "decisions": os.path.join(folder, "decisions.tsv"),
        "kept_genus": os.path.join(folder, "kept_genus.txt"),
    }
    command = [
        sys.executable, SCRIPT,
        "--bestscore", table,
        "--contigs", fasta,
        "--sample", "SAMPLE1",
        "--output-list", out["list"],
        "--output-fasta", out["fasta"],
        "--composition", out["composition"],
        "--decisions", out["decisions"],
    ] + extra_args
    out["process"] = subprocess.run(command, capture_output=True, text=True)
    return out


def read_text(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


# ── The vote itself ──────────────────────────────────────────────────────────

class TestChooseAutoGenus(unittest.TestCase):

    def test_largest_vote_wins(self):
        # The same function serves both votes; only the numbers differ.
        self.assertEqual(sel.choose_auto_genus({"GenusK": 5000, "GenusE": 300}), "GenusK")
        self.assertEqual(sel.choose_auto_genus({"GenusK": 1, "GenusE": 3}), "GenusE")

    def test_exact_tie_goes_to_the_alphabetically_first_genus(self):
        # Ties are broken by name only so that the same input always gives the
        # same answer.
        self.assertEqual(sel.choose_auto_genus({"Zeta": 10, "Alpha": 10}), "Alpha")

    def test_no_hit_never_wins(self):
        # Unplaced contigs never vote, however much of the assembly they hold.
        votes = {"no-hit": 9000, "GenusK": 10}
        self.assertEqual(sel.choose_auto_genus(votes), "GenusK")

    def test_nothing_to_vote_for(self):
        self.assertIsNone(sel.choose_auto_genus({}))
        self.assertIsNone(sel.choose_auto_genus({"no-hit": 5}))


class TestChooseLabelGenus(unittest.TestCase):

    def test_no_hit_never_names_the_genome(self):
        self.assertEqual(sel.choose_label_genus({"no-hit": 9000, "GenusK": 10}), "GenusK")

    def test_only_no_hit_kept_gives_no_name(self):
        self.assertIsNone(sel.choose_label_genus({"no-hit": 9000}))


# ── The whole script, the way the rule runs it ───────────────────────────────

class TestSelectorRun(unittest.TestCase):

    def setUp(self):
        # unittest (and pytest, which runs these tests the same way) calls setUp
        # before each test of this class. It makes a new, empty folder in the
        # system's temporary folder (TMPDIR when it is set, otherwise usually
        # /tmp). The test writes its made-up BlobTools table and FASTA there
        # (write_inputs), and the selector writes its output files next to them.
        # addCleanup hands unittest a job to do when the test ends, passed or
        # failed: here, deleting the folder with everything in it. So a test run
        # leaves no folders behind. The bacflux_test_ prefix makes a folder that
        # a killed run could not delete easy to recognise.
        scratch = tempfile.TemporaryDirectory(prefix="bacflux_test_")
        self.addCleanup(scratch.cleanup)
        self.folder = scratch.name

    def test_bp_vote_keeps_the_chromosome(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "auto", "--auto-vote", "bp",
                                                  "--kept-genus", os.path.join(self.folder, "kept_genus.txt")])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertEqual(read_text(out["list"]).split(), ["chrom_1"])
        self.assertEqual(read_text(out["kept_genus"]), "GenusK\n")

    def test_bp_is_the_default_vote(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "auto",
                                                  "--kept-genus", os.path.join(self.folder, "kept_genus.txt")])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertEqual(read_text(out["list"]).split(), ["chrom_1"])

    def test_contigs_vote_keeps_the_majority_of_contigs(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "auto", "--auto-vote", "contigs",
                                                  "--kept-genus", os.path.join(self.folder, "kept_genus.txt")])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertEqual(read_text(out["list"]).split(), ["plasmid_1", "plasmid_2", "plasmid_3"])
        self.assertEqual(read_text(out["kept_genus"]), "GenusE\n")

    def test_composition_lines_carry_bp_and_contig_shares(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "auto"])
        lines = read_text(out["composition"]).splitlines()
        # Sorted by bp share: 5,000 of 5,300 bp is 0.94; 1 of 4 contigs is 0.25.
        self.assertEqual(lines[0], "GenusK: bp 0.94  contigs 0.25")
        self.assertEqual(lines[1], "GenusE: bp 0.06  contigs 0.75")

    def test_mode_off_names_the_genus_holding_most_bp(self):
        # Mode off keeps everything; the name is the kept genus with most bp.
        out = run_selector(self.folder, CONTIGS, ["--mode", "off",
                                                  "--kept-genus", os.path.join(self.folder, "kept_genus.txt")])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertEqual(len(read_text(out["list"]).split()), 4)
        self.assertEqual(read_text(out["kept_genus"]), "GenusK\n")

    def test_all_no_hit_kept_writes_an_empty_genus_file(self):
        # When BLAST placed nothing and nothing is filtered, there is no genus
        # to give Bakta: the file exists and is empty.
        unplaced = {"contig_1": ("no-hit", 500), "contig_2": ("no-hit", 400)}
        out = run_selector(self.folder, unplaced, ["--mode", "off",
                                                   "--kept-genus", os.path.join(self.folder, "kept_genus.txt")])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertEqual(read_text(out["kept_genus"]), "")

    def test_kept_genus_file_is_optional(self):
        # The long-read final screen runs the script without --kept-genus.
        out = run_selector(self.folder, CONTIGS, ["--mode", "off"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertFalse(os.path.exists(out["kept_genus"]))

    def test_unplaced_contigs_go_when_discard_no_hit_is_not_given(self):
        # Without --discard-no-hit the script removes contigs BLAST could not
        # place, as the workflow does when the config leaves discard_no_hit out.
        # Shown in exclude mode, the one policy that would keep such a contig
        # with --discard-no-hit false.
        contigs = dict(CONTIGS, small_1=("no-hit", 50))
        out = run_selector(self.folder, contigs, ["--mode", "exclude", "--exclude-genera", "GenusZ"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertIn("small_1\tno-hit\tremove\tdiscarded_no_hit", read_text(out["decisions"]))
        self.assertNotIn("small_1", read_text(out["list"]).split())

    def test_unplaced_contigs_never_win_the_vote_even_with_discard_no_hit_false(self):
        # The unplaced contigs hold most of the assembly (6,000 of 11,300 bp), and
        # with discard_no_hit false they are judged by the policy like any other
        # contig. They still cannot win the vote: GenusK, the largest placed
        # genus, is kept, names the genome, and the unplaced contigs are removed
        # because they are not GenusK.
        contigs = dict(CONTIGS, unplaced_1=("no-hit", 3000), unplaced_2=("no-hit", 3000))
        out = run_selector(self.folder, contigs, ["--mode", "auto", "--discard-no-hit", "false",
                                                  "--kept-genus", os.path.join(self.folder, "kept_genus.txt")])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertEqual(read_text(out["list"]).split(), ["chrom_1"])
        self.assertIn("unplaced_1\tno-hit\tremove\tnot_auto_genus:GenusK", read_text(out["decisions"]))
        self.assertEqual(read_text(out["kept_genus"]), "GenusK\n")

    def test_auto_stops_when_no_contig_is_placed(self):
        # With every contig unplaced there is no genus to vote for: auto keeps
        # nothing (reason auto_no_genus), and the script stops rather than hand an
        # empty assembly to the steps after it.
        unplaced = {"contig_1": ("no-hit", 500), "contig_2": ("no-hit", 400)}
        out = run_selector(self.folder, unplaced, ["--mode", "auto", "--discard-no-hit", "false"])
        self.assertNotEqual(out["process"].returncode, 0)
        self.assertIn("no contigs were kept", out["process"].stderr)
        self.assertIn("contig_1\tno-hit\tremove\tauto_no_genus", read_text(out["decisions"]))

    def test_unplaced_contigs_outweighing_the_kept_genus_are_announced(self):
        # 6,000 bp unplaced against 5,000 bp of GenusK, the genus auto keeps: the
        # log warns, with discard_no_hit true or false, since the unplaced contigs
        # go either way.
        contigs = dict(CONTIGS, unplaced_1=("no-hit", 3000), unplaced_2=("no-hit", 3000))
        for discard in ("true", "false"):
            with self.subTest(discard_no_hit=discard):
                out = run_selector(self.folder, contigs, ["--mode", "auto", "--discard-no-hit", discard])
                self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
                self.assertIn("WARNING: contigs BLAST could not place hold more of this assembly "
                              "than GenusK", out["process"].stdout)
                self.assertIn("share by bp: no-hit 0.53, GenusK 0.44", out["process"].stdout)

    def test_a_few_unplaced_contigs_are_not_announced(self):
        # 50 bp unplaced against 5,000 bp of GenusK: the usual case, no warning.
        contigs = dict(CONTIGS, small_1=("no-hit", 50))
        out = run_selector(self.folder, contigs, ["--mode", "auto"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertNotIn("could not place hold more", out["process"].stdout)


# ── The hybrid second screen: --check-only ───────────────────────────────────
# Rule screen_final_contigs runs the selector as a check on the delivered genome.
# Its mode is parameters.decontamination.long_read_mode, and nothing it decides
# may change the genome or stop the run.

def write_override(folder, row):
    """Write a one-sample override table: header, then the given row."""
    path = os.path.join(folder, "overrides.tsv")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("sample\tmode\tinclude_genera\texclude_genera\tdiscard_no_hit\n")
        handle.write(row + "\n")
    return path


class TestCheckOnly(unittest.TestCase):

    def setUp(self):
        # A new, empty folder for each test of this class, deleted with
        # everything in it when the test ends, passed or failed (explained at
        # TestSelectorRun.setUp above).
        scratch = tempfile.TemporaryDirectory(prefix="bacflux_test_")
        self.addCleanup(scratch.cleanup)
        self.folder = scratch.name

    def test_override_row_sets_the_mode_of_a_normal_screen(self):
        # The first screen follows the sample's row: include GenusE keeps the
        # three plasmids and removes the chromosome.
        overrides = write_override(self.folder, "SAMPLE1\tinclude\tGenusE\t\t")
        out = run_selector(self.folder, CONTIGS, ["--mode", "off", "--sample-overrides", overrides])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertIn("decontamination mode: include", out["process"].stdout)
        self.assertNotIn("chrom_1", read_text(out["list"]).split())

    def test_check_only_keeps_the_given_mode_over_an_override_row(self):
        # The same row, but as the second screen: the mode stays the one given
        # with --mode (here off), so every contig reads keep.
        overrides = write_override(self.folder, "SAMPLE1\tinclude\tGenusE\t\t")
        out = run_selector(self.folder, CONTIGS, ["--mode", "off", "--sample-overrides", overrides,
                                                  "--check-only"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertIn("decontamination mode: off", out["process"].stdout)
        self.assertNotIn("\tremove\t", read_text(out["decisions"]))

    def test_check_only_still_uses_the_override_genus_list(self):
        # The row's genus list applies to the check as it does to the first
        # screen; only its mode is ignored. With --mode include the row's GenusE
        # is the list, so the chromosome reads remove.
        overrides = write_override(self.folder, "SAMPLE1\tauto\tGenusE\t\t")
        out = run_selector(self.folder, CONTIGS, ["--mode", "include", "--include-genera", "GenusK",
                                                  "--sample-overrides", overrides, "--check-only"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertIn("chrom_1\tGenusK\tremove", read_text(out["decisions"]))

    def test_normal_screen_stops_when_every_contig_would_go(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "include", "--include-genera", "GenusZ"])
        self.assertNotEqual(out["process"].returncode, 0)
        self.assertIn("no contigs were kept", out["process"].stderr)

    def test_check_only_still_uses_the_override_discard_no_hit(self):
        # The row's discard_no_hit applies to the check too: with the run-wide
        # value false and the row's true, an unplaced contig reads remove.
        contigs = dict(CONTIGS, small_1=("no-hit", 50))
        overrides = write_override(self.folder, "SAMPLE1\t\t\t\ttrue")
        out = run_selector(self.folder, contigs, ["--mode", "exclude", "--discard-no-hit", "false",
                                                  "--sample-overrides", overrides, "--check-only"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertIn("small_1\tno-hit\tremove\tdiscarded_no_hit", read_text(out["decisions"]))

    def test_check_only_log_says_what_the_policy_would_do(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "include", "--include-genera", "GenusZ",
                                                  "--check-only"])
        self.assertIn("this policy would discard", out["process"].stdout)
        self.assertIn("Would keep 0 of 4", out["process"].stdout)
        self.assertNotIn("decontamination is discarding", out["process"].stdout)

    def test_inputs_that_do_not_match_still_stop_a_check(self):
        # No BlobTools contig is in the FASTA: a wiring problem, not a verdict.
        table, _ = write_inputs(self.folder, CONTIGS)
        other_fasta = os.path.join(self.folder, "other.fasta")
        with open(other_fasta, "w", encoding="utf-8") as handle:
            handle.write(">unrelated_1\nACGT\n")
        process = subprocess.run([
            sys.executable, SCRIPT, "--bestscore", table, "--contigs", other_fasta,
            "--sample", "SAMPLE1", "--mode", "off", "--check-only",
            "--output-list", os.path.join(self.folder, "l"),
            "--output-fasta", os.path.join(self.folder, "f"),
            "--composition", os.path.join(self.folder, "c"),
            "--decisions", os.path.join(self.folder, "d"),
        ], capture_output=True, text=True)
        self.assertNotEqual(process.returncode, 0)
        self.assertIn("do not describe the same assembly", process.stderr)

    def test_check_only_reports_and_carries_on_when_every_contig_would_go(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "include", "--include-genera", "GenusZ",
                                                  "--check-only"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertIn("Check only", out["process"].stdout)
        decisions = read_text(out["decisions"]).splitlines()[1:]
        self.assertEqual(len(decisions), 4)
        self.assertTrue(all("\tremove\t" in row for row in decisions))


# ── A stop keeps the audit in the log ────────────────────────────────────────
# When the selector stops the run after writing its files, Snakemake deletes
# every output of the failed job, the audit table and the composition report
# with them; only the rule's log, which holds everything the script prints, is
# kept. So before it stops, the script prints a copy of both files, and its
# message names the log. Outside Snakemake nothing deletes the files, so here
# the copy can be compared with them.

def mismatched_inputs_command(folder, extra_args):
    """Write the CONTIGS BlobTools table and a FASTA that holds none of its
    contigs, so the two inputs describe different assemblies, and return the
    command that runs the selector on them."""
    table, _ = write_inputs(folder, CONTIGS)
    other_fasta = os.path.join(folder, "other.fasta")
    with open(other_fasta, "w", encoding="utf-8") as handle:
        handle.write(">unrelated_1\nACGT\n")
    return [
        sys.executable, SCRIPT, "--bestscore", table, "--contigs", other_fasta,
        "--sample", "SAMPLE1",
        "--output-list", os.path.join(folder, "contigs.list"),
        "--output-fasta", os.path.join(folder, "kept.fasta"),
        "--composition", os.path.join(folder, "composition.txt"),
        "--decisions", os.path.join(folder, "decisions.tsv"),
    ] + extra_args


class TestAuditSurvivesAStop(unittest.TestCase):

    def setUp(self):
        # A new, empty folder for each test of this class, deleted with
        # everything in it when the test ends, passed or failed (explained at
        # TestSelectorRun.setUp above).
        scratch = tempfile.TemporaryDirectory(prefix="bacflux_test_")
        self.addCleanup(scratch.cleanup)
        self.folder = scratch.name

    def test_a_stop_prints_every_contig_with_its_reason_and_the_composition(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "include", "--include-genera", "GenusZ"])
        self.assertEqual(out["process"].returncode, 1)
        printed = out["process"].stdout
        for name, (genus, _) in CONTIGS.items():
            self.assertIn(f"{name}\t{genus}\tremove\tnot_included_genus", printed)
        self.assertIn("GenusK: bp 0.94  contigs 0.25", printed)

    def test_the_copy_is_the_table_and_the_report_the_script_wrote(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "include", "--include-genera", "GenusZ"])
        self.assertIn(read_text(out["decisions"]), out["process"].stdout)
        self.assertIn(read_text(out["composition"]), out["process"].stdout)

    def test_the_stop_message_begins_with_bacflux_and_names_the_log(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "include", "--include-genera", "GenusZ"])
        message = out["process"].stderr.strip()
        self.assertTrue(message.startswith(
            "[BacFlux] contamination screen, sample SAMPLE1: no contigs were kept with "
            "mode 'include'."), message)
        self.assertIn("copied into logs/select_contigs_SAMPLE1.log in the output folder", message)
        self.assertNotIn("Traceback", message)

    def test_a_screen_that_keeps_contigs_prints_no_copy(self):
        out = run_selector(self.folder, CONTIGS, ["--mode", "auto"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertNotIn("Their content follows", out["process"].stdout)

    def test_a_check_that_would_remove_everything_prints_no_copy(self):
        # The check ends normally, so its files are kept and no copy is needed.
        out = run_selector(self.folder, CONTIGS, ["--mode", "include", "--include-genera", "GenusZ",
                                                  "--check-only"])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertNotIn("Their content follows", out["process"].stdout)

    def test_mismatched_inputs_copy_the_audit_and_name_the_select_contigs_log(self):
        process = subprocess.run(mismatched_inputs_command(self.folder, ["--mode", "off"]),
                                 capture_output=True, text=True)
        self.assertEqual(process.returncode, 1)
        for name, (genus, _) in CONTIGS.items():
            self.assertIn(f"{name}\t{genus}\tkeep\tmode_off", process.stdout)
        self.assertIn("[BacFlux] contamination screen, sample SAMPLE1: none of the contigs",
                      process.stderr)
        self.assertIn("logs/select_contigs_SAMPLE1.log", process.stderr)

    def test_mismatched_inputs_in_a_check_name_the_second_screens_log(self):
        # Only rule screen_final_contigs passes --check-only, and its log has a
        # name of its own.
        process = subprocess.run(mismatched_inputs_command(self.folder, ["--mode", "off", "--check-only"]),
                                 capture_output=True, text=True)
        self.assertEqual(process.returncode, 1)
        self.assertIn("Their content follows", process.stdout)
        self.assertIn("logs/screen_final_contigs_SAMPLE1.log", process.stderr)
        self.assertNotIn("logs/select_contigs_SAMPLE1.log", process.stderr)

    def test_in_one_log_the_copy_comes_before_the_message(self):
        # The rule sends output and errors into the same log (> {log} 2>&1), as
        # done here. Output written to a file is held back in a buffer until it
        # is flushed, while an error message goes out at once; the copy must
        # still stand before the message in the log.
        log_path = os.path.join(self.folder, "select_contigs_SAMPLE1.log")
        with open(log_path, "w", encoding="utf-8") as log:
            process = subprocess.run(mismatched_inputs_command(self.folder, ["--mode", "off"]),
                                     stdout=log, stderr=subprocess.STDOUT, text=True)
        self.assertEqual(process.returncode, 1)
        log_text = read_text(log_path)
        self.assertLess(log_text.index("--- end of the copy"),
                        log_text.index("[BacFlux] contamination screen"))


# ── Mode include with no genus to keep for this sample ───────────────────────
# The start-up check in shared/00_common.smk stops an include policy that names
# no genus anywhere. When the genera come from an include_genera_by_sample or a
# sample_overrides file, that check cannot see whether every sample got one, so
# a sample the file leaves out reaches the selector with an empty list. The
# selector then stops the run with a message that names the sample and the
# three places a genus can be given.

def write_include_by_sample(folder, rows):
    """Write an include_genera_by_sample table: the header (sample, genus), then
    one line for each (sample, genus) pair given."""
    path = os.path.join(folder, "include_by_sample.tsv")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("sample\tgenus\n")
        for sample, genus in rows:
            handle.write(f"{sample}\t{genus}\n")
    return path


class TestIncludeWithoutAGenus(unittest.TestCase):

    def setUp(self):
        # A new, empty folder for each test of this class, deleted with
        # everything in it when the test ends, passed or failed (explained at
        # TestSelectorRun.setUp above).
        scratch = tempfile.TemporaryDirectory(prefix="bacflux_test_")
        self.addCleanup(scratch.cleanup)
        self.folder = scratch.name

    def test_a_sample_the_file_leaves_out_stops_with_its_name(self):
        # The file gives a genus to another sample only, so SAMPLE1 has none.
        by_sample = write_include_by_sample(self.folder, [("SAMPLE2", "GenusK")])
        out = run_selector(self.folder, CONTIGS, ["--mode", "include",
                                                  "--include-genera-by-sample", by_sample])
        self.assertEqual(out["process"].returncode, 1)
        message = out["process"].stderr.strip()
        self.assertTrue(message.startswith(
            "[BacFlux] contamination screen, sample SAMPLE1: the decontamination mode "
            "for this sample is include, but no genus to keep is given for this sample."),
            message)
        # The message says where a genus can be given: the three places the
        # selector reads.
        self.assertIn("parameters.decontamination.include_genera (used for every sample)",
                      message)
        self.assertIn("in a row for SAMPLE1 in the "
                      "parameters.decontamination.include_genera_by_sample file", message)
        self.assertIn("in the include_genera column of its row in the "
                      "parameters.decontamination.sample_overrides file", message)
        self.assertNotIn("Traceback", message)

    def test_a_sample_the_file_names_is_screened_as_usual(self):
        by_sample = write_include_by_sample(self.folder, [("SAMPLE1", "GenusK")])
        out = run_selector(self.folder, CONTIGS, ["--mode", "include",
                                                  "--include-genera-by-sample", by_sample])
        self.assertEqual(out["process"].returncode, 0, out["process"].stderr)
        self.assertEqual(read_text(out["list"]).split(), ["chrom_1"])

    def test_an_override_row_with_mode_include_and_no_genus_stops_too(self):
        # The run-wide mode is auto; the sample's row switches it to include
        # and leaves the include_genera cell blank.
        overrides = write_override(self.folder, "SAMPLE1\tinclude\t\t\t")
        out = run_selector(self.folder, CONTIGS, ["--mode", "auto",
                                                  "--sample-overrides", overrides])
        self.assertEqual(out["process"].returncode, 1)
        message = out["process"].stderr.strip()
        self.assertTrue(message.startswith(
            "[BacFlux] contamination screen, sample SAMPLE1: the decontamination mode "
            "for this sample is include"), message)

    def test_a_check_names_long_read_mode(self):
        # In the hybrid second screen the mode is always long_read_mode, so the
        # message names that setting.
        by_sample = write_include_by_sample(self.folder, [("SAMPLE2", "GenusK")])
        out = run_selector(self.folder, CONTIGS, ["--mode", "include",
                                                  "--include-genera-by-sample", by_sample,
                                                  "--check-only"])
        self.assertEqual(out["process"].returncode, 1)
        self.assertIn("sample SAMPLE1: parameters.decontamination.long_read_mode is include, "
                      "but no genus to keep is given", out["process"].stderr)

    def test_decide_raises_a_value_error(self):
        # decide() itself raises a ValueError; only the script's main() turns it
        # into the message checked above.
        with self.assertRaises(ValueError):
            sel.decide("chrom_1", "GenusK", "include", [], [], True, None)


# ── The warning about several genera ─────────────────────────────────────────
# warn_if_selection_looks_wrong() warns when two or more genera each hold at
# least 5% of the assembly: either a mixed culture, or one genome that BLAST
# split across related genera. Contigs BLAST could not place ("no-hit") name no
# organism, so they are not counted as a genus there.

def printed_warnings(bp_by_genus, removed_bp):
    """Run warn_if_selection_looks_wrong() on made-up base pairs per genus and
    return what it prints. The assembly total is the sum of all the base pairs,
    unplaced contigs included, as in main()."""
    total_bp = sum(bp_by_genus.values())
    # io.StringIO is a text "file" held in memory. redirect_stdout sends what
    # the function prints there instead of to the screen, so it can be read.
    captured = io.StringIO()
    with contextlib.redirect_stdout(captured):
        sel.warn_if_selection_looks_wrong(bp_by_genus, total_bp, removed_bp)
    return captured.getvalue()


class TestSeveralGeneraWarning(unittest.TestCase):

    def test_unplaced_contigs_and_one_genus_give_no_genera_warning(self):
        # GenusK holds 5,000 bp and the unplaced contigs 3,000 bp (38% of the
        # assembly). There is one genus only, so no warning about several.
        printed = printed_warnings({"GenusK": 5000, "no-hit": 3000}, removed_bp=3000)
        self.assertNotIn("genera each hold", printed)
        # The removal warning is a separate one, and the discarded unplaced
        # contigs still count in it.
        self.assertIn("WARNING: decontamination is discarding 38% of the assembly", printed)

    def test_two_real_genera_still_warn(self):
        # GenusE's 1,000 bp are 11% of the 9,000 bp assembly, unplaced contigs
        # included, so two genera are over 5%; no-hit is not listed with them.
        printed = printed_warnings({"GenusK": 5000, "GenusE": 1000, "no-hit": 3000},
                                   removed_bp=0)
        self.assertIn("WARNING: 2 genera each hold at least 5% of this assembly "
                      "(GenusK 56%, GenusE 11%).", printed)


if __name__ == "__main__":
    unittest.main()
