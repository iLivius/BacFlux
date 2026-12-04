#!/usr/bin/env python3
"""Start-up test: an unquoted on/off in the config stops the run, never misreads it.

Snakemake reads the config file as YAML 1.1, where an UNQUOTED on, yes or true is
the boolean True and an unquoted off, no or false is the boolean False, not a word.
So `caller: off` reaches BacFlux as False. Left unchecked, several keys would
quietly turn such a value into their default (`phage.caller: off` would run
VirSorter2; `decontamination: off`, written as one value instead of a block,
would run auto), number keys would read it as 1 or 0 (`contig_boundary_bp: off`
would be a 0 bp window), and others would crash with a bare Python error. The
checks in workflow/rules/shared/00_common.smk (section 0, and _stop_on_yaml_bool
or _config_number where each key is read) stop the run instead, with a [BacFlux]
message and exit status 1. A number key also takes its default when left blank,
and stops on text that is not a number.

How the test works: it builds a small illumina config from the shipped template,
config/config.yaml, in a temporary directory that holds one empty stub sample
(SAMPLE1) and stub database paths. Each test writes that config with one value
changed, runs `snakemake -n` (a dry run: nothing is installed or executed) on it,
and checks the exit status and the message. The bad values are written into the
file as bare words, exactly as a user would type them, so the test goes through
the same YAML reading as a real run.

The last tests check the other direction: the untouched template still parses,
and the places where a bare on/off IS meaningful (decontamination `mode: off`,
`long_read_mode: off`, `medaka_model: off`) are still accepted, and a blank
`long_read_mode:` gets its default, off, as a blank `mode:` gets its own.

The opt-in layers (Baktfold, the trait profile) get tests of their own: left off,
as the template ships them, they add no job; switched on with stub databases,
they plan their jobs; and their database settings stop a run only when the layer
is on.

The other optional database settings follow the same rule: a local copy or a
download link stops only a run that reads it, and a local copy is announced
("Using the local ... database") only in such a run. directories.card_db is read
only in the modes with short reads, directories.vs2_db only with the VirSorter2
phage caller, and directories.genomad_db and links.genomad_link only with geNomad. A
local copy of CARD in directories.card_db replaces links.card_link, so the link
may then stay empty; with neither set, the run stops and names both keys.
links.dbcan_link stays required with a local copy of dbCAN, and its message says
why. A dbCAN or CheckV link that is not a .tar.gz, and a flye_input_mode that is
not one of its three words, stop with a [BacFlux] message, not a Python error.
A copy of the workflow whose rule folder for the mode is missing or empty stops
before any job, instead of planning a run with nothing to make.

Two of the five required databases are also checked for their release. A Bakta
database whose version.json gives another major version than 6, or a version.json
Bakta could not read either, stops the run with a [BacFlux] message. So does a
GTDB-Tk database of a release older than r232 (r226, say), on which GTDB-Tk 2.7.2
fails at the taxonomy step; the releases are compared by their numbers. A newer
release, or one whose release cannot be read, only prints a [BacFlux] WARNING, and
the dry run still succeeds. Empty probe files, like the stubs every other test
uses, are not read.

The BLAST database is looked for too: directories.blast_db must hold, directly and
not in a subfolder, the .nal or .nin file of the database parameters.nt_version
names, or the run stops with a [BacFlux] message naming both files and the folder.

A sample name with a character outside plain ASCII (an umlaut, a Greek letter, a
superscript two, a digit of another script, an en dash, a zero-width space) stops
the run with a [BacFlux] message naming the sample and each such character, with
its Unicode code and name. The name becomes Bakta's locus-tag prefix, where Bakta
refuses some of these characters (a letter such as ü or α, a numeral such as ²);
BacFlux refuses all of them, to keep the rule plain. In an ASCII name, each
character other than a letter, a digit, _ . or - becomes one _ in the locus tag,
which is cut to 24 characters.

ONT adapter trimming gets tests of its own too: with ont_adapter: detect, as the
template ships it, the three trimming rules are planned in nanopore and hybrid
mode and Filtlong reads the trimmed reads; a bare off means off and Filtlong reads
the raw reads; a bare on, a tandem repeat or a word that is not a setting stops the
run; and the adapter screen of the finished genome is planned in every mode, with
UniVec fetched by download_all.

A named Medaka model is compared with the flow cell in the read headers: a model
for another flow cell prints a warning and the dry run still succeeds, a model for
the same flow cell prints nothing, and reads whose headers name no basecaller
model are not checked. These tests write one small tagged FASTQ of their own.

The folder for the tools' temporary files gets tests of its own. BacFlux chooses it
in this order: Snakemake's --default-resources tmpdir=, directories.tmp_dir, the
TMPDIR of the shell unless it is /tmp, and <output_dir>/tmp; the dry run shows the
folder each planned job gets, as tmpdir= on its resources: line. A folder whose
path is longer than 75 bytes stops the run (bytes, not letters: a letter with an
accent counts two or more), and so does tmp_dir written as a bare off; a tmpdir
named with --default-resources is left to Snakemake, unchecked, while
--default-resources without a tmpdir, as in the cluster command of the docs,
leaves the choice to BacFlux. A link in tmp_dir or TMPDIR is kept as written, so
the output names the link, never the deep folder it points to. Every other test
runs with directories.tmp_dir set to a short path that cannot be created
(TMP_DIR_FOR_TESTS), so the length check passes wherever the test's temporary
directory is, also when TMPDIR names a deep folder; a dry run never creates it.
TemporaryFolderChoiceTest calls the function that makes the choice directly,
without Snakemake, with --default-resources in both shapes Snakemake hands it
over: from the command line, and as a plain mapping from a Python program. At
the end of a run that succeeded, BacFlux deletes the default folder,
<output_dir>/tmp, and no other; RemoveDefaultTemporaryFolderTest calls the
function that does it directly, without Snakemake.

Snakemake is looked for next to the Python running the tests, then on PATH; the
tests are skipped when it is not found. Each dry run takes about a second.
Run with:
    pytest miscellaneous/test_config_yaml_booleans.py
"""

import contextlib
import copy
import gzip
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
import types
import unittest

import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SNAKEFILE = os.path.join(REPO, "workflow", "Snakefile")
TEMPLATE = os.path.join(REPO, "config", "config.yaml")

# A placeholder the config is written with, then swapped for the bare word under
# test. PyYAML would quote a string such as "off" when writing it, which is the
# safe form and not the mistake this test is about, so the word is put into the
# file text afterwards instead.
BARE_WORD_SLOT = "BARE_WORD_SLOT"

# The folder for the tools' temporary files that every dry run of these tests is
# given in directories.tmp_dir. The start-up code stops a run whose folder for
# temporary files has a path longer than 75 bytes (00_common.smk, right after OUT).
# Without this setting the folder would be the TMPDIR of whoever runs the tests, or
# <output_dir>/tmp inside the test's temporary directory, and either can be longer
# than that. This path is short, and it cannot be created (there is no /nonexistent
# folder, and only the root user could make one), which does not matter: a dry run
# creates no folder. Also used by test_final_report_integration.py.
TMP_DIR_FOR_TESTS = "/nonexistent/bacflux_tmp"

# Every number key in the shipped template, by its dotted name. Each one must stop
# the run on a bare on/off. ConfigNumberKeyListTest checks this list against the
# template, and against the keys 00_common.smk and 80_mobilome.smk actually check.
NUMBER_KEYS = (
    "resources.threads", "resources.ram_gb", "resources.runtime_hours",
    "parameters.long_read_qc.min_length", "parameters.long_read_qc.keep_percent",
    "parameters.long_read_qc.length_weight",
    "mobilome.max_composite_span_bp", "mobilome.coverage_profile",
    "mobilome.tncentral.min_identity", "mobilome.tncentral.min_reference_coverage",
    "mobilome.iceberg.min_identity", "mobilome.iceberg.min_overlap_fraction",
    "mobilome.isosdb.min_covered_percent", "mobilome.isosdb.min_copy_number",
    "mobilome.contig_boundary_bp",
    "traits.max_gene_gap",
)

# The trait gene dictionary that ships with BacFlux. The trait-profile tests build
# their stub EcoFoldDB from the entry names it uses (see make_trait_stubs below).
GENE_TABLE = os.path.join(REPO, "workflow", "scripts", "40_annotation", "trait_genes_v1.tsv")


def ecofolddb_names_in_gene_table():
    """The EcoFoldDB entry names the shipped gene dictionary uses, sorted.

    Each name is Gene@Pathway/Activity, as EcoFoldDB's descriptions table builds it;
    a cell of the table's ecofolddb column holds none, one, or several separated by
    ";". Lines starting with "#" (the table's note on what it is) are skipped."""
    names = set()
    header = None
    with open(GENE_TABLE, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                continue
            for name in fields[header.index("ecofolddb")].split(";"):
                if name.strip():
                    names.add(name.strip())
    return sorted(names)


# The five databases every run needs, and for each the file that BacFlux looks for
# inside it before any job starts (_required_database_dir in 00_common.smk).
REQUIRED_DATABASE_PROBES = {
    "bakta_db": "version.json",
    "blast_db": "nodes.dmp",
    "eggnog_db": "eggnog.db",
    "gtdbtk_db": os.path.join("metadata", "metadata.txt"),
    "platon_db": "mps.dmnd",
}


def make_required_database_stubs(db_dir):
    """Stub copies of the five required databases, under db_dir; returns {key: folder}.

    Each folder holds an empty copy of the file the start-up check looks for, so the
    check passes without a real database. blast_db gets two more empty files:
    names.dmp, because rule blob_json takes nodes.dmp and names.dmp as inputs, so a
    dry run that plans the whole workflow needs both; and core_nt.nal, because the
    start-up code looks for the .nal (or .nin) file of the BLAST database that
    parameters.nt_version names, core_nt in the template. Also used by
    test_final_report_integration.py."""
    folders = {}
    for key, probe in REQUIRED_DATABASE_PROBES.items():
        folder = os.path.join(db_dir, key)
        os.makedirs(os.path.dirname(os.path.join(folder, probe)), exist_ok=True)
        open(os.path.join(folder, probe), "w").close()
        folders[key] = folder
    open(os.path.join(folders["blast_db"], "names.dmp"), "w").close()
    open(os.path.join(folders["blast_db"], "core_nt.nal"), "w").close()
    return folders


def find_snakemake():
    """The snakemake next to this Python (same conda env), or the one on PATH."""
    beside_python = os.path.join(os.path.dirname(sys.executable), "snakemake")
    if os.path.exists(beside_python):
        return beside_python
    return shutil.which("snakemake")


SNAKEMAKE = find_snakemake()


def set_key(config, dotted_name, value):
    """Set config["a"]["b"]["c"] from "a.b.c", creating empty blocks on the way."""
    keys = dotted_name.split(".")
    node = config
    for key in keys[:-1]:
        if not isinstance(node.get(key), dict):
            node[key] = {}
        node = node[key]
    node[keys[-1]] = value


@unittest.skipIf(SNAKEMAKE is None, "snakemake not found next to this Python or on PATH")
class TestConfigYamlBooleans(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        # One temporary directory holds everything a dry run touches: the stub
        # inputs, the stub databases, the output path, the config variants, and
        # Snakemake's own .snakemake/ folder. Snakemake runs with this directory as
        # its working directory, so nothing is written into the repository and a
        # real run going on in the repository is never disturbed.
        cls.tmp = tempfile.TemporaryDirectory()
        root = cls.tmp.name

        # One empty stub sample per technology. Sample discovery only globs the
        # file names, so empty files are enough for a dry run.
        illumina_dir = os.path.join(root, "in", "illumina")
        nanopore_dir = os.path.join(root, "in", "nanopore")
        os.makedirs(illumina_dir)
        os.makedirs(nanopore_dir)
        for name in ("SAMPLE1_R1.fastq.gz", "SAMPLE1_R2.fastq.gz"):
            open(os.path.join(illumina_dir, name), "w").close()
        open(os.path.join(nanopore_dir, "SAMPLE1_ont.fastq.gz"), "w").close()

        # The five required databases are checked while the workflow is read: each
        # must be an existing folder holding the one file the check looks for, and
        # blast_db must also hold the .nal file of the BLAST database core_nt.
        # Empty stub files pass that check (make_required_database_stubs, above).
        db_dir = os.path.join(root, "db")
        cls.database_folders = make_required_database_stubs(db_dir)

        # The shipped template, with its empty placeholders filled in. The links
        # are only checked for being set, so placeholder addresses do.
        with open(TEMPLATE, encoding="utf-8") as handle:
            config = yaml.safe_load(handle)
        config["mode"] = "illumina"
        config["input"]["illumina_dir"] = illumina_dir
        config["input"]["nanopore_dir"] = nanopore_dir
        config["directories"]["output_dir"] = os.path.join(root, "out")
        # A short folder for the tools' temporary files, so that the start-up
        # check of its length passes wherever this temporary directory is
        # (TMP_DIR_FOR_TESTS, above, says why). The temporary-folder tests below
        # change it.
        config["directories"]["tmp_dir"] = TMP_DIR_FOR_TESTS
        for key, folder in cls.database_folders.items():
            config["directories"][key] = folder
        config["links"]["phix_link"] = "https://example.org/phix.fna.gz"
        config["links"]["card_link"] = "https://example.org/card.tar.bz2"
        cls.base_config = config
        cls.variant_count = 0

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def dry_run(self, changes, bare_word=None, extra_args=(), targets=(), environment=None):
        """Write the base config with `changes` applied, dry-run it, return (status, output).

        changes:     {dotted key: value}. A value of BARE_WORD_SLOT is replaced in the
                     written file by `bare_word`, unquoted, e.g. `caller: off`.
        extra_args:  more Snakemake options, e.g. ["-p"] to print the shell
                     command of every job the dry run lists.
        targets:     what to build instead of the whole workflow, e.g.
                     ["download_all"]. Written right after `snakemake`, because
                     --configfile takes several values and would read a target
                     written after it as one more config file.
        environment: the environment variables Snakemake is started with, e.g. to
                     set TMPDIR (environment_with, below); None gives it this
                     process's own.
        Returns:     Snakemake's exit status and everything it printed.
        """
        config = copy.deepcopy(self.base_config)
        for dotted_name, value in changes.items():
            set_key(config, dotted_name, value)
        text = yaml.safe_dump(config, sort_keys=False)
        if bare_word is not None:
            text = text.replace(BARE_WORD_SLOT, bare_word)

        type(self).variant_count += 1
        path = os.path.join(self.tmp.name, f"variant_{self.variant_count}.yaml")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text)

        result = subprocess.run(
            [SNAKEMAKE, *targets, "-n", "--cores", "1", "--snakefile", SNAKEFILE,
             "--configfile", path, *extra_args],
            cwd=self.tmp.name, env=environment, capture_output=True, text=True, timeout=600,
        )
        return result.returncode, result.stdout + result.stderr

    def assert_stops(self, changes, bare_word, *expected_fragments):
        """The run must stop with exit status 1 and a [BacFlux] message holding every fragment."""
        status, output = self.dry_run(changes, bare_word)
        self.assertEqual(status, 1, output[-3000:])
        for fragment in expected_fragments:
            self.assertIn(fragment, output, output[-3000:])

    # ── WORD keys: one word from a fixed list, never a boolean ──

    def test_phage_caller_off_stops_and_says_there_is_no_off_switch(self):
        self.assert_stops({"phage.caller": BARE_WORD_SLOT}, "off",
                          "[BacFlux] phage.caller is an unquoted off", "virsorter2 or genomad",
                          "Phage calling has no off switch")

    def test_phage_caller_quoted_off_or_other_word_stops_and_says_there_is_no_off_switch(self):
        # Quoted, "off" stays a word and passes the boolean check, so this reaches
        # the word check instead. It must give the same reminder, so the advice to
        # quote a word never leads to a shorter, less helpful message. "none" is
        # an ordinary word in YAML (only ~, null and an empty value are null).
        for word in ("off", "none"):
            self.assert_stops({"phage.caller": word}, None,
                              "[BacFlux] phage.caller must be virsorter2 or genomad",
                              f"(got: '{word}')", "Phage calling has no off switch")

    def test_phage_caller_on_stops(self):
        self.assert_stops({"phage.caller": BARE_WORD_SLOT}, "yes",
                          "[BacFlux] phage.caller is an unquoted on", "virsorter2 or genomad")

    def test_long_read_mode_on_stops_like_mode_on(self):
        self.assert_stops({"parameters.decontamination.long_read_mode": BARE_WORD_SLOT}, "on",
                          "[BacFlux] parameters.decontamination.long_read_mode is an unquoted on")
        self.assert_stops({"parameters.decontamination.mode": BARE_WORD_SLOT}, "on",
                          "[BacFlux] parameters.decontamination.mode is an unquoted on")

    def test_auto_vote_off_stops(self):
        self.assert_stops({"parameters.decontamination.auto_vote": BARE_WORD_SLOT}, "no",
                          "[BacFlux] parameters.decontamination.auto_vote", "bp or contigs")

    def test_spades_kmers_off_stops(self):
        self.assert_stops({"parameters.spades_kmers": BARE_WORD_SLOT}, "off",
                          "[BacFlux] parameters.spades_kmers is an unquoted off")

    def test_nt_version_off_stops(self):
        self.assert_stops({"parameters.nt_version": BARE_WORD_SLOT}, "off",
                          "[BacFlux] parameters.nt_version is an unquoted off")

    def test_pipeline_mode_off_stops(self):
        self.assert_stops({"mode": BARE_WORD_SLOT}, "off",
                          "[BacFlux] mode is an unquoted off",
                          "illumina, nanopore, hybrid or contigs")

    def test_flye_input_mode_off_stops_in_nanopore_mode(self):
        self.assert_stops({"mode": "nanopore", "parameters.nanopore.flye_input_mode": BARE_WORD_SLOT},
                          "off",
                          "[BacFlux] parameters.nanopore.flye_input_mode is an unquoted off",
                          "auto, nano-raw or nano-hq")

    # ── BLOCKS written as one value ──

    def test_decontamination_block_written_as_off_stops(self):
        self.assert_stops({"parameters.decontamination": BARE_WORD_SLOT}, "off",
                          "[BacFlux] parameters.decontamination is a block",
                          "write mode: off indented beneath it")

    def test_decontamination_block_written_as_quoted_off_stops(self):
        # Quoted, so YAML gives the word "off", not a boolean: still not a block.
        self.assert_stops({"parameters.decontamination": "off"}, None,
                          "[BacFlux] parameters.decontamination is a block",
                          "write mode: off indented beneath it")

    def test_phage_block_written_as_off_stops(self):
        self.assert_stops({"phage": BARE_WORD_SLOT}, "off",
                          "[BacFlux] phage is a block", "Phage calling has no off switch")

    def test_mobilome_block_written_as_on_stops(self):
        self.assert_stops({"mobilome": BARE_WORD_SLOT}, "on",
                          "[BacFlux] mobilome is a block", "run: true or run: false")

    def test_mobilome_layer_block_written_as_on_stops(self):
        self.assert_stops({"mobilome.tncentral": BARE_WORD_SLOT}, "on",
                          "[BacFlux] mobilome.tncentral is a block")

    # ── NUMBER keys: a number, never a boolean ──

    def test_keep_percent_on_stops_and_says_there_is_no_off(self):
        # keep_percent is handed to Filtlong unconverted, so without the check a
        # bare on would reach Filtlong as the text True.
        self.assert_stops({"mode": "nanopore",
                           "parameters.long_read_qc.keep_percent": BARE_WORD_SLOT}, "on",
                          "[BacFlux] parameters.long_read_qc.keep_percent is an unquoted on",
                          "not as a number", "such as 95",
                          "There is no off: 100 rejects no read by percentage.")

    def test_min_length_off_stops(self):
        # A whole-number key: int() would read off as 0.
        self.assert_stops({"mode": "nanopore",
                           "parameters.long_read_qc.min_length": BARE_WORD_SLOT}, "off",
                          "[BacFlux] parameters.long_read_qc.min_length is an unquoted off",
                          "not as a number", "a whole number of bases, such as 1000")

    def test_length_weight_no_stops(self):
        # A decimal key: float() would read no as 0.0. Checked in hybrid, the one
        # mode that hands it to Filtlong.
        self.assert_stops({"mode": "hybrid",
                           "parameters.long_read_qc.length_weight": BARE_WORD_SLOT}, "no",
                          "[BacFlux] parameters.long_read_qc.length_weight is an unquoted off",
                          "not as a number", "a number, such as 1")

    def test_coverage_profile_on_stops_even_with_the_module_off(self):
        # A fraction: float() would read on as 1.0, which is inside (0, 1] and so
        # would pass the range check. The template leaves mobilome.run false, and
        # the run must stop anyway, as it does for a mobilome block written as one
        # value.
        self.assert_stops({"mobilome.coverage_profile": BARE_WORD_SLOT}, "on",
                          "[BacFlux] mobilome.coverage_profile is an unquoted on",
                          "a fraction greater than 0 and at most 1, such as 0.5")

    def test_coverage_profile_off_names_yaml_not_the_range(self):
        # With the module on, off must get the YAML message, not the range
        # check's "it is 0.0", which would not say how the value was misread.
        status, output = self.dry_run({"mobilome.run": True,
                                       "mobilome.coverage_profile": BARE_WORD_SLOT}, "off")
        self.assertEqual(status, 1, output[-3000:])
        self.assertIn("[BacFlux] mobilome.coverage_profile is an unquoted off", output)
        self.assertNotIn("but it is 0.0", output)

    def test_resources_ram_gb_off_stops_with_the_yaml_message(self):
        self.assert_stops({"resources.ram_gb": BARE_WORD_SLOT}, "off",
                          "[BacFlux] resources.ram_gb is an unquoted off",
                          "a whole number, 1 or more")

    def test_every_number_key_stops_on_a_bare_word(self):
        # One dry run per number key in the template, alternating the two
        # spellings. ConfigNumberKeyListTest below checks that this list and the
        # template agree, so a new number key cannot be left out by accident.
        for index, key in enumerate(NUMBER_KEYS):
            word, read_as = (("off", "an unquoted off"), ("on", "an unquoted on"))[index % 2]
            with self.subTest(key=key, word=word):
                self.assert_stops({key: BARE_WORD_SLOT}, word,
                                  f"[BacFlux] {key} is {read_as}", "not as a number")

    # ── ON/OFF keys: an on/off value, and the message names the key ──

    def test_a_switch_that_is_not_on_or_off_stops_naming_the_key(self):
        # One dry run per switch, each written as a word that is neither on nor off.
        # The message must name the key, quote the value and list what is accepted.
        # medaka_model_fallback_auto and short_read_guidance are written in the mode
        # that reads them; the others are read in every mode.
        cases = (
            ("mobilome.run", {}),
            ("mobilome.icescan.run", {}),
            ("mobilome.require_trna_boundary_for_high", {}),
            ("traits.run", {}),
            ("baktfold.run", {}),
            ("baktfold.fast", {}),
            ("parameters.eggnog.dbmem", {}),
            ("parameters.decontamination.discard_no_hit", {}),
            ("parameters.hybrid.short_read_guidance", {"mode": "hybrid"}),
            ("parameters.nanopore.medaka_model_fallback_auto", {"mode": "nanopore"}),
        )
        for key, other_changes in cases:
            with self.subTest(key=key):
                changes = dict(other_changes)
                changes[key] = "maybe"
                self.assert_stops(changes, None,
                                  f"[BacFlux] {key} is 'maybe', which is not an on/off value",
                                  "true or false (yes/no, on/off and 1/0")

    def test_a_switch_written_as_yes_or_1_is_still_read_as_on(self):
        # The words that mean on and off still work as before: a quoted "yes" and
        # the number 1 switch the mobilome module on, as an unquoted true does.
        for value in ("yes", 1):
            with self.subTest(value=value):
                status, output = self.dry_run({"mobilome.run": value})
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn("amr_mge_colocalisation", output)

    # ── Required paths: output_dir and the five databases ──

    def test_an_empty_or_blank_required_path_stops_naming_the_key(self):
        # "" is the shipped template's placeholder; None is a key left blank
        # (nothing after the colon). Both must stop the run with the key's name.
        for key in ("output_dir", "bakta_db", "blast_db", "eggnog_db", "gtdbtk_db", "platon_db"):
            for value in ("", None):
                with self.subTest(key=key, value=value):
                    self.assert_stops({f"directories.{key}": value}, None,
                                      f"[BacFlux] directories.{key} is missing or empty")

    def test_a_required_path_written_as_a_bare_off_or_on_stops(self):
        # YAML reads an unquoted off as the boolean false, which names no folder; it
        # must not become a folder called "False" inside the launch folder.
        for key, word, read_as in (("output_dir", "off", "an unquoted off"),
                                   ("bakta_db", "false", "an unquoted off"),
                                   ("platon_db", "yes", "an unquoted on")):
            with self.subTest(key=key, word=word):
                self.assert_stops({f"directories.{key}": BARE_WORD_SLOT}, word,
                                  f"[BacFlux] directories.{key} is {read_as}",
                                  "It must be the path of a folder")

    def test_a_database_path_that_does_not_exist_stops(self):
        missing = os.path.join(self.tmp.name, "no_such_folder")
        for key in REQUIRED_DATABASE_PROBES:
            with self.subTest(key=key):
                self.assert_stops({f"directories.{key}": missing}, None,
                                  f"[BacFlux] directories.{key} is '{missing}', "
                                  f"which is not an existing directory")

    def test_a_database_folder_without_its_probe_file_stops(self):
        # An existing folder that is not the database, e.g. the folder one level
        # above it. The message names the file it looked for.
        empty_folder = os.path.join(self.tmp.name, "an_empty_folder")
        os.makedirs(empty_folder, exist_ok=True)
        for key, probe in REQUIRED_DATABASE_PROBES.items():
            with self.subTest(key=key):
                self.assert_stops({f"directories.{key}": empty_folder}, None,
                                  f"[BacFlux] directories.{key} is '{empty_folder}', "
                                  f"but it has no '{probe}'")

    # ── The folder for the tools' temporary files ──
    # The start-up code (00_common.smk, right after OUT) chooses the folder every
    # step gets as TMPDIR, in this order: Snakemake's --default-resources tmpdir=,
    # directories.tmp_dir, the TMPDIR of the shell unless it is /tmp, and
    # <output_dir>/tmp. It prints one line naming the folder and where it came
    # from, and stops the run when the folder's path is longer than 75 bytes,
    # because CheckM, GTDB-Tk and Flye make a socket file in it whose path Linux
    # limits to 107 bytes. The dry run shows the folder each planned job gets, as
    # tmpdir= on the job's resources: line. Every folder used below is a short path
    # that cannot be created, which does not matter: a dry run creates no folder.

    # A short output folder, for the tests that let BacFlux fall back to
    # <output_dir>/tmp: this class's temporary directory sits wherever the person
    # running the tests keeps such folders, and can be too deep for the default to
    # stay within 75 bytes.
    SHORT_OUTPUT_DIR = "/nonexistent/bacflux_out"

    @staticmethod
    def planned_tmpdirs(output):
        """The tmpdir= value of every job the dry run lists, from its resources: line."""
        return re.findall(r"^\s+resources: tmpdir=([^,\n]+)", output, re.MULTILINE)

    def environment_with(self, tmpdir):
        """This process's environment variables, with TMPDIR set to `tmpdir`.

        TEMP is set to this class's temporary directory as well. BacFlux reads only
        TMPDIR, but Snakemake also asks Python's tempfile for a folder of its own
        before it reads the workflow, and tempfile passes over an empty TMPDIR, or
        one that names a folder that does not exist, and tries TEMP next, before
        /tmp. So these dry runs make nothing in /tmp, unless the test sets TMPDIR to
        /tmp itself."""
        environment = os.environ.copy()
        environment["TMPDIR"] = tmpdir
        environment["TEMP"] = self.tmp.name
        return environment

    def test_by_default_every_job_gets_tmp_inside_the_output_folder(self):
        # directories.tmp_dir empty and TMPDIR empty, which counts as not set: every
        # planned job gets <output_dir>/tmp, and the start-up line says it is the
        # default.
        output_dir = self.SHORT_OUTPUT_DIR
        status, output = self.dry_run(
            {"directories.output_dir": output_dir, "directories.tmp_dir": ""},
            environment=self.environment_with(""))
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn(f"Temporary files go to '{output_dir}/tmp' (the default: "
                      f"directories.tmp_dir is empty, and TMPDIR is not set or is /tmp).",
                      output)
        tmpdirs = self.planned_tmpdirs(output)
        self.assertGreater(len(tmpdirs), 10, output[-3000:])
        self.assertEqual(set(tmpdirs), {output_dir + "/tmp"})

    def test_a_temporary_folder_of_75_bytes_passes_and_one_of_76_stops(self):
        # The limit is 107 - 32 = 75 bytes. folder_of() pads a path that cannot be
        # created with x to the length asked for. The third folder has 75 characters,
        # but its first letter is u with an umlaut (written as its Python escape,
        # \u00fc), which takes two bytes in UTF-8, the encoding of Linux paths. It is
        # therefore 76 bytes long and stops: bytes are counted, not letters.
        def folder_of(length, first_letter="x"):
            stem = "/nonexistent/" + first_letter
            return stem + "x" * (length - len(stem))

        at_limit = folder_of(75)
        over_limit = folder_of(76)
        with_umlaut = folder_of(75, "\u00fc")
        self.assertEqual([len(at_limit), len(over_limit), len(with_umlaut)], [75, 76, 75])

        status, output = self.dry_run({"directories.tmp_dir": at_limit})
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn(f"Temporary files go to '{at_limit}' (directories.tmp_dir).", output)
        self.assertEqual(set(self.planned_tmpdirs(output)), {at_limit})

        for folder in (over_limit, with_umlaut):
            with self.subTest(folder=folder):
                self.assert_stops({"directories.tmp_dir": folder}, None,
                                  f"[BacFlux] The folder for temporary files, '{folder}' "
                                  f"(directories.tmp_dir), is 76 bytes long, but it may "
                                  f"have at most 75.",
                                  "'AF_UNIX path too long'",
                                  "Set directories.tmp_dir in your config",
                                  "export TMPDIR as such a folder")

    def test_a_temporary_folder_written_as_a_bare_off_stops(self):
        # YAML reads an unquoted off as the boolean false, which names no folder; it
        # must not become a folder called "False" inside the launch folder.
        self.assert_stops({"directories.tmp_dir": BARE_WORD_SLOT}, "off",
                          "[BacFlux] directories.tmp_dir is an unquoted off",
                          "It must be the path of a folder")

    def test_a_tmpdir_named_with_default_resources_is_left_to_snakemake(self):
        # --default-resources tmpdir=... is Snakemake's own setting: BacFlux neither
        # checks its length nor sets a folder of its own, so a directories.tmp_dir far
        # over 75 bytes does not stop the run. Two forms of the setting: a folder,
        # and an expression built on system_tmpdir, the folder Python reports. The
        # second shows that BacFlux set nothing: had it set Python's folder
        # (tempfile.tempdir) to directories.tmp_dir, the jobs would get that folder
        # plus /from_flag. They get the TMPDIR the dry run was started with, plus
        # /from_flag.
        too_long = "/nonexistent/" + "x" * 100
        environment = self.environment_with(self.tmp.name)
        cases = (
            ("tmpdir='/nonexistent/flag_tmp'", "/nonexistent/flag_tmp"),
            ("tmpdir=system_tmpdir + '/from_flag'", os.path.join(self.tmp.name, "from_flag")),
        )
        for setting, expected_folder in cases:
            with self.subTest(setting=setting):
                status, output = self.dry_run({"directories.tmp_dir": too_long},
                                              extra_args=["--default-resources", setting],
                                              environment=environment)
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn("Temporary files go to the folder named with Snakemake's "
                              "--default-resources tmpdir=", output)
                self.assertNotIn("[BacFlux] The folder for temporary files", output)
                tmpdirs = self.planned_tmpdirs(output)
                self.assertGreater(len(tmpdirs), 10, output[-3000:])
                self.assertEqual(set(tmpdirs), {expected_folder})

    def test_an_exported_tmpdir_is_used_when_tmp_dir_is_empty(self):
        # With directories.tmp_dir empty, the TMPDIR of the shell wins over
        # <output_dir>/tmp; with directories.tmp_dir set, directories.tmp_dir wins.
        exported = "/nonexistent/bacflux_env_tmp"
        environment = self.environment_with(exported)
        for tmp_dir, expected_folder, source in (
            ("", exported, "the TMPDIR environment variable"),
            (TMP_DIR_FOR_TESTS, TMP_DIR_FOR_TESTS, "directories.tmp_dir"),
        ):
            with self.subTest(tmp_dir=tmp_dir):
                status, output = self.dry_run({"directories.tmp_dir": tmp_dir},
                                              environment=environment)
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn(f"Temporary files go to '{expected_folder}' ({source}).", output)
                self.assertEqual(set(self.planned_tmpdirs(output)), {expected_folder})

    def test_tmpdir_set_to_tmp_is_passed_over(self):
        # TMPDIR=/tmp is the folder the default is meant to keep free, and the one
        # Snakemake sets for every job it runs; /tmp/ is the same folder. Both are
        # passed over, and every job gets <output_dir>/tmp. (Python's tempfile uses
        # this /tmp, so Snakemake makes its own small folder there while it reads the
        # workflow, and removes it when the dry run ends.)
        output_dir = self.SHORT_OUTPUT_DIR
        for tmpdir in ("/tmp", "/tmp/"):
            with self.subTest(tmpdir=tmpdir):
                status, output = self.dry_run(
                    {"directories.output_dir": output_dir, "directories.tmp_dir": ""},
                    environment=self.environment_with(tmpdir))
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn(f"Temporary files go to '{output_dir}/tmp' (the default:", output)
                self.assertEqual(set(self.planned_tmpdirs(output)), {output_dir + "/tmp"})

    def test_default_resources_without_a_tmpdir_leave_the_choice_to_bacflux(self):
        # The cluster command in the docs gives --default-resources without a
        # tmpdir (account, partition, memory, time). Snakemake then still lists its
        # own default, tmpdir=system_tmpdir, which names no folder, so BacFlux
        # chooses the folder as usual, checks its length, and every job gets it.
        status, output = self.dry_run(
            {"directories.tmp_dir": TMP_DIR_FOR_TESTS},
            extra_args=["--default-resources", "mem_mb=8000", "runtime=240"],
            environment=self.environment_with(self.tmp.name))
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn(f"Temporary files go to '{TMP_DIR_FOR_TESTS}' (directories.tmp_dir).",
                      output)
        tmpdirs = self.planned_tmpdirs(output)
        self.assertGreater(len(tmpdirs), 10, output[-3000:])
        self.assertEqual(set(tmpdirs), {TMP_DIR_FOR_TESTS})

    def test_a_link_in_tmp_dir_or_tmpdir_is_kept_as_written(self):
        # A short link to a deep folder keeps the path short: BacFlux makes tmp_dir
        # and TMPDIR absolute without following links. The deep folder's path is
        # longer than 75 bytes, so following the link would stop the run with a
        # message naming that folder. The link itself sits in this class's
        # temporary directory, so its own length depends on where that is: within
        # 75 bytes the dry run succeeds and every job gets the link; past 75 the
        # run stops, and the message names the link. Either way the output names
        # the link, never the folder it points to.
        deep_folder = os.path.join(self.tmp.name, "deep_" + "x" * 80)
        os.makedirs(deep_folder, exist_ok=True)
        link = os.path.join(self.tmp.name, "tmp_link")
        if not os.path.lexists(link):
            os.symlink(deep_folder, link)
        resolved = os.path.realpath(link)
        expected_status = 0 if len(os.fsencode(link)) <= 75 else 1
        for tmp_dir, tmpdir, source in (
            (link, self.tmp.name, "directories.tmp_dir"),
            ("", link, "the TMPDIR environment variable"),
        ):
            with self.subTest(source=source):
                status, output = self.dry_run({"directories.tmp_dir": tmp_dir},
                                              environment=self.environment_with(tmpdir))
                self.assertEqual(status, expected_status, output[-3000:])
                self.assertIn(f"'{link}' ({source})", output, output[-3000:])
                self.assertNotIn(deep_folder, output)
                self.assertNotIn(resolved, output)
                if expected_status == 0:
                    self.assertEqual(set(self.planned_tmpdirs(output)), {link})

    # ── The release of the Bakta and GTDB-Tk databases ──
    # Besides looking for the probe files, the start-up code reads two of them
    # (00_common.smk, section 2, just after the five required databases): Bakta's
    # version.json must give database version 6, or the run stops. GTDB-Tk's
    # metadata/metadata.txt should name r232: an older release stops the run,
    # because GTDB-Tk 2.7.2 fails on it at the taxonomy step, while a newer release
    # only prints a warning, and the run goes on. Empty probe files, like the
    # class's own stubs, are not read. These tests write stub folders of their own,
    # whose probe file holds text in the layout of the real file.

    # Real-looking contents: the first entries of a Bakta 6.0 and a Bakta 5.1
    # version.json, all on one line.
    BAKTA_VERSION_6 = '{"date": "2025-02-24", "major": 6, "minor": 0, "type": "full"}\n'
    BAKTA_VERSION_5 = '{"date": "2024-01-19", "major": 5, "minor": 1, "type": "full"}\n'

    @staticmethod
    def gtdb_metadata(release):
        """A GTDB-Tk metadata.txt naming `release`, with the real file's three lines
        (its two RED tables shortened)."""
        return ('RED_DIST_BAC_DICT={"d__": 0.00, "p__": 0.34}\n'
                'RED_DIST_ARC_DICT={"d__": 0.00, "p__": 0.29}\n'
                'VERSION_DATA=' + release + '\n')

    def release_stub(self, key, name, content):
        """A stub folder for directories.<key> (bakta_db or gtdbtk_db), named after
        `name`, whose probe file holds `content`; returns the folder.

        content None makes the probe a FOLDER of that name instead of a file. It
        exists, so the check for the probe file passes, but it cannot be opened as a
        file: a way to test an unreadable probe file that works for every user (a
        file without read permission can still be read by the root user). The folder
        gets one file inside, because some file systems (btrfs, for one) give an
        empty folder the size 0, and an empty probe is the dry-run stub, not read."""
        folder = os.path.join(self.tmp.name, f"release_{key}_{name}")
        probe = os.path.join(folder, REQUIRED_DATABASE_PROBES[key])
        if content is None:
            os.makedirs(probe, exist_ok=True)
            open(os.path.join(probe, "not_the_probe.txt"), "w").close()
        else:
            os.makedirs(os.path.dirname(probe), exist_ok=True)
            with open(probe, "w", encoding="utf-8") as handle:
                handle.write(content)
        return folder

    def test_databases_of_the_expected_release_pass_without_a_word(self):
        # The releases the installed tools are made for, and the empty stubs, which
        # are not read: both plan the run, and neither prints a release message.
        bakta = self.release_stub("bakta_db", "v6", self.BAKTA_VERSION_6)
        gtdbtk = self.release_stub("gtdbtk_db", "r232", self.gtdb_metadata("r232"))
        for changes in ({"directories.bakta_db": bakta, "directories.gtdbtk_db": gtdbtk}, {}):
            with self.subTest(changes=changes):
                status, output = self.dry_run(changes)
                self.assertEqual(status, 0, output[-3000:])
                self.assertNotIn("[BacFlux] directories.bakta_db", output)
                self.assertNotIn("[BacFlux] directories.gtdbtk_db", output)
                self.assertNotIn("[BacFlux] WARNING directories.gtdbtk_db", output)

    def test_a_bakta_database_of_another_version_stops(self):
        bakta = self.release_stub("bakta_db", "v5", self.BAKTA_VERSION_5)
        self.assert_stops({"directories.bakta_db": bakta}, None,
                          f"[BacFlux] directories.bakta_db is '{bakta}', whose version.json "
                          f"gives database version 5", "needs database version 6.x",
                          "docs/getting-started/databases.md")

    def test_a_bakta_version_file_that_cannot_be_read_stops_with_a_bacflux_message(self):
        # Bakta itself stops on each of these, so BacFlux stops too, at start-up,
        # with a message of its own and not a Python error.
        cases = (
            ("not_json", "this is not json\n", "cannot be read as JSON"),
            ("json_list", "[6, 0]\n", "no \"major\" entry"),
            ("no_major", '{"date": "2025-02-24", "minor": 0, "type": "full"}\n',
             "no \"major\" entry"),
        )
        for name, content, fragment in cases:
            with self.subTest(case=name):
                bakta = self.release_stub("bakta_db", name, content)
                status, output = self.dry_run({"directories.bakta_db": bakta})
                self.assertEqual(status, 1, output[-3000:])
                self.assertIn(f"[BacFlux] directories.bakta_db is '{bakta}', but its "
                              f"version.json", output)
                self.assertIn(fragment, output)
                self.assertNotIn("Traceback", output, output[-3000:])

    def test_a_bakta_version_file_that_cannot_be_opened_asks_to_check_the_file(self):
        # A version.json that cannot be opened (here a folder of that name, which
        # no user, root included, can open as a file) is a problem of the file,
        # not of the database release: the message says to check the file, and
        # does not send the user off to download another database.
        bakta = self.release_stub("bakta_db", "a_folder", None)
        status, output = self.dry_run({"directories.bakta_db": bakta})
        self.assertEqual(status, 1, output[-3000:])
        self.assertIn(f"[BacFlux] directories.bakta_db is '{bakta}', but its version.json "
                      f"cannot be opened", output)
        self.assertIn("check that it is a file you can read", output)
        self.assertNotIn("Point it at a complete Bakta", output)
        self.assertNotIn("Traceback", output, output[-3000:])

    def test_a_bakta_version_written_as_text_stops_and_says_it_is_text(self):
        # "major": "6" is text, not the number 6 that the check compares with. The
        # message shows the value in quotes and says that it is text, so that it
        # does not read as "version 6 found, version 6.x needed".
        bakta = self.release_stub("bakta_db", "major_as_text",
                                  '{"date": "2025-02-24", "major": "6", "minor": 0, '
                                  '"type": "full"}\n')
        self.assert_stops({"directories.bakta_db": bakta}, None,
                          f"[BacFlux] directories.bakta_db is '{bakta}', whose version.json "
                          f"gives database version '6' (text, not a number)",
                          "needs database version 6.x")

    def test_a_gtdb_release_older_than_r232_stops(self):
        # GTDB-Tk 2.7.2 fails on an older release at the taxonomy step, so the run
        # stops at start-up, with a [BacFlux] message that names the folder and the
        # release and says what to do. r95 is older too, although "r95" comes after
        # "r232" in alphabetical order: releases are compared by their numbers. An
        # upper-case R is read the same way.
        for release in ("r226", "R226", "r95"):
            with self.subTest(release=release):
                gtdbtk = self.release_stub("gtdbtk_db", release, self.gtdb_metadata(release))
                status, output = self.dry_run({"directories.gtdbtk_db": gtdbtk})
                self.assertEqual(status, 1, output[-3000:])
                self.assertIn(f"[BacFlux] directories.gtdbtk_db is '{gtdbtk}', whose "
                              f"metadata/metadata.txt names the GTDB release '{release}', "
                              f"older than r232.", output)
                self.assertIn("fails on an older release at the taxonomy step", output)
                self.assertIn("Point directories.gtdbtk_db at the GTDB R232 release folder",
                              output)
                self.assertNotIn("Traceback", output, output[-3000:])

    def test_a_gtdb_release_not_known_to_be_older_warns_and_the_run_goes_on(self):
        # A newer release (r250), and a release whose number cannot be read: neither
        # is known to fail in GTDB-Tk 2.7.2, so each only prints a warning, and the
        # dry run plans the whole run, the taxonomy step included.
        for release in ("r250", "release226"):
            with self.subTest(release=release):
                gtdbtk = self.release_stub("gtdbtk_db", release, self.gtdb_metadata(release))
                status, output = self.dry_run({"directories.gtdbtk_db": gtdbtk})
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn(f"[BacFlux] WARNING directories.gtdbtk_db is '{gtdbtk}', "
                              f"whose metadata/metadata.txt names the release '{release}'",
                              output)
                self.assertIn("is made for release r232", output)
                self.assertIn("The run goes on.", output)
                self.assertIn("taxonomic_assignment", output)

    def test_a_gtdb_metadata_file_without_a_release_only_warns(self):
        # No VERSION_DATA line, and a probe that cannot be opened: GTDB-Tk's release
        # cannot be read, which is worth a warning but, like a newer release, never
        # stops the run. Only a release known to be older stops it.
        cases = (
            ("no_version_line", 'RED_DIST_BAC_DICT={"d__": 0.00}\n', "has no VERSION_DATA line"),
            ("a_folder", None, "cannot be read"),
        )
        for name, content, fragment in cases:
            with self.subTest(case=name):
                gtdbtk = self.release_stub("gtdbtk_db", name, content)
                status, output = self.dry_run({"directories.gtdbtk_db": gtdbtk})
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn(f"[BacFlux] WARNING directories.gtdbtk_db is '{gtdbtk}', but "
                              f"its metadata/metadata.txt", output)
                self.assertIn(fragment, output)
                self.assertNotIn("Traceback", output, output[-3000:])

    # ── The BLAST database that parameters.nt_version names ──
    # The contamination screen runs BLAST on <blast_db>/<nt_version>, and BLAST
    # opens that database through <nt_version>.nal, the list of volumes of a
    # database split into volumes (as NCBI's core_nt is), or <nt_version>.nin, the
    # index of a database in one volume. The start-up code (00_common.smk, just
    # below where NT_VERSION is set) stops the run when blast_db holds neither, so
    # a database downloaded into a subfolder is caught before any job, not when
    # BLAST runs after the assembly. The class's own blast_db stub holds an empty
    # core_nt.nal (make_required_database_stubs), which is enough: the file is only
    # looked for, never opened.

    def blast_stub(self, name, files):
        """A stub folder for directories.blast_db, named after `name`; returns it.

        It holds the two taxonomy files every blast_db needs (nodes.dmp, the probe
        file, and names.dmp, an input of rule blob_json) and the empty `files`,
        written relative to the folder. A path with a folder in it, such as
        core_nt/core_nt.nal, builds that subfolder."""
        folder = os.path.join(self.tmp.name, f"blast_{name}")
        for relative_path in ("nodes.dmp", "names.dmp", *files):
            path = os.path.join(folder, relative_path)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            open(path, "w").close()
        return folder

    def test_a_blast_db_without_the_nt_version_database_stops(self):
        # Three ways to get it wrong: no database at all; the database downloaded
        # into a subfolder named after it, the usual mistake; and a folder holding
        # another database than the one parameters.nt_version names.
        cases = (
            ("no_database", (), "core_nt"),
            ("in_a_subfolder", (os.path.join("core_nt", "core_nt.nal"),), "core_nt"),
            ("another_database", ("core_nt.nal",), "nt_prok"),
        )
        for name, files, nt_version in cases:
            with self.subTest(case=name):
                blast_db = self.blast_stub(name, files)
                self.assert_stops(
                    {"directories.blast_db": blast_db, "parameters.nt_version": nt_version},
                    None,
                    f"[BacFlux] directories.blast_db is '{blast_db}', but it holds no "
                    f"BLAST database named '{nt_version}'",
                    f"neither {nt_version}.nal nor {nt_version}.nin is there",
                    "not in a subfolder",
                )

    def test_a_blast_database_in_one_volume_is_accepted(self):
        # A database small enough for one volume has no .nal file, only the
        # volume's own index, <name>.nin, and BLAST opens it through that.
        blast_db = self.blast_stub("one_volume", ("core_nt.nin",))
        status, output = self.dry_run({"directories.blast_db": blast_db})
        self.assertEqual(status, 0, output[-3000:])
        self.assertNotIn("holds no BLAST database", output)

    # ── Sample names and the Bakta locus tag ──
    # The sample name becomes Bakta's locus-tag prefix (bakta_locus_tag in
    # 00_common.smk), where Bakta refuses a letter outside ASCII, and a numeral
    # that is not an ordinary digit (², ½). _check_sample_names stops the run at
    # start-up on a name with any character outside plain ASCII: on those,
    # instead of letting Bakta stop after the assembly, and on any other one
    # too, to keep the rule plain. Each test writes its stub samples into a
    # folder of its own, so the class's SAMPLE1 folders stay as they are.

    def stub_samples(self, folder_name, sample, suffixes):
        """Empty input files named <sample><suffix>, one per suffix, in a new
        folder under the test's temporary directory; returns the folder."""
        folder = os.path.join(self.tmp.name, "in", folder_name)
        os.makedirs(folder, exist_ok=True)
        for suffix in suffixes:
            open(os.path.join(folder, sample + suffix), "w").close()
        return folder

    def test_a_sample_name_outside_plain_ascii_stops_naming_the_sample(self):
        # A German umlaut; the Greek letter alpha (in nanopore mode, whose
        # discovery is its own); a superscript two; the Arabic-Indic digit three;
        # an en dash; and a zero-width space. All but the umlaut are written as
        # Python escapes (\u03b1, \u00b2, \u0663, \u2013 and \u200b), because
        # some editors show right-to-left digits out of place, an en dash looks
        # like a hyphen and a zero-width space cannot be seen; Python turns each
        # escape into the character itself, so the test uses the real characters.
        # Bakta itself refuses the first three (a letter, or a numeral that is not
        # an ordinary digit) and would accept the last three (its \d matches the
        # ordinary digits of every script, and the locus tag turns the en dash and
        # the zero-width space into "_"), but the rule is ASCII only, for every
        # character. The message shows each character in quotes, then its Unicode
        # code and name; the zero-width space, which cannot be printed, appears in
        # the quotes as its escape.
        illumina_files = ("_R1.fastq.gz", "_R2.fastq.gz")
        cases = (
            ("illumina", "Stamm_ü1", illumina_files,
             "'ü' U+00FC LATIN SMALL LETTER U WITH DIAERESIS"),
            ("nanopore", "Bacillus_\u03b13", ("_ont.fastq.gz",),
             "'\u03b1' U+03B1 GREEK SMALL LETTER ALPHA"),
            ("illumina", "isolate\u00b2", illumina_files, "'\u00b2' U+00B2 SUPERSCRIPT TWO"),
            ("illumina", "S\u0663", illumina_files, "'\u0663' U+0663 ARABIC-INDIC DIGIT THREE"),
            ("illumina", "Strain\u20131", illumina_files, "'\u2013' U+2013 EN DASH"),
            ("illumina", "Strain\u200b1", illumina_files, "'\\u200b' U+200B ZERO WIDTH SPACE"),
        )
        for index, (mode, sample, suffixes, shown) in enumerate(cases):
            with self.subTest(sample=sample):
                folder = self.stub_samples(f"non_ascii_{index}", sample, suffixes)
                self.assert_stops(
                    {"mode": mode, f"input.{mode}_dir": folder}, None,
                    f"[BacFlux] Sample name '{sample}' contains characters outside "
                    f"plain ASCII ({shown}).",
                    "BacFlux accepts only plain ASCII characters in a sample name",
                    "becomes Bakta's locus-tag prefix",
                    "Rename the input files",
                )

    def test_the_locus_tag_replaces_what_bakta_refuses_and_is_cut_to_24(self):
        # An ASCII name with + and = in it, which Bakta refuses in a locus tag:
        # each becomes one "_", and the tag is cut to 24 characters. The sample
        # name itself stays as it is everywhere else.
        sample = "Strain+1=x.y-z_extra_long_name"
        folder = self.stub_samples("locus_tag", sample, ("_R1.fastq.gz", "_R2.fastq.gz"))
        status, output = self.dry_run({"input.illumina_dir": folder}, extra_args=["-p"])
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("--locus-tag Strain_1_x.y-z_extra_lon ", output)

    # ── What must still parse ──

    def test_template_config_parses(self):
        status, output = self.dry_run({})
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("Phage caller: virsorter2", output)

    def test_bare_off_still_means_off_for_both_decontamination_modes(self):
        # mode and long_read_mode read a bare off as off. long_read_mode is checked
        # in every pipeline mode, though only hybrid acts on it.
        status, output = self.dry_run(
            {"parameters.decontamination.mode": BARE_WORD_SLOT,
             "parameters.decontamination.long_read_mode": BARE_WORD_SLOT},
            "off",
        )
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("Decontamination mode: off", output)

    def test_discard_no_hit_left_out_is_true(self):
        # A config that leaves discard_no_hit out gets true, the value the template
        # ships. Checked twice: with the key missing from the decontamination
        # block, and with no block at all. Run in hybrid, where the selector is
        # called twice (the first screen, and the second screen with --check-only):
        # the start-up line must say true, and -p, which prints the shell command
        # of every job, must show both calls given --discard-no-hit true.
        variants = {
            "key left out": {"mode": "auto", "auto_vote": "bp"},
            "no decontamination block": None,
        }
        for label, block in variants.items():
            with self.subTest(variant=label):
                status, output = self.dry_run(
                    {"mode": "hybrid", "parameters.decontamination": block},
                    extra_args=["-p"],
                )
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn("discard_no_hit=true)", output)
                selector_calls = [line for line in output.splitlines()
                                  if "--discard-no-hit" in line]
                self.assertEqual(len(selector_calls), 2, output[-3000:])
                for call in selector_calls:
                    self.assertIn("--discard-no-hit true", call)

    def test_blank_long_read_mode_gets_its_default_off_like_a_blank_mode(self):
        # A blank long_read_mode (nothing after the colon, which YAML reads as "no
        # value") or an empty "" names no policy, so it gets the default, off, just
        # as a blank decontamination mode gets its default. Checked in hybrid, the
        # one mode that acts on the key. -p prints the shell command of every job
        # in the dry run; the second screen (rule screen_final_contigs) is the only
        # selector call run with --check-only, and its --mode must be off.
        for written in ("", "''"):
            with self.subTest(long_read_mode=written or "(blank)"):
                status, output = self.dry_run(
                    {"mode": "hybrid",
                     "parameters.decontamination.long_read_mode": BARE_WORD_SLOT},
                    written, extra_args=["-p"],
                )
                self.assertEqual(status, 0, output[-3000:])
                screen_commands = [line for line in output.splitlines()
                                   if "--check-only" in line]
                self.assertTrue(screen_commands, output[-3000:])
                for command in screen_commands:
                    self.assertIn("--mode off", command)

    def test_valid_numbers_reach_filtlong_unchanged(self):
        # The checks only stop booleans and text: a number, written as an
        # integer, a decimal or in quotes, is converted exactly as before. -p prints each
        # job's shell command, so the values Filtlong receives can be read off.
        status, output = self.dry_run(
            {"mode": "hybrid",
             "parameters.long_read_qc.min_length": 500,
             "parameters.long_read_qc.keep_percent": 97.5,
             "parameters.long_read_qc.length_weight": 0},
            extra_args=["-p"],
        )
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("--min_length 500", output)
        self.assertIn("--keep_percent 97.5", output)
        self.assertIn("--length_weight 0.0", output)
        status, output = self.dry_run(
            {"mode": "nanopore", "parameters.long_read_qc.keep_percent": "95"},
            extra_args=["-p"],
        )
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("--keep_percent 95 ", output)

    def test_blank_numbers_take_their_defaults(self):
        # A number key with nothing after the colon (YAML reads it as None) takes
        # its default, as a missing key does. Before, min_length and length_weight
        # crashed with a bare Python error and keep_percent reached Filtlong as
        # the text None.
        for key, expected in (("parameters.long_read_qc.min_length", "--min_length 1000"),
                              ("parameters.long_read_qc.keep_percent", "--keep_percent 95 "),
                              ("parameters.long_read_qc.length_weight", "--length_weight 1.0")):
            with self.subTest(key=key):
                status, output = self.dry_run({"mode": "hybrid", key: BARE_WORD_SLOT}, "",
                                              extra_args=["-p"])
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn(expected, output)

    def test_text_in_a_number_key_stops(self):
        # Text that is not a number stops the run with a [BacFlux] message,
        # instead of a bare Python error (float("ninety")) or, for keep_percent,
        # being handed to Filtlong as it is.
        self.assert_stops({"mobilome.tncentral.min_identity": "ninety"}, None,
                          "[BacFlux] mobilome.tncentral.min_identity is 'ninety', "
                          "which is not a number", "a percent identity, such as 90.0")
        self.assert_stops({"mode": "nanopore", "parameters.long_read_qc.keep_percent": "all"},
                          None,
                          "[BacFlux] parameters.long_read_qc.keep_percent is 'all', "
                          "which is not a number", "There is no off")

    def test_medaka_model_off_still_skips_medaka(self):
        # medaka_model is the one word key where a boolean is a real choice.
        status, output = self.dry_run(
            {"mode": "nanopore", "parameters.nanopore.medaka_model": BARE_WORD_SLOT}, "off"
        )
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("Medaka disabled via config", output)

    # ── ONT adapter trimming (long-read modes) and the adapter screen (every mode) ──
    # -p prints each planned job's shell command; " ".join(output.split()) puts each
    # command on one line, so a check does not depend on where Snakemake breaks it.
    # The texts checked are whole options or file names: "fastp" alone would also be
    # found inside "fastplong", and "--trim" inside "--trimming_extension".

    TRIMMING_RULES = ("find_ont_adapter", "trim_ont_adapters", "check_ont_trimming")
    SCREEN_RULES = ("univec_illumina", "adapter_search_input", "blast_adapters", "screen_adapters")

    def test_ont_adapter_detect_trims_the_reads_before_filtlong(self):
        # The template ships ont_adapter: detect in both long-read blocks: the three
        # trimming rules are planned, Filtlong reads the trimmed reads, and fastplong
        # runs with its own filters and its 10 bp extension switched off.
        for mode in ("nanopore", "hybrid"):
            with self.subTest(mode=mode):
                status, output = self.dry_run({"mode": mode}, extra_args=["-p"])
                self.assertEqual(status, 0, output[-3000:])
                for rule_name in self.TRIMMING_RULES + self.SCREEN_RULES:
                    self.assertIn(f"rule {rule_name}:", output)
                flat = " ".join(output.split())
                self.assertIn("SAMPLE1_trimmed.fastq.gz > ", flat)
                self.assertIn("-Q -L --trimming_extension 0", flat)
                self.assertIn("--setting detect", flat)
                self.assertIn("ONT adapter trimming: the adapter and barcode are worked out", output)

    def test_ont_adapter_bare_off_means_off(self):
        # An unquoted off reaches BacFlux as false, and means off: no trimming rule,
        # and Filtlong reads the raw reads, exactly as before trimming existed. The
        # adapter screen still runs.
        status, output = self.dry_run(
            {"mode": "nanopore", "parameters.nanopore.ont_adapter": BARE_WORD_SLOT}, "off",
            extra_args=["-p"],
        )
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("ONT adapter trimming: off", output)
        for rule_name in self.TRIMMING_RULES:
            self.assertNotIn(f"rule {rule_name}:", output)
        for rule_name in self.SCREEN_RULES:
            self.assertIn(f"rule {rule_name}:", output)
        flat = " ".join(output.split())
        self.assertIn("SAMPLE1_ont.fastq.gz > ", flat)
        self.assertNotIn("_trimmed.fastq.gz", flat)

    def test_ont_adapter_on_stops(self):
        # An unquoted on names none of detect, off or a sequence.
        self.assert_stops({"mode": "nanopore", "parameters.nanopore.ont_adapter": BARE_WORD_SLOT},
                          "on", "[BacFlux] parameters.nanopore.ont_adapter is an unquoted on",
                          "detect, off, or the DNA sequence to trim")

    def test_ont_adapter_sequence_checks(self):
        # A short tandem repeat would cut genome from the read ends; a word that is not
        # a setting is not a sequence either. A valid sequence reaches the scan as
        # written, with a NOTE when it is too short for fastplong to split reads on.
        self.assert_stops({"mode": "hybrid", "parameters.hybrid.ont_adapter": "TTAGGGTTAGGGTTAGGGTTAGGG"},
                          None, "[BacFlux] parameters.hybrid.ont_adapter is TTAGGGTTAGGGTTAGGGTTAGGG",
                          "a short unit repeated end to end")
        self.assert_stops({"mode": "nanopore", "parameters.nanopore.ont_adapter": "auto"}, None,
                          "[BacFlux] parameters.nanopore.ont_adapter must be detect, off, or the DNA "
                          "sequence to trim")
        status, output = self.dry_run(
            {"mode": "nanopore", "parameters.nanopore.ont_adapter": "cctgtacttcgttcagttacgtattgct"},
            extra_args=["-p"],
        )
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("--setting CCTGTACTTCGTTCAGTTACGTATTGCT", " ".join(output.split()))
        self.assertIn("NOTE parameters.nanopore.ont_adapter is shorter than 50 bp", output)

    # ── A named Medaka model against the flow cell in the read headers ──
    # When medaka_model names a model, the start-up code (00_common.smk section 9c)
    # compares the flow cell that model is for with the one the basecaller wrote
    # into the headers of each sample's first reads, and only warns. These dry runs
    # use an ONT folder of their own, holding one sample whose read header names an
    # R9.4.1 basecaller model; the class's own stub sample is an empty file.

    def tagged_nanopore_dir(self):
        """An ONT input folder with one sample, TAGGED1, whose read header names the
        R9.4.1 basecaller model 2021-05-17_dna_r9.4.1_minion_384_d37a2ab9. Written
        once, on first use, into the class's temporary folder."""
        folder = os.path.join(self.tmp.name, "in", "nanopore_tagged")
        reads = os.path.join(folder, "TAGGED1_ont.fastq.gz")
        if not os.path.exists(reads):
            os.makedirs(folder, exist_ok=True)
            header = ("@read1 runid=run1 read=1 ch=1 "
                      "model_version_id=2021-05-17_dna_r9.4.1_minion_384_d37a2ab9")
            with gzip.open(reads, "wt") as handle:
                handle.write(f"{header}\nACGTACGTAC\n+\n##########\n")
        return folder

    def test_medaka_model_for_another_flow_cell_warns_and_the_run_goes_on(self):
        status, output = self.dry_run({
            "mode": "nanopore",
            "input.nanopore_dir": self.tagged_nanopore_dir(),
            "parameters.nanopore.medaka_model": "r1041_e82_400bps_bacterial_methylation",
        })
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("[BacFlux] WARNING sample TAGGED1: parameters.nanopore.medaka_model is "
                      "r1041_e82_400bps_bacterial_methylation, a Medaka model for R10.4.1 "
                      "flow cells", output)

    def test_medaka_model_for_the_same_flow_cell_does_not_warn(self):
        status, output = self.dry_run({
            "mode": "nanopore",
            "input.nanopore_dir": self.tagged_nanopore_dir(),
            "parameters.nanopore.medaka_model": "r941_min_hac_g507",
        })
        self.assertEqual(status, 0, output[-3000:])
        self.assertNotIn("a Medaka model for", output)

    def test_reads_without_a_basecaller_name_are_not_checked(self):
        # The stub sample is an empty file: no header, so nothing to compare.
        status, output = self.dry_run({
            "mode": "nanopore",
            "parameters.nanopore.medaka_model": "r1041_e82_400bps_bacterial_methylation",
        })
        self.assertEqual(status, 0, output[-3000:])
        self.assertNotIn("a Medaka model for", output)

    def test_adapter_screen_runs_in_illumina_mode(self):
        # The screen runs in every mode; the template config is an illumina run, which
        # has no ONT reads, so no trimming rule is planned.
        status, output = self.dry_run({}, extra_args=["-p"])
        self.assertEqual(status, 0, output[-3000:])
        for rule_name in self.SCREEN_RULES:
            self.assertIn(f"rule {rule_name}:", output)
        for rule_name in self.TRIMMING_RULES:
            self.assertNotIn(f"rule {rule_name}:", output)
        self.assertIn("blastn -task blastn-short", " ".join(output.split()))

    def test_univec_checksum_that_is_not_a_checksum_stops(self):
        self.assert_stops({"links.univec_sha256": "not-a-checksum"}, None,
                          "[BacFlux] links.univec_sha256 must be the SHA-256 checksum")

    def test_download_all_fetches_univec(self):
        status, output = self.dry_run({}, targets=["download_all"])
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("rule univec_illumina:", output)
        self.assertNotIn("rule screen_adapters:", output)

    # ── The opt-in Baktfold layer ──

    def test_baktfold_off_by_default_adds_no_job(self):
        # The template ships baktfold.run: false, so no Baktfold rule is planned.
        status, output = self.dry_run({}, extra_args=["-p"])
        self.assertEqual(status, 0, output[-3000:])
        self.assertNotIn("structure_annotation", output)

    def test_baktfold_on_with_a_local_database_adds_its_jobs(self):
        # With baktfold.run: true and a database the user holds, the plan gains the
        # symlink view of that database and a Baktfold job per sample, on the CPU;
        # baktfold.fast adds --fast. A stub folder holding the one file the
        # start-up check looks for stands in for the real 22 GB database.
        stub = os.path.join(self.tmp.name, "baktfold_db_stub")
        os.makedirs(stub, exist_ok=True)
        open(os.path.join(stub, "swissprot.dbtype"), "w").close()
        status, output = self.dry_run(
            {"baktfold.run": True, "baktfold.fast": True, "directories.baktfold_db": stub},
            extra_args=["-p"],
        )
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("rule structure_annotation_db_local", output)
        self.assertIn("rule structure_annotation:", output)
        self.assertIn("baktfold run", output)
        self.assertIn("--cpu --fast", output)

    def test_baktfold_database_path_is_checked_only_when_the_layer_is_on(self):
        # A wrong directories.baktfold_db stops a run that uses Baktfold, and is
        # ignored by a run that does not.
        missing = os.path.join(self.tmp.name, "no_such_baktfold_db")
        self.assert_stops({"baktfold.run": True, "directories.baktfold_db": missing}, None,
                          "[BacFlux] directories.baktfold_db points at")
        status, output = self.dry_run({"directories.baktfold_db": missing})
        self.assertEqual(status, 0, output[-3000:])

    # ── The opt-in trait profile (EcoFoldDB) ──

    # Every rule the trait layer adds. None may be planned while traits.run is false.
    TRAIT_RULES = ("trait_db", "trait_db_local", "trait_structure_query",
                   "trait_structure_search", "trait_profile", "traits_summary",
                   "traits_workbook")

    def make_trait_stubs(self, folder="ecofolddb_stub", leave_out=0):
        """Stub databases for a dry run with traits.run: true; returns (ecofolddb, baktfold).

        A dry run opens few database files: Bakta's version.json and GTDB-Tk's
        metadata/metadata.txt, for their release, unless they are empty, as the
        class's stubs are; and, when directories.ecofolddb_db is set, the copy's
        EcoFoldDB_descriptions.txt, whose entry names the start-up check compares
        with the gene dictionary that ships with BacFlux. So the EcoFoldDB stub holds the file the
        start-up check looks for (EcoFoldDB.dbtype) and a descriptions table in the
        real column layout, written here from the names that dictionary uses, with
        invented values in every other column. leave_out drops that many names
        (the first ones, sorted), as in a copy that names some entries
        differently. The Baktfold stub holds swissprot.dbtype, as in the Baktfold
        tests above.
        """
        ecofolddb = os.path.join(self.tmp.name, folder)
        os.makedirs(ecofolddb, exist_ok=True)
        open(os.path.join(ecofolddb, "EcoFoldDB.dbtype"), "w").close()
        names = ecofolddb_names_in_gene_table()[leave_out:]
        with open(os.path.join(ecofolddb, "EcoFoldDB_descriptions.txt"), "w", encoding="utf-8") as out:
            out.write("ID\tGene\tProtein\tCategory\tSub-category\tPathway/Activity\tEC\tKO\tUniProt\n")
            for number, name in enumerate(names, start=1):
                gene, pathway = name.split("@", 1)
                out.write(f"STUB{number}\t{gene}\tinvented\tinvented\tinvented\t{pathway}\tNA\tNA\tNA\n")
        baktfold = os.path.join(self.tmp.name, "trait_baktfold_db_stub")
        os.makedirs(baktfold, exist_ok=True)
        open(os.path.join(baktfold, "swissprot.dbtype"), "w").close()
        return ecofolddb, baktfold

    def test_traits_off_by_default_adds_no_job(self):
        # The template ships traits.run: false: no trait rule is planned, the
        # Baktfold database is not asked for on the trait profile's account, and
        # the trait heatmap is not among MultiQC's inputs.
        status, output = self.dry_run({}, extra_args=["-p"])
        self.assertEqual(status, 0, output[-3000:])
        for rule_name in self.TRAIT_RULES:
            self.assertNotIn("rule " + rule_name, output)
        self.assertNotIn("structure_annotation", output)
        self.assertNotIn("traits_summary_mqc", output)
        self.assertNotIn("Trait profile: ON", output)

    def test_traits_on_with_local_databases_adds_its_jobs(self):
        # traits.run on, Baktfold off, both databases held locally: the plan gains
        # the two database views and the four per-sample and summary rules, with
        # EcoFoldDB's own settings, and the heatmap joins MultiQC's inputs.
        # Baktfold itself stays off: its database is linked only for the ProstT5
        # model, no Baktfold annotation runs, and none is passed to the calls.
        ecofolddb, baktfold = self.make_trait_stubs()
        status, output = self.dry_run(
            {"traits.run": True, "directories.ecofolddb_db": ecofolddb,
             "directories.baktfold_db": baktfold},
            extra_args=["-p"],
        )
        self.assertEqual(status, 0, output[-3000:])
        for planned in ("rule structure_annotation_db_local:", "rule trait_db_local:",
                        "rule trait_structure_query:", "rule trait_structure_search:",
                        "rule trait_profile:", "rule traits_summary:",
                        "rule traits_workbook:"):
            self.assertIn(planned, output)
        self.assertNotIn("rule trait_db:", output)
        self.assertNotIn("rule structure_annotation:", output)
        self.assertNotIn("--baktfold-tsv", output)
        self.assertIn("baktfold proteins-predict", output)
        self.assertIn("-s 8", output)
        self.assertIn("--max-protein-length 4000", output)
        self.assertIn("--max-gene-gap 10", output)
        # MultiQC is handed the folder of trait plots as a path relative to the
        # output root (after a space in its -d list), unlike the absolute path in
        # the plan of rule traits_summary.
        self.assertIn(" 09.report/traits_summary_mqc", output)

    def test_traits_on_with_baktfold_on_passes_baktfold_names(self):
        # With both layers on, Baktfold runs, and its names reach the trait calls.
        ecofolddb, baktfold = self.make_trait_stubs()
        status, output = self.dry_run(
            {"traits.run": True, "baktfold.run": True,
             "directories.ecofolddb_db": ecofolddb, "directories.baktfold_db": baktfold},
            extra_args=["-p"],
        )
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("rule structure_annotation:", output)
        self.assertIn("--baktfold-tsv", output)

    def test_download_all_with_traits_on_fetches_both_databases(self):
        # snakemake download_all must fetch everything the run downloads. With
        # traits.run on and baktfold.run off, that includes Baktfold's database
        # (for the ProstT5 model) as well as EcoFoldDB, and no analysis job.
        status, output = self.dry_run({"traits.run": True}, targets=["download_all"])
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("rule structure_annotation_db:", output)
        self.assertIn("rule trait_db:", output)
        self.assertNotIn("rule trait_structure_query:", output)

    def test_traits_database_paths_are_checked_only_when_the_layer_is_on(self):
        # A wrong directories.ecofolddb_db stops a run that uses the trait profile,
        # and is ignored by a run that does not.
        missing = os.path.join(self.tmp.name, "no_such_ecofolddb")
        self.assert_stops({"traits.run": True, "directories.ecofolddb_db": missing}, None,
                          "[BacFlux] directories.ecofolddb_db points at")
        status, output = self.dry_run({"directories.ecofolddb_db": missing})
        self.assertEqual(status, 0, output[-3000:])
        # The trait profile needs Baktfold's database too, so with traits.run on a
        # wrong directories.baktfold_db stops the run even with Baktfold off.
        ecofolddb, _baktfold = self.make_trait_stubs()
        self.assert_stops({"traits.run": True, "directories.ecofolddb_db": ecofolddb,
                           "directories.baktfold_db": os.path.join(self.tmp.name, "no_such_baktfold_db")},
                          None, "[BacFlux] directories.baktfold_db points at")

    def test_ecofolddb_copy_with_other_entry_names_stops(self):
        # The copy of EcoFoldDB in its authors' GitHub repository names some entries
        # differently from the Zenodo release; with it, trait_profile.py would stop
        # on the missing names only after the 3Di step and the search, about
        # 1 h 50 min per genome. A copy missing one name the gene dictionary uses
        # must stop the run at start-up instead, naming that entry and pointing to
        # the Zenodo archive.
        ecofolddb, baktfold = self.make_trait_stubs(folder="ecofolddb_stub_renamed", leave_out=1)
        left_out = ecofolddb_names_in_gene_table()[0]
        self.assert_stops({"traits.run": True, "directories.ecofolddb_db": ecofolddb,
                           "directories.baktfold_db": baktfold}, None,
                          "[BacFlux] directories.ecofolddb_db is",
                          "lacks 1 of the EcoFoldDB entries the trait rules use", left_out,
                          "Zenodo")

    def test_traits_on_with_no_ecofolddb_source_stops(self):
        # EcoFoldDB has no downloader of its own: with no link and no local copy
        # there is nothing to search, so the run stops at start-up, naming both keys.
        self.assert_stops({"traits.run": True, "links.ecofolddb_link": ""}, None,
                          "[BacFlux] traits.run is true, but neither links.ecofolddb_link "
                          "nor directories.ecofolddb_db is set")

    def test_ecofolddb_link_that_is_not_an_archive_stops_only_when_on(self):
        # Zenodo's API address for the same file ends in /content, not .tar.gz, and
        # would give the downloaded file the wrong name. It stops a run that uses
        # the link, and is ignored by a run that does not.
        api_link = "https://zenodo.org/api/records/16908168/files/EcoFoldDB_v2.0.tar.gz/content"
        self.assert_stops({"traits.run": True, "links.ecofolddb_link": api_link}, None,
                          "[BacFlux] Invalid links.ecofolddb_link", "got 'content'")
        status, output = self.dry_run({"links.ecofolddb_link": api_link})
        self.assertEqual(status, 0, output[-3000:])

    def test_max_gene_gap_below_one_stops_only_when_on(self):
        # trait_profile.py refuses a gap below 1 (next-door genes are 1 apart, so
        # with 0 no two different proteins could be co-localised), but only when
        # rule trait_profile runs, after the 3Di step of about 1 h 50 min per
        # genome. The start-up check must stop both 0 and a negative gap first,
        # at the script's limit. With the layer off the value is not used, and the
        # run goes ahead.
        for gap in (0, -1):
            self.assert_stops({"traits.run": True, "traits.max_gene_gap": gap}, None,
                              "[BacFlux] traits.max_gene_gap must be a whole number of "
                              "genes, 1 or more", f"but it is {gap}.")
            status, output = self.dry_run({"traits.max_gene_gap": gap})
            self.assertEqual(status, 0, output[-3000:])

    def test_traits_block_written_as_on_stops(self):
        self.assert_stops({"traits": BARE_WORD_SLOT}, "on",
                          "[BacFlux] traits is a block", "run: true or run: false")

    # ── Database settings a run does not use ──
    # A local copy (directories.*_db) or a download link is checked only in a run
    # that reads it, so a path left over from another project, or a copy that has
    # since moved, cannot stop a run that never opens it (00_common.smk, section 2,
    # the list above VS2DB).

    def test_card_db_is_checked_only_in_the_modes_with_short_reads(self):
        # CARD is read only by the read-mapping AMR leg, which exists only in the
        # two modes with short reads. There a wrong card_db stops the run; in
        # nanopore and contigs mode it is never read, so the run is planned.
        missing = os.path.join(self.tmp.name, "no_such_card_db")
        for mode in ("illumina", "hybrid"):
            with self.subTest(mode=mode):
                self.assert_stops({"mode": mode, "directories.card_db": missing}, None,
                                  "[BacFlux] directories.card_db points at")
        contigs_folder = self.stub_samples("card_db_contigs", "SAMPLE1", (".fasta",))
        for changes in ({"mode": "nanopore", "directories.card_db": missing},
                        {"mode": "contigs", "input.contigs_dir": contigs_folder,
                         "directories.card_db": missing}):
            with self.subTest(changes=changes):
                status, output = self.dry_run(changes)
                self.assertEqual(status, 0, output[-3000:])

    def test_a_local_card_copy_is_announced_only_in_a_run_that_reads_it(self):
        # A valid copy of CARD (a stub holding aro_index.tsv, the file the check
        # looks for) is announced with "Using the local CARD database ..." in
        # illumina, which reads it, and not in nanopore, which does not.
        card = os.path.join(self.tmp.name, "card_stub_announced")
        os.makedirs(card, exist_ok=True)
        open(os.path.join(card, "aro_index.tsv"), "w").close()
        status, output = self.dry_run({"mode": "illumina", "directories.card_db": card})
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("Using the local CARD database", output)
        status, output = self.dry_run({"mode": "nanopore", "directories.card_db": card})
        self.assertEqual(status, 0, output[-3000:])
        self.assertNotIn("Using the local CARD database", output)

    def test_phage_databases_are_checked_only_for_the_caller_in_use(self):
        # VirSorter2's database is read only with phage.caller: virsorter2, and
        # geNomad's database and link only with phage.caller: genomad. Each one
        # stops a run that uses it, and is ignored by a run with the other caller.
        missing = os.path.join(self.tmp.name, "no_such_phage_db")
        zip_link = "https://example.org/genomad_db_v1.9.zip"
        self.assert_stops({"phage.caller": "virsorter2", "directories.vs2_db": missing}, None,
                          "[BacFlux] directories.vs2_db points at")
        self.assert_stops({"phage.caller": "genomad", "directories.genomad_db": missing}, None,
                          "[BacFlux] directories.genomad_db points at")
        self.assert_stops({"phage.caller": "genomad", "links.genomad_link": zip_link}, None,
                          "[BacFlux] Invalid links.genomad_link")
        for changes in ({"phage.caller": "genomad", "directories.vs2_db": missing},
                        {"phage.caller": "virsorter2", "directories.genomad_db": missing},
                        {"phage.caller": "virsorter2", "links.genomad_link": zip_link}):
            with self.subTest(changes=changes):
                status, output = self.dry_run(changes)
                self.assertEqual(status, 0, output[-3000:])

    def test_a_local_virsorter2_copy_is_announced_only_with_virsorter2(self):
        # A valid copy of the VirSorter2 database (a stub holding Done_all_setup,
        # the file the check looks for) is announced with "Using the local
        # VirSorter2 database ..." when VirSorter2 is the phage caller, and not
        # when geNomad is.
        vs2 = os.path.join(self.tmp.name, "vs2_stub_announced")
        os.makedirs(vs2, exist_ok=True)
        open(os.path.join(vs2, "Done_all_setup"), "w").close()
        status, output = self.dry_run({"phage.caller": "virsorter2", "directories.vs2_db": vs2})
        self.assertEqual(status, 0, output[-3000:])
        self.assertIn("Using the local VirSorter2 database", output)
        status, output = self.dry_run({"phage.caller": "genomad", "directories.vs2_db": vs2})
        self.assertEqual(status, 0, output[-3000:])
        self.assertNotIn("Using the local VirSorter2 database", output)

    def test_a_local_card_copy_needs_no_card_link(self):
        # With directories.card_db set, rule download_amr_db_local links the copy
        # into the output folder, and download_amr_db, the one rule that reads
        # links.card_link, is not defined. So the link may stay empty. With neither
        # set, the run stops and names both keys. Checked in both modes that have
        # short reads.
        card = os.path.join(self.tmp.name, "card_stub")
        os.makedirs(card, exist_ok=True)
        open(os.path.join(card, "aro_index.tsv"), "w").close()
        for mode in ("illumina", "hybrid"):
            with self.subTest(mode=mode):
                status, output = self.dry_run({"mode": mode, "directories.card_db": card,
                                               "links.card_link": ""})
                self.assertEqual(status, 0, output[-3000:])
                self.assertIn("rule download_amr_db_local", output)
                self.assertNotIn("rule download_amr_db:", output)
                self.assert_stops({"mode": mode, "links.card_link": ""}, None,
                                  f"[BacFlux] mode={mode} runs the read-based CARD AMR leg",
                                  "'links.card_link'", "'directories.card_db'")

    # ── Link and Flye-mode stops: [BacFlux] messages that say what to give ──

    def test_a_missing_dbcan_link_stops_and_says_why_it_is_needed(self):
        # links.dbcan_link is required in every run, also with a copy of dbCAN of
        # your own in directories.dbcan_db: nothing is downloaded then, but the
        # database folder is still named after the link's archive. The message
        # says so, with or without such a copy.
        dbcan = os.path.join(self.tmp.name, "dbcan_stub")
        os.makedirs(dbcan, exist_ok=True)
        open(os.path.join(dbcan, "dbCAN.hmm"), "w").close()
        for changes in ({"links.dbcan_link": ""},
                        {"links.dbcan_link": "", "directories.dbcan_db": dbcan}):
            with self.subTest(changes=changes):
                self.assert_stops(changes, None,
                                  "[BacFlux] links.dbcan_link is missing or empty",
                                  "directories.dbcan_db", "config/config.yaml")

    def test_link_and_flye_mode_stops_are_bacflux_messages(self):
        # A dbCAN or CheckV link that is not a .tar.gz archive, and a Flye mode
        # that is not one of the three, stop the run with a [BacFlux] message that
        # names the key and the value, not with a bare Python error, so that every
        # stop in the table "What is checked before anything starts"
        # (docs/reference/configuration.md) begins with [BacFlux]. A dbCAN link
        # copied from Zenodo's download button, ending in ?download=1, gets the
        # advice to remove that ending. The Flye mode is checked in both modes
        # that run Flye, each under its own block of parameters.
        cases = (
            ({"links.dbcan_link": "https://example.org/dbcan_db_v5.1.2.zip"},
             "[BacFlux] Invalid links.dbcan_link", "got 'dbcan_db_v5.1.2.zip'"),
            ({"links.dbcan_link": "https://zenodo.org/records/18622157/files/"
                                  "dbcan_db_v5.1.2.tar.gz?download=1"},
             "[BacFlux] Invalid links.dbcan_link", "got 'dbcan_db_v5.1.2.tar.gz?download=1'",
             "remove ?download=1"),
            ({"links.checkv_link": "https://example.org/checkv-db-v1.5.zip"},
             "[BacFlux] Invalid links.checkv_link", "got 'checkv-db-v1.5.zip'"),
            ({"mode": "nanopore", "parameters.nanopore.flye_input_mode": "nano-corr"},
             "[BacFlux] parameters.nanopore.flye_input_mode is 'nano-corr'",
             "auto, nano-raw, nano-hq"),
            ({"mode": "hybrid", "parameters.hybrid.flye_input_mode": "nano-corr"},
             "[BacFlux] parameters.hybrid.flye_input_mode is 'nano-corr'",
             "auto, nano-raw, nano-hq"),
        )
        for changes, *fragments in cases:
            with self.subTest(changes=changes):
                status, output = self.dry_run(changes)
                self.assertEqual(status, 1, output[-3000:])
                for fragment in fragments:
                    self.assertIn(fragment, output, output[-3000:])
                self.assertNotIn("ValueError", output, output[-3000:])

    # ── An incomplete copy of the repository ──

    def test_a_copy_without_the_modes_rule_files_stops(self):
        # A copy of workflow/ whose rules/illumina/ folder is missing, and then
        # present but empty, as an incomplete copy or download of the repository
        # can leave it. Without those rule files nothing could be made, so the run
        # must stop before any job, with a [BacFlux] message that names the folder
        # and says to get BacFlux again (workflow/Snakefile, step 2, says why it
        # must never go on with nothing to make). The copy lives in this test's
        # temporary directory, so the repository itself is never touched.
        copy_root = os.path.join(self.tmp.name, "incomplete_copy")
        shutil.copytree(os.path.join(REPO, "workflow"), os.path.join(copy_root, "workflow"),
                        ignore=shutil.ignore_patterns("__pycache__"))
        mode_folder = os.path.join(copy_root, "workflow", "rules", "illumina")
        shutil.rmtree(mode_folder)
        path = os.path.join(self.tmp.name, "incomplete_copy.yaml")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(yaml.safe_dump(self.base_config, sort_keys=False))
        for variant in ("folder missing", "folder empty"):
            if variant == "folder empty":
                os.makedirs(mode_folder)
            with self.subTest(variant=variant):
                result = subprocess.run(
                    [SNAKEMAKE, "-n", "--cores", "1",
                     "--snakefile", os.path.join(copy_root, "workflow", "Snakefile"),
                     "--configfile", path],
                    cwd=self.tmp.name, capture_output=True, text=True, timeout=600,
                )
                output = result.stdout + result.stderr
                self.assertEqual(result.returncode, 1, output[-3000:])
                self.assertIn("[BacFlux] mode is illumina, but workflow/rules/illumina/ holds "
                              "no rule file", output)
                self.assertIn("clone or download BacFlux again", output)


class RemoveDefaultTemporaryFolderTest(unittest.TestCase):
    """The default folder for temporary files is deleted after a success, nothing else.

    remove_default_temporary_folder() in 00_common.smk is what the onsuccess: handler
    of workflow/Snakefile calls at the end of a run that succeeded. These tests call
    it directly, on folders made in a temporary directory; they need no Snakemake.
    00_common.smk cannot be imported as Python (it holds Snakemake keywords such as
    wildcard_constraints:), so setUpClass copies the function's text and the four
    TMP_DIR_FROM_* texts it compares with out of the file, and runs that code with
    the three modules the function uses.
    """

    @classmethod
    def setUpClass(cls):
        common = os.path.join(REPO, "workflow", "rules", "shared", "00_common.smk")
        with open(common) as handle:
            text = handle.read()
        # The four lines TMP_DIR_FROM_... = "...": where the folder came from.
        constants = re.findall(r'^TMP_DIR_FROM_[A-Z]+ = "[^"\n]*"$', text, re.MULTILINE)
        assert len(constants) == 4, constants
        # The function: from its def line to the next line that starts at the left
        # margin (the next top-level statement); its own lines are all indented.
        start = text.index("def remove_default_temporary_folder(")
        end = re.compile(r"\n(?=\S)").search(text, start).start()
        code = "\n".join(constants) + "\n\n" + text[start:end] + "\n"
        namespace = {"os": os, "shutil": shutil, "sys": sys}
        exec(code, namespace)
        cls.remove = staticmethod(namespace["remove_default_temporary_folder"])
        cls.sources = {name: namespace[name] for name in namespace if name.startswith("TMP_DIR_FROM_")}

    def setUp(self):
        # A fresh folder per test, laid out like an output folder: tmp/ for the
        # temporary files and, beside it, logs/run_outcome.tsv, which the deletion
        # must leave as it is. outside/ stands for a folder elsewhere on the disk
        # that a link inside tmp/ points to.
        self.work = tempfile.TemporaryDirectory()
        self.output_dir = os.path.join(self.work.name, "out")
        self.folder = os.path.join(self.output_dir, "tmp")
        self.outside = os.path.join(self.work.name, "outside")
        os.makedirs(os.path.join(self.output_dir, "logs"))
        os.makedirs(self.outside)
        self.outcome_table = os.path.join(self.output_dir, "logs", "run_outcome.tsv")
        with open(self.outcome_table, "w") as handle:
            handle.write("finished\toutcome\n2026-01-01T10:00:00\tsuccess\n")
        self.precious = os.path.join(self.outside, "precious.txt")
        with open(self.precious, "w") as handle:
            handle.write("not BacFlux's\n")

    def tearDown(self):
        # A test may leave a folder without write permission behind it; give it
        # back so that the temporary directory can be removed.
        for root, folders, _files in os.walk(self.work.name):
            for name in folders:
                path = os.path.join(root, name)
                if not os.path.islink(path):
                    os.chmod(path, 0o700)
        self.work.cleanup()

    def fill_folder(self):
        """Make tmp/ as a real run leaves it: a file, a folder within a folder, a link."""
        nested = os.path.join(self.folder, "amrfinder.Ab12Cd", "sub")
        os.makedirs(nested)
        with open(os.path.join(self.folder, "scratch.txt"), "w") as handle:
            handle.write("scratch\n")
        with open(os.path.join(nested, "part.tsv"), "w") as handle:
            handle.write("a\tb\n")
        os.symlink(self.outside, os.path.join(self.folder, "link_to_outside"))

    def call(self, folder, source):
        """Run the function; return what it printed to standard error."""
        printed = io.StringIO()
        with contextlib.redirect_stderr(printed):
            self.remove(folder, source)
        return printed.getvalue()

    def test_the_default_folder_goes_with_everything_in_it(self):
        self.fill_folder()
        printed = self.call(self.folder, self.sources["TMP_DIR_FROM_DEFAULT"])
        self.assertEqual(printed, "")
        self.assertFalse(os.path.lexists(self.folder))
        # The link was removed, not followed: the folder it pointed to, and the
        # file in it, are still there. So is the outcome table beside tmp/.
        with open(self.precious) as handle:
            self.assertEqual(handle.read(), "not BacFlux's\n")
        with open(self.outcome_table) as handle:
            self.assertEqual(handle.read(), "finished\toutcome\n2026-01-01T10:00:00\tsuccess\n")

    def test_a_folder_from_any_other_source_is_left_alone(self):
        # The decision rests on where the folder came from, never on its path: the
        # same <output_dir>/tmp, named by the user, stays with all its contents.
        self.fill_folder()
        for name in ("TMP_DIR_FROM_CONFIG", "TMP_DIR_FROM_SHELL", "TMP_DIR_FROM_SNAKEMAKE"):
            with self.subTest(source=name):
                printed = self.call(self.folder, self.sources[name])
                self.assertEqual(printed, "")
                self.assertTrue(os.path.isfile(os.path.join(self.folder, "scratch.txt")))
                self.assertTrue(os.path.islink(os.path.join(self.folder, "link_to_outside")))
        # With --default-resources tmpdir= the start-up code has no folder (None).
        self.assertEqual(self.call(None, self.sources["TMP_DIR_FROM_SNAKEMAKE"]), "")

    def test_a_missing_folder_is_fine(self):
        printed = self.call(self.folder, self.sources["TMP_DIR_FROM_DEFAULT"])
        self.assertEqual(printed, "")
        self.assertTrue(os.path.isfile(self.outcome_table))

    def test_a_folder_that_is_a_link_gives_a_note_and_is_not_followed(self):
        # BacFlux deletes nothing through a link: a link in the folder's place stays,
        # with the folder it points to and the file in it, and one NOTE line says
        # why, instead of an error.
        os.symlink(self.outside, self.folder)
        printed = self.call(self.folder, self.sources["TMP_DIR_FROM_DEFAULT"])
        self.assertIn(f"[BacFlux] NOTE: the run succeeded, but its folder for temporary "
                      f"files, '{self.folder}', is a link, and BacFlux deletes nothing "
                      f"through a link", printed)
        self.assertTrue(os.path.islink(self.folder))
        self.assertTrue(os.path.isfile(self.precious))

    @unittest.skipIf(os.geteuid() == 0, "the root user may delete a file in any folder")
    def test_a_file_that_cannot_be_deleted_gives_a_note(self):
        # A folder inside tmp/ without write permission: the file in it cannot be
        # deleted, as with a file that another user's job left. The function reports
        # it in one NOTE line and raises nothing.
        self.fill_folder()
        locked = os.path.join(self.folder, "amrfinder.Ab12Cd", "sub")
        os.chmod(locked, 0o500)
        printed = self.call(self.folder, self.sources["TMP_DIR_FROM_DEFAULT"])
        self.assertIn("[BacFlux] NOTE: the run succeeded, but BacFlux could not delete", printed)
        self.assertIn("Permission denied", printed)
        self.assertTrue(os.path.isfile(os.path.join(locked, "part.tsv")))


class TemporaryFolderChoiceTest(unittest.TestCase):
    """How the choice of the folder for temporary files reads --default-resources.

    _temporary_folder() in 00_common.smk leaves the folder to Snakemake when its
    --default-resources names a tmpdir, and chooses one itself otherwise. Snakemake
    hands those settings over in one of two shapes. From the command line: an
    object whose .args lists them as name=value texts, with Snakemake's own default,
    tmpdir=system_tmpdir, among them whenever --default-resources is given at all
    (TestConfigYamlBooleans dry-runs that case for real). From a Python program
    that drives Snakemake through its programming interface: possibly a plain
    name -> value mapping, which has no .args. These tests call the function on
    both shapes, without Snakemake. As in RemoveDefaultTemporaryFolderTest,
    setUpClass copies the function's text and the four TMP_DIR_FROM_* texts out of
    the file, and runs that code with stand-ins for what the function reads from
    the rest of 00_common.smk: the config, Snakemake's workflow object, OUT, and
    the check for YAML's on/off (_stop_on_yaml_bool), which lets text through.
    """

    # The folder the stand-in config names in directories.tmp_dir: the one
    # BacFlux picks whenever --default-resources leaves the choice to it.
    FROM_CONFIG = "/nonexistent/from_config"

    @classmethod
    def setUpClass(cls):
        common = os.path.join(REPO, "workflow", "rules", "shared", "00_common.smk")
        with open(common) as handle:
            text = handle.read()
        # The four lines TMP_DIR_FROM_... = "...": where the folder came from.
        constants = re.findall(r'^TMP_DIR_FROM_[A-Z]+ = "[^"\n]*"$', text, re.MULTILINE)
        assert len(constants) == 4, constants
        # The function: from its def line to the next line that starts at the left
        # margin (the next top-level statement); its own lines are all indented.
        start = text.index("def _temporary_folder(")
        end = re.compile(r"\n(?=\S)").search(text, start).start()
        code = "\n".join(constants) + "\n\n" + text[start:end] + "\n"
        cls.namespace = {
            "os": os,
            "config": {"directories": {"tmp_dir": cls.FROM_CONFIG}},
            "OUT": "/nonexistent/out",
            "_stop_on_yaml_bool": lambda name, value, what: None,
        }
        exec(code, cls.namespace)

    def choose(self, default_resources):
        """Run _temporary_folder() as if Snakemake held default_resources; return
        its (folder, where it came from)."""
        resource_settings = types.SimpleNamespace(default_resources=default_resources)
        self.namespace["workflow"] = types.SimpleNamespace(resource_settings=resource_settings)
        return self.namespace["_temporary_folder"]()

    def test_command_line_settings_without_a_named_tmpdir_leave_the_choice_to_bacflux(self):
        # No --default-resources at all (None in Snakemake 9.27.1), and one without
        # a tmpdir, as in the cluster command of the docs: Snakemake still lists
        # its own default, tmpdir=system_tmpdir, which names no folder.
        chosen_by_bacflux = (self.FROM_CONFIG, self.namespace["TMP_DIR_FROM_CONFIG"])
        self.assertEqual(self.choose(None), chosen_by_bacflux)
        command_line = types.SimpleNamespace(
            args=["mem_mb=8000", "runtime=240", "tmpdir=system_tmpdir"])
        self.assertEqual(self.choose(command_line), chosen_by_bacflux)

    def test_a_tmpdir_named_on_the_command_line_is_left_to_snakemake(self):
        command_line = types.SimpleNamespace(
            args=["mem_mb=8000", "tmpdir='/nonexistent/flag_tmp'"])
        self.assertEqual(self.choose(command_line),
                         (None, self.namespace["TMP_DIR_FROM_SNAKEMAKE"]))

    def test_a_plain_mapping_from_a_python_program_is_read_too(self):
        # A plain mapping has no .args: its entries are read instead, so it
        # neither stops the start-up code with an error nor hides a tmpdir.
        self.assertEqual(self.choose({"mem_mb": 1000}),
                         (self.FROM_CONFIG, self.namespace["TMP_DIR_FROM_CONFIG"]))
        self.assertEqual(self.choose({"mem_mb": 1000, "tmpdir": "/nonexistent/api_tmp"}),
                         (None, self.namespace["TMP_DIR_FROM_SNAKEMAKE"]))


class ConfigBlockListTest(unittest.TestCase):
    """The block check covers every block the shipped template has.

    00_common.smk keeps its list of blocks (_CONFIG_BLOCKS) by hand. If a new block
    is added to config/config.yaml and not to that list, a user who writes it as a
    single value gets no [BacFlux] stop, only the old silent default or a bare
    Python error. This test reads both and fails when they differ. It needs no
    Snakemake: it compares the template's nested settings with the list's text.
    """

    def test_every_template_block_is_checked(self):
        # Every key in the template whose value is itself a set of settings (a
        # mapping), named by its dotted path, e.g. "parameters.decontamination".
        with open(TEMPLATE) as handle:
            template = yaml.safe_load(handle)
        template_blocks = set()
        pending = [("", template)]
        while pending:
            prefix, mapping = pending.pop()
            for key, value in mapping.items():
                if isinstance(value, dict):
                    dotted = prefix + key
                    template_blocks.add(dotted)
                    pending.append((dotted + ".", value))

        # The names inside the _CONFIG_BLOCKS = ( ... ) tuple in 00_common.smk.
        common = os.path.join(REPO, "workflow", "rules", "shared", "00_common.smk")
        with open(common) as handle:
            text = handle.read()
        start = text.index("_CONFIG_BLOCKS = (")
        end = text.index(")", start)
        listed_blocks = set(re.findall(r'"([A-Za-z0-9_.]+)"', text[start:end]))

        self.assertEqual(template_blocks, listed_blocks)


class ConfigNumberKeyListTest(unittest.TestCase):
    """Every number key in the template is checked against a bare on/off.

    The rule files check each number key by name, one call per key. If a number key
    is added to config/config.yaml without that call, a bare on/off in it is read as
    1 or 0 without a word. This test compares three lists: the template's number
    keys, NUMBER_KEYS above (what the dry-run test loops over), and the keys named
    in the rule files' checks. It needs no Snakemake.
    """

    def test_every_template_number_key_is_checked(self):
        # Every setting in the template whose value is a number. bool is excluded
        # by name because Python counts True and False as numbers too.
        with open(TEMPLATE) as handle:
            template = yaml.safe_load(handle)
        template_numbers = set()
        pending = [("", template)]
        while pending:
            prefix, mapping = pending.pop()
            for key, value in mapping.items():
                if isinstance(value, dict):
                    pending.append((prefix + key + ".", value))
                elif isinstance(value, (int, float)) and not isinstance(value, bool):
                    template_numbers.add(prefix + key)

        # The keys the rule files check: the first argument of every
        # _config_number(...) call, plus resources.<key> for every
        # _whole_number("<key>", ...) call, which runs the same check.
        rules = os.path.join(REPO, "workflow", "rules", "shared")
        text = ""
        for name in ("00_common.smk", "80_mobilome.smk"):
            with open(os.path.join(rules, name)) as handle:
                text += handle.read()
        checked = set(re.findall(r'_config_number\(\s*"([a-z0-9_.]+)"', text))
        checked |= {"resources." + key for key in re.findall(r'_whole_number\("([a-z_]+)"', text)}

        self.assertEqual(template_numbers, set(NUMBER_KEYS))
        self.assertEqual(template_numbers, checked)


if __name__ == "__main__":
    unittest.main()
