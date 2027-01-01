"""Tests that tools/monitor.yaml still describes BacFlux.

monitor.yaml repeats names and texts that live in the workflow: rule names, output files, config keys and the
messages of the points where BacFlux stops. When one of them changes in the workflow and not in monitor.yaml, the
status script would report a stage as pending for ever, or a known stop as an unknown failure. These tests fail
instead, and say which entry to change. No tool or database is needed."""
import re
from pathlib import Path

import pytest
import status
import yaml

TOOLS = Path(__file__).resolve().parents[1]
REPO = TOOLS.parent
MONITOR = status.load_monitor(TOOLS / "monitor.yaml")
TEMPLATE_CONFIG = yaml.safe_load((REPO / "config/config.yaml").read_text(encoding="utf-8"))

# The text of every rule file, and the names of all rules in them.
RULE_FILES = {path.name: path.read_text(encoding="utf-8") for path in sorted((REPO / "workflow/rules/shared").glob("*.smk"))}
ALL_RULES_TEXT = "\n".join(path.read_text(encoding="utf-8") for path in sorted((REPO / "workflow/rules").glob("*/*.smk")))
RULE_NAMES = set(re.findall(r"^\s*rule (\w+):", ALL_RULES_TEXT, re.MULTILINE))


# ------------------------------------------------------------------ names that must exist in the workflow

# These rules declare only a folder as their output, and the tool chooses the file names in it. For them the test
# looks for the folder, because no rule file names the file.
FOLDER_RULES = {"annotation", "functional_annotation", "secondary_metabolites_analysis", "cazyme_gene_cluster",
                "structure_annotation"}


@pytest.mark.parametrize("stage", MONITOR["stages"], ids=lambda stage: stage["name"])
def test_each_stage_names_a_rule_and_a_file_of_the_workflow(stage):
    assert stage["finished_rule"] in RULE_NAMES
    folder, file_name = stage["done_when"].rsplit("/", 1)
    if stage["finished_rule"] in FOLDER_RULES:
        wanted = ['"/' + folder.split("/", 1)[1] + '"']  # e.g. "/bakta/{sample}", as the rule writes it
    else:
        wanted = file_name.split("*")  # e.g. {sample}_fastp.json, or the two parts of gtdbtk.*.summary.tsv
    for part in wanted:
        assert part in ALL_RULES_TEXT, f"no rule file mentions {part}"


def test_each_stop_names_a_rule_of_the_workflow():
    assert {stop["rule"] for stop in MONITOR["stops"]} - RULE_NAMES == {"start-up"}


def test_the_config_keys_exist_in_the_template_config():
    launch = MONITOR["launch"]
    keys = [launch["output_dir_key"], launch["cores_key"], *launch["input_dir_keys"]]
    keys += [stage["when"]["key"] for stage in MONITOR["stages"] if "when" in stage]
    for key in keys:
        assert status._config_value(TEMPLATE_CONFIG, key) is not status._MISSING, key


def test_every_database_key_of_the_template_config_is_named():
    # The preflight says that the guard leaves a database unprotected only when input_dir_keys names its key.
    databases = {f"directories.{key}" for key in TEMPLATE_CONFIG["directories"] if key.endswith("_db")}
    assert databases and databases <= set(MONITOR["launch"]["input_dir_keys"])


def test_the_clean_up_scripts_are_the_repositorys_own():
    found = {path.name for folder in ("workflow/scripts", "miscellaneous") for path in (REPO / folder).glob("clean*.sh")}
    assert set(MONITOR["cleanup_scripts"]) == found


# ------------------------------------------------------------------ the stages of each mode

@pytest.mark.parametrize("mode, own, others", [
    ("illumina", {"Illumina reads trimmed", "reads against CARD"}, {"Medaka model checked", "final genome (hybrid)"}),
    ("nanopore", {"Medaka model checked", "final genome (nanopore)"}, {"Illumina reads trimmed", "reads against CARD"}),
    ("hybrid", {"Illumina reads trimmed", "final genome (hybrid)"}, {"final genome (nanopore)"}),
    ("contigs", {"contamination screen"}, {"Illumina reads trimmed", "Nanopore reads filtered", "reads against CARD"}),
])
def test_a_mode_shows_only_its_own_stages(mode, own, others):
    stages, notes = status.applicable_stages(MONITOR, dict(TEMPLATE_CONFIG, mode=mode))
    names = {stage["name"] for stage in stages}
    assert own <= names and not others & names
    assert notes == []
    assert not {"Baktfold annotation", "trait profile", "mobility of the resistance genes"} & names  # off by default


# ------------------------------------------------------------------ messages

def test_every_start_up_message_of_bacflux_is_recognized():
    # Take each quoted text in 00_common.smk that starts with [BacFlux], fill its {...} fields with an example, and
    # ask monitor.yaml. Notes, warnings and the end-of-run lines are not stops. Two messages start with the path of
    # a trait table and are left out: only a changed copy of BacFlux can print them.
    example = {"key": "parameters.decontamination.mode", "_block": "phage", "label.capitalize()": "Illumina", "MODE": "hybrid"}
    messages = []
    for text in re.findall(r'"(\[BacFlux\] [^"]*)"', RULE_FILES["00_common.smk"]):
        text = re.sub(r"\{([^}]*)\}", lambda field: example.get(field.group(1), field.group(1)), text)
        if not re.match(r"\[BacFlux\] (NOTE|WARNING|ERROR run|RUN SUCCEEDED|descriptions_path|genes_tsv)", text):
            messages.append(text)
    assert len(messages) > 40
    patterns = [stop["match"] for stop in MONITOR["stops"] if stop["rule"] == "start-up"]
    missed = [text for text in messages if not any(re.search(pattern, text) for pattern in patterns)]
    assert missed == []


# A line as the user meets it, the rule it is reported for ("" for a known failure, which takes the failed job's
# rule), words of the reason, and the file and fragment of code that writes it.
SCRIPTS = "workflow/scripts/"
MESSAGES = [
    ("ERROR: Medaka could not work out a model from the reads. Medaka said:", "check_medaka_model", "flow cell",
     SCRIPTS + "12_medaka_check/medaka_model_check.py", "Medaka could not work out a model from the reads"),
    ("ERROR: Configured medaka_model 'r941_min_hac_g508' is not available in this Medaka version.", "check_medaka_model",
     "does not know the model", SCRIPTS + "12_medaka_check/medaka_model_check.py", "Configured medaka_model '"),
    ("ERROR: Medaka model 'r941_min_hac_g507' exists, but its weights are not stored on this computer and could not be "
     "downloaded", "check_medaka_model", "weights", SCRIPTS + "12_medaka_check/medaka_model_check.py", "but its weights are not"),
    ("[BacFlux] contamination screen, sample S1: no contigs were kept with mode 'auto'.", "select_contigs", "kept no contig",
     SCRIPTS + "10_decontam/select_contigs_by_taxonomy.py", ": no contigs were kept \""),
    ("[BacFlux] contamination screen, sample S1: the mode is include, but no genus to keep is given for this sample",
     "select_contigs", "no genus", SCRIPTS + "10_decontam/select_contigs_by_taxonomy.py", "to keep is given for this sample"),
    ("[BacFlux] univec_illumina: the file downloaded from https://x has the checksum a, not the one in "
     "links.univec_sha256, so it was NOT used", "univec_illumina", "adapter list", "workflow/rules/shared/20_qc.smk", "so it was NOT used"),
    ("ERROR: the dbCAN archive does not match its published checksum.", "", "incomplete",
     "workflow/rules/shared/40_annotation.smk", "does not match its published checksum"),
    ("ERROR: checksum mismatch for checkv-db-v1.5.tar.gz", "", "incomplete", "workflow/rules/shared/70_phage.smk", "checksum mismatch for"),
    ("ERROR: 10 connections in a row to tool2-mml.sjtu.edu.cn added nothing", "", "ICEberg",
     "workflow/rules/shared/80_mobilome.smk", "connections in a row to"),
    ("[BacFlux] scan S1: cannot read an input file: Compressed file ended before the end-of-stream marker", "", "damaged",
     SCRIPTS + "05_ont_adapters/find_ont_adapter.py", "cannot read an input file"),
]


def first_match(line, where):
    """The first stop, else the first known failure, that monitor.yaml finds in a line of a rule log or a console."""
    for entry in MONITOR["stops"] + MONITOR["failures"]:
        if entry["where"] == where and re.search(entry["match"], line):
            return entry
    return None


@pytest.mark.parametrize("line, rule, words, source, fragment", MESSAGES, ids=[row[0][:40] for row in MESSAGES])
def test_the_messages_of_bacflux_are_recognized_and_still_in_the_code(line, rule, words, source, fragment):
    entry = first_match(line, "rule_log")
    assert entry is not None
    assert entry.get("rule", "") == rule
    assert words in entry.get("reason", entry.get("cause"))
    assert fragment in (REPO / source).read_text(encoding="utf-8")


# Lines of other programs, as they appear in a rule log or on the console, and words of the cause reported.
@pytest.mark.parametrize("line, where, words", [
    ("urllib.error.URLError: <urlopen error [Errno -3] Temporary failure in name resolution>", "rule_log", "could not reach"),
    ("2026-11-15 10:00:00 ERROR 403: Forbidden.", "rule_log", "refused"),
    ("OSError: AF_UNIX path too long", "rule_log", "75 bytes"),
    ("markers.bin not found in the folder", "rule_log", "GTDB-Tk database"),
    ("[2026-11-15 10:00:00] ERROR: No disjointigs were assembled - please check if the read type is right", "rule_log", "Flye"),
    ("OSError: [Errno 28] No space left on device", "rule_log", "disk is full"),
    ("/usr/bin/bash: line 12: 4242 Killed                  gtdbtk classify_wf", "console", "memory"),
    ("Error: Directory cannot be locked. Please make sure that no other Snakemake process", "console", "launch folder"),
    ("Could not create conda environment from workflow/envs/bakta.yaml:", "console", "conda environment"),
    ("KeyError in file \"/repo/workflow/rules/shared/00_common.smk\", line 290:", "console", "mode"),
])
def test_known_messages_of_other_programs_are_recognized(line, where, words):
    entry = first_match(line, where)
    assert entry is not None and words in entry.get("reason", entry.get("cause"))


# ------------------------------------------------------------------ a whole run, as status.py reports it

def test_a_recorded_failure_is_reported_with_its_cause(tmp_path):
    # The console of a real run whose CONJScan download failed (cut short, paths replaced), with a small rule log.
    output = tmp_path / "output_hybrid"
    record = output / "bioflux/runs/20261109-153540-check"
    record.mkdir(parents=True)
    (output / "logs").mkdir()
    (output / "logs/mobilome_conjscan_models.log").write_text(
        "Installing the CONJScan model package.\nurllib.error.URLError: <urlopen error timed out>\n")
    console = (TOOLS / "tests/fixtures/bacflux_failed.log").read_text().replace("/scrubbed/output_hybrid", str(output))
    (record / "console.log").write_text("### bioflux attempt 1 started 2026-11-09 15:35:40\n" + console)
    (record / "status.txt").write_text("started 2026-11-09 15:35:40\nexit 1 2026-11-09 21:39:08\n")
    (record / "config.yaml").write_text(yaml.safe_dump(dict(TEMPLATE_CONFIG, mode="hybrid")))
    result = status.summarize(record, output, REPO, MONITOR)
    assert result["state"] == "failed"
    assert result["problem"]["kind"] == "known_failure"
    assert result["problem"]["rule"] == "conjscan_models"
    assert "could not reach its server" in result["problem"]["reason"]


def test_a_run_that_was_told_to_stop_is_interrupted_not_failed(tmp_path):
    # BacFlux writes "stopped" into logs/run_outcome.tsv after Ctrl-C or a kill signal.
    (tmp_path / "logs").mkdir()
    (tmp_path / MONITOR["outcome_file"]).write_text(
        "finished\toutcome\tfailed_jobs\tjob_logs\tsnakemake_log\n"
        "2026-12-29T10:00:00\tstopped\tannotation (sample=S1)\tlogs/annotation_S1.log\t-\n")
    result = status.summarize(None, tmp_path, None, MONITOR)
    assert result["state"] == "interrupted"
    assert result["problem"]["kind"] == "stopped_by_signal"
