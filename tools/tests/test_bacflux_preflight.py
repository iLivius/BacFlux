"""Tests of BacFlux's own checks in tools/preflight.py, on small made-up folders.

What is tested: that each check passes, warns or fails when it should; and that the values preflight.py repeats
from the workflow (marker files, the 75-byte limit, the oldest Snakemake) are still the workflow's own.
The checks every BioFlux workflow shares are tested in test_preflight_lib.py. No tool or database is needed."""
import gzip
import re

import preflight
import pytest
from preflight_lib import FAIL, PASS, WARN

COMMON = (preflight.REPO_ROOT / "workflow/rules/shared/00_common.smk").read_text(encoding="utf-8")


# ------------------------------------------------------------------ made-up data

@pytest.fixture
def databases(tmp_path):
    """The five databases as tiny files, complete by the preflight's own list, with a BLAST database in two
    volumes. The files hold a word each, because the preflight warns about an empty one. Returns the directories
    block of a run config that points at them."""
    directories = {}
    for key, _, files in preflight.DATABASES:
        folder = tmp_path / "db" / key.split(".")[1]
        for name in files:
            (folder / name).parent.mkdir(parents=True, exist_ok=True)
            (folder / name).write_text("data")
        directories[key.split(".")[1]] = str(folder)
    blast = tmp_path / "db" / "blast_db"
    (blast / "core_nt.nal").write_text('TITLE Core nucleotide\nDBLIST "core_nt.00" "core_nt.01"\n')
    (blast / "core_nt.00.nsq").write_text("data")
    (blast / "core_nt.01.nsq").write_text("data")
    directories["output_dir"] = str(tmp_path / "out")
    return directories


def write_reads(folder, sample, header_entry=""):
    """One sample's Nanopore file with two reads; header_entry is what the basecaller wrote after the read name."""
    folder.mkdir(parents=True, exist_ok=True)
    record = f"@read {header_entry}\nACGTTGCAACGT\n+\nIIIIIIIIIIII\n"
    with gzip.open(folder / f"{sample}_ont.fastq.gz", "wt") as handle:
        handle.write(record * 2)


def nanopore_config(folder, model):
    return {"mode": "nanopore", "input": {"nanopore_dir": str(folder)},
            "parameters": {"nanopore": {"medaka_model": model}}}


def by_name(checks):
    return {check.name: check for check in checks}


R9_ENTRY = "model_version_id=2021-05-17_dna_r9.4.1_minion_384_d37a2ab9"
R10_ENTRY = "basecall_model_version_id=dna_r10.4.1_e8.2_400bps_sup@v4.3.0"
R10_FAST_ENTRY = "basecall_model_version_id=dna_r10.4.1_e8.2_400bps_fast@v4.3.0"


# ------------------------------------------------------------------ databases

def test_complete_databases_pass(databases):
    checks = preflight.database_checks({"directories": databases})
    assert {check.status for check in checks} == {PASS}
    assert "all 2 volumes" in by_name(checks)["BLAST volumes"].message


@pytest.mark.parametrize("key, name, files", preflight.DATABASES)
def test_each_missing_marker_file_fails_its_database(databases, tmp_path, key, name, files):
    for marker in files:
        path = tmp_path / "db" / key.split(".")[1] / marker
        path.unlink()
        check = by_name(preflight.database_checks({"directories": databases}))[name]
        assert check.status == FAIL and marker in check.message
        path.write_text("data")


def test_an_empty_config_lists_all_five_databases_as_missing():
    failed = [check for check in preflight.database_checks({}) if check.status == FAIL]
    assert [check.message for check in failed] == [f"{key} is empty" for key, _, _ in preflight.DATABASES]


def test_a_missing_blast_volume_fails(databases, tmp_path):
    (tmp_path / "db/blast_db/core_nt.01.nsq").unlink()
    check = by_name(preflight.database_checks({"directories": databases}))["BLAST volumes"]
    assert check.status == FAIL and "1 of the 2 volumes" in check.message and "core_nt.01" in check.message


def test_a_blast_database_in_one_volume_passes_and_another_name_fails(databases, tmp_path):
    (tmp_path / "db/blast_db/nt_prok.nin").write_text("data")
    config = {"directories": databases, "parameters": {"nt_version": "nt_prok"}}
    assert by_name(preflight.database_checks(config))["BLAST volumes"].status == PASS
    config["parameters"]["nt_version"] = "nt"
    assert by_name(preflight.database_checks(config))["BLAST volumes"].status == FAIL


def test_the_first_marker_file_is_the_one_bacflux_checks_at_start_up():
    # 00_common.smk: _required_database_dir("bakta_db", "version.json", ...), and os.path.join("metadata",
    # "metadata.txt") for GTDB-Tk. If BacFlux looks for another file one day, preflight.py must follow.
    for key, _, files in preflight.DATABASES:
        call = re.search(rf'_required_database_dir\(\s*"{key.split(".")[1]}",(.*?),\n', COMMON, re.DOTALL)
        assert call is not None, key
        assert re.findall(r'"([^"]+)"', call.group(1)) == files[0].split("/"), key


# ------------------------------------------------------------------ what BacFlux will fetch

@pytest.mark.parametrize("settings, expected", [
    ({}, {"dbCAN", "antiSMASH", "CheckV", "VirSorter2"}),
    ({"phage": {"caller": "genomad"}}, {"dbCAN", "antiSMASH", "CheckV", "geNomad"}),
    ({"baktfold": {"run": True}}, {"dbCAN", "antiSMASH", "CheckV", "VirSorter2", "Baktfold"}),
    ({"traits": {"run": True}}, {"dbCAN", "antiSMASH", "CheckV", "VirSorter2", "Baktfold", "EcoFoldDB"}),
    ({"directories": {"checkv_db": "/db/checkv"}}, {"dbCAN", "antiSMASH", "VirSorter2"}),
])
def test_databases_to_fetch_follow_the_settings(settings, expected):
    assert {name for name, _ in preflight.databases_to_fetch(settings)} == expected


def test_a_database_already_in_the_output_folder_is_not_fetched(tmp_path):
    (tmp_path / "07.phages/checkv_db").mkdir(parents=True)
    names = {name for name, _ in preflight.databases_to_fetch({"directories": {"output_dir": str(tmp_path)}})}
    assert "CheckV" not in names and "dbCAN" in names


def test_the_output_folder_needs_room_for_the_databases_still_to_fetch(tmp_path):
    config = {"directories": {"output_dir": str(tmp_path / "out")}}
    assert "need 50 GB" in preflight.output_space_check(config, "directories.output_dir").message
    config["traits"] = {"run": True}
    assert "need 73 GB" in preflight.output_space_check(config, "directories.output_dir").message
    assert preflight.output_space_check({}, "directories.output_dir").status == FAIL


# ------------------------------------------------------------------ the temporary folder

def test_the_temporary_folder_is_chosen_in_bacflux_order(tmp_path, monkeypatch):
    config = {"directories": {"output_dir": str(tmp_path), "tmp_dir": "/data/tmp"}}
    monkeypatch.setenv("TMPDIR", "/scr")
    assert preflight.temporary_folder(config, {}) == ("/data/tmp", "directories.tmp_dir")
    config["directories"]["tmp_dir"] = ""
    assert preflight.temporary_folder(config, {}) == ("/scr", "TMPDIR")
    monkeypatch.setenv("TMPDIR", "/tmp/")  # /tmp is passed over, however it is written
    assert preflight.temporary_folder(config, {})[0] == f"{tmp_path.resolve()}/tmp"
    monkeypatch.delenv("TMPDIR")
    assert preflight.temporary_folder(config, {"tmpdir": "/facts"}) == ("/facts", "TMPDIR")
    assert preflight.temporary_folder(config, {})[0] == f"{tmp_path.resolve()}/tmp"


@pytest.mark.parametrize("folder, status", [
    ("/" + "a" * 74, PASS),        # 75 bytes
    ("/" + "a" * 75, FAIL),        # 76 bytes
    ("/" + "a" * 73 + "ü", FAIL),  # 75 characters, but ü takes two bytes
])
def test_the_temporary_folder_has_at_most_75_bytes(folder, status, monkeypatch):
    monkeypatch.setattr(preflight, "NEED_TMPDIR_GB", 0)
    assert preflight.temporary_folder_checks({"directories": {"tmp_dir": folder}}, {})[0].status == status


def test_the_limits_are_the_workflows_own():
    limit = re.search(r"^TMP_DIR_MAX_BYTES = (\d+) - (\d+)$", COMMON, re.MULTILINE)
    assert int(limit.group(1)) - int(limit.group(2)) == preflight.TMP_DIR_MAX_BYTES
    snakefile = (preflight.REPO_ROOT / "workflow/Snakefile").read_text(encoding="utf-8")
    assert f'min_version("{preflight.MIN_SNAKEMAKE}")' in snakefile


# ------------------------------------------------------------------ the Medaka model

@pytest.mark.parametrize("entry, model, status, words", [
    ("", "auto", FAIL, "name no basecaller model"),               # reads from SRA or ENA
    ("", None, FAIL, "name no basecaller model"),                 # an empty key means auto
    (R9_ENTRY, "auto", FAIL, "covers only R10.4.1"),              # auto never covers R9.4.1
    (R10_FAST_ENTRY, "auto", FAIL, "covers only R10.4.1"),        # nor reads basecalled in fast mode
    (R10_ENTRY, "auto", PASS, "R10.4.1"),
    ("", "r941_min_hac_g507", WARN, "nothing in the files confirms it"),
    (R9_ENTRY, "r941_min_hac_g507", PASS, "fits"),
    (R9_ENTRY, "r1041_e82_400bps_bacterial_methylation", WARN, "which is for R9.4.1 flow cells"),
    (R9_ENTRY, False, PASS, "not polished"),                      # polishing switched off
])
def test_the_medaka_model_is_compared_with_the_read_headers(tmp_path, entry, model, status, words):
    write_reads(tmp_path / "reads", "S1", entry)
    checks = preflight.medaka_checks(nanopore_config(tmp_path / "reads", model))
    assert [check.status for check in checks] == [status]
    assert words in checks[0].message
    assert "ACGT" not in checks[0].message  # never a sequence


def test_many_samples_are_named_in_short(tmp_path):
    for number in range(1, 9):
        write_reads(tmp_path / "reads", f"S{number}")
    message = preflight.medaka_checks(nanopore_config(tmp_path / "reads", "auto"))[0].message
    assert "S1, S2, S3, S4, S5 and 3 more" in message


def test_no_medaka_check_without_nanopore_reads(tmp_path):
    assert preflight.medaka_checks({"mode": "illumina"}) == []
    assert preflight.medaka_checks(nanopore_config(tmp_path / "missing", "auto")) == []


# ------------------------------------------------------------------ a cleaned output folder

def finished_output(folder):
    """What the preflight looks for in the output folder of a finished Illumina run, databases included."""
    for name in ("01.reads/S1/illumina/S1_fastp.json", "01.reads/phix/phix.1.bt2",
                 "04.annotation/dbcan/S1/substrate_prediction.tsv", "04.annotation/dbcan/dbcan_db_v5.1.2/.verified.sha256",
                 "07.phages/checkv/S1/quality_summary.tsv", "07.phages/checkv_db/genome_db"):
        (folder / name).parent.mkdir(parents=True, exist_ok=True)
        (folder / name).touch()


def test_a_new_and_a_finished_output_folder_pass(tmp_path):
    assert preflight.cleaned_folder_check(tmp_path / "new").status == PASS
    finished_output(tmp_path / "done")
    assert preflight.cleaned_folder_check(tmp_path / "done").status == PASS


def test_a_cleaned_output_folder_fails_and_a_single_lost_database_warns(tmp_path):
    finished_output(tmp_path)
    (tmp_path / "01.reads/phix/phix.1.bt2").unlink()
    check = preflight.cleaned_folder_check(tmp_path)
    assert check.status == WARN and "the PhiX index" in check.message
    (tmp_path / "04.annotation/dbcan/dbcan_db_v5.1.2/.verified.sha256").unlink()
    (tmp_path / "07.phages/checkv_db/genome_db").unlink()
    (tmp_path / "07.phages/checkv_db").rmdir()
    check = preflight.cleaned_folder_check(tmp_path)
    assert check.status == FAIL and "cleaned" in check.message


# ------------------------------------------------------------------ the run config

@pytest.mark.parametrize("content", [
    b'links:\n  some_key: "made-up-token\n',  # the closing quote is missing
    b"mode: made-up-token \xff\n",            # not UTF-8
    b"made-up-token: 2026-13-45\n",           # a date that does not exist
])
def test_a_run_config_that_cannot_be_read_fails_without_showing_its_text(tmp_path, content):
    # A run config can hold a token, and the report is shown in the session.
    (tmp_path / "run.yaml").write_bytes(content)
    config, checks = preflight.load_config(tmp_path / "run.yaml")
    assert config == {} and [check.status for check in checks] == [FAIL]
    assert "made-up-token" not in checks[0].message


# ------------------------------------------------------------------ the whole report

def test_the_report_runs_on_the_shipped_template(config_dir, capsys):
    # config/config.yaml ships with empty paths: the five databases fail, and nothing crashes.
    code = preflight.main(["--config", str(preflight.REPO_ROOT / "config/config.yaml"), "--databases-only"])
    out = capsys.readouterr().out
    assert code == 2
    assert out.count("FAIL") == len(preflight.DATABASES)
