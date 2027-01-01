# bioflux-agent-template 0.3.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import errno
import fcntl
import gzip
import json
import os
import subprocess
import sys
import threading
from collections import namedtuple
from pathlib import Path
from types import SimpleNamespace

import preflight_lib as pl
import pytest
import yaml

Usage = namedtuple("Usage", "total used free")
GB = 1024**3


def test_exit_code_and_text():
    checks = [pl.Check("disk", pl.PASS, "200.0 GB free"),
              pl.Check("TMPDIR", pl.FAIL, "too long (94 > 75)", fix="use a shorter TMPDIR")]
    assert pl.exit_code([]) == 0 and pl.exit_code(checks[:1]) == 0
    assert pl.exit_code([pl.Check("m", pl.WARN, "x")]) == 1 and pl.exit_code(checks) == 2
    assert pl.render_text(checks).splitlines() == [
        "PASS  disk: 200.0 GB free", "FAIL  TMPDIR: too long (94 > 75)",
        "      fix: use a shorter TMPDIR", "1 passed, 0 warnings, 1 failures"]


def test_render_json():
    data = json.loads(pl.render_json([pl.Check("a", pl.WARN, "m", "f")], "metaflux"))
    assert data["workflow"] == "metaflux" and data["template_version"] == "0.3.0"
    assert data["checks"] == [{"name": "a", "status": "WARN", "message": "m", "fix": "f"}]
    assert data["summary"] == {"pass": 0, "warn": 1, "fail": 0}


def test_machine_facts_round_trip(config_dir):
    assert pl.load_machine_facts() == {}
    facts = {"protected_roots": ["/data/db"], "tmpdir": "/data/tmp"}
    assert pl.save_machine_facts(facts) == config_dir / "machine.json"
    assert pl.load_machine_facts() == facts


def test_a_failed_save_leaves_the_old_machine_facts(config_dir, monkeypatch):
    pl.save_machine_facts({"protected_roots": ["/data/db"]})

    def full(*args):
        raise OSError(errno.ENOSPC, "No space left on device")
    monkeypatch.setattr(pl.os, "replace", full)
    with pytest.raises(OSError, match="No space"):
        pl.save_machine_facts({})
    assert pl.load_machine_facts() == {"protected_roots": ["/data/db"]}
    assert [path.name for path in config_dir.iterdir()] == ["machine.json"]


def test_malformed_machine_facts(config_dir):
    config_dir.mkdir()
    (config_dir / "machine.json").write_text("{not json")
    facts, problem = pl.check_machine_facts()
    assert facts == {} and problem.status == pl.FAIL and "machine.json" in problem.message
    assert "ask the user to repair" in problem.fix and "do not remove it" in problem.fix


CHANGES = [(pl.add_protected_roots, ["/data/new"], {"protected_roots": ["/data/a", "/data/b", "/data/new"]}),
           (pl.remove_protected_roots, ["/data/a"], {"protected_roots": ["/data/b"]}),
           (pl.set_machine_facts, {"tmpdir": "/t"}, {"protected_roots": ["/data/a", "/data/b"], "tmpdir": "/t"})]


@pytest.mark.parametrize("change, given, facts", CHANGES)
def test_a_change_of_the_machine_facts_waits_for_another_session(config_dir, change, given, facts):
    pl.save_machine_facts({"protected_roots": ["/data/a"]})
    with open(config_dir / "machine.lock", "w") as other:
        fcntl.flock(other, fcntl.LOCK_EX)
        thread = threading.Thread(target=change, args=(given,), daemon=True)
        thread.start()
        thread.join(0.3)
        assert thread.is_alive()
        pl.save_machine_facts({"protected_roots": ["/data/a", "/data/b"]})
    thread.join(10)
    assert not thread.is_alive() and pl.load_machine_facts() == facts


@pytest.mark.parametrize("change, given, facts", CHANGES)
@pytest.mark.parametrize("no_lock", ["cannot be opened", "cannot be locked"])
def test_a_change_of_the_machine_facts_goes_on_where_no_lock_can_be_had(config_dir, monkeypatch, no_lock, change,
                                                                       given, facts):
    pl.save_machine_facts({"protected_roots": ["/data/a", "/data/b"]})
    if no_lock == "cannot be opened":
        (config_dir / "machine.lock").mkdir()
    else:
        def refuse(*args):
            raise OSError(errno.ENOLCK, "No locks available")
        monkeypatch.setattr(pl.fcntl, "flock", refuse)
    change(given)
    assert pl.load_machine_facts() == facts


@pytest.mark.parametrize("change, given, facts", CHANGES)
def test_a_change_of_the_machine_facts_does_not_wait_for_ever(config_dir, monkeypatch, change, given, facts):
    pl.save_machine_facts({"protected_roots": ["/data/a", "/data/b"]})
    monkeypatch.setattr(pl, "LOCK_WAIT_SECONDS", 0.3)
    with open(config_dir / "machine.lock", "w") as other:
        fcntl.flock(other, fcntl.LOCK_EX)
        thread = threading.Thread(target=change, args=(given,), daemon=True)
        thread.start()
        thread.join(5)
        assert not thread.is_alive() and pl.load_machine_facts() == facts


def test_dotted_get():
    assert pl.dotted_get({"a": {"b": 3}}, "a.b") == 3
    assert pl.dotted_get({"a": {}}, "a.b", "x") == "x"


@pytest.mark.parametrize("free_gb,status", [(50, "FAIL"), (110, "WARN"), (200, "PASS")])
def test_check_free_space(monkeypatch, tmp_path, free_gb, status):
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: Usage(1000 * GB, 0, free_gb * GB))
    check = pl.check_free_space(tmp_path / "not/yet/created", 100, "output disk")
    assert check.status == status and f"{free_gb:.1f}" in check.message


@pytest.mark.parametrize("total,warn,status", [(31, None, "FAIL"), (250, 225, "PASS"), (128, 225, "WARN")])
def test_check_memory(monkeypatch, total, warn, status):
    monkeypatch.setattr(pl, "read_meminfo_total_gb", lambda: float(total))
    assert pl.check_memory(64, warn).status == status


def test_check_tmpdir(monkeypatch, tmp_path):
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: Usage(1000 * GB, 0, 500 * GB))
    long_dir = tmp_path / ("x" * 80)
    long_dir.mkdir()
    monkeypatch.setenv("TMPDIR", str(long_dir))
    assert pl.check_tmpdir(75, 4).status == "FAIL" and "75" in pl.check_tmpdir(75, 4).message
    monkeypatch.setenv("TMPDIR", str(tmp_path / "missing"))
    assert "falls back to /tmp" in pl.check_tmpdir(None, 4).message
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    assert pl.check_tmpdir(None, 4).status == "PASS"


def test_check_repo_root(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    check = pl.check_repo_root(tmp_path / "BacFlux")
    assert check.status == "WARN"
    assert "top folder: in a subfolder the skills load, but the guard does not" in check.fix
    assert pl.check_repo_root(tmp_path).status == "PASS"


def test_check_paths_exist(tmp_path):
    (tmp_path / "gtdb/metadata").mkdir(parents=True)
    (tmp_path / "gtdb/metadata/metadata.txt").write_text("VERSION_DATA=r232\n")
    checks = pl.check_paths_exist([
        ("GTDB", tmp_path / "gtdb", ["metadata/metadata.txt"]),
        ("Platon", tmp_path / "platon", ["mps.dmnd"]),
        ("GTDB skani", tmp_path / "gtdb", ["skani/database"]),
        ("GTDB both", tmp_path / "gtdb", ["metadata/metadata.txt", "skani/database"])])
    assert [c.status for c in checks] == ["PASS", "FAIL", "FAIL", "FAIL"]
    assert "skani/database" in checks[2].message and "skani/database" in checks[3].message


@pytest.mark.parametrize("markers, status, message", [
    (["full.db"], "PASS", "looks complete"),
    (["empty.db"], "WARN", ": empty.db is empty"),
    (["full.db", "empty.db", "*.dmnd"], "WARN", ": empty.db, *.dmnd are empty"),
    (["*.db"], "PASS", "looks complete"),  # one of the files holds something
    (["empty.db", "gone.db"], "FAIL", "lacks gone.db"),
    (["folder"], "PASS", "looks complete"),
    (["link.db"], "PASS", "looks complete"),
    (["dead.lnk"], "FAIL", "lacks dead.lnk"),
    (["*.lnk"], "FAIL", "lacks *.lnk"),
])
def test_check_paths_exist_looks_for_empty_files(tmp_path, markers, status, message):
    (tmp_path / "folder").mkdir()
    (tmp_path / "full.db").write_text("x")
    for name in ("empty.db", "a.dmnd", "b.dmnd"):
        (tmp_path / name).touch()
    (tmp_path / "link.db").symlink_to("full.db")
    (tmp_path / "dead.lnk").symlink_to("nowhere")
    (check,) = pl.check_paths_exist([("Bakta database", tmp_path, markers)])
    assert check.status == status and check.message.endswith(message)
    assert status != "WARN" or "cut off" in check.fix


def test_fastq_header_tag(tmp_path):
    header = "@r1 runid=x basecall_model_version_id=dna_r9.4.1_e8_hac@v3.3 ch=1\n"
    plain, packed = tmp_path / "s_ont.fastq", tmp_path / "s_ont.fastq.gz"
    plain.write_text(header + "ACGT\n+\n!!!!\n" + "\x00garbage")
    with gzip.open(packed, "wt") as handle:
        handle.write(header + "ACGT\n+\n!!!!\n")
    assert pl.fastq_header_tag(plain) == pl.fastq_header_tag(packed) == "dna_r9.4.1_e8_hac@v3.3"
    (tmp_path / "sra.fastq").write_text("@SRR30870266.1 1 length=4\nACGT\n+\n!!!!\n")
    assert pl.fastq_header_tag(tmp_path / "sra.fastq") is None


def test_sample_reads(tmp_path):
    reads = tmp_path / "r.fastq"
    reads.write_text("".join(f"@r{i}\nACGT\n+\nIIII\n" for i in range(10)))
    assert list(pl.sample_reads(reads, 3)) == [("ACGT", "IIII")] * 3


def test_sample_reads_stops_at_a_truncated_record(tmp_path):
    reads = tmp_path / "r.fastq"
    reads.write_text("@r0\nACGT\n+\nIIII\n@r1\nACGT\n+\n")  # the last record lacks its quality line
    assert list(pl.sample_reads(reads, 5)) == [("ACGT", "IIII")]
    reads.write_text("@r0\nACGT\n")
    assert list(pl.sample_reads(reads, 5)) == []


def test_check_tmpdir_fails_when_it_is_a_file(monkeypatch, tmp_path):
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: Usage(1000 * GB, 0, 500 * GB))
    afile = tmp_path / "tmp"
    afile.write_text("")
    monkeypatch.setenv("TMPDIR", str(afile))
    check = pl.check_tmpdir(None, 4)
    assert check.status == "FAIL" and "not a folder" in check.message


def test_machine_facts_read_errors_become_value_errors(config_dir, monkeypatch):
    config_dir.mkdir()
    path = config_dir / "machine.json"
    path.write_bytes(b'{"tmpdir": "\xff\xfe"}')
    with pytest.raises(ValueError, match="machine.json"):
        pl.load_machine_facts()
    path.write_text("{}")

    def refuse(self, *args, **kwargs):
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(pl.Path, "read_text", refuse)
    with pytest.raises(ValueError, match="machine.json"):
        pl.load_machine_facts()
    facts, problem = pl.check_machine_facts()
    assert facts == {} and problem.status == pl.FAIL and "machine.json" in problem.message


def test_check_command_and_snakemake(monkeypatch):
    assert pl.check_command("surely-not-a-command-xyz", "to test").status == "FAIL"
    monkeypatch.setattr(pl, "_snakemake_version", lambda: "9.23.1")
    assert pl.check_snakemake("9.14.6").status == "PASS"
    assert pl.check_snakemake("9.27.0").status == "FAIL"
    monkeypatch.setattr(pl, "_snakemake_version", lambda: "10.1.0")
    assert pl.check_snakemake("9.14.6").status == "PASS"


def test_check_snakemake_asks_the_python_that_starts_the_run(monkeypatch, tmp_path):
    other, python = tmp_path / "bin/snakemake", tmp_path / "python"
    other.parent.mkdir()
    for program, text in ((other, "echo 9.27.1"), (python, '[ "$*" = "-m snakemake --version" ] && echo 9.20.0')):
        program.write_text(f"#!/bin/sh\n{text}\n")
        program.chmod(0o755)
    monkeypatch.setenv("PATH", f"{other.parent}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setattr(sys, "executable", str(python))
    assert "version 9.20.0" in pl.check_snakemake("9.14.6").message
    python.write_text("#!/bin/sh\necho 'No module named snakemake' >&2\nexit 1\n")
    check = pl.check_snakemake("9.14.6")
    assert check.status == "FAIL" and str(python) in check.message and "with its python" in check.fix


# File systems without an inode limit.

def test_check_free_inodes(monkeypatch, tmp_path):
    def statvfs(files, favail):
        return lambda path: SimpleNamespace(f_files=files, f_favail=favail)
    monkeypatch.setattr(pl.os, "statvfs", statvfs(0, 0))  # btrfs, ZFS
    check = pl.check_free_inodes(tmp_path, 1000, "output inodes")
    assert check.status == "PASS" and "no inode limit" in check.message
    monkeypatch.setattr(pl.os, "statvfs", statvfs(10**6, 500))
    assert pl.check_free_inodes(tmp_path, 1000, "output inodes").status == "FAIL"
    monkeypatch.setattr(pl.os, "statvfs", statvfs(10**6, 10**5))
    assert pl.check_free_inodes(tmp_path, 1000, "output inodes").status == "PASS"


# Arming the guard: the folders machine.json protects, and the functions that change that file.

@pytest.mark.parametrize("facts", [None, {}, {"protected_roots": []},
                                   {"protected_roots": ["relative/db", ""]}])
def test_check_protected_roots_warns(config_dir, facts):
    if facts is not None:
        pl.save_machine_facts(facts)
    check = pl.check_protected_roots(pl.load_machine_facts())
    assert check.status == "WARN" and check.name == "protected roots"
    assert "protects no database or input folder until protected_roots lists them" in check.message
    assert "check-setup" in check.fix


@pytest.mark.parametrize("entries", ["/data/db", {"db": "/data/db"}, None, 3])
def test_check_protected_roots_that_are_no_list(config_dir, entries):
    pl.save_machine_facts({"protected_roots": entries})
    check = pl.check_protected_roots(pl.load_machine_facts())
    assert (check.status, check.message) == ("WARN", (
        f"protected_roots in {config_dir / 'machine.json'} is not a list, so the guard protects no database or input "
        "folder until protected_roots lists them"))
    # not the check-setup skill: add_protected_roots refuses such a file
    assert check.fix == ("ask the user to repair machine.json; do not remove it: it lists the protected folders of all "
                         "workflows")
    with pytest.raises(ValueError, match="is not a list"):
        pl.add_protected_roots(["/data/db"])


def test_check_protected_roots_passes(config_dir, tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("DATA", str(tmp_path / "data"))
    for name in ("data/db", "reads"):
        (tmp_path / name).mkdir(parents=True)
    check = pl.check_protected_roots({"protected_roots": ["$DATA/db", "~/reads"]})
    assert check.status == "PASS" and "2 folder(s)" in check.message
    assert check.message.endswith(f": {tmp_path}/data/db, {tmp_path}/reads")


@pytest.mark.parametrize("entry", ["w/db", "$NOT_SET_HERE/db", "", 7, None, ["/data/db"]])
def test_check_protected_roots_names_an_entry_the_guard_cannot_use(config_dir, tmp_path, monkeypatch, entry):
    monkeypatch.delenv("NOT_SET_HERE", raising=False)
    check = pl.check_protected_roots({"protected_roots": [str(tmp_path), entry]})
    assert check.status == "WARN" and f"cannot use {entry!r} in protected_roots" in check.message
    assert f"keeps 1 folder(s) read-only: {tmp_path}" in check.message
    assert "they write its full path in machine.json" in check.fix


def test_check_protected_roots_names_a_folder_that_does_not_exist(config_dir, tmp_path):
    gone = str(tmp_path / "gone")
    check = pl.check_protected_roots({"protected_roots": [str(tmp_path), gone]})
    assert check.status == "WARN" and f"{gone} in protected_roots does not exist" in check.message
    assert f"keeps 1 folder(s) read-only: {tmp_path}" in check.message
    assert "connect the disk" in check.fix and "after the user's yes" in check.fix
    assert f"preflight_lib.remove_protected_roots([{gone!r}])" in check.fix
    check = pl.check_protected_roots({"protected_roots": [gone]})
    assert check.status == "WARN" and "protects no database or input folder" in check.message
    assert "check-setup" in check.fix


def test_check_protected_roots_names_every_problem(config_dir, tmp_path):
    repo, gone = make_repo(tmp_path), str(tmp_path / "gone")
    check = pl.check_protected_roots({"protected_roots": [str(repo), gone, "w/db"]}, repo=repo)
    assert check.status == "WARN" and "blocks every edit in the repository" in check.message
    assert f"{gone} in protected_roots does not exist" in check.message and "cannot use 'w/db'" in check.message


def test_add_protected_roots(config_dir, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert pl.add_protected_roots(["db", str(tmp_path / "reads")]) == config_dir / "machine.json"
    assert pl.load_machine_facts() == {"protected_roots": [str(tmp_path / "db"), str(tmp_path / "reads")]}
    pl.save_machine_facts({"tmpdir": "/data/tmp", "protected_roots": ["/data/kraken2"]})
    pl.add_protected_roots(["/data/kraken2/", str(tmp_path / "reads"), "/data/kraken2", str(tmp_path / "reads")])
    assert pl.load_machine_facts() == {"tmpdir": "/data/tmp",
                                       "protected_roots": ["/data/kraken2", str(tmp_path / "reads")]}


def test_set_machine_facts_merges(config_dir):
    pl.save_machine_facts({"protected_roots": ["/data/db"], "other": 3})
    assert pl.set_machine_facts({"conda_prefix": "/data/conda"}) == config_dir / "machine.json"
    pl.set_machine_facts({"tmpdir": "/data/tmp"})
    assert pl.load_machine_facts() == {"protected_roots": ["/data/db"], "other": 3,
                                       "conda_prefix": "/data/conda", "tmpdir": "/data/tmp"}


@pytest.mark.parametrize("updates,word", [({"colour": "/data/x"}, "colour"), ({"tmpdir": "tmp"}, "tmp"),
                                          ({"tmpdir": "/ok", "conda_prefix": "rel/env"}, "rel/env")])
def test_set_machine_facts_rejects_an_unknown_key_and_a_relative_path(config_dir, updates, word):
    pl.save_machine_facts({"tmpdir": "/old"})
    with pytest.raises(ValueError, match=word):
        pl.set_machine_facts(updates)
    assert pl.load_machine_facts() == {"tmpdir": "/old"}


def test_set_machine_facts_normalizes(config_dir, monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    pl.set_machine_facts({"conda_prefix": "~/envs/", "downloads_dir": "/data//dl/./"})
    assert pl.load_machine_facts() == {"conda_prefix": str(tmp_path / "envs"), "downloads_dir": "/data/dl"}


def test_remove_protected_roots(config_dir):
    pl.save_machine_facts({"tmpdir": "/t", "protected_roots": ["/data/a", "/data/b", "/data/c"]})
    assert pl.remove_protected_roots(["/data/b/", "/data/absent"]) == config_dir / "machine.json"
    assert pl.load_machine_facts() == {"tmpdir": "/t", "protected_roots": ["/data/a", "/data/c"]}
    pl.save_machine_facts({"tmpdir": "/t"})
    pl.remove_protected_roots(["/data/a"])
    assert pl.load_machine_facts() == {"tmpdir": "/t"}


@pytest.mark.parametrize("facts,sdm,status", [({}, "conda", "WARN"), ({"conda_prefix": "/data/conda"}, "conda", "PASS"),
                                              ({}, None, None), ({"conda_prefix": "/data/conda"}, "apptainer", None)])
def test_check_conda_prefix(facts, sdm, status):
    check = pl.check_conda_prefix(facts, sdm)
    if status is None:
        assert check is None
        return
    assert check.status == status and check.name == "conda_prefix"
    if status == "PASS":
        assert check.message == "conda_prefix: /data/conda"
    else:
        assert "first run builds every conda environment anew" in check.message
        assert check.fix == "record the shared conda folder with the check-setup skill"


@pytest.mark.parametrize("facts,paths", [({"protected_roots": "/data/db"}, ["/data/x"]), ({}, [" "])])
def test_add_protected_roots_refuses(config_dir, facts, paths):
    pl.save_machine_facts(facts)
    with pytest.raises(ValueError):
        pl.add_protected_roots(paths)
    assert pl.load_machine_facts() == facts


def test_check_inputs_protected(tmp_path):
    (tmp_path / "data/reads").mkdir(parents=True)
    (tmp_path / "repo").mkdir()
    (tmp_path / "repo/link").symlink_to(tmp_path / "data/reads")
    facts = {"protected_roots": [str(tmp_path / "data")]}
    config = {"reads": {"dir": "../data/reads"}, "more": {"dir": "local_reads"}, "linked": "link", "count": 3}
    checks = pl.check_inputs_protected(config, ["reads.dir", "more.dir", "linked", "count", "missing.key"],
                                       facts, tmp_path / "repo")
    assert [(c.name, c.status) for c in checks] == [
        ("input folder reads.dir", "PASS"), ("input folder more.dir", "WARN"), ("input folder linked", "PASS")]
    assert str(tmp_path / "repo/local_reads") in checks[1].message
    assert [c.status for c in pl.check_inputs_protected(config, ["reads.dir"], {}, tmp_path / "repo")] == ["WARN"]


def input_files(tmp_path):
    """A repository, two files in one folder and a third in another, and a config that names them."""
    (tmp_path / "repo").mkdir()
    for name in ("data/counts.tsv", "data/taxa.tsv", "meta/meta.tsv"):
        (tmp_path / name).parent.mkdir(exist_ok=True)
        (tmp_path / name).write_text("")
    return {"counts": "../data/counts.tsv", "meta": str(tmp_path / "meta/meta.tsv"), "taxa": "../data/taxa.tsv",
            "reads": str(tmp_path / "data"), "gone": "../data/gone.tsv", "blank": ""}


def test_check_inputs_protected_gives_one_result_for_the_folder_of_the_input_files(tmp_path):
    config, data, meta = input_files(tmp_path), tmp_path / "data", tmp_path / "meta"
    keys = ["counts", "meta", "taxa", "blank"]
    checks = pl.check_inputs_protected(config, keys, {}, tmp_path / "repo")
    assert [(c.name, c.status, c.message, c.fix) for c in checks] == [
        ("input folder counts, taxa", "WARN",
         f"the folder {data} (it holds counts, taxa) is not under a protected root, so the guard does not keep it read-only",
         f"after the user agrees, add it with preflight_lib.add_protected_roots(['{data}'])"),
        ("input folder meta", "WARN",
         f"the folder {meta} (it holds meta) is not under a protected root, so the guard does not keep it read-only",
         f"after the user agrees, add it with preflight_lib.add_protected_roots(['{meta}'])")]
    checks = pl.check_inputs_protected(config, keys, {"protected_roots": [str(data)]}, tmp_path / "repo")
    assert [(c.name, c.status) for c in checks] == [("input folder counts, taxa", "PASS"), ("input folder meta", "WARN")]
    assert checks[0].message == f"the input files in {data} (counts, taxa) are under the protected root {data}"


def test_check_inputs_protected_calls_a_database_a_database(tmp_path):
    db = tmp_path / "db"
    (tmp_path / "repo").mkdir()
    db.mkdir()
    (db / "nodes.dmp").write_text("")
    config = {"directories": {"bakta_db": str(db), "vs2_db": str(tmp_path / "gone"), "above_db": str(tmp_path)},
              "database": {"nodes": str(db / "nodes.dmp")}, "sandbox": str(db)}
    keys = ["directories.bakta_db", "directories.vs2_db", "directories.above_db", "database.nodes", "sandbox"]
    checks = pl.check_inputs_protected(config, keys, {}, tmp_path / "repo")
    assert [(c.name, c.status) for c in checks] == [
        *((f"database folder {key}", "WARN") for key in keys[:4]), ("input folder sandbox", "WARN")]
    assert f"add_protected_roots(['{db}'])" in checks[0].fix
    assert "does not exist" in checks[1].message and "get-databases" in checks[1].fix
    assert "in the database folder" in checks[2].message
    covered = pl.check_inputs_protected(config, keys[3:4], {"protected_roots": [str(db)]}, tmp_path / "repo")
    assert covered[0].status == "PASS" and "the database files in" in covered[0].message
    said = " ".join(text for check in checks[:4] + covered for text in (check.name, check.message, check.fix))
    assert "input" not in said.replace(str(tmp_path), "")


UNPROTECTED = "{0} is not under a protected root, so the guard does not keep it read-only"
PROTECT = "after the user agrees, add it with preflight_lib.add_protected_roots(['{0}'])"


def test_check_inputs_protected_never_offers_a_path_that_does_not_exist(tmp_path):
    config, data = input_files(tmp_path), tmp_path / "data"
    (tmp_path / "repo/link").symlink_to(data / "gone.tsv")
    config.update(below="../data/counts.tsv/x", link="link")
    keys = ["reads", "gone", "below", "link"]
    checks = pl.check_inputs_protected(config, keys, {}, tmp_path / "repo")
    assert [(c.name, c.status, c.message, c.fix) for c in checks] == [
        ("input folder reads", "WARN", UNPROTECTED.format(data), PROTECT.format(data)),
        *((f"input folder {key}", "WARN", f"{path} does not exist, so there is nothing to protect yet",
           f"correct {key} in the run config, or connect the disk it is on")
          for key, path in (("gone", data / "gone.tsv"), ("below", data / "counts.tsv/x"),
                            ("link", tmp_path / "repo/link")))]
    checks = pl.check_inputs_protected(config, keys, {"protected_roots": [str(data)]}, tmp_path / "repo")
    assert [c.status for c in checks] == ["PASS"] * 4  # as before: a missing file under a protected root


@pytest.mark.parametrize("error", [PermissionError, OSError])  # a closed folder, a network disk that is gone
def test_check_inputs_protected_does_not_call_a_path_missing_that_it_cannot_look_at(tmp_path, monkeypatch, error):
    config, gone, stat = input_files(tmp_path), str(tmp_path / "data/gone.tsv"), os.stat

    def no_answer(path, *args, **kwargs):
        if os.fspath(path) == gone:
            raise error(5, "no answer")
        return stat(path, *args, **kwargs)
    monkeypatch.setattr(pl.os, "stat", no_answer)
    (check,) = pl.check_inputs_protected(config, ["gone"], {}, tmp_path / "repo")
    assert (check.status, check.message, check.fix) == ("WARN", UNPROTECTED.format(gone), PROTECT.format(gone))


def test_check_inputs_protected_knows_files_that_are_protected_themselves(tmp_path):
    # Up to 0.2.1 the fix named the file, so machine.json may list files; a link's file may lie under a root.
    config, data = input_files(tmp_path), tmp_path / "data"
    (tmp_path / "repo/link.tsv").symlink_to(tmp_path / "meta/meta.tsv")
    config["link"] = "link.tsv"
    facts = {"protected_roots": [str(data / "counts.tsv"), str(tmp_path / "meta")]}
    checks = pl.check_inputs_protected(config, ["counts", "link"], facts, tmp_path / "repo")
    assert [c.status for c in checks] == ["PASS", "PASS"]
    (check,) = pl.check_inputs_protected(config, ["counts", "taxa"], facts, tmp_path / "repo")
    assert check.status == "WARN" and f"the folder {data} (it holds taxa) is not" in check.message


def test_check_inputs_protected_never_offers_a_folder_that_holds_the_repository(tmp_path):
    config, repo = input_files(tmp_path), tmp_path / "repo"
    for name in ("above.tsv", "repo/inside.tsv"):
        (tmp_path / name).write_text("")
    config.update(above="../above.tsv", inside="inside.tsv")
    checks = pl.check_inputs_protected(config, ["above", "inside"], {}, repo)
    for check, key, folder in zip(checks, ("above", "inside"), (tmp_path, repo), strict=True):
        assert check.status == "WARN" and "add_protected_roots" not in check.fix
        assert f"the repository {repo} lies in the input folder {folder}" in check.message
        assert check.fix == f"keep the input files in a folder of their own outside the repository, and set {key} to the files there"


# A protected folder that is or contains the repository blocks every edit in it.

def make_repo(tmp_path):
    repo = tmp_path / "work/ToyFlux"
    repo.mkdir(parents=True)
    return repo


def test_add_protected_roots_refuses_a_folder_that_holds_the_repository(config_dir, tmp_path, monkeypatch):
    repo = make_repo(tmp_path)
    (tmp_path / "alias").symlink_to(tmp_path / "work")
    monkeypatch.chdir(repo)
    for path in (".", str(repo), str(tmp_path / "work"), str(tmp_path / "alias")):
        with pytest.raises(ValueError, match="block every edit in the repository") as refused:
            pl.add_protected_roots([str(tmp_path / "data"), path], repo=".")
        assert "data folder itself" in str(refused.value)
        assert not (config_dir / "machine.json").exists()
    pl.save_machine_facts({"protected_roots": ["/data/db"]})
    with pytest.raises(ValueError, match="is or contains the repository"):
        pl.add_protected_roots([str(tmp_path / "work")], repo=repo)
    assert pl.load_machine_facts() == {"protected_roots": ["/data/db"]}


def test_add_protected_roots_beside_the_repository(config_dir, tmp_path):
    repo = make_repo(tmp_path)
    paths = [str(tmp_path / "data/db"), str(tmp_path / "work/Toy"), str(repo / "resources/db")]
    pl.add_protected_roots(paths, repo=repo)
    assert pl.load_machine_facts() == {"protected_roots": paths}


def test_check_protected_roots_warns_when_a_root_holds_the_repository(config_dir, tmp_path):
    repo = make_repo(tmp_path)
    for held in (repo, tmp_path / "work"):
        check = pl.check_protected_roots({"protected_roots": [str(tmp_path / "data"), str(held)]}, repo=repo)
        assert (check.name, check.status) == ("protected roots", "WARN")
        assert f"the protected root {held} is or contains the repository {repo}" in check.message
        assert "blocks every edit in the repository" in check.message
        assert "remove that entry from protected_roots" in check.fix and "remove_protected_roots" in check.fix
    elsewhere = [str(tmp_path / "data"), str(tmp_path / "work/Toy"), str(repo / "resources/db")]
    for folder in elsewhere:
        Path(folder).mkdir(parents=True)
    assert pl.check_protected_roots({"protected_roots": elsewhere}, repo=repo).status == "PASS"
    assert pl.check_protected_roots({"protected_roots": [str(tmp_path / "work")]}).status == "PASS"  # no repo


def test_check_inputs_protected_when_the_repository_lies_in_an_input_folder(tmp_path):
    repo = make_repo(tmp_path)
    (repo / "reads").mkdir(exist_ok=True)
    facts = {"protected_roots": [str(tmp_path / "data")]}
    config = {"up": "..", "here": ".", "reads": str(tmp_path / "data/reads"), "more": "reads"}
    checks = pl.check_inputs_protected(config, ["up", "here", "reads", "more"], facts, repo)
    assert [(c.name, c.status) for c in checks] == [("input folder up", "WARN"), ("input folder here", "WARN"),
                                                    ("input folder reads", "PASS"), ("input folder more", "WARN")]
    for check, folder in zip(checks[:2], (tmp_path / "work", repo)):
        assert f"the repository {repo} lies in the input folder {folder}" in check.message
        assert "every edit in the repository" in check.message and "protect" not in check.fix
    assert "add_protected_roots" in checks[3].fix


def test_check_tmpdir_counts_bytes(monkeypatch, tmp_path):
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: Usage(1000 * GB, 0, 500 * GB))
    folder = tmp_path / ("\u00e9" * 10)
    folder.mkdir()
    monkeypatch.setenv("TMPDIR", str(folder))
    assert pl.check_tmpdir(len(str(folder)), 4).status == "FAIL"


def test_check_tmpdir_takes_the_workflows_own_folder(monkeypatch, tmp_path):
    seen = []
    monkeypatch.setattr(pl.shutil, "disk_usage", lambda p: seen.append(Path(p)) or Usage(1000 * GB, 0, 500 * GB))
    monkeypatch.setenv("TMPDIR", str(tmp_path / "missing"))
    later = tmp_path / "results" / "tmp"  # the workflow makes it during the run
    assert pl.check_tmpdir(None, 4, tmpdir=later).status == "PASS"
    assert seen == [tmp_path] and not later.exists()
    assert pl.check_tmpdir(10, 4, tmpdir=later).status == "FAIL"
    (tmp_path / "file").write_text("")
    assert pl.check_tmpdir(None, 4, tmpdir=tmp_path / "file" / "tmp").status == "FAIL"


def test_check_protected_roots_names_the_removing_function(config_dir, tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    check = pl.check_protected_roots({"protected_roots": [str(tmp_path)]}, repo=repo)
    assert "remove_protected_roots" in check.fix and "by hand" not in check.fix


# 0.3: the command engine's output folder, shared by launch.py and a workflow's preflight.

@pytest.mark.parametrize("value", [None, ""])
def test_resolve_output_dir_empty_is_the_repository(tmp_path, value):
    assert pl.resolve_output_dir(value, tmp_path) == tmp_path.resolve()


def test_resolve_output_dir(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    repo.mkdir()
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    top = tmp_path.resolve()
    assert pl.resolve_output_dir("results", repo) == top / "repo/results"
    assert pl.resolve_output_dir("../out", repo) == top / "out"
    assert pl.resolve_output_dir(str(tmp_path / "abs"), repo) == top / "abs"
    assert pl.resolve_output_dir("~/out", repo) == top / "home/out"


@pytest.mark.parametrize("value", [5, True, ["a"], {"a": 1}])
def test_resolve_output_dir_refuses_what_is_not_text(tmp_path, value):
    with pytest.raises(ValueError, match="text"):
        pl.resolve_output_dir(value, tmp_path)


# The conda environments a workflow runs in. conda itself is never asked: its JSON report is faked.

CONDA_INFO = json.dumps({"root_prefix": "/opt/conda", "envs_dirs": ["/opt/conda/envs"],
                         "envs": ["/opt/conda", "/opt/conda/envs/tool", "/srv/project/tool",
                                  "/srv/project/other", "/srv/old/other"]})


def fake_conda(monkeypatch, stdout="", error=None):
    """Answer the query with stdout, or raise error; the returned list collects the commands run."""
    asked = []

    def run(argv, **kwargs):
        asked.append(argv)
        if error is not None:
            raise error
        return subprocess.CompletedProcess(argv, 0, stdout=stdout, stderr="")

    monkeypatch.setattr(pl.subprocess, "run", run)
    return asked


def test_check_conda_env_reports_a_missing_env(monkeypatch):
    fake_conda(monkeypatch, stdout=CONDA_INFO)
    check = pl.check_conda_env("tabpfn", "TabPFN runs in it")
    assert (check.name, check.status) == ("conda environment", "FAIL")
    assert "no environment named tabpfn" in check.message and "TabPFN runs in it" in check.message
    assert check.fix
    assert pl.check_conda_env("project", "x").status == "FAIL"  # a parent's name is not the environment's
    found = pl.check_conda_env("tool", "x")  # conda's own name, though a folder outside bears it too
    assert found.status == "PASS" and "/opt/conda/envs/tool" in found.message
    assert pl.check_conda_env("base", "x").status == "PASS"


def test_check_conda_env_warns_for_a_folder_name_conda_does_not_know(monkeypatch):
    # made with -p outside conda's envs folders: no name for conda, found by reticulate by its folder's name
    fake_conda(monkeypatch, stdout=CONDA_INFO)
    check = pl.check_conda_env("other", "TabPFN runs in it")
    assert (check.name, check.status) == ("conda environment", "WARN")
    assert "no environment by the name other" in check.message and "TabPFN runs in it" in check.message
    assert "/srv/project/other" in check.message and "/srv/old/other" in check.message
    assert "full folder" in check.fix


def test_check_conda_env_takes_a_path(monkeypatch, tmp_path):
    fake_conda(monkeypatch, error=AssertionError("conda is not asked about a folder"))
    env = tmp_path / "envs/tabpfn"
    (env / "conda-meta").mkdir(parents=True)
    check = pl.check_conda_env(str(env), "TabPFN runs in it")
    assert check.status == "PASS" and str(env) in check.message
    monkeypatch.setenv("HOME", str(tmp_path))
    assert pl.check_conda_env("~/envs/tabpfn", "x").status == "PASS"
    monkeypatch.chdir(tmp_path)
    assert pl.check_conda_env("envs/tabpfn", "x").status == "PASS"
    plain = tmp_path / "plain"
    plain.mkdir()
    for folder, words in ((plain, "is not a conda environment"), (tmp_path / "gone", "does not exist")):
        check = pl.check_conda_env(str(folder), "TabPFN runs in it")
        assert check.status == "FAIL" and f"{folder} {words}" in check.message
        assert "TabPFN runs in it" in check.message and check.fix


@pytest.mark.parametrize("answer", [
    {"error": FileNotFoundError("conda")},
    {"error": subprocess.CalledProcessError(1, "conda")},
    {"error": subprocess.TimeoutExpired("conda", 60)},
    {"stdout": "not JSON"},
    {"stdout": "[]"},
    {"stdout": "{}"},
    {"stdout": '{"root_prefix": "/opt/conda", "envs_dirs": [], "envs": null}'},
], ids=["no conda", "conda fails", "conda hangs", "not JSON", "a list", "no keys", "no environments"])
def test_check_conda_env_warns_when_conda_cannot_be_asked(monkeypatch, answer):
    fake_conda(monkeypatch, **answer)
    check = pl.check_conda_env("tabpfn", "TabPFN runs in it")
    assert check.status == "WARN" and check.fix
    assert "tabpfn" in check.message and "TabPFN runs in it" in check.message


def test_check_conda_env_asks_the_conda_of_the_active_install(monkeypatch):
    asked = fake_conda(monkeypatch, stdout=CONDA_INFO)
    monkeypatch.setenv("CONDA_EXE", "/opt/conda/bin/conda")
    pl.check_conda_env("tool", "x")
    monkeypatch.delenv("CONDA_EXE")
    pl.check_conda_env("tool", "x")
    assert asked == [["/opt/conda/bin/conda", "info", "--json"], ["conda", "info", "--json"]]


@pytest.mark.parametrize("value", [None, "", "  ", 5, True, ["tabpfn"]])
def test_check_conda_env_needs_a_name(monkeypatch, value):
    def no_question():
        raise AssertionError("there is nothing to ask conda")
    monkeypatch.setattr(pl, "_conda_listing", no_question)
    check = pl.check_conda_env(value, "TabPFN runs in it")
    assert check == pl.Check("conda environment", pl.FAIL,
                             f"no environment is named: {value!r} (TabPFN runs in it)",
                             fix="give the environment's name or its full folder, as text")


# A folder that a run must be able to make and to fill.

def test_folder_problem_finds_none(tmp_path):
    assert pl.folder_problem(tmp_path) is None
    assert pl.folder_problem(tmp_path / "new/run1") is None  # it can be made


def test_folder_problem_names_a_file_in_the_way(tmp_path):
    (tmp_path / "results").write_text("")
    for path in (tmp_path / "results", tmp_path / "results/run1/x"):
        assert pl.folder_problem(path) == f"{tmp_path / 'results'} is not a folder"


@pytest.mark.skipif(os.geteuid() == 0, reason="root may write to and enter every folder")
@pytest.mark.parametrize("mode", [0o555, 0o666, 0])
def test_folder_problem_names_the_folder_that_keeps_the_user_out(tmp_path, mode):
    root = tmp_path / "root"
    root.mkdir()
    root.chmod(mode)
    try:
        assert pl.folder_problem(root / "work/out") == f"you may not write to {root} or enter it"
    finally:
        root.chmod(0o755)


@pytest.mark.parametrize("code", [errno.ENOTCONN, errno.ESTALE, errno.EIO])
def test_folder_problem_names_a_disk_that_is_gone(tmp_path, monkeypatch, code):
    share, exists = tmp_path / "share", Path.exists

    def gone(path, **given):
        if path == share or share in path.parents:
            raise OSError(code, os.strerror(code), str(path))
        return exists(path, **given)
    monkeypatch.setattr(Path, "exists", gone)
    problem = pl.folder_problem(share / "run1")
    assert problem == (f"{share / 'run1'} cannot be reached ({os.strerror(code)}); if it is on a network disk, "
                       "check that the disk is connected")


# What is said of a YAML file that cannot be read: never its text, which can hold a token.

@pytest.mark.parametrize("text, said", [
    ('a: 1\ntoken: "SECRET\n',
     "while scanning a quoted scalar (line 2, column 8): found unexpected end of stream (line 3, column 1)"),
    ("token: SECRET: x\n", "mapping values are not allowed here (line 1, column 14)"),
    ("token: !SECRET x\n", "could not determine a constructor for the tag '...' (line 1, column 8)"),
    ("token: *SECRET\n", "found undefined alias '...' (line 1, column 8)"),
    ("token: !SEC!RET\n",
     "while parsing a node (line 1, column 8): found undefined tag handle '...' (line 1, column 8)"),
    ("a:\n\tc: 1\n",
     "while scanning for the next token: found character '\\t' that cannot start any token (line 2, column 1)"),
    ("a: [1, 2\nb: 3\n", ("while parsing a flow sequence (line 1, column 4): "
                          "expected ',' or ']', but got ':' (line 2, column 2)")),
    ("a: 1\n b: 2\n", "mapping values are not allowed here (line 2, column 3)"),
])
def test_yaml_problem_gives_the_place_and_not_the_text(text, said):
    with pytest.raises(yaml.YAMLError) as caught:
        yaml.safe_load(text)
    assert pl.yaml_problem(caught.value) == said


def test_yaml_problem_of_another_error_is_its_text():
    assert pl.yaml_problem(FileNotFoundError(errno.ENOENT, "No such file or directory", "a.yaml")) == (
        "[Errno 2] No such file or directory: 'a.yaml'")
