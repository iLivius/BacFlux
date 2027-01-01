# bioflux-agent-template 0.3.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import errno
import fcntl
import itertools
import json
import os
import re
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import time
import uuid
from datetime import datetime
from pathlib import Path

import guard
import launch
import pytest
import status
import yaml

TOOLS = Path(launch.__file__).parent
START_SCREEN = launch.start_screen  # the toy fixture replaces it
UNLOCK = launch.unlock  # the fixture ended_run replaces it
TOY_SNAKEFILE = '''rule all:
    input: config["out"] + "/b.txt"

rule a:
    output: config["out"] + "/a.txt"
    shell: "echo a > {output}"

rule b:
    input: config["out"] + "/a.txt"
    output: config["out"] + "/b.txt"
    shell: "cp {input} {output}"
'''


@pytest.fixture
def toy(tmp_path, config_dir, monkeypatch):
    repo = tmp_path / "ToyFlux"
    (repo / "tools").mkdir(parents=True)
    (repo / "Snakefile").write_text(TOY_SNAKEFILE)
    (repo / "config.yaml").write_text("out: results\n")
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump({
        "template_version": "0.3.0", "workflow": "toyflux", "outcome_file": "logs/run_outcome.tsv",
        "launch": {"output_dir_key": "out", "snakefile": "Snakefile", "cores_key": None, "sdm": "conda",
                   "tmpdir_max_length": None, "exclusive_until_rule": None, "cleaned_marker": "CLEANED"},
        "stages": [{"name": "b", "done_when": "b.txt", "finished_rule": "b"}],
        "stops": [], "failures": [], "benign": []}))
    write_preflight(repo, 0)
    started = []
    monkeypatch.setattr(launch, "start_screen", lambda session, script: started.append((session, script)))
    monkeypatch.setattr(launch, "screen_alive", lambda session, listing=None: False)
    monkeypatch.setattr(launch, "screen_listing", lambda: "")
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    monkeypatch.setattr(launch, "_snakemake_version", lambda python: "9.0.0")
    return repo, started


def write_preflight(repo, code, status_word="PASS"):
    checks = [{"name": "disk", "status": status_word, "message": "ok", "fix": "free some space"}]
    (repo / "tools/preflight.py").write_text(
        "import json, sys\n"
        f"print(json.dumps({{'workflow': 'toyflux', 'checks': {checks!r}}}))\n"
        f"sys.exit({code})\n")


def args(repo, *extra):
    return ["--config", str(repo / "config.yaml"), "--name", "toy", "--cores", "1",
            "--repo", str(repo), "--monitor", str(repo / "tools/monitor.yaml"), *extra]


def test_build_argv_basic():
    argv = launch.build_snakemake_argv("/env/bin/python", "workflow/Snakefile", Path("/c/run.yaml"), 16,
                                       "conda", None, False, [])
    assert argv == ["/env/bin/python", "-u", "-m", "snakemake", "-s", "workflow/Snakefile", "--configfile",
                    "/c/run.yaml", "--sdm", "conda", "--cores", "16", "--keep-going"]


def test_build_argv_resume_prefix_extra():
    argv = launch.build_snakemake_argv("py", "S", Path("c.yaml"), 4, "conda", "/envs", True, ["--notemp"])
    assert argv[argv.index("--conda-prefix") + 1] == "/envs"
    assert "--rerun-incomplete" in argv and argv[-1] == "--notemp"


def test_make_record_dir_unique(tmp_path):
    now = datetime(2026, 11, 16, 9, 5, 7)
    first = launch.make_record_dir(tmp_path, "f01", now)
    second = launch.make_record_dir(tmp_path, "f01", now)
    assert first == tmp_path / "bioflux/runs/20261116-090507-f01" and first.is_dir()
    assert second.name == "20261116-090507-f01-2"


def test_write_record(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    record = tmp_path / "record"
    record.mkdir()
    info = {"workflow": "toyflux", "name": "toy", "launch_dir": str(repo), "output_dir": "x",
            "screen_session": "s", "config": str(config), "conda_prefix": None, "tmpdir": None,
            "cores": 1, "template_version": "0.3.0"}
    launch.write_record(record, argv=["py", "-u", "-m", "snakemake"], config=config, repo=repo, info=info)
    assert (record / "config.yaml").read_text() == "out: x\n"
    assert (record / "command.txt").read_text().strip() == "py -u -m snakemake"
    assert "describe:" in (record / "code.txt").read_text()
    assert json.loads((record / "launch.json").read_text()) == info
    assert (record / "host.txt").read_text().strip()


@pytest.mark.parametrize("why", ["git is missing", "git refuses", "no repository"])
def test_code_txt_when_git_says_nothing(tmp_path, monkeypatch, why):
    if why != "no repository":
        subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    if why == "git refuses":  # as in a clone that belongs to another user
        monkeypatch.setenv("GIT_TEST_ASSUME_DIFFERENT_OWNER", "1")
        # A safe.directory = * in git's settings, as on GitHub's runners, would make git trust every folder.
        monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")
        monkeypatch.setenv("GIT_CONFIG_GLOBAL", os.devnull)
    else:
        monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    assert launch._code_text(tmp_path) == (
        "not a git checkout\n" if why == "no repository" else
        "commit: unknown (git is missing or refuses this repository; see git status there)\n")


def test_write_record_snakemake_unknown_without_interpreter(tmp_path, monkeypatch):
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    record = tmp_path / "record"
    record.mkdir()
    empty = tmp_path / "empty-path"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))  # no interpreter named "py" can be found
    launch.write_record(record, argv=["py", "-u", "-m", "snakemake"], config=config, repo=tmp_path, info={})
    assert "snakemake: unknown" in (record / "code.txt").read_text()


def test_snakemake_version_in_code_txt(tmp_path):
    pytest.importorskip("snakemake")
    record = tmp_path / "record"
    record.mkdir()
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    launch.write_record(record, argv=[sys.executable, "-u", "-m", "snakemake"], config=config, repo=tmp_path, info={})
    line = next(x for x in (record / "code.txt").read_text().splitlines() if x.startswith("snakemake:"))
    assert line.split(": ")[1][0].isdigit()


def test_inner_script(tmp_path):
    script = launch.inner_script(record=tmp_path / "rec", launch_dir=tmp_path / "repo", python="/env/bin/python",
                                 argv=["/env/bin/python", "-u", "-m", "snakemake"], tmpdir="/data/tmp",
                                 attempt=2, summarize=True, output_dir=tmp_path / "out")
    assert "export TMPDIR=" in script and "### bioflux attempt 2 started" in script
    assert f">> {tmp_path / 'rec' / 'console.log'} 2>&1" in script.replace("'", "")
    assert 'echo "exit $code' in script and "exit $code" in script.splitlines()[-1]
    assert 'claude -p "/summarize' in script and "--allowedTools Read" in script and "--bare" not in script
    plain = launch.inner_script(record=tmp_path / "rec", launch_dir=tmp_path, python="py", argv=["py"],
                                tmpdir=None, attempt=1, summarize=False, output_dir=tmp_path)
    assert "export TMPDIR" not in plain and "claude -p" not in plain


@pytest.mark.parametrize("engine", ["snakemake", "command"])
def test_the_next_attempt_is_told_apart_when_the_console_was_cut_off(tmp_path, engine):
    (tmp_path / "console.log").write_text("### bioflux attempt 1 started x\nError in rule a:\n    jobid: 1\n"
                                          "    log: logs/a.log (check log file(s) for error details)\nDownloading 45%")
    script = launch.inner_script(record=tmp_path, launch_dir=tmp_path, python="py", argv=["echo", "goes well"],
                                 tmpdir=None, attempt=2, summarize=False, output_dir=tmp_path,
                                 survive_ctrl_c=engine == "command")
    subprocess.run(["bash", "-c", script], check=True)
    sections = status.split_attempts((tmp_path / "console.log").read_text().splitlines())
    assert len(sections) == 2 and sections[0][-1] == "Downloading 45%" and sections[1][1:] == ["goes well"]
    assert re.fullmatch(r"### bioflux attempt 2 started \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}", sections[1][0])
    assert launch._attempts_so_far(tmp_path) == 2
    assert launch.failed_logs_from_console(tmp_path / "console.log", tmp_path) == []


@pytest.mark.parametrize("left", ["exit 1 2026-12-30 09:01:00", "exit 1 2026-12-30 09:01:00\n"], ids=["cut off", "whole"])
def test_the_started_line_never_lands_on_a_cut_off_line(tmp_path, left):
    (tmp_path / "status.txt").write_text(f"started 2026-12-30 09:00:00\n{left}")
    script = launch.inner_script(record=tmp_path, launch_dir=tmp_path, python="py", argv=["false"], tmpdir=None,
                                 attempt=2, summarize=False, output_dir=tmp_path)
    assert subprocess.run(["bash", "-c", script], check=False).returncode == 1
    first, second = status.read_status(tmp_path / "status.txt")
    assert (first.exit, first.ended, second.exit) == (1, "2026-12-30 09:01:00", 1) and second.started >= "2026-12-30"
    assert launch._started_lines(tmp_path) == 2


def test_failed_logs_from_console(tmp_path):
    console = tmp_path / "console.log"
    console.write_text("### bioflux attempt 1 started x\nError in rule a:\n    jobid: 1\n"
                       "    log: logs/a.log (check log file(s) for error details)\n"
                       "Error in rule b:\n    jobid: 2\n    log: /abs/b.log (check log file(s) for error details)\n")
    assert launch.failed_logs_from_console(console, tmp_path) == [tmp_path / "logs/a.log", Path("/abs/b.log")]


def test_dry_run_creates_nothing(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo, "--dry-run")) == 0
    assert "would start" in capsys.readouterr().out
    assert not (repo / "results").exists() and started == []


def test_preflight_fail_refuses(toy, capsys):
    repo, started = toy
    write_preflight(repo, 2, "FAIL")
    assert launch.main(args(repo)) == 2
    assert "disk" in capsys.readouterr().out and started == []


def test_a_preflight_that_reports_a_failure_and_exits_0_refuses(toy, capsys):
    repo, started = toy
    write_preflight(repo, 0, "FAIL")
    assert launch.main(args(repo, "--accept-warnings")) == 2
    assert "the preflight reports failures:\nFAIL  disk" in capsys.readouterr().out and started == []


def test_a_preflight_with_an_unknown_exit_code_refuses(toy):
    repo, started = toy
    write_preflight(repo, 7)
    assert launch.main(args(repo, "--accept-warnings")) == 2 and started == []


def test_the_preflight_runs_in_the_repository_with_the_runs_tmpdir(toy, tmp_path, monkeypatch):
    repo, _started = toy
    monkeypatch.setenv("TMPDIR", "/data/inherited")
    (repo / "tools/preflight.py").write_text(
        "import json, os\nprint(json.dumps({'checks': [], 'saw': [os.getcwd(), os.environ['TMPDIR']]}))\n")
    for given, seen in (("/data/given", "/data/given"), (None, "/data/inherited")):
        code, report = launch.run_preflight(repo, repo / "config.yaml", sys.executable, given)
        assert (code, report["saw"]) == (0, [str(repo.resolve()), seen])


def test_warnings_need_accept(toy, capsys):
    repo, started = toy
    write_preflight(repo, 1, "WARN")
    assert launch.main(args(repo)) == 1 and "--accept-warnings" in capsys.readouterr().out
    assert launch.main(args(repo, "--accept-warnings")) == 0 and len(started) == 1


def test_relative_output_dir(toy):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    records = list((repo / "results/bioflux/runs").iterdir())
    assert len(records) == 1 and (records[0] / "run.sh").exists()
    assert started[0][1] == records[0] / "run.sh"


def test_live_lock_refused(toy, monkeypatch, capsys):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    (repo / ".snakemake/locks").mkdir(parents=True)
    (repo / ".snakemake/locks/0.input.lock").write_text("")
    monkeypatch.setattr(launch, "screen_alive", lambda session, listing=None: True)
    assert launch.main(args(repo)) == 2 and "already" in capsys.readouterr().out


def test_stale_lock_needs_resume(toy, monkeypatch, capsys):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    (repo / ".snakemake/locks").mkdir(parents=True)
    (repo / ".snakemake/locks/0.input.lock").write_text("")
    assert launch.main(args(repo)) == 2 and "--resume" in capsys.readouterr().out
    unlocked = []
    monkeypatch.setattr(launch, "unlock", lambda *a, **k: unlocked.append(a))
    assert launch.main(args(repo, "--resume")) == 0 and unlocked


def test_a_lock_is_an_active_runs_only_in_the_same_launch_folder(toy, monkeypatch, capsys):
    repo, started = toy
    lock(repo)
    row = {"record": "/other/record", "conda_prefix": "", "launch_dir": str(repo), "output_dir": "/other",
           "screen_session": "s"}
    monkeypatch.setattr(launch, "active_runs", lambda: [row])
    assert launch.main(args(repo)) == 2
    assert f"a run is already active in {repo.resolve()} (it holds " in capsys.readouterr().out
    row["launch_dir"] = "/another/clone"
    assert launch.main(args(repo)) == 2 and started == []
    out = capsys.readouterr().out
    assert "stale lock" in out and "already active" not in out


def test_exclusive_until_rule(toy, monkeypatch, capsys):
    repo, _started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["exclusive_until_rule"] = "install_signalp6"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    other = repo.parent / "other_record"
    other.mkdir()
    (other / "console.log").write_text("### bioflux attempt 1 started x\nrule install_signalp6:\n")
    monkeypatch.setattr(launch, "active_runs", lambda: [
        {"record": str(other), "conda_prefix": "/envs", "launch_dir": "/elsewhere", "screen_session": "s"}])
    assert launch.main(args(repo, "--conda-prefix", "/envs")) == 2 and str(other) in capsys.readouterr().out
    (other / "console.log").write_text("### bioflux attempt 1 started x\nFinished jobid: 5 (Rule: install_signalp6)\n")
    assert launch.main(args(repo, "--conda-prefix", "/envs")) == 0


def test_the_second_look_keeps_the_exclusive_rule(toy, monkeypatch, capsys):
    repo, started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["exclusive_until_rule"] = "install_signalp6"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    row = {"record": str(repo.parent / "other"), "conda_prefix": "/envs", "launch_dir": "/elsewhere",
           "output_dir": "/elsewhere/out", "screen_session": "s"}
    looks = iter([[], [row]])  # it was started after the plan was made
    monkeypatch.setattr(launch, "active_runs", lambda: next(looks))
    assert launch.main(args(repo, "--conda-prefix", "/envs")) == 2
    assert "has not finished install_signalp6 yet" in capsys.readouterr().out
    assert started == [] and not (repo / "results").exists()


def test_cleaned_marker_refused(toy, capsys):
    repo, _started = toy
    (repo / "results").mkdir()
    (repo / "results/CLEANED").write_text("")
    assert launch.main(args(repo)) == 2 and "cleaned" in capsys.readouterr().out.lower()


def test_registry_row(toy, config_dir):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    rows = (config_dir / "runs.tsv").read_text().splitlines()
    assert rows[0].split("\t") == ["started", "workflow", "name", "output_dir", "record",
                                   "screen_session", "conda_prefix", "launch_dir"]
    assert len(rows) == 2 and len(rows[1].split("\t")) == 8


HEADER = "\t".join(launch.REGISTRY_HEADER).encode()
ROW = b"2026-12-30 09:00:00\ttoyflux\told\t/out\t/out/bioflux/runs/r\ts1\t\t/clone"


@pytest.mark.parametrize("left,names", [
    (HEADER + b"\n" + ROW[:35], []),  # cut off, as by a full disk
    (HEADER + b"\n" + ROW + b"\n" + ROW[:35] + "\u00e4".encode()[:1], ["old"]),  # inside a character
    (HEADER + b"\n" + ROW, ["old"]),  # as an editor can leave it
    (HEADER[:20], []),
    (HEADER + b"\n" + ROW + b"\n", ["old"]),
    (b"", []),
])
def test_a_registry_row_never_lands_on_a_cut_off_line(toy, config_dir, monkeypatch, capsys, left, names):
    repo, started = toy
    config_dir.mkdir()
    (config_dir / "runs.tsv").write_bytes(left)
    assert launch.main(args(repo)) == 0
    assert [row["name"] for row in launch.registry_rows()] == [*names, "toy"]
    written = (config_dir / "runs.tsv").read_bytes()
    assert written.startswith(left) and b"\n\n" not in written
    monkeypatch.setattr(launch, "screen_alive", lambda session, listing=None: session == started[0][0])
    capsys.readouterr()
    assert launch.main(args(repo)) == 2 and len(started) == 1
    assert "already active on the output folder" in capsys.readouterr().out


def test_resume_reuses_record_and_copies_logs(toy):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    (repo / "logs").mkdir()
    (repo / "logs/b.log").write_text("boom\n")
    (record / "console.log").write_text("### bioflux attempt 1 started x\nError in rule b:\n    jobid: 2\n"
                                        "    log: logs/b.log (check log file(s) for error details)\n")
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")
    assert launch.main(args(repo, "--resume")) == 0
    assert (record / "failed_logs/attempt-1/b.log").read_text() == "boom\n"
    assert "### bioflux attempt 2" in (record / "run.sh").read_text()
    assert len(list((repo / "results/bioflux/runs").iterdir())) == 1


def test_two_failed_logs_of_one_name_are_both_kept(tmp_path):
    for number in range(3):
        (tmp_path / f"s{number}").mkdir()
        (tmp_path / f"s{number}/assembly.log").write_text(f"{number}\n")
        launch._copy_log(tmp_path / f"s{number}/assembly.log", tmp_path / "kept")
    kept = {path.name: path.read_text() for path in (tmp_path / "kept").iterdir()}
    assert kept == {"assembly.log": "0\n", "assembly.log.2": "1\n", "assembly.log.3": "2\n"}


def test_dry_run_text_shows_preflight(toy, capsys):
    repo, _started = toy
    assert launch.main(args(repo, "--dry-run")) == 0
    out = capsys.readouterr().out
    assert out.startswith("would start") and "preflight:" in out and "PASS  disk" in out


def test_dry_run_with_warnings_shows_plan_and_exits_1(toy, capsys):
    repo, started = toy
    write_preflight(repo, 1, "WARN")
    assert launch.main(args(repo, "--dry-run")) == 1
    out = capsys.readouterr().out
    assert "would start" in out and "command:" in out and "WARN  disk" in out and "free some space" in out
    assert "--accept-warnings" in out and started == [] and not (repo / "results").exists()


def test_registry_failure_starts_nothing(toy, monkeypatch, capsys):
    repo, started = toy

    def broken(row):
        raise OSError("disk quota exceeded")
    monkeypatch.setattr(launch, "append_registry", broken)
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "runs.tsv" in out and "disk quota exceeded" in out and "no run was started" in out
    assert started == []


def fake_proc(tmp_path, repo, cmdline=b"python\x00-u\x00-m\x00snakemake\x00--cores\x001"):
    proc = tmp_path / "fakeproc"
    (proc / "4242").mkdir(parents=True)
    (proc / "4242/cmdline").write_bytes(cmdline)
    (proc / "4242/cwd").symlink_to(repo)
    (proc / "self").mkdir()  # not numeric: ignored
    return proc


def lock(repo):
    (repo / ".snakemake/locks").mkdir(parents=True)
    (repo / ".snakemake/locks/0.input.lock").write_text("")


def test_live_snakemake_pids(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    repo.mkdir()
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))
    assert launch.live_snakemake_pids(repo) == [4242]
    assert launch.live_snakemake_pids(tmp_path) == []
    monkeypatch.setattr(status, "PROC", tmp_path / "missing")
    assert launch.live_snakemake_pids(repo) == []


def test_lock_with_live_snakemake_process_refused(toy, tmp_path, monkeypatch, capsys):
    repo, started = toy
    lock(repo)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "already active" in out and "4242" in out and started == []


def test_process_without_snakemake_is_ignored(toy, tmp_path, monkeypatch, capsys):
    repo, _started = toy
    lock(repo)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo, b"python\x00other.py"))
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "stale lock" in out and "already active" not in out


def unlock_by_hand(repo):
    return (f"with this command, from {repo.resolve()}:\n  {sys.executable} -m snakemake --unlock -s Snakefile "
            f"--configfile {repo.resolve()}/config.yaml")


def test_a_stale_lock_without_a_record_offers_no_resume(toy, monkeypatch, capsys):
    # all runs of a repository share the launch folder: the lock is that of a killed run on another output folder
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = only_record(repo / "results")
    lock(repo)
    monkeypatch.setattr(launch, "unlock", lambda *given: pytest.fail("launch.py clears no lock here"))
    (repo / "config.yaml").write_text("out: other\n")
    capsys.readouterr()
    text = (f"stale lock in {repo.resolve()}: no run started by launch.py and no Snakemake process of yours is active "
            f"there. The output folder {repo.resolve()}/other has no run to resume: a run on another output folder, or "
            "one started by hand, was killed and left the lock. If launch.py started that run and it is to go on, "
            "resume it with its own config and name, which clears the lock. Else, if no other user runs Snakemake in "
            f"this folder, the user clears it {unlock_by_hand(repo)}")
    for extra in ([], ["--dry-run"], ["--accept-warnings"]):
        assert launch.main(args(repo, *extra)) == 2
        assert capsys.readouterr().out == f"launch.py: {text}\n"
        assert launch.main(args(repo, "--json", *extra)) == 2
        data = json.loads(capsys.readouterr().out)
        assert (data["result"], data["reason"]) == ("refused", text) and data["preflight"]["checks"]
    assert launch.main(args(repo, "--resume")) == 2
    assert "nothing to resume" in capsys.readouterr().out
    assert (repo / ".snakemake/locks/0.input.lock").exists() and len(started) == 1 and not (repo / "other").exists()
    (repo / "config.yaml").write_text("out: results\n")  # with a record, as before
    assert launch.main(args(repo)) == 2
    assert capsys.readouterr().out == (
        f"launch.py: stale lock in {repo.resolve()}: no run started by launch.py and no Snakemake process of yours is "
        "active there; if no other user runs Snakemake in this folder, --resume clears the lock and continues the "
        f"newest record in {repo.resolve()}/results/bioflux/runs\n")
    assert record.is_dir()


def test_the_second_look_offers_no_resume_without_a_record(toy, monkeypatch, capsys):
    repo, started = toy
    while_waiting(monkeypatch, lambda: lock(repo))
    assert launch.main(args(repo)) == 2 and started == []
    assert "has no run to resume" in capsys.readouterr().out and not (repo / "results").exists()


def run_on_another_host(repo, attempts="started 2026-12-30 09:00:00\n", **changed):
    """Start a run on the output folder a, and let its record look as when it was started on the host node2."""
    (repo / "a.yaml").write_text("out: a\n")
    argv = args(repo)
    argv[1] = str(repo / "a.yaml")
    assert launch.main(argv) == 0
    record = only_record(repo / "a")
    info = json.loads((record / "launch.json").read_text())
    (record / "launch.json").write_text(json.dumps({**info, "host": "node2", **changed}))
    (record / "status.txt").write_text(attempts)
    return record


@pytest.fixture
def ended_run(toy, monkeypatch, capsys):
    """A run on results that ended, and what snakemake --unlock would have been called for."""
    repo, started = toy
    assert launch.main(args(repo)) == 0
    ended_attempt(only_record(repo / "results"))
    unlocked = []
    monkeypatch.setattr(launch, "unlock", lambda *given: unlocked.append(given))
    capsys.readouterr()
    return repo, started, unlocked


def test_a_lock_that_a_run_on_another_host_may_hold_stops_a_start_and_a_resume(ended_run, capsys):
    repo, started, unlocked = ended_run
    record = run_on_another_host(repo)
    lock(repo)
    capsys.readouterr()
    text = (f"the Snakemake lock in {repo.resolve()} may belong to a run on another machine: launch.py cannot see that "
            "run from here, and its last attempt has no exit line. Check it on that host first:\n"
            f"  on node2: python tools/status.py --record {record}\n"
            "Wait for a run that is still going. When it is no longer running, resume from that host, where launch.py "
            "can see it, or, if no other user runs Snakemake in this folder, the user clears the lock "
            f"{unlock_by_hand(repo)}")
    for extra in ([], ["--resume"], ["--resume", "--dry-run"], ["--resume", "--accept-warnings"]):
        assert launch.main(args(repo, *extra)) == 2
        assert capsys.readouterr().out == f"launch.py: {text}\n"
    assert launch.main(args(repo, "--resume", "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert (data["result"], data["reason"], data["record"]) == ("refused", text, None)
    write_preflight(repo, 1, "WARN")
    refused_twice(repo, lambda repo, *extra: args(repo, "--resume", *extra), capsys, text)
    assert unlocked == [] and len(started) == 2 and (repo / ".snakemake/locks/0.input.lock").exists()


def test_every_run_on_another_host_that_may_hold_the_lock_is_named(ended_run, capsys):
    repo, _started, _unlocked = ended_run
    first = run_on_another_host(repo, "started 2026-12-30 09:00:00\nexit 1 2026-12-30 09:01:00\nstarted 2026-12-30 10:00:00\n")
    other = repo.parent / "other"
    other.mkdir()
    (other / "launch.json").write_text('{"host": "node3"}')
    (other / "status.txt").write_text("started 2026-12-30 09:00:00\n")
    row = {"started": "x", "workflow": "toyflux", "name": "toy", "output_dir": "/x", "record": other,
           "screen_session": "s", "conda_prefix": "", "launch_dir": repo.resolve()}
    launch.append_registry(row)
    launch.append_registry(row)  # it was resumed there
    lock(repo)
    capsys.readouterr()
    assert launch.main(args(repo, "--resume")) == 2
    out = capsys.readouterr().out
    assert f"first:\n  on node2: python tools/status.py --record {first}\n  on node3: " in out
    assert out.count("on node3") == 1


@pytest.mark.parametrize("other", ["it has ended", "it never began", "this host", "no host", "a broken launch.json",
                                   "a list as launch.json", "no record", "another launch folder", "no lock"])
def test_a_run_elsewhere_that_cannot_hold_the_lock_stops_no_resume(ended_run, config_dir, other):
    repo, started, unlocked = ended_run
    record = run_on_another_host(repo, **{
        "it has ended": {"attempts": "started 2026-12-30 09:00:00\nexit 1 2026-12-30 09:01:00\n"},
        "it never began": {"attempts": ""}, "this host": {"host": socket.gethostname()}, "no host": {"host": None},
    }.get(other, {}))
    if other == "a broken launch.json":
        (record / "launch.json").write_text('{"host": "node2"')
    elif other == "a list as launch.json":
        (record / "launch.json").write_text('["node2"]')
    elif other == "no record":
        record.rename(repo.parent / "moved")
    elif other == "another launch folder":
        rows = (config_dir / "runs.tsv").read_text().splitlines()
        rows[-1] = rows[-1].replace(f"\t{repo.resolve()}", "\t/elsewhere")
        (config_dir / "runs.tsv").write_text("\n".join([*rows, "a line that is cut o"]) + "\n")
    if other != "no lock":
        lock(repo)
    assert launch.main(args(repo, "--resume")) == 0 and len(started) == 3
    assert len(unlocked) == (0 if other == "no lock" else 1)


def test_the_second_look_sees_a_run_that_began_on_another_host(ended_run, monkeypatch, capsys):
    repo, started, unlocked = ended_run
    lock(repo)
    record = run_on_another_host_later(repo, monkeypatch)
    assert launch.main(args(repo, "--resume")) == 2 and len(started) == 1 and unlocked == []
    assert f"on node2: python tools/status.py --record {record}" in capsys.readouterr().out


def run_on_another_host_later(repo, monkeypatch):
    """Let a run on node2 begin once the plan is made: its registry row and its record come from there."""
    record = repo.parent / "record-on-node2"

    def begin():
        record.mkdir()
        (record / "launch.json").write_text('{"host": "node2"}')
        (record / "status.txt").write_text("started 2026-12-30 09:00:00\n")
        launch.append_registry({"record": record, "launch_dir": repo.resolve(), "output_dir": "/x"})
    while_waiting(monkeypatch, begin)
    return record


def test_a_command_has_no_lock_that_a_run_on_another_host_holds(command_toy):
    repo, started = command_toy
    record = repo.parent / "other"
    record.mkdir()
    (record / "launch.json").write_text('{"host": "node2"}')
    (record / "status.txt").write_text("started 2026-12-30 09:00:00\n")
    launch.append_registry({"record": record, "launch_dir": repo.resolve(), "output_dir": "/x"})
    lock(repo)
    assert launch.main(command_toy_args(repo)) == 0 and len(started) == 1


def another_users_view(monkeypatch):
    """What launch.py sees when another user runs it: everything here so far is alice's."""
    mine = os.getuid()
    monkeypatch.setattr(launch.os, "getuid", lambda: mine + 1)
    for module in (launch, status):
        monkeypatch.setattr(module, "user_name", lambda uid: "alice")


def test_another_users_lock_stops_a_start_and_a_resume(ended_run, monkeypatch, capsys):
    repo, started, unlocked = ended_run
    lock(repo)
    another_users_view(monkeypatch)
    text = (f"the Snakemake lock in {repo.resolve()} belongs to the user alice, whose run launch.py cannot see: it may "
            "still be going. Ask alice first, and wait for a run that is still going. Only when it is certainly over "
            f"is this a stale lock, and the user clears it {unlock_by_hand(repo)}")
    for extra in ([], ["--resume"], ["--resume", "--dry-run"], ["--resume", "--accept-warnings"]):
        assert launch.main(args(repo, *extra)) == 2
        assert capsys.readouterr().out == f"launch.py: {text}\n"
    write_preflight(repo, 1, "WARN")
    refused_twice(repo, lambda repo, *extra: args(repo, "--resume", *extra), capsys, text)
    assert unlocked == [] and len(started) == 1 and (repo / ".snakemake/locks/0.input.lock").exists()


def test_the_second_look_sees_another_users_lock(ended_run, monkeypatch, capsys):
    repo, started, unlocked = ended_run
    another_users_view(monkeypatch)
    while_waiting(monkeypatch, lambda: lock(repo))
    assert launch.main(args(repo, "--resume")) == 2 and len(started) == 1 and unlocked == []
    assert "belongs to the user alice" in capsys.readouterr().out


def test_an_empty_locks_folder_is_no_lock(ended_run):
    repo, started, unlocked = ended_run
    (repo / ".snakemake/locks").mkdir(parents=True)
    assert launch.main(args(repo)) == 0 and launch.main(args(repo, "--resume")) == 0
    assert unlocked == [] and len(started) == 3


NO_ANSWER = ("screen -ls gives no answer, so launch.py cannot tell whether a run is going; try again in a moment. If "
             "it stays so, run screen -ls yourself: it says what is wrong")


@pytest.mark.parametrize("extra", [[], ["--resume"]], ids=["start", "resume"])
def test_without_an_answer_from_screen_nothing_starts(either_toy, monkeypatch, capsys, extra):
    repo, started, arguments = either_toy
    if extra:
        assert launch.main(arguments(repo)) == 0
        started.clear()
    monkeypatch.setattr(launch, "screen_listing", lambda: None)
    capsys.readouterr()
    for more in ([], ["--dry-run"]):
        assert launch.main(arguments(repo, *extra, *more)) == 2
        assert capsys.readouterr().out == f"launch.py: {NO_ANSWER}\n"
    write_preflight(repo, 1, "WARN")
    refused_twice(repo, lambda repo, *more: arguments(repo, *extra, *more), capsys, NO_ANSWER)
    assert started == [] and (extra or not (repo / "results").exists())


def test_the_second_look_needs_an_answer_from_screen(either_toy, monkeypatch, capsys):
    repo, started, arguments = either_toy
    while_waiting(monkeypatch, lambda: monkeypatch.setattr(launch, "screen_listing", lambda: None))
    assert launch.main(arguments(repo)) == 2 and started == [] and not (repo / "results").exists()
    assert NO_ANSWER in capsys.readouterr().out


def test_active_run_on_same_output_folder_refused(toy, monkeypatch, capsys):
    repo, started = toy
    other = repo.parent / "other_record"
    monkeypatch.setattr(launch, "active_runs", lambda: [
        {"record": str(other), "conda_prefix": "", "launch_dir": "/elsewhere",
         "output_dir": str(repo / "results"), "screen_session": "s"}])
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "already active" in out and str(other) in out and started == []


def refused_twice(repo, arguments, capsys, reason):
    """A start that the preflight warns about and that something else is in the way of: the dry run and the real
    start say both, as text and with --json, and keep the exit code of the warnings."""
    expected = ("the preflight warns:\nWARN  disk: ok\n      fix: free some space\n"
                f"and, apart from the warnings: {reason}\n"
                "--accept-warnings does not get past that: settle it first, then look at the warnings again")
    for extra in (["--dry-run"], []):
        assert launch.main(arguments(repo, *extra)) == 1
        assert capsys.readouterr().out == f"launch.py: {expected}\n"
        assert launch.main(arguments(repo, "--json", *extra)) == 1
        data = json.loads(capsys.readouterr().out)
        assert (data["result"], data["reason"], data["record"]) == ("needs_accept_warnings", expected, None)
        assert data["preflight"]["checks"][0]["status"] == "WARN"


def test_warnings_do_not_hide_an_active_run(either_toy, monkeypatch, capsys):
    repo, started, arguments = either_toy
    write_preflight(repo, 1, "WARN")
    monkeypatch.setattr(launch, "active_runs", lambda: [
        {"record": "/elsewhere/record", "conda_prefix": "", "launch_dir": "/elsewhere",
         "output_dir": str(repo / "results"), "screen_session": "s"}])
    refused_twice(repo, arguments, capsys, f"a run is already active on the output folder {repo.resolve() / 'results'} "
                                           "(its record: /elsewhere/record); wait for it or stop it first")
    assert started == [] and not (repo / "results").exists()


def test_warnings_do_not_hide_a_lock_folder(command_toy, capsys):
    repo, started = command_toy
    folder = held_lock(repo / "results", "a.lock", "pid 4242 on node1\n")
    assert launch.main(command_toy_args(repo)) == 2
    reason = capsys.readouterr().out.removeprefix("launch.py: ").rstrip("\n")
    assert str(folder) in reason and "ps -ef" in reason
    write_preflight(repo, 1, "WARN")
    refused_twice(repo, command_toy_args, capsys, reason)
    assert started == []


def test_warnings_do_not_hide_a_stale_lock(toy, capsys):
    repo, started = toy
    lock(repo)
    write_preflight(repo, 1, "WARN")
    assert launch.main(args(repo, "--dry-run")) == 1
    out = capsys.readouterr().out
    assert "\nand, apart from the warnings: stale lock in " in out and "has no run to resume" in out and started == []


def test_resume_does_not_unlock_while_snakemake_is_live(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    lock(repo)
    unlocked = []
    monkeypatch.setattr(launch, "unlock", lambda *a, **k: unlocked.append(a))
    pids = iter([[], [], [777]])  # for the plan, for the second look, right before the unlock
    monkeypatch.setattr(launch, "live_snakemake_pids", lambda folder: next(pids))
    assert launch.main(args(repo, "--resume")) == 2
    assert "not unlocking" in capsys.readouterr().out and unlocked == [] and len(started) == 1


@pytest.mark.integration
@pytest.mark.skipif(shutil.which("screen") is None, reason="needs screen")
def test_toy_run_end_to_end(tmp_path, config_dir, monkeypatch):
    pytest.importorskip("snakemake")
    repo = tmp_path / "ToyFlux"
    (repo / "tools").mkdir(parents=True)
    (repo / "Snakefile").write_text(TOY_SNAKEFILE)
    (repo / "config.yaml").write_text("out: results\n")
    for name in ("launch.py", "status.py", "preflight_lib.py"):
        shutil.copy(TOOLS / name, repo / "tools" / name)
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump({
        "template_version": "0.3.0", "workflow": "toyflux", "outcome_file": "logs/run_outcome.tsv",
        "launch": {"output_dir_key": "out", "snakefile": "Snakefile", "cores_key": None, "sdm": None,
                   "tmpdir_max_length": None, "exclusive_until_rule": None, "cleaned_marker": None},
        "stages": [{"name": "b", "done_when": "b.txt", "finished_rule": "b"}],
        "stops": [], "failures": [], "benign": []}))
    write_preflight(repo, 0)
    name = f"toy{uuid.uuid4().hex[:8]}"
    try:
        proc = subprocess.run([sys.executable, str(repo / "tools/launch.py"), "--config", str(repo / "config.yaml"),
                               "--name", name, "--cores", "1"], cwd=repo, capture_output=True, text=True, check=False)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        record = next((repo / "results/bioflux/runs").iterdir())
        status_file = record / "status.txt"
        for _ in range(120):
            if status_file.exists() and "exit" in status_file.read_text():
                break
            time.sleep(0.5)
        monitor = status.load_monitor(repo / "tools/monitor.yaml")
        payload = status.summarize(record, None, None, monitor)
        assert payload["state"] == "finished" and payload["steps"]["done"] == 3
    finally:
        for info_file in (repo / "results/bioflux/runs").glob("*/launch.json"):
            session = json.loads(info_file.read_text())["screen_session"]
            if status.screen_alive(session):
                subprocess.run(["screen", "-S", session, "-X", "quit"], check=False)


def test_extra_snakemake_args_after_double_dash(toy):
    repo, _started = toy
    assert launch.main(args(repo, "--", "--notemp", "-n")) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    command = (record / "command.txt").read_text()
    assert command.strip().endswith("--keep-going --notemp -n")
    assert "--sdm conda" in command


def test_bad_name_is_refused(toy, capsys):
    repo, started = toy
    argv = args(repo)
    argv[argv.index("--name") + 1] = "bad name"
    assert launch.main(argv) == 2 and started == []


def test_missing_cores_refused(toy, capsys):
    repo, started = toy
    argv = args(repo)
    i = argv.index("--cores")
    del argv[i:i + 2]
    assert launch.main(argv) == 2 and "--cores" in capsys.readouterr().out and started == []


def test_a_core_count_in_the_config_must_be_a_number(toy, capsys):
    repo, started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["cores_key"] = "cores"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    argv = args(repo)
    i = argv.index("--cores")
    del argv[i:i + 2]
    for value in ("true", '"4"', "0"):
        (repo / "config.yaml").write_text(f"out: results\ncores: {value}\n")
        assert launch.main(argv) == 2 and "no usable core count" in capsys.readouterr().out
    (repo / "config.yaml").write_text("out: results\ncores: 4\n")
    assert launch.main(argv) == 0 and len(started) == 1


def test_tmpdir_too_long_refused(toy, capsys):
    repo, started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["tmpdir_max_length"] = 10
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(args(repo, "--tmpdir", "/a/very/long/tmp/folder")) == 2
    assert "10" in capsys.readouterr().out and started == []


REPAIR = "ask the user to repair machine.json; do not remove it: it lists the protected folders of all workflows"


def test_bad_machine_facts_refused(toy, config_dir, capsys):
    repo, started = toy
    config_dir.mkdir(parents=True)
    (config_dir / "machine.json").write_text("{not json")
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "machine.json cannot be used: " in out and REPAIR in out
    assert started == [] and not (repo / "results").exists()


def test_machine_facts_supply_tmpdir_and_prefix(toy, config_dir):
    repo, _started = toy
    config_dir.mkdir(parents=True)
    (config_dir / "machine.json").write_text(json.dumps({"tmpdir": "/data/tmp", "conda_prefix": "/data/envs"}))
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    info = json.loads((record / "launch.json").read_text())
    assert info["tmpdir"] == "/data/tmp" and info["conda_prefix"] == "/data/envs"
    assert "export TMPDIR=/data/tmp" in (record / "run.sh").read_text()
    assert "--conda-prefix /data/envs" in (record / "command.txt").read_text()


def test_resume_without_record_refused(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo, "--resume")) == 2 and started == []


def test_json_started(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo, "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    record = next((repo / "results/bioflux/runs").iterdir())
    assert data["result"] == "started" and data["record"] == str(record)
    assert data["session"] == started[0][0] and data["attach"] == f"screen -r {data['session']}"
    assert data["status_command"] == f"python tools/status.py --record {record}"
    assert data["reason"] is None and data["attempt"] == 1 and data["preflight"]["checks"]


def test_json_dry_run_and_refusals(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo, "--json", "--dry-run")) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "would_start" and not (repo / "results").exists()
    write_preflight(repo, 1, "WARN")
    assert launch.main(args(repo, "--json")) == 1
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "needs_accept_warnings" and data["workflow"] == "toyflux"
    assert data["preflight"]["checks"][0]["status"] == "WARN" and data["record"] is None
    write_preflight(repo, 2, "FAIL")
    assert launch.main(args(repo, "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "refused" and "disk" in data["reason"] and data["record"] is None
    assert data["workflow"] == "toyflux" and data["preflight"]["checks"][0]["status"] == "FAIL"
    assert launch.main(args(repo, "--json", "--cores", "0")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["preflight"] is None and data["workflow"] == "toyflux"
    assert started == []


# The host in launch.json, and no resume of a run that may be live on another host.

def test_launch_json_records_the_host(toy):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    assert json.loads((record / "launch.json").read_text())["host"] == socket.gethostname()


def test_resume_of_a_live_run_on_another_host_refused(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    info = json.loads((record / "launch.json").read_text())
    (record / "launch.json").write_text(json.dumps(dict(info, host="other-host")))
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    capsys.readouterr()
    assert launch.main(args(repo, "--resume")) == 2
    out = capsys.readouterr().out
    assert "other-host" in out and "check that run on other-host first" in out and len(started) == 1
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")
    assert launch.main(args(repo, "--resume")) == 0 and len(started) == 2


ELSEWHERE = {
    "another host": ({"host": "node2"}, (
        "on the host node2 and its last attempt has no exit line, so that run may still be live there; check that run "
        "on node2 first. If it is certainly over, resume it from there, or use a new output folder. If it is certainly "
        "over and cannot be resumed there (the host is gone or has a new name), ")),
    "another user": ({"uid": os.getuid() + 1}, (
        "by the user alice and its last attempt has no exit line, so that run may still be live: launch.py cannot see "
        "another user's run. Check with alice first. If it is certainly over, alice can resume it, or use a new output "
        "folder. If it is certainly over and alice cannot resume it (alice has left, for example), "))}
NOW = "\"$(date '+%F %T')\""


def elsewhere_text(where, record, attempts="started 2026-11-16 09:00:00\n"):
    """What is said of a record that was started elsewhere, with the command that ends it."""
    said = ELSEWHERE[where][1]
    if not attempts:
        said = said.replace("its last attempt has no exit line", "no attempt has begun there").replace(
            "still be live", "be about to begin")
    status_file = shlex.quote(str(record / "status.txt"))
    command = f"'\\nexit 137 %s\\n' {NOW}" if attempts else f"'\\nstarted %s\\nexit 137 %s\\n' {NOW} {NOW}"
    return (f"{said}the user who wants to start the new run ends its record with this command in a "
            f"terminal, and then starts again, also with --resume:\n  printf {command} >> {status_file}")


@pytest.mark.parametrize("attempts", ["started 2026-11-16 09:00:00\n", ""], ids=["begun", "not begun"])
@pytest.mark.parametrize("where", ELSEWHERE)
def test_a_run_started_elsewhere_stops_every_start(either_toy, monkeypatch, capsys, where, attempts):
    repo, started, arguments = either_toy
    monkeypatch.setattr(status, "user_name", lambda uid: "alice")
    assert launch.main(arguments(repo)) == 0
    record = only_record(repo / "results")
    info = json.loads((record / "launch.json").read_text())
    assert info["uid"] == os.getuid()
    (record / "launch.json").write_text(json.dumps({**info, **ELSEWHERE[where][0]}))
    (record / "status.txt").write_text(attempts)
    write_preflight(repo, 1, "WARN")  # the refusal comes before the preflight, so no warning is shown first
    capsys.readouterr()
    text = f"the newest run record {record} was started {elsewhere_text(where, record, attempts)}"
    for extra in itertools.product(([], ["--resume"]), ([], ["--dry-run"]), ([], ["--accept-warnings"])):
        assert launch.main(arguments(repo, *itertools.chain(*extra))) == 2
        assert capsys.readouterr().out == f"launch.py: {text}\n"
    assert launch.main(arguments(repo, "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert (data["result"], data["reason"], data["preflight"]) == ("refused", text, None)
    assert len(started) == 1 and only_record(repo / "results") == record
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")
    assert launch.main(arguments(repo, "--resume", "--accept-warnings")) == 0
    ended_attempt(record)
    assert launch.main(arguments(repo, "--accept-warnings")) == 0 and len(started) == 3


def test_a_record_without_uid_is_its_owners(either_toy, monkeypatch, capsys):
    repo, started, arguments = either_toy
    assert launch.main(arguments(repo)) == 0
    record = only_record(repo / "results")
    info = json.loads((record / "launch.json").read_text())
    del info["uid"]
    (record / "launch.json").write_text(json.dumps(info))
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    assert launch.main(arguments(repo, "--resume", "--dry-run")) == 0  # your own: as before
    another_users_view(monkeypatch)
    capsys.readouterr()
    assert launch.main(arguments(repo, "--resume")) == 2 and len(started) == 1
    assert "was started by the user alice" in capsys.readouterr().out


@pytest.mark.parametrize("extra", [[], ["--resume"]], ids=["start", "resume"])
@pytest.mark.parametrize("where", ELSEWHERE)
def test_the_second_look_sees_a_run_started_elsewhere(either_toy, monkeypatch, capsys, where, extra):
    repo, started, arguments = either_toy
    monkeypatch.setattr(status, "user_name", lambda uid: "alice")
    assert launch.main(arguments(repo)) == 0
    record = only_record(repo / "results")
    (record / "launch.json").rename(repo / "aside")  # written last: the other launch.py is still at the record

    def finish_the_record():
        info = json.loads((repo / "aside").read_text())
        (record / "launch.json").write_text(json.dumps({**info, **ELSEWHERE[where][0]}))
    while_waiting(monkeypatch, finish_the_record)
    capsys.readouterr()
    assert launch.main(arguments(repo, "--accept-warnings", *extra)) == 2 and len(started) == 1
    assert f"{record} was started {elsewhere_text(where, record, '')}" in capsys.readouterr().out


@pytest.mark.parametrize("attempts", ["started 2026-11-16 09:00:00\n", "started 2026-11-16 09:00:00", ""],
                         ids=["begun", "no line end", "not begun"])
@pytest.mark.parametrize("where", ELSEWHERE)
def test_the_user_can_end_the_record_of_a_run_started_elsewhere(either_toy, monkeypatch, capsys, where, attempts):
    repo, started, arguments = either_toy
    monkeypatch.setattr(status, "user_name", lambda uid: "alice")
    config = repo / "config.yaml"
    config.write_text(config.read_text().replace("results", "it's my results"))
    assert launch.main(arguments(repo)) == 0
    record = only_record(repo / "it's my results")
    info = json.loads((record / "launch.json").read_text())
    (record / "launch.json").write_text(json.dumps({**info, **ELSEWHERE[where][0]}))
    (record / "status.txt").write_text(attempts)
    capsys.readouterr()
    assert launch.main(arguments(repo)) == 2
    command = capsys.readouterr().out.splitlines()[-1].strip()
    # the guard protects the record, so only the user can run it
    assert "which BioFlux treats as read-only" in guard.check_bash(command, repo, [], [])
    begun = datetime.now().replace(microsecond=0)
    subprocess.run(["bash", "-c", command], check=True)
    (attempt,) = status.read_status(record / "status.txt")
    first, last = datetime.fromisoformat(attempt.started), datetime.fromisoformat(attempt.ended)
    assert attempt.exit == 137 and begun <= last <= datetime.now()
    # the command asks for the time twice, so the clock can tick in between
    assert attempt.started == "2026-11-16 09:00:00" if attempts else begun <= first <= last
    payload = status.summarize(record, None, None, yaml.safe_load((repo / "tools/monitor.yaml").read_text()))
    assert (payload["state"], payload["cannot_see"]) == ("failed", [])
    for extra in ([], ["--resume"]):
        assert launch.main(arguments(repo, "--dry-run", "--accept-warnings", *extra)) == 0
    assert len(started) == 1


def test_resume_of_a_record_without_host_as_before(toy):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    info = json.loads((record / "launch.json").read_text())
    del info["host"]
    (record / "launch.json").write_text(json.dumps(info))
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    assert launch.main(args(repo, "--resume")) == 0 and len(started) == 2


# Snakemake arguments after -- that delete outputs or environments, move .snakemake or change the run config.

@pytest.mark.parametrize("extra", ["--delete-all-output", "--delete-temp-output", "--delete-all", "--directory",
                                   "--directory=/elsewhere", "--dir", "-d", "-d/elsewhere", "-nd"])
def test_dangerous_snakemake_args_refused(toy, capsys, extra):
    repo, started = toy
    assert launch.main(args(repo, "--json", "--", "--notemp", extra, "x")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "refused" and extra in data["reason"] and data["record"] is None
    assert started == [] and not (repo / "results").exists()


CHANGES_THE_CONFIG = ("would change the run config behind launch.py's checks and record; put the setting into the run "
                      "config given with --config")
DELETES = ("would make Snakemake delete outputs or environments ({}); deleting them is the user's job: show the user "
           "the command instead")


@pytest.mark.parametrize("extra,why", [
    *((word, CHANGES_THE_CONFIG) for word in ("--configfile", "--configfiles", "--configfile=b.yaml", "--configf",
                                              "--config", "--config=out=b", "-C", "-Cout=b", "-nC")),
    ("--conda-cleanup-envs", DELETES.format("--conda-cleanup-envs")),
    ("--conda-cleanup-e", DELETES.format("--conda-cleanup-envs")),
    ("--container-cleanup-images", DELETES.format("--container-cleanup-images")),
    ("--container-c", DELETES.format("--container-cleanup-images")),
    ("--container-cl", DELETES.format("--container-cleanup-images")),
    ("--delete-all", DELETES.format("--delete-all-output"))])
def test_args_that_change_the_config_or_delete_environments_are_refused(toy, capsys, extra, why):
    repo, started = toy
    for more in ([], ["--dry-run"], ["--resume"]):
        assert launch.main(args(repo, *more, "--", "--notemp", extra, "out=b")) == 2
        assert capsys.readouterr().out == f"launch.py: {extra} after -- {why}\n"
    assert started == [] and not (repo / "results").exists()


def test_harmless_snakemake_args_pass(toy):
    repo, started = toy
    assert launch.main(args(repo, "--", "-n", "--delete", "-j2", "--dry-run", "-pn", "--conda-cleanup-pkgs",
                                    "--conda-create-envs-only", "--conda-frontend", "conda", "--container-image", "x",
                                    "-jC", "--rerun-triggers", "mtime")) == 0 and len(started) == 1


# launch.json records the TMPDIR the run gets.

@pytest.mark.parametrize("given,inherited,expected", [
    ("/data/given", "/data/inherited", "/data/given"),
    (None, "/data/inherited", "/data/inherited"),
    (None, None, None),
])
def test_launch_json_records_the_effective_tmpdir(toy, monkeypatch, given, inherited, expected):
    repo, _started = toy
    if inherited:
        monkeypatch.setenv("TMPDIR", inherited)
    else:
        monkeypatch.delenv("TMPDIR", raising=False)
    assert launch.main(args(repo, *(["--tmpdir", given] if given else []))) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    assert json.loads((record / "launch.json").read_text())["tmpdir"] == expected
    assert ("export TMPDIR=" in (record / "run.sh").read_text()) is (expected is not None)


# Resume keeps the name, conda prefixes resolve, machine.json is validated, refusals carry the plan.

def test_resume_keeps_the_recorded_name(toy, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    argv = args(repo, "--resume")
    assert launch.main(argv) == 0  # the same command plus --resume
    assert json.loads((record / "launch.json").read_text())["name"] == "toy"
    capsys.readouterr()
    argv[argv.index("--name") + 1] = "other"
    assert launch.main(argv) == 2
    assert "a resumed run keeps its name toy" in capsys.readouterr().out
    assert json.loads((record / "launch.json").read_text())["name"] == "toy" and len(started) == 2


def test_conda_prefix_compared_resolved(toy, monkeypatch, capsys):
    repo, _started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["exclusive_until_rule"] = "install_signalp6"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    other = repo.parent / "other_record"
    other.mkdir()
    (other / "console.log").write_text("### bioflux attempt 1 started x\nrule install_signalp6:\n")
    row = {"record": str(other), "conda_prefix": str(repo / "envs"), "launch_dir": "/elsewhere",
           "screen_session": "s"}
    monkeypatch.setattr(launch, "active_runs", lambda: [row])
    assert launch.main(args(repo, "--conda-prefix", "envs")) == 2  # relative: against the launch folder
    assert str(other) in capsys.readouterr().out
    assert launch.main(args(repo, "--conda-prefix", str(repo / "envs") + "/")) == 2
    capsys.readouterr()
    row["conda_prefix"] = "envs"  # an older row with a relative prefix, resolved against its own launch folder
    row["launch_dir"] = str(repo)
    assert launch.main(args(repo, "--conda-prefix", str(repo / "envs"))) == 2
    capsys.readouterr()
    assert launch.main(args(repo, "--conda-prefix", str(repo / "other-envs"))) == 0


def test_registry_row_stores_the_resolved_prefix(toy, config_dir):
    repo, _started = toy
    assert launch.main(args(repo, "--conda-prefix", "envs")) == 0
    row = (config_dir / "runs.tsv").read_text().splitlines()[1].split("\t")
    assert row[6] == str(repo.resolve() / "envs")


@pytest.mark.parametrize("key", ["tmpdir", "conda_prefix", "downloads_dir"])
def test_machine_json_value_must_be_text(toy, config_dir, capsys, key):
    repo, started = toy
    config_dir.mkdir(parents=True)
    (config_dir / "machine.json").write_text(json.dumps({key: 42}))
    assert launch.main(args(repo)) == 2
    assert f"machine.json: {key} must be a folder path (text); {REPAIR}" in capsys.readouterr().out
    assert started == [] and not (repo / "results").exists() and not (config_dir / "runs.tsv").exists()


def test_resume_unlocks_before_writing_the_record(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    before = ((record / "command.txt").read_text(), (record / "launch.json").read_text())
    lock(repo)

    def broken(*a, **k):
        raise subprocess.CalledProcessError(1, "snakemake", stderr="unlock failed")
    monkeypatch.setattr(launch, "unlock", broken)
    assert launch.main(args(repo, "--resume")) == 2
    assert "unlock failed" in capsys.readouterr().out
    assert ((record / "command.txt").read_text(), (record / "launch.json").read_text()) == before
    assert len(started) == 1


def test_a_failed_unlock_writes_no_registry_row(toy, config_dir, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    rows = (config_dir / "runs.tsv").read_text()
    lock(repo)

    def broken(*a, **k):
        raise subprocess.CalledProcessError(1, "snakemake", stderr="unlock failed")
    monkeypatch.setattr(launch, "unlock", broken)
    assert launch.main(args(repo, "--resume")) == 2
    assert "unlock failed" in capsys.readouterr().out
    assert (config_dir / "runs.tsv").read_text() == rows  # no row for an attempt that never started
    assert len(started) == 1


def test_json_refusal_inside_start_carries_workflow_and_preflight(toy, monkeypatch, capsys):
    repo, started = toy

    def broken(row):
        raise OSError("disk quota exceeded")
    monkeypatch.setattr(launch, "append_registry", broken)
    assert launch.main(args(repo, "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["workflow"] == "toyflux" and data["preflight"]["checks"][0]["status"] == "PASS"
    assert "was created" in data["reason"] and started == []


def test_json_could_not_start_carries_workflow_and_preflight(toy, monkeypatch, capsys):
    repo, _started = toy

    def broken(session, script):
        raise subprocess.CalledProcessError(1, "screen", stderr="no screen")
    monkeypatch.setattr(launch, "start_screen", broken)
    assert launch.main(args(repo, "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert "could not start" in data["reason"] and data["workflow"] == "toyflux" and data["preflight"]["checks"]


def test_a_screen_that_fails_is_no_start(toy, tmp_path, monkeypatch, capsys):
    repo, _started = toy
    program(tmp_path / "bin/screen", "#!/bin/bash\n[ \"$1\" = -ls ] || echo 'no more sessions' >&2\nexit 1\n")
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}:{os.environ['PATH']}")
    monkeypatch.setattr(launch, "start_screen", START_SCREEN)
    assert launch.main(args(repo, "--json")) == 2
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "refused" and data["reason"].startswith("could not start: ") and "screen" in data["reason"]


def failed_start(either_toy, tmp_path, monkeypatch, *extra):
    """A start for which screen cannot open the session; the record that it leaves."""
    repo, _started, arguments = either_toy
    program(tmp_path / "bin/screen", "#!/bin/bash\nexit 1\n")
    with monkeypatch.context() as patch:
        patch.setenv("PATH", f"{tmp_path / 'bin'}:{os.environ['PATH']}")
        patch.setattr(launch, "start_screen", START_SCREEN)
        assert launch.main(arguments(repo, "--accept-warnings", *extra)) == 2
    return only_record(repo / "results")


@pytest.mark.parametrize("extra", [[], ["--resume"]], ids=["start", "resume"])
@pytest.mark.parametrize("where", ["another host", "another user"])
def test_a_start_that_failed_elsewhere_stops_no_start(either_toy, tmp_path, monkeypatch, capsys, where, extra):
    repo, started, arguments = either_toy
    record = failed_start(either_toy, tmp_path, monkeypatch)
    note = (record / "not_started.txt").read_text()
    assert re.fullmatch(r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d could not start: Command .* exit status 1\.\n", note)
    assert not (record / "status.txt").exists()  # it would make the output folder a protected one
    info = json.loads((record / "launch.json").read_text())
    (record / "launch.json").write_text(json.dumps({**info, **ELSEWHERE[where][0]}))
    capsys.readouterr()
    assert launch.main(arguments(repo, "--accept-warnings", *extra)) == 0 and len(started) == 1
    monkeypatch.setattr(status, "user_name", lambda uid: "alice")
    if extra:  # the attempt that is about to begin: the note is kept under a name that says nothing about it
        assert not (record / "not_started.txt").exists()
        (kept,) = record.glob("not_started*")
        assert re.fullmatch(r"not_started-\d{8}-\d{6}\.txt", kept.name) and kept.read_text() == note
        (record / "launch.json").write_text(json.dumps({**info, **ELSEWHERE[where][0]}))
        assert launch.main(arguments(repo, "--accept-warnings")) == 2 and len(started) == 1


@pytest.mark.parametrize("begun", ["status.txt", "console.log"])
def test_a_note_about_a_failed_start_is_nothing_beside_an_attempt(either_toy, tmp_path, monkeypatch, capsys, begun):
    repo, started, arguments = either_toy
    record = failed_start(either_toy, tmp_path, monkeypatch)
    info = json.loads((record / "launch.json").read_text())
    (record / "launch.json").write_text(json.dumps({**info, "host": "node2"}))
    (record / begun).write_text({"status.txt": "started 2026-12-30 09:00:00\n",
                                 "console.log": "### bioflux attempt 1 started 2026-12-30 09:00:00\n"}[begun])
    capsys.readouterr()
    assert launch.main(arguments(repo)) == 2 and started == []
    assert "was started on the host node2" in capsys.readouterr().out


def test_a_resume_that_fails_leaves_no_note_beside_an_attempt(either_toy, tmp_path, monkeypatch):
    repo, _started, arguments = either_toy
    assert launch.main(arguments(repo)) == 0
    ended_attempt(only_record(repo / "results"))
    assert not (failed_start(either_toy, tmp_path, monkeypatch, "--resume") / "not_started.txt").exists()


def test_a_record_that_cannot_be_written_is_a_failed_start(either_toy, monkeypatch, capsys):
    repo, started, arguments = either_toy
    copyfile = launch.shutil.copyfile

    def full(source, target):
        copyfile(source, target)
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(launch.shutil, "copyfile", full)
    assert launch.main(arguments(repo)) == 2 and started == []
    note = (only_record(repo / "results") / "not_started.txt").read_text()
    assert note.endswith(" could not start: [Errno 28] No space left on device\n")


def broken_registry(row):
    raise OSError("disk quota exceeded")


def test_every_note_about_a_failed_start_is_kept(either_toy, tmp_path, monkeypatch):
    repo, _started, arguments = either_toy
    record = failed_start(either_toy, tmp_path, monkeypatch)
    for number in range(3):  # several tries can fall into one second
        (record / "not_started.txt").write_text(f"reason {number}\n")
        failed_start(either_toy, tmp_path, monkeypatch, "--resume")
    (record / "not_started.txt").write_text("reason 3\n")
    monkeypatch.setattr(launch, "append_registry", broken_registry)
    assert launch.main(arguments(repo, "--accept-warnings", "--resume")) == 2
    assert (record / "not_started.txt").read_text().endswith(" could not start: disk quota exceeded\n")
    kept = [path.read_text() for path in record.glob("not_started-*.txt")]
    assert sorted(kept) == [f"reason {number}\n" for number in range(4)]


@pytest.mark.parametrize("listing,noted", [("", True), ("No Sockets found in /run/screen/S-me.\n", True),
                                           (None, False), ("\t12.{}\t(Detached)\n", False)],
                         ids=["no screen", "not listed", "no answer", "listed"])
def test_a_failed_start_is_noted_only_when_no_session_can_be_there(either_toy, monkeypatch, listing, noted):
    repo, _started, arguments = either_toy
    asked = []

    def broken(session, script):
        def answer():
            asked.append(session)
            return listing and listing.format(session)
        monkeypatch.setattr(launch, "screen_alive", status.screen_alive)
        monkeypatch.setattr(launch, "screen_listing", answer)
        monkeypatch.setattr(status, "screen_listing", answer)
        raise subprocess.CalledProcessError(1, "screen")
    monkeypatch.setattr(launch, "start_screen", broken)
    assert launch.main(arguments(repo)) == 2
    assert (only_record(repo / "results") / "not_started.txt").exists() is noted and len(asked) == 1


def test_a_start_without_a_registry_row_is_noted(either_toy, monkeypatch, capsys):
    repo, started, arguments = either_toy
    with monkeypatch.context() as patch:
        patch.setattr(launch, "append_registry", broken_registry)
        assert launch.main(arguments(repo)) == 2 and started == []
    record = only_record(repo / "results")
    assert capsys.readouterr().out.strip() == (
        f"launch.py: cannot write {launch.registry_path()}: disk quota exceeded; the record folder {record} was "
        "created but no run was started")
    assert (record / "not_started.txt").read_text().endswith(" could not start: disk quota exceeded\n")
    monkeypatch.setattr(status, "_recorded_uid", lambda record, info: os.getuid() + 1)  # as another user sees it
    assert launch.main(arguments(repo, "--accept-warnings")) == 0 and len(started) == 1


def test_a_resume_adds_its_host_to_host_txt(either_toy, monkeypatch, capsys):
    repo, started, arguments = either_toy
    assert launch.main(arguments(repo)) == 0
    record = only_record(repo / "results")
    ended_attempt(record)
    here = (record / "host.txt").read_text()
    assert launch.main(arguments(repo, "--resume", "--accept-warnings")) == 0
    assert (record / "host.txt").read_text() == here  # the same host again
    there = "hostname: node2\ncores: 8\nmemory_gb: 30.0"  # the line end is missing, as after a full disk
    (record / "host.txt").write_text(there)
    write_text = Path.write_text

    def full(path, *given, **kept):
        if path.name == "launch.json":
            write_text(path, "")
            raise OSError(28, "No space left on device")
        return write_text(path, *given, **kept)
    with monkeypatch.context() as patch:
        patch.setattr(Path, "write_text", full)
        assert launch.main(arguments(repo, "--resume", "--accept-warnings")) == 2
    assert (record / "host.txt").read_text() == f"{there}\n{here}"
    assert status.recorded_host(record, {}) == socket.gethostname()
    assert launch.main(arguments(repo, "--resume", "--accept-warnings")) == 0 and len(started) == 3


@pytest.mark.parametrize("left", [None, "", "{bad", "[1]"], ids=["missing", "empty", "broken", "a list"])
def test_the_host_of_a_record_with_a_damaged_launch_json(either_toy, monkeypatch, capsys, left):
    repo, started, arguments = either_toy
    assert launch.main(arguments(repo)) == 0
    record = only_record(repo / "results")
    (record / "status.txt").write_text("started 2026-12-30 09:00:00\n")
    if left is None:
        (record / "launch.json").unlink()
    else:
        (record / "launch.json").write_text(left)
    host = (record / "host.txt").read_text()
    for extra in ([], ["--resume"]):
        (record / "host.txt").write_text(host)
        assert launch.main(arguments(repo, "--dry-run", "--accept-warnings", *extra)) == 0  # of this host
        (record / "host.txt").write_text(re.sub("^hostname: .*", "hostname: node2", host))
        capsys.readouterr()
        assert launch.main(arguments(repo, "--dry-run", "--accept-warnings", *extra)) == 2
        assert "was started on the host node2" in capsys.readouterr().out
    assert len(started) == 1


def test_registry_failure_on_resume_says_reused(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0

    def broken(row):
        raise OSError("disk quota exceeded")
    monkeypatch.setattr(launch, "append_registry", broken)
    capsys.readouterr()
    assert launch.main(args(repo, "--resume")) == 2
    out = capsys.readouterr().out
    assert "was reused" in out and "was created" not in out and len(started) == 1


# A dry run writes nothing; a resume reruns incomplete jobs, opens its own session, adds a registry row and needs
# a run record.

def test_dry_run_writes_no_registry_row_and_no_record(toy, config_dir):
    repo, started = toy
    assert launch.main(args(repo, "--dry-run")) == 0
    assert not (config_dir / "runs.tsv").exists() and not (repo / "results").exists() and started == []


def test_resume_passes_rerun_incomplete(toy):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    assert launch.main(args(repo, "--resume")) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    first, second = (record / "command.txt").read_text().splitlines()
    assert "--rerun-incomplete" not in first and "--rerun-incomplete" in second


def test_resume_starts_a_new_session_and_adds_a_registry_row(toy, config_dir):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")  # run.sh's job
    assert launch.main(args(repo, "--resume")) == 0
    assert len(started) == 2 and started[0][0] != started[1][0] and started[1][0].endswith("-a2")
    rows = (config_dir / "runs.tsv").read_text().splitlines()
    assert len(rows) == 3 and rows[2].split("\t")[5] == started[1][0]


def test_no_record_message(toy, capsys):
    repo, _started = toy
    assert launch.main(args(repo, "--resume")) == 2
    out = capsys.readouterr().out
    assert f"nothing to resume: no run record under {repo / 'results/bioflux/runs'}" in out


# The versions a run record names, what launch.py prints, and which processes count as a run.

def test_launch_json_records_both_template_versions(toy):
    repo, _started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["template_version"] = "0.0.9"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(args(repo)) == 0
    record = next((repo / "results/bioflux/runs").iterdir())
    info = json.loads((record / "launch.json").read_text())
    assert info["template_version"] == launch.TEMPLATE_VERSION == "0.3.0"
    assert info["monitor_template_version"] == "0.0.9"


@pytest.mark.parametrize("text, expected", [
    ("cff-version: 1.2.0\nversion: 1.4.2\n", "1.4.2"),
    ("version: '2.0'\n", "2.0"),
    ('version:"3.1" # note\n', "3.1"),
    ("title: x\n", "unknown"),
])
def test_code_txt_version_from_citation(tmp_path, text, expected):
    (tmp_path / "CITATION.cff").write_text(text)
    record = tmp_path / "record"
    record.mkdir()
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    launch.write_record(record, argv=["py"], config=config, repo=tmp_path, info={})
    assert f"\nversion: {expected}\n" in (record / "code.txt").read_text()


def test_code_txt_version_unknown_without_file(tmp_path):
    record = tmp_path / "record"
    record.mkdir()
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    launch.write_record(record, argv=["py"], config=config, repo=tmp_path, info={})
    assert "version: unknown\n" in (record / "code.txt").read_text()


def test_unreadable_citation_never_fails_the_launch(tmp_path):
    (tmp_path / "CITATION.cff").mkdir()  # reading it raises IsADirectoryError
    record = tmp_path / "record"
    record.mkdir()
    config = tmp_path / "run.yaml"
    config.write_text("out: x\n")
    launch.write_record(record, argv=["py"], config=config, repo=tmp_path, info={})
    assert "version: unknown\n" in (record / "code.txt").read_text()


def test_unreadable_preflight_report_shows_its_stderr(toy, capsys):
    repo, started = toy
    (repo / "tools/preflight.py").write_text(
        "import sys\n"
        "for number in range(30):\n"
        "    print(f'noise {number}', file=sys.stderr)\n"
        "print('not json')\n")
    assert launch.main(args(repo)) == 2
    captured = capsys.readouterr()
    out = captured.out + captured.err
    assert "noise 29" in out and "noise 10" in out and not re.search(r"noise 9\b", out)
    assert started == []


def test_active_runs_lists_screen_once(toy, config_dir, monkeypatch):
    rows = ["\t".join(launch.REGISTRY_HEADER)]
    for number in range(5):
        rows.append("\t".join(["t", "toyflux", "toy", "results", f"rec{number}", f"s{number}", "", "/x"]))
    config_dir.mkdir(exist_ok=True)
    (config_dir / "runs.tsv").write_text("\n".join(rows) + "\n")
    calls = []

    def fake_run(command, **kwargs):
        calls.append(command)
        return subprocess.CompletedProcess(command, 1, stdout="There are screens on:\n\t12.s3\t(Detached)\n")

    monkeypatch.setattr(launch, "screen_alive", status.screen_alive)  # the fixture's stubs would hide the real ones
    monkeypatch.setattr(launch, "screen_listing", status.screen_listing)
    monkeypatch.setattr(status.subprocess, "run", fake_run)
    found = launch.active_runs()
    assert [row["screen_session"] for row in found] == ["s3"]
    assert len(calls) == 1


def test_printed_commands_are_quoted(toy, capsys):
    repo, _started = toy
    (repo / "config.yaml").write_text("out: my results\n")
    assert launch.main(args(repo, "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    record = data["record"]
    assert " " in record
    assert data["status_command"] == f"python tools/status.py --record {shlex.quote(record)}"
    assert data["status_command"].endswith("'")
    assert launch.main(args(repo, "--dry-run")) == 0
    assert "--record '" in capsys.readouterr().out


def test_session_name_is_quoted_in_the_attach_command(toy, capsys):
    repo, _started = toy
    assert launch.main(args(repo, "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["attach"] == f"screen -r {shlex.quote(data['session'])}"


def test_other_users_snakemake_is_ignored(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    repo.mkdir()
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))
    assert launch.live_snakemake_pids(repo) == [4242]
    monkeypatch.setattr(launch.os, "getuid", lambda: os.stat(tmp_path).st_uid + 1)
    assert launch.live_snakemake_pids(repo) == []


def test_refusal_does_not_name_another_users_process(toy, tmp_path, monkeypatch, capsys):
    repo, started = toy
    lock(repo)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))
    monkeypatch.setattr(launch.os, "getuid", lambda: os.stat(tmp_path).st_uid + 1)
    assert launch.main(args(repo)) == 2
    out = capsys.readouterr().out
    assert "4242" not in out and "stale lock" in out
    assert started == []


@pytest.mark.parametrize("cmdline, expected", [
    (b"/env/bin/snakemake\x00--cores\x001", [4242]),
    (b"python3.11\x00-u\x00-m\x00snakemake\x00-n", [4242]),
    (b"/env/bin/python\x00/env/bin/snakemake\x00-n", [4242]),
    (b"python\x00train.py\x00--tool\x00snakemake", []),
    (b"vim\x00snakemake.log", []),
    (b"python\x00-m\x00pytest\x00tests/snakemake_helpers", []),
    (b"", []),
])
def test_live_process_match_is_strict(tmp_path, monkeypatch, cmdline, expected):
    repo = tmp_path / "repo"
    repo.mkdir()
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo, cmdline))
    assert launch.live_snakemake_pids(repo) == expected


def test_resume_picks_the_newest_record_by_suffix_number(toy):
    repo, _started = toy
    runs = repo / "results/bioflux/runs"
    for name in ("20261116-090507-toy", "20261116-090507-toy-2", "20261116-090507-toy-10"):
        (runs / name).mkdir(parents=True)
        (runs / name / "launch.json").write_text(json.dumps({"name": "toy", "host": socket.gethostname()}))
    assert launch._newest_record(repo / "results").name == "20261116-090507-toy-10"


@pytest.mark.parametrize("script", ["launch.py", "status.py"])
def test_the_script_runs_in_isolated_mode(script):
    path = Path(__file__).resolve().parents[1] / script
    done = subprocess.run([sys.executable, "-I", str(path), "--help"], capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr


def test_tmpdir_limit_counts_bytes(toy, capsys):
    repo, started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["tmpdir_max_length"] = 10
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(args(repo, "--tmpdir", "/\u00e9\u00e9\u00e9\u00e9\u00e9\u00e9")) == 2  # 7 characters, 13 bytes
    assert "13 bytes" in capsys.readouterr().out and started == []


# 0.3: the command engine, for a workflow that is not Snakemake.

COMMAND = ["Rscript", "scripts/run_multi_tax_levels.R", "{config}"]


def program(path, text="#!/bin/bash\n"):
    path.parent.mkdir(exist_ok=True)
    path.write_text(text)
    path.chmod(0o755)
    return path


@pytest.fixture
def command_toy(toy, monkeypatch):
    """The toy repository with the command engine: its monitor.yaml and run config rewritten, and a stand-in
    for Rscript on PATH."""
    repo, started = toy
    program(repo.parent / "bin/Rscript")
    monkeypatch.setenv("PATH", f"{repo.parent / 'bin'}:{os.environ['PATH']}")
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"] = {"engine": "command", "command": COMMAND, "output_dir_key": "output.dir",
                         "lock_glob": "*.lock", "cleaned_marker": "CLEANED"}
    monitor["step_lines"] = {"started": r"^== Step (\S+) started$", "finished": r"^== Step (\S+) finished \(",
                             "failed": r"^== Step (\S+) failed \(", "log": "^Its output is in (.+)$"}
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    (repo / "config.yaml").write_text("output:\n  dir: results\n")

    def no_snakemake(python):
        raise AssertionError("the command engine must not ask for a Snakemake version")
    monkeypatch.setattr(launch, "_snakemake_version", no_snakemake)
    return repo, started


def command_toy_args(repo, *extra):
    return ["--config", str(repo / "config.yaml"), "--name", "tab", "--repo", str(repo),
            "--monitor", str(repo / "tools/monitor.yaml"), *extra]


def only_record(output_dir):
    (record,) = (output_dir / "bioflux/runs").iterdir()
    return record


def registry_row(config_dir):
    (_header, row) = (config_dir / "runs.tsv").read_text().splitlines()
    return dict(zip(launch.REGISTRY_HEADER, row.split("\t"), strict=True))


def held_lock(output_dir, name, info):
    folder = output_dir / name
    folder.mkdir(parents=True)
    if info is not None:
        (folder / "info.txt").write_text(info)
    return folder


def test_command_argv_holds_the_config():
    assert launch.build_command_argv(COMMAND, Path("/c/run.yaml")) == [
        "Rscript", "scripts/run_multi_tax_levels.R", "/c/run.yaml"]
    # {config} may stand inside a word; every other word stays as written
    assert launch.build_command_argv(["tool", "--config={config}", "{x}"], Path("/c/my run.yaml")) == [
        "tool", "--config=/c/my run.yaml", "{x}"]


def test_command_run_has_no_snakemake_parts(command_toy, config_dir, capsys):
    repo, started = command_toy
    config_dir.mkdir(parents=True)
    (config_dir / "machine.json").write_text(json.dumps({"tmpdir": "/data/tmp", "conda_prefix": "/data/envs"}))
    assert launch.main(command_toy_args(repo, "--json")) == 0 and len(started) == 1
    data = json.loads(capsys.readouterr().out)
    record = only_record(repo / "results")
    expected = ["Rscript", "scripts/run_multi_tax_levels.R", str(repo.resolve() / "config.yaml")]
    assert data["command"] == expected and data["unlock"] is False
    assert (record / "command.txt").read_text() == shlex.join(expected) + "\n"
    info = json.loads((record / "launch.json").read_text())
    assert info["output_dir"] == str(repo.resolve() / "results")  # resolved, not as written in the config
    assert info["cores"] is None and info["conda_prefix"] is None and info["tmpdir"] == "/data/tmp"
    assert "export TMPDIR=/data/tmp" in (record / "run.sh").read_text()
    # Lines, not the whole text: the conda environment named there may be called snakemake.
    assert not [line for line in (record / "code.txt").read_text().splitlines() if line.startswith("snakemake")]
    row = registry_row(config_dir)
    assert row["output_dir"] == str(repo.resolve() / "results") and row["conda_prefix"] == ""
    assert row["record"] == str(record) and row["screen_session"] == started[0][0]


def test_command_run_script_runs_the_command_from_the_repository(command_toy):
    repo, started = command_toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["command"] = [sys.executable, "-c", "import os, sys; print(os.getcwd(), *sys.argv[1:], sep='|')",
                                    "--config={config}"]
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(command_toy_args(repo)) == 0
    record = only_record(repo / "results")
    subprocess.run(["bash", str(started[0][1])], check=True)  # what screen would run
    console = (record / "console.log").read_text().splitlines()
    assert console[-1] == f"{repo.resolve()}|--config={repo.resolve() / 'config.yaml'}"
    assert (record / "status.txt").read_text().splitlines()[-1].startswith("exit 0 ")


def test_command_refuses_cores(command_toy, capsys):
    repo, started = command_toy
    assert launch.main(command_toy_args(repo, "--cores", "4")) == 2
    out = capsys.readouterr().out
    assert "--cores" in out and "run config" in out  # the reason: the command takes no core count
    assert started == [] and not (repo / "results").exists()


@pytest.mark.parametrize("extra, named", [
    (["--conda-prefix", "/envs"], "--conda-prefix"),
    (["--", "--notemp"], "--notemp"),
    (["--", "x", "y"], "after -- (x y)"),
    (["--", "--delete-all-output"], "--delete-all-output"),
])
def test_command_refuses_conda_prefix_and_extra_arguments(command_toy, capsys, extra, named):
    repo, started = command_toy
    assert launch.main(command_toy_args(repo, *extra)) == 2
    assert named in capsys.readouterr().out
    assert started == [] and not (repo / "results").exists()


@pytest.mark.parametrize("text", [
    'output:\n  dir: ""\n',
    "output:\n  dir:\n",  # null
])
def test_command_empty_output_dir_is_the_repository(command_toy, config_dir, text):
    repo, started = command_toy
    (repo / "config.yaml").write_text(text)
    assert launch.main(command_toy_args(repo)) == 0 and len(started) == 1
    info = json.loads((only_record(repo) / "launch.json").read_text())
    assert info["output_dir"] == str(repo.resolve())
    assert registry_row(config_dir)["output_dir"] == str(repo.resolve())


@pytest.mark.parametrize("key, text", [
    ("output.dri", "output:\n  dir: results\n"),  # a typo in the monitor file's output_dir_key
    ("output.dir", "input:\n  dir: x\n"),  # no output section
    ("output.dir", "output:\n"),  # a section with nothing in it: the key is not there
    ("output.dir", "output: results\n"),  # not a section
])
def test_command_config_without_the_output_key_is_refused(command_toy, capsys, key, text):
    repo, started = command_toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["output_dir_key"] = key
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    (repo / "config.yaml").write_text(text)
    assert launch.main(command_toy_args(repo)) == 2
    assert f"has no {key}" in capsys.readouterr().out
    assert started == [] and not (repo / "bioflux").exists()


def test_command_expands_a_leading_tilde(command_toy, config_dir, tmp_path, monkeypatch):
    repo, _started = command_toy
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (repo / "config.yaml").write_text('output:\n  dir: "~/tab_out"\n')
    assert launch.main(command_toy_args(repo)) == 0
    output = tmp_path.resolve() / "home/tab_out"
    assert json.loads((only_record(output) / "launch.json").read_text())["output_dir"] == str(output)
    assert registry_row(config_dir)["output_dir"] == str(output)
    assert not (repo / "~").exists()


@pytest.mark.parametrize("value", ["5", "false", "[a]"])
def test_command_output_dir_must_be_text(command_toy, capsys, value):
    repo, started = command_toy
    (repo / "config.yaml").write_text(f"output:\n  dir: {value}\n")
    assert launch.main(command_toy_args(repo)) == 2
    out = capsys.readouterr().out
    assert "output.dir" in out and "text" in out and started == []


def test_command_refuses_on_a_lock_and_keeps_it(command_toy, config_dir, capsys):
    repo, started = command_toy
    first = held_lock(repo / "results", "20261230_a.lock", "pid 4242 on node1\nsecond line\n")
    second = held_lock(repo / "results", "20261230_b.lock", None)  # a lock without info.txt holds too
    assert launch.main(command_toy_args(repo)) == 2
    out = capsys.readouterr().out
    assert str(first.resolve()) in out and "pid 4242 on node1" in out and "second line" not in out
    assert str(second.resolve()) in out and "no info.txt" in out
    assert "The process named there can be gone while a step it started still works" in out and "ps -ef" in out
    assert out.strip().endswith("Only when no process of that run is left, the user removes the lock folder "
                                "(launch.py never removes one) and starts again")
    assert (first / "info.txt").read_text() == "pid 4242 on node1\nsecond line\n" and second.is_dir()
    assert started == [] and not (repo / "results/bioflux").exists() and not (config_dir / "runs.tsv").exists()
    assert launch.main(command_toy_args(repo, "--dry-run")) == 2  # the same refusal


def test_command_resume_refuses_on_a_lock(command_toy, capsys):
    repo, started = command_toy
    assert launch.main(command_toy_args(repo)) == 0
    record = only_record(repo / "results")
    before = ((record / "command.txt").read_text(), (record / "launch.json").read_text())
    folder = held_lock(repo / "results", "20261230_a.lock", "pid 4242\n")  # as a killed run leaves it
    capsys.readouterr()
    assert launch.main(command_toy_args(repo, "--resume")) == 2
    out = capsys.readouterr().out
    assert str(folder.resolve()) in out and "pid 4242" in out and "remove" in out
    assert folder.is_dir() and len(started) == 1
    assert ((record / "command.txt").read_text(), (record / "launch.json").read_text()) == before


def test_command_unusable_lock_glob_is_a_monitor_error(command_toy, capsys):
    repo, started = command_toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["lock_glob"] = "."
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(command_toy_args(repo)) == 2  # not a crash, which would exit 1 as a preflight warning does
    out = capsys.readouterr().out
    assert "cannot read the monitor file" in out and "launch.lock_glob" in out
    assert started == [] and not (repo / "results").exists()


def test_command_ignores_a_lock_file_that_is_no_folder(command_toy):
    repo, started = command_toy
    (repo / "config.yaml").write_text('output:\n  dir: ""\n')  # the repository, where renv.lock lies
    (repo / "renv.lock").write_text("{}\n")
    assert launch.main(command_toy_args(repo)) == 0 and len(started) == 1


def test_command_skips_snakemakes_lock_and_process_checks(command_toy, tmp_path, monkeypatch):
    repo, started = command_toy
    lock(repo)  # a .snakemake lock in the launch folder, and a live Snakemake process there
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, repo))

    def no_unlock(*args, **kwargs):
        raise AssertionError("the command engine has no unlock")
    monkeypatch.setattr(launch, "unlock", no_unlock)
    assert launch.main(command_toy_args(repo)) == 0
    assert launch.main(command_toy_args(repo, "--resume")) == 0 and len(started) == 2


def test_command_refuses_a_run_active_on_the_output_folder(command_toy, monkeypatch, capsys):
    repo, started = command_toy
    other = repo.parent / "other_record"
    monkeypatch.setattr(launch, "active_runs", lambda: [
        {"record": str(other), "conda_prefix": "", "launch_dir": "/elsewhere",
         "output_dir": str(repo / "results"), "screen_session": "s"}])
    assert launch.main(command_toy_args(repo)) == 2
    out = capsys.readouterr().out
    assert "already active" in out and str(other) in out and started == []


def test_command_resume_repeats_the_command(command_toy, config_dir):
    repo, started = command_toy
    assert launch.main(command_toy_args(repo)) == 0
    record = only_record(repo / "results")
    (record / "status.txt").write_text("started 2026-12-30 09:00:00\nexit 1 2026-12-30 09:01:00\n")  # run.sh's job
    assert launch.main(command_toy_args(repo, "--resume")) == 0
    first, second = (record / "command.txt").read_text().splitlines()
    assert first == second and "--rerun-incomplete" not in second
    assert "### bioflux attempt 2" in (record / "run.sh").read_text()
    assert only_record(repo / "results") == record
    assert len(started) == 2 and started[1][0].endswith("-a2") and started[1][1] == record / "run.sh"
    rows = (config_dir / "runs.tsv").read_text().splitlines()
    assert len(rows) == 3 and rows[2].split("\t")[5] == started[1][0]


def test_command_resume_keeps_the_failed_step_output(command_toy):
    repo, _started = command_toy
    assert launch.main(command_toy_args(repo)) == 0
    record = only_record(repo / "results")
    parts = "results/toy_saved_learners/report_parts/13_train_models"
    (repo / parts).mkdir(parents=True)
    (repo / parts / "output.txt").write_text("boom\n")
    (record / "console.log").write_text(
        "### bioflux attempt 1 started x\n== Step 13_train_models started\n== Step 13_train_models failed (1 sec)\n"
        f"Step 13_train_models failed: boom\nIts output is in {parts}/output.txt\n")  # relative to the repository
    (record / "status.txt").write_text("started 2026-12-30 09:00:00\nexit 1 2026-12-30 09:01:00\n")
    assert launch.main(command_toy_args(repo, "--resume")) == 0
    assert (record / "failed_logs/attempt-1/output.txt").read_text() == "boom\n"


def test_command_refusal_for_a_missing_output_key_offers_no_empty_value(command_toy, capsys):
    repo, started = command_toy
    (repo / "config.yaml").write_text("input:\n  dir: x\n")
    assert launch.main(command_toy_args(repo)) == 2
    out = capsys.readouterr().out
    assert "empty" not in out and "set it to a folder for this run" in out
    assert "launch.output_dir_key in tools/monitor.yaml" in out and started == []


# Several launch.py at the same moment: real processes, with stand-ins for screen and for the workflow.

FAKE_SCREEN = '''#!PYTHON
"""A stand-in for screen that makes a race happen. The first two answers of -ls to each launch.py hold what was
true when it asked, but are held back until all the racing ones have asked as often: the first for as long as
that takes, the second for a second only, since a lock may keep the others from asking. A session starts its
script, and is listed, only when the launch.py that opened it has asked twice more. With UNLISTED set it
starts, but is never listed."""
import errno
import fcntl
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE, ASKER = Path(os.environ["FAKE_SCREEN"]), str(os.getppid())


def alive(pid):
    try:
        os.kill(pid, 0)
    except (OSError, TypeError):
        return False
    return True


if sys.argv[1] == "-ls":
    for path in HERE.glob("*.session"):
        session = json.loads(path.read_text())
        if session["opener"] == ASKER and session["pid"] is None:
            session["asked"] += 1
            if session["asked"] == 2:
                session["pid"] = subprocess.Popen(["bash", session["script"]], stdin=subprocess.DEVNULL, close_fds=False,
                                                  stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                                                  start_new_session=True).pid
            path.with_suffix(".new").write_text(json.dumps(session))
            path.with_suffix(".new").replace(path)
    sessions = {path.stem: json.loads(path.read_text())["pid"] for path in HERE.glob("*.session")}
    listing = [f"\\t{pid}.{name}\\t(Detached)" for name, pid in sessions.items()
               if alive(pid) and not os.environ["UNLISTED"]]
    asked = len(list(HERE.glob(f"ask*-{ASKER}"))) + 1
    if asked <= 2:
        (HERE / f"ask{asked}-{ASKER}").touch()
        end = time.monotonic() + (60 if asked == 1 else 1)
        while len(list(HERE.glob(f"ask{asked}-*"))) < int(os.environ["RACING"]) and time.monotonic() < end:
            time.sleep(0.01)
    print("\\n".join(listing) or "No Sockets found.")
    sys.exit(1)
_, option, name, _bash, script = sys.argv
assert option == "-dmS"
with open(HERE / "opened", "a") as handle:
    handle.write(name + "\\n")
(HERE / f"{name}.session").write_text(json.dumps({"opener": ASKER, "asked": 0, "script": script, "pid": None}))
'''
FAKE_WORK = '''#!/bin/bash
until [ -e "$FAKE_SCREEN/stop" ] || [ ! -d "$FAKE_SCREEN" ]; do sleep 0.05; done
exit 1
'''
FAKE_PYTHON = '''#!/bin/bash
case "$*" in
  *preflight.py*) exec PYTHON "$@" ;;
  *--version*) echo 9.0.0 ;;
  *) exec work ;;
esac
'''


class Machine:
    """A toy repository with the real tools, and stand-ins for screen and for what the workflow runs."""

    def __init__(self, folder, engine):
        self.repo, self.sessions, self.config_dir = folder / "ToyFlux", folder / "sessions", folder / "cfg"
        self.bin, self.engine = folder / "bin", engine
        for path in (self.repo / "tools", self.sessions, self.config_dir, self.bin):
            path.mkdir(parents=True)
        for name, text in (("screen", FAKE_SCREEN), ("work", FAKE_WORK), ("fakepython", FAKE_PYTHON)):
            (self.bin / name).write_text(text.replace("PYTHON", sys.executable))
            (self.bin / name).chmod(0o755)
        for name in ("launch.py", "status.py", "preflight_lib.py"):
            shutil.copy(TOOLS / name, self.repo / "tools" / name)
        write_preflight(self.repo, 0)
        run = ({"engine": "command", "command": ["work", "{config}"]} if engine == "command"
               else {"snakefile": "Snakefile", "cores_key": None, "sdm": None})
        (self.repo / "tools/monitor.yaml").write_text(yaml.safe_dump({
            "template_version": "0.3.0", "workflow": "toyflux", "outcome_file": "logs/run_outcome.tsv",
            "launch": {"output_dir_key": "out", **run},
            "step_lines": {"started": r"^== (\S+) started$", "finished": r"^== (\S+) finished$",
                           "failed": r"^== (\S+) failed$", "log": "^Its output is in (.+)$"},
            "stages": [{"name": "b", "done_when": "b.txt", "finished_rule": "b"}],
            "stops": [], "failures": [], "benign": []}))
        # with rows to look up, active_runs asks screen: the stand-in holds the racing ones together there
        (self.config_dir / "runs.tsv").write_text("\t".join(launch.REGISTRY_HEADER) + "\n")

    def argv(self, out, *extra):
        config = self.repo / f"{out}.yaml"
        config.write_text(f"out: {out}\n")
        engine = [] if self.engine == "command" else ["--cores", "1", "--python", str(self.bin / "fakepython")]
        return [sys.executable, str(self.repo / "tools/launch.py"), "--config", str(config), "--name", "toy",
                "--json", *engine, *extra]

    def race(self, *argvs, listed=True):
        """Run these launch.py side by side; what each printed, the started ones first."""
        env = dict(os.environ, PATH=f"{self.bin}:{os.environ['PATH']}", BIOFLUX_CONFIG_DIR=str(self.config_dir),
                   HOME=str(self.config_dir), FAKE_SCREEN=str(self.sessions), RACING=str(len(argvs)),
                   UNLISTED="" if listed else "1")
        procs = [subprocess.Popen(argv, cwd=self.repo, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  text=True) for argv in argvs]
        printed = []
        for proc in procs:
            out, err = proc.communicate(timeout=120)
            assert out, err
            printed.append(dict(json.loads(out), code=proc.returncode))
        return sorted(printed, key=lambda data: data["code"])

    def ended_record(self, out):
        """A run record whose first attempt failed."""
        record = self.repo / out / "bioflux/runs/20261230-090000-toy"
        record.mkdir(parents=True)
        (record / "launch.json").write_text(json.dumps({"name": "toy", "host": socket.gethostname()}))
        (record / "config.yaml").write_text(f"out: {out}\n")
        (record / "command.txt").write_text("the first attempt\n")
        (record / "console.log").write_text("### bioflux attempt 1 started x\n")
        (record / "status.txt").write_text("started 2026-12-30 09:00:00\nexit 1 2026-12-30 09:01:00\n")
        return record

    def opened(self):
        path = self.sessions / "opened"
        return path.read_text().splitlines() if path.exists() else []

    def stop(self):
        (self.sessions / "stop").touch()
        pids = [json.loads(path.read_text())["pid"] for path in self.sessions.glob("*.session")]
        end = time.monotonic() + 20
        for pid in filter(None, pids):
            while Path(f"/proc/{pid}").exists() and time.monotonic() < end:
                time.sleep(0.02)


@pytest.fixture(params=["command", "snakemake"])
def machine(tmp_path, request):
    made = Machine(tmp_path, request.param)
    yield made
    made.stop()


def assert_one_started(machine, started, refused):
    assert (started["code"], refused["code"]) == (0, 2), (started["reason"], refused["reason"])
    assert "already active" in refused["reason"] or "another launch.py is starting" in refused["reason"]
    assert machine.opened() == [started["session"]]
    assert len((machine.config_dir / "runs.tsv").read_text().splitlines()) == 2


def test_two_starts_on_one_output_folder_start_one_run(machine):
    started, refused = machine.race(machine.argv("out"), machine.argv("out"))
    assert_one_started(machine, started, refused)
    assert str(only_record(machine.repo / "out")) == started["record"]


def test_two_resumes_start_one_attempt(machine):
    record = machine.ended_record("out")
    started, refused = machine.race(machine.argv("out", "--resume"), machine.argv("out", "--resume"))
    assert_one_started(machine, started, refused)
    assert started["attempt"] == 2 and only_record(machine.repo / "out") == record
    assert len((record / "command.txt").read_text().splitlines()) == 2
    assert json.loads((record / "launch.json").read_text())["screen_session"] == started["session"]


def test_a_start_beside_a_resume_starts_one_run(machine):
    record = machine.ended_record("out")  # a new start of a command beside it gets a warning
    started, refused = machine.race(machine.argv("out", "--resume"), machine.argv("out", "--accept-warnings"))
    assert_one_started(machine, started, refused)
    resumed = started["record"] == str(record)
    assert len(list(record.parent.iterdir())) == (1 if resumed else 2)
    assert len((record / "command.txt").read_text().splitlines()) == (2 if resumed else 1)


@pytest.mark.parametrize("beside", ["a start", "a resume"])
def test_a_run_that_screen_does_not_list_yet_keeps_a_new_start_out(machine, beside):
    extra = []
    if beside == "a resume":
        machine.ended_record("out")
        extra = ["--resume"]
    started, refused = machine.race(machine.argv("out", "--accept-warnings"), machine.argv("out", *extra),
                                    listed=False)
    assert (started["code"], refused["code"]) == (0, 2), (started["reason"], refused["reason"])
    assert "another launch.py has just started a run" in refused["reason"]
    assert "tools/status.py --output-dir" in refused["reason"]
    assert machine.opened() == [started["session"]]


def test_starts_on_other_output_folders_are_not_held_up(machine):
    first, second = machine.race(machine.argv("one"), machine.argv("two"))
    assert (first["code"], second["code"]) == (0, 0), (first["reason"], second["reason"])
    assert first["session"] != second["session"] and len(machine.opened()) == 2
    (third,) = machine.race(machine.argv("three"))
    assert third["code"] == 0, third["reason"]  # while the first two go on


# The lock and the second look, in one process: something happens while launch.py waits for its turn.

def while_waiting(monkeypatch, happen):
    """Let happen() run once, after the plan is made and before the lock is taken."""
    flock, waiting = fcntl.flock, [happen]

    def flock_later(handle, operation):
        if waiting:
            waiting.pop()()
        flock(handle, operation)
    monkeypatch.setattr(launch.fcntl, "flock", flock_later)


def test_a_held_lock_refuses_a_start_but_not_a_dry_run(toy, config_dir, monkeypatch, capsys):
    repo, started = toy
    monkeypatch.setattr(launch, "LOCK_WAIT_SECONDS", 0.3)
    config_dir.mkdir()
    with open(config_dir / "launch.lock", "a") as held:
        fcntl.flock(held, fcntl.LOCK_EX)
        assert launch.main(args(repo, "--json")) == 2
        data = json.loads(capsys.readouterr().out)
        assert data["result"] == "refused" and data["preflight"]["checks"]
        assert data["reason"] == "another launch.py is starting a run; try again in a moment"
        assert started == [] and not (repo / "results").exists() and not (config_dir / "runs.tsv").exists()
        assert launch.main(args(repo, "--dry-run")) == 0
    assert launch.main(args(repo)) == 0 and len(started) == 1
    assert (config_dir / "launch.lock").exists()  # never removed: another launch.py may be waiting for it


def test_a_start_waits_for_a_lock_that_is_let_go(toy, config_dir, monkeypatch):
    repo, started = toy
    config_dir.mkdir()
    held = open(config_dir / "launch.lock", "a")  # noqa: SIM115 (closed while launch.py waits)
    fcntl.flock(held, fcntl.LOCK_EX)
    monkeypatch.setattr(launch.time, "sleep", lambda seconds: held.close())
    assert launch.main(args(repo)) == 0 and len(started) == 1 and held.closed


def test_a_dry_run_makes_no_lock_file(toy, config_dir):
    repo, _started = toy
    assert launch.main(args(repo, "--dry-run")) == 0
    assert not config_dir.exists()


def test_the_lock_is_let_go_after_a_refusal(toy, config_dir, monkeypatch, capsys):
    repo, _started = toy

    def broken(session, script):
        raise subprocess.CalledProcessError(1, "screen", stderr="no screen")
    monkeypatch.setattr(launch, "start_screen", broken)
    assert launch.main(args(repo)) == 2
    with open(config_dir / "launch.lock", "a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)


@pytest.mark.parametrize("trouble", ["no locks on this file system", "a folder has the name", "no folder for it"])
def test_without_a_lock_the_second_look_still_refuses(toy, config_dir, tmp_path, monkeypatch, capsys, trouble):
    repo, started = toy
    if trouble == "no locks on this file system":
        def no_locks(handle, operation):
            raise OSError(errno.ENOLCK, "No locks available")
        monkeypatch.setattr(launch.fcntl, "flock", no_locks)
    elif trouble == "a folder has the name":
        (config_dir / "launch.lock").mkdir(parents=True)
    else:
        monkeypatch.setattr(launch, "append_registry", lambda row: None)
        (tmp_path / "file").write_text("")
        monkeypatch.setenv("BIOFLUX_CONFIG_DIR", str(tmp_path / "file/cfg"))
    assert launch.main(args(repo)) == 0 and len(started) == 1
    row = {"record": "/other", "conda_prefix": "", "launch_dir": "/elsewhere", "output_dir": str(repo / "results"),
           "screen_session": "s"}
    looks = iter([[], [row]])  # it became active after the plan was made
    monkeypatch.setattr(launch, "active_runs", lambda: next(looks))
    capsys.readouterr()
    assert launch.main(args(repo)) == 2 and len(started) == 1
    assert "already active on the output folder" in capsys.readouterr().out


def test_a_resume_is_refused_when_the_record_gained_an_attempt(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = only_record(repo / "results")
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")

    def another_attempt():  # it has ended already, so no active run shows it
        with open(record / "status.txt", "a") as handle:
            handle.write("started 2026-11-16 10:00:00\nexit 1 2026-11-16 10:01:00\n")
    while_waiting(monkeypatch, another_attempt)
    before = (record / "command.txt").read_text()
    capsys.readouterr()
    assert launch.main(args(repo, "--resume")) == 2 and len(started) == 1
    out = capsys.readouterr().out
    assert str(record) in out and "another launch.py" in out and "tools/status.py" in out
    assert (record / "command.txt").read_text() == before


def test_a_resume_is_refused_when_another_one_was_started_but_has_not_begun(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = only_record(repo / "results")
    while_waiting(monkeypatch, lambda: (record / "command.txt").write_text("the first\nthe second\n"))
    assert launch.main(args(repo, "--resume")) == 2 and len(started) == 1


def test_a_resume_is_refused_when_a_newer_run_was_started(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = only_record(repo / "results")
    while_waiting(monkeypatch, lambda: (record.parent / "29991231-000000-new").mkdir())
    assert launch.main(args(repo, "--resume")) == 2 and len(started) == 1
    assert "another launch.py" in capsys.readouterr().out


@pytest.mark.parametrize("happens", ["a new run", "a new attempt", "a resume that has not begun"])
def test_a_new_start_is_refused_when_another_run_was_started(toy, config_dir, monkeypatch, capsys, happens):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = only_record(repo / "results")
    rows = (config_dir / "runs.tsv").read_text()

    def another_launch():
        if happens == "a new run":
            (record.parent / "29991231-000000-new").mkdir()
        elif happens == "a new attempt":
            (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
        else:
            (record / "command.txt").write_text("the first\nthe second\n")
    while_waiting(monkeypatch, another_launch)
    capsys.readouterr()
    assert launch.main(args(repo)) == 2 and len(started) == 1
    out = capsys.readouterr().out
    assert "another launch.py has just started a run" in out and "resume" not in out
    assert (config_dir / "runs.tsv").read_text() == rows


def test_an_attempt_made_during_the_preflight_refuses_a_resume(toy, monkeypatch, capsys):
    repo, started = toy
    assert launch.main(args(repo)) == 0
    record = only_record(repo / "results")
    preflight = launch.run_preflight

    def slow_preflight(*given):
        (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n")
        return preflight(*given)
    monkeypatch.setattr(launch, "run_preflight", slow_preflight)
    assert launch.main(args(repo, "--resume")) == 2 and len(started) == 1
    assert "another launch.py" in capsys.readouterr().out


@pytest.mark.parametrize("locked_at_first", [True, False])
def test_the_second_look_decides_on_the_unlock(toy, monkeypatch, capsys, locked_at_first):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    lock(repo)
    locks = repo / ".snakemake/locks"
    if not locked_at_first:
        locks.rename(repo / "aside")
    there, away = (locks, repo / "aside") if locked_at_first else (repo / "aside", locks)
    while_waiting(monkeypatch, lambda: there.rename(away))
    unlocked = []
    monkeypatch.setattr(launch, "unlock", lambda *a: unlocked.append(a))
    capsys.readouterr()
    assert launch.main(args(repo, "--resume", "--json")) == 0
    assert bool(unlocked) is not locked_at_first
    assert json.loads(capsys.readouterr().out)["unlock"] is not locked_at_first


def test_two_runs_never_share_a_session_name(toy, config_dir, monkeypatch, capsys):
    repo, started = toy  # another output folder got the same record name in the same second
    monkeypatch.setattr(launch, "screen_alive", lambda session, listing=None: re.fullmatch(
        r"bioflux-\d{8}-\d{6}-toy", session) is not None)
    assert launch.main(args(repo, "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    record = only_record(repo / "results")
    assert data["session"] == started[0][0] != f"bioflux-{record.name}"
    assert json.loads((record / "launch.json").read_text())["screen_session"] == data["session"]
    assert registry_row(config_dir)["screen_session"] == data["session"]


def screen_that(tmp_path, monkeypatch, does):
    """A stand-in for screen: does is what it does with a session, and -ls lists nothing."""
    program(tmp_path / "bin/screen", f'#!/bin/bash\n[ "$1" = -ls ] && exit 1\nscript=$4\n{does}\n')
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}:{os.environ['PATH']}")
    (tmp_path / "status.txt").write_text("started 2026-12-30 09:00:00\nexit 1 2026-12-30 09:01:00\n")
    return tmp_path / "run.sh"


def test_start_screen_goes_on_when_the_run_has_begun(tmp_path, monkeypatch):
    script = screen_that(tmp_path, monkeypatch, 'echo "started 2026-12-30 10:00:00" >> "${script%/*}/status.txt"')
    monkeypatch.setattr(launch, "START_WAIT_SECONDS", 60)
    begun = time.monotonic()
    launch.start_screen("s", script)  # a run that ended at once is never listed, but has its started line
    assert time.monotonic() - begun < 30


def test_a_going_session_does_not_keep_the_lock(toy, config_dir, tmp_path, monkeypatch):
    # the loop ends with its folder too: with tmp_path_retention_policy = failed pytest deletes that at once
    repo, _started = toy
    stop = tmp_path / "stop"
    screen_that(tmp_path, monkeypatch, 'echo "started 2026-12-30 10:00:00" >> "${script%/*}/status.txt"\n'
                                       f'(until [ -e "{stop}" ] || [ ! -d "{tmp_path}" ]; do sleep 0.05; done) '
                                       "> /dev/null 2>&1 &")
    monkeypatch.setattr(launch, "start_screen", START_SCREEN)
    try:
        assert launch.main(args(repo)) == 0
        with open(config_dir / "launch.lock", "a") as handle:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    finally:
        stop.touch()


def test_start_screen_does_not_wait_for_ever(tmp_path, monkeypatch):
    script = screen_that(tmp_path, monkeypatch, "true")
    monkeypatch.setattr(launch, "START_WAIT_SECONDS", 0.3)
    begun = time.monotonic()
    launch.start_screen("s", script)  # the first attempt's started line does not count
    assert time.monotonic() - begun >= 0.3


# Folders and files that cannot be used.

no_permissions_for_root = pytest.mark.skipif(os.geteuid() == 0, reason="root may enter and read everything")


@pytest.fixture
def closed():
    """Take every permission from a file or folder, and give them back after the test."""
    paths = []

    def close(path):
        paths.append((path, path.stat().st_mode))
        path.chmod(0)
    yield close
    for path, mode in paths:
        path.chmod(mode)


@pytest.fixture(params=["command", "snakemake"])
def either_toy(request, toy):
    """The toy repository with each engine, and the arguments that start its run."""
    if request.param == "command":
        repo, started = request.getfixturevalue("command_toy")
        return repo, started, command_toy_args
    return (*toy, args)


@no_permissions_for_root
def test_an_unusable_output_folder_is_a_refusal(either_toy, closed, capsys):
    repo, started, arguments = either_toy
    runs = repo / "results/bioflux/runs"
    runs.mkdir(parents=True)
    closed(runs)
    assert launch.main(arguments(repo, "--resume", "--json")) == 2  # not 1, which says that the preflight warns
    data = json.loads(capsys.readouterr().out)
    assert data["result"] == "refused" and data["workflow"] == "toyflux" and started == []
    assert data["reason"].startswith("cannot use the output folder or a file of this run: ")
    assert "Permission denied" in data["reason"] and str(runs) in data["reason"]


def test_an_unusable_folder_after_the_preflight_keeps_its_report(either_toy, monkeypatch, capsys):
    repo, started, arguments = either_toy

    def broken():
        raise OSError(errno.ESTALE, "Stale file handle", "/data/out")
    monkeypatch.setattr(launch, "active_runs", broken)
    assert launch.main(arguments(repo, "--json")) == 2 and started == []
    data = json.loads(capsys.readouterr().out)
    assert "Stale file handle" in data["reason"] and data["preflight"]["checks"][0]["name"] == "disk"


@no_permissions_for_root
def test_a_new_start_leaves_an_unusable_folder_to_the_preflight(either_toy, closed, capsys):
    repo, started, arguments = either_toy
    runs = repo / "results/bioflux/runs"
    runs.mkdir(parents=True)
    closed(runs)
    write_preflight(repo, 2, "FAIL")
    assert launch.main(arguments(repo)) == 2 and started == []
    assert "FAIL  disk: ok" in capsys.readouterr().out


def failed_run(repo, arguments, logs):
    """A started run whose one attempt failed in two steps, with these logs of theirs."""
    assert launch.main(arguments(repo)) == 0
    record = only_record(repo / "results")
    (repo / "logs").mkdir()
    lines = ["### bioflux attempt 1 started x"]
    for number, name in enumerate(logs):
        (repo / "logs" / name).write_text(f"boom {name}\n")
        if arguments is args:
            lines += [f"Error in rule s{number}:", f"    log: logs/{name} (check log file(s) for error details)"]
        else:
            lines += [f"== Step s{number} started", f"== Step s{number} failed (1 sec)", f"Its output is in logs/{name}"]
    (record / "console.log").write_text("\n".join(lines) + "\n")
    (record / "status.txt").write_text("started 2026-12-30 09:00:00\nexit 1 2026-12-30 09:01:00\n")
    return record


@no_permissions_for_root
def test_a_log_that_cannot_be_copied_does_not_stop_a_resume(either_toy, closed, capsys):
    repo, started, arguments = either_toy
    record = failed_run(repo, arguments, ["a.log", "b.log"])
    closed(repo / "logs/a.log")
    capsys.readouterr()
    assert launch.main(arguments(repo, "--resume", "--json")) == 0 and len(started) == 2
    out, err = capsys.readouterr()
    assert json.loads(out)["result"] == "started"
    assert err == (f"launch.py: could not keep {repo.resolve() / 'logs/a.log'}: Permission denied; "
                   "the resumed run may replace it\n")
    assert (record / "failed_logs/attempt-1/b.log").read_text() == "boom b.log\n"


@no_permissions_for_root
def test_logs_in_a_closed_folder_do_not_stop_a_resume(either_toy, closed, capsys):
    repo, started, arguments = either_toy
    failed_run(repo, arguments, ["a.log"])
    closed(repo / "logs")  # not even a look at the log is allowed
    assert launch.main(arguments(repo, "--resume")) == 0 and len(started) == 2


def test_a_resume_without_a_registry_row_keeps_no_failed_logs_yet(either_toy, monkeypatch):
    repo, started, arguments = either_toy
    record = failed_run(repo, arguments, ["a.log"])

    def broken(row):
        raise OSError("disk quota exceeded")
    with monkeypatch.context() as patch:
        patch.setattr(launch, "append_registry", broken)
        assert launch.main(arguments(repo, "--resume")) == 2 and len(started) == 1
    assert not (record / "failed_logs").exists()
    assert launch.main(arguments(repo, "--resume")) == 0 and len(started) == 2
    assert [path.name for path in (record / "failed_logs/attempt-1").iterdir()] == ["a.log"]  # once, not twice


# Every resume leaves the config it was started with, so the newest attempt's settings can be told afterwards.

def configs_tried(repo, arguments, monkeypatch, starts):
    """Start a run and resume it once for each further entry of starts, (its mode, whether screen starts it). Give
    the record and the mode that the newest attempt that began ran with."""
    used = None
    for number, (mode, begins) in enumerate(starts):
        def screen(session, script, begins=begins):
            if not begins:
                raise subprocess.CalledProcessError(1, "screen", stderr="no screen")
            ended_attempt(script.parent)
        monkeypatch.setattr(launch, "start_screen", screen)
        text = (repo / "config.yaml").read_text().splitlines()[:-1 if number else None]
        (repo / "config.yaml").write_text("\n".join([*text, f"mode: {mode}"]) + "\n")
        extra = ["--resume", "--accept-warnings"] if number else []
        assert launch.main(arguments(repo, *extra)) == (0 if begins else 2)
        used = mode if begins else used
    return used


@pytest.mark.parametrize("first", [True, False], ids=["the first start ran", "the first start failed"])
def test_status_finds_the_config_of_the_newest_attempt(either_toy, monkeypatch, first):
    # Each way two resumes can go: with the first config or another one, started or not.
    repo, _started, arguments = either_toy
    monkeypatch.setattr(launch, "run_preflight", lambda *_args: (0, {"checks": []}))
    config, wrong = (repo / "config.yaml").read_text(), []
    ways = [(mode, begins) for mode in ("first", "changed") for begins in (True, False)]
    for number, resumes in enumerate(itertools.product(ways, repeat=2)):
        (repo / "config.yaml").write_text(config.replace("results", f"results-{number}"))
        starts = [("first", first), *resumes]
        used = configs_tried(repo, arguments, monkeypatch, starts)
        record = only_record(repo / f"results-{number}")
        begun = status._attempts_begun(status.read_status(record / "status.txt"), [])
        if used and status._record_config(record, begun)["mode"] != used:
            wrong.append(starts)
    assert wrong == []


def test_every_resume_leaves_its_config(either_toy):
    repo, _started, arguments = either_toy
    assert launch.main(arguments(repo)) == 0  # screen is a stand-in: nothing has run
    record, text = only_record(repo / "results"), (repo / "config.yaml").read_text()
    assert not list(record.glob("config-attempt-*"))
    assert launch.main(arguments(repo, "--resume")) == 0
    assert (record / "config-attempt-1.yaml").read_text() == text  # still the record's first attempt
    ended_attempt(record)
    assert launch.main(arguments(repo, "--resume")) == 0
    assert (record / "config-attempt-2.yaml").read_text() == text


# A resume of a command: only the newest run, with the settings it had, and not one that is finished.

def ended_attempt(record, code=1):
    """What run.sh writes for one more attempt."""
    with open(record / "status.txt", "a") as handle:
        handle.write(f"started 2026-12-30 09:00:00\nexit {code} 2026-12-30 09:01:00\n")


def ended_well(record):
    """Let the record's one attempt have ended with exit 0."""
    (record / "status.txt").unlink()
    ended_attempt(record, code=0)


@pytest.fixture
def command_run(command_toy, capsys):
    """A command run whose one attempt failed; its config holds more than an output folder."""
    repo, started = command_toy
    set_config(repo, SETTINGS)
    assert launch.main(command_toy_args(repo)) == 0
    record = only_record(repo / "results")
    ended_attempt(record)
    capsys.readouterr()
    return repo, started, record


SETTINGS = {"output": {"dir": "results"}, "evaluation": {"tuning_selection": "best", "folds": [1, 2]},
            "execution": {"num_jobs": 4}, "token": "hunter2"}


def set_config(repo, *parts):
    """Write the run config: the given mappings, a later one replacing the sections of an earlier one."""
    (repo / "config.yaml").write_text(yaml.safe_dump({k: v for part in parts for k, v in part.items()}))


def resume_checks(repo, capsys, *extra):
    """The exit code of a resume, and its preflight entries named resume."""
    code = launch.main(command_toy_args(repo, "--resume", "--json", *extra))
    data = json.loads(capsys.readouterr().out)
    return code, [check for check in data["preflight"]["checks"] if check["name"] == "resume"]


def test_command_resume_of_an_older_run_is_refused(command_run, capsys):
    repo, started, _record = command_run
    argv = command_toy_args(repo, "--resume")
    argv[argv.index("--name") + 1] = "older"
    assert launch.main(argv) == 2 and len(started) == 1
    assert capsys.readouterr().out == (
        f"launch.py: the newest run record in {repo.resolve() / 'results'} is run tab, not older, and only the newest "
        "run can be resumed. To go on with older, start it as a new run under a new name, with its own config\n")


def test_command_resume_with_other_settings_needs_a_yes(command_run, capsys):
    repo, started, record = command_run
    set_config(repo, SETTINGS, {"evaluation": {"tuning_selection": "one_se", "folds": [1, 2]},
                                "execution": {"num_jobs": 8}, "token": "hunter3"})
    warning = {
        "name": "resume", "status": "WARN",
        "message": "these settings differ from the ones attempt 1 ran with: evaluation.tuning_selection, "
                   "execution.num_jobs, token. The command may reuse results made with the old ones, which are in "
                   f"{record / 'config.yaml'}",
        "fix": "show the user each difference; settings that change the result belong in a new run with its own "
               "output folder and name. Of a token or password say only that it changed"}
    assert resume_checks(repo, capsys, "--dry-run") == (1, [warning])
    assert launch.main(command_toy_args(repo, "--resume")) == 1 and len(started) == 1
    out = capsys.readouterr().out
    assert warning["message"] in out and warning["fix"] in out and "--accept-warnings" in out
    assert "hunter" not in out and "one_se" not in out  # keys only: a config can hold a token
    assert resume_checks(repo, capsys, "--accept-warnings") == (0, [warning]) and len(started) == 2
    ended_attempt(record)
    assert resume_checks(repo, capsys) == (0, [])  # the same settings as attempt 2
    ended_attempt(record)
    set_config(repo, SETTINGS)  # as in attempt 1, but no longer as in the newest one
    code, (check,) = resume_checks(repo, capsys)
    assert code == 1 and "attempt 3 ran with: evaluation.tuning_selection" in check["message"]
    assert resume_checks(repo, capsys, "--accept-warnings")[0] == 0
    ended_attempt(record)
    assert resume_checks(repo, capsys) == (0, [])


def test_command_resume_is_not_compared_with_an_attempt_that_never_ran(command_run, monkeypatch, capsys):
    repo, started, record = command_run
    set_config(repo, SETTINGS, {"execution": {"num_jobs": 8}})
    start_screen = launch.start_screen

    def broken(session, script):
        raise subprocess.CalledProcessError(1, "screen", stderr="no screen")
    monkeypatch.setattr(launch, "start_screen", broken)
    assert launch.main(command_toy_args(repo, "--resume", "--accept-warnings")) == 2
    monkeypatch.setattr(launch, "start_screen", start_screen)
    assert (record / "config-attempt-2.yaml").exists()
    capsys.readouterr()
    code, (check,) = resume_checks(repo, capsys)
    assert code == 1 and "attempt 1 ran with: execution.num_jobs." in check["message"]
    set_config(repo, SETTINGS)
    assert resume_checks(repo, capsys) == (0, []) and len(started) == 2


def test_command_resume_of_a_start_that_never_ran(command_toy, capsys):
    repo, _started = command_toy
    set_config(repo, SETTINGS)
    assert launch.main(command_toy_args(repo)) == 0  # screen is a stand-in: nothing has run
    record = only_record(repo / "results")
    capsys.readouterr()
    set_config(repo, SETTINGS, {"execution": {"num_jobs": 8}})
    assert resume_checks(repo, capsys) == (0, [])  # there are no results of other settings
    ended_attempt(record)
    assert resume_checks(repo, capsys) == (0, [])  # attempt 1 ran with these, not with the record's config.yaml
    set_config(repo, SETTINGS)
    code, (check,) = resume_checks(repo, capsys)
    assert code == 1 and "attempt 1 ran with: execution.num_jobs." in check["message"]


def test_command_resume_does_not_compare_with_an_older_attempt(command_run, capsys):
    repo, _started, record = command_run
    assert launch.main(command_toy_args(repo, "--resume")) == 0
    ended_attempt(record)
    (record / "config-attempt-2.yaml").unlink()
    capsys.readouterr()
    code, (check,) = resume_checks(repo, capsys)
    assert code == 1 and "cannot be compared with the ones attempt 2 ran with" in check["message"]
    assert str(record / "config-attempt-2.yaml") in check["message"]


def test_command_resume_counts_its_warnings_in_the_summary(command_run, capsys):
    repo, _started, record = command_run
    preflight = repo / "tools/preflight.py"
    preflight.write_text(preflight.read_text().replace("'checks':", "'summary': {'pass': 1, 'warn': 0, 'fail': 0}, 'checks':"))
    ended_well(record)
    assert launch.main(command_toy_args(repo, "--resume", "--json")) == 1
    assert json.loads(capsys.readouterr().out)["preflight"]["summary"] == {"pass": 1, "warn": 1, "fail": 0}


def test_command_resume_ignores_comments_and_order(command_run, capsys):
    repo, _started, _record = command_run
    text = yaml.safe_dump(dict(reversed(SETTINGS.items())), sort_keys=False, default_flow_style=True)
    (repo / "config.yaml").write_text("# a comment\n" + text)
    assert resume_checks(repo, capsys) == (0, [])


@pytest.mark.parametrize("old, new, named", [
    ({"a": True}, {"a": 1}, "a"),
    ({"a": 1}, {"a": "1"}, "a"),
    ({"a": float("nan")}, {"a": float("nan")}, None),
    ({"a": {"b": 1}}, {}, "a"),
    ({}, {"a": {"b": 1}}, "a"),
    ({"a": {"b": 1, "c": 2}}, {"a": {"b": 1}}, "a.c"),
    ({"a": [{"x": 1, "y": 2}]}, {"a": [{"y": 2, "x": 1}]}, None),
    ({"a": [1, True]}, {"a": [1, 1]}, "a"),
    ({"a": {"b": 1}}, {"a": 5}, "a"),
    ({1: {2: "x"}}, {1: {2: "y"}}, "1.2"),
])
def test_changed_keys(old, new, named):
    assert launch.changed_keys(old, new) == ([named] if named else [])


def test_command_resume_names_ten_keys_at_most(command_run, capsys):
    repo, _started, _record = command_run
    set_config(repo, SETTINGS, {f"k{number:02}": 1 for number in range(12)})
    _code, (check,) = resume_checks(repo, capsys, "--dry-run")
    assert "k00, k01, k02, k03, k04, k05, k06, k07, k08, k09 and 2 more. The command" in check["message"]


@pytest.mark.parametrize("copy", ["token: hunter2: x\n", "[a, b]\n", "a: 2026-13-45\n", None])
def test_command_resume_says_when_the_settings_cannot_be_compared(command_run, capsys, copy):
    repo, _started, record = command_run
    (record / "config.yaml").unlink()
    if copy is not None:
        (record / "config.yaml").write_text(copy)
    code, (check,) = resume_checks(repo, capsys)
    assert code == 1 and check["status"] == "WARN" and check["fix"]
    assert "cannot be compared" in check["message"] and str(record / "config.yaml") in check["message"]
    assert "hunter2" not in check["message"]


def test_command_resume_of_a_finished_run_needs_a_yes(command_run, capsys):
    repo, started, record = command_run
    ended_well(record)
    warning = {"name": "resume", "status": "WARN",
               "message": "the newest run ended with exit 0 on 2026-12-30 09:01:00: the command would run again and "
                          "may replace its results",
               "fix": "for a new analysis use a new output folder and name"}
    assert resume_checks(repo, capsys, "--dry-run") == (1, [warning])
    assert resume_checks(repo, capsys) == (1, [warning]) and len(started) == 1
    assert resume_checks(repo, capsys, "--accept-warnings") == (0, [warning]) and len(started) == 2


def folder_checks(repo, capsys, *extra, name="new"):
    """The exit code of a new start under another name, and its warnings about the output folder."""
    argv = command_toy_args(repo, "--json", *extra)
    argv[argv.index("--name") + 1] = name
    code = launch.main(argv)
    data = json.loads(capsys.readouterr().out)
    assert not [check for check in data["preflight"]["checks"] if check["name"] == "resume"]
    return code, [check for check in data["preflight"]["checks"] if check["name"] == "output folder"]


def used_folder(record, settings=""):
    return {"name": "output folder", "status": "WARN",
            "message": f"the output folder already holds run tab (its record: {record}), so the command may go on in "
                       f"its folders, reuse its results and replace its files{settings}",
            "fix": "for a new analysis set output.dir to a new folder; to go on with that run, use --resume with its "
                   "name"}


def test_command_start_in_a_used_output_folder_needs_a_yes(command_run, capsys):
    repo, started, record = command_run
    warning = used_folder(record)
    assert folder_checks(repo, capsys, "--dry-run") == (1, [warning])
    assert folder_checks(repo, capsys) == (1, [warning]) and len(started) == 1
    assert folder_checks(repo, capsys, name="tab") == (1, [warning])  # also under the old name
    assert launch.main(command_toy_args(repo)) == 1
    out = capsys.readouterr().out
    assert warning["message"] in out and warning["fix"] in out and "--accept-warnings" in out
    assert folder_checks(repo, capsys, "--accept-warnings") == (0, [warning]) and len(started) == 2
    assert len(list(record.parent.iterdir())) == 2


def test_command_start_in_a_used_output_folder_names_the_changed_settings(command_run, capsys):
    repo, _started, record = command_run
    set_config(repo, SETTINGS, {"evaluation": {"tuning_selection": "one_se", "folds": [1, 2]}, "token": "hunter3"})
    code, (check,) = folder_checks(repo, capsys, "--dry-run")
    assert code == 1 and check == used_folder(
        record, ". These settings differ from the ones attempt 1 ran with: evaluation.tuning_selection, token; the old "
                f"ones are in {record / 'config.yaml'}")
    (record / "config.yaml").write_text("token: hunter2: x\n")
    code, (check,) = folder_checks(repo, capsys, "--dry-run")
    assert code == 1 and check == used_folder(
        record, ". These settings cannot be compared with the ones attempt 1 ran with: "
                f"{record / 'config.yaml'} cannot be read as a run config")


def test_command_start_beside_a_record_in_which_nothing_ran_needs_a_yes(command_run, capsys):
    repo, _started, record = command_run
    (record / "status.txt").unlink()  # an older record below it can hold results
    set_config(repo, SETTINGS, {"token": "hunter3"})
    assert folder_checks(repo, capsys) == (1, [used_folder(record)])


def test_command_start_in_a_folder_without_a_record_gets_no_warning(command_run, capsys):
    repo, started, _record = command_run
    (repo / "elsewhere").mkdir()
    (repo / "elsewhere/results.tsv").write_text("")
    set_config(repo, SETTINGS, {"output": {"dir": "elsewhere"}})
    assert folder_checks(repo, capsys) == (0, []) and len(started) == 2


def test_command_start_counts_its_warning_and_shows_it_beside_a_lock_or_a_failure(command_run, capsys):
    repo, started, record = command_run
    preflight = repo / "tools/preflight.py"
    preflight.write_text(preflight.read_text().replace("'checks':", "'summary': {'pass': 1, 'warn': 0, 'fail': 0}, 'checks':"))
    folder = held_lock(repo / "results", "a.lock", None)
    assert launch.main(command_toy_args(repo, "--json")) == 1
    data = json.loads(capsys.readouterr().out)
    assert data["preflight"]["summary"] == {"pass": 1, "warn": 1, "fail": 0}
    assert used_folder(record)["message"] in data["reason"] and str(folder) in data["reason"]
    assert folder_checks(repo, capsys, "--accept-warnings") == (2, [used_folder(record)])  # the lock
    folder.rename(repo.parent / "aside.lock")
    write_preflight(repo, 2, "FAIL")
    assert folder_checks(repo, capsys, "--accept-warnings") == (2, [used_folder(record)]) and len(started) == 1


def test_command_resume_shows_its_warnings_beside_a_failure(command_run, capsys):
    repo, started, record = command_run
    ended_well(record)
    write_preflight(repo, 2, "FAIL")
    code, checks = resume_checks(repo, capsys, "--accept-warnings")
    assert code == 2 and len(checks) == 1 and len(started) == 1


def test_snakemake_resume_adds_no_warnings(toy, capsys):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    ended_attempt(only_record(repo / "results"), code=0)
    (repo / "config.yaml").write_text("out: results\nother: 1\n")  # Snakemake decides itself what to run again
    capsys.readouterr()
    assert launch.main(args(repo, "--resume", "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    assert [check["name"] for check in data["preflight"]["checks"]] == ["disk"]
    assert launch.main(args(repo, "--json")) == 0  # nor does a new start in the same output folder
    data = json.loads(capsys.readouterr().out)
    assert [check["name"] for check in data["preflight"]["checks"]] == ["disk"]


# Which program the command engine runs, and how a run that is stopped with Ctrl-C ends.

def set_command(repo, *command):
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["command"] = list(command)
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))


@pytest.mark.parametrize("name", ["no-such-program", "scripts/no-such-program", "scripts/not_executable"])
def test_command_whose_program_is_missing_is_refused(command_toy, capsys, name):
    repo, started = command_toy
    program(repo / "scripts/not_executable").chmod(0o644)
    set_command(repo, name, "{config}")
    assert launch.main(command_toy_args(repo, "--dry-run")) == 2
    assert capsys.readouterr().out == (f"launch.py: launch.command's program {name} is not found on PATH: activate "
                                       "the workflow's environment and start again\n")
    assert launch.main(command_toy_args(repo)) == 2
    assert started == [] and not (repo / "results").exists()


def test_command_plan_names_the_program(command_toy, capsys):
    repo, _started = command_toy
    found = repo.parent / "bin/Rscript"
    assert launch.main(command_toy_args(repo, "--dry-run")) == 0
    lines = capsys.readouterr().out.splitlines()
    at = next(number for number, line in enumerate(lines) if line.startswith("command: "))
    assert lines[at].startswith("command: Rscript ") and lines[at + 1] == f"program: {found}"
    assert launch.main(command_toy_args(repo, "--dry-run", "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["program"] == str(found) and data["command"][0] == "Rscript"  # the command stays as written


def test_command_program_with_a_slash_counts_from_the_launch_folder(command_toy, tmp_path, monkeypatch, capsys):
    repo, _started = command_toy
    program(repo / "scripts/run.sh")
    set_command(repo, "scripts/run.sh", "{config}")
    monkeypatch.chdir(tmp_path)
    assert launch.main(command_toy_args(repo, "--json")) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["program"] == str(repo.resolve() / "scripts/run.sh") and data["command"][0] == "scripts/run.sh"


@pytest.mark.parametrize("prefix, named", [("/envs/tab", "/envs/tab"), ("", "none"), (None, "none")])
def test_command_code_txt_names_the_program_and_the_environment(command_toy, monkeypatch, prefix, named):
    repo, _started = command_toy
    if prefix is None:
        monkeypatch.delenv("CONDA_PREFIX", raising=False)
    else:
        monkeypatch.setenv("CONDA_PREFIX", prefix)
    assert launch.main(command_toy_args(repo)) == 0
    code = (only_record(repo / "results") / "code.txt").read_text().splitlines()
    assert code[-2:] == [f"program: {repo.parent / 'bin/Rscript'}", f"conda environment: {named}"]


def test_snakemake_names_no_program(toy, capsys):
    repo, _started = toy
    assert launch.main(args(repo, "--json")) == 0
    assert json.loads(capsys.readouterr().out)["program"] is None
    code = (only_record(repo / "results") / "code.txt").read_text()
    assert "program:" not in code and "conda environment:" not in code
    assert launch.main(args(repo, "--dry-run")) == 0
    assert "program:" not in capsys.readouterr().out


def test_command_stopped_with_ctrl_c_leaves_its_exit_line(command_toy, tmp_path):
    repo, started = command_toy
    (repo / "work.py").write_text("import pathlib, time\npathlib.Path('ready').touch()\ntime.sleep(60)\n")
    set_command(repo, sys.executable, "work.py", "{config}")
    assert launch.main(command_toy_args(repo)) == 0
    # a program started with SIGINT ignored, as a background job is, would pass that on; a handler is not passed on
    before = signal.signal(signal.SIGINT, signal.default_int_handler)
    try:
        run = subprocess.Popen(["bash", str(started[0][1])], start_new_session=True)
    finally:
        signal.signal(signal.SIGINT, before)
    try:
        end = time.monotonic() + 30
        while not (repo / "ready").exists() and time.monotonic() < end:
            time.sleep(0.02)
        os.killpg(run.pid, signal.SIGINT)  # what Ctrl-C in the screen session does
        assert run.wait(timeout=30) == 130
    finally:
        if run.poll() is None:
            os.killpg(run.pid, signal.SIGKILL)
    last = (only_record(repo / "results") / "status.txt").read_text().splitlines()[-1]
    assert re.fullmatch(r"exit 130 \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}", last)


def test_snakemake_run_script_is_unchanged(toy):
    repo, started = toy
    assert launch.main(args(repo, "--tmpdir", "/data/tmp")) == 0
    record = only_record(repo / "results")
    assert started[0][1].read_text() == f"""#!/usr/bin/env bash
cd {repo.resolve()} || exit 1
export TMPDIR=/data/tmp
printf '\\n### bioflux attempt 1 started %s\\n' "$(date '+%F %T')" >> {record}/console.log
printf '\\nstarted %s\\n' "$(date '+%F %T')" >> {record}/status.txt
{(record / "command.txt").read_text().strip()} >> {record}/console.log 2>&1
code=$?
echo "exit $code $(date '+%F %T')" >> {record}/status.txt
exit $code
"""


def test_a_broken_run_config_is_not_quoted(either_toy, capsys):
    repo, started, arguments = either_toy
    (repo / "config.yaml").write_text('out: results\nhf_token: "hf_SECRET9\n')  # a token can stand there
    assert launch.main(arguments(repo, "--json")) == 2 and started == []
    out = capsys.readouterr().out
    assert "SECRET9" not in out
    assert json.loads(out)["reason"] == (
        f"cannot read the monitor file or the config: {repo / 'config.yaml'}: while scanning a quoted scalar "
        "(line 2, column 11): found unexpected end of stream (line 3, column 1)")


# What the Snakemake engine does with the config's output folder, and with a stale lock.

@pytest.mark.parametrize("text", ['out: ""\n', "out:\n", "other: 1\n", "out: 5\n"])
def test_snakemake_config_without_an_output_folder_is_refused(toy, capsys, text):
    repo, started = toy
    (repo / "config.yaml").write_text(text)
    assert launch.main(args(repo)) == 2
    assert "has no out (the output folder)" in capsys.readouterr().out
    assert started == [] and not (repo / "bioflux").exists()


def test_snakemake_launch_json_keeps_the_output_folder_as_written(toy, config_dir):
    repo, _started = toy
    assert launch.main(args(repo)) == 0
    record = only_record(repo / "results")
    assert json.loads((record / "launch.json").read_text())["output_dir"] == "results"
    assert registry_row(config_dir)["output_dir"] == str(repo.resolve() / "results")


def test_an_unlock_that_fails_stops_the_resume(ended_run, tmp_path, monkeypatch, capsys):
    repo, started, _unlocked = ended_run
    lock(repo)
    monkeypatch.setattr(launch, "unlock", UNLOCK)
    python = program(tmp_path / "bin/python", f"""#!/bin/bash
case "$1" in *preflight.py) exec {sys.executable} "$@" ;; esac
echo "the lock stays" >&2
exit 1
""")
    before = (only_record(repo / "results") / "command.txt").read_text()
    assert launch.main(args(repo, "--resume", "--python", str(python))) == 2 and len(started) == 1
    assert "could not start: the lock stays" in capsys.readouterr().out
    assert (only_record(repo / "results") / "command.txt").read_text() == before


def test_stale_lock_is_unlocked_with_the_workflows_own_snakefile(toy, tmp_path):
    repo, started = toy
    monitor = yaml.safe_load((repo / "tools/monitor.yaml").read_text())
    monitor["launch"]["snakefile"] = "workflow/Snakefile"
    (repo / "tools/monitor.yaml").write_text(yaml.safe_dump(monitor))
    assert launch.main(args(repo)) == 0
    lock(repo)
    python = program(tmp_path / "bin/python", f"""#!/bin/bash
case "$1" in *preflight.py) exec {sys.executable} "$@" ;; esac
echo "$PWD $*" >> {tmp_path}/calls
""")
    assert launch.main(args(repo, "--resume", "--python", str(python))) == 0 and len(started) == 2
    assert (tmp_path / "calls").read_text() == (f"{repo.resolve()} -u -m snakemake --unlock -s workflow/Snakefile "
                                                f"--configfile {repo.resolve()}/config.yaml\n")
