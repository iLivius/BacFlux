# bioflux-agent-template 0.3.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import json
import os
import pwd
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pytest
import status
import yaml

FIXTURES = Path(__file__).parent / "fixtures"

MONITOR = yaml.safe_load(r'''
template_version: "0.3.0"
workflow: toy
outcome_file: logs/run_outcome.tsv
launch: {output_dir_key: out, snakefile: Snakefile, cores_key: null, sdm: conda,
         tmpdir_max_length: null, exclusive_until_rule: null, cleaned_marker: null}
stages:
  - {name: first step, done_when: a.txt, finished_rule: a,
     extract: [{label: lines, file: a.txt, regex: "lines=(\\d+)"}]}
  - {name: second step, done_when: "{sample}/b.txt", finished_rule: b}
stops:
  - {rule: check_error_model, match: "\\[check_error_model\\] STOP:", where: console,
     reason: "DADA2's error model did not converge", way_on: "Accept the model code, then run again"}
failures:
  - {match: "AF_UNIX path too long", where: rule_log, cause: "TMPDIR is too long",
     fix: "Set TMPDIR to at most 75 characters, then resume"}
benign:
  - "^\\[FunFlux\\] telomere_units "
''')

FINISHED = """Building DAG of jobs...
Job stats:
job      count
-----  -------
a            1
all          1
total        2

[Mon Nov 16 09:00:01 2026]
localrule a:
    jobid: 1
[Mon Nov 16 09:00:02 2026]
Finished jobid: 1 (Rule: a)
1 of 2 steps (50%) done
[FunFlux] telomere_units F01: telomere repeat unit AACCCT
[Mon Nov 16 09:00:03 2026]
Finished jobid: 0 (Rule: all)
2 of 2 steps (100%) done
Complete log(s): /scrubbed/.snakemake/log/x.snakemake.log
"""

FAILED = """Building DAG of jobs...
Job stats:
job      count
-----  -------
b            1
total        2

[Mon Nov 16 09:00:05 2026]
Error in rule b:
    message: None
    jobid: 2
    log: out/logs/b.log (check log file(s) for error details)
    shell:
        exit 3
Exiting because a job execution failed. Look above for error messages
"""

STOPPED = """Building DAG of jobs...
[check_error_model] STOP: the DADA2 error model of the R2 reads did not converge
[Mon Nov 16 09:10:00 2026]
Error in rule check_error_model:
    message: None
    jobid: 7
    log: out/logs/check_error_model.log (check log file(s) for error details)
Exiting because a job execution failed. Look above for error messages
"""


def make_record(tmp_path, console, status_lines, alive=False, monkeypatch=None, **info):
    out = tmp_path / "out"
    record = out / "bioflux/runs/20261116-090000-toy"
    record.mkdir(parents=True)
    (record / "console.log").write_text(console)
    (record / "status.txt").write_text(status_lines)
    (record / "launch.json").write_text(json.dumps(
        {"workflow": "toy", "launch_dir": str(tmp_path), "output_dir": str(out),
         "screen_session": "bioflux-toy-20261116-090000", **info}))
    if monkeypatch is not None:
        monkeypatch.setattr(status, "screen_alive", lambda session: alive)
        monkeypatch.setattr(status, "screen_installed", lambda: True)
        monkeypatch.setattr(status, "screen_listing", lambda: "No Sockets found in /run/screen/S-me.\n")
    return record, out


def test_parse_finished():
    s = status.parse_console(FINISHED.splitlines())
    assert (s.total_steps, s.done_steps, s.complete_100, s.errors) == (2, 2, True, [])
    assert [(rule, jobid) for rule, jobid, _ in s.finished] == [("a", 1), ("all", 0)]
    assert s.finished[0][2] == "Mon Nov 16 09:00:02 2026"


def test_parse_failed():
    s = status.parse_console(FAILED.splitlines())
    assert s.exiting_failed and not s.complete_100
    assert s.errors == [status.ErrorBlock("b", 2, ["out/logs/b.log"], None)]


def test_checkpoint_raises_the_total():
    s = status.parse_console(["97 of 99 steps (98%) done", "98 of 102 steps (96%) done"])
    assert (s.done_steps, s.total_steps) == (98, 102)


@pytest.mark.parametrize("line,steps", [("9 of 2000 steps (0.4%) done", (9, 2000)),
                                        ("1995 of 2000 steps (99.8%) done", (1995, 2000))])
def test_steps_with_a_decimal_percentage(line, steps):
    # Snakemake writes decimals where rounding would give 0% or 100%
    s = status.parse_console([line])
    assert ((s.done_steps, s.total_steps), s.complete_100) == (steps, False)


def test_a_100_percent_line_counts_after_a_later_count():
    s = status.parse_console(["3 of 3 steps (100%) done", "1 of 3 steps (33%) done"])
    assert s.complete_100 and (s.done_steps, s.total_steps) == (1, 3)


RETRIED = """Building DAG of jobs...
[Mon Nov 16 09:00:01 2026]
Error in rule a:
    message: None
    jobid: 1
    log: out/logs/a.log (check log file(s) for error details)
Trying to restart job 1.
[Mon Nov 16 09:00:02 2026]
Finished jobid: 1 (Rule: a)
1 of 3 steps (33%) done
"""


def test_a_retried_job_is_no_failure(tmp_path):
    assert status.parse_console(RETRIED.splitlines()).errors == []
    s = status.parse_console((RETRIED + FAILED).splitlines())
    assert [(error.rule, error.jobid) for error in s.errors] == [("b", 2)]
    problem = status.match_problem(MONITOR, s, tmp_path)
    assert (problem["rule"], problem["reason"]) == ("b", "the job failed")


def test_a_job_whose_last_try_fails_too_is_a_failure():
    again = RETRIED.split("[Mon Nov 16 09:00:02 2026]")[0]
    s = status.parse_console((again + again.replace("Trying to restart job 1.\n", "")).splitlines())
    assert [(error.rule, error.jobid) for error in s.errors] == [("a", 1)]


MISSING_OUTPUT = """Building DAG of jobs...
[Mon Nov 16 09:00:01 2026]
localrule a:
    output: out/S1/a.txt
    log: out/logs/a_S1.log
    jobid: 1
    wildcards: s=S1
Waiting at most 5 seconds for missing files:
out/S1/a.txt (missing locally)
MissingOutputException in rule a in file "/x/Snakefile", line 3:
Job 1  completed successfully, but some output files are missing. Missing files after 5 seconds.
out/S1/a.txt (missing locally, parent dir contents: )
[Mon Nov 16 09:00:09 2026]
Finished jobid: 3 (Rule: a)
1 of 4 steps (25%) done
Exiting because a job execution failed. Look above for error messages
"""


def test_a_job_without_its_output_is_named(tmp_path, monkeypatch):
    s = status.parse_console(MISSING_OUTPUT.splitlines())
    assert s.errors == [status.ErrorBlock("a", 1, ["out/logs/a_S1.log"], "output files are missing")]
    record, out = make_record(tmp_path, MISSING_OUTPUT, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n",
                              False, monkeypatch)
    expected = {"kind": "failure", "rule": "a", "logs": [str(tmp_path / "out/logs/a_S1.log")],
                "reason": "the job failed: output files are missing", "next_step": "Read the rule log named above"}
    assert status.summarize(record, None, None, MONITOR)["problem"] == expected
    write_outcome(out, ("2026-11-16T09:00:10", "failure", "a (s=S1)", "out/logs/a_S1.log", "-"))
    assert status.summarize(record, None, None, MONITOR)["problem"] == expected


def test_a_job_without_its_output_that_is_started_again_is_no_failure():
    lines = MISSING_OUTPUT.splitlines()
    lines.insert(-3, "Trying to restart job 1.")
    assert status.parse_console(lines).errors == []


def test_split_attempts():
    marked = ["x", "### bioflux attempt 1 started 2026-11-16 09:00:00", "a",
              "### bioflux attempt 2 started 2026-11-16 10:00:00", "b"]
    assert status.split_attempts(marked) == [["x", marked[1], "a"], [marked[3], "b"]]
    plain = ["Building DAG of jobs...", "a", "Building DAG of jobs...", "b"]
    assert len(status.split_attempts(plain)) == 2


def test_partial_last_line_and_crlf():
    s = status.parse_console("1 of 3 steps (33%) done\r\n2 of 3 steps (67%) done\r\n3 of".splitlines())
    assert (s.done_steps, s.total_steps) == (2, 3)


def test_load_monitor_names_the_missing_key(tmp_path):
    broken = dict(MONITOR, launch={"snakefile": "Snakefile"})
    (tmp_path / "m.yaml").write_text(yaml.safe_dump(broken))
    with pytest.raises(ValueError, match="launch.output_dir_key"):
        status.load_monitor(tmp_path / "m.yaml")
    broken = dict(MONITOR, stops=[{"rule": "x", "match": "y", "where": "console", "reason": "r"}])
    (tmp_path / "m.yaml").write_text(yaml.safe_dump(broken))
    with pytest.raises(ValueError, match=r"stops\[0\].way_on"):
        status.load_monitor(tmp_path / "m.yaml")


def test_stage_states(tmp_path):
    (tmp_path / "a.txt").write_text("lines=42\n")
    states = status.stage_states(MONITOR, tmp_path, status.parse_console(FINISHED.splitlines()))
    assert [(s["name"], s["state"]) for s in states] == [("first step", "done"), ("second step", "pending")]
    assert states[0]["values"] == {"lines": "42"}
    failed = status.stage_states(MONITOR, tmp_path, status.parse_console(FAILED.splitlines()))
    assert failed[1]["state"] == "failed"


def test_deliberate_stop(tmp_path):
    problem = status.match_problem(MONITOR, status.parse_console(STOPPED.splitlines()), tmp_path)
    assert (problem["kind"], problem["rule"]) == ("deliberate_stop", "check_error_model")
    assert problem["next_step"] == "Accept the model code, then run again"


def failed_job(rule, jobid):
    return (f"Error in rule {rule}:\n    message: None\n    jobid: {jobid}\n"
            f"    log: out/logs/{rule}_{jobid}.log (check log file(s) for error details)\n")


SETTLE = "Other jobs failed as well (see the reason): settle those too before the run goes on."


def test_a_deliberate_stop_names_the_other_failed_jobs(tmp_path):
    console = failed_job("b", 6) + STOPPED + failed_job("b", 4)
    problem = status.match_problem(MONITOR, status.parse_console(console.splitlines()), tmp_path)
    assert (problem["kind"], problem["rule"]) == ("deliberate_stop", "check_error_model")
    assert problem["reason"] == (f"DADA2's error model did not converge; 2 more jobs failed: "
                                 f"b (jobid 6, {tmp_path}/out/logs/b_6.log), b (jobid 4, {tmp_path}/out/logs/b_4.log)")
    assert problem["next_step"] == f"Accept the model code, then run again. {SETTLE}"


@pytest.mark.parametrize("jobs,more", [(1, None), (2, "; 1 more job failed: b (jobid 2, "), (6, "; 5 more jobs failed: "),
                                       (8, ", and 2 more")])
def test_a_failure_names_the_other_failed_jobs(tmp_path, jobs, more):
    console = "".join(failed_job("b", n) for n in range(1, jobs + 1))
    problem = status.match_problem(MONITOR, status.parse_console(console.splitlines()), tmp_path)
    assert problem["logs"] == [str(tmp_path / "out/logs/b_1.log")]
    assert problem["reason"].count("(jobid") == min(jobs - 1, 5)
    if more is None:
        assert (problem["reason"], problem["next_step"]) == ("the job failed", "Read the rule log named above")
    else:
        assert more in problem["reason"] and problem["next_step"] == f"Read the rule log named above. {SETTLE}"


def test_known_failure_from_rule_log(tmp_path):
    (tmp_path / "out/logs").mkdir(parents=True)
    (tmp_path / "out/logs/b.log").write_text("OSError: AF_UNIX path too long\n")
    problem = status.match_problem(MONITOR, status.parse_console(FAILED.splitlines()), tmp_path)
    assert problem["kind"] == "known_failure" and "75 characters" in problem["next_step"]


def test_benign_lines_are_not_problems(tmp_path):
    assert status.match_problem(MONITOR, status.parse_console(FINISHED.splitlines()), tmp_path) is None
    # FINISHED has a benign line, and here a known failure's pattern matches that line too
    matching = {"match": "telomere_units", "where": "console", "cause": "c", "fix": "f"}
    monitor = dict(MONITOR, failures=[matching])
    assert status.match_problem(monitor, status.parse_console(FINISHED.splitlines()), tmp_path) is None
    problem = status.match_problem(dict(monitor, benign=[]), status.parse_console(FINISHED.splitlines()), tmp_path)
    assert problem is not None and problem["kind"] == "known_failure"


@pytest.mark.parametrize("console,lines,alive,state", [
    (FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n", False, "finished"),
    (FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:05\n", False, "failed"),
    (STOPPED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:10:00\n", False, "stopped"),
    ("1 of 2 steps (50%) done\n", "started 2026-11-16 09:00:00\n", True, "running"),
    ("1 of 2 steps (50%) done\n", "started 2026-11-16 09:00:00\n", False, "interrupted"),
])
def test_run_state(tmp_path, monkeypatch, console, lines, alive, state):
    record, _ = make_record(tmp_path, console, lines, alive, monkeypatch)
    assert status.summarize(record, None, None, MONITOR)["state"] == state


OUTCOME_HEADER = "finished\toutcome\tfailed_jobs\tjob_logs\tsnakemake_log\n"


def write_outcome(out, *rows):
    """The outcome table, one line per row: (finished, outcome, failed_jobs, job_logs, snakemake_log)."""
    (out / "logs").mkdir(exist_ok=True)
    (out / "logs/run_outcome.tsv").write_text(OUTCOME_HEADER + "".join("\t".join(row) + "\n" for row in rows))


def test_outcome_table_decides(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b (sample=S1)", "/x/b.log", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed" and payload["problem"]["rule"] == "b"
    assert payload["problem"]["logs"] == ["/x/b.log"]
    assert payload["outcome"] == {"finished": "2026-11-16T09:05:00", "outcome": "failure",
                                  "failed_jobs": ["b (sample=S1)"], "job_logs": ["/x/b.log"], "snakemake_log": None}


def test_a_success_row_leaves_no_problem(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:05:00\n", False,
                              monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "success", "-", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("finished", None)


def test_read_outcome_splits_the_cells(tmp_path):
    write_outcome(tmp_path, ("2026-11-16T09:05:00", "success", "-", "-", "-"),
                  ("2026-11-16T10:05:00", "failure", "b (sample=S1);c", "/x/b.log;/x/c.log",
                   "/x/.snakemake/log/2026-11-16T100000.000000.snakemake.log"))
    assert status.read_outcome(tmp_path, MONITOR) == {
        "finished": "2026-11-16T10:05:00", "outcome": "failure", "failed_jobs": ["b (sample=S1)", "c"],
        "job_logs": ["/x/b.log", "/x/c.log"], "snakemake_log": "/x/.snakemake/log/2026-11-16T100000.000000.snakemake.log"}


def test_degraded_mode(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(FINISHED)
    payload = status.summarize(None, tmp_path / "out", tmp_path, MONITOR)
    assert payload["degraded"] and payload["state"] == "finished" and len(payload["cannot_see"]) == 3


def write_logs(launch_dir, *consoles):
    """Snakemake logs in the launch folder, the oldest first, one an hour from 09:00."""
    log_dir = launch_dir / ".snakemake/log"
    log_dir.mkdir(parents=True, exist_ok=True)
    logs = []
    for number, console in enumerate(consoles):
        started = datetime(2026, 11, 16 + (9 + number) // 24, (9 + number) % 24)
        log = log_dir / f"{started:%Y-%m-%dT%H%M%S}.000000.snakemake.log"
        log.write_text(console)
        os.utime(log, (started.timestamp(), started.timestamp()))
        logs.append(log)
    return logs


def writing(folder, console):
    """The console of a run whose first job writes into folder."""
    return (f"Building DAG of jobs...\nlocalrule a:\n    input: reads/x.fq\n    output: {folder}/a.txt, {folder}/a.tsv\n"
            f"    jobid: 1\n{console}")


UNLOCK = "Unlocked working directory.\n"
LEFT_OUT = "newer Snakemake logs of the launch folder, which were left out "


@pytest.fixture
def launch_folder(tmp_path, monkeypatch):
    """A launch folder without a live process, as the current folder, with the output folders outA and outB."""
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    folder = tmp_path / "repo"
    for name in ("outA", "outB"):
        (folder / name).mkdir(parents=True)
    monkeypatch.chdir(folder)
    return folder


@pytest.mark.parametrize("other", ["outB", "old-outA", "x/outA", "outA2", "/elsewhere/outA"])
@pytest.mark.parametrize("as_given", ["relative", "absolute"])
def test_another_output_folders_log_is_left_out(launch_folder, other, as_given):
    logs = write_logs(launch_folder, writing("outA", FAILED), writing(other, FINISHED), UNLOCK)
    out = Path("outA") if as_given == "relative" else launch_folder / "outA"
    payload = status.summarize(None, out, launch_folder, MONITOR)
    assert (payload["state"], payload["problem"]["rule"], payload["console"]) == ("failed", "b", str(logs[0]))
    assert payload["cannot_see"][3:] == [
        LEFT_OUT + "(1 of a run whose jobs write nothing into this output folder, 1 of an unlock)"]


@pytest.mark.parametrize("spelling", ["outA", "./outA", "{launch}/outA", "{launch}/link", "link", "../repo/outA"])
def test_this_output_folders_log_is_read_however_its_path_is_written(launch_folder, spelling):
    (launch_folder / "link").symlink_to(launch_folder / "outA")
    written = spelling.format(launch=launch_folder)
    log, = write_logs(launch_folder, writing(written, FINISHED))
    for out in (Path("outA"), launch_folder / "outA", launch_folder / "link"):
        payload = status.summarize(None, out, launch_folder, MONITOR)
        assert (payload["state"], payload["console"], len(payload["cannot_see"])) == ("finished", str(log), 3)


def test_a_job_that_only_logs_into_the_output_folder_is_this_runs(launch_folder):
    # a download into a shared database folder can be the only job that has started
    download = "Building DAG of jobs...\nrule d:\n    output: /shared/db.tar\n    log: outA/logs/d.log\n    jobid: 2\n"
    log, = write_logs(launch_folder, download)
    assert status.summarize(None, launch_folder / "outA", launch_folder, MONITOR)["console"] == str(log)


def test_a_log_without_outputs_is_read(launch_folder):
    logs = write_logs(launch_folder, writing("outA", FINISHED), "LockException:\nError: Directory cannot be locked.\n")
    payload = status.summarize(None, launch_folder / "outA", launch_folder, MONITOR)
    assert (payload["state"], payload["console"], len(payload["cannot_see"])) == ("unknown", str(logs[1]), 3)


NOTHING = "Building DAG of jobs...\nNothing to be done (all requested files are present and up to date).\n"


@pytest.mark.parametrize("console,state,rule", [(FAILED, "failed", "b"), (FINISHED, "finished", None)])
def test_a_log_with_nothing_to_be_done_does_not_say_whose_it_is(launch_folder, console, state, rule):
    logs = write_logs(launch_folder, writing("outA", console), NOTHING)
    payload = status.summarize(None, launch_folder / "outA", launch_folder, MONITOR)
    assert (payload["state"], payload["console"]) == (state, str(logs[0]))
    assert (payload["problem"] or {}).get("rule") == rule
    assert payload["cannot_see"][3:] == [LEFT_OUT + "(1 that says only that nothing was to be done)"]
    for no_folder_to_compare in (launch_folder, None):
        payload = status.summarize(None, no_folder_to_compare, launch_folder, MONITOR)
        assert (payload["state"], payload["console"]) == ("finished", str(logs[1]))
        assert not any("nothing was to be done" in entry for entry in payload["cannot_see"])


@pytest.mark.parametrize("log", [
    "Building DAG of jobs...\n", "Building DAG of jobs...\nCreating report...\nReport created.\n",
    "Lints for snakefile /x/Snakefile:\n    * Absolute path\n", "Lints for rule a (line 3, /x/Snakefile)\n",
    "Congratulations, your workflow is in a good condition!\n"],
    ids=["summary", "report", "lint", "lint of a rule", "clean lint"])
def test_the_log_of_a_command_that_runs_no_job_is_left_out(launch_folder, log):
    logs = write_logs(launch_folder, writing("outA", FAILED), log)
    out = launch_folder / "outA"
    write_outcome(out, ("2026-11-16T09:00:06", "failure", "b", "/x/b.log", "-"))
    for folder in (out, None):
        payload = status.summarize(None, folder, launch_folder, MONITOR)
        assert (payload["state"], payload["problem"]["rule"], payload["console"]) == ("failed", "b", str(logs[0]))
        assert LEFT_OUT + "(1 of a command that runs no job, as --report, --summary or --lint)" in payload["cannot_see"]


def test_the_log_of_a_run_that_ends_with_a_report_is_read(launch_folder):
    ended = writing("outA", FAILED) + "Building DAG of jobs...\nCreating report...\nReport created.\n"
    logs = write_logs(launch_folder, writing("outA", FINISHED), ended)
    payload = status.summarize(None, launch_folder / "outA", launch_folder, MONITOR)
    assert (payload["state"], payload["console"]) == ("failed", str(logs[1]))


def test_the_outcome_row_decides_when_the_logs_say_only_that_nothing_was_to_be_done(launch_folder):
    write_logs(launch_folder, NOTHING, NOTHING)
    out = launch_folder / "outA"
    payload = status.summarize(None, out, launch_folder, MONITOR)
    assert (payload["state"], payload["console"]) == ("unknown", None)
    assert payload["cannot_see"][3:] == [("a Snakemake log of this run: all in the launch folder were left out "
                                          "(2 that say only that nothing was to be done)")]
    write_outcome(out, ("2026-11-15T09:00:00", "success", "-", "-", "-"))
    assert status.summarize(None, out, launch_folder, MONITOR)["state"] == "finished"


def test_the_outcome_row_decides_when_no_log_is_this_output_folders(launch_folder):
    write_logs(launch_folder, writing("outB", FINISHED), UNLOCK)
    out = launch_folder / "outA"
    assert status.summarize(None, out, launch_folder, MONITOR)["state"] == "unknown"
    write_outcome(out, ("2026-11-15T09:00:00", "failure", "b", "/x/b.log", "-"))
    payload = status.summarize(None, out, launch_folder, MONITOR)
    assert (payload["state"], payload["problem"]["rule"], payload["console"]) == ("failed", "b", None)
    assert payload["steps"]["done"] is None and payload["last_finished"] == []
    assert payload["cannot_see"][3] == (
        "a Snakemake log of this run: all in the launch folder were left out "
        "(1 of a run whose jobs write nothing into this output folder, 1 of an unlock)")
    assert "no Snakemake log of the run was found" in status.render_text(payload)


@pytest.mark.parametrize("newer,found", [(19, True), (20, False)])
def test_no_more_than_the_20_newest_logs_are_looked_at(launch_folder, newer, found):
    write_logs(launch_folder, writing("outA", FINISHED), *[writing("outB", FAILED)] * newer)
    payload = status.summarize(None, launch_folder / "outA", launch_folder, MONITOR)
    assert (payload["state"], payload["console"] is not None) == (("finished", True) if found else ("unknown", False))
    assert ("the 20 newest in the launch folder" in payload["cannot_see"][3]) is not found


@pytest.mark.parametrize("out", ["launch folder", "above it", None])
def test_every_runs_log_counts_without_an_output_folder_of_its_own(launch_folder, out):
    folder = {"launch folder": launch_folder, "above it": launch_folder.parent}.get(out)
    logs = write_logs(launch_folder, writing("outA", FAILED), writing("/elsewhere", FINISHED), UNLOCK)
    payload = status.summarize(None, folder, launch_folder, MONITOR)
    assert (payload["state"], payload["console"]) == ("finished", str(logs[1]))
    assert LEFT_OUT + "(1 of an unlock)" in payload["cannot_see"]


def test_real_bacflux_failure():
    s = status.parse_console((FIXTURES / "bacflux_failed.log").read_text().splitlines())
    assert s.errors[-1].rule == "conjscan_models" and s.errors[-1].jobid == 61
    assert s.errors[-1].logs[0].endswith("logs/mobilome_conjscan_models.log")
    assert (s.done_steps, s.total_steps, s.exiting_failed) == (80, 87, True)


def test_real_metaflux_finish():
    s = status.parse_console((FIXTURES / "metaflux_16S.log").read_text().splitlines())
    assert (s.done_steps, s.total_steps, s.complete_100, s.errors) == (102, 102, True, [])
    assert ("all", 0) in [(rule, jobid) for rule, jobid, _ in s.finished]


def test_real_funflux_four_starts():
    sections = status.split_attempts((FIXTURES / "funflux_hybrid.log").read_text().splitlines())
    assert len(sections) == 2
    assert status.parse_console(sections[0]).errors[0].rule == "funannotate_prediction"
    last = status.parse_console(sections[-1])
    assert (last.errors, last.complete_100, last.total_steps) == ([], True, 10)
    attempts = status.read_status(FIXTURES / "funflux_status.txt")
    assert [a.exit for a in attempts] == [1, 1, 1, 0]


def test_an_attempts_first_exit_line_counts(tmp_path):
    (tmp_path / "status.txt").write_text(
        "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\nexit 0 2026-11-16 09:02:00\n")
    assert status.read_status(tmp_path / "status.txt") == [
        status.Attempt("2026-11-16 09:00:00", 1, "2026-11-16 09:01:00")]


def test_payload_is_small(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, (FIXTURES / "metaflux_16S.log").read_text(),
                            "started 2026-11-14 22:57:57\nexit 0 2026-11-14 23:05:37\n", False, monkeypatch)
    assert len(json.dumps(status.summarize(record, None, None, MONITOR))) < 8000


def test_cli(tmp_path, monkeypatch, capsys):
    record, _ = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                            False, monkeypatch)
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    assert status.main(["--record", str(record), "--monitor", str(tmp_path / "monitor.yaml"), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["steps"] == {"done": 2, "total": 2, "percent": 100}
    status.main(["--record", str(record), "--monitor", str(tmp_path / "monitor.yaml")])
    text = capsys.readouterr().out
    assert "finished" in text and "2 of 2" in text


# Cases the rules above leave open.

def test_outcome_from_an_earlier_run_is_ignored(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 10:00:00\nexit 0 2026-11-16 10:30:00\n",
                              False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["outcome"], payload["problem"]) == ("finished", None, None)


def test_outcome_failure_with_a_deliberate_stop_is_stopped(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, STOPPED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:10:01", "failure", "check_error_model", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]["kind"]) == ("stopped", "deliberate_stop")


def test_the_last_row_of_the_outcome_table_counts(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:05:00\n"
                              "started 2026-11-16 09:30:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b", "/x/b.log", "-"),
                  ("2026-11-16T09:40:00", "success", "-", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("finished", None)
    assert payload["outcome"] is not None and payload["outcome"]["outcome"] == "success"


def test_logs_pair_with_a_failed_job_only_when_it_is_alone(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b (sample=S1);c", "/x/b.log;/x/c.log", "-"))
    problem = status.summarize(record, None, None, MONITOR)["problem"]
    assert problem is not None and (problem["rule"], problem["logs"]) == ("b", [])


@pytest.mark.parametrize("table", [
    "",
    OUTCOME_HEADER,
    "finished\toutcome\n2026-11-16T09:05:00\tfailure\n",
    OUTCOME_HEADER + "2026-11-16T09:05:00\taborted\t-\t-\t-\n",
    OUTCOME_HEADER + "2026-11-16T09:05:00\tfailure\n",
    '{"format": "bioflux-run-outcome/1", "outcome": "error", "ended": "2026-11-16T09:05:00"}\n',
], ids=["empty", "header only", "columns missing", "unknown outcome", "cut-off row", "retired JSON"])
def test_an_unreadable_outcome_table_is_ignored(tmp_path, table):
    (tmp_path / "logs").mkdir()
    (tmp_path / "logs/run_outcome.tsv").write_text(table)
    assert status.read_outcome(tmp_path, MONITOR) is None


TOLD_TO_STOP = """Building DAG of jobs...
[Mon Nov 16 09:00:01 2026]
localrule b:
    jobid: 2
{stop_line}
[Mon Nov 16 09:00:09 2026]
Error in rule b:
    message: None
    jobid: 2
    log: out/logs/b.log (check log file(s) for error details)
"""
STOP_LINES = ["Terminating processes on user request, this might take some time.",
              "Will exit after finishing currently running jobs (scheduler)."]


@pytest.mark.parametrize("stop_line", STOP_LINES, ids=["Ctrl-C", "kill"])
def test_a_run_told_to_stop_is_interrupted_not_failed(tmp_path, monkeypatch, stop_line):
    record, _ = make_record(tmp_path, TOLD_TO_STOP.format(stop_line=stop_line),
                            "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n", False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("interrupted", {
        "kind": "stopped_by_signal", "rule": None, "logs": [],  # rule b was cut short, or it failed: nothing tells
        "reason": "Snakemake was told to stop (Ctrl-C, or a kill signal). These jobs show as failed, cut short by the "
                  f"stop or failed by themselves: b (jobid 2, {tmp_path}/out/logs/b.log)",
        "next_step": "Read the logs of these jobs first: one that failed by itself can fail again. Then ask the user "
                     "whether the stop was intended; to go on, resume the run"})


def test_a_run_told_to_stop_in_which_no_job_failed(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, f"1 of 2 steps (50%) done\n{STOP_LINES[1]}\n",
                            "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n", False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("interrupted", {
        "kind": "stopped_by_signal", "rule": None, "logs": [],
        "reason": "Snakemake was told to stop (Ctrl-C, or a kill signal), so the jobs it cut short show as failed",
        "next_step": "Ask the user whether the stop was intended; to go on, resume the run"})


@pytest.mark.parametrize("stop_line", STOP_LINES, ids=["Ctrl-C", "kill"])
def test_a_job_that_failed_before_the_stop_stays_the_problem(tmp_path, monkeypatch, stop_line):
    # b_2 failed by itself with a known cause and b_3 without one; the stop then cut the last job b short
    console = failed_job("b", 3) + failed_job("b", 2) + TOLD_TO_STOP.format(stop_line=stop_line).replace(
        "jobid: 2", "jobid: 9")
    record, out = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n", False,
                              monkeypatch)
    (out / "logs").mkdir()
    (out / "logs/b_2.log").write_text("OSError: AF_UNIX path too long\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("interrupted", {
        "kind": "known_failure", "rule": "b", "logs": [str(out / "logs/b_2.log")],
        "reason": f"TMPDIR is too long; 1 more job failed: b (jobid 3, {out}/logs/b_3.log); the run was then told to stop. "
                  "These jobs show as failed since, cut short by the stop or failed by themselves: "
                  f"b (jobid 9, {out}/logs/b.log)",
        "next_step": f"Set TMPDIR to at most 75 characters, then resume. {SETTLE.rstrip('.')}. Read the logs of the jobs "
                     "that failed later too."})


def ended_job(rule, jobid, second, how):
    """An error as Snakemake prints it: the exception, which says how the job ended, the time and the job's block."""
    return (f'RuleException:\nCalledProcessError in file "/x/Snakefile", line 7:\nCommand \'tool\' {how}.\n'
            f"[Mon Nov 16 09:00:{second} 2026]\n{failed_job(rule, jobid)}")


JOB_DONE = "[Mon Nov 16 09:00:04 2026]\nFinished jobid: 5 (Rule: d)\n1 of 5 steps (20%) done\n"


@pytest.mark.parametrize("how,second,stop_line,since", [
    ("died with <Signals.SIGINT: 2>", "04", 0, ""), ("returned non-zero exit status 130", "04", 0, ""),
    ("died with <Signals.SIGTERM: 15>", "04", 1, ""), ("returned non-zero exit status 143", "04", 1, ""),
    ("returned non-zero exit status 1", "09", 0, ""), ("returned non-zero exit status 1", "08", 0, ""),
    ("returned non-zero exit status 1", "04", 0, JOB_DONE),
], ids=["by Ctrl-C", "by Ctrl-C, as a shell reports it", "by a kill", "by a kill, as a shell reports it",
        "in the second of the next error", "the second before", "in the second in which another job finished"])
def test_a_job_that_the_stop_ended_is_not_the_problem_though_its_error_stands_above_the_stop_line(
        tmp_path, monkeypatch, how, second, stop_line, since):
    # with several jobs at work, Snakemake can print the error of one before it prints that it was told to stop
    line = f"{STOP_LINES[stop_line]}\n{since}".rstrip()
    console = ended_job("c", 3, second, how) + TOLD_TO_STOP.format(stop_line=line)
    record, out = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n", False,
                              monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]["kind"], payload["problem"]["rule"]) == (
        "interrupted", "stopped_by_signal", None)
    assert payload["problem"]["reason"].endswith(
        "These jobs show as failed, cut short by the stop or failed by themselves: "
        f"c (jobid 3, {out}/logs/c_3.log), b (jobid 2, {out}/logs/b.log)")


def test_the_errors_of_several_jobs_that_ctrl_c_ended_can_be_mixed(tmp_path, monkeypatch):
    # two exceptions, then the two blocks: the first job caught the signal and ended with an exit status of its own
    exception = 'RuleException:\nCalledProcessError in file "/x/Snakefile", line 7:\nCommand \'tool\' {}.\n'
    console = (exception.format("died with <Signals.SIGINT: 2>") + exception.format("returned non-zero exit status 1")
               + "".join(f"[Mon Nov 16 09:00:04 2026]\n{failed_job(rule, jobid)}" for rule, jobid in (("c", 3), ("d", 4)))
               + STOP_LINES[0] + "\n")
    record, _ = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n", False,
                            monkeypatch)
    assert status.summarize(record, None, None, MONITOR)["problem"]["kind"] == "stopped_by_signal"


def test_a_job_that_failed_by_itself_is_told_from_one_that_ctrl_c_ended(tmp_path, monkeypatch):
    # the system ended the first one, for want of memory say: a signal, but not that of Ctrl-C
    failed = "returned non-zero exit status 1"
    console = (ended_job("a", 1, "02", "died with <Signals.SIGTERM: 15>") + ended_job("d", 4, "05", failed)
               + ended_job("c", 3, "09", failed) + TOLD_TO_STOP.format(stop_line=STOP_LINES[0]))
    record, out = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n", False,
                              monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]["rule"]) == ("interrupted", "a")
    assert payload["problem"]["reason"].endswith(
        f"; 1 more job failed: d (jobid 4, {out}/logs/d_4.log); the run was then told to stop. These jobs show as "
        "failed since, cut short by the stop or failed by themselves: "
        f"c (jobid 3, {out}/logs/c_3.log), b (jobid 2, {out}/logs/b.log)")


def test_a_plain_kill_ends_no_job(tmp_path, monkeypatch):
    # Snakemake lets the jobs at work finish: the one that failed before had failed by itself
    console = ended_job("a", 1, "02", "returned non-zero exit status 1") + STOP_LINES[1] + "\n"
    record, _ = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n", False,
                            monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]["rule"]) == ("interrupted", "a")
    assert payload["problem"]["reason"].endswith("; the run was then told to stop")


def test_a_failed_job_that_snakemake_prints_twice_counts_once():
    # Snakemake 9.14 prints the errors once more at the end of a run that failed
    errors = failed_job("a", 1) + "[Mon Nov 16 09:00:05 2026]\n" + failed_job("b", 2)
    summary = status.parse_console((
        errors + "Exiting because a job execution failed. Look below for error messages\n" + errors).splitlines())
    assert [(block.rule, block.jobid) for block in summary.errors] == [("a", 1), ("b", 2)]


def test_a_deliberate_stop_does_not_name_the_jobs_cut_short(tmp_path):
    console = STOPPED + failed_job("b", 3) + TOLD_TO_STOP.format(stop_line=STOP_LINES[0])
    reason = status.match_problem(MONITOR, status.parse_console(console.splitlines()), tmp_path)["reason"]
    assert reason.endswith(f"; 1 more job failed: b (jobid 3, {tmp_path}/out/logs/b_3.log)")


def test_a_failure_row_after_a_stop_is_interrupted(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, TOLD_TO_STOP.format(stop_line=STOP_LINES[0]),
                              "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:00:10", "failure", "b", "out/logs/b.log", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_a_degraded_run_told_to_stop_is_interrupted(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(TOLD_TO_STOP.format(stop_line=STOP_LINES[0]))
    payload = status.summarize(None, tmp_path / "out", tmp_path, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_read_outcome_accepts_stopped(tmp_path):
    write_outcome(tmp_path, ("2026-11-16T09:00:10", "stopped", "b", "out/logs/b.log", "-"))
    row = status.read_outcome(tmp_path, MONITOR)
    assert row is not None and (row["outcome"], row["failed_jobs"]) == ("stopped", ["b"])


def test_a_stopped_row_is_interrupted_without_a_stop_line(tmp_path, monkeypatch):
    # The writer saw Snakemake's stop lines in its own log; the console here kept none of them.
    record, out = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n",
                              False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:00:10", "stopped", "b", "out/logs/b.log", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_a_deliberate_stop_outranks_a_stopped_row(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, STOPPED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:10:01", "stopped", "check_error_model", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("stopped", "deliberate_stop")


def test_text_names_the_outcome_row(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, ("2026-11-16T09:05:00", "failure", "b", "/x/b.log", "-"))
    assert "outcome file: failure, finished 2026-11-16T09:05:00" in status.render_text(
        status.summarize(record, None, None, MONITOR))


@pytest.mark.parametrize("console,state", [
    ("Building DAG of jobs...\nNothing to be done (all requested files are present and up to date).\n", "finished"),
    ("Building DAG of jobs...\nThis was a dry-run (flag -n). The order of jobs does not reflect the order of execution.\n",
     "unknown"),
])
def test_exit_0_without_a_100_percent_line(tmp_path, monkeypatch, console, state):
    record, _ = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:01\n",
                            False, monkeypatch)
    assert status.summarize(record, None, None, MONITOR)["state"] == state


def test_failure_outside_any_job(tmp_path, monkeypatch):
    console = "Building DAG of jobs...\nMissingInputException in rule a in file Snakefile, line 3:\n"
    record, _ = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:01\n",
                            False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed" and payload["problem"]["rule"] is None
    assert payload["problem"]["logs"] == [str(record / "console.log")]


def test_a_console_without_an_error_block_fails_outside_any_job(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, "Building DAG of jobs...\n1 of 2 steps (50%) done\n",
                            "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:05\n", False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("failed", {
        "kind": "failure", "rule": None, "logs": [str(record / "console.log")],
        "reason": "Snakemake ended with an error outside any job",
        "next_step": "Read the end of the log named above"})


def test_exit_143_with_a_failed_rule_is_failed(tmp_path, monkeypatch):
    # Snakemake prints a stop line when it is told to stop. Without one the exit code alone does not say it was
    record, _ = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 143 2026-11-16 09:00:10\n",
                            False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]["reason"]) == ("failed", "the job failed")
    assert "problem: failure in rule b\n  reason: the job failed\n" in status.render_text(payload)


def test_stages_across_attempts(tmp_path, monkeypatch):
    console = ("### bioflux attempt 1 started 2026-11-16 09:00:00\nFinished jobid: 1 (Rule: a)\n"
               "Error in rule b:\n    jobid: 2\n### bioflux attempt 2 started 2026-11-16 10:00:00\n"
               "Building DAG of jobs...\n")
    record, out = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n"
                              "started 2026-11-16 10:00:00\n", True, monkeypatch)
    (out / "a.txt").write_text("lines=7\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert [stage["state"] for stage in payload["stages"]] == ["done", "pending"]
    assert (payload["state"], payload["problem"]) == ("running", None)


def test_cli_folders(tmp_path, monkeypatch, capsys):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                              False, monkeypatch)
    newer = record.parent / "20261116-100000-toy"
    newer.mkdir()
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    monitor = ["--monitor", str(tmp_path / "monitor.yaml"), "--json"]
    assert status.main(["--output-dir", str(out), *monitor]) == 0
    assert json.loads(capsys.readouterr().out)["record"] == str(newer)
    assert status.main(["--record", str(tmp_path / "missing"), *monitor]) == 2
    (tmp_path / "bare").mkdir()
    monkeypatch.chdir(tmp_path)
    assert status.main(["--output-dir", str(tmp_path / "bare"), *monitor]) == 0
    assert json.loads(capsys.readouterr().out)["degraded"] is True


# A stage file from an earlier run in the same output folder.

LATER_RUN = """Building DAG of jobs...
Job stats:
job      count
-----  -------
b            1
all          1
total        2

[Mon Nov 16 10:00:01 2026]
localrule b:
    jobid: 2
"""


def test_stage_file_from_an_earlier_run_in_a_finished_run(tmp_path, monkeypatch):
    console = "Building DAG of jobs...\nFinished jobid: 0 (Rule: all)\n1 of 1 steps (100%) done\n"
    record, out = make_record(tmp_path, console, "started 2026-11-16 10:00:00\nexit 0 2026-11-16 10:00:05\n",
                              False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    first = payload["stages"][0]
    assert payload["state"] == "finished" and first["state"] == "done"
    assert "output from an earlier run" in first["evidence"] and first["values"] == {"lines": "42"}


ENDED = "started 2026-11-16 10:00:00\nexit 1 2026-11-16 10:00:05\n"


def test_stage_whose_rule_is_not_scheduled_is_done(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, LATER_RUN, ENDED, False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed"
    assert [(s["state"], "earlier run" in s["evidence"]) for s in payload["stages"]] == [
        ("done", True), ("pending", False)]


def test_stage_whose_rule_is_scheduled_stays_pending(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, LATER_RUN.replace("b            1", "a            1"), ENDED, False,
                              monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    first = status.summarize(record, None, None, MONITOR)["stages"][0]
    assert first["state"] == "pending" and "rule a has not finished" in first["evidence"]


# While the run may be live, a rule absent from the Job stats table can still
# be scheduled by a checkpoint, so its stage stays pending. In an ended run, the stage also
# stays pending when no row of the table could be read, or there is no table.

@pytest.mark.parametrize("alive,info,state", [(True, {}, "running"), (False, {"host": "other-host"}, "unknown")])
def test_unscheduled_stage_of_a_live_run_stays_pending(tmp_path, monkeypatch, alive, info, state):
    record, out = make_record(tmp_path, LATER_RUN, "started 2026-11-16 10:00:00\n", alive, monkeypatch, **info)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    first = payload["stages"][0]
    assert (payload["state"], first["state"], first["values"]) == (state, "pending", {})
    assert "rule a has not finished" in first["evidence"]


UNREAD_TABLE = """Building DAG of jobs...
Job stats:
job      count    min threads    max threads
-----  -------  -------------  -------------
b            1              1              1
total        1              1              1

"""


@pytest.mark.parametrize("console", ["Building DAG of jobs...\n", UNREAD_TABLE], ids=["no table", "unread table"])
def test_stage_stays_pending_without_a_read_job_stats_table(tmp_path, monkeypatch, console):
    assert status.parse_console(console.splitlines()).scheduled is None
    record, out = make_record(tmp_path, console, ENDED, False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["stages"][0]["state"]) == ("failed", "pending")


# A run started on another host, or no screen here.

RUNNING = "1 of 2 steps (50%) done\n"


def test_a_session_whose_name_only_begins_like_this_one_is_not_it():
    listing = "There is a screen on:\n\t4242.bioflux-toy-run1-a2\t(Detached)\n1 Socket in /run/screen.\n"
    assert status.screen_alive("bioflux-toy-run1-a2", listing)
    assert not status.screen_alive("bioflux-toy-run1", listing)


def test_run_on_another_host_is_unknown(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch,
                            host="other-host")
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "unknown"
    assert "the screen session (the run was started on another host: other-host)" in payload["cannot_see"]


def test_run_on_this_host_reads_screen(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch,
                            host=status.this_host())
    assert status.summarize(record, None, None, MONITOR)["state"] == "interrupted"


def test_another_host_with_an_exit_line_is_read_as_usual(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:05\n",
                            False, monkeypatch, host="other-host")
    assert status.summarize(record, None, None, MONITOR)["state"] == "failed"


def test_a_run_of_another_user_is_unknown(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(status, "user_name", lambda uid: {os.getuid() + 1: "alice"}[uid])
    record, out = make_record(tmp_path, RUNNING, STARTED, False, monkeypatch, host=status.this_host(),
                              uid=os.getuid() + 1)
    (tmp_path / "m.yaml").write_text(yaml.safe_dump(MONITOR))
    assert status.main(["--output-dir", str(out), "--monitor", str(tmp_path / "m.yaml")]) == 0
    text = capsys.readouterr().out
    assert text.startswith("toy run: unknown\n")
    assert "cannot see: the screen session (the run was started by another user: alice)" in text
    (record / "console.log").write_text(FAILED)
    (record / "status.txt").write_text(ENDED)  # with an exit line it is read as usual
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["cannot_see"]) == ("failed", [])


@pytest.mark.parametrize("info,me,expected", [
    ({"host": "other-host", "uid": 5}, 5, ("host", "other-host")),
    ({"host": "other-host", "uid": 6}, 5, ("host", "other-host")),
    ({"uid": 6}, 5, ("user", "user 6")),
    ({"uid": 5}, 5, None),
    ({}, "the owner", None),  # a record of an older launch.py: its file's owner started it
    ({}, 5, ("user", "user of the file")),
    ({"uid": True}, 5, ("user", "user of the file")),
    ({"uid": "5"}, 5, ("user", "user of the file")),
    (None, 5, ("user", "user of the file")),  # the folder's owner, while launch.json is not there yet
    (None, "the owner", None),
])
def test_where_a_record_was_started(tmp_path, monkeypatch, info, me, expected):
    owner = tmp_path.stat().st_uid
    monkeypatch.setattr(status, "user_name", lambda uid: "user of the file" if uid == owner else f"user {uid}")
    monkeypatch.setattr(status.os, "getuid", lambda: owner if me == "the owner" else me)
    if info is not None:
        (tmp_path / "launch.json").write_text(json.dumps(info))
    assert status.started_elsewhere(tmp_path, info or {}) == expected


def test_a_user_without_a_name_is_named_by_number():
    assert status.user_name(os.getuid()) == pwd.getpwuid(os.getuid()).pw_name
    assert status.user_name(2**31 - 7) == f"uid {2**31 - 7}" and status.user_name(10**30) == f"uid {10**30}"


@pytest.mark.parametrize("line,alive", [
    ("\t12.run1\t(12/30/26 09:00:00)\t(Detached)", True),
    ("\t12.run1\t(Attached)", True),
    ("\t12.run1\t(12/30/26 09:00:00)\t(Dead ???)", False),  # killed: it stays listed until screen -wipe
    ("\t12.run1\t(Dead ???)\n\t13.run1\t(Detached)", True),
    ("\t12.run1\t(Detached)\n\t13.other\t(Dead ???)", True),
    ("\t12.run1-a2\t(Detached)", False),  # another attempt's
    ("\t12.my-run1\t(Detached)", False),
])
def test_which_sessions_are_alive(line, alive):
    assert status.screen_alive("run1", f"There are screens on:\n{line}\n2 Sockets in /run/screen/S-me.\n") is alive


# What the real `screen -ls` prints (4.09). It gives exit code 1 in each case, and its errors on stdout.
@pytest.mark.parametrize("does,answered", [
    ("printf 'No Sockets found in /run/screen/S-me.\\n\\n'", True),
    ("printf 'This room is empty (/run/screen/S-me).\\n\\n'", True),
    ("printf 'There is a screen on:\\n\\t12.run1\\t(Detached)\\n1 Socket in /run/screen/S-me.\\n'", True),
    ("printf 'Your inventory:\\n\\t12.run1\\t(Detached)\\n'", True),
    ("true", True),
    ("printf 'Directory /run/screen/S-me must have mode 700.\\n'", False),
    ("printf 'You are not the owner of /run/screen/S-me.\\n'", False),
    ("printf 'Cannot access /run/screen/S-me: No such file or directory\\n'", False),
    ("echo 'Cannot access /run/screen/S-me: Permission denied' >&2", False),
    ("exec sleep 5", False),
])
def test_whether_screen_gave_an_answer(tmp_path, monkeypatch, does, answered):
    stand_in = tmp_path / "screen"
    stand_in.write_text(f"#!/bin/bash\n{does}\nexit 1\n")
    stand_in.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    run = subprocess.run
    monkeypatch.setattr(status.subprocess, "run", lambda *given, **kept: run(
        *given, **{**kept, "timeout": 0.3 if "sleep" in does else kept["timeout"]}))
    assert (status.screen_listing() is not None) is answered


def test_without_screen_the_listing_is_empty(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    assert status.screen_listing() == "" and status.screen_alive("run1") is False


@pytest.mark.parametrize("listing,state,cannot_see", [
    (None, "unknown", ["screen sessions (screen -ls gave no answer; try again)"]),
    ("No Sockets found in /run/screen/S-me.\n", "interrupted", []),
    ("\t12.bioflux-toy-20261116-090000\t(Detached)\n", "running", []),  # the first question got no answer
])
def test_a_session_is_gone_only_when_screen_says_so(tmp_path, monkeypatch, listing, state, cannot_see):
    record, _ = make_record(tmp_path, RUNNING, STARTED, False, monkeypatch)
    monkeypatch.setattr(status, "screen_listing", lambda: listing)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["cannot_see"]) == (state, cannot_see)


def test_without_screen_the_state_is_unknown(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    monkeypatch.setattr(status, "screen_installed", lambda: False)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "unknown"
    assert "screen sessions (screen is not installed here)" in payload["cannot_see"]


@pytest.mark.parametrize("exit_line,state,problem", [("exit 0", "finished", None), ("exit 1", "failed", "failure")])
def test_a_run_that_ends_while_screen_is_asked_is_not_interrupted(tmp_path, monkeypatch, exit_line, state, problem):
    record, _ = make_record(tmp_path, RUNNING, STARTED, False, monkeypatch)
    asked = []

    def ends_now():
        asked.append(1)
        (record / "console.log").write_text(FINISHED if exit_line == "exit 0" else FAILED)
        (record / "status.txt").write_text(f"{STARTED}{exit_line} 2026-12-30 09:00:05\n")
        return "No Sockets found in /run/screen/S-me.\n"
    monkeypatch.setattr(status, "screen_listing", ends_now)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], (payload["problem"] or {}).get("kind"), len(asked)) == (state, problem, 1)
    assert payload["attempts"][0]["ended"] == "2026-12-30 09:00:05"


NOT_STARTED = "2026-12-30 09:00:00 could not start: Command 'screen' returned non-zero exit status 1."


@pytest.mark.parametrize("host", ["this host", "other-host"])
@pytest.mark.parametrize("engine", ["snakemake", "command"])
def test_a_run_that_did_not_start_says_so_with_the_reason(tmp_path, monkeypatch, host, engine):
    record, out = make_record(tmp_path, "", "", False, monkeypatch,
                              host=status.this_host() if host == "this host" else host)
    (record / "console.log").unlink()
    (record / "status.txt").unlink()
    (record / "not_started.txt").write_text(NOT_STARTED + "\n")
    write_outcome(out, ("2026-11-16T09:00:10", "failure", "b", "out/logs/b.log", "-"))  # an earlier run's
    payload = status.summarize(record, None, None, MONITOR if engine == "snakemake" else command_monitor())
    assert (payload["state"], payload["outcome"], payload["cannot_see"]) == ("failed", None, [])
    assert payload["problem"] == {
        "kind": "not_started", "rule": None, "logs": [],
        "reason": f"the run did not start, so nothing was computed: {NOT_STARTED}",
        "next_step": "Settle what the reason names, then start the run again (with --resume it keeps this record). If "
                     "it names only the screen command, run screen -ls on the host of the run, or start again there "
                     "and read what screen prints"}
    assert "problem: not started\n" in status.render_text(payload)


@pytest.mark.parametrize("begun", ["status.txt", "console.log"])
def test_a_note_about_a_failed_start_says_nothing_once_an_attempt_began(tmp_path, monkeypatch, begun):
    record, _ = make_record(tmp_path, "", "", True, monkeypatch)
    (record / "not_started.txt").write_text(NOT_STARTED + "\n")
    (record / begun).write_text(STARTED if begun == "status.txt" else "### bioflux attempt 1 started x\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("running", None)


@pytest.mark.parametrize("left", [None, "", "{bad", "[1]"], ids=["missing", "empty", "broken", "a list"])
def test_a_damaged_launch_json_is_named_and_host_txt_gives_the_host(tmp_path, monkeypatch, left):
    record, _ = make_record(tmp_path, RUNNING, STARTED, True, monkeypatch)
    if left is None:
        (record / "launch.json").unlink()
    else:
        (record / "launch.json").write_text(left)
    named = "launch.json of the run record (missing, empty or damaged: it names the run's screen session)"
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["cannot_see"]) == ("unknown", [named])
    (record / "host.txt").write_text("hostname: node2\ncores: 8\nmemory_gb: 30.0\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["cannot_see"]) == (
        "unknown", [named, "the screen session (the run was started on another host: node2)"])
    with open(record / "host.txt", "a") as handle:  # a resume on a third host
        handle.write("hostname: node3\ncores: 8\nmemory_gb: 30.0\n")
    assert status.recorded_host(record, {}) == "node3"


@pytest.mark.parametrize("alive,state", [(True, "running"), (False, "interrupted")])
def test_record_without_host_reads_screen(tmp_path, monkeypatch, alive, state):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", alive, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["cannot_see"]) == (state, [])


# Elapsed time per attempt.

def test_elapsed_per_attempt(tmp_path, monkeypatch, capsys):
    record, _ = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 10:02:03\n"
                            "started 2026-11-16 11:00:00\n", True, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert [attempt["elapsed"] for attempt in payload["attempts"]] == [3723, None]
    text = status.render_text(payload)
    assert "exit 1 at 2026-11-16 10:02:03, elapsed 1:02:03" in text
    assert "started 2026-11-16 11:00:00, no exit yet\n" in text + "\n"


# The optional launch.input_dir_keys.

def test_load_monitor_input_dir_keys(tmp_path):
    path = tmp_path / "m.yaml"
    for keys, loaded in ((["reads.dir", "long_reads.dir"], ["reads.dir", "long_reads.dir"]), (None, [])):
        launch = dict(MONITOR["launch"], **({} if keys is None else {"input_dir_keys": keys}))
        path.write_text(yaml.safe_dump(dict(MONITOR, launch=launch)))
        assert status.load_monitor(path)["launch"]["input_dir_keys"] == loaded
    for bad in ("reads.dir", ["reads.dir", 3], [""], {"reads": "dir"}):
        path.write_text(yaml.safe_dump(dict(MONITOR, launch=dict(MONITOR["launch"], input_dir_keys=bad))))
        with pytest.raises(ValueError, match=r"m\.yaml: launch\.input_dir_keys"):
            status.load_monitor(path)


# The optional cleanup_scripts list.

def test_load_monitor_reads_cleanup_scripts(tmp_path):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(dict(MONITOR, cleanup_scripts=["clean_a.sh", "clean_b.sh"])))
    assert status.load_monitor(path)["cleanup_scripts"] == ["clean_a.sh", "clean_b.sh"]
    path.write_text(yaml.safe_dump(dict(MONITOR, cleanup_scripts=[])))
    assert status.load_monitor(path)["cleanup_scripts"] == []
    path.write_text(yaml.safe_dump(MONITOR))
    assert status.load_monitor(path)["cleanup_scripts"] is None


@pytest.mark.parametrize("bad", ["clean.sh", [""], [3]])
def test_load_monitor_rejects_bad_cleanup_scripts(tmp_path, bad):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(dict(MONITOR, cleanup_scripts=bad)))
    with pytest.raises(ValueError, match="cleanup_scripts"):
        status.load_monitor(path)


# The optional run_files list.

def test_load_monitor_reads_run_files(tmp_path):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(dict(MONITOR, run_files=["runs/", "primer.fa"])))
    assert status.load_monitor(path)["run_files"] == ["runs/", "primer.fa"]
    path.write_text(yaml.safe_dump(dict(MONITOR, run_files=[])))
    assert status.load_monitor(path)["run_files"] == []
    path.write_text(yaml.safe_dump(MONITOR))
    assert status.load_monitor(path)["run_files"] is None


@pytest.mark.parametrize("bad", [["/abs"], ["../x"], [""]])
def test_load_monitor_rejects_bad_run_files(tmp_path, bad):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(dict(MONITOR, run_files=bad)))
    with pytest.raises(ValueError, match="run_files must list repository paths"):
        status.load_monitor(path)


def test_a_filled_0_1_0_monitor_still_loads():
    loaded = status.load_monitor(Path(__file__).parent / "fixtures" / "monitor_0_1_0.yaml")
    assert loaded["cleanup_scripts"] is None and loaded["run_files"] is None


# A stage's optional `when` condition, checked against the run config.

def _conditional(when=None):
    stage = {"name": "shotgun step", "done_when": "s.txt", "finished_rule": None}
    if when is not None:
        stage["when"] = when
    return dict(MONITOR, stages=[MONITOR["stages"][0], stage])


SHOTGUN = {"key": "mode", "in": ["shotgun"]}


def _summarize_with(tmp_path, monkeypatch, config_text, monitor, attempt_configs=(), starts=1):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n" * starts, False, monkeypatch)
    if config_text is not None:
        (record / "config.yaml").write_text(config_text)
    for n, text in attempt_configs:
        (record / f"config-attempt-{n}.yaml").write_text(text)
    return status.summarize(record, out, tmp_path, monitor)


def _names(payload):
    return [stage["name"] for stage in payload["stages"]]


def test_a_stage_for_another_mode_is_left_out(tmp_path, monkeypatch):
    payload = _summarize_with(tmp_path, monkeypatch, "mode: amplicon\n", _conditional(SHOTGUN))
    assert "shotgun step" not in _names(payload) and "first step" in _names(payload)


def test_a_stage_for_this_mode_is_kept(tmp_path, monkeypatch):
    payload = _summarize_with(tmp_path, monkeypatch, "mode: shotgun\n", _conditional(SHOTGUN))
    assert "shotgun step" in _names(payload)
    assert not [note for note in payload["cannot_see"] if "stage" in note]


def test_without_a_record_conditional_stages_stay_and_cannot_see_says_so(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(FINISHED)
    payload = status.summarize(None, tmp_path / "out", tmp_path, _conditional(SHOTGUN))
    assert "shotgun step" in _names(payload)
    assert "the run config, so monitor.yaml's stage conditions are not checked" in payload["cannot_see"]


def test_a_missing_condition_key_keeps_the_stage(tmp_path, monkeypatch):
    payload = _summarize_with(tmp_path, monkeypatch, "other: 1\n", _conditional(SHOTGUN))
    assert "shotgun step" in _names(payload)
    assert "mode in the run config, so the stages that depend on it are shown" in payload["cannot_see"]


def test_the_last_attempts_config_decides(tmp_path, monkeypatch):
    payload = _summarize_with(tmp_path, monkeypatch, "mode: amplicon\n", _conditional(SHOTGUN),
                              attempt_configs=[(2, "mode: shotgun\n")], starts=2)
    assert "shotgun step" in _names(payload)


# Which config the newest attempt ran with: the copy with its number, else config.yaml. launch.py leaves a
# copy at every resume; up to 0.2.1 it left one only for a config that was not the first one.
CONFIG_COPIES = {
    "a record without copies": (1, {}, "first"),
    "resumed with the first config, no copy": (3, {}, "first"),
    "changed": (2, {2: "changed"}, "changed"),
    "changed, then a start that failed with the first one again": (2, {2: "changed", 3: "first"}, "changed"),
    "changed, then back, no copy of the last": (3, {2: "changed"}, "first"),
    "changed, then back, a copy for each": (3, {2: "changed", 3: "first"}, "first"),
    "a start that failed after a change": (1, {2: "changed"}, "first"),
    "resumed, then a start that failed after a change": (2, {3: "changed"}, "first"),
    "the first start failed, the next one had a changed config": (1, {1: "changed"}, "changed"),
    "ten attempts": (10, {2: "first", 9: "first", 10: "changed"}, "changed"),
    "nothing began": (0, {1: "changed"}, "first"),
}


@pytest.mark.parametrize("engine", ["snakemake", "command"])
@pytest.mark.parametrize("starts,copies,used", CONFIG_COPIES.values(), ids=CONFIG_COPIES)
def test_the_config_of_the_newest_attempt_that_began_decides(tmp_path, monkeypatch, engine, starts, copies, used):
    monitor = dict(command_monitor() if engine == "command" else MONITOR, stages=[
        {"name": name, "done_when": "x.txt", "finished_rule": None, "when": {"key": "mode", "in": [name]}}
        for name in ("first", "changed")])
    payload = _summarize_with(tmp_path, monkeypatch, "mode: first\n", monitor, starts=starts,
                              attempt_configs=[(n, f"mode: {mode}\n") for n, mode in copies.items()])
    assert (_names(payload), len(payload["attempts"])) == ([used], starts)


def test_an_attempt_that_only_the_console_shows_counts(tmp_path, monkeypatch):
    # run.sh writes the attempt's line into the console first, then the start into status.txt
    record, out = make_record(tmp_path, "### bioflux attempt 1 started x\n### bioflux attempt 2 started y\n",
                              "started 2026-11-16 09:00:00\n", False, monkeypatch)
    (record / "config.yaml").write_text("mode: amplicon\n")
    (record / "config-attempt-2.yaml").write_text("mode: shotgun\n")
    assert "shotgun step" in _names(status.summarize(record, out, tmp_path, _conditional(SHOTGUN)))


def test_dotted_keys_numbers_and_booleans_compare_natively():
    monitor = _conditional({"key": "a.paired", "in": [True]})
    kept, notes = status.applicable_stages(monitor, {"a": {"paired": True}})
    assert len(kept) == 2 and notes == []
    kept, _ = status.applicable_stages(monitor, {"a": {"paired": False}})
    assert len(kept) == 1
    assert len(monitor["stages"]) == 2  # the caller's monitor is untouched


@pytest.mark.parametrize("bad", ["shotgun", {"key": "mode"}, {"key": "mode", "in": []}, {"key": "", "in": ["a"]}])
def test_load_monitor_rejects_a_bad_when(tmp_path, bad):
    path = tmp_path / "m.yaml"
    path.write_text(yaml.safe_dump(_conditional(bad)))
    with pytest.raises(ValueError, match=r"stages\[1\]\.when must be \{key: <dotted config key>, in: \[values\]\}"):
        status.load_monitor(path)


def test_newest_record_orders_by_start_then_numeric_suffix(tmp_path):
    runs = tmp_path / "bioflux/runs"
    names = ["20261116-090507-toy-10", "20261116-090507-toy-2", "20261116-090507-toy",
             "20261115-235959-toy-3", "20261116-090506-toy-12"]
    for name in names:
        (runs / name).mkdir(parents=True)
    assert status._newest_record(tmp_path).name == "20261116-090507-toy-10"
    (runs / "20261116-090508-toy").mkdir()
    assert status._newest_record(tmp_path).name == "20261116-090508-toy"
    (runs / "notes.txt").write_text("")
    (runs / "stray").mkdir()
    assert status._newest_record(tmp_path).name == "20261116-090508-toy"
    assert status._newest_record(tmp_path / "missing") is None


# Details that are easy to read wrongly: a stopped row, an offset in a time, a group job's error, an odd file name.

def test_a_stopped_row_overrides_a_known_failure_signature(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:10\n",
                              False, monkeypatch)
    (tmp_path / "out/logs").mkdir(parents=True, exist_ok=True)
    (tmp_path / "out/logs/b.log").write_text("OSError: AF_UNIX path too long\n")  # the rule log, found from the console
    control = status.summarize(record, None, None, MONITOR)  # no outcome row yet: the signature matches
    assert control["problem"] is not None
    assert (control["state"], control["problem"]["kind"]) == ("failed", "known_failure")
    write_outcome(out, ("2026-11-16T09:00:10", "stopped", "b", "-", "-"))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_a_degraded_run_with_a_deliberate_stop_is_stopped(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(STOPPED)
    payload = status.summarize(None, tmp_path / "out", tmp_path, MONITOR)
    assert payload["problem"] is not None
    assert (payload["state"], payload["problem"]["kind"]) == ("stopped", "deliberate_stop")


def test_ended_before_compares_wall_clock_and_drops_the_offset():
    # 09:30 at -08:00 is 17:30 UTC; the comparison reads it as 09:30 local, so it is before 10:00.
    assert status._ended_before({"finished": "2026-11-16T09:30:00-08:00"}, "2026-11-16 10:00:00") is True
    assert status._ended_before({"finished": "2026-11-16T10:30:00-08:00"}, "2026-11-16 10:00:00") is False
    assert status._ended_before({"finished": "2026-11-16T10:00:00"}, "2026-11-16 10:00:00") is False  # the same second


def test_parse_console_reads_an_error_in_group():
    lines = """[Mon Nov 16 09:00:05 2026]
Error in group grp1:
    message: None
    jobs:
        jobid: 4
        jobid: 5
    log: out/logs/g.log (check log file(s) for error details)
Exiting because a job execution failed. Look above for error messages""".splitlines()
    summary = status.parse_console(lines)
    assert summary.exiting_failed
    assert [(e.rule, e.logs) for e in summary.errors] == [("grp1", ["out/logs/g.log"])]


def test_record_config_ignores_non_ascii_digit_attempts(tmp_path):
    (tmp_path / "config.yaml").write_text("a: 1\n")
    (tmp_path / "config-attempt-\u0663.yaml").write_text("a: 3\n")  # Arabic-Indic digit three
    assert status._record_config(tmp_path, 3) == {"a": 1}


# Without a record, a live Snakemake process of yours in the launch folder means running.

def fake_proc(tmp_path, folder, name="fakeproc"):
    """A stand-in for /proc with one Snakemake process of yours, PID 4242, working in folder."""
    proc = tmp_path / name
    (proc / "4242").mkdir(parents=True)
    (proc / "4242/cmdline").write_bytes(b"python\x00-u\x00-m\x00snakemake\x00--cores\x001")
    (proc / "4242/cwd").symlink_to(folder)
    return proc


def _launch_dir(tmp_path, console):
    launch_dir = tmp_path / "repo"
    (launch_dir / ".snakemake/log").mkdir(parents=True)
    if console is not None:
        (launch_dir / ".snakemake/log/2026-11-16T090000.000000.snakemake.log").write_text(console)
    return launch_dir


DEGRADED_STATES = [(None, "unknown"), (FINISHED, "finished"), (FAILED, "failed"), (STOPPED, "stopped")]


@pytest.mark.parametrize("console,state", DEGRADED_STATES, ids=["no log", "finished", "failed", "stopped"])
def test_degraded_mode_without_a_live_process_keeps_its_states(tmp_path, monkeypatch, console, state):
    launch_dir = _launch_dir(tmp_path, console)
    for proc in (tmp_path / "no-proc", fake_proc(tmp_path, tmp_path)):  # no /proc; a process elsewhere
        monkeypatch.setattr(status, "PROC", proc)
        payload = status.summarize(None, None, launch_dir, MONITOR)
        assert (payload["state"], payload["snakemake_pids"]) == (state, [])


def test_a_100_percent_line_beside_a_failed_job_is_not_finished(tmp_path, monkeypatch):
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    payload = status.summarize(None, None, _launch_dir(tmp_path, FINISHED + failed_job("b", 2)), MONITOR)
    assert (payload["state"], payload["problem"]["rule"]) == ("unknown", "b")


@pytest.mark.parametrize("console,state", DEGRADED_STATES, ids=["no log", "finished", "failed", "stopped"])
def test_degraded_mode_with_a_live_process_is_running(tmp_path, monkeypatch, console, state):
    launch_dir = _launch_dir(tmp_path, console)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, launch_dir))
    payload = status.summarize(None, None, launch_dir, MONITOR)
    assert (payload["state"], payload["snakemake_pids"]) == ("running", [4242])
    assert "a run started on another host or by another user (only your own Snakemake processes on this " \
           "machine are seen)" in payload["cannot_see"]


EARLIER = """Building DAG of jobs...
Job stats:
job      count
-----  -------
a            1
b            1
total        2

[Mon Nov 16 09:00:01 2026]
localrule a:
    jobid: 1
[Mon Nov 16 09:00:02 2026]
Finished jobid: 1 (Rule: a)
1 of 2 steps (50%) done
[Mon Nov 16 09:00:05 2026]
Error in rule b:
    message: None
    jobid: 2
    log: out/logs/b.log (check log file(s) for error details)
Exiting because a job execution failed. Look above for error messages
"""


def test_a_live_process_takes_nothing_from_an_earlier_runs_log(tmp_path, monkeypatch):
    # The newest log can be an earlier run's while a process runs (a dry run writes none, and a new run writes its
    # own only once it has started), so running carries no problem, no step counts, no finished jobs and no
    # stage state from it, nor the log's name. Nor does it carry the outcome row, which the run in progress cannot
    # have written: here an earlier run's, written after that log started.
    launch_dir = _launch_dir(tmp_path, EARLIER)
    log = launch_dir / ".snakemake/log/2026-11-16T090000.000000.snakemake.log"
    out = tmp_path / "out"
    out.mkdir()
    (out / "a.txt").write_text("lines=3\n")
    write_outcome(out, ("2026-11-16T09:00:06", "failure", "b", "-", str(log)))
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    ended = status.summarize(None, out, launch_dir, MONITOR)
    assert (ended["state"], ended["problem"]["rule"], ended["steps"]["done"]) == ("failed", "b", 1)
    assert [job["rule"] for job in ended["last_finished"]] == ["a"]
    assert [stage["state"] for stage in ended["stages"]] == ["done", "failed"]
    assert (ended["console"], ended["outcome"]["finished"]) == (str(log), "2026-11-16T09:00:06")
    lines = status.render_text(ended).splitlines()
    assert {"degraded: no run record, so this comes from Snakemake's own log", f"console: {log}",
            "outcome file: failure, finished 2026-11-16T09:00:06"} <= set(lines)
    proc = fake_proc(tmp_path, launch_dir)
    (proc / "4242/cmdline").write_bytes(b"python\x00-m\x00snakemake\x00-n")  # a live dry run
    monkeypatch.setattr(status, "PROC", proc)
    running = status.summarize(None, out, launch_dir, MONITOR)
    assert (running["state"], running["snakemake_pids"], running["problem"]) == ("running", [4242], None)
    assert running["steps"] == {"done": None, "total": None, "percent": None} and running["last_finished"] == []
    assert [(stage["state"], stage["evidence"]) for stage in running["stages"]] == [
        ("done", "a.txt exists"), ("pending", "nothing matches {sample}/b.txt yet")]
    assert (running["console"], running["outcome"]) == (None, None)
    text = status.render_text(running)
    assert "console:" not in text and "outcome file:" not in text and "own log" not in text, text
    assert "degraded: no run record, so the state comes from the live Snakemake process, and no log is read" in text


def test_a_live_process_outranks_the_outcome_row_without_a_record(tmp_path, monkeypatch):
    launch_dir = _launch_dir(tmp_path, None)
    (tmp_path / "out").mkdir()
    write_outcome(tmp_path / "out", ("2026-11-16T09:05:00", "success", "-", "-", "-"))
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    assert status.summarize(None, tmp_path / "out", launch_dir, MONITOR)["state"] == "finished"
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, launch_dir))
    assert status.summarize(None, tmp_path / "out", launch_dir, MONITOR)["state"] == "running"


def test_a_record_is_read_as_before_while_a_process_runs(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                            False, monkeypatch)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, tmp_path))  # launch.json's launch_dir
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["snakemake_pids"]) == ("finished", [])


def test_the_launch_dir_check_reports_a_live_run(tmp_path, monkeypatch, capsys):
    # The configure skill's step 7: python tools/status.py --launch-dir <launch folder> --json
    launch_dir = _launch_dir(tmp_path, FINISHED)
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, launch_dir))
    command = ["--launch-dir", str(launch_dir), "--monitor", str(tmp_path / "monitor.yaml")]
    assert status.main([*command, "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert (payload["state"], payload["snakemake_pids"]) == ("running", [4242])
    assert status.main(command) == 0
    text = capsys.readouterr().out
    assert text.startswith("toy run: running\n") and "live Snakemake process in the launch folder: PID 4242" in text


def test_without_a_config_the_conditional_stages_are_named():
    _, notes = status.applicable_stages(_conditional(SHOTGUN), None)
    assert "shotgun step" in notes[-1] and "first step" not in notes[-1]


# ------------------------------------------------------------ monitor.yaml for the command engine

STEP_PATTERNS = {"started": r"^== Step (\S+) started$", "finished": r"^== Step (\S+) finished \(",
                 "failed": r"^== Step (\S+) failed \(", "log": r"^Its output is in (.+)$"}


def _command_monitor():
    """A valid command-engine monitor file as a dict, its launch and step_lines fresh for a test to change."""
    return dict(MONITOR, step_lines=dict(STEP_PATTERNS),
                launch={"engine": "command", "command": ["Rscript", "run.R", "{config}"], "output_dir_key": "output.dir"})


def _load(tmp_path, data):
    (tmp_path / "m.yaml").write_text(yaml.safe_dump(data))
    return status.load_monitor(tmp_path / "m.yaml")


def test_command_monitor_loads(tmp_path):
    loaded = _load(tmp_path, _command_monitor())
    assert loaded["launch"]["engine"] == "command" and loaded["launch"]["lock_glob"] is None
    assert loaded["step_lines"] == dict(STEP_PATTERNS, level=None, stopped=None)
    data = _command_monitor()  # every optional key, and {config} inside a word
    data["launch"].update(command=["tool", "--config={config}"], lock_glob="*.lock")
    data["step_lines"].update(level=r"level '([^']+)'", stopped="stopped by (Ctrl|kill)")
    loaded = _load(tmp_path, data)
    assert loaded["launch"]["lock_glob"] == "*.lock"
    assert (loaded["step_lines"]["level"], loaded["step_lines"]["stopped"]) == (r"level '([^']+)'",
                                                                                "stopped by (Ctrl|kill)")


@pytest.mark.parametrize("launch", [{}, {"engine": None}, {"engine": "snakemake"}], ids=["absent", "null", "named"])
def test_the_engine_is_snakemake_when_absent(tmp_path, launch):
    data = dict(MONITOR, launch=dict(MONITOR["launch"], **launch))
    assert _load(tmp_path, data)["launch"]["engine"] == "snakemake"


@pytest.mark.parametrize("engine", ["r", "", ["command"]])
def test_an_unknown_engine_is_refused(tmp_path, engine):
    with pytest.raises(ValueError, match="launch.engine must be snakemake or command"):
        _load(tmp_path, dict(MONITOR, launch=dict(MONITOR["launch"], engine=engine)))


def test_a_snakemake_monitor_gets_no_new_refusal(tmp_path):
    # keys that only the command engine reads are not checked in a Snakemake file
    data = dict(MONITOR, launch=dict(MONITOR["launch"], command="x", lock_glob="../x"), step_lines="x")
    assert _load(tmp_path, data)["launch"]["engine"] == "snakemake"


WORDS, ONCE = "must be a list of words", r"must hold \{config\} exactly once"


@pytest.mark.parametrize("command,message", [
    (None, "is missing"),
    ("Rscript run.R {config}", WORDS),
    (["Rscript", "", "{config}"], WORDS),
    (["Rscript", 3, "{config}"], WORDS),
    ([], ONCE),
    (["Rscript", "run.R"], ONCE),
    (["{config}", "{config}"], ONCE),
    (["--a={config}{config}"], ONCE),
], ids=["missing", "text", "empty word", "number", "empty list", "no config", "two words", "twice in a word"])
def test_command_needs_one_config_placeholder(tmp_path, command, message):
    data = _command_monitor()
    data["launch"]["command"] = command
    with pytest.raises(ValueError, match=f"launch.command {message}"):
        _load(tmp_path, data)


@pytest.mark.parametrize("key", ["started", "finished", "failed", "log"])
def test_command_needs_step_lines(tmp_path, key):
    data = _command_monitor()
    del data["step_lines"][key]
    with pytest.raises(ValueError, match=f"step_lines.{key} is missing"):
        _load(tmp_path, data)
    for pattern in ("no group", "(two) (groups)"):
        data["step_lines"][key] = pattern
        with pytest.raises(ValueError, match=f"step_lines.{key} must have exactly 1 capture group"):
            _load(tmp_path, data)


@pytest.mark.parametrize("steps,message", [
    (None, "step_lines is missing"),
    (["started"], "step_lines must be a mapping"),
    (dict(STEP_PATTERNS, level="no group"), "step_lines.level must have exactly 1 capture group"),
    (dict(STEP_PATTERNS, level=""), "step_lines.level must be non-empty text"),
    (dict(STEP_PATTERNS, stopped="("), "step_lines.stopped is not a valid regex"),
    (dict(STEP_PATTERNS, stopped=""), "step_lines.stopped must be non-empty text"),
], ids=["missing", "list", "level groups", "empty level", "bad stopped", "empty stopped"])
def test_command_checks_the_step_lines_mapping(tmp_path, steps, message):
    data = dict(_command_monitor(), step_lines=steps)
    with pytest.raises(ValueError, match=message):
        _load(tmp_path, data)


@pytest.mark.parametrize("lock", ["", "/abs/*.lock", "../*.lock", "a/../*.lock", 3, ["*.lock"]],
                         ids=["empty", "absolute", "parent", "inner parent", "number", "list"])
def test_command_rejects_a_bad_lock_glob(tmp_path, lock):
    data = _command_monitor()
    data["launch"]["lock_glob"] = lock
    with pytest.raises(ValueError, match="launch.lock_glob"):
        _load(tmp_path, data)


# Path.glob takes **x from Python 3.13 on. There the case is left out, so that it does not count as skipped.
@pytest.mark.parametrize("lock", [".", "./"] + (["**x"] if sys.version_info < (3, 13) else []))
def test_command_rejects_a_lock_glob_path_glob_cannot_use(tmp_path, lock):
    data = _command_monitor()
    data["launch"]["lock_glob"] = lock
    with pytest.raises(ValueError, match="launch.lock_glob"):
        _load(tmp_path, data)


@pytest.mark.parametrize("lock", ["*/*.lock", "**/*.lock"])
def test_command_takes_a_deeper_lock_glob(tmp_path, lock):
    data = _command_monitor()
    data["launch"]["lock_glob"] = lock
    assert _load(tmp_path, data)["launch"]["lock_glob"] == lock


@pytest.mark.parametrize("key,value", [("snakefile", "workflow/Snakefile"), ("cores_key", "resources.threads"),
                                       ("sdm", "conda"), ("exclusive_until_rule", "install")])
def test_command_refuses_snakemake_keys(tmp_path, key, value):
    data = _command_monitor()
    data["launch"][key] = value
    with pytest.raises(ValueError, match=f"launch.{key} must be absent with engine command"):
        _load(tmp_path, data)
    data["launch"][key] = None  # null says "none", as in a Snakemake file
    assert _load(tmp_path, data)["launch"][key] is None


def test_command_keeps_the_shared_requirements(tmp_path):
    data = dict(_command_monitor(), stages=[{"name": "tables"}])
    with pytest.raises(ValueError, match=r"stages\[0\].done_when is missing"):
        _load(tmp_path, data)
    data = _command_monitor()
    del data["launch"]["output_dir_key"]
    with pytest.raises(ValueError, match="launch.output_dir_key is missing"):
        _load(tmp_path, data)


# ------------------------------------------------------------ a command run: step lines instead of Snakemake's

COMMAND_STEPS = dict(STEP_PATTERNS, level=r"^Running full pipeline for taxonomic level '([^']+)'",
                     stopped=r"stopped by Ctrl\+C or kill")
PARTS = "*_saved_learners/report_parts/{}/output.rds"
COMMAND_RUN = (FIXTURES / "command_run.txt").read_text()  # two levels; step 13 fails in the second
SPECIES_PARTS = "out/toy_species_saved_learners/report_parts/13_train_models"
STARTED = "started 2026-12-30 09:00:00\n"
EXIT_0 = STARTED + "exit 0 2026-12-30 09:30:00\n"
EXIT_1 = STARTED + "exit 1 2026-12-30 09:30:00\n"
ALL_STAGES = ["05_import_data", "13_train_models", "19_feature_importance"]


def command_monitor(**changed):
    """A command-engine monitor as summarize() reads it: three stages with a step, and a report without one."""
    stages = [{"name": step, "done_when": PARTS.format(step), "finished_rule": step} for step in ALL_STAGES]
    stages.append({"name": "report", "done_when": "tabflux_*.html", "finished_rule": None})
    base = _command_monitor()
    return dict(base, launch=dict(base["launch"], lock_glob="*.lock"), step_lines=dict(COMMAND_STEPS), stages=stages,
                **{"stops": [], "failures": [], "benign": [], **changed})


def step_outputs(out, *steps, report=False):
    """The files a level's run folder holds for these steps (a failed step leaves them too)."""
    for step in steps:
        folder = out / "toy_genus_saved_learners/report_parts" / step
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "output.rds").write_text("x")
    if report:
        (out / "tabflux_toy.html").write_text("x")


def command_run(tmp_path, monkeypatch, console=COMMAND_RUN, status_lines=EXIT_1, alive=False, monitor=None):
    record, out = make_record(tmp_path, console, status_lines, alive, monkeypatch)
    return status.summarize(record, None, None, monitor or command_monitor()), out


def states(payload):
    return {stage["name"]: stage["state"] for stage in payload["stages"]}


def evidence(payload):
    return {stage["name"]: stage["evidence"] for stage in payload["stages"]}


def up_to(line, console=COMMAND_RUN):
    """The console up to and with the last line that equals `line`."""
    lines = console.splitlines()
    last = max(i for i, text in enumerate(lines) if text == line)
    return "\n".join(lines[:last + 1]) + "\n"


GENUS_RUN = up_to("== Step 19_feature_importance finished (33.5 sec)")  # its first level, which finished every step
TRAINING = up_to("== Step 13_train_models finished (12.4 min)").rsplit("\n", 2)[0] + "\n"  # inside step 13, genus
# How TabFlux's wrapper ends the console when its step runner is killed for lack of memory, and after Ctrl-C.
RUNNER_KILLED = """Killed
Error: Child run failed for taxonomic level 'genus': the step runner stopped with status 137.
Status 137 means the step runner was killed from outside, most often by the system for lack of memory (docker stop or \
a job's time limit also do this). The last '== Step ... started' line above names the step.
Execution halted
"""
AFTER_CTRL_C = """
Execution halted
Error: Run stopped by Ctrl+C or kill at 13_train_models (level=genus).
Execution halted
"""
RUNNER_KILLED_FAILURE = {"match": "Status 137 means the step runner was killed from outside", "where": "console",
                         "cause": "the step runner was killed from outside", "fix": "Lower execution.num_jobs"}
LOCK_FIRST = ("A lock folder is there ({}), left by this run or held by another run that is still going (its info.txt "
              "may name the process). Check first that no other run is going in this output folder and that no process of "
              "this run is left (a step can outlive the command that was killed); only then the user removes it. Then: ")


def test_parse_step_lines_reads_a_run():
    s = status.parse_step_lines(COMMAND_RUN.splitlines(), COMMAND_STEPS)
    assert [step for step, _, _ in s.finished] == [
        "05_import_data", "10_prepare_modeling_inputs", "11_feature_selection", "13_train_models", "14_benchmark",
        "19_feature_importance", "05_import_data", "10_prepare_modeling_inputs", "11_feature_selection"]
    assert {(jobid, time) for _, jobid, time in s.finished} == {(None, None)}
    log = f"{SPECIES_PARTS}/output.txt"
    assert s.errors == [status.ErrorBlock("13_train_models", None, [log], "level species")]
    assert not s.told_to_stop and s.current is None and (s.total_steps, s.done_steps) == (None, None)
    assert (s.level, s.level_finished) == (
        "species", {"05_import_data", "10_prepare_modeling_inputs", "11_feature_selection"})


def test_parse_step_lines_without_a_level_line_counts_every_finished_step():
    s = status.parse_step_lines(["== Step a finished (1 sec)", "== Step b finished (1 sec)"], COMMAND_STEPS)
    assert (s.level, s.level_finished) == (None, {"a", "b"})


def test_parse_step_lines_without_the_optional_patterns():
    s = status.parse_step_lines(["\x1b[31m== Step a failed (1 sec)\x1b[0m\r", "Its output is in /x/output.txt\r",
                                 "stopped by Ctrl+C or kill at 09:00"], STEP_PATTERNS)
    assert s.errors == [status.ErrorBlock("a", None, ["/x/output.txt"], None)]
    assert not s.told_to_stop


def test_parse_step_lines_ignores_keys_it_does_not_know():
    patterns = dict(COMMAND_STEPS, note="not a ( regex")  # load_monitor does not check it, so it loads
    s = status.parse_step_lines(["== Step a finished (1 sec)"], patterns)
    assert [step for step, _, _ in s.finished] == ["a"]


@pytest.mark.parametrize("after", ["== Step b started", "Running full pipeline for taxonomic level 'x' (2/2)."])
def test_a_log_line_after_the_next_step_or_level_is_not_the_failed_steps(after):
    s = status.parse_step_lines(["== Step a failed (1 sec)", after, "Its output is in /x/output.txt"], COMMAND_STEPS)
    assert s.errors[0].logs == []


def test_command_exit_0_is_finished(tmp_path, monkeypatch):
    # no "100% done" line, as Snakemake prints one: exit 0 alone is enough
    payload, _ = command_run(tmp_path, monkeypatch, "== Step 05_import_data started\n", EXIT_0)
    assert (payload["state"], payload["problem"], payload["engine"]) == ("finished", None, "command")


def test_command_stopped_line_without_row_is_interrupted(tmp_path, monkeypatch):
    # Ctrl-C before the first level: no outcome row, exit 1
    console = "### bioflux attempt 1 started x\nstopped by Ctrl+C or kill at 2026-12-30 09:00:05\n"
    payload, _ = command_run(tmp_path, monkeypatch, console)
    problem = payload["problem"]
    assert (payload["state"], problem["kind"]) == ("interrupted", "stopped_by_signal")
    assert "Snakemake" not in problem["reason"] and "job" not in problem["reason"]


@pytest.mark.parametrize("code,state", [(130, "interrupted"), (143, "interrupted"), (1, "failed"), (137, "failed")])
def test_command_exit_143_without_row_is_interrupted(tmp_path, monkeypatch, code, state):
    console = "== Step 05_import_data started\n"
    payload, _ = command_run(tmp_path, monkeypatch, console, STARTED + f"exit {code} 2026-12-30 09:30:00\n")
    assert payload["state"] == state
    if state == "interrupted":
        assert payload["problem"]["kind"] == "stopped_by_signal"
    else:  # no failed line and no row: the console only shows that the run ended inside the step
        assert (payload["problem"]["rule"], payload["problem"]["reason"]) == (
            "05_import_data", "the run ended while the step was under way")
        assert payload["problem"]["logs"] == [payload["console"]]


def test_command_run_ended_inside_a_step_names_it_and_its_level(tmp_path, monkeypatch):
    # a kill during training leaves neither a failed line nor an outcome row
    payload, _ = command_run(tmp_path, monkeypatch, up_to("== Step 13_train_models started"),
                             STARTED + "exit 137 2026-12-30 09:30:00\n")
    assert (payload["state"], payload["current"]) == ("failed", None)
    assert ("problem: failure in step 13_train_models\n"
            "  reason: the run ended while the step was under way (level species)\n") in status.render_text(payload)


def test_command_failure_between_steps_is_outside_any_step(tmp_path, monkeypatch):
    payload, _ = command_run(tmp_path, monkeypatch, up_to("== Step 11_feature_selection finished (2.2 min)"))
    assert (payload["state"], payload["problem"]["rule"], payload["problem"]["reason"]) == (
        "failed", None, "the run ended outside any step, by an error or a stop")


def test_command_stopped_before_its_first_step_is_not_called_an_error(tmp_path, monkeypatch):
    # Ctrl-C while the wrapper still checks the config: exit 1, no stopped line, no row
    console = "### bioflux attempt 1 started 2026-12-30 09:00:00\n\nExecution halted\n"
    payload, _ = command_run(tmp_path, monkeypatch, console)
    assert (payload["state"], payload["problem"]["rule"], payload["problem"]["reason"]) == (
        "failed", None, "the run ended outside any step, by an error or a stop")


NO_REPORT = """Error: Child render failed for taxonomic level 'genus'.
Execution halted
"""
NO_REPORT_FAILURE = {"match": "Child render failed for taxonomic level '", "where": "console",
                     "cause": "Quarto could not build the report", "fix": "Fix Quarto's error, then resume"}


def test_command_known_failure_names_the_step_under_way(tmp_path, monkeypatch):
    # the step runner was killed, so it could print no failed line
    monitor = command_monitor(failures=[RUNNER_KILLED_FAILURE])
    payload, _ = command_run(tmp_path, monkeypatch, TRAINING + RUNNER_KILLED, monitor=monitor)
    assert (payload["state"], payload["problem"]) == ("failed", {
        "kind": "known_failure", "rule": "13_train_models", "logs": [],
        "reason": "the step runner was killed from outside (level genus)", "next_step": "Lower execution.num_jobs"})
    assert "problem: known failure in step 13_train_models\n" in status.render_text(payload)


def test_command_known_failure_after_the_last_step_takes_it_from_the_row(tmp_path, monkeypatch):
    # the report comes after step 19 and prints no step line; the row names it
    monitor = command_monitor(failures=[NO_REPORT_FAILURE])
    record, out = make_record(tmp_path, GENUS_RUN + NO_REPORT, EXIT_1, False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:30:00", "failure", "report (level=genus)", "-", "-"))
    problem = status.summarize(record, None, None, monitor)["problem"]
    assert (problem["kind"], problem["rule"], problem["reason"]) == (
        "known_failure", "report", "Quarto could not build the report (level genus)")
    # a row that another run wrote names nothing here
    write_outcome(out, ("2026-12-30T23:30:00", "failure", "13_train_models (level=species)", "-", "-"))
    problem = status.summarize(record, None, None, monitor)["problem"]
    assert (problem["kind"], problem["rule"], problem["reason"]) == (
        "known_failure", None, "Quarto could not build the report")


def test_command_failed_step_outranks_the_row(tmp_path, monkeypatch):
    monitor = command_monitor(failures=[dict(RUNNER_KILLED_FAILURE, match="made-up error")])
    record, out = make_record(tmp_path, COMMAND_RUN, EXIT_1, False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:30:00", "failure", "14_benchmark (level=genus)", "-", "-"))
    problem = status.summarize(record, None, None, monitor)["problem"]
    assert (problem["rule"], problem["reason"]) == (
        "13_train_models", "the step runner was killed from outside (level species)")


def test_command_row_gives_the_level_of_its_step(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, TRAINING + RUNNER_KILLED, EXIT_1, False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:30:00", "failure", "13_train_models (level=genus)", "-", "-"))
    problem = status.summarize(record, None, None, command_monitor())["problem"]
    assert (problem["rule"], problem["reason"], problem["next_step"]) == (
        "13_train_models", "the step failed (level genus)", "Read the console around the error")


def test_command_step_under_way_outranks_a_row_about_another_step(tmp_path, monkeypatch):
    # killed with -9, the run wrote no row; another run in the output folder failed meanwhile
    record, out = make_record(tmp_path, TRAINING, STARTED + "exit 137 2026-12-30 09:30:00\n", False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:10:00", "failure", "05_import_data (level=species)", "/x/output.txt", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["problem"]["rule"], payload["problem"]["reason"]) == (
        "failed", "13_train_models", "the run ended while the step was under way (level genus)")
    assert payload["problem"]["logs"] == [payload["console"]]


@pytest.mark.parametrize("console", [TRAINING, GENUS_RUN], ids=["inside a step", "between two steps"])
def test_command_row_about_another_level_names_no_step(tmp_path, monkeypatch, console):
    # killed with -9 in level genus, the run wrote no row; another run failed in the same step of level species
    record, out = make_record(tmp_path, console, STARTED + "exit 137 2026-12-30 09:30:00\n", False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:10:00", "failure", "13_train_models (level=species)", "/x/output.txt", "-"))
    for failures in ([], [dict(RUNNER_KILLED_FAILURE, match="Step")]):  # an unknown failure, and a known one
        monitor = command_monitor(failures=failures)
        payload = status.summarize(record, None, None, monitor)
        assert payload["state"] == "failed"
        assert payload["problem"]["rule"] == ("13_train_models" if console == TRAINING else None)
        assert "species" not in payload["problem"]["reason"] and "/x/output.txt" not in payload["problem"]["logs"]


@pytest.mark.parametrize("console,job,rule", [
    (TRAINING, "05_import_data (level=genus)", "13_train_models"),
    (TRAINING, "13_train_models (level=species)", "13_train_models"),
    (GENUS_RUN, "13_train_models (level=species)", None),
], ids=["another step", "another level", "another level, between two steps"])
def test_command_row_beside_an_ordinary_error_code_must_name_where_the_console_ends(tmp_path, monkeypatch, console,
                                                                                    job, rule):
    # the exit code fits the row, but another run failed there
    record, out = make_record(tmp_path, console, EXIT_1, False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:10:00", "failure", job, "/x/output.txt", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["problem"]["rule"], payload["problem"]["logs"]) == (
        "failed", rule, [payload["console"]])


def test_command_row_may_spell_its_level_in_other_letters(tmp_path, monkeypatch):
    # TabFlux's console says 'SGB', its row level=sgb
    console = GENUS_RUN.replace("'genus'", "'SGB'") + NO_REPORT
    record, out = make_record(tmp_path, console, EXIT_1, False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:30:00", "failure", "report (level=sgb)", "/x/report.txt", "-"))
    problem = status.summarize(record, None, None, command_monitor())["problem"]
    assert (problem["rule"], problem["reason"], problem["logs"]) == (
        "report", "the step failed (level sgb)", ["/x/report.txt"])


@pytest.mark.parametrize("code", [130, 143])
def test_command_told_to_stop_is_interrupted_beside_a_failure_row(tmp_path, monkeypatch, code):
    record, out = make_record(tmp_path, TRAINING, STARTED + f"exit {code} 2026-12-30 09:30:00\n", False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:10:00", "failure", "13_train_models (level=species)", "/x/output.txt", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["problem"]["kind"], payload["problem"]["logs"]) == (
        "interrupted", "stopped_by_signal", [])


@pytest.mark.parametrize("console,code,job,step,level", [
    (TRAINING + AFTER_CTRL_C, 1, "13_train_models (level=genus)", "13_train_models", " (level genus)"),
    (TRAINING, 130, None, "13_train_models", " (level genus)"),
    (GENUS_RUN, 130, "report (level=genus)", "report", " (level genus)"),
    (COMMAND_RUN, 143, None, "13_train_models", " (level species)"),
    ("== Step 05_import_data started\n", 143, None, "05_import_data", ""),
    ("", 1, "05_import_data", "05_import_data", ""),
    (GENUS_RUN, 130, None, None, ""),
], ids=["in a step, with a row", "in a step", "after the last step", "a failed step", "no level", "an empty console",
        "nothing names a step"])
def test_command_told_to_stop_names_the_step(tmp_path, monkeypatch, console, code, job, step, level):
    record, out = make_record(tmp_path, console, STARTED + f"exit {code} 2026-12-30 09:30:00\n", False, monkeypatch)
    if job:
        write_outcome(out, ("2026-12-30T09:30:00", "stopped", job, "/x/output.txt", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    reason = "the run was told to stop (Ctrl-C, or a kill signal), so a step it cut short may show as failed"
    assert (payload["state"], payload["problem"]) == ("interrupted", {
        "kind": "stopped_by_signal", "rule": step, "logs": [],
        "reason": reason + (f"; it was in step {step}{level}" if step else ""),
        "next_step": "Ask the user whether the stop was intended; to go on, resume the run"})
    assert f"problem: stopped by signal{f' in step {step}' if step else ''}\n" in status.render_text(payload)


def test_a_snakemake_known_failure_without_an_error_block_names_no_rule(tmp_path, monkeypatch):
    monitor = dict(MONITOR, failures=[{"match": "LockException", "where": "console", "cause": "locked", "fix": "x"}])
    record, out = make_record(tmp_path, "LockException:\n", ENDED, False, monkeypatch)
    write_outcome(out, ("2026-11-16T10:00:05", "failure", "b (level=genus)", "-", "-"))
    problem = status.summarize(record, None, None, monitor)["problem"]
    assert (problem["kind"], problem["rule"], problem["reason"]) == ("known_failure", None, "locked")


def test_command_failed_step_names_level_and_log(tmp_path, monkeypatch):
    payload, _ = command_run(tmp_path, monkeypatch)
    assert payload["state"] == "failed"
    assert payload["problem"] == {
        "kind": "failure", "rule": "13_train_models",
        "logs": [str(tmp_path / SPECIES_PARTS / "output.txt")],  # relative to the launch folder
        "reason": "the step failed (level species)", "next_step": "Read the step's output file named above"}


def test_command_second_level_failure_is_failed(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, COMMAND_RUN, EXIT_1, False, monkeypatch)
    step_outputs(out, *ALL_STAGES, report=True)
    write_outcome(out, ("2026-12-30T09:30:00", "failure", "13_train_models", "-", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["problem"]["reason"]) == ("failed", "the step failed (level species)")
    # both levels finished step 5; the genus level finished steps 13 and 19, the species level failed step 13
    assert states(payload) == {"05_import_data": "done", "13_train_models": "failed",
                               "19_feature_importance": "pending", "report": "done"}
    assert evidence(payload)["19_feature_importance"] == (
        "toy_genus_saved_learners/report_parts/19_feature_importance/output.rds exists; "
        "step 19_feature_importance not finished for level species")
    assert evidence(payload)["13_train_models"] == "step 13_train_models failed (level species)"


GENUS = "Running full pipeline for taxonomic level 'genus' (1/2).\n"
SPECIES = "Running full pipeline for taxonomic level 'species' (2/2).\n"
SECOND_ATTEMPT = "### bioflux attempt 2 started 2026-12-30 10:00:00\nWrapper config: config_toy.yaml\n"


@pytest.mark.parametrize("alive,info,state", [(True, {}, "running"), (False, {}, "interrupted"),
                                              (False, {"host": "other-host"}, "unknown")])
def test_command_stages_begin_again_with_each_level(tmp_path, monkeypatch, alive, info, state):
    record, out = make_record(tmp_path, GENUS_RUN + SPECIES, STARTED, alive, monkeypatch, **info)
    step_outputs(out, *ALL_STAGES)
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], states(payload)) == (state, dict.fromkeys([*ALL_STAGES, "report"], "pending"))
    for step in ALL_STAGES:
        assert evidence(payload)[step].endswith(f" exists; step {step} not finished for level species")


@pytest.mark.parametrize("resumed,done,level", [
    ("", ["05_import_data"], "species"),  # the wrapper is still in its own checks
    (GENUS + "== Step 01_project_setup started\n", [], "genus"),
    (GENUS + "== Step 05_import_data started\n== Step 05_import_data finished (3.9 s)\n"
     "== Step 13_train_models started\n== Step 13_train_models finished (8.0 s)\n",
     ["05_import_data", "13_train_models"], "genus"),
], ids=["before its first level", "at its first level", "inside its first level"])
def test_command_resumed_run_shows_the_stages_of_the_last_level_line(tmp_path, monkeypatch, resumed, done, level):
    record, out = make_record(tmp_path, COMMAND_RUN + SECOND_ATTEMPT + resumed,
                              EXIT_1 + "started 2026-12-30 10:00:00\n", True, monkeypatch)
    step_outputs(out, *ALL_STAGES)
    payload = status.summarize(record, None, None, command_monitor())
    assert payload["state"] == "running"
    assert [step for step in ALL_STAGES if states(payload)[step] == "done"] == done
    assert evidence(payload)["19_feature_importance"].endswith(f"not finished for level {level}")


def level_monitor():
    """A monitor whose report, as TabFlux's, waits for step 19 and has the level in its file name."""
    monitor = command_monitor()
    monitor["stages"][-1].update(done_when="tabflux_{version}_{level}.html", finished_rule="19_feature_importance")
    return monitor


SPECIES_RUN = GENUS_RUN + GENUS_RUN.split("\n", 1)[1].replace("'genus' (1/2)", "'species' (2/2)")


@pytest.mark.parametrize("alive,end,state", [(True, "", "running"), (False, "", "interrupted"),
                                             (False, "exit 1 2026-12-30 09:30:00\n", "failed")])
def test_command_report_of_an_earlier_level_does_not_make_the_stage_done(tmp_path, monkeypatch, alive, end, state):
    record, out = make_record(tmp_path, SPECIES_RUN, STARTED + end, alive, monkeypatch)
    step_outputs(out, *ALL_STAGES)
    (out / "tabflux_1_genus.html").write_text("x")
    payload = status.summarize(record, None, None, level_monitor())
    assert (payload["state"], states(payload)["19_feature_importance"], states(payload)["report"]) == (
        state, "done", "pending")
    assert evidence(payload)["report"] == "nothing matches tabflux_{version}_species.html yet"
    (out / "tabflux_1_species.html").write_text("x")
    payload = status.summarize(record, None, None, level_monitor())
    assert states(payload)["report"] == "done"
    assert evidence(payload)["report"].startswith("tabflux_1_species.html exists; ")


def test_command_level_in_a_file_name_may_be_in_other_letters(tmp_path, monkeypatch):
    console = GENUS_RUN.replace("'genus'", "'SGB'")
    record, out = make_record(tmp_path, console, STARTED, True, monkeypatch)
    (out / "tabflux_1_sgb.html").write_text("x")
    assert states(status.summarize(record, None, None, level_monitor()))["report"] == "done"


def test_command_report_waits_for_its_step_whichever_level_it_is_of(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, GENUS_RUN + SPECIES, STARTED, True, monkeypatch)
    (out / "tabflux_1_genus.html").write_text("x")
    payload = status.summarize(record, None, None, level_monitor())
    assert (states(payload)["report"], evidence(payload)["report"]) == (
        "pending", "tabflux_1_genus.html exists; step 19_feature_importance not finished for level species")


def test_command_level_in_a_file_name_is_any_level_in_a_finished_run_or_without_a_level_line(tmp_path, monkeypatch):
    for name, console, end in (("finished", SPECIES_RUN, EXIT_0),
                               ("no level", GENUS_RUN.replace("Running full pipeline", "Running"), EXIT_1)):
        record, out = make_record(tmp_path / name, console, end, False, monkeypatch)
        (out / "tabflux_1_genus.html").write_text("x")
        payload = status.summarize(record, None, None, level_monitor())
        assert evidence(payload)["report"] == "tabflux_1_genus.html exists; step 19_feature_importance finished"


def test_command_done_stage_names_the_level_it_belongs_to(tmp_path, monkeypatch):
    # between two levels' steps no step is under way, so only the stages can say how far the run is
    record, out = make_record(tmp_path, GENUS_RUN, STARTED, True, monkeypatch)
    step_outputs(out, *ALL_STAGES)
    payload = status.summarize(record, None, None, command_monitor())
    assert payload["current"] is None
    assert evidence(payload)["19_feature_importance"] == (
        "toy_genus_saved_learners/report_parts/19_feature_importance/output.rds exists; level genus; "
        "step 19_feature_importance finished")


def test_command_finished_run_and_a_run_without_levels_count_every_finished_step(tmp_path, monkeypatch):
    for name, console, end in (("finished", COMMAND_RUN, EXIT_0),
                               ("no level", COMMAND_RUN.replace("Running full pipeline", "Running"), EXIT_1)):
        record, out = make_record(tmp_path / name, console, end, False, monkeypatch)
        step_outputs(out, *ALL_STAGES)
        payload = status.summarize(record, None, None, command_monitor())
        assert states(payload)["19_feature_importance"] == "done"
        assert evidence(payload)["19_feature_importance"].endswith("; step 19_feature_importance finished")


# The report and the tables print no step line, so only a file's age tells an earlier run's from this run's.

RUN_START = datetime(2026, 12, 30, 9, 0, 0).timestamp()  # STARTED, in the machine's local time


def aged(path, seconds):
    """The file, last written so many seconds after the recorded run's first start."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("x")
    os.utime(path, (RUN_START + seconds, RUN_START + seconds))
    return path


def report_stage(tmp_path, monkeypatch, end, alive=False, status_lines=None, console=TRAINING):
    record, _ = make_record(tmp_path, console, status_lines or STARTED + end, alive, monkeypatch)
    payload = status.summarize(record, None, None, command_monitor())
    return payload["state"], states(payload)["report"], evidence(payload)["report"]


ENDS = pytest.mark.parametrize("end,alive,state", [
    ("", True, "running"), ("exit 1 2026-12-30 09:30:00\n", False, "failed")], ids=["running", "failed"])


@ENDS
def test_command_file_from_before_the_run_does_not_make_its_stage_done(tmp_path, monkeypatch, end, alive, state):
    aged(tmp_path / "out/tabflux_1_genus.html", -86400)
    assert report_stage(tmp_path, monkeypatch, end, alive) == (
        state, "pending", "tabflux_1_genus.html exists, but from before this run")


@ENDS
def test_command_file_from_this_run_counts_beside_older_ones(tmp_path, monkeypatch, end, alive, state):
    aged(tmp_path / "out/tabflux_1_genus.html", -86400)
    aged(tmp_path / "out/tabflux_2_genus.html", 600)
    assert report_stage(tmp_path, monkeypatch, end, alive) == (state, "done", "tabflux_2_genus.html exists")


@pytest.mark.parametrize("seconds,stage", [(0, "done"), (0.4, "done"), (-0.1, "pending"), (-1, "pending")])
def test_command_file_from_the_second_of_the_start_is_this_runs(tmp_path, monkeypatch, seconds, stage):
    # status.txt has whole seconds, a file's time has fractions
    aged(tmp_path / "out/tabflux_1_genus.html", seconds)
    assert report_stage(tmp_path, monkeypatch, "", alive=True)[1] == stage


def test_command_resume_keeps_the_files_of_the_first_attempt(tmp_path, monkeypatch):
    aged(tmp_path / "out/tabflux_1_genus.html", 600)
    resumed = EXIT_1 + "started 2026-12-30 10:00:00\n"
    assert report_stage(tmp_path, monkeypatch, "", True, resumed) == (
        "running", "done", "tabflux_1_genus.html exists")


def test_command_finished_run_says_which_file_is_an_earlier_runs(tmp_path, monkeypatch):
    aged(tmp_path / "out/tabflux_1_genus.html", -86400)
    assert report_stage(tmp_path, monkeypatch, "exit 0 2026-12-30 09:30:00\n", console=GENUS_RUN) == (
        "finished", "done", "tabflux_1_genus.html exists; output from an earlier run")


def test_command_step_output_from_before_the_run_waits_even_after_its_step(tmp_path, monkeypatch):
    # TabFlux's report stage names step 19: until the new report is written, the file there is the old one
    monitor = command_monitor()
    monitor["stages"][-1]["finished_rule"] = "19_feature_importance"
    record, out = make_record(tmp_path, GENUS_RUN, STARTED, True, monkeypatch)
    aged(out / "tabflux_1_genus.html", -86400)
    payload = status.summarize(record, None, None, monitor)
    assert (states(payload)["report"], evidence(payload)["report"]) == (
        "pending", "tabflux_1_genus.html exists, but from before this run")


@pytest.mark.parametrize("status_lines", ["", "started 2026-02-30 09:00:00\n"], ids=["no start", "no such day"])
def test_command_files_count_as_before_when_the_start_cannot_be_read(tmp_path, monkeypatch, status_lines):
    aged(tmp_path / "out/tabflux_1_genus.html", -86400)
    assert report_stage(tmp_path, monkeypatch, "", True, status_lines or "x\n") == (
        "running", "done", "tabflux_1_genus.html exists")


def test_a_snakemake_stage_does_not_look_at_the_age_of_its_file(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, STARTED, True, monkeypatch)
    aged(out / "a.txt", -86400)
    first = status.summarize(record, None, None, MONITOR)["stages"][0]
    assert (first["state"], first["evidence"]) == ("done", "a.txt exists; rule a finished")


def test_command_stops_and_known_failures_name_the_level(tmp_path, monkeypatch):
    monitor = command_monitor()
    monitor["failures"] = [{"match": "out of memory", "where": "rule_log", "cause": "the GPU ran out of memory",
                            "fix": "Lower the batch size"}]
    (tmp_path / SPECIES_PARTS).mkdir(parents=True)
    (tmp_path / SPECIES_PARTS / "output.txt").write_text("CUDA out of memory\n")
    payload, _ = command_run(tmp_path, monkeypatch, monitor=monitor)
    assert (payload["problem"]["kind"], payload["problem"]["reason"]) == (
        "known_failure", "the GPU ran out of memory (level species)")
    monitor["stops"] = [{"rule": "13_train_models", "match": "made-up error", "where": "console",
                         "reason": "the class is too small", "way_on": "Change the config"}]
    payload = status.summarize(Path(payload["record"]), None, None, monitor)
    assert (payload["state"], payload["problem"]["reason"]) == ("stopped", "the class is too small (level species)")


@pytest.mark.parametrize("row,state", [("success", "finished"), ("failure", "failed"), ("stopped", "interrupted")])
def test_command_outcome_row_decides(tmp_path, monkeypatch, row, state):
    # the run's own row agrees with its exit line, and may be from the same second
    console, end = (GENUS_RUN, EXIT_0) if row == "success" else (COMMAND_RUN, EXIT_1)
    record, out = make_record(tmp_path, console, end, False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:30:00", row, "13_train_models", "-", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["outcome"]["outcome"], payload["cannot_see"]) == (state, row, [])


def test_command_ignores_an_earlier_outcome_row(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, COMMAND_RUN, EXIT_1, False, monkeypatch)
    write_outcome(out, ("2026-12-29T17:00:00", "success", "-", "-", "-"))  # another run, same output folder
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["outcome"]) == ("failed", None)
    assert payload["problem"]["rule"] == "13_train_models"  # this run's console, not the other run's row


def test_command_without_exit_line_or_screen_is_interrupted(tmp_path, monkeypatch):
    payload, _ = command_run(tmp_path, monkeypatch, up_to("== Step 13_train_models started"), STARTED)
    assert (payload["state"], payload["current"]) == ("interrupted", None)
    assert payload["problem"] == {
        "kind": "interrupted", "rule": "13_train_models", "logs": [payload["console"]],
        "reason": ("the screen session is gone and no exit was recorded; step 13_train_models was under way "
                   "(level species)"),
        "next_step": "Check that no process of the run is left, then resume the run"}
    assert "problem: interrupted in step 13_train_models\n" in status.render_text(payload)


@pytest.mark.parametrize("console,step,under_way", [
    (up_to("== Step 11_feature_selection finished (2.2 min)"), None, ""),
    ("== Step 01_project_setup started\n", "01_project_setup", "; step 01_project_setup was under way"),
    ("", None, ""),
], ids=["between two steps", "no level", "no console"])
def test_command_interrupted_run_says_only_what_is_known(tmp_path, monkeypatch, console, step, under_way):
    payload, _ = command_run(tmp_path, monkeypatch, console, STARTED)
    problem = payload["problem"]
    assert (payload["state"], problem["kind"], problem["rule"]) == ("interrupted", "interrupted", step)
    assert problem["reason"] == "the screen session is gone and no exit was recorded" + under_way
    assert problem["logs"] == ([payload["console"]] if console else [])


def test_command_interrupted_run_keeps_a_problem_from_the_console(tmp_path, monkeypatch):
    # the step runner was killed, or the run was told to stop, and the screen session was closed afterwards
    monitor = command_monitor(failures=[RUNNER_KILLED_FAILURE])
    payload, _ = command_run(tmp_path / "killed", monkeypatch, TRAINING + RUNNER_KILLED, STARTED, monitor=monitor)
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "known_failure")
    payload, _ = command_run(tmp_path / "stopped", monkeypatch, TRAINING + AFTER_CTRL_C, STARTED)
    assert (payload["state"], payload["problem"]["kind"]) == ("interrupted", "stopped_by_signal")


def test_a_snakemake_run_without_an_exit_line_gets_no_problem(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]) == ("interrupted", None)


@pytest.mark.parametrize("end,state,then", [
    ("exit 137 2026-12-30 09:30:00\n", "failed", "Read the end of the log named above"),
    ("exit 143 2026-12-30 09:30:00\n", "interrupted",
     "Ask the user whether the stop was intended; to go on, resume the run"),
    ("", "interrupted", "Check that no process of the run is left, then resume the run"),
], ids=["kill -9", "kill", "closed screen"])
def test_command_lock_folder_after_a_kill_comes_before_the_next_step(tmp_path, monkeypatch, end, state, then):
    record, out = make_record(tmp_path, TRAINING, STARTED + end, False, monkeypatch)
    alone = status.summarize(record, None, None, command_monitor())
    assert (alone["state"], alone["problem"]["next_step"]) == (state, then)
    (out / "toy_genus.lock").mkdir()
    (out / "toy_species.lock").mkdir()
    payload = status.summarize(record, None, None, command_monitor())
    first = LOCK_FIRST.format(f"{out / 'toy_genus.lock'}, {out / 'toy_species.lock'}")
    assert payload["problem"] == dict(alone["problem"], next_step=first + then)
    assert payload["cannot_see"] == [held_note(out / "toy_genus.lock", out / "toy_species.lock")]
    assert f"  next step: {first}{then}\n" in status.render_text(payload)


def test_command_failed_run_does_not_call_another_runs_lock_its_own(tmp_path, monkeypatch):
    # TabFlux removes its own locks after an error, so one beside exit 1 is most likely held by a run that is going
    record, out = make_record(tmp_path, COMMAND_RUN, EXIT_1, False, monkeypatch)
    lock = out / "other_species.lock"
    lock.mkdir()
    (lock / "info.txt").write_text("PID 4242, started 2026-12-30 09:10:00\n")
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["cannot_see"]) == ("failed", [held_note(lock)])
    way_on = payload["problem"]["next_step"]
    assert way_on == LOCK_FIRST.format(lock) + "Read the step's output file named above"
    assert "held by another run that is still going" in way_on and "no other run is going" in way_on


def test_command_running_run_with_a_failed_step_keeps_its_next_step(tmp_path, monkeypatch):
    # the lock is the run's own while it runs
    record, out = make_record(tmp_path, COMMAND_RUN, STARTED, True, monkeypatch)
    (out / "toy_genus.lock").mkdir()
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["problem"]["next_step"]) == (
        "running", "Read the step's output file named above")


def test_command_running_run_shows_the_level_and_step(tmp_path, monkeypatch):
    payload, _ = command_run(tmp_path, monkeypatch, up_to("== Step 13_train_models started"), STARTED, alive=True)
    assert (payload["state"], payload["current"]) == ("running", {"step": "13_train_models", "level": "species"})
    assert "current: step 13_train_models, level species\n" in status.render_text(payload) + "\n"


def test_command_between_two_steps_names_none(tmp_path, monkeypatch):
    payload, _ = command_run(tmp_path, monkeypatch, up_to("== Step 11_feature_selection finished (2.2 min)"),
                             STARTED, alive=True)
    assert (payload["state"], payload["current"]) == ("running", None)
    assert "current:" not in status.render_text(payload)


def test_command_output_file_alone_is_not_done(tmp_path, monkeypatch):
    # step 13 has started and left its files, but no line says it finished
    console = up_to("== Step 11_feature_selection finished (1.9 min)") + "== Step 13_train_models started\n"
    record, out = make_record(tmp_path, console, EXIT_1, False, monkeypatch)
    step_outputs(out, "05_import_data", "13_train_models", report=True)
    payload = status.summarize(record, None, None, command_monitor())
    assert states(payload) == {"05_import_data": "done", "13_train_models": "pending",
                               "19_feature_importance": "pending", "report": "done"}
    assert evidence(payload)["13_train_models"].endswith("but step 13_train_models has not finished")
    assert evidence(payload)["05_import_data"].endswith("; step 05_import_data finished")


def test_command_finished_run_keeps_an_earlier_runs_output(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, "== Step 05_import_data finished (1 sec)\n", EXIT_0, False, monkeypatch)
    step_outputs(out, "05_import_data", "13_train_models")
    payload = status.summarize(record, None, None, command_monitor())
    assert states(payload)["13_train_models"] == "done"
    assert evidence(payload)["13_train_models"].endswith("; output from an earlier run")


@pytest.mark.parametrize("redo_end,redo_state", [
    ("", "pending"), ("== Step 13_train_models failed (1 sec)\n", "failed")], ids=["redo cut short", "redo failed"])
def test_command_resume_counts_a_restarted_step_only_once_it_finishes(tmp_path, monkeypatch, redo_end, redo_state):
    second = ("### bioflux attempt 2 started 2026-12-30 10:00:00\n== Step 05_import_data started\n"
              "== Step 05_import_data finished (1 sec)\n== Step 13_train_models started\n" + redo_end)
    record, out = make_record(tmp_path, GENUS_RUN + second, EXIT_1 + "started 2026-12-30 10:00:00\n", False,
                              monkeypatch)
    step_outputs(out, *ALL_STAGES)
    payload = status.summarize(record, None, None, command_monitor())
    assert payload["state"] == "interrupted"
    # attempt 1 finished all three; attempt 2 redid the first, then failed or was cut short redoing step 13
    assert states(payload) == {"05_import_data": "done", "13_train_models": redo_state,
                               "19_feature_importance": "done", "report": "pending"}
    # a third attempt that has not come to step 13: what attempt 2 left unfinished stays unfinished
    third = ("### bioflux attempt 3 started 2026-12-30 11:00:00\n== Step 05_import_data started\n"
             "== Step 05_import_data finished (1 sec)\n")
    (record / "console.log").write_text(GENUS_RUN + second + third)
    (record / "status.txt").write_text(EXIT_1 + "started 2026-12-30 10:00:00\nexit 1 2026-12-30 10:30:00\n"
                                       "started 2026-12-30 11:00:00\n")
    payload = status.summarize(record, None, None, command_monitor())
    assert states(payload) == {"05_import_data": "done", "13_train_models": "pending",
                               "19_feature_importance": "done", "report": "pending"}
    assert evidence(payload)["13_train_models"].endswith("but step 13_train_models has not finished")


def test_command_texts_say_step_and_name_no_job(tmp_path, monkeypatch):
    payload, out = command_run(tmp_path, monkeypatch)
    step_outputs(out, "05_import_data")
    payload = status.summarize(Path(payload["record"]), None, None, command_monitor())
    text = status.render_text(payload).replace(str(tmp_path), "DIR")
    assert "problem: failure in step 13_train_models" in text
    assert ("last finished:\n  14_benchmark\n  19_feature_importance\n  05_import_data\n"
            "  10_prepare_modeling_inputs\n  11_feature_selection\n") in text  # no time, no number
    for word in ("rule", "Snakemake", "snakemake", "jobid", "job", "?"):
        assert word not in text, word


def test_a_snakemake_payload_has_no_command_keys(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", True, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert not {"engine", "current"} & set(payload)
    assert "Mon Nov 16 09:00:02 2026  a (jobid 1)" in status.render_text(payload)


def no_call(*args, **kwargs):
    raise AssertionError("a command run without a record checks no process and reads no log")


def degraded_command(tmp_path, monkeypatch):
    """The arguments of summarize() without a record, with a Snakemake log in the launch folder to leave alone."""
    for name in ("live_snakemake_pids", "_newest_snakemake_log", "screen_alive"):
        monkeypatch.setattr(status, name, no_call)
    out = tmp_path / "out"
    step_outputs(out, "05_import_data", report=True)
    return None, out, tmp_path, command_monitor()


def test_command_without_a_record_is_unknown_without_a_row(tmp_path, monkeypatch):
    payload = status.summarize(*degraded_command(tmp_path, monkeypatch))
    assert (payload["state"], payload["degraded"], payload["console"]) == ("unknown", True, None)
    assert states(payload)["05_import_data"] == "pending" and states(payload)["report"] == "done"
    assert evidence(payload)["05_import_data"].endswith(
        "but there is no console to show step 05_import_data finished")
    text = status.render_text(payload).replace(str(tmp_path), "DIR")
    assert "degraded: no run record, so no console or log is read\n" in text
    assert "Snakemake" not in text and "lock" not in text


def test_command_without_a_record_reads_the_row(tmp_path, monkeypatch):
    arguments = degraded_command(tmp_path, monkeypatch)
    write_outcome(arguments[1], ("2026-12-30T09:30:00", "success", "-", "-", "-"))
    payload = status.summarize(*arguments)
    assert payload["state"] == "finished"
    # no console shows a step finished, but the row speaks for the run: a stage whose file is there is done
    assert states(payload) == {"05_import_data": "done", "13_train_models": "pending",
                               "19_feature_importance": "pending", "report": "done"}
    assert evidence(payload)["report"] == "tabflux_toy.html exists; the outcome table says the run finished"
    assert evidence(payload)["05_import_data"].endswith(
        "05_import_data/output.rds exists; the outcome table says the run finished")
    assert evidence(payload)["13_train_models"].startswith("nothing matches ")
    write_outcome(arguments[1], ("2026-12-30T09:30:00", "failure", "13_train_models", "/x/output.txt", "-"))
    payload = status.summarize(*arguments)
    problem = payload["problem"]
    assert (problem["rule"], problem["logs"], problem["reason"]) == (
        "13_train_models", ["/x/output.txt"], "the step failed")
    assert states(payload)["05_import_data"] == "pending"  # a failure row does not say which steps finished


def test_command_finished_record_without_console_lines_shows_no_step_done(tmp_path, monkeypatch):
    # exit 0 comes from the record, not from the outcome table, which says nothing here
    record, out = make_record(tmp_path, "", EXIT_0, False, monkeypatch)
    step_outputs(out, "05_import_data")
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], states(payload)["05_import_data"]) == ("finished", "pending")


@pytest.mark.parametrize("row,rule,reason", [
    ("13_train_models (level=genus)", "13_train_models", "the step failed (level genus)"),
    ("cross_level_tables", "cross_level_tables", "the step failed"),
    ("-", None, "the run ended outside any step, by an error or a stop")])
def test_command_without_a_record_or_a_log_points_to_the_terminal(tmp_path, monkeypatch, row, rule, reason):
    arguments = degraded_command(tmp_path, monkeypatch)
    write_outcome(arguments[1], ("2026-12-30T09:30:00", "failure", row, "-", "-"))
    payload = status.summarize(*arguments)
    assert (payload["state"], payload["problem"]) == ("failed", {
        "kind": "failure", "rule": rule, "logs": [], "reason": reason,
        "next_step": "Look at the terminal the run was started in; no console was recorded"})


def test_command_without_a_record_opens_no_step_output(tmp_path, monkeypatch):
    arguments = degraded_command(tmp_path, monkeypatch)
    out, monitor = arguments[1], arguments[3]
    monitor["failures"] = [{"match": "out of memory", "where": "rule_log", "cause": "no memory", "fix": "y"}]
    (out / "output.txt").write_text("CUDA out of memory\n")  # a later, killed run may have written this
    write_outcome(out, ("2026-12-30T09:30:00", "failure", "13_train_models", str(out / "output.txt"), "-"))
    problem = status.summarize(*arguments)["problem"]
    assert (problem["kind"], problem["logs"]) == ("failure", [str(out / "output.txt")])  # named, not read


def lock_note(payload):
    """The one cannot_see note that names lock folders."""
    (note,) = [note for note in payload["cannot_see"] if "lock folder" in note]
    return note


def test_command_without_a_record_names_the_lock_folders(tmp_path, monkeypatch):
    arguments = degraded_command(tmp_path, monkeypatch)
    out = arguments[1]
    (out / "20261230.lock").mkdir()
    (out / "20261231.lock").mkdir()
    (out / "renv.lock").write_text("{}\n")  # a file is no lock
    payload = status.summarize(*arguments)
    note = lock_note(payload)
    assert payload["state"] == "unknown"
    assert str(out / "20261230.lock") in note and str(out / "20261231.lock") in note and "renv.lock" not in note
    assert note in status.render_text(payload)


@pytest.mark.parametrize("row,state", [("success", "finished"), ("failure", "failed"), ("stopped", "interrupted")])
def test_command_without_record_a_lock_outweighs_an_earlier_row(tmp_path, monkeypatch, row, state):
    arguments = degraded_command(tmp_path, monkeypatch)
    out = arguments[1]
    write_outcome(out, ("2026-12-30T09:30:00", row, "13_train_models", "-", "-"))
    (out / "20261230.lock").mkdir()  # a run may be going: the row is then an earlier run's
    payload = status.summarize(*arguments)
    assert (payload["state"], payload["outcome"], payload["problem"]) == ("unknown", None, None)
    assert str(out / "20261230.lock") in lock_note(payload)
    assert "may be going or may have been killed" in lock_note(payload)
    assert "outcome file:" not in status.render_text(payload)
    (out / "20261230.lock").rmdir()  # without a lock the same row decides
    assert status.summarize(*arguments)["state"] == state


# ------------------------------------------------------------ a record while another run may be going

SNAKEMAKE_ENDS = {"finished": (FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n", {}),
                  "failed": (FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:06\n", {}),
                  "interrupted": (FINISHED, "started 2026-11-16 09:00:00\n", {}),
                  "unknown": (FINISHED, "started 2026-11-16 09:00:00\n", {"host": "other-host"})}
COMMAND_ENDS = {"finished": (COMMAND_RUN, EXIT_0, {}), "failed": (COMMAND_RUN, EXIT_1, {}),
                "interrupted": (COMMAND_RUN, STARTED, {}), "unknown": (COMMAND_RUN, STARTED, {"host": "other-host"})}


def process_note(*pids):
    return ("whether another run is going in this output folder: a Snakemake process of yours is working in the "
            f"launch folder (PID {', '.join(map(str, pids))})")


def held_note(*folders):
    return (f"whether another run is going in this output folder: a lock folder is there ({', '.join(map(str, folders))}), "
            "held by a run that is going or left behind by a killed one")


def without_note(payload, note):
    """The payload without its one cannot_see entry `note`."""
    assert payload["cannot_see"].count(note) == 1
    return dict(payload, cannot_see=[entry for entry in payload["cannot_see"] if entry != note])


@pytest.mark.parametrize("state", list(SNAKEMAKE_ENDS))
def test_an_ended_record_says_when_a_snakemake_process_works_in_its_launch_folder(tmp_path, monkeypatch, state):
    console, lines, info = SNAKEMAKE_ENDS[state]
    record, _ = make_record(tmp_path, console, lines, False, monkeypatch, **info)
    for proc in (tmp_path / "no-proc", fake_proc(tmp_path, FIXTURES, "elsewhere")):  # no /proc; a process elsewhere
        monkeypatch.setattr(status, "PROC", proc)
        alone = status.summarize(record, None, None, MONITOR)
        assert alone["state"] == state and "another run" not in " ".join(alone["cannot_see"])
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, tmp_path))  # launch.json's launch_dir
    payload = status.summarize(record, None, None, MONITOR)
    assert without_note(payload, process_note(4242)) == alone  # nothing else changes, snakemake_pids stays empty
    assert process_note(4242) in status.render_text(payload)


@pytest.mark.parametrize("state", list(COMMAND_ENDS))
def test_an_ended_command_record_says_when_a_lock_folder_is_there(tmp_path, monkeypatch, state):
    console, lines, info = COMMAND_ENDS[state]
    record, out = make_record(tmp_path, console, lines, False, monkeypatch, **info)
    monkeypatch.setattr(status, "live_snakemake_pids", no_call)  # the command engine looks for no process
    (out / "renv.lock").write_text("{}\n")  # a file is no lock
    alone = status.summarize(record, None, None, command_monitor())
    assert alone["state"] == state and "another run" not in " ".join(alone["cannot_see"])
    (out / "20261230.lock").mkdir()
    (out / "20261231.lock").mkdir()
    payload = status.summarize(record, None, None, command_monitor())
    note = held_note(out / "20261230.lock", out / "20261231.lock")
    if alone["problem"]:  # the only other change: the way on begins with the lock folders
        first = LOCK_FIRST.format(f"{out / '20261230.lock'}, {out / '20261231.lock'}")
        alone["problem"]["next_step"] = first + alone["problem"]["next_step"]
    assert (alone["problem"] is None) == (state == "finished") and without_note(payload, note) == alone
    assert note in status.render_text(payload)


def test_a_command_record_keeps_its_outcome_row_while_a_lock_folder_is_there(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, COMMAND_RUN, EXIT_1, False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:30:00", "stopped", "-", "-", "-"))
    (out / "20261230.lock").mkdir()
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["outcome"]["outcome"]) == ("interrupted", "stopped")
    assert held_note(out / "20261230.lock") in payload["cannot_see"]


def test_a_command_record_without_a_lock_glob_looks_for_no_lock(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, COMMAND_RUN, EXIT_0, False, monkeypatch)
    (out / "20261230.lock").mkdir()
    monitor = command_monitor()
    del monitor["launch"]["lock_glob"]
    assert status.summarize(record, None, None, monitor)["cannot_see"] == []


def test_a_running_record_does_not_take_its_own_run_for_another(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path / "snakemake", FINISHED, "started 2026-11-16 09:00:00\n", True, monkeypatch)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, tmp_path / "snakemake"))
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["cannot_see"]) == ("running", [])
    record, out = make_record(tmp_path / "command", COMMAND_RUN, STARTED, True, monkeypatch)
    (out / "20261230.lock").mkdir()
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["cannot_see"]) == ("running", [])


@pytest.mark.parametrize("engine", ["snakemake", "command"])
def test_the_output_dir_check_names_another_run_beside_the_newest_record(tmp_path, monkeypatch, capsys, engine):
    # python tools/status.py --output-dir <output folder>, after a run was started there by hand
    command = engine == "command"
    console, lines, _ = (COMMAND_ENDS if command else SNAKEMAKE_ENDS)["finished"]
    record, out = make_record(tmp_path, console, lines, False, monkeypatch)
    monkeypatch.setattr(status, "PROC", fake_proc(tmp_path, tmp_path))
    if command:
        (out / "20261230.lock").mkdir()
    note = held_note(out / "20261230.lock") if command else process_note(4242)
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(command_monitor() if command else MONITOR))
    arguments = ["--output-dir", str(out), "--monitor", str(tmp_path / "monitor.yaml")]
    assert status.main([*arguments, "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert (payload["state"], payload["record"], payload["snakemake_pids"]) == ("finished", str(record), [])
    assert payload["cannot_see"] == [note]
    assert status.main(arguments) == 0
    text = capsys.readouterr().out
    assert text.startswith("toy run: finished\n") and f"cannot see: {note}\n" in text


# ------------------------------------------------------------ an outcome row that another run wrote

def row_note(outcome, finished, why):
    return f"which run wrote the outcome table's last row ({outcome}, {finished}): {why}"


AFTER_THE_END = "a later run in this output folder, since the recorded run had already ended"
WHILE_GOING = "probably another run in this output folder, since the recorded run is still going"
NO_EXIT_LINE = "perhaps a later run in this output folder, since the recorded run has no exit line"
OTHER_END = "probably another run in this output folder, since the recorded run ended with exit {}"
OTHER_STEP = ("probably another run in this output folder, since the row names another step or level than the one the "
              "recorded run's console ends at")
ENGINES = ["snakemake", "command"]


def record_with_a_row(tmp_path, monkeypatch, engine, end, row, alive=False, console=None, job="x", **info):
    """The payload of a record that started at 09:00 on 2026-12-30, with one outcome row (finished, outcome) that
    names job. end is its exit line, "" for none; the console is that of a failed, a finished or a half-done run."""
    if console is None and engine == "command":
        console = COMMAND_RUN
    elif console is None:
        console = {"exit 0": FINISHED, "exit 1": FAILED}.get(end[:6], "1 of 2 steps (50%) done\n")
    record, out = make_record(tmp_path, console, STARTED + end, alive, monkeypatch, **info)
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    write_outcome(out, (*row, job, "/x/other.log", "-"))
    return status.summarize(record, None, None, command_monitor() if engine == "command" else MONITOR)


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("code,outcome,state", [(1, "success", "failed"), (0, "failure", "finished"),
                                                (0, "stopped", "finished")])
def test_a_row_written_after_the_recorded_run_ended_is_another_runs(tmp_path, monkeypatch, engine, code, outcome, state):
    end = f"exit {code} 2026-12-30 09:30:00\n"
    payload = record_with_a_row(tmp_path, monkeypatch, engine, end, ("2026-12-30T23:30:00", outcome))
    assert (payload["state"], payload["outcome"]) == (state, None)
    assert (payload["problem"] or {}).get("rule") == ({"snakemake": "b", "command": "13_train_models"}[engine] if code else None)
    note = row_note(outcome, "2026-12-30T23:30:00", AFTER_THE_END)
    assert payload["cannot_see"] == [note]
    assert note in status.render_text(payload) and "outcome file:" not in status.render_text(payload)


@pytest.mark.parametrize("finished", ["2026-12-30T09:29:59", "2026-12-30T09:30:00", "2026-12-30T09:30:00.750000"])
def test_a_row_from_the_second_of_the_exit_line_is_the_recorded_runs(tmp_path, monkeypatch, finished):
    # the exit line has whole seconds, a row may have fractions
    payload = record_with_a_row(tmp_path, monkeypatch, "command", "exit 1 2026-12-30 09:30:00\n", (finished, "stopped"),
                                job="13_train_models")
    assert (payload["state"], payload["outcome"]["finished"], payload["cannot_see"]) == ("interrupted", finished, [])


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("outcome", ["success", "failure", "stopped"])
def test_a_row_written_while_the_recorded_run_is_going_does_not_end_it(tmp_path, monkeypatch, engine, outcome):
    payload = record_with_a_row(tmp_path, monkeypatch, engine, "", ("2026-12-30T09:30:00", outcome), alive=True)
    assert (payload["state"], payload["outcome"], payload["problem"] and payload["problem"]["rule"]) == (
        "running", None, "13_train_models" if engine == "command" else None)
    assert payload["cannot_see"] == [row_note(outcome, "2026-12-30T09:30:00", WHILE_GOING)]


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("info,state", [({}, "interrupted"), ({"host": "other-host"}, "unknown")])
def test_a_success_row_alone_does_not_finish_a_run_without_an_exit_line(tmp_path, monkeypatch, engine, info, state):
    payload = record_with_a_row(tmp_path, monkeypatch, engine, "", ("2026-12-30T23:30:00", "success"), **info)
    assert (payload["state"], payload["outcome"]) == (state, None)
    assert row_note("success", "2026-12-30T23:30:00", NO_EXIT_LINE) in payload["cannot_see"]


@pytest.mark.parametrize("code,outcome,state", [(1, "success", "failed"), (137, "success", "failed"),
                                                (143, "success", "interrupted"), (0, "failure", "finished"),
                                                (0, "stopped", "finished")])
def test_a_row_that_contradicts_a_commands_exit_line_is_another_runs(tmp_path, monkeypatch, code, outcome, state):
    # written after this run started and before it ended: another run with the same output folder did that
    payload = record_with_a_row(tmp_path, monkeypatch, "command", f"exit {code} 2026-12-30 09:30:00\n",
                                ("2026-12-30T09:10:00", outcome))
    assert (payload["state"], payload["outcome"]) == (state, None)
    assert (payload["problem"] or {}).get("kind") == {"finished": None, "failed": "failure",
                                                      "interrupted": "stopped_by_signal"}[state]
    assert payload["cannot_see"] == [row_note(outcome, "2026-12-30T09:10:00", OTHER_END.format(code))]


@pytest.mark.parametrize("code,outcome,state", [(137, "failure", "failed"), (143, "failure", "interrupted"),
                                                (130, "failure", "interrupted"), (137, "stopped", "failed"),
                                                (129, "stopped", "failed"), (192, "failure", "failed")])
def test_a_command_ended_by_a_signal_did_not_write_the_row(tmp_path, monkeypatch, code, outcome, state):
    # the same step at another level: another run with the same output folder failed or was stopped there
    record, out = make_record(tmp_path, TRAINING, STARTED + f"exit {code} 2026-12-30 09:30:00\n", False, monkeypatch)
    alone = status.summarize(record, None, None, command_monitor())
    write_outcome(out, ("2026-12-30T09:10:00", outcome, "13_train_models (level=species)", "/x/output.txt", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    note = row_note(outcome, "2026-12-30T09:10:00", OTHER_END.format(code))
    assert (payload["state"], payload["outcome"]) == (state, None)
    assert without_note(payload, note) == alone  # the row adds that entry and nothing else
    assert note in status.render_text(payload) and "outcome file:" not in status.render_text(payload)


@pytest.mark.parametrize("code", [130, 143])
def test_a_stopped_row_counts_for_a_command_that_was_told_to_stop(tmp_path, monkeypatch, code):
    # a command may write its row when it is told to stop, and then exit so
    payload = record_with_a_row(tmp_path, monkeypatch, "command", f"exit {code} 2026-12-30 09:30:00\n",
                                ("2026-12-30T09:30:00", "stopped"), console=TRAINING)
    assert (payload["state"], payload["outcome"]["outcome"], payload["cannot_see"]) == ("interrupted", "stopped", [])


@pytest.mark.parametrize("code", [2, 128, 193, 255])
@pytest.mark.parametrize("outcome,state", [("failure", "failed"), ("stopped", "interrupted")])
def test_a_row_counts_beside_an_ordinary_error_code_of_a_command(tmp_path, monkeypatch, code, outcome, state):
    # 129 to 192 are signals (128 and the signal's number, 1 to 64); a program may choose any other code itself
    payload = record_with_a_row(tmp_path, monkeypatch, "command", f"exit {code} 2026-12-30 09:30:00\n",
                                ("2026-12-30T09:30:00", outcome), console=GENUS_RUN)
    assert (payload["state"], payload["outcome"]["outcome"], payload["cannot_see"]) == (state, outcome, [])


WENT_ON = COMMAND_RUN + "== Step 14_benchmark started\n== Step 14_benchmark finished (2.0 sec)\n"  # after a failed step


@pytest.mark.parametrize("outcome", ["failure", "stopped"])
@pytest.mark.parametrize("console,job", [
    (COMMAND_RUN, "05_import_data (level=species)"), (COMMAND_RUN, "13_train_models (level=genus)"),
    (COMMAND_RUN, "14_benchmark"), (TRAINING, "05_import_data (level=genus)"),
    (TRAINING, "13_train_models (level=species)"), (TRAINING, "14_benchmark"),
    (TRAINING + RUNNER_KILLED, "report (level=genus)"),
    (COMMAND_RUN + "== Step 14_benchmark started\n", "05_import_data (level=species)"),
], ids=["failed, another step", "failed, another level", "failed, another step without a level", "inside, another step",
        "inside, another level", "inside, another step without a level", "inside, work outside the steps",
        "a failed step and one under way, neither"])
def test_a_row_about_another_step_or_level_is_another_runs(tmp_path, monkeypatch, outcome, console, job):
    # a stopped row that another run wrote would else turn a failed run into one that was told to stop
    record, out = make_record(tmp_path, console, EXIT_1, False, monkeypatch)
    alone = status.summarize(record, None, None, command_monitor())
    assert (alone["state"], alone["problem"]["kind"]) == ("failed", "failure")
    write_outcome(out, ("2026-12-30T09:10:00", outcome, job, "/x/output.txt", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    note = row_note(outcome, "2026-12-30T09:10:00", OTHER_STEP)
    assert without_note(payload, note) == alone  # the row adds that entry and nothing else
    assert note in status.render_text(payload) and "outcome file:" not in status.render_text(payload)


@pytest.mark.parametrize("console,jobs", [
    (COMMAND_RUN, "13_train_models (level=species)"), (COMMAND_RUN, "13_train_models (level=Species)"),
    (COMMAND_RUN, "13_train_models"), (COMMAND_RUN, "-"), (COMMAND_RUN, "05_import_data;13_train_models"),
    (TRAINING, "13_train_models (level=genus)"), (TRAINING, "13_train_models"), (TRAINING, "-"),
    (TRAINING.replace("Running full pipeline", "Going on"), "13_train_models (level=genus)"),
    (GENUS_RUN, "report (level=genus)"), (GENUS_RUN, "05_import_data (level=species)"),
    (COMMAND_RUN + "== Step 14_benchmark started\n", "13_train_models (level=species)"),
    (WENT_ON, "report (level=species)"), ("", "13_train_models (level=genus)"),
], ids=["failed there", "in other letters", "no level in the row", "no step in the row", "one of two", "inside it",
        "inside it, no level in the row", "inside a step, none in the row", "no level in the console",
        "between two steps, work outside them", "between two steps, another level", "the earlier of two",
        "went on after a failed step", "no console"])
def test_a_row_that_may_be_the_recorded_runs_counts(tmp_path, monkeypatch, console, jobs):
    record, out = make_record(tmp_path, console, EXIT_1, False, monkeypatch)
    write_outcome(out, ("2026-12-30T09:30:00", "stopped", jobs, "-", "-"))
    payload = status.summarize(record, None, None, command_monitor())
    assert (payload["state"], payload["cannot_see"]) == ("interrupted", [])
    assert payload["outcome"]["outcome"] == "stopped"


def test_a_snakemake_row_about_another_rule_still_counts(tmp_path, monkeypatch):
    # with Snakemake several jobs run at once, so the console's first error need not be the row's
    payload = record_with_a_row(tmp_path, monkeypatch, "snakemake", "exit 1 2026-12-30 09:30:00\n",
                                ("2026-12-30T09:30:00", "stopped"))
    assert (payload["state"], payload["outcome"]["failed_jobs"], payload["cannot_see"]) == ("interrupted", ["x"], [])


@pytest.mark.parametrize("outcome", ["failure", "stopped"])
@pytest.mark.parametrize("info,state", [({}, "interrupted"), ({"host": "other-host"}, "unknown")])
def test_no_row_counts_for_a_command_run_without_an_exit_line(tmp_path, monkeypatch, outcome, info, state):
    # a command that is killed, or whose screen session was closed, writes no row
    payload = record_with_a_row(tmp_path, monkeypatch, "command", "", ("2026-12-30T09:10:00", outcome),
                                console=up_to("== Step 13_train_models started"), **info)
    assert (payload["state"], payload["outcome"]) == (state, None)
    assert (payload["problem"] or {}).get("rule") != "x"  # the step that the row names
    assert row_note(outcome, "2026-12-30T09:10:00", NO_EXIT_LINE) in payload["cannot_see"]


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("code", [1, 137])
def test_an_earlier_success_row_does_not_finish_a_run_that_ended_with_an_error(tmp_path, monkeypatch, engine, code):
    # another run in the output folder succeeded, and this one was killed afterwards
    console = {"snakemake": RUNNING, "command": TRAINING}[engine]
    payload = record_with_a_row(tmp_path, monkeypatch, engine, f"exit {code} 2026-12-30 09:30:00\n",
                                ("2026-12-30T09:10:00", "success"), console=console)
    assert (payload["state"], payload["outcome"], payload["problem"]["kind"]) == ("failed", None, "failure")
    note = row_note("success", "2026-12-30T09:10:00", OTHER_END.format(code))
    assert payload["cannot_see"] == [note] and note in status.render_text(payload)


@pytest.mark.parametrize("console", [FINISHED, "Building DAG of jobs...\nNothing to be done (all is there).\n"],
                         ids=["100%", "nothing to do"])
def test_a_success_row_and_a_console_that_shows_the_end_outweigh_the_exit_code(tmp_path, monkeypatch, console):
    payload = record_with_a_row(tmp_path, monkeypatch, "snakemake", "exit 137 2026-12-30 09:30:00\n",
                                ("2026-12-30T09:10:00", "success"), console=console)
    assert (payload["state"], payload["outcome"]["outcome"], payload["cannot_see"]) == ("finished", "success", [])


def test_a_snakemake_failure_row_counts_beside_exit_0(tmp_path, monkeypatch):
    payload = record_with_a_row(tmp_path, monkeypatch, "snakemake", "exit 0 2026-12-30 09:30:00\n",
                                ("2026-12-30T09:10:00", "failure"))
    assert (payload["state"], payload["problem"]["rule"], payload["cannot_see"]) == ("failed", "x", [])


@pytest.mark.parametrize("outcome,state", [("failure", "failed"), ("stopped", "interrupted")])
@pytest.mark.parametrize("info", [{}, {"host": "other-host"}], ids=["screen gone", "other host"])
def test_a_snakemake_row_without_an_exit_line_decides_but_may_be_another_runs(tmp_path, monkeypatch, outcome, state,
                                                                              info):
    payload = record_with_a_row(tmp_path, monkeypatch, "snakemake", "", ("2026-12-30T09:10:00", outcome), **info)
    assert (payload["state"], payload["outcome"]["outcome"]) == (state, outcome)
    assert payload["problem"]["rule"] == ("x" if outcome == "failure" else None)
    note = row_note(outcome, "2026-12-30T09:10:00", NO_EXIT_LINE)
    assert payload["cannot_see"] == [note] and note in status.render_text(payload)


def test_a_success_row_finishes_a_run_whose_console_reached_the_end(tmp_path, monkeypatch):
    # no exit line, but Snakemake's own "100% done" line agrees with the row
    payload = record_with_a_row(tmp_path, monkeypatch, "snakemake", "", ("2026-12-30T09:30:00", "success"), console=FINISHED)
    assert (payload["state"], payload["cannot_see"]) == ("finished", [])


def test_a_leading_tilde_in_a_folder_option_is_the_home_folder(tmp_path, monkeypatch, capsys):
    record, _ = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                            False, monkeypatch)
    monkeypatch.setattr(status, "PROC", tmp_path / "no-proc")
    monkeypatch.setenv("HOME", str(tmp_path))
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    for option, folder in (("--output-dir", "~/out"), ("--record", f"~/{record.relative_to(tmp_path)}"),
                           ("--launch-dir", "~")):
        assert status.main([option, folder, "--monitor", str(tmp_path / "monitor.yaml"), "--json"]) == 0
        payload = json.loads(capsys.readouterr().out)
        if option != "--launch-dir":
            assert (payload["state"], payload["record"]) == ("finished", str(record))
    assert status.main(["--output-dir", "~/none", "--monitor", str(tmp_path / "monitor.yaml")]) == 2
    assert f"{tmp_path}/none is not a folder" in capsys.readouterr().err
