# bioflux-agent-template 0.3.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Where a workflow run stands: steps, stages, the last finished jobs, and a stop or failure with the way on.

Reads a run record written by launch.py (launch.json, console.log with its "### bioflux attempt" lines,
status.txt), the run outcome table and this repository's tools/monitor.yaml. Without a record it reads the
newest Snakemake log under the launch folder instead (with --output-dir it leaves out a log whose jobs write
only into other folders, and one that says only that nothing was to be done), looks for your own Snakemake
processes working in that folder on this machine (Linux /proc), and says what it cannot see. It prints text, or
JSON with --json, and never writes or deletes anything. Standard library plus PyYAML.

A record tells only of its own run. When that run is not running, cannot_see says so if there is a sign of
another one: your own Snakemake process in its launch folder, or a lock folder with the command engine. The
last row of the outcome table can be another run's too: cannot_see then names it, and it is left out, except
for Snakemake's row about a failure or a stop beside a record without an exit line.

With launch.engine command in monitor.yaml the console is read with its step_lines patterns, and without
a record no process is looked for and no log is read: only the outcome table, the stage files and the lock
folders say something then, and a held lock folder outweighs the outcome table.

Usage: status.py (--record DIR | --output-dir DIR | --launch-dir DIR) [--monitor PATH] [--json]
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import pwd
import re
import shutil
import socket
import subprocess
import sys
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime, timedelta
from pathlib import Path

import yaml

TEMPLATE_VERSION = "0.3.0"
OUTCOME_COLUMNS = ("finished", "outcome", "failed_jobs", "job_logs", "snakemake_log")
OUTCOME_VALUES = ("success", "failure", "stopped")  # the values the outcome table's `outcome` column may hold
# Snakemake's lines when it is told to stop: on Ctrl-C (SIGINT), and on a plain kill (SIGTERM).
STOP_LINES = ("Terminating processes on user request", "Will exit after finishing currently running jobs")
NOTHING_TO_DO = "Nothing to be done"
UNLOCKED = "Unlocked working directory."  # the log of a snakemake --unlock says this
NOT_STARTED = "not_started.txt"  # in a run record: launch.py's one line about a start that failed
LINTED = ("Lints for ", "Congratulations, your workflow is in a good condition")  # how the log of a --lint begins
MISSING_OUTPUT = "output files are missing"  # the message of a job that ended well without its output
CUT_SHORT_OR_NOT = "cut short by the stop or failed by themselves"
LOGS_LOOKED_AT = 20  # without a record: how many of the newest Snakemake logs are looked at, at most
JOBS_NAMED = 5  # how many further failed jobs a problem's reason names, at most
TOLD_TO_STOP = (130, 143)  # a command's exit codes after Ctrl-C and after a plain kill, as a shell reports them
TAIL_BYTES = 2 * 1024 * 1024  # rule logs and extract files: only their last 2 MiB are read
DEGRADED_CANNOT_SEE = ["the console (banner and messages printed outside Snakemake's log)", "the exit code",
                       ("a run started on another host or by another user (only your own Snakemake processes on "
                        "this machine are seen)")]
COMMAND_CANNOT_SEE = ["the console", "the exit code",  # without a record, with the command engine
                      "whether a run is going (no process is looked for without a run record)"]
NO_LAUNCH_JSON = "launch.json of the run record (missing, empty or damaged: it names the run's screen session)"
NO_CONSOLE = "Look at the terminal the run was started in; no console was recorded"  # the way on in that case

_ANSI = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
_STAMP = re.compile(r"^\[(\w{3} \w{3} +\d{1,2} \d{2}:\d{2}:\d{2} \d{4})\]$")
_FINISHED = re.compile(r"^Finished jobid: (\d+) \(Rule: ([^)\s]+)\)")
_STEPS = re.compile(r"^(\d+) of (\d+) steps \([\d.]+%\) done")  # 0.4% and 99.8% in a large run
_TOTAL = re.compile(r"^total\s+(\d+)$")
_STATS_ROW = re.compile(r"^(\S+)\s+\d+$")
_ERROR = re.compile(r"^Error in (?:rule|group) (\S+):$")  # a group job: its name stands for the rule
# For each of STOP_LINES how the exception of a job ends that the same signal has ended, also as a shell reports it
_SIGNALLED = [re.compile(rf"died with <Signals\.{name}: \d+>\.$|returned non-zero exit status {status}\.$")
              for name, status in (("SIGINT", 130), ("SIGTERM", 143))]
_JOB_START = re.compile(r"^(?:local)?(?:rule|checkpoint) (\S+):$")
_RESTART = re.compile(r"^Trying to restart job (\d+)\.")
_MISSING_RULE = re.compile(r"^MissingOutputException in rule (\S+) in file ")  # no "Error in rule" block follows
_MISSING_JOB = re.compile(r"^Job (\d+)\s+completed successfully, but some output files are missing")
_WRITES = re.compile(r"^ {4}(?: {4})?(output|log|benchmark): (.+)$")  # in a job's block: the files it writes
_BLOCK_KEY = re.compile(r"^ {4}(jobid|message|log): ?(.*)$")
_LOG_SUFFIX = " (check log file(s) for error details)"
_ATTEMPT = re.compile(r"^### bioflux attempt (\d+)")
_STARTED = re.compile(r"^started (\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})(?:\s.*)?$")
_EXITED = re.compile(r"^exit (\d+) (\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})(?:\s.*)?$")
_HOSTNAME = re.compile(r"^hostname: (\S+)$")  # in a record's host.txt
_WILDCARD = re.compile(r"\{\w+\}")
_ROW_LEVEL = re.compile(r" \(level=([^)]+)\)$")  # an outcome row's failed step, as a command writes it
_LOG_NAME = re.compile(r"^(\d{4}-\d{2}-\d{2})T(\d{2})(\d{2})(\d{2})")
# What `screen -ls` prints when it could look: a session, or how many sockets there are ("room": its nethack texts).
_SCREEN_ANSWER = re.compile(r"^[ \t]*\d+\.\S|No Sockets found|\bSockets? in |This room is empty", re.MULTILINE)


@dataclass
class ErrorBlock:
    rule: str
    jobid: int | None
    logs: list[str]
    message: str | None


@dataclass
class ConsoleSummary:
    total_steps: int | None
    done_steps: int | None
    finished: list[tuple[str, int | None, str | None]]
    errors: list[ErrorBlock]
    exiting_failed: bool
    complete_100: bool
    nothing_to_do: bool
    lines: list[str]
    scheduled: set[str] | None = None  # the rules in the Job stats table, None when no row of one was read
    told_to_stop: bool = False  # Snakemake printed one of STOP_LINES, or the command's own stopped line
    started: set[str] = field(default_factory=set)  # step lines only: the steps that started
    current: dict | None = None  # step lines only: {"step", "level"} of the step under way
    level: str | None = None  # step lines only: the last level line's level
    level_finished: set[str] = field(default_factory=set)  # step lines only: the steps finished since that line
    failed_last: bool = False  # step lines only: no step or level started after the last failed step


@dataclass
class Attempt:
    started: str
    exit: int | None
    ended: str | None


# ------------------------------------------------------------------ monitor.yaml

def load_monitor(path: Path) -> dict:
    """Read and check monitor.yaml. A ValueError names the first missing or wrong key by its path."""
    path = Path(path)
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise ValueError(f"{path} cannot be read: {exc.strerror or exc}") from exc
    except yaml.YAMLError as exc:
        raise ValueError(f"{path} is not valid YAML: {exc}") from exc
    try:
        _check_monitor(data)
    except ValueError as exc:
        raise ValueError(f"{path}: {exc}") from None
    return data


def _value(node: dict, key: str, label: str):
    if node.get(key) is None:
        raise ValueError(f"{label} is missing")
    return node[key]


def _text(node: dict, key: str, label: str) -> str:
    value = _value(node, key, label)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be non-empty text")
    return value


def _mapping(value, label: str) -> dict:
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be a mapping")  # noqa: TRY004 (load_monitor raises ValueError)
    return value


def _list(node: dict, key: str, label: str) -> list:
    if key not in node:
        raise ValueError(f"{label} is missing")
    if node[key] is None:
        node[key] = []
    if not isinstance(node[key], list):
        raise ValueError(f"{label} must be a list")  # noqa: TRY004 (load_monitor raises ValueError)
    return node[key]


def _regex(value, label: str, groups: int | None = None) -> None:
    try:
        compiled = re.compile(value)
    except (re.error, TypeError) as exc:
        raise ValueError(f"{label} is not a valid regex: {exc}") from None
    if groups is not None and compiled.groups != groups:
        raise ValueError(f"{label} must have exactly {groups} capture group")


def _where(entry: dict, label: str) -> None:
    if entry["where"] not in ("console", "rule_log"):
        raise ValueError(f"{label}.where must be console or rule_log")


def _runs_command(monitor: dict) -> bool:
    """Whether the monitor file's engine is a command; a file that names none is Snakemake's."""
    return monitor["launch"].get("engine") == "command"


def _check_command_engine(data: dict, launch: dict) -> None:
    """Check what only the command engine reads: the command, the lock folders and the step_lines patterns.
    Snakemake's own launch keys must be absent."""
    for key in ("snakefile", "cores_key", "sdm", "exclusive_until_rule"):
        if launch.get(key) is not None:
            raise ValueError(f"launch.{key} must be absent with engine command")
    command = _value(launch, "command", "launch.command")
    if not isinstance(command, list) or not all(isinstance(word, str) and word.strip() for word in command):
        raise ValueError("launch.command must be a list of words (non-empty text)")
    if sum(word.count("{config}") for word in command) != 1:
        raise ValueError("launch.command must hold {config} exactly once")
    lock = launch.setdefault("lock_glob", None)  # optional: a run's lock folders under the output folder
    if lock is not None:
        if not isinstance(lock, str) or not lock.strip() or lock.startswith("/") or ".." in Path(lock).parts:
            raise ValueError("launch.lock_glob must be a glob under the output folder (relative, without '..'), "
                             "or absent")
        try:
            next(Path(os.devnull).glob(lock), None)  # no folder there, so only the pattern is read
        except (ValueError, IndexError, AttributeError):  # "**x", "." or "./" raise one, by Python version
            raise ValueError(f"launch.lock_glob is not a pattern Path.glob can use: {lock!r}") from None
    steps = _mapping(_value(data, "step_lines", "step_lines"), "step_lines")
    for key in ("started", "finished", "failed", "log"):
        _regex(_text(steps, key, f"step_lines.{key}"), f"step_lines.{key}", groups=1)
    for key, groups in (("level", 1), ("stopped", None)):  # optional
        if steps.setdefault(key, None) is not None:
            _regex(_text(steps, key, f"step_lines.{key}"), f"step_lines.{key}", groups)


def _check_monitor(data) -> None:
    _mapping(data, "the file")
    for key in ("template_version", "workflow", "outcome_file"):
        _text(data, key, key)
    launch = _mapping(_value(data, "launch", "launch"), "launch")
    _text(launch, "output_dir_key", "launch.output_dir_key")
    if launch.get("engine") is None:
        launch["engine"] = "snakemake"
    if launch["engine"] == "snakemake":
        _text(launch, "snakefile", "launch.snakefile")
    elif launch["engine"] == "command":
        _check_command_engine(data, launch)
    else:
        raise ValueError("launch.engine must be snakemake or command")
    for key in ("cores_key", "sdm", "exclusive_until_rule", "cleaned_marker"):
        if launch.setdefault(key, None) is not None:
            _text(launch, key, f"launch.{key}")
    limit = launch.setdefault("tmpdir_max_length", None)
    if limit is not None and (isinstance(limit, bool) or not isinstance(limit, int) or limit < 1):
        raise ValueError("launch.tmpdir_max_length must be a positive whole number or null")
    keys = launch.get("input_dir_keys")  # optional: dotted keys of input folders or files in the run config
    launch["input_dir_keys"] = keys = [] if keys is None else keys
    if not isinstance(keys, list) or not all(isinstance(key, str) and key.strip() for key in keys):
        raise ValueError("launch.input_dir_keys must be a list of dotted config keys (text), or absent")
    scripts = data.get("cleanup_scripts")  # optional in a filled 0.1.0 file: None means "not declared"
    data["cleanup_scripts"] = scripts
    if scripts is not None and (not isinstance(scripts, list)
                                or not all(isinstance(name, str) and name.strip() for name in scripts)):
        raise ValueError("cleanup_scripts must be a list of script names (text); [] when the workflow has none")
    files = data.get("run_files")  # optional in a filled 0.1.0 file: None means "not declared"
    data["run_files"] = files
    if files is not None and (not isinstance(files, list) or not all(
            isinstance(name, str) and name.strip() and not name.startswith("/") and ".." not in Path(name).parts
            for name in files)):
        raise ValueError("run_files must list repository paths (relative, without '..'); [] when the skills write none")
    stages = _list(data, "stages", "stages")
    if not stages:
        raise ValueError("stages must list at least one stage")
    for i, stage in enumerate(stages):
        label = f"stages[{i}]"
        _mapping(stage, label)
        _text(stage, "name", f"{label}.name")
        if _text(stage, "done_when", f"{label}.done_when").startswith("/"):
            raise ValueError(f"{label}.done_when must be relative to the output folder")
        if stage.setdefault("finished_rule", None) is not None:
            _text(stage, "finished_rule", f"{label}.finished_rule")
        when = stage.get("when")  # optional: the stage applies only when the run config holds one of these values
        if "when" in stage and not (
                isinstance(when, dict) and isinstance(when.get("key"), str) and when["key"].strip()
                and isinstance(when.get("in"), list) and when["in"]
                and all(isinstance(v, (str, int, float, bool)) for v in when["in"])):
            raise ValueError(f"{label}.when must be {{key: <dotted config key>, in: [values]}}")
        stage.setdefault("extract", [])
        for j, entry in enumerate(_list(stage, "extract", f"{label}.extract")):
            where = f"{label}.extract[{j}]"
            _mapping(entry, where)
            for key in ("label", "file", "regex"):
                _text(entry, key, f"{where}.{key}")
            _regex(entry["regex"], f"{where}.regex", groups=1)
    for i, stop in enumerate(_list(data, "stops", "stops")):
        label = f"stops[{i}]"
        _mapping(stop, label)
        for key in ("rule", "match", "where", "reason", "way_on"):
            _text(stop, key, f"{label}.{key}")
        _regex(stop["match"], f"{label}.match")
        _where(stop, label)
    for i, failure in enumerate(_list(data, "failures", "failures")):
        label = f"failures[{i}]"
        _mapping(failure, label)
        for key in ("match", "where", "cause", "fix"):
            _text(failure, key, f"{label}.{key}")
        _regex(failure["match"], f"{label}.match")
        _where(failure, label)
    for i, pattern in enumerate(_list(data, "benign", "benign")):
        _regex(pattern, f"benign[{i}]")


# ----------------------------------------------------------------- the console

def _clean(line: str) -> str:
    return _ANSI.sub("", line).rstrip()


def _read_block_key(block: ErrorBlock, key: str, value: str) -> None:
    value = value.strip()
    if key == "jobid":
        block.jobid = int(value) if value.isdigit() else None
    elif key == "message":
        block.message = None if value in ("", "None") else value
    else:
        block.logs = [part.strip() for part in value.removesuffix(_LOG_SUFFIX).split(", ") if part.strip()]


def _moment(line: str) -> datetime | None:
    """The time of a console line that gives only the time, as Snakemake prints it above what it reports."""
    try:
        return datetime.strptime(line, "[%a %b %d %H:%M:%S %Y]") if _STAMP.match(line) else None
    except ValueError:
        return None


def parse_console(lines: list[str]) -> ConsoleSummary:
    """Summarize Snakemake console lines. CRLF endings are fine; a truncated last line matches nothing.

    errors holds the jobs that failed for good, each once: a failed try that Snakemake starts again is left out. A
    job that did not write its output has MISSING_OUTPUT as its message, and the logs that its start block names."""
    summary = ConsoleSummary(None, None, [], [], False, False, False, [_clean(line) for line in lines])
    stamp = block = stats_total = None
    begun: list[ErrorBlock] = []  # every job's start block, read only for its jobid and logs
    in_stats = False
    for line in summary.lines:
        if block is not None:
            if not line or line[0] in " \t":  # still inside the block (an error's shell part may hold blank lines)
                if key := _BLOCK_KEY.match(line):
                    _read_block_key(block, *key.groups())
                continue
            block = None
        if line == "Job stats:":
            in_stats = True
            continue
        if in_stats:
            total = _TOTAL.match(line)
            if total:
                stats_total = int(total.group(1))
            elif row := _STATS_ROW.match(line):
                summary.scheduled = summary.scheduled or set()  # a table without readable rows stays None
                summary.scheduled.add(row.group(1))
            in_stats = bool(line) and not total
        if match := _STAMP.match(line):
            stamp = match.group(1)
        elif match := _FINISHED.match(line):
            summary.finished.append((match.group(2), int(match.group(1)), stamp))
        elif match := _STEPS.match(line):
            summary.done_steps, summary.total_steps = int(match.group(1)), int(match.group(2))
            summary.complete_100 = summary.complete_100 or summary.done_steps == summary.total_steps
        elif match := _ERROR.match(line):
            block = ErrorBlock(match.group(1), None, [], None)
            summary.errors.append(block)
        elif match := _JOB_START.match(line):
            block = ErrorBlock(match.group(1), None, [], None)
            begun.append(block)
        elif match := _RESTART.match(line):
            summary.errors = [error for error in summary.errors if error.jobid != int(match.group(1))]
        elif match := _MISSING_RULE.match(line):
            summary.errors.append(ErrorBlock(match.group(1), None, [], MISSING_OUTPUT))
        elif match := _MISSING_JOB.match(line):
            if summary.errors and summary.errors[-1].message == MISSING_OUTPUT:
                jobid = summary.errors[-1].jobid = int(match.group(1))
                summary.errors[-1].logs = next((job.logs for job in reversed(begun) if job.jobid == jobid), [])
        elif line.startswith("Exiting because a job execution failed"):
            summary.exiting_failed = True
        elif line.startswith(STOP_LINES):
            summary.told_to_stop = True
        elif line.startswith(NOTHING_TO_DO):
            summary.nothing_to_do = True
    # Snakemake 9.14 prints the errors once more at the end of a run that failed
    first = {error.jobid: error for error in reversed(summary.errors)}
    summary.errors = [error for error in summary.errors if error.jobid is None or error is first[error.jobid]]
    if summary.total_steps is None and stats_total is not None:
        summary.total_steps, summary.done_steps = stats_total, 0  # Job stats printed, no job finished yet
    return summary


def _before_the_stop(summary: ConsoleSummary) -> ConsoleSummary:
    """A Snakemake console up to where the stop begins, empty without one of STOP_LINES. The jobs that failed there
    failed by themselves; those after it may have been cut short by the stop. With several jobs at work, Snakemake
    can print the error of a job that the stop ended before it prints the line. So the stop begins at the first line
    above it that says that the signal ended a job, or that has the time of the first time below it, to a second."""
    lines = summary.lines
    end, signalled = next(((i, _SIGNALLED[n]) for i, line in enumerate(lines) for n, stop in enumerate(STOP_LINES)
                           if line.startswith(stop)), (0, None))
    stop = next(filter(None, map(_moment, lines[end:])), None) if end else None
    for i, line in enumerate(lines[:end]):
        moment = _moment(line) if stop else None
        if signalled.search(line) or (moment and abs(stop - moment) <= timedelta(seconds=1)):
            end = i
            break
    return parse_console(lines[:end])


def parse_step_lines(lines: list[str], patterns: dict) -> ConsoleSummary:
    """Summarize the console of a command-engine run with monitor.yaml's step_lines patterns.

    A finished step has no jobid and no time. A failed step is an ErrorBlock with the step as its rule,
    "level <name>" as its message when a level line came before, and as its log the log line that follows
    it before the next step or level. A step is under way from its started line to its end. Without a level
    line, level_finished holds every finished step.
    """
    regex = {key: re.compile(patterns[key]) for key in ("started", "finished", "failed", "log", "level", "stopped")
             if patterns.get(key)}
    summary = ConsoleSummary(None, None, [], [], False, False, False, [_clean(line) for line in lines])
    step = level = failed = None
    for line in summary.lines:
        if "stopped" in regex and regex["stopped"].search(line):
            summary.told_to_stop = True
        if match := regex["started"].search(line):
            step, failed = match.group(1), None
            summary.started.add(step)
        elif match := regex["finished"].search(line):
            summary.finished.append((match.group(1), None, None))
            summary.level_finished.add(match.group(1))
            step = None
        elif match := regex["failed"].search(line):
            failed = ErrorBlock(match.group(1), None, [], f"level {level}" if level else None)
            summary.errors.append(failed)
            step = None
        elif failed is not None and (match := regex["log"].search(line)):
            failed.logs.append(match.group(1).strip())
        elif "level" in regex and (match := regex["level"].search(line)):
            step, level, failed = None, match.group(1), None
            summary.level_finished = set()
    summary.current, summary.level = {"step": step, "level": level} if step else None, level
    summary.failed_last = failed is not None
    return summary


def _parse_run_console(monitor: dict, lines: list[str]) -> ConsoleSummary:
    """One attempt's console, read as the monitor file's engine writes it."""
    return parse_step_lines(lines, monitor["step_lines"]) if _runs_command(monitor) else parse_console(lines)


def split_attempts(lines: list[str]) -> list[list[str]]:
    """Split a console at launch.py's '### bioflux attempt' lines, else at Snakemake's 'Building DAG' lines."""
    marked = any(_clean(line).startswith("### bioflux attempt") for line in lines)

    def opens_section(line: str) -> bool:
        text = _clean(line)
        return text.startswith("### bioflux attempt") if marked else text.strip() == "Building DAG of jobs..."

    sections: list[list[str]] = [[]]
    seen = False
    for line in lines:
        if opens_section(line):
            if seen:
                sections.append([])
            seen = True  # the text before the first separator stays in the first section
        sections[-1].append(line)
    return sections


# ------------------------------------------------------------ the other records

def read_status(path: Path) -> list[Attempt]:
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    attempts: list[Attempt] = []
    for line in text.splitlines():
        line = line.strip()
        if match := _STARTED.match(line):
            attempts.append(Attempt(match.group(1), None, None))
        elif (match := _EXITED.match(line)) and attempts and attempts[-1].exit is None:
            attempts[-1].exit, attempts[-1].ended = int(match.group(1)), match.group(2)
    return attempts


def _cell_list(text: str) -> list[str]:
    return [part.strip() for part in text.split(";") if part.strip() and part.strip() != "-"]


def read_outcome(output_dir: Path, monitor: dict) -> dict | None:
    """The last row of the run outcome table, or None when the table is missing, unreadable or has no usable row.

    The table is tab-separated: a header line naming the columns in OUTCOME_COLUMNS, then one row per
    Snakemake start that ran jobs, the latest last. A cell holding "-" is empty; several jobs or logs in one
    cell are separated by ";". The outcome is one of OUTCOME_VALUES; any other value makes the row unusable.
    BacFlux v2.3.0 and FunFlux v2.2 write it (templates/run-outcome/README.md).
    """
    try:
        text = (Path(output_dir) / monitor["outcome_file"]).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    rows = [line.split("\t") for line in text.splitlines() if line.strip()]
    if len(rows) < 2 or not set(OUTCOME_COLUMNS) <= set(rows[0]) or len(rows[-1]) < len(rows[0]):
        return None  # no row yet, not the table, or a last row cut off while it was written
    row = dict(zip(rows[0], rows[-1]))
    if row["outcome"] not in OUTCOME_VALUES:
        return None
    snakemake_log = row["snakemake_log"].strip()
    return {"finished": row["finished"].strip(), "outcome": row["outcome"],
            "failed_jobs": _cell_list(row["failed_jobs"]), "job_logs": _cell_list(row["job_logs"]),
            "snakemake_log": snakemake_log if snakemake_log not in ("", "-") else None}


def lock_folders(pattern: str | None, output_dir: Path) -> list[Path]:
    """The folders under output_dir that match a command workflow's launch.lock_glob. A file is no lock."""
    return sorted(path for path in Path(output_dir).glob(pattern) if path.is_dir()) if pattern else []


def screen_listing() -> str | None:
    """The output of `screen -ls`, empty when screen is not installed. None when it gave no answer: it took too
    long, or it printed why it could not look, as for a socket folder it may not read. screen prints that where
    it prints the list, and exits non-zero in every case, so only the text tells."""
    try:
        proc = subprocess.run(["screen", "-ls"], capture_output=True, text=True, timeout=10, check=False)
    except OSError:
        return "" if shutil.which("screen") is None else None
    except (ValueError, subprocess.SubprocessError):
        return None
    if _SCREEN_ANSWER.search(proc.stdout) or not (proc.stdout + (proc.stderr or "")).strip():
        return proc.stdout
    return None


def _listed(session: str, listing: str) -> bool:
    """Whether a listing has a living session of this name. A killed one stays listed as (Dead ???)."""
    return re.search(rf"^[ \t]*\d+\.{re.escape(session)}(?=\s)(?!.*\(Dead)", listing, re.MULTILINE) is not None


def screen_alive(session: str, listing: str | None = None) -> bool:
    """Whether a screen session is alive; pass a listing to check several sessions with one `screen -ls`. False
    also when screen gave no answer: ask screen_listing where that makes a difference."""
    return _listed(session, (screen_listing() or "") if listing is None else listing)


def screen_installed() -> bool:
    return shutil.which("screen") is not None


def this_host() -> str:
    return socket.gethostname()


def user_name(uid: int) -> str:
    """A user's name, or "uid <number>" when this machine has none for it."""
    try:
        return pwd.getpwuid(uid).pw_name
    except (KeyError, OverflowError):
        return f"uid {uid}"


def _recorded_uid(record: Path, info: dict) -> int | None:
    """Who started a record's newest attempt. A record without a uid (of launch.py before 0.3.0) is its file's
    owner's; the folder's owner stands in for a launch.json that is not written yet or cannot be reached."""
    uid = info.get("uid")
    if isinstance(uid, int) and not isinstance(uid, bool):
        return uid
    for path in (record / "launch.json", record):
        try:
            return path.stat().st_uid
        except OSError:
            continue
    return None


def recorded_host(record: Path, info: dict) -> str | None:
    """The host a record's run was started on: as its launch.json (info) names it, else the hostname line of
    host.txt, for a launch.json that is missing or damaged; its last one, since a resume on another host adds that
    host's lines. None when neither names one."""
    host = info.get("host")
    if isinstance(host, str) and host:
        return host
    named = [match[1] for line in _read_lines(Path(record) / "host.txt") if (match := _HOSTNAME.match(line))]
    return named[-1] if named else None


def started_elsewhere(record: Path, info: dict) -> tuple[str, str] | None:
    """Where a record's run was started, when its screen session and processes cannot be seen from here:
    ("host", its name) on another host, ("user", their name) by another user of this one, else None. info is
    the record's launch.json; a record that names no host counts as this host's."""
    host = recorded_host(record, info)
    if host and host != this_host():
        return "host", host
    uid = _recorded_uid(Path(record), info)
    return ("user", user_name(uid)) if uid is not None and uid != os.getuid() else None


def _same_folder(a: str, b: str) -> bool:
    return bool(a) and bool(b) and Path(a).resolve() == Path(b).resolve()


PROC = Path("/proc")


def _is_snakemake(words: list[bytes]) -> bool:
    """Whether a command line is snakemake, or python running it (-m snakemake, or the snakemake script)."""
    words = [word for word in words if word]
    if not words:
        return False
    program = os.path.basename(words[0])
    if program == b"snakemake":
        return True
    if not program.startswith(b"python"):
        return False
    if b"-m" in words[1:-1] and words[words.index(b"-m") + 1] == b"snakemake":
        return True
    return len(words) > 1 and os.path.basename(words[1]) == b"snakemake"


def live_snakemake_pids(launch_dir: Path) -> list[int]:
    """PIDs of your own Snakemake processes whose working folder is launch_dir (Linux /proc; [] elsewhere).

    Other users' processes are skipped, never counted and never named."""
    if not PROC.is_dir():
        return []
    found = []
    for entry in PROC.iterdir():
        if not entry.name.isdigit() or int(entry.name) == os.getpid():
            continue
        try:
            if entry.stat().st_uid != os.getuid():
                continue
            if not _is_snakemake((entry / "cmdline").read_bytes().split(b"\0")):
                continue
            cwd = os.readlink(entry / "cwd")
        except OSError:
            continue  # unreadable, or a process that has just exited
        if _same_folder(cwd, str(launch_dir)):
            found.append(int(entry.name))
    return sorted(found)


def _elapsed(attempt: Attempt) -> int | None:
    """Whole seconds from an attempt's start to its exit; None while it runs or when a time is unreadable."""
    if not attempt.ended:
        return None
    try:
        seconds = (datetime.strptime(attempt.ended, "%Y-%m-%d %H:%M:%S")
                   - datetime.strptime(attempt.started, "%Y-%m-%d %H:%M:%S")).total_seconds()
    except ValueError:
        return None
    return int(seconds) if seconds >= 0 else None  # a clock set back gives no usable figure


def _clock(seconds: int) -> str:
    return f"{seconds // 3600}:{seconds % 3600 // 60:02d}:{seconds % 60:02d}"


def _tail(path: Path, limit: int = TAIL_BYTES) -> str:
    try:
        with open(path, "rb") as handle:
            handle.seek(max(0, handle.seek(0, 2) - limit))
            return handle.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def _read_lines(path: Path | None) -> list[str]:
    if path is None:
        return []
    try:
        return Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []


def _read_json(path: Path) -> dict:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


# ---------------------------------------------------------------------- stages

def _found(matches: list[Path], output_dir: Path, pattern: str) -> str:
    if len(matches) == 1:
        return f"{matches[0].relative_to(output_dir).as_posix()} exists"
    return f"{len(matches)} paths match {pattern}"


def _extract(entries: list[dict], output_dir: Path) -> dict:
    values = {}
    for entry in entries:
        match = re.search(entry["regex"], _tail(Path(output_dir) / entry["file"]), re.MULTILINE)
        if match:
            values[entry["label"]] = match.group(1)
    return values


def _epoch(started: str) -> float | None:
    """A start line's local time in seconds since 1970, None when there is no such time."""
    try:
        return datetime.strptime(started, "%Y-%m-%d %H:%M:%S").timestamp()
    except (ValueError, OverflowError, OSError):
        return None


def _this_runs_files(matches: list[Path], run_start: float | None) -> tuple[list[Path], bool]:
    """The files last written since the run started, and False; all of them and True when every one is older.
    Compared in whole seconds, since a start line has no fractions. Without a start no file is older."""
    if run_start is None:
        return matches, False

    def is_new(path: Path) -> bool:
        try:
            return int(path.stat().st_mtime) >= run_start
        except OSError:  # gone since it was listed, or a link to nothing
            return False

    new = [path for path in matches if is_new(path)]
    return new or matches, bool(matches) and not new


def _why_pending(rule: str | None, summary: ConsoleSummary | None, older: bool) -> str | None:
    """Why a stage's file does not make it done in a command run that is not finished: the file is older than
    the run, or the step finished only in an earlier level. None when neither holds."""
    if older:
        return ", but from before this run"
    finished = summary is not None and any(step == rule for step, _, _ in summary.finished)
    if finished and summary.level is not None and rule not in summary.level_finished:
        return f"; step {rule} not finished for level {summary.level}"
    return None


def _level_glob(level: str) -> str:
    """A glob for a level's name in upper or lower case, since file names may not spell it as the console does."""
    return "".join(f"[{char.lower()}{char.upper()}]" if char.isalpha() else glob.escape(char) for char in level)


def stage_states(monitor: dict, output_dir: Path, summary: ConsoleSummary | None,
                 run_state: str | None = None, run_start: float | None = None,
                 row_says_finished: bool = False) -> list[dict]:
    """Each stage done, failed or pending.

    A stage is done when its file exists and, given a console, its rule finished. Its file counts as
    output from an earlier run, and the stage as done, when its rule did not finish in this run but
    (a) the run is finished, or (b) its rule is not in this run's Job stats table (Snakemake did not
    schedule it) and the run has ended: stopped, failed or interrupted. Case (b) never applies while
    the run is running or unknown, since a checkpoint can still schedule the rule without printing a
    new table; nor without a run_state, nor when no row of the table could be read.

    With the command engine a stage's rule is a step: one that failed shows failed even when an earlier
    level finished it, without a console no step's file makes its stage done (but see row_says_finished),
    and (b) does not exist.
    When the console names a level, the stages of a run that is not finished are those of the last level
    named, and the evidence of a done stage names it: a step that finished only in an earlier level leaves its
    stage pending. Once the step has finished in this level, {level} in done_when stands for this level alone,
    so an earlier level's report does not count for one still being built. Pending too are files older than
    run_start, the start of the record's first attempt in seconds since 1970; in a finished run they count
    as output from an earlier run. row_says_finished: there is no record and the outcome table's row says
    success, so every stage whose file exists is done. Only the command engine's caller gives these two.
    """
    command = _runs_command(monitor)
    word = "step" if command else "rule"
    output_dir = Path(output_dir)
    finished = {rule for rule, _, _ in summary.finished} if summary else set()
    failed: dict[str, ErrorBlock] = {}
    for block in summary.errors if summary else []:
        failed.setdefault(block.rule, block)
    ended = summary is not None and run_state not in (None, "running", "unknown")
    table = summary.scheduled if ended else None  # case (b) reads it only once the run has ended
    level = summary.level if command and summary and run_state != "finished" else None
    states = []
    for stage in monitor["stages"]:
        pattern, rule = stage["done_when"], stage.get("finished_rule")
        wanted = pattern
        if level and (rule is None or rule in summary.level_finished):
            wanted, pattern = (pattern.replace("{level}", name) for name in (_level_glob(level), level))
        matches, older = _this_runs_files(sorted(output_dir.glob(_WILDCARD.sub("*", wanted))), run_start)
        values: dict = {}
        # a step needs a console that shows it finished; a Snakemake rule without a log goes by its file
        finish_shown = rule is None or rule in finished or (summary is None and not command)
        waits = _why_pending(rule, summary, older) if command and run_state != "finished" else None
        if matches and row_says_finished:
            state, evidence = "done", _found(matches, output_dir, pattern) + "; the outcome table says the run finished"
            values = _extract(stage.get("extract") or [], output_dir)
        elif matches and finish_shown and not waits and not (command and rule in failed):
            state = "done"
            shown = f"; {word} {rule} finished" if rule and summary else ""
            if shown and level:  # a stage without a step belongs to no level
                shown = f"; level {level}{shown}"
            evidence = _found(matches, output_dir, pattern) + ("; output from an earlier run" if older else shown)
            values = _extract(stage.get("extract") or [], output_dir)
        elif rule is not None and rule in failed:
            state = "failed"
            jobid = failed[rule].jobid
            detail = failed[rule].message if command else (None if jobid is None else f"jobid {jobid}")
            evidence = f"{word} {rule} failed" + (f" ({detail})" if detail else "")
        elif matches and summary is not None and (run_state == "finished" or (table is not None and rule not in table)):
            state, evidence = "done", _found(matches, output_dir, pattern) + "; output from an earlier run"
            values = _extract(stage.get("extract") or [], output_dir)
        elif matches and waits:
            state, evidence = "pending", _found(matches, output_dir, pattern) + waits
        elif matches:
            lack = (f"{word} {rule} has not finished" if summary
                    else f"there is no console to show {word} {rule} finished")
            state, evidence = "pending", _found(matches, output_dir, pattern) + f", but {lack}"
        else:
            state, evidence = "pending", f"nothing matches {pattern} yet"
        states.append({"name": stage["name"], "state": state, "evidence": evidence, "values": values})
    return states


# -------------------------------------------------------------------- problems

def _problem(kind: str, rule: str | None, logs: list[str], reason: str, next_step: str) -> dict:
    return {"kind": kind, "rule": rule, "logs": logs, "reason": reason, "next_step": next_step}


class _Evidence:
    """Console lines and rule logs without the benign lines, for matching monitor.yaml's stops and failures.
    With read_logs False (a command run without a record) the logs are only named, never opened."""

    def __init__(self, monitor: dict, lines: list[str], launch_dir: Path | None, read_logs: bool = True):
        self.monitor = monitor
        self.command = _runs_command(monitor)
        self.read_logs = read_logs
        self.launch_dir = launch_dir
        self.benign = [re.compile(pattern) for pattern in monitor.get("benign") or []]
        self.console = self._kept(lines)
        self._log_lines: dict[str, list[str]] = {}
        self.reported: ErrorBlock | None = None  # the failed job that the last stop or failure belongs to

    def _kept(self, lines: list[str]) -> list[str]:
        return [line for line in lines if not any(pattern.search(line) for pattern in self.benign)]

    def logs(self, block: ErrorBlock) -> list[str]:
        """The block's logs, relative ones resolved against the launch folder."""
        if self.launch_dir is None:
            return list(block.logs)
        return [log if Path(log).is_absolute() else str(Path(self.launch_dir) / log) for log in block.logs]

    def hit(self, pattern: str, block: ErrorBlock | None = None) -> bool:
        """Whether the pattern matches a console line, or with a block, a line of the block's rule logs."""
        if block is None:
            lines = self.console
        else:
            lines = []
            for log in self.logs(block) if self.read_logs else []:
                if log not in self._log_lines:
                    self._log_lines[log] = self._kept(_tail(Path(log)).splitlines())
                lines += self._log_lines[log]
        compiled = re.compile(pattern)
        return any(compiled.search(line) for line in lines)

    def _named(self, reason: str, block: ErrorBlock | None) -> str:
        """The reason, naming a command run's level, which the failed step's ErrorBlock holds as its message."""
        return f"{reason} ({block.message})" if self.command and block and block.message else reason

    def stop(self, blocks: list[ErrorBlock]) -> dict | None:
        for stop in self.monitor.get("stops") or []:
            if stop["where"] == "console":
                if not self.hit(stop["match"]):
                    continue
                block = next((candidate for candidate in blocks if candidate.rule == stop["rule"]), None)
            else:
                block = next((candidate for candidate in blocks if self.hit(stop["match"], candidate)), None)
                if block is None:
                    continue
            self.reported = block
            logs = self.logs(block) if block else []
            return _problem("deliberate_stop", stop["rule"], logs, self._named(stop["reason"], block), stop["way_on"])
        return None

    def failure(self, blocks: list[ErrorBlock], at_the_end: ErrorBlock | None = None) -> dict | None:
        """A known failure, else the first failed job. at_the_end is what a console line's failure belongs to
        when nothing failed by name: a program killed from outside prints no failed line."""
        for failure in self.monitor.get("failures") or []:
            if failure["where"] == "console":
                if not self.hit(failure["match"]):
                    continue
                block = blocks[0] if blocks else at_the_end
            else:
                block = next((candidate for candidate in blocks if self.hit(failure["match"], candidate)), None)
                if block is None:
                    continue
            self.reported = block
            rule, logs = (block.rule, self.logs(block)) if block else (None, [])
            return _problem("known_failure", rule, logs, self._named(failure["cause"], block), failure["fix"])
        if not blocks:
            return None
        self.reported = blocks[0]
        logs = self.logs(blocks[0])
        what, log = ("step", "step's output file") if self.command else ("job", "rule log")
        no_log = "Read the console around the error" if self.read_logs else NO_CONSOLE
        why = f": {MISSING_OUTPUT}" if not self.command and blocks[0].message == MISSING_OUTPUT else ""
        return _problem("failure", blocks[0].rule, logs, self._named(f"the {what} failed{why}", blocks[0]),
                        f"Read the {log} named above" if logs else no_log)

    def named(self, blocks: list[ErrorBlock]) -> str:
        """Failed jobs of a Snakemake run in one line, with their jobids and logs: at most JOBS_NAMED of them."""
        named = []
        for block in blocks[:JOBS_NAMED]:
            facts = [] if block.jobid is None else [f"jobid {block.jobid}"]
            facts += [MISSING_OUTPUT] if block.message == MISSING_OUTPUT else []
            facts += self.logs(block)
            named.append(block.rule + (f" ({', '.join(facts)})" if facts else ""))
        if len(blocks) > JOBS_NAMED:
            named.append(f"and {len(blocks) - JOBS_NAMED} more")
        return ", ".join(named)

    def with_the_others(self, problem: dict | None, blocks: list[ErrorBlock]) -> dict | None:
        """A Snakemake run's problem, with the failed jobs of blocks that it does not report added to its reason:
        launch.py runs Snakemake with --keep-going, so one run can have several."""
        mine = self.reported
        others = [block for block in blocks if mine is None or (
            block is not mine and (block.jobid is None or block.jobid != mine.jobid))]
        if problem is None or not others:
            return problem
        return dict(problem, reason=f"{problem['reason']}; {len(others)} more {'job' if len(others) == 1 else 'jobs'} "
                                    f"failed: {self.named(others)}",
                    next_step=f"{problem['next_step'].rstrip('.')}. Other jobs failed as well (see the reason): "
                              "settle those too before the run goes on.")


def _step_under_way(summary: ConsoleSummary | None) -> ErrorBlock | None:
    """The step that a command run's console ends inside, None when it ends elsewhere."""
    if summary is None or not summary.current:
        return None
    level = summary.current["level"]
    return ErrorBlock(summary.current["step"], None, [], f"level {level}" if level else None)


def _last_step(summary: ConsoleSummary | None, outcome: dict | None) -> ErrorBlock | None:
    """The step that a command run's console ends inside, else the one its outcome row names."""
    if under_way := _step_under_way(summary):
        return under_way
    return next(iter(_row_blocks(outcome, summary)), None) if outcome else None


def match_problem(monitor: dict, summary: ConsoleSummary, launch_dir: Path | None,
                  outcome: dict | None = None) -> dict | None:
    """A deliberate stop, else a known failure, else the first failed job; None when nothing failed. The
    outcome row, when it is this run's, names a command run's step if the console does not. With Snakemake the
    reason names the other failed jobs too: of a run that was told to stop, those that failed before that."""
    evidence = _Evidence(monitor, summary.lines, launch_dir)
    at_the_end = _last_step(summary, outcome) if evidence.command else None
    problem = evidence.stop(summary.errors) or evidence.failure(summary.errors, at_the_end)
    if evidence.command:
        return problem
    failed = summary.errors
    if summary.told_to_stop:
        before = _before_the_stop(summary).errors
        failed = [block for block in failed if block in before]
    return evidence.with_the_others(problem, failed)


def _is_stop(problem: dict | None) -> bool:
    return problem is not None and problem["kind"] == "deliberate_stop"


def _outcome_blocks(outcome: dict) -> list[ErrorBlock]:
    """The failed jobs of an outcome row ("rule (wildcards)", or "step (level=<name>)" for a command). The row
    puts the logs of all its jobs in one cell, so they go with a job only when it is the only one."""
    jobs = outcome["failed_jobs"]
    logs = outcome["job_logs"] if len(jobs) == 1 else []
    blocks = []
    for job in jobs:
        level = _ROW_LEVEL.search(job)
        blocks.append(ErrorBlock(job.split(" (", 1)[0], None, list(logs), f"level {level[1]}" if level else None))
    return blocks


def _row_blocks(outcome: dict, summary: ConsoleSummary | None) -> list[ErrorBlock]:
    """The outcome row's failed jobs, or none when a command run's console ends inside another step or in
    another level: a run's own row names where it ended, so such a row is another run's. Letter case is no
    difference."""
    blocks = _outcome_blocks(outcome)
    if summary and summary.current and summary.current["step"] not in [block.rule for block in blocks]:
        return []
    if summary and summary.level:
        here = f"level {summary.level}".casefold()
        blocks = [block for block in blocks if not block.message or block.message.casefold() == here]
    return blocks


def _names_another_step(outcome: dict, summary: ConsoleSummary | None) -> bool:
    """Whether the outcome row names steps and none of them is where a command run's console ends: the step it is
    inside, or a failed one. A level counts when both name one, whatever its letter case. False when the console
    ends between two steps: an error there belongs to none."""
    named = _outcome_blocks(outcome)
    if summary is None or not named or not (summary.current or summary.failed_last):
        return False
    ends = [*summary.errors, *filter(None, [_step_under_way(summary)])]
    return not any(row.rule == end.rule
                   and (not row.message or not end.message or row.message.casefold() == end.message.casefold())
                   for row in named for end in ends)


def _ended_before(outcome: dict, started: str | None) -> bool:
    """Whether the outcome row was written before the reported run started, so it belongs to an earlier run.

    Both are the machine's local wall-clock times; an offset, if the row has one, is dropped, not converted.
    """
    if not started:
        return False
    try:
        ended = datetime.fromisoformat(str(outcome.get("finished"))).replace(tzinfo=None)
        return ended < datetime.strptime(started, "%Y-%m-%d %H:%M:%S")
    except ValueError:
        return False


def _ended_after(outcome: dict, ended: str | None) -> bool:
    """Whether the outcome row was written after the exit line, so it belongs to a later run: compared as in
    _ended_before, in whole seconds, since a row's time may have fractions and the exit line's has none."""
    try:
        written = datetime.fromisoformat(str(outcome.get("finished"))).replace(tzinfo=None, microsecond=0)
        return written > datetime.strptime(ended or "", "%Y-%m-%d %H:%M:%S")
    except ValueError:
        return False


def _row_fits(outcome: str, code: int) -> bool:
    """Whether a command that ended with this exit code can have written an outcome row of this kind. 129 to
    192 are signals (128 and the signal's number): they end a command before it can write a row, except that
    one told to stop may write a stopped row first. Any other code but 0 is the command's own error code."""
    if outcome == "success" or code == 0:
        return outcome == "success" and code == 0
    if 129 <= code <= 192:
        return outcome == "stopped" and code in TOLD_TO_STOP
    return True


def _another_runs_row(outcome: dict, attempt: Attempt | None, going: bool, console_complete: bool,
                      command: bool, summary: ConsoleSummary | None) -> tuple[str | None, bool]:
    """Why the outcome row may be another run's than the recorded one (None when nothing says so), and whether
    it counts all the same. A run writes its row before launch.py's script writes the exit line, and a killed
    run may write neither. A command's row must fit its exit code (_row_fits), and beside an ordinary error code
    also the step its console ends at (_names_another_step). With Snakemake only a success row must fit: it needs
    exit 0, or a console that shows the end."""
    success = outcome["outcome"] == "success"
    shown = success and console_complete
    if attempt is not None and attempt.exit is not None:
        if _ended_after(outcome, attempt.ended):
            return "a later run in this output folder, since the recorded run had already ended", False
        fits = _row_fits(outcome["outcome"], attempt.exit) if command else not success or attempt.exit == 0 or shown
        if not fits:
            return ("probably another run in this output folder, since the recorded run ended with exit "
                    f"{attempt.exit}"), False
        if command and not success and attempt.exit not in TOLD_TO_STOP and _names_another_step(outcome, summary):
            return ("probably another run in this output folder, since the row names another step or level than the "
                    "one the recorded run's console ends at"), False
        return None, True
    if going:
        return "probably another run in this output folder, since the recorded run is still going", False
    if shown:
        return None, True
    return ("perhaps a later run in this output folder, since the recorded run has no exit line",
            not command and not success)


def _ended_state(problem: dict | None, told_to_stop: bool) -> str:
    """How a run that did not succeed ended: stopped on purpose, told to stop (Ctrl-C or a kill), or failed."""
    if _is_stop(problem):
        return "stopped"
    return "interrupted" if told_to_stop else "failed"


# --------------------------------------------------------------------- summary

def _writes_elsewhere(lines: list[str], launch_dir: Path, output_dir: Path) -> bool:
    """Whether a Snakemake log lists outputs of jobs and none of the files its jobs write (outputs, logs,
    benchmarks) is under the output folder: it is then the log of a run on another output folder."""
    launch, given, resolved = os.path.abspath(launch_dir), os.path.abspath(output_dir), os.path.realpath(output_dir)
    folders: dict[str, str] = {}  # each folder of a written file, with its links resolved

    def is_here(name: str) -> bool:
        path = os.path.normpath(os.path.join(launch, name))
        folder = os.path.dirname(path)
        if folder not in folders:
            folders[folder] = os.path.realpath(folder)
        return f"{path}/".startswith((f"{given}/", f"{resolved}/")) or f"{folders[folder]}/".startswith(f"{resolved}/")

    written = [match.groups() for match in map(_WRITES.match, lines) if match]
    return (any(key == "output" for key, _ in written)
            and not any(is_here(name) for _, names in written for name in names.split(", ")))


def _only_nothing_to_do(lines: list[str]) -> bool:
    """Whether a Snakemake log says that nothing was to be done and lists no outputs: nothing in it then tells
    which output folder it is about."""
    return (any(line.startswith(NOTHING_TO_DO) for line in lines)
            and not any(match[1] == "output" for match in map(_WRITES.match, lines) if match))


def _runs_nothing(lines: list[str]) -> bool:
    """Whether a Snakemake log is that of a command that runs no job: --report, --lint, or --summary, --dag and the
    like, whose log is one line. A run can make a report too (--report-after-run), but its log lists jobs."""
    lines = [line for line in lines if line.strip()]
    if not lines or any(line.startswith("Job stats:") for line in lines):
        return False
    return lines == ["Building DAG of jobs..."] or lines[0].startswith(LINTED) or "Report created." in lines


def _newest_snakemake_log(launch_dir: Path, output_dir: Path | None) -> tuple[Path | None, list[str]]:
    """The newest Snakemake log of the launch folder that can be this output folder's run, and the cannot_see
    entries about the choice. All runs of a clone share one log folder, so a log whose jobs write elsewhere is
    another run's (_writes_elsewhere), and one that says only that nothing was to be done can be any run's
    (_only_nothing_to_do); neither is asked without an output folder, nor when it is the launch folder or above it.
    The log of an unlock is no run's, nor is that of a report, a summary or a lint (_runs_nothing). Any other log that lists no outputs may be a start of this run that failed at
    once, so it is not left out."""
    folder = Path(launch_dir) / ".snakemake" / "log"
    logs = sorted((path for path in folder.glob("*.snakemake.log") if path.is_file()),
                  key=lambda path: (path.stat().st_mtime, path.name), reverse=True)
    compare = output_dir is not None and not Path(launch_dir).resolve().is_relative_to(Path(output_dir).resolve())
    found, others, nothing, unlocks, no_runs, notes = None, 0, 0, 0, 0, []
    for path in logs[:LOGS_LOOKED_AT]:
        lines = _read_lines(path)
        if UNLOCKED in lines:
            unlocks += 1
        elif _runs_nothing(lines):
            no_runs += 1
        elif compare and _writes_elsewhere(lines, launch_dir, output_dir):
            others += 1
        elif compare and _only_nothing_to_do(lines):
            nothing += 1
        else:
            found = path
            break
    why = [f"{others} of a run whose jobs write nothing into this output folder"] if others else []
    why += [f"{nothing} that {'says' if nothing == 1 else 'say'} only that nothing was to be done"] if nothing else []
    why += [f"{unlocks} of an unlock"] if unlocks else []
    why += [f"{no_runs} of a command that runs no job, as --report, --summary or --lint"] if no_runs else []
    if why and found:
        notes.append(f"newer Snakemake logs of the launch folder, which were left out ({', '.join(why)})")
    elif why:
        looked = f"the {LOGS_LOOKED_AT} newest" if len(logs) > LOGS_LOOKED_AT else "all"
        notes.append(f"a Snakemake log of this run: {looked} in the launch folder were left out ({', '.join(why)})")
    return found, notes


def _attempts_begun(attempts: list[Attempt], lines: list[str]) -> int:
    """How many attempts of a record began, counted as launch.py counts them: by status.txt, or by the console's
    attempt lines when these show more."""
    marked = [int(match[1]) for line in lines if (match := _ATTEMPT.match(line))]
    return max([len(attempts), *marked])


def not_started(record: Path) -> str | None:
    """Why the run of a record never began, as launch.py wrote it into not_started.txt. None without that file, and
    once an attempt has begun: the file then no longer matters."""
    try:
        text = (Path(record) / NOT_STARTED).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    if _attempts_begun(read_status(Path(record) / "status.txt"), _read_lines(Path(record) / "console.log")):
        return None
    return text.strip() or "the reason was not recorded"


def _record_config(record: Path, attempt: int) -> dict | None:
    """The run config that this attempt of the record ran with, or None when it is missing, unreadable or not a
    mapping: the attempt's own copy, else config.yaml, since launch.py up to 0.2.1 left no copy of a config that
    was the first one again. A copy with a higher number is from a start that failed."""
    path = Path(record) / f"config-attempt-{attempt}.yaml"
    if not path.exists():
        path = Path(record) / "config.yaml"
    try:
        data = yaml.safe_load(path.read_text())
    except (OSError, UnicodeDecodeError, yaml.YAMLError):
        return None
    return data if isinstance(data, dict) else None


_MISSING = object()


def _config_value(config: dict, dotted: str):
    node = config
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            return _MISSING
        node = node[part]
    return node


def _finished_steps(monitor: dict, sections: list[list[str]]) -> dict:
    """The finished steps that count for a command run's stages, as the ConsoleSummary fields finished, level
    and level_finished, taken attempt by attempt: a step that an attempt starts loses its earlier finish, and
    counts again only once it is finished. A redo may have written over the earlier output and then failed or
    stopped. An attempt that has printed no level line yet goes on from the last level of the one before."""
    finished: list = []
    level, level_finished = None, set()
    for section in sections:
        attempt = _parse_run_console(monitor, section)
        finished = [job for job in finished if job[0] not in attempt.started] + attempt.finished
        earlier = level_finished - attempt.started if attempt.level is None else set()
        level, level_finished = attempt.level or level, earlier | attempt.level_finished
    return {"finished": finished, "level": level, "level_finished": level_finished}


def _at_level(under_way: dict) -> str:
    """The level of the step a command run's console ends inside, in brackets; empty when none is named."""
    return f" (level {under_way['level']})" if under_way["level"] else ""


def _no_exit_problem(under_way: dict | None, logs: list[str]) -> dict:
    """The problem of a command run whose screen session is gone without an exit line."""
    step = under_way["step"] if under_way else None
    reason = "the screen session is gone and no exit was recorded"
    if under_way:
        reason += f"; step {step} was under way{_at_level(under_way)}"
    return _problem("interrupted", step, logs, reason,
                    "Check that no process of the run is left, then resume the run")


def _locks_first(problem: dict, held: list[Path]) -> dict:
    """The problem of a recorded command run, its next step begun with the lock folders that are there. Whose
    they are is not known: a killed run leaves its own behind, and another run holds its own while it is going."""
    if not held:
        return problem
    return dict(problem, next_step=(
        f"A lock folder is there ({', '.join(map(str, held))}), left by this run or held by another run that is "
        "still going (its info.txt may name the process). Check first that no other run is going in this output "
        "folder and that no process of this run is left (a step can outlive the command that was killed); only then "
        "the user removes it. Then: "
        f"{problem['next_step']}"))


def _unnamed_failure(command: bool, under_way: dict | None) -> tuple[str | None, str]:
    """The step and reason of a failed run for which neither the console nor the outcome row names a failed
    job. under_way is the step a command run's console ends inside (ConsoleSummary.current)."""
    if not command:
        return None, "Snakemake ended with an error outside any job"
    if under_way is None:
        return None, "the run ended outside any step, by an error or a stop"  # Ctrl-C may print no stopped line
    return under_way["step"], f"the run ended while the step was under way{_at_level(under_way)}"


def applicable_stages(monitor: dict, config: dict | None) -> tuple[list[dict], list[str]]:
    """The stages that apply to this run's config, and the notes for cannot_see.

    A stage without `when` always applies; one with it applies when its config key holds a value in `in`.
    Stages stay when the config or the key cannot be read, since then nothing says they do not apply.
    """
    stages = monitor["stages"]
    if not any(stage.get("when") for stage in stages):
        return list(stages), []
    if config is None:
        named = ", ".join(str(stage.get("name")) for stage in stages if stage.get("when"))
        return list(stages), ["the run config, so monitor.yaml's stage conditions are not checked",
                              f"which of these stages belong to this run, whatever their state says: {named}"]
    kept, notes = [], []
    for stage in stages:
        when = stage.get("when")
        if not when:
            kept.append(stage)
            continue
        value = _config_value(config, when["key"])
        if value is _MISSING:
            note = f"{when['key']} in the run config, so the stages that depend on it are shown"
            if note not in notes:
                notes.append(note)
            kept.append(stage)
        elif any(value == option for option in when["in"]):
            kept.append(stage)
    return kept, notes


def _record_order(record: Path) -> tuple[str, str, int]:
    """Sort key for <YYYYmmdd-HHMMSS>-<name>[-<n>]: start time, then the name, then the number (-10 after -2)."""
    match = re.match(r"(\d{8}-\d{6})-(.*?)(?:-(\d+))?$", record.name)
    if match is None:
        return ("", record.name, 0)
    return (match.group(1), match.group(2), int(match.group(3) or 1))


def _newest_record(output_dir: Path) -> Path | None:
    """The record folder with the latest start time; launches in the same second are told apart by their number."""
    runs = Path(output_dir) / "bioflux" / "runs"
    records = sorted((path for path in runs.iterdir() if path.is_dir()), key=_record_order) if runs.is_dir() else []
    return records[-1] if records else None


def _record_output_dir(record: Path, info: dict, launch_dir: Path | None) -> Path | None:
    if info.get("output_dir"):
        path = Path(info["output_dir"])
        return path if path.is_absolute() or launch_dir is None else launch_dir / path
    if record.parent.name == "runs" and record.parent.parent.name == "bioflux":
        return record.parent.parent.parent
    return None


def _screen_state(record: Path, info: dict) -> tuple[str, str | None]:
    """The state of a recorded run without an exit line, from its screen session, and what cannot be seen of it."""
    session, elsewhere = info.get("screen_session"), started_elsewhere(record, info)
    if elsewhere:
        where = "on another host" if elsewhere[0] == "host" else "by another user"
        return "unknown", f"the screen session (the run was started {where}: {elsewhere[1]})"
    if not session:
        return "unknown", None
    if not screen_installed():
        return "unknown", "screen sessions (screen is not installed here)"
    if screen_alive(session):
        return "running", None
    listing = screen_listing()  # not listed, or no answer: only an answer says that the session is gone
    if listing is None:
        return "unknown", "screen sessions (screen -ls gave no answer; try again)"
    return "running" if _listed(session, listing) else "interrupted", None


def _another_run(monitor: dict, output_dir: Path | None, launch_dir: Path | None) -> str | None:
    """The cannot_see entry for a sign that another run may be going beside a record that is not running: a
    lock folder in the output folder with the command engine, else a Snakemake process of yours in the launch
    folder. Several output folders can share one launch folder, so the process may belong to a run elsewhere."""
    about = "whether another run is going in this output folder"
    if _runs_command(monitor):
        held = lock_folders(monitor["launch"].get("lock_glob"), output_dir) if output_dir else []
        return (f"{about}: a lock folder is there ({', '.join(map(str, held))}), held by a run that is going or "
                "left behind by a killed one") if held else None
    pids = live_snakemake_pids(launch_dir) if launch_dir else []
    return (f"{about}: a Snakemake process of yours is working in the launch folder "
            f"(PID {', '.join(map(str, pids))})") if pids else None


def summarize(record: Path | None, output_dir: Path | None, launch_dir: Path | None, monitor: dict) -> dict:
    """The status payload. The state comes from the first of these that applies:

    1. without a record (degraded): running while a Snakemake process of yours works in the launch folder
       on this machine (snakemake_pids names them; it stays empty with a record). Nothing then comes
       from the newest log, not even its name or start time, which may be an earlier run's: a dry run writes
       none, an unlock writes one that says nothing of a run, and a new run writes its own only once it has
       started. Nor from the outcome table: the run in progress has not ended, so its last row is an earlier
       run's. When none is live, the log that is read is the newest one that can be this output folder's run
       (_newest_snakemake_log); cannot_see says when newer ones were left out;
    2. the outcome table's last row, unless another run wrote it (see below): success is finished; otherwise
       the state is stopped for a deliberate stop, interrupted when Snakemake was told to stop (Ctrl-C or a
       kill: the row says stopped, or the console shows a stop line), else failed;
    3. without a record: finished on a 100% line or "Nothing to be done" with no error block; after
       "Exiting because a job execution failed" or a stop line, as for a failure in 2; else unknown;
    4. the last attempt's exit line: 0 is finished on a 100% line or "Nothing to be done", else unknown;
       non-zero as for a failure in 2;
    5. no attempt, and launch.py's not_started.txt in the record: failed, with a problem of kind not_started that
       gives the reason in that file. No outcome row is read then;
    6. no exit line: unknown when the run was started on another host or by another user, or when screen is
       not installed here or gives no answer (cannot_see says which), else running while the record's screen
       session lives, else interrupted.
    The failed jobs come from the console; the outcome row names them only when the console does not. With
    Snakemake the problem's reason names every failed job (up to JOBS_NAMED besides the first). A run that was told
    to stop keeps the problem of a job that failed before the stop (see _before_the_stop); without one its problem is
    of kind stopped_by_signal. The jobs that show as failed after a stop are named in the reason, and their logs come
    first in the next step: the stop may have cut them short, or they failed by themselves.

    With a record the state is that of the recorded run alone. Unless it is running, cannot_see gets one entry
    when another run may be going in the output folder (_another_run); only a command run's next_step changes
    with it (see below).
    The outcome table does not say which run wrote a row. The last row is left out when it is older than the
    last attempt's start, and also, with a cannot_see entry (_another_runs_row), when it is later than the
    exit line, when the run is still going, or when it is a success without exit 0 and the console does not
    show the end either (Snakemake's lines in 3). Without an exit line a failure or stopped row gets the entry
    too, but with Snakemake it still decides. A command's row counts only beside an exit line that fits it
    (_row_fits): success with exit 0, stopped with 130, 143 or an ordinary error code, failure with an ordinary
    error code only. 129 to 192 are signals, and a command that a signal ended wrote no failure row. Beside an
    ordinary error code the row must also name the step and level that the console ends at (_names_another_step),
    unless it names none or the console ends between two steps.

    With the command engine, without a record no process is looked for and no log is read, so only the outcome
    row says how a run ended (else unknown). A lock folder stands in for the live process of 1: a run may be
    going or may have been killed, so the row, an earlier run's, is not read, the state is unknown and
    cannot_see names the lock folder. In 4, exit 0 is finished by itself. In 2 and 4, 130 and 143 (Ctrl-C and
    kill, as a shell reports them) count as told to stop, as a stopped line does. When the console has no failed
    line, the problem names the step it ends inside, else the step and level of the outcome row, unless the
    console was in another level. The problem of a run that was told to stop names the first failed step, else
    that same step, in rule and at the end of its reason (with Snakemake, the rule of a stopped_by_signal
    problem is null). In 6, an interrupted run without a problem in its console gets one of kind interrupted,
    which names the step under way. When a recorded run is not running and has a problem, a lock folder in the
    output folder comes first in its next_step: another run may hold it, and a step can outlive the command that
    was killed. The payload also has `engine` and `current`, the step and level under way while the run is
    running.
    """
    command = _runs_command(monitor)
    record = Path(record) if record else None
    info = _read_json(record / "launch.json") if record else {}
    if launch_dir is None and info.get("launch_dir"):
        launch_dir = Path(info["launch_dir"])
    launch_dir = Path(launch_dir) if launch_dir else None
    if output_dir is None and record is not None:
        output_dir = _record_output_dir(record, info, launch_dir)
    output_dir = Path(output_dir) if output_dir else None
    degraded = record is None
    cannot_see = list(COMMAND_CANNOT_SEE if command else DEGRADED_CANNOT_SEE) if degraded else []
    pids = live_snakemake_pids(launch_dir) if degraded and launch_dir and not command else []
    if degraded:  # see 1. above: a run seen by its process takes nothing from the newest log
        console, notes = (_newest_snakemake_log(launch_dir, output_dir) if launch_dir and not pids and not command
                          else (None, []))
        cannot_see += notes
        attempts: list[Attempt] = []
        name = _LOG_NAME.match(console.name) if console else None
        started = f"{name[1]} {name[2]}:{name[3]}:{name[4]}" if name else None
    else:
        console = record / "console.log"
        attempts = read_status(record / "status.txt")
        started = attempts[-1].started if attempts else None
        if not info:
            cannot_see.append(NO_LAUNCH_JSON)
    lines = _read_lines(console)
    sections = [lines] if degraded else split_attempts(lines)  # a Snakemake log holds a single run
    last = _parse_run_console(monitor, sections[-1]) if lines else None
    lock_glob = monitor["launch"].get("lock_glob") if command and degraded else None
    held = lock_folders(lock_glob, output_dir) if output_dir else []
    if output_dir is None:
        cannot_see.append("the output folder (stage files and the outcome file)")
    elif held:
        cannot_see.append(f"the run that holds a lock folder ({', '.join(map(str, held))}): it may be going or may "
                          "have been killed, so the outcome table is not read")

    never_began = not_started(record) if record else None
    outcome = None  # see 1. above; a run that never began wrote no row
    if output_dir and not pids and not held and never_began is None:
        outcome = read_outcome(output_dir, monitor)
    if outcome is not None and _ended_before(outcome, started):
        outcome = None  # written by an earlier run in the same output folder
    all_done = last is not None and (last.complete_100 or last.nothing_to_do)
    attempt = attempts[-1] if attempts else None
    open_ended = not degraded and (attempt is None or attempt.exit is None)
    screen_state, screen_note = (_screen_state(record, info) if open_ended and never_began is None
                                 else ("unknown", None))
    if screen_state == "interrupted" and read_status(record / "status.txt") != attempts:
        return summarize(record, output_dir, launch_dir, monitor)  # it ended while screen was asked: read all again
    if outcome is not None and not degraded:
        why, counts = _another_runs_row(outcome, attempt, screen_state == "running", all_done, command, last)
        if why:
            cannot_see.append(f"which run wrote the outcome table's last row ({outcome['outcome']}, "
                              f"{outcome['finished']}): {why}")
        if not counts:
            outcome = None
    problem = match_problem(monitor, last, launch_dir, outcome) if last else None
    # the run was told to stop: a stop line in the console, the outcome row, or a command's exit code says so
    told_to_stop = ((last is not None and last.told_to_stop)
                    or (outcome is not None and outcome["outcome"] == "stopped")
                    or (command and attempt is not None and attempt.exit in TOLD_TO_STOP))
    if never_began is not None:
        state = "failed"
        problem = _problem("not_started", None, [], f"the run did not start, so nothing was computed: {never_began}",
                           "Settle what the reason names, then start the run again (with --resume it keeps this "
                           "record). If it names only the screen command, run screen -ls on the host of the run, or "
                           "start again there and read what screen prints")
    elif pids:  # degraded: a run is going in the launch folder, whatever its log or an outcome row says
        state = "running"
    elif outcome is not None:
        if outcome["outcome"] == "success":
            state, problem = "finished", None
        else:
            if problem is None:  # the console names no failed job, so the row's jobs are used
                blocks = _row_blocks(outcome, last)
                # a command run without a record: the row's log may since have been written over, so it is not read
                evidence = _Evidence(monitor, last.lines if last else [], launch_dir,
                                     read_logs=not (command and degraded))
                problem = evidence.stop(blocks) or evidence.failure(blocks[:1])
                if not command and not told_to_stop:
                    problem = evidence.with_the_others(problem, blocks)
            state = _ended_state(problem, told_to_stop)
    elif degraded:
        if last and all_done and not last.errors:
            state, problem = "finished", None
        elif last and (last.exiting_failed or last.told_to_stop):
            state = _ended_state(problem, told_to_stop)
        else:
            state = "unknown"
    elif attempt is not None and attempt.exit is not None:
        if attempt.exit == 0:  # a command's exit 0 is enough; Snakemake's needs a line saying all was done
            state, problem = ("finished", None) if command or all_done else ("unknown", problem)
        else:
            state = _ended_state(problem, told_to_stop)
    else:
        state = screen_state
        if screen_note:
            cannot_see.append(screen_note)
    if not degraded and state != "running" and (note := _another_run(monitor, output_dir, launch_dir)):
        cannot_see.append(note)
    before = _before_the_stop(last) if last and not command else None
    # Snakemake says of no job whether the stop cut it short: after a plain kill the running jobs go on and can fail
    unclear = [block for block in last.errors if block not in before.errors] if before else []
    unclear_jobs = _Evidence(monitor, [], launch_dir).named(unclear)
    if state == "interrupted" and told_to_stop and before and before.errors and not _is_stop(problem):
        problem = match_problem(monitor, before, launch_dir)
        problem = dict(problem, reason=f"{problem['reason']}; the run was then told to stop")
        if unclear:
            problem["reason"] += f". These jobs show as failed since, {CUT_SHORT_OR_NOT}: {unclear_jobs}"
            problem["next_step"] = f"{problem['next_step'].rstrip('.')}. Read the logs of the jobs that failed later too."
    elif state == "interrupted" and told_to_stop and not _is_stop(problem):
        reason = ("the run was told to stop (Ctrl-C, or a kill signal), so a step it cut short may show as failed"
                  if command else
                  "Snakemake was told to stop (Ctrl-C, or a kill signal), so the jobs it cut short show as failed")
        step = (last.errors[0] if last and last.errors else _last_step(last, outcome)) if command else None
        if step:
            reason += f"; it was in step {step.rule}" + (f" ({step.message})" if step.message else "")
        problem = _problem("stopped_by_signal", step.rule if step else None, [], reason,
                           "Ask the user whether the stop was intended; to go on, resume the run")
        if unclear:
            problem["reason"] = ("Snakemake was told to stop (Ctrl-C, or a kill signal). These jobs show as failed, "
                                 f"{CUT_SHORT_OR_NOT}: {unclear_jobs}")
            problem["next_step"] = ("Read the logs of these jobs first: one that failed by itself can fail again. Then "
                                    "ask the user whether the stop was intended; to go on, resume the run")
    if state == "failed" and problem is None:
        log = (outcome or {}).get("snakemake_log") or (console if lines else None)
        logs = [str(log)] if log else []
        step, reason = _unnamed_failure(command, last.current if last else None)
        no_log = NO_CONSOLE if command and degraded else "Read the console"
        problem = _problem("failure", step, logs, reason,
                           "Read the end of the log named above" if logs else no_log)
    if command and not degraded and state == "interrupted" and problem is None:
        problem = _no_exit_problem(last.current if last else None, [str(console)] if lines else [])
    if command and not degraded and state != "running" and problem is not None and output_dir:
        problem = _locks_first(problem, lock_folders(monitor["launch"].get("lock_glob"), output_dir))

    stages = []
    if output_dir is not None:
        # Jobs finished in earlier attempts count for the stages; failures count from the last attempt only.
        config = None if degraded else _record_config(record, _attempts_begun(attempts, lines))
        applicable, notes = applicable_stages(monitor, config)
        cannot_see.extend(notes)
        summary = None
        if last:
            if command:
                summary = replace(last, **_finished_steps(monitor, sections))
            else:
                summary = replace(last, finished=(parse_console(lines) if len(sections) > 1 else last).finished)
        run_start = _epoch(attempts[0].started) if command and attempts else None
        stages = stage_states(dict(monitor, stages=applicable), output_dir, summary, state, run_start,
                              row_says_finished=command and degraded and state == "finished")

    done = last.done_steps if last else None
    total = last.total_steps if last else None
    payload = {
        "template_version": TEMPLATE_VERSION,
        "workflow": monitor["workflow"],
        "record": str(record) if record else None,
        "output_dir": str(output_dir) if output_dir else None,
        "console": str(console) if console is not None and console.is_file() else None,
        "state": state,
        "snakemake_pids": pids,
        "attempts": [dict(asdict(attempt), elapsed=_elapsed(attempt)) for attempt in attempts],
        "steps": {"done": done, "total": total,
                  "percent": round(100 * done / total) if done is not None and total else None},
        "stages": stages,
        "last_finished": [{"rule": rule, "jobid": jobid, "time": time}
                          for rule, jobid, time in (last.finished[-5:] if last else [])],
        "problem": problem,
        "outcome": outcome,
        "degraded": degraded,
        "cannot_see": cannot_see,
    }
    if command:  # the command engine's own keys: a Snakemake payload stays as it was
        payload.update(engine="command", current=last.current if last and state == "running" else None)
    return payload


# ------------------------------------------------------------------ the output

def render_text(payload: dict) -> str:
    command = payload.get("engine") == "command"
    out = [f"{payload['workflow']} run: {payload['state']}"]
    if payload["snakemake_pids"]:
        out.append("degraded: no run record, so the state comes from the live Snakemake process, and no log is read")
    elif payload["degraded"]:
        out.append("degraded: no run record, so no console or log is read" if command
                   else "degraded: no run record, so this comes from Snakemake's own log" if payload["console"]
                   else "degraded: no run record, and no Snakemake log of the run was found")
    for key, label in (("record", "record"), ("output_dir", "output folder"), ("console", "console")):
        if payload[key]:
            out.append(f"{label}: {payload[key]}")
    if payload["snakemake_pids"]:
        out.append(f"live Snakemake process in the launch folder: PID {', '.join(map(str, payload['snakemake_pids']))}")
    steps = payload["steps"]
    if steps["total"] is not None:
        percent = f" ({steps['percent']}%)" if steps["percent"] is not None else ""
        out.append(f"steps: {'?' if steps['done'] is None else steps['done']} of {steps['total']}{percent}")
    for number, attempt in enumerate(payload["attempts"], 1):
        end = "no exit yet" if attempt["exit"] is None else f"exit {attempt['exit']} at {attempt['ended']}"
        elapsed = f", elapsed {_clock(attempt['elapsed'])}" if attempt.get("elapsed") is not None else ""
        out.append(f"attempt {number}: started {attempt['started']}, {end}{elapsed}")
    if current := payload.get("current"):
        level = f", level {current['level']}" if current["level"] else ""
        out.append(f"current: step {current['step']}{level}")
    if payload["stages"]:
        out.append("stages:")
        width = max(len(stage["name"]) for stage in payload["stages"])
        for stage in payload["stages"]:
            values = "".join(f"; {label}={value}" for label, value in stage["values"].items())
            out.append(f"  {stage['state']:<8} {stage['name']:<{width}}  {stage['evidence']}{values}")
    if payload["last_finished"]:
        out.append("last finished:")
        for job in payload["last_finished"]:
            when = "" if command else f"{job['time'] or '?'}  "  # a step line carries no time
            jobid = "" if job["jobid"] is None else f" (jobid {job['jobid']})"
            out.append(f"  {when}{job['rule']}{jobid}")
    problem = payload["problem"]
    if problem:
        rule = f" in {'step' if command else 'rule'} {problem['rule']}" if problem["rule"] else ""
        out.append(f"problem: {problem['kind'].replace('_', ' ')}{rule}")
        out.append(f"  reason: {problem['reason']}")
        out += [f"  log: {log}" for log in problem["logs"]]
        out.append(f"  next step: {problem['next_step']}")
    if payload["outcome"]:
        out.append(f"outcome file: {payload['outcome']['outcome']}, finished {payload['outcome']['finished']}")
    if payload["cannot_see"]:
        out.append("cannot see: " + "; ".join(payload["cannot_see"]))
    return "\n".join(out)


def _folder(text: str) -> Path:
    """A folder option's path, a leading ~ expanded: the shell leaves a quoted one, as copied from a run config."""
    return Path(os.path.expanduser(text))


def _refuse(message: str) -> int:
    print(f"status.py: error: {message}", file=sys.stderr)
    return 2


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Report where a workflow run stands.")
    where = parser.add_mutually_exclusive_group(required=True)
    where.add_argument("--record", type=_folder, metavar="DIR", help="a run record, <output>/bioflux/runs/<id>")
    where.add_argument("--output-dir", type=_folder, metavar="DIR",
                       help="an output folder: its newest run record; without one, Snakemake's log under the current folder")
    where.add_argument("--launch-dir", type=_folder, metavar="DIR",
                       help="the folder Snakemake ran in, for a run started without launch.py")
    parser.add_argument("--monitor", type=Path, metavar="PATH", default=Path(__file__).resolve().parent / "monitor.yaml",
                        help="default: monitor.yaml next to this script")
    parser.add_argument("--json", action="store_true", help="print JSON instead of text")
    args = parser.parse_args(argv)
    folder = args.record or args.output_dir or args.launch_dir
    if not folder.is_dir():
        return _refuse(f"{folder} is not a folder")
    try:
        monitor = load_monitor(args.monitor)
    except ValueError as exc:
        return _refuse(str(exc))
    record, launch_dir = args.record, args.launch_dir
    if args.output_dir is not None:
        record = _newest_record(args.output_dir)
        if record is None:
            launch_dir = Path.cwd()  # a run started by hand from here, as from the repository
    payload = summarize(record, args.output_dir, launch_dir, monitor)
    print(json.dumps(payload, indent=2) if args.json else render_text(payload))
    return 0


if __name__ == "__main__":
    sys.exit(main())
