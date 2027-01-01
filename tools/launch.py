# bioflux-agent-template 0.3.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Start (or resume) a workflow run inside a screen session, with a run record the status script reads.

The run outlives the agent session that started it. launch.py writes the record into
<output>/bioflux/runs/<YYYYmmdd-HHMMSS>-<name>/ (command.txt, config.yaml, code.txt, host.txt,
launch.json, run.sh, console.log, status.txt, summary.json; after a resume also failed_logs/ and
config-attempt-<n>.yaml, the config attempt n was started with; not_started.txt, one line with the time and the
reason, when the start failed and no attempt has begun in the record, which the next try renames to
not_started-<YYYYmmdd-HHMMSS>.txt, with its own time) and one row per started attempt (conda prefix stored as a
resolved absolute path) into $BIOFLUX_CONFIG_DIR/runs.tsv (default ~/.config/bioflux/runs.tsv). It never deletes
anything.
One launch.py at a time starts a run: it holds a lock on $BIOFLUX_CONFIG_DIR/launch.lock (an empty file that
stays there) from after the plan until screen shows the run, and looks again for a run or lock in the way
before it writes anything. Where the file cannot be locked only that second look is left.
The launch folder is the repository, and the output folder is the config's launch.output_dir_key
value from tools/monitor.yaml, relative to the repository when not absolute. launch.json records the
host, the user's number (uid) and the TMPDIR the run gets (--tmpdir, else machine.json's tmpdir, else the
inherited TMPDIR).

launch.engine in tools/monitor.yaml says what is run: Snakemake, the default, or a command. With engine
command the run is launch.command as written, with the run config's path in place of {config}, started
from the repository: no cores, --sdm, conda prefix (machine.json's is ignored), unlock or
--rerun-incomplete. code.txt then names the program found for the command's first word and the active conda
environment, not a Snakemake version, and run.sh goes on after Ctrl-C to write the exit line. launch.json and
the registry then hold the output folder as a resolved absolute path; an empty value is the repository, which
the preflight refuses (a config without the key is refused here), and a leading ~ is expanded.

Usage: launch.py --config PATH --name NAME [--cores N] [--resume] [--accept-warnings] [--summarize-at-end]
                 [--dry-run] [--json] [--python PATH] [--tmpdir DIR] [--conda-prefix DIR] [--monitor PATH]
                 [--repo DIR] [-- SNAKEMAKE_ARGS...]

Exit 0: started, or shown with --dry-run. Exit 1: the preflight warns and --accept-warnings is missing.
Exit 2: refused (the message says why). Refusals, in this order: bad arguments, including --delete-all-output,
--delete-temp-output, --conda-cleanup-envs or --container-cleanup-images after -- (deleting outputs and
environments is the user's job), --directory or -d (a different folder would move .snakemake away from the lock
check), --configfile, --configfiles, --config or -C (the run would use settings that launch.py neither checked nor
recorded); an unusable machine.json (a tmpdir, conda_prefix or downloads_dir that is not text); a monitor file or
run config that cannot be read; with the command engine, --cores, --conda-prefix or anything after --, or a
program that is not found (on PATH, or from the repository when it is a relative path with a slash); no output
folder in the config; with Snakemake, no core count; the cleaned marker; nothing to resume (--resume without a
record), a --name that differs from the resumed run's recorded name (only the newest run can be resumed); a newest
run record, also without --resume, that was started on another host or by another user and whose last attempt has
no exit line, or that has no attempt and no not_started.txt (the refusal prints the command with which a user ends
the record of a run that is certainly over);
TMPDIR too long; a preflight FAIL (a WARN needs --accept-warnings); no answer from "screen -ls" where screen is
installed; another active run on the same output folder; with the command engine, a folder under
the output folder that matches launch.lock_glob (also with --resume; launch.py never removes it); with Snakemake,
a lock while a run started by launch.py or a Snakemake process of yours is active in the launch folder, a lock of
another user (also with --resume: launch.py cannot see that user's run), a lock while a registered run of the
launch folder was started on another host and has no exit line (also with --resume: that run may be going there),
a stale lock without --resume, or an active run on the same conda prefix that has not yet finished the exclusive
rule. A real start then refuses while another launch.py keeps launch.lock for 10 seconds, looks once more for
everything from "screen -ls" on and for a newest record that was started elsewhere, and refuses when the output
folder gained a run record, or its newest record an attempt, since the plan was made. An output folder or a file
of the run that cannot be used (a missing permission, a mount that is gone) is refused where it is met.
--dry-run runs the read-only preflight and the same refusals, shows the plan beginning "would start" with a
preflight block, and creates nothing. With unaccepted warnings it still shows the whole plan and exits 1. When a
run or a lock is in the way too, a start with unaccepted warnings, dry or real, names both reasons and shows no plan.

With --resume the newest record is reused and keeps its name (a --name equal to it is fine): the logs of the
failed jobs go to failed_logs/attempt-<n>/ (one that cannot be copied is named on stderr), a stale lock is
cleared with "snakemake --unlock" (after a second look for live Snakemake), and attempt n+1 runs with
--rerun-incomplete.
The command engine has no unlock and no --rerun-incomplete: its attempt n+1 runs the same command, and
what goes to failed_logs are the failed steps' output files, as the console names them. The preflight's
report then gets a WARN named "resume" for each of these two, which needs --accept-warnings like any other:
the run config differs in content from the one the newest attempt ran with (the message names the keys and the
record's copy of the old config, never a value), and the newest attempt ended with exit 0.
launch.json is rewritten with the new attempt's values (its screen session in particular), and host.txt gets this
host's lines too when it does not end with them.
A new start of a command in an output folder that already holds a run record gets a WARN named "output folder",
which needs --accept-warnings too: the command may go on in that run's folders. It names the run, its record and
the keys whose values differ from the config the newest attempt ran with. Snakemake gets none of these warnings:
it finds out itself what to run again.

--json prints one JSON object instead of text, with the same exit codes. Keys:
  result          "started", "would_start", "needs_accept_warnings" or "refused"
  reason          why it did not start (text), else null
  name, workflow  the run name and the workflow named in monitor.yaml (null until the monitor is read)
  attempt         the attempt number, 1 for a new run
  record          the run record folder, null when none is made or planned
  session         the screen session name, and "attach": "screen -r <session>"
  status_command  "python tools/status.py --record <record>"
  output_dir, launch_dir, command (the argv that is run)
  program         the full path of the program the command engine runs, null with Snakemake
  unlock          true when a stale lock would be cleared
  preflight       the preflight's own JSON (workflow, checks, ...), null when it did not run;
                  present on every refusal that comes after it (a FAIL, a WARN, a lock, ...)
Bad command-line arguments are reported by argparse on stderr, as text, with exit 2.

Standard library plus PyYAML.
"""
from __future__ import annotations

import argparse
import fcntl
import json
import os
import re
import shlex
import shutil
import socket
import subprocess
import sys
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python -I, which leaves the folder out
from preflight_lib import (
    REPAIR_MACHINE_JSON,
    config_dir,
    dotted_get,
    load_machine_facts,
    read_meminfo_total_gb,
    resolve_output_dir,
    yaml_problem,
)
from status import (
    NOT_STARTED,
    _newest_record,
    _read_json,
    _same_folder,
    live_snakemake_pids,
    load_monitor,
    lock_folders,
    not_started,
    parse_console,
    parse_step_lines,
    read_status,
    recorded_host,
    screen_alive,
    screen_listing,
    split_attempts,
    started_elsewhere,
    user_name,
)

TEMPLATE_VERSION = "0.3.0"  # the version of the template files this launch.py came from

REGISTRY_HEADER = ["started", "workflow", "name", "output_dir", "record", "screen_session", "conda_prefix",
                   "launch_dir"]
NAME_PATTERN = re.compile(r"[A-Za-z0-9_-]+")
ATTEMPT_LINE = re.compile(r"^### bioflux attempt (\d+)")
STARTED_LINE = re.compile(r"^started \d{4}-\d{2}-\d{2} ")
# Snakemake arguments refused after --, with the shortest prefix argparse accepts for each.
REFUSED_LONG = (("--delete-all-output", "--delete-a"), ("--delete-temp-output", "--delete-t"),
                ("--conda-cleanup-envs", "--conda-cleanup-e"), ("--container-cleanup-images", "--container-c"),
                ("--directory", "--di"), ("--configfiles", "--configf"), ("--config", "--config"))
LOCK_WAIT_SECONDS = 10  # for another launch.py that is starting a run
START_WAIT_SECONDS = 5  # for a new screen session to show
SNAKEMAKE_FLAGS = set("hntkfFlSDvpa")  # Snakemake's short options that take no value, as in -nd


# ------------------------------------------------------------------ the command and the record

def build_snakemake_argv(python: str, snakefile: str, config: Path, cores: int, sdm: str | None,
                         conda_prefix: str | None, resume: bool, extra: list[str]) -> list[str]:
    argv = [python, "-u", "-m", "snakemake", "-s", snakefile, "--configfile", str(config)]
    if sdm:
        argv += ["--sdm", sdm]
    if conda_prefix:
        argv += ["--conda-prefix", conda_prefix]
    argv += ["--cores", str(cores), "--keep-going"]
    if resume:
        argv.append("--rerun-incomplete")
    return argv + list(extra)


def build_command_argv(command: list[str], config: Path) -> list[str]:
    """The command engine's argv: launch.command with the run config's path in place of {config}, which may
    stand inside a word."""
    return [word.replace("{config}", str(config)) for word in command]


def find_program(name: str, launch_dir: Path) -> str | None:
    """The full path of the program a command names, None when there is none to run. As in the run itself, a
    relative path with a slash counts from the launch folder, and a plain name is looked up on PATH."""
    found = shutil.which(os.path.join(launch_dir, name) if "/" in name else name)
    return os.path.join(launch_dir, found) if found else None


def _record_candidates(output_dir: Path, name: str, now: datetime):
    base = Path(output_dir) / "bioflux" / "runs" / f"{now:%Y%m%d-%H%M%S}-{name}"
    yield base
    number = 2
    while True:
        yield base.with_name(f"{base.name}-{number}")
        number += 1


def free_record_path(output_dir: Path, name: str, now: datetime) -> Path:
    """The folder make_record_dir would create, without creating it."""
    return next(path for path in _record_candidates(output_dir, name, now) if not path.exists())


def make_record_dir(output_dir: Path, name: str, now: datetime) -> Path:
    for path in _record_candidates(output_dir, name, now):
        path.parent.mkdir(parents=True, exist_ok=True)
        try:
            path.mkdir()
        except FileExistsError:
            continue
        return path
    raise AssertionError("unreachable")  # pragma: no cover


def _read_text(path: Path) -> str:
    """A text file's content, "" when it cannot be read."""
    try:
        return path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def _git(repo: Path, *git_args: str) -> str | None:
    try:
        proc = subprocess.run(["git", "-C", str(repo), "--no-optional-locks", *git_args],
                              capture_output=True, text=True, timeout=30, check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    return proc.stdout.strip() if proc.returncode == 0 else None


def _code_text(repo: Path) -> str:
    top = _git(repo, "rev-parse", "--show-toplevel")
    if top is None and (Path(repo) / ".git").exists():
        return "commit: unknown (git is missing or refuses this repository; see git status there)\n"
    if top is None or Path(top).resolve() != Path(repo).resolve():
        return "not a git checkout\n"  # no repository here, or this folder sits inside someone else's
    changed = _git(repo, "status", "--porcelain")
    changes = "unknown" if changed is None else (f"{len(changed.splitlines())} paths differ from the commit"
                                                 if changed else "none")
    return (f"describe: {_git(repo, 'describe', '--tags', '--always') or 'unknown'}\n"
            f"commit: {_git(repo, 'rev-parse', 'HEAD') or 'unknown (no commit yet)'}\n"
            f"changes: {changes}\n")


def _citation_version(repo: Path) -> str:
    """The version line of the repository's CITATION.cff; "unknown" when the file or the line is missing."""
    try:
        text = (Path(repo) / "CITATION.cff").read_text(encoding="utf-8", errors="replace")
    except OSError:
        return "unknown"
    match = re.search(r"^version:\s*['\"]?([^'\"\s]+)", text, re.MULTILINE)
    return match.group(1) if match else "unknown"


def _snakemake_version(python: str) -> str:
    try:
        proc = subprocess.run([python, "-m", "snakemake", "--version"], capture_output=True, text=True,
                              timeout=60, check=False)
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    lines = proc.stdout.strip().splitlines()
    return lines[-1].strip() if proc.returncode == 0 and lines else "unknown"


def _host_text() -> str:
    try:
        memory = f"{read_meminfo_total_gb():.1f}"
    except (OSError, ValueError, RuntimeError):
        memory = "unknown"
    return f"hostname: {socket.gethostname()}\ncores: {os.cpu_count()}\nmemory_gb: {memory}\n"


def _add_host(record: Path) -> None:
    """Add this host's lines to host.txt when it does not end with them: a resume can run on another host."""
    path, here = record / "host.txt", _host_text()
    before = _read_text(path)
    if not before.endswith(here):
        with open(path, "a", encoding="utf-8") as handle:
            handle.write(("\n" if before and not before.endswith("\n") else "") + here)


def write_record(record: Path, *, argv: list[str], config: Path, repo: Path, info: dict,
                 engine: str = "snakemake", program: str | None = None) -> None:
    record = Path(record)
    (record / "command.txt").write_text(shlex.join(argv) + "\n")
    shutil.copyfile(config, record / "config.yaml")
    code = _code_text(repo) + f"version: {_citation_version(repo)}\n"
    if engine == "snakemake":  # its argv starts with the Python that runs Snakemake
        code += f"snakemake: {_snakemake_version(argv[0])}\n"
    else:
        code += f"program: {program}\nconda environment: {os.environ.get('CONDA_PREFIX') or 'none'}\n"
    (record / "code.txt").write_text(code)
    (record / "host.txt").write_text(_host_text())
    (record / "launch.json").write_text(json.dumps(info, indent=2) + "\n")


def _dq(text: str) -> str:
    """Text inside double quotes for bash."""
    return '"' + re.sub(r'(["\\$`])', r"\\\1", text) + '"'


def inner_script(*, record: Path, launch_dir: Path, python: str, argv: list[str], tmpdir: str | None,
                 attempt: int, summarize: bool, output_dir: Path, survive_ctrl_c: bool = False) -> str:
    """The run.sh that screen runs. python is the argv's interpreter and is not needed again here. Ctrl-C
    reaches bash as well as the program, and when the program dies of it bash ends too, before the exit line.
    survive_ctrl_c keeps bash going; the program still gets the signal, since a trap is not passed on."""
    console = shlex.quote(str(Path(record) / "console.log"))
    status = shlex.quote(str(Path(record) / "status.txt"))
    stamp = "$(date '+%F %T')"
    lines = ["#!/usr/bin/env bash", f"cd {shlex.quote(str(launch_dir))} || exit 1"]
    if tmpdir:
        lines.append(f"export TMPDIR={shlex.quote(tmpdir)}")
    if survive_ctrl_c:
        lines.append("trap : INT")
    # what came before can end inside a line, in both files: each of these two counts only at the start of one
    lines += [f"printf '\\n### bioflux attempt {attempt} started %s\\n' \"{stamp}\" >> {console}",
              f"printf '\\nstarted %s\\n' \"{stamp}\" >> {status}",
              f"{shlex.join(argv)} >> {console} 2>&1",
              "code=$?",
              f'echo "exit $code {stamp}" >> {status}']
    if summarize:
        summary = shlex.quote(str(Path(record) / "summary.json"))
        errors = shlex.quote(str(Path(record) / "summary.err"))
        lines.append(f'claude -p {_dq(f"/summarize {output_dir}")} --allowedTools Read --output-format json'
                     f" > {summary} 2> {errors} || true")
    lines.append("exit $code")
    return "\n".join(lines) + "\n"


def failed_logs_from_console(console: Path, launch_dir: Path, step_lines: dict | None = None) -> list[Path]:
    """The logs of the error blocks in the console's last attempt, relative ones resolved against launch_dir.
    A command run's console is read with monitor.yaml's step_lines; without them it is read as Snakemake's."""
    try:
        lines = Path(console).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []
    last = split_attempts(lines)[-1]
    logs: list[Path] = []
    for block in (parse_step_lines(last, step_lines) if step_lines else parse_console(last)).errors:
        for text in block.logs:
            path = Path(text)
            path = path if path.is_absolute() else Path(launch_dir) / path
            if path not in logs:
                logs.append(path)
    return logs


def unlock(python: str, launch_dir: Path, snakefile: str, config: Path) -> None:
    subprocess.run([python, "-u", "-m", "snakemake", "--unlock", "-s", snakefile, "--configfile", str(config)],
                   cwd=launch_dir, capture_output=True, text=True, check=True)


# ------------------------------------------------------------------ the registry and screen

def registry_path() -> Path:
    return config_dir() / "runs.tsv"


def _field(value) -> str:
    return re.sub(r"[\t\r\n]+", " ", "" if value is None else str(value))


def append_registry(row: dict) -> None:
    path = registry_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    line = "\t".join(_field(row.get(key)) for key in REGISTRY_HEADER) + "\n"
    if not path.exists() or path.stat().st_size == 0:
        line = "\t".join(REGISTRY_HEADER) + "\n" + line
    elif not path.read_bytes().endswith(b"\n"):
        line = "\n" + line  # the last row was cut off, as by a full disk: this one must not land on its line
    with open(path, "a", encoding="utf-8") as handle:
        handle.write(line)


def registry_rows() -> list[dict]:
    """Every well-formed registry row, one per started attempt."""
    try:
        lines = registry_path().read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []
    rows = [line.split("\t") for line in lines[1:]]
    return [dict(zip(REGISTRY_HEADER, row, strict=True)) for row in rows if len(row) == len(REGISTRY_HEADER)]


def active_runs() -> list[dict] | None:
    """Registry rows whose screen session is alive, None when screen gave no answer."""
    rows = registry_rows()
    listing = screen_listing()  # one `screen -ls` for every row
    if listing is None:
        return None
    return [row for row in rows if row["screen_session"] and screen_alive(row["screen_session"], listing)]


def _started_lines(record: Path) -> int:
    return sum(1 for line in _read_text(record / "status.txt").splitlines() if STARTED_LINE.match(line.strip()))


def start_screen(session: str, script: Path) -> None:
    """Run the record's script in a detached session. screen can return before it lists the session, so wait
    until it does, or until the run has written its started line (one that ended at once is never listed):
    from then on the next launch.py sees this run."""
    before = _started_lines(script.parent)
    subprocess.run(["screen", "-dmS", session, "bash", str(script)], check=True)
    deadline = time.monotonic() + START_WAIT_SECONDS
    while _started_lines(script.parent) == before and not screen_alive(session) and time.monotonic() < deadline:
        time.sleep(0.1)


def run_preflight(repo: Path, config: Path, python: str, tmpdir: str | None = None) -> tuple[int, dict]:
    """Run <repo>/tools/preflight.py --json. Anything but a readable report counts as a FAIL."""
    env = dict(os.environ, TMPDIR=tmpdir) if tmpdir else None
    stderr = ""
    try:
        proc = subprocess.run([python, str(Path(repo) / "tools" / "preflight.py"), "--config", str(config), "--json"],
                              cwd=repo, capture_output=True, text=True, env=env, check=False)
        stderr = proc.stderr
        report = json.loads(proc.stdout)
        if not isinstance(report, dict) or not isinstance(report.get("checks"), list):
            raise TypeError("no checks in the report")
    except (OSError, ValueError, TypeError) as exc:
        message = f"could not run or read it: {exc}"
        tail = "\n".join(stderr.strip().splitlines()[-20:])
        if tail:
            message += f"\nits last stderr lines:\n{tail}"
        return 2, {"checks": [{"name": "preflight", "status": "FAIL", "message": message,
                               "fix": "run tools/preflight.py by hand and fix what it reports"}]}
    return (proc.returncode if proc.returncode in (0, 1, 2) else 2), report


# ------------------------------------------------------------------ the launch

class Refusal(Exception):
    def __init__(self, code: int, result: str, reason: str, workflow: str | None = None,
                 preflight: dict | None = None):
        super().__init__(reason)
        self.code, self.result, self.reason = code, result, reason
        self.workflow, self.preflight = workflow, preflight


@dataclass
class Plan:
    name: str
    workflow: str
    attempt: int
    record: Path
    session: str
    launch_dir: Path
    output_dir: Path
    argv: list[str]
    info: dict
    unlock: bool
    resume: bool
    preflight: dict | None
    needs_accept: str | None = None  # the warnings text, when --accept-warnings is missing (dry run only)
    config: Path = field(default_factory=Path)
    snakefile: str = ""
    python: str = ""
    engine: str = "snakemake"
    program: str | None = None  # the command engine's program, as a full path
    step_lines: dict | None = None  # the command engine's console patterns
    settings: dict = field(default_factory=dict)  # monitor.yaml's launch block
    runs_seen: tuple = (None, None)  # _runs_seen of the output folder when the plan was made

    def refuse(self, code: int, result: str, reason: str) -> Refusal:
        return Refusal(code, result, reason, self.workflow, self.preflight)


def _name(text: str) -> str:
    if not NAME_PATTERN.fullmatch(text):
        raise argparse.ArgumentTypeError("use letters, digits, '_' and '-' only")
    return text


def _parser() -> argparse.ArgumentParser:
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(prog="launch.py", description="Start a workflow run in a screen session.")
    parser.add_argument("--config", type=Path, required=True, help="the run config (YAML)")
    parser.add_argument("--name", type=_name, required=True, help="short run name, [A-Za-z0-9_-]+")
    parser.add_argument("--cores", type=int,
                        help="default: the config's cores_key from monitor.yaml; not with the command engine")
    parser.add_argument("--resume", action="store_true", help="start the next attempt in the newest record")
    parser.add_argument("--accept-warnings", action="store_true", help="start although the preflight warns")
    parser.add_argument("--summarize-at-end", action="store_true", help="run claude -p /summarize when the run ends")
    parser.add_argument("--dry-run", action="store_true", help="show the plan and the preflight, create nothing")
    parser.add_argument("--json", action="store_true", help="print one JSON object instead of text")
    parser.add_argument("--python", default=sys.executable, help="default: this interpreter")
    parser.add_argument("--tmpdir", help="TMPDIR for the run, default: tmpdir in machine.json, else the inherited one")
    parser.add_argument("--conda-prefix", help="default: conda_prefix in machine.json; not with the command engine")
    parser.add_argument("--monitor", type=Path, default=here / "monitor.yaml", help="default: tools/monitor.yaml")
    parser.add_argument("--repo", type=Path, default=here.parent, help="the launch folder, default: above tools/")
    return parser


def _record_name(record: Path) -> str | None:
    """The run name in a record's launch.json, None when it names none."""
    try:
        info = json.loads((record / "launch.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    name = info.get("name") if isinstance(info, dict) else None
    return name if isinstance(name, str) and name else None


def refused_extra(extra: list[str]) -> tuple[str, str] | None:
    """The first Snakemake argument after -- that launch.py refuses, as (the argument, the option it
    means), also when argparse would read it as an abbreviation (--delete-all, --dir) or a cluster (-nd)."""
    for word in extra:
        if word.startswith("--"):
            key = word.split("=", 1)[0]
            for full, shortest in REFUSED_LONG:
                if key.startswith(shortest) and full.startswith(key):
                    return word, full
        elif word[:1] == "-" and word[1:2].isalpha():
            for letter in word[1:]:
                if letter in "dC":
                    return word, "--directory" if letter == "d" else "--config"
                if letter not in SNAKEMAKE_FLAGS:
                    break
    return None


def _command_argument_refusal(args: argparse.Namespace, extra: list[str]) -> str | None:
    """Why the command engine refuses an argument it was given: its command is run as monitor.yaml writes it."""
    if args.cores is not None:
        return ("--cores is refused: the command in tools/monitor.yaml is run as written and takes no core "
                "count from launch.py; a core setting belongs in the run config")
    if args.conda_prefix is not None:
        return ("--conda-prefix is refused: it is for Snakemake's conda environments; this workflow's command "
                "runs in the environment launch.py is started from")
    if extra:
        return (f"arguments after -- ({shlex.join(extra)}) are refused: they are for Snakemake, and the command "
                "in tools/monitor.yaml is run as written; change the run config instead")
    return None


def _load_config(path: Path):
    """What a run config holds. A ValueError names the file and the place, without the text there."""
    try:
        return yaml.safe_load(path.read_text(encoding="utf-8"))
    except (ValueError, yaml.YAMLError) as exc:
        raise ValueError(f"{path}: {yaml_problem(exc)}") from exc


def _attempts_so_far(record: Path) -> int:
    marked = [int(m[1]) for line in _read_text(record / "console.log").splitlines() if (m := ATTEMPT_LINE.match(line))]
    return max(max(marked, default=0), _started_lines(record))


def _starts_seen(record: Path) -> tuple[int, str]:
    """What changes when a record gains an attempt: the number of attempts that began, and command.txt, which
    has the new command before its session exists."""
    return _attempts_so_far(record), _read_text(record / "command.txt")


def _runs_seen(output_dir: Path) -> tuple[Path | None, tuple[int, str] | None]:
    """What changes when another launch.py starts a run or an attempt in an output folder, also before screen
    lists it: the newest record, and what _starts_seen says of it."""
    newest = _newest_record(output_dir)
    return newest, _starts_seen(newest) if newest else None


def _session_name(record: Path, attempt: int) -> str:
    return f"bioflux-{record.name}" + (f"-a{attempt}" if attempt > 1 else "")


def _attempt_config(record: Path, attempt: int) -> Path:
    """The config copy an attempt of a command ran with: every resume leaves config-attempt-<n>.yaml. Attempt 1
    has one only when the record's first start never ran, else its settings are in config.yaml."""
    copy = record / f"config-attempt-{attempt}.yaml"
    return record / "config.yaml" if attempt == 1 and not copy.exists() else copy


def _same_value(old, new) -> bool:
    """Whether two YAML values are the same, the order of a mapping's keys aside. Python's == would call true
    and 1 equal, and .nan different from itself."""
    if type(old) is not type(new):
        return False
    if isinstance(old, dict):
        return old.keys() == new.keys() and all(_same_value(old[key], new[key]) for key in old)
    if isinstance(old, list):
        return len(old) == len(new) and all(map(_same_value, old, new))
    return old == new or (old != old and new != new)  # noqa: PLR0124 (only .nan differs from itself)


def changed_keys(old: dict, new: dict, above: str = "") -> list[str]:
    """The dotted keys whose values differ between two run configs, never a value: a config can hold a token."""
    absent, changed = object(), []
    for key in [*old, *(key for key in new if key not in old)]:
        before, after = old.get(key, absent), new.get(key, absent)
        if isinstance(before, dict) and isinstance(after, dict):
            changed += changed_keys(before, after, f"{above}{key}.")
        elif not _same_value(before, after):
            changed.append(f"{above}{key}")
    return changed


def _compared_settings(record: Path, config: dict) -> tuple[int, Path, list[str] | None]:
    """The number of the record's newest attempt, the copy of the config it ran with, and the keys whose values
    differ in config, None when the copy cannot be read as a run config. A start that failed can have left the
    config of an attempt that never ran: only attempts that began count, and without one no key differs."""
    number = _attempts_so_far(record)
    copy = _attempt_config(record, number)
    if number == 0:
        return number, copy, []  # nothing ran, so there are no results made with other settings
    try:
        ran_with = yaml.safe_load(copy.read_text(encoding="utf-8"))
    except (OSError, ValueError, yaml.YAMLError):  # not printed: a YAML error quotes the line it stops at
        ran_with = None
    return number, copy, changed_keys(ran_with, config) if isinstance(ran_with, dict) else None


def _named_keys(changed: list[str]) -> str:
    return ", ".join(changed[:10]) + (f" and {len(changed) - 10} more" if len(changed) > 10 else "")


def _settings_warning(record: Path, config: dict) -> dict | None:
    """The WARN for a resume whose run config differs from the newest attempt's, None when it does not."""
    number, copy, changed = _compared_settings(record, config)
    if changed is None:
        return {"name": "resume", "status": "WARN",
                "message": f"these settings cannot be compared with the ones attempt {number} ran with: {copy} "
                           "cannot be read as a run config. The command may reuse results made with other settings",
                "fix": "ask the user what was changed since then; settings that change the result belong in a new "
                       "run with its own output folder and name"}
    if not changed:
        return None
    return {"name": "resume", "status": "WARN",
            "message": f"these settings differ from the ones attempt {number} ran with: {_named_keys(changed)}. The "
                       f"command may reuse results made with the old ones, which are in {copy}",
            "fix": "show the user each difference; settings that change the result belong in a new run with its "
                   "own output folder and name. Of a token or password say only that it changed"}


def _resume_warnings(record: Path, config: dict) -> list[dict]:
    """What makes a resume of a command doubtful: other settings, or a newest attempt that ended well."""
    warnings = [warning] if (warning := _settings_warning(record, config)) else []
    attempts = read_status(record / "status.txt")
    if attempts and attempts[-1].exit == 0:
        warnings.append({"name": "resume", "status": "WARN",
                         "message": f"the newest run ended with exit 0 on {attempts[-1].ended}: the command would "
                                    "run again and may replace its results",
                         "fix": "for a new analysis use a new output folder and name"})
    return warnings


def _used_folder_warning(record: Path, config: dict, output_key: str) -> dict:
    """The WARN for a new start of a command in an output folder whose newest record is this one. It comes also
    when nothing ran in that record: an older one can hold results."""
    message = (f"the output folder already holds run {_record_name(record) or record.name} (its record: {record}), so "
               "the command may go on in its folders, reuse its results and replace its files")
    number, copy, changed = _compared_settings(record, config)
    if changed is None:
        message += (f". These settings cannot be compared with the ones attempt {number} ran with: {copy} cannot be "
                    "read as a run config")
    elif changed:
        message += (f". These settings differ from the ones attempt {number} ran with: {_named_keys(changed)}; the "
                    f"old ones are in {copy}")
    return {"name": "output folder", "status": "WARN", "message": message,
            "fix": f"for a new analysis set {output_key} to a new folder; to go on with that run, use --resume with "
                   "its name"}


def _add_warnings(report: dict, warnings: list[dict]) -> None:
    """Add launch.py's own warnings about a command's output folder to the preflight's report. Snakemake needs
    none: it finds out itself what to run again."""
    report["checks"] += warnings
    summary = report.get("summary")
    if isinstance(summary, dict) and isinstance(summary.get("warn"), int):
        summary["warn"] += len(warnings)


def _resolve_prefix(prefix: str | None, base: str | Path | None) -> str | None:
    """A conda prefix as an absolute, normalized path: ~ expanded, a relative one taken from base (or the
    current folder), symbolic links resolved."""
    if not prefix:
        return None
    return os.path.realpath(os.path.join(str(base or "."), os.path.expanduser(prefix)))


def _failing_text(report: dict, statuses: tuple[str, ...]) -> str:
    lines = []
    for check in report["checks"]:
        if check.get("status") in statuses:
            lines.append(f"{check['status']}  {check.get('name')}: {check.get('message')}")
            if check.get("fix"):
                lines.append(f"      fix: {check['fix']}")
    return "\n".join(lines)


def _exclusive_refusal(rule: str, record: str, conda_prefix: str | None, others: list[dict]) -> str | None:
    for other in others:
        if (not conda_prefix or _same_folder(other["record"], record)
                or _resolve_prefix(other.get("conda_prefix"), other.get("launch_dir")) != conda_prefix):
            continue
        try:
            lines = (Path(other["record"]) / "console.log").read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            lines = []
        if not any(done[0] == rule for done in parse_console(split_attempts(lines)[-1]).finished):
            return (f"another run on the conda prefix {conda_prefix} has not finished {rule} yet "
                    f"(its record: {other['record']}); wait for it, then start this one")
    return None


def _first_line(path: Path) -> str | None:
    """The first line of a text file, None when it cannot be read."""
    try:
        with open(path, encoding="utf-8", errors="replace") as handle:
            return handle.readline().strip()
    except OSError:
        return None


def _lock_folder_refusal(pattern: str | None, output_dir: Path) -> str | None:
    """Why lock folders stop a start of the command engine: each folder under output_dir that matches
    launch.lock_glob, with the first line of its info.txt. A file is no lock. Nothing is removed here."""
    held = lock_folders(pattern, output_dir)
    if not held:
        return None
    lines = []
    for folder in held:
        first = _first_line(folder / "info.txt")
        note = f"info.txt: {first}" if first else "no info.txt to read"
        lines.append(f"  {folder} ({note})")
    return (f"the output folder {output_dir} is locked: a run is using it, or a killed run left the lock behind:\n"
            + "\n".join(lines)
            + "\nWait for a run that is still going. The process named there can be gone while a step it started still "
              "works, and the run can be on another machine, in a container or another user's: look there with "
              '"ps -ef" first. Only when no process of that run is left, the user removes the lock folder '
              "(launch.py never removes one) and starts again")


def _unlock_command(args: argparse.Namespace, settings: dict, launch_dir: Path) -> str:
    """How a user clears the Snakemake lock by hand, as the last lines of a refusal."""
    command = [args.python, "-m", "snakemake", "--unlock", "-s", settings["snakefile"], "--configfile",
               str(args.config.resolve())]
    return f"with this command, from {launch_dir}:\n  {shlex.join(command)}"


def _other_hosts_refusal(launch_dir: Path, clear: str) -> str | None:
    """Why a Snakemake lock stops a start, also a resume, when it may belong to a run on another machine: all runs
    of a repository share the launch folder, and only a record tells of a run there. Such a run has begun, has no
    exit line, and its record names another host. A record that cannot be read says nothing."""
    found = {}
    for row in registry_rows():
        record = Path(row["record"])
        if not row["record"] or not _same_folder(row["launch_dir"], str(launch_dir)):
            continue
        host, attempts = recorded_host(record, _read_json(record / "launch.json")), read_status(record / "status.txt")
        if host and host != socket.gethostname() and attempts and attempts[-1].exit is None:
            found[row["record"]] = f"  on {host}: python tools/status.py --record {shlex.quote(row['record'])}"
    if not found:
        return None
    return (f"the Snakemake lock in {launch_dir} may belong to a run on another machine: launch.py cannot see that "
            "run from here, and its last attempt has no exit line. Check it on that host first:\n"
            + "\n".join(found.values())
            + "\nWait for a run that is still going. When it is no longer running, resume from that host, where "
              "launch.py can see it, or, if no other user runs Snakemake in this folder, the user clears the lock "
            + clear)


def _other_users_lock(locks: Path) -> str | None:
    """The name of another user who holds a Snakemake lock file, None when all of them are yours."""
    for path in sorted(locks.iterdir()):
        try:
            owner = path.stat().st_uid
        except FileNotFoundError:
            continue  # let go a moment ago
        if owner != os.getuid():
            return user_name(owner)
    return None


def _end_the_record(record: Path, begun: bool) -> str:
    """How a user ends the record of a run that is over and wrote no exit line, as the last lines of a refusal. The
    command appends the exit line of a killed run, on a line of its own (the run can have ended inside one). An exit
    line counts only after a started line, so an attempt that has not begun gets that too."""
    now = "\"$(date '+%F %T')\""
    lines, stamps = (r"\nexit 137 %s\n", now) if begun else (r"\nstarted %s\nexit 137 %s\n", f"{now} {now}")
    return ("the user who wants to start the new run ends its record with this command in a terminal, and then starts "
            f"again, also with --resume:\n  printf '{lines}' {stamps} >> {shlex.quote(str(record / 'status.txt'))}")


def _refuse_a_run_elsewhere(refuse, record: Path | None) -> None:
    """Refuse a start beside a newest record that was started on another host or by another user and whose last
    attempt has no exit line: neither its session nor its processes can be seen from here. A record in which no
    attempt has begun passes only when launch.py noted there that the start failed (not_started.txt)."""
    elsewhere = started_elsewhere(record, _read_json(record / "launch.json")) if record else None
    if elsewhere is None:
        return
    attempts = read_status(record / "status.txt")
    if (attempts and attempts[-1].exit is not None) or not_started(record) is not None:
        return
    kind, name = elsewhere
    end = _end_the_record(record, bool(attempts))
    if attempts:
        why, live = "its last attempt has no exit line", "still be live"
    else:
        why, live = "no attempt has begun there", "be about to begin"
    if kind == "host":
        raise refuse(2, "refused", f"the newest run record {record} was started on the host {name} and {why}, so that "
                                   f"run may {live} there; check that run on {name} first. If it is certainly over, "
                                   "resume it from there, or use a new output folder. If it is certainly over and "
                                   f"cannot be resumed there (the host is gone or has a new name), {end}")
    raise refuse(2, "refused", f"the newest run record {record} was started by the user {name} and {why}, so that run "
                               f"may {live}: launch.py cannot see another user's run. Check with {name} first. If it is "
                               f"certainly over, {name} can resume it, or use a new output folder. If it is certainly "
                               f"over and {name} cannot resume it ({name} has left, for example), {end}")


def _nothing_to_resume(output_dir: Path) -> bool:
    """Whether the output folder has no run record. A folder that cannot be read may have one: --resume then says
    what is wrong with it."""
    try:
        return _newest_record(output_dir) is None
    except OSError:
        return False


def _check_running(refuse, args: argparse.Namespace, settings: dict, launch_dir: Path, output_dir: Path,
                   resume_record: Path | None, conda_prefix: str | None) -> bool:
    """Refusals 5 to 7: runs and locks in the way. Returns whether a stale lock is to be cleared."""
    others = active_runs()
    if others is None:
        raise refuse(2, "refused", "screen -ls gives no answer, so launch.py cannot tell whether a run is going; try "
                                   "again in a moment. If it stays so, run screen -ls yourself: it says what is wrong")
    for row in others:
        if _same_folder(row.get("output_dir", ""), str(output_dir)):
            raise refuse(2, "refused", f"a run is already active on the output folder {output_dir} "
                                       f"(its record: {row['record']}); wait for it or stop it first")
    if settings["engine"] == "command":  # its locks are folders; Snakemake's lock and processes mean nothing to it
        reason = _lock_folder_refusal(settings.get("lock_glob"), output_dir)
        if reason:
            raise refuse(2, "refused", reason)
        return False
    locks = launch_dir / ".snakemake" / "locks"
    locked = locks.is_dir() and any(locks.iterdir())
    if locked:
        for row in others:
            if _same_folder(row.get("launch_dir", ""), str(launch_dir)):
                raise refuse(2, "refused", f"a run is already active in {launch_dir} (it holds {locks}; "
                                           f"its record: {row['record']}); wait for it or stop it first")
        pids = live_snakemake_pids(launch_dir)
        if pids:
            raise refuse(2, "refused", f"a Snakemake process is already active in {launch_dir} "
                                       f"(PID {', '.join(map(str, pids))}); wait for it or stop it first")
        clear = _unlock_command(args, settings, launch_dir)
        holder = _other_users_lock(locks)
        if holder:
            raise refuse(2, "refused",
                         f"the Snakemake lock in {launch_dir} belongs to the user {holder}, whose run launch.py cannot "
                         f"see: it may still be going. Ask {holder} first, and wait for a run that is still going. "
                         f"Only when it is certainly over is this a stale lock, and the user clears it {clear}")
        reason = _other_hosts_refusal(launch_dir, clear)
        if reason:
            raise refuse(2, "refused", reason)
        if not args.resume and _nothing_to_resume(output_dir):
            raise refuse(2, "refused",
                         f"stale lock in {launch_dir}: no run started by launch.py and no Snakemake process of "
                         f"yours is active there. The output folder {output_dir} has no run to resume: a run on "
                         "another output folder, or one started by hand, was killed and left the lock. If launch.py "
                         "started that run and it is to go on, resume it with its own config and name, which clears "
                         f"the lock. Else, if no other user runs Snakemake in this folder, the user clears it {clear}")
        if not args.resume:
            raise refuse(2, "refused",
                         f"stale lock in {launch_dir}: no run started by launch.py and no Snakemake process of "
                         "yours is active there; if no other user runs Snakemake in this folder, --resume clears "
                         f"the lock and continues the newest record in {output_dir / 'bioflux' / 'runs'}")
    rule = settings.get("exclusive_until_rule")
    if rule:
        reason = _exclusive_refusal(rule, str(resume_record or ""), conda_prefix, others)
        if reason:
            raise refuse(2, "refused", reason)
    return bool(locked)


def _make_plan(args: argparse.Namespace, extra: list[str], seen: dict) -> Plan:
    """Every refusal, in order. Read-only: nothing is created here. seen gets the workflow and the preflight's
    report as soon as they are known, for the refusals that come after them."""
    def refuse(code: int, result: str, reason: str) -> Refusal:
        return Refusal(code, result, reason, seen["workflow"], seen["preflight"])

    refused = refused_extra(extra)
    if refused and refused[1] == "--directory":
        raise refuse(2, "refused", f"{refused[0]} after -- would make Snakemake run in another folder and move "
                                   ".snakemake away from the launch folder, where launch.py checks the lock; "
                                   "launch.py always runs Snakemake in the repository")
    if refused and refused[1] in ("--configfiles", "--config"):
        raise refuse(2, "refused", f"{refused[0]} after -- would change the run config behind launch.py's checks and "
                                   "record; put the setting into the run config given with --config")
    if refused:
        raise refuse(2, "refused", f"{refused[0]} after -- would make Snakemake delete outputs or environments "
                                   f"({refused[1]}); deleting them is the user's job: show the user the "
                                   "command instead")
    try:
        facts = load_machine_facts()
    except (ValueError, OSError) as exc:
        raise refuse(2, "refused", f"machine.json cannot be used: {exc}; {REPAIR_MACHINE_JSON}") from exc
    for key in ("tmpdir", "conda_prefix", "downloads_dir"):
        if facts.get(key) is not None and not isinstance(facts[key], str):
            raise refuse(2, "refused", f"machine.json: {key} must be a folder path (text); {REPAIR_MACHINE_JSON}")
    try:
        monitor = load_monitor(args.monitor)
        config = _load_config(args.config)
    except (ValueError, OSError) as exc:
        raise refuse(2, "refused", f"cannot read the monitor file or the config: {exc}") from exc
    if not isinstance(config, dict):
        raise refuse(2, "refused", f"{args.config} must contain a YAML mapping")
    settings = monitor["launch"]
    engine = settings["engine"]
    seen["workflow"] = monitor["workflow"]
    launch_dir = args.repo.resolve()
    config_path = args.config.resolve()
    program = None
    absent = object()  # tells a missing key from an empty value
    out_value = dotted_get(config, settings["output_dir_key"], absent)
    if engine == "command":
        reason = _command_argument_refusal(args, extra)
        if reason:
            raise refuse(2, "refused", reason)
        word = build_command_argv(settings["command"], config_path)[0]
        program = find_program(word, launch_dir)
        if program is None:
            raise refuse(2, "refused", f"launch.command's program {word} is not found on PATH: activate the workflow's "
                                       "environment and start again")
        if out_value is absent:  # a typo must not put the lock check and the records in the repository
            raise refuse(2, "refused", f"{args.config} has no {settings['output_dir_key']} (the output folder); "
                                       "set it to a folder for this run, or correct launch.output_dir_key in "
                                       "tools/monitor.yaml")
        try:
            output_dir = resolve_output_dir(out_value, launch_dir)
        except ValueError as exc:
            raise refuse(2, "refused", f"{args.config}: {settings['output_dir_key']} {exc}") from exc
        recorded_output, cores, conda_prefix = str(output_dir), None, None
    else:
        if not isinstance(out_value, str) or not out_value:
            raise refuse(2, "refused", f"{args.config} has no {settings['output_dir_key']} (the output folder)")
        output_dir = Path(out_value) if Path(out_value).is_absolute() else launch_dir / out_value
        recorded_output = out_value
        cores = args.cores if args.cores is not None else (
            dotted_get(config, settings["cores_key"]) if settings.get("cores_key") else None)
        if isinstance(cores, bool) or not isinstance(cores, int) or cores < 1:
            raise refuse(2, "refused", "no usable core count: pass --cores N")
        conda_prefix = _resolve_prefix(args.conda_prefix or facts.get("conda_prefix"), launch_dir)
    tmpdir = args.tmpdir or facts.get("tmpdir") or None

    marker = settings.get("cleaned_marker")
    if marker and (output_dir / marker).exists():
        raise refuse(2, "refused", f"{output_dir} was cleaned ({marker} exists); use a new output folder")
    try:
        runs_seen = _runs_seen(output_dir)  # before the preflight, and before a record is read below
    except OSError:
        if args.resume:
            raise
        runs_seen = (None, None)  # the preflight says better what is wrong with the output folder
    resume_record = runs_seen[0] if args.resume else None
    if args.resume:
        if resume_record is None:
            raise refuse(2, "refused", f"nothing to resume: no run record under {output_dir / 'bioflux' / 'runs'}")
        recorded = _record_name(resume_record)
        if recorded and recorded != args.name and engine == "command":
            raise refuse(2, "refused", f"the newest run record in {output_dir} is run {recorded}, not {args.name}, and "
                                       f"only the newest run can be resumed. To go on with {args.name}, start it as a "
                                       "new run under a new name, with its own config")
        if recorded and recorded != args.name:
            raise refuse(2, "refused", f"a resumed run keeps its name {recorded}")
    _refuse_a_run_elsewhere(refuse, runs_seen[0])
    limit = settings.get("tmpdir_max_length")
    effective_tmp = tmpdir or os.environ.get("TMPDIR") or None
    if limit and effective_tmp and len(os.fsencode(effective_tmp)) > limit:
        raise refuse(2, "refused", f"TMPDIR is {len(os.fsencode(effective_tmp))} bytes, the limit is {limit}; "
                                    "pass a shorter --tmpdir")

    code, report = run_preflight(args.repo, config_path, args.python, tmpdir)
    seen["preflight"] = report
    if engine == "command" and runs_seen[0]:
        _add_warnings(report, _resume_warnings(resume_record, config) if resume_record else
                      [_used_folder_warning(runs_seen[0], config, settings["output_dir_key"])])
    if code == 2 or any(c.get("status") == "FAIL" for c in report["checks"]):
        raise refuse(2, "refused", "the preflight reports failures:\n" + _failing_text(report, ("FAIL",)))
    warning = None
    if (code == 1 or any(c.get("status") == "WARN" for c in report["checks"])) and not args.accept_warnings:
        warning = "the preflight warns:\n" + _failing_text(report, ("WARN",))

    try:
        locked = _check_running(refuse, args, settings, launch_dir, output_dir, resume_record, conda_prefix)
    except Refusal as other:
        if not warning:
            raise
        raise refuse(1, "needs_accept_warnings",  # the warning comes first in the order
                     f"{warning}\nand, apart from the warnings: {other.reason}\n--accept-warnings does not get past "
                     "that: settle it first, then look at the warnings again") from None
    if warning:
        warning += "\nRead them, then run again with --accept-warnings to start anyway"
        if not args.dry_run:
            raise refuse(1, "needs_accept_warnings", warning)

    attempt = runs_seen[1][0] + 1 if resume_record else 1
    record = resume_record or free_record_path(output_dir, args.name, datetime.now())
    session = _session_name(record, attempt)
    snakefile = settings.get("snakefile") or ""  # none with the command engine
    if engine == "command":
        argv = build_command_argv(settings["command"], config_path)
    else:
        argv = build_snakemake_argv(args.python, snakefile, config_path, cores, settings.get("sdm"), conda_prefix,
                                    args.resume, extra)
    info = {"workflow": monitor["workflow"], "name": args.name, "launch_dir": str(launch_dir),
            "output_dir": recorded_output, "screen_session": session, "config": str(config_path),
            "conda_prefix": conda_prefix, "tmpdir": effective_tmp, "cores": cores,
            "template_version": TEMPLATE_VERSION,
            "monitor_template_version": monitor["template_version"], "host": socket.gethostname(), "uid": os.getuid()}
    return Plan(args.name, monitor["workflow"], attempt, record, session, launch_dir, output_dir, argv, info,
                unlock=bool(locked and args.resume), resume=args.resume, preflight=report, config=config_path,
                snakefile=snakefile, python=args.python, engine=engine,
                step_lines=monitor["step_lines"] if engine == "command" else None, needs_accept=warning,
                settings=settings, runs_seen=runs_seen, program=program)


def _copy_log(log: Path, target: Path) -> None:
    target.mkdir(parents=True, exist_ok=True)
    destination, number = target / log.name, 2
    while destination.exists():
        destination, number = target / f"{log.name}.{number}", number + 1
    shutil.copy2(log, destination)


def _copy_failed_logs(plan: Plan) -> None:
    """Keep the last attempt's failed logs in the record: the resumed run may write them anew. One that cannot
    be copied is named on stderr, and does not stop the resume."""
    target = plan.record / "failed_logs" / f"attempt-{plan.attempt - 1}"
    for log in failed_logs_from_console(plan.record / "console.log", plan.launch_dir, plan.step_lines):
        try:
            if log.is_file():
                _copy_log(log, target)
        except OSError as exc:
            print(f"launch.py: could not keep {log}: {exc.strerror or exc}; the resumed run may replace it",
                  file=sys.stderr)


def _take_lock(handle: int) -> bool:
    """Lock an open file. False when another launch.py kept it for LOCK_WAIT_SECONDS; True also on a file
    system that cannot lock, where only the second look at the runs is left."""
    deadline = time.monotonic() + LOCK_WAIT_SECONDS
    while True:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            if time.monotonic() >= deadline:
                return False
            time.sleep(0.2)
        except OSError:
            return True
        else:
            return True


@contextmanager
def _launch_lock(plan: Plan):
    """Let one launch.py at a time start a run. The lock ends with this process: the file stays, and screen
    does not inherit it (Python opens files so that a program it starts does not get them)."""
    try:
        config_dir().mkdir(parents=True, exist_ok=True)
        handle = os.open(config_dir() / "launch.lock", os.O_RDWR | os.O_CREAT, 0o666)
    except OSError:
        handle = None  # no lock file here: only the second look at the runs is left
    try:
        if handle is not None and not _take_lock(handle):
            raise plan.refuse(2, "refused", "another launch.py is starting a run; try again in a moment")
        yield
    finally:
        if handle is not None:
            os.close(handle)


def _look_again(plan: Plan, args: argparse.Namespace) -> None:
    """The refusals that another launch.py can have brought about since the plan was made. Under the lock no
    further run can be started, so this answer holds, also for the unlock."""
    locked = _check_running(plan.refuse, args, plan.settings, plan.launch_dir, plan.output_dir,
                            plan.record if plan.resume else None, plan.info["conda_prefix"])
    plan.unlock = locked and plan.resume
    now = _runs_seen(plan.output_dir)
    _refuse_a_run_elsewhere(plan.refuse, now[0])
    if now != plan.runs_seen:
        changed = (f", so the run record {plan.record} is no longer as it was when this resume was prepared"
                   if plan.resume else "")
        decide = "a resume is still needed" if plan.resume else "this run is still needed, with an output folder of its own"
        raise plan.refuse(2, "refused",
                          f"another launch.py has just started a run in {plan.output_dir}{changed}; look at that run "
                          f"with python tools/status.py --output-dir {shlex.quote(str(plan.output_dir))}, then "
                          f"decide whether {decide}")


def _name_the_session(plan: Plan) -> None:
    """Name the session after the record. Runs in two output folders can get the same record name in the same
    second; a shared session name would show one of them as running for as long as the other is."""
    plan.session = _session_name(plan.record, plan.attempt)
    if screen_alive(plan.session):
        plan.session = plan.session.replace("bioflux-", f"bioflux-{os.getpid()}-", 1)
    plan.info["screen_session"] = plan.session


def _set_the_note_aside(record: Path) -> None:
    """Rename the note of an earlier start that failed, if there is one: it says nothing about this try."""
    if not (record / NOT_STARTED).exists():
        return
    stem, number = f"{Path(NOT_STARTED).stem}-{datetime.now():%Y%m%d-%H%M%S}", 2
    target = record / f"{stem}.txt"
    while target.exists():  # a rename would replace it
        target, number = record / f"{stem}-{number}.txt", number + 1
    (record / NOT_STARTED).rename(target)


def _note_the_failed_start(plan: Plan, exc: Exception) -> None:
    """Say in a record in which no attempt has begun that its start failed. Without this line, another host or user
    could not tell the record from one whose run is about to begin, and would refuse every start beside it. When
    screen gives no answer the session may be there, so nothing is said."""
    listing = screen_listing()
    if listing is None or screen_alive(plan.session, listing) or _attempts_so_far(plan.record):
        return
    reason = " ".join(str(getattr(exc, "stderr", None) or exc).split())
    try:
        _set_the_note_aside(plan.record)
        (plan.record / NOT_STARTED).write_text(f"{datetime.now():%Y-%m-%d %H:%M:%S} could not start: {reason}\n")
    except OSError as failed:
        print(f"launch.py: warning: cannot write {plan.record / NOT_STARTED}: {failed}", file=sys.stderr)


def _start(plan: Plan, args: argparse.Namespace) -> None:
    """Start the planned run; main() holds the launch lock meanwhile."""
    _look_again(plan, args)
    if plan.unlock:
        pids = live_snakemake_pids(plan.launch_dir)
        if pids:
            raise plan.refuse(2, "refused", f"a Snakemake process is already active in {plan.launch_dir} "
                                            f"(PID {', '.join(map(str, pids))}); not unlocking")
        # before anything is written: a failed unlock leaves the record and the registry as they were
        unlock(plan.python, plan.launch_dir, plan.snakefile, plan.config)
    if not plan.resume:
        plan.record = make_record_dir(plan.output_dir, plan.name, datetime.now())
    _name_the_session(plan)
    row = {"started": datetime.now().strftime("%Y-%m-%d %H:%M:%S"), "workflow": plan.workflow,
           "name": plan.name, "output_dir": str(plan.output_dir), "record": str(plan.record),
           "screen_session": plan.session, "conda_prefix": plan.info["conda_prefix"],
           "launch_dir": str(plan.launch_dir)}
    try:
        append_registry(row)  # before the start: a run without a row would look like a stale lock
    except OSError as exc:
        _note_the_failed_start(plan, exc)
        made = "reused" if plan.resume else "created"
        raise plan.refuse(2, "refused", f"cannot write {registry_path()}: {exc}; the record folder {plan.record} "
                                        f"was {made} but no run was started") from exc
    try:
        _write_and_open(plan, args)
    except (OSError, subprocess.SubprocessError) as exc:
        _note_the_failed_start(plan, exc)
        raise


def _write_and_open(plan: Plan, args: argparse.Namespace) -> None:
    """Fill the record of the planned attempt and open its screen session."""
    if plan.resume:
        _set_the_note_aside(plan.record)  # from here on this attempt may begin
        _copy_failed_logs(plan)
        # also when it is the first config again: else an older copy, or that of a start that failed, passes for it
        shutil.copyfile(plan.config, plan.record / f"config-attempt-{plan.attempt}.yaml")
        with open(plan.record / "command.txt", "a", encoding="utf-8") as handle:
            handle.write(shlex.join(plan.argv) + "\n")
        _add_host(plan.record)  # before launch.json: when that is lost, host.txt says where the run is
        (plan.record / "launch.json").write_text(json.dumps(plan.info, indent=2) + "\n")
    else:
        write_record(plan.record, argv=plan.argv, config=plan.config, repo=plan.launch_dir, info=plan.info,
                     engine=plan.engine, program=plan.program)
    script = plan.record / "run.sh"
    script.write_text(inner_script(record=plan.record, launch_dir=plan.launch_dir, python=plan.python,
                                   argv=plan.argv, tmpdir=plan.info["tmpdir"], attempt=plan.attempt,
                                   summarize=args.summarize_at_end, output_dir=plan.output_dir,
                                   survive_ctrl_c=plan.engine == "command"))
    start_screen(plan.session, script)


def _payload(result: str, reason: str | None, args: argparse.Namespace, plan: Plan | None,
             refusal: Refusal | None = None) -> dict:
    data = {"result": result, "reason": reason, "name": args.name, "workflow": None, "attempt": None,
            "record": None, "session": None, "attach": None, "status_command": None, "output_dir": None,
            "launch_dir": None, "command": None, "program": None, "unlock": None, "preflight": None}
    if refusal is not None:
        data.update(workflow=refusal.workflow, preflight=refusal.preflight)
    if plan is not None:
        data.update(workflow=plan.workflow, attempt=plan.attempt, record=str(plan.record), session=plan.session,
                    attach=f"screen -r {shlex.quote(plan.session)}",
                    status_command=f"python tools/status.py --record {shlex.quote(str(plan.record))}",
                    output_dir=str(plan.output_dir), launch_dir=str(plan.launch_dir), command=plan.argv,
                    program=plan.program, unlock=plan.unlock, preflight=plan.preflight)
    return data


def _text(data: dict, plan: Plan) -> str:
    verb = "started" if data["result"] == "started" else "would start"
    lines = [f"{verb} {plan.workflow} run '{plan.name}', attempt {plan.attempt}",
             f"record:  {plan.record}", f"session: {plan.session}",
             f"command: {shlex.join(plan.argv)}"]
    if plan.program:
        lines.append(f"program: {plan.program}")
    if plan.unlock:
        lines.append("unlock:  the stale lock is cleared with snakemake --unlock first")
    if plan.preflight:
        lines.append("preflight:")
        for check in plan.preflight["checks"]:
            lines.append(f"  {check.get('status')}  {check.get('name')}: {check.get('message')}")
            if check.get("status") in ("WARN", "FAIL") and check.get("fix"):
                lines.append(f"        fix: {check['fix']}")
    if plan.needs_accept:
        lines.append("not started: run again with --accept-warnings to start with these warnings")
    lines += [f"attach:  {data['attach']}", f"status:  {data['status_command']}"]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    extra: list[str] = []
    if "--" in argv:
        split = argv.index("--")
        argv, extra = argv[:split], argv[split + 1:]
    try:
        args = _parser().parse_args(argv)
    except SystemExit as exc:
        return exc.code if isinstance(exc.code, int) else 2

    def emit(data: dict, text: str) -> None:
        print(json.dumps(data, indent=2) if args.json else text)

    seen: dict = {"workflow": None, "preflight": None}
    try:
        plan = _make_plan(args, extra, seen)
    except (Refusal, OSError) as exc:  # a traceback would exit 1, which says that the preflight warns
        refusal = exc if isinstance(exc, Refusal) else Refusal(
            2, "refused", f"cannot use the output folder or a file of this run: {exc}", **seen)
        emit(_payload(refusal.result, refusal.reason, args, None, refusal), f"launch.py: {refusal.reason}")
        return refusal.code
    if args.dry_run:
        if plan.needs_accept:
            data = _payload("needs_accept_warnings", plan.needs_accept, args, plan)
            emit(data, _text(data, plan))
            return 1
        data = _payload("would_start", None, args, plan)
        emit(data, _text(data, plan))
        return 0
    try:
        with _launch_lock(plan):
            _start(plan, args)
    except Refusal as refusal:
        emit(_payload(refusal.result, refusal.reason, args, None, refusal), f"launch.py: {refusal.reason}")
        return refusal.code
    except (OSError, subprocess.SubprocessError) as exc:
        detail = getattr(exc, "stderr", None) or exc
        reason = f"could not start: {str(detail).strip()} (record: {plan.record})"
        emit(_payload("refused", reason, args, None, Refusal(2, "refused", reason, plan.workflow, plan.preflight)),
             f"launch.py: {reason}")
        return 2
    data = _payload("started", None, args, plan)
    emit(data, _text(data, plan))
    return 0


if __name__ == "__main__":
    sys.exit(main())
