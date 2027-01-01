# bioflux-agent-template 0.3.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Shared preflight checks and the PASS/WARN/FAIL report.

Each workflow's own preflight.py imports this module. Standard library only.
Nothing here deletes anything; save_machine_facts is the only writer, and the functions that change
one fact write through it, one at a time: they lock machine.lock (an empty file that stays there).

machine.json, in $BIOFLUX_CONFIG_DIR (default ~/.config/bioflux), holds the machine facts:
protected_roots (folders the guard keeps read-only: databases, inputs), downloads_dir (the
shared downloads folder), tmpdir (TMPDIR for runs) and conda_prefix (the shared conda
environments).
"""
from __future__ import annotations

import fcntl
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from pathlib import Path

TEMPLATE_VERSION = "0.3.0"
PASS, WARN, FAIL = "PASS", "WARN", "FAIL"
GB = 1024**3
REPAIR_MACHINE_JSON = ("ask the user to repair machine.json; do not remove it: it lists the protected folders of all "
                       "workflows")
LOCK_WAIT_SECONDS = 10  # for another session that is changing machine.json


@dataclass
class Check:
    name: str
    status: str
    message: str
    fix: str = ""


# ---------------------------------------------------------------- reporting

def _count(checks: list[Check], status: str) -> int:
    return sum(1 for c in checks if c.status == status)


def exit_code(checks: list[Check]) -> int:
    if _count(checks, FAIL):
        return 2
    return 1 if _count(checks, WARN) else 0


def render_text(checks: list[Check]) -> str:
    lines = []
    for c in checks:
        lines.append(f"{c.status}  {c.name}: {c.message}")
        if c.status in (WARN, FAIL) and c.fix:
            lines.append(f"      fix: {c.fix}")
    lines.append(f"{_count(checks, PASS)} passed, {_count(checks, WARN)} warnings, "
                 f"{_count(checks, FAIL)} failures")
    return "\n".join(lines)


def render_json(checks: list[Check], workflow: str) -> str:
    data = {
        "workflow": workflow,
        "template_version": TEMPLATE_VERSION,
        "checks": [asdict(c) for c in checks],
        "summary": {"pass": _count(checks, PASS), "warn": _count(checks, WARN),
                    "fail": _count(checks, FAIL)},
    }
    return json.dumps(data, indent=2, sort_keys=True)


def report(checks: list[Check], workflow: str, as_json: bool) -> int:
    print(render_json(checks, workflow) if as_json else render_text(checks))
    return exit_code(checks)


# ------------------------------------------------------------ machine facts

def config_dir() -> Path:
    env = os.environ.get("BIOFLUX_CONFIG_DIR")
    return Path(env) if env else Path.home() / ".config" / "bioflux"


def load_machine_facts() -> dict:
    path = config_dir() / "machine.json"
    try:
        if not path.exists():
            return {}
        data = json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        raise ValueError(f"{path} is not valid JSON: {exc}") from exc
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path} is not valid UTF-8 text: {exc}") from exc
    except OSError as exc:
        raise ValueError(f"{path} cannot be read: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain a JSON object")  # noqa: TRY004 (its callers catch only ValueError)
    return data


def check_machine_facts() -> tuple[dict, Check | None]:
    try:
        return load_machine_facts(), None
    except ValueError as exc:
        return {}, Check("machine facts", FAIL, str(exc),
                         fix=REPAIR_MACHINE_JSON)


def save_machine_facts(facts: dict) -> Path:
    folder = config_dir()
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "machine.json"
    fd, tmp = tempfile.mkstemp(dir=folder, prefix=".machine.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w") as handle:
            json.dump(facts, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    return path


@contextmanager
def _machine_lock() -> Iterator[None]:
    """Let one session at a time read, change and write machine.json, so that none writes back an old copy.
    Where the lock file cannot be opened or locked, or another session keeps it for LOCK_WAIT_SECONDS (it may be
    suspended), the change goes on without it."""
    handle = None
    try:
        config_dir().mkdir(parents=True, exist_ok=True)
        handle = os.open(config_dir() / "machine.lock", os.O_RDWR | os.O_CREAT, 0o666)
        deadline = time.monotonic() + LOCK_WAIT_SECONDS
        while True:
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if time.monotonic() >= deadline:
                    break
                time.sleep(0.2)
    except OSError:
        pass
    try:
        yield
    finally:
        if handle is not None:
            os.close(handle)


def dotted_get(config: dict, key: str, default=None):
    node = config
    for part in key.split("."):
        if not isinstance(node, dict) or part not in node:
            return default
        node = node[part]
    return node


def yaml_problem(exc: Exception) -> str:
    """What is wrong with a YAML file, and where, without its text. str() of a YAML error quotes the line it
    stops at, and a run config can hold a token there."""
    def hide(match: re.Match) -> str:  # names from the file; single characters and <token kinds> say what is wrong
        return match[0] if re.fullmatch(r"\\?.|<[^<>]*>", match[0][1:-1]) else "'...'"

    parts = []
    for what in ("context", "problem"):
        text, mark = getattr(exc, what, None), getattr(exc, f"{what}_mark", None)
        if text:
            place = f" (line {mark.line + 1}, column {mark.column + 1})" if mark else ""
            parts.append(re.sub(r"'[^']*'|\"[^\"]*\"", hide, text) + place)
    return ": ".join(parts) or str(exc)


def resolve_output_dir(value, repo: Path) -> Path:
    """The output folder a command engine's run config names, as an absolute path with symbolic links resolved:
    None or "" is the repository, a leading ~ is expanded and a relative path is joined to the repository.
    Raises ValueError for a value that is not text."""
    if value is not None and not isinstance(value, str):
        raise ValueError(f"must be a folder path (text), not {value!r}")
    return Path(os.path.realpath(os.path.join(repo, os.path.expanduser(value or ""))))


def _absolute(path: str) -> str:
    return os.path.abspath(os.path.expandvars(os.path.expanduser(path)))


def _guarded_roots(facts: dict) -> list[str]:
    """The protected_roots entries the guard uses: absolute paths after ~ and $VAR, as guard.py reads them."""
    entries = facts.get("protected_roots")
    roots = []
    for entry in entries if isinstance(entries, list) else []:
        if isinstance(entry, str) and entry.strip():
            root = os.path.normpath(os.path.expandvars(os.path.expanduser(entry)))
            if os.path.isabs(root):
                roots.append(root)
    return roots


def _holds_repo(folder: str, repo: str | Path | None) -> bool:
    """Whether folder is the repository or contains it, comparing paths as written and resolved."""
    return repo is not None and _under(_absolute(str(repo)), [folder]) is not None


def check_protected_roots(facts: dict, repo: str | Path | None = None) -> Check:
    """PASS with the folders the guard keeps read-only. WARN when it protects no database or input folder (no
    machine.json, no usable protected_roots in it, or one that is no list), when it cannot use an entry (no text,
    or no absolute path after ~ and $VAR), when a protected root does not exist, or, given the repository, when a protected
    root is the repository or contains it (the guard then blocks every edit in it)."""
    entries = facts.get("protected_roots", [])
    unusable = [entry for entry in (entries if isinstance(entries, list) else [])
                if not _guarded_roots({"protected_roots": [entry]})]
    roots = _guarded_roots(facts)
    held = [root for root in roots if _holds_repo(root, repo)]
    missing = [root for root in roots if _is_missing(root)]
    kept = [root for root in roots if root not in missing]
    keeps = f"the guard keeps {len(kept)} folder(s) read-only: {', '.join(kept)}"
    none = "the guard protects no database or input folder until protected_roots lists them"
    setup = ("run the check-setup skill: it shows the database and input folders and adds them after "
             "the user agrees")
    problems, fixes = [], []
    if held:
        entry = "that entry" if len(held) == 1 else "those entries"
        call = f"remove_protected_roots({held!r})"
        problems.append("; ".join(f"the protected root {root} is or contains the repository {_absolute(str(repo))}"
                                  for root in held) + ", so the guard blocks every edit in the repository")
        fixes.append(f"show the user {entry}, and after their yes remove {entry} from protected_roots with "
                     f"preflight_lib.{call}, as the check-setup skill shows")
    if unusable:
        named = ", ".join(map(repr, unusable))
        problems.append(f"the guard cannot use {named} in protected_roots: an entry must be the full path of a "
                        "folder, as text")
        fixes.append(f"ask the user which folder is meant by {named}: they write its full path in machine.json")
    if missing:
        named = ", ".join(missing)
        problems.append(f"{named} in protected_roots does not exist, so nothing is protected there")
        fixes.append(f"connect the disk that {named} is on. If the path is wrong or the folder is gone for good, "
                     f"remove the entry after the user's yes with preflight_lib.remove_protected_roots({missing!r}), "
                     "as the check-setup skill shows, and add the right folder")
    if not problems and kept:
        return Check("protected roots", PASS, keeps)
    if unusable or missing:
        problems.append(keeps if kept else none)
    if not isinstance(entries, list):
        problems.append(f"protected_roots in {config_dir() / 'machine.json'} is not a list, so {none}")
        fixes.append(REPAIR_MACHINE_JSON)
    elif not roots:
        if not unusable:
            path = config_dir() / "machine.json"
            where = f"{path} lists no protected_roots" if path.exists() else f"there is no {path}"
            problems.append(f"{where}, so {none}")
        fixes.append(setup)
    return Check("protected roots", WARN, "; ".join(problems), fix="; ".join(fixes))


def add_protected_roots(paths: list[str], repo: str | Path | None = None) -> Path:
    """Add folders to protected_roots in machine.json, so that the guard keeps them read-only.

    Call it only after the user agreed to these exact folders, with repo naming the repository.
    Each is stored as an absolute path, once, after the entries already there; every other key is
    kept, and machine.json is created when missing. Returns its path. Raises ValueError, and writes
    nothing, for an empty path, a path that is the repository or contains it (given repo), a
    malformed machine.json, or a protected_roots that is not a list.
    """
    with _machine_lock():
        facts = load_machine_facts()
        entries = facts.get("protected_roots", [])
        if not isinstance(entries, list):  # a bad file, like the ValueErrors of load_machine_facts
            raise ValueError(f"protected_roots in {config_dir() / 'machine.json'} is not a list; "  # noqa: TRY004
                             "ask the user to repair it")
        seen = {_absolute(entry) for entry in entries if isinstance(entry, str) and entry.strip()}
        for path in paths:
            if not str(path).strip():
                raise ValueError("an empty path cannot be a protected root")
            absolute = _absolute(str(path))
            if _holds_repo(absolute, repo):
                raise ValueError(f"{absolute} is or contains the repository {_absolute(str(repo))}: protecting that "
                                 "folder would make the guard block every edit in the repository. Name the data "
                                 "folder itself")
            if absolute not in seen:
                entries.append(absolute)
                seen.add(absolute)
        facts["protected_roots"] = entries
        return save_machine_facts(facts)


def remove_protected_roots(paths: list[str]) -> Path:
    """Remove folders from protected_roots in machine.json; call it only after the user agreed to these exact folders.

    Entries are matched after the normalization add_protected_roots uses. A folder that is not listed
    is ignored, and every other key is kept. Returns machine.json's path. Raises ValueError, and
    writes nothing, for a malformed machine.json or a protected_roots that is not a list.
    """
    with _machine_lock():
        facts = load_machine_facts()
        entries = facts.get("protected_roots", [])
        if not isinstance(entries, list):
            raise ValueError(f"protected_roots in {config_dir() / 'machine.json'} is not a list; "  # noqa: TRY004
                             "ask the user to repair it")
        drop = {_absolute(str(path)) for path in paths if str(path).strip()}
        kept = [entry for entry in entries if not (isinstance(entry, str) and entry.strip() and _absolute(entry) in drop)]
        if "protected_roots" in facts:
            facts["protected_roots"] = kept
        return save_machine_facts(facts)


MACHINE_PATH_KEYS = ("conda_prefix", "tmpdir", "downloads_dir")


def set_machine_facts(updates: dict[str, str]) -> Path:
    """Record machine folders (MACHINE_PATH_KEYS) in machine.json; call it only after the user agreed to them.

    Each value is stored as an absolute, normalized path (~ expanded). Every other key is kept, and
    machine.json is created when missing. Returns its path. Raises ValueError, and writes nothing,
    for a key outside MACHINE_PATH_KEYS, a value that is not absolute after ~ expansion, or a
    malformed machine.json.
    """
    clean = {}
    for key, value in updates.items():
        if key not in MACHINE_PATH_KEYS:
            raise ValueError(f"{key} is not a machine fact that can be set; the keys are {', '.join(MACHINE_PATH_KEYS)}")
        expanded = os.path.expanduser(str(value))
        if not os.path.isabs(expanded):
            raise ValueError(f"{key}: {value} is not an absolute path; ask the user for the full folder")
        clean[key] = os.path.normpath(expanded)
    with _machine_lock():
        facts = load_machine_facts()
        facts.update(clean)
        return save_machine_facts(facts)


def check_conda_prefix(facts: dict, sdm: str | None) -> Check | None:
    """The shared conda folder is recorded; None when the workflow does not use conda."""
    if sdm != "conda":
        return None
    prefix = facts.get("conda_prefix")
    if isinstance(prefix, str) and prefix.strip():
        return Check("conda_prefix", PASS, f"conda_prefix: {prefix}")
    return Check("conda_prefix", WARN,
                 "no conda_prefix in machine.json: the first run builds every conda environment anew, often many GB",
                 fix="record the shared conda folder with the check-setup skill")


def _under(path: str, roots: list[str]) -> str | None:
    """The first root that path lies in or under, comparing paths as written and resolved."""
    for root in roots:
        for form in dict.fromkeys((path, os.path.realpath(path))):
            for top in dict.fromkeys((root, os.path.realpath(root))):
                if form == top or form.startswith(top.rstrip(os.sep) + os.sep):
                    return root
    return None


def _is_missing(path: str) -> bool:
    """Whether nothing exists at path. False when that cannot be seen: no permission, or a disk that does not answer."""
    try:
        os.stat(path)
    except (FileNotFoundError, NotADirectoryError):
        return True
    except (OSError, ValueError):
        return False
    return False


# A config key that names a database, by the words in it: bakta_db, refdb_root, or a path in a section called database.
DATABASE_KEY = re.compile(r"db(?![a-z])|database", re.IGNORECASE)


def _input_check(keys: list[str], folder: str, files: list[str], roots: list[str], base: Path) -> Check:
    """The Check for an input or database folder. files is empty when a key names the folder itself, else one file per key."""
    kind = "database" if all(DATABASE_KEY.search(key) for key in keys) else "input"
    covered = [_under(path, roots) for path in files or [folder]]
    if files and None not in covered:
        named = ", ".join(keys)
        return Check(f"{kind} folder {named}", PASS, f"the {kind} files in {folder} ({named}) are under the "
                                                     f"protected root {', '.join(dict.fromkeys(covered))}")
    if files:  # a file can be protected by itself, or lie elsewhere behind a link: name only the others
        keys = [key for key, root in zip(keys, covered, strict=True) if root is None]
    named = ", ".join(keys)
    name = f"{kind} folder {named}"
    if _holds_repo(folder, base):
        return Check(name, WARN,
                     f"the repository {_absolute(str(base))} lies in the {kind} folder {folder}, so the "
                     "guard cannot keep that folder read-only: it would block every edit in the repository",
                     fix=f"keep the {kind} files in a folder of their own outside the repository, and set "
                         f"{named} to {'the files there' if files else 'it'}")
    if not files and covered[0] is not None:
        return Check(name, PASS, f"{folder} is under the protected root {covered[0]}")
    if not files and _is_missing(folder):
        return Check(name, WARN, f"{folder} does not exist, so there is nothing to protect yet",
                     fix=f"correct {named} in the run config, connect the disk it is on, or get the database with the "
                         "get-databases skill" if kind == "database" else
                         f"correct {named} in the run config, or connect the disk it is on")
    what = f"the folder {folder} (it holds {named})" if files else folder
    return Check(name, WARN, f"{what} is not under a protected root, so the guard does not keep it read-only",
                 fix=f"after the user agrees, add it with preflight_lib.add_protected_roots(['{folder}'])")


def check_inputs_protected(config: dict, keys: list[str], facts: dict, base: Path) -> list[Check]:
    """One Check per input or database folder that the dotted config keys name (a key such as bakta_db is
    called a database folder in its Check, any other an input folder): WARN when it is not under a protected
    root, PASS when it is. For keys that name existing files it is the folder that holds them, with one Check
    for all its files. A relative path resolves against base (the repository); a missing key, or one whose
    value is not text, gives no check. A path that does not exist is not offered for protected_roots: its WARN
    says so. When the repository lies in an input folder, that folder gets one WARN
    that says so, which does not suggest protecting it."""
    roots = _guarded_roots(facts)
    folders: list[tuple[list[str], str, list[str]]] = []  # (the keys, the folder, the files the keys name)
    holders: dict[str, tuple[list[str], str, list[str]]] = {}
    for key in keys:
        value = dotted_get(config, key)
        if not isinstance(value, str) or not value.strip():
            continue
        path = os.path.normpath(os.path.join(base, os.path.expandvars(os.path.expanduser(value))))
        if not os.path.isfile(path):
            folders.append(([key], path, []))
            continue
        parent = os.path.dirname(path)
        if parent not in holders:
            holders[parent] = ([], parent, [])
            folders.append(holders[parent])
        holders[parent][0].append(key)
        holders[parent][2].append(path)
    return [_input_check(*folder, roots, base) for folder in folders]


# ------------------------------------------------------------------- checks

def _nearest_existing(path: Path) -> Path:
    path = Path(path)
    while not path.exists() and path != path.parent:
        path = path.parent
    return path


def folder_problem(path: Path) -> str | None:
    """Why this user cannot make or fill a folder at path, None when nothing is in the way: the nearest thing
    on the way to it that exists must be a folder this user may write to and enter."""
    nearest = None
    while nearest is None:
        try:
            nearest = _nearest_existing(path)
        except PermissionError:  # a folder above path may not be entered: it lies further up
            path = Path(path).parent
        except OSError as exc:
            return (f"{path} cannot be reached ({exc.strerror}); if it is on a network disk, check that the disk "
                    "is connected")
    if not nearest.is_dir():
        return f"{nearest} is not a folder"
    if not os.access(nearest, os.W_OK | os.X_OK):
        return f"you may not write to {nearest} or enter it"
    return None


def check_free_space(path: Path, need_gb: float, name: str) -> Check:
    probe = _nearest_existing(path)
    free_gb = shutil.disk_usage(probe).free / GB
    msg = f"{free_gb:.1f} GB free at {probe}, need {need_gb:g} GB"
    if free_gb < need_gb:
        return Check(name, FAIL, msg, fix="free up space or choose another location")
    if free_gb < 1.2 * need_gb:
        return Check(name, WARN, msg, fix="free space is tight; consider more headroom")
    return Check(name, PASS, msg)


def check_free_inodes(path: Path, need: int, name: str) -> Check:
    probe = _nearest_existing(path)
    stats = os.statvfs(probe)
    if stats.f_files == 0:  # btrfs, ZFS and others create inodes as needed
        return Check(name, PASS, f"the file system reports no inode limit at {probe}")
    free = stats.f_favail
    msg = f"{free} free inodes at {probe}, need {need}"
    if free < need:
        return Check(name, FAIL, msg, fix="remove many small files or choose another filesystem")
    if free < 1.2 * need:
        return Check(name, WARN, msg, fix="inodes are tight; consider another filesystem")
    return Check(name, PASS, msg)


def read_meminfo_total_gb() -> float:
    with open("/proc/meminfo") as handle:
        for line in handle:
            if line.startswith("MemTotal:"):
                return int(line.split()[1]) * 1024 / GB
    raise RuntimeError("MemTotal not found in /proc/meminfo")


def check_memory(need_gb: float, warn_gb: float | None = None) -> Check:
    total = read_meminfo_total_gb()
    msg = f"{total:.1f} GB total, need {need_gb:g} GB"
    if total < need_gb:
        return Check("memory", FAIL, msg, fix="run on a machine with more memory")
    if warn_gb is not None and total < warn_gb:
        return Check("memory", WARN, f"{msg}; {warn_gb:g} GB recommended",
                     fix="the largest steps may not fit")
    return Check("memory", PASS, msg)


def check_tmpdir(max_length: int | None, need_gb: float, tmpdir: str | Path | None = None) -> Check:
    """TMPDIR (or /tmp) exists, is short enough (in bytes, as socket paths count) and has room. A workflow
    that sets its own temporary folder passes it as tmpdir: it may not exist yet, so the room is then
    measured on its nearest existing parent."""
    own = tmpdir is not None
    tmp = str(tmpdir) if own else os.environ.get("TMPDIR") or "/tmp"
    name = "the workflow's temporary folder" if own else "TMPDIR"
    existing = Path(tmp)
    while own and not existing.exists() and existing != existing.parent:
        existing = existing.parent
    if not existing.exists():
        return Check("TMPDIR", FAIL,
                     f"TMPDIR={tmp} does not exist; Python falls back to /tmp without saying so",
                     fix="create the folder or point TMPDIR at an existing one")
    if not existing.is_dir():
        return Check("TMPDIR", FAIL, f"{name} {tmp}: {existing} is not a folder",
                     fix=f"point {name} at an existing folder")
    length = len(os.fsencode(tmp))
    if max_length is not None and length > max_length:
        return Check("TMPDIR", FAIL, f"{name} is {length} bytes long, limit {max_length}",
                     fix=f"use a shorter path for {name}")
    return check_free_space(existing, need_gb, "TMPDIR")


def check_command(name: str, why: str) -> Check:
    found = shutil.which(name)
    if found:
        return Check(name, PASS, f"found at {found}")
    return Check(name, FAIL, f"{name} not found on PATH ({why})",
                 fix=f"install {name} or activate the environment that provides it")


def _snakemake_version() -> str | None:
    """The version of the Snakemake that a run uses: launch.py starts it with this same Python, whatever
    snakemake is on the PATH."""
    try:
        out = subprocess.run([sys.executable, "-m", "snakemake", "--version"], capture_output=True,
                             text=True, timeout=60, check=True)
    except (OSError, subprocess.SubprocessError):
        return None
    return out.stdout.strip() or None


def _version_tuple(text: str) -> tuple[int, ...]:
    return tuple(int(m) for m in re.findall(r"\d+", text.split("+")[0]))


def check_snakemake(min_version: str) -> Check:
    version = _snakemake_version()
    if version is None:
        return Check("snakemake", FAIL, f"the Python in use, {sys.executable}, cannot run Snakemake, and a run "
                                         "would start with this Python",
                     fix="activate the workflow's conda environment, and start with its python")
    if _version_tuple(version) < _version_tuple(min_version):
        return Check("snakemake", FAIL, f"version {version} is below the minimum {min_version}",
                     fix="update Snakemake in the workflow's conda environment")
    return Check("snakemake", PASS, f"version {version} (minimum {min_version})")


def _conda_listing() -> tuple[dict[str, str], list[str]] | None:
    """What conda lists, as ({name: folder} of the environments it knows by name, the folders of all of them);
    None when conda cannot be asked. conda names base and the environments in its envs folders."""
    try:
        out = subprocess.run([os.environ.get("CONDA_EXE") or "conda", "info", "--json"], capture_output=True,
                             text=True, timeout=60, check=True)
        info = json.loads(out.stdout)
        names = {os.path.basename(env): env for env in info["envs"] if os.path.dirname(env) in info["envs_dirs"]}
        names["base"] = info["root_prefix"]
    except (OSError, subprocess.SubprocessError, ValueError, KeyError, TypeError):
        return None
    return names, info["envs"]


def check_conda_env(name_or_path: str, why: str) -> Check:
    """A conda environment the workflow needs exists. A value holding / is a folder, which must be an
    environment (a leading ~ is expanded); any other value is a name, which conda must list. WARN when
    conda cannot be asked, and when only the folder of a listed environment has that name: conda does not
    know it so (one made with -p outside its envs folders), but tools such as reticulate find it. The value
    usually comes from a run config, so it can also be missing or a number: FAIL."""
    label = "conda environment"
    if not isinstance(name_or_path, str) or not name_or_path.strip():
        return Check(label, FAIL, f"no environment is named: {name_or_path!r} ({why})",
                     fix="give the environment's name or its full folder, as text")
    if "/" in name_or_path:
        folder = os.path.expanduser(name_or_path)
        if os.path.isdir(os.path.join(folder, "conda-meta")):
            return Check(label, PASS, f"{folder} is a conda environment")
        problem = ("is not a conda environment (it has no conda-meta folder)" if os.path.isdir(folder)
                   else "does not exist")
        return Check(label, FAIL, f"{folder} {problem} ({why})",
                     fix="create the environment there, or name an existing one")
    listing = _conda_listing()
    if listing is None:
        return Check(label, WARN, f"conda cannot be asked whether the environment {name_or_path} exists ({why})",
                     fix="make conda runnable here, or give the environment's full folder instead of its name")
    names, folders = listing
    if name_or_path in names:
        return Check(label, PASS, f"{name_or_path} found at {names[name_or_path]}")
    namesakes = [folder for folder in folders if os.path.basename(folder) == name_or_path]
    if namesakes:
        return Check(label, WARN, f"conda knows no environment by the name {name_or_path}, only by folder: "
                                  f"{', '.join(namesakes)} ({why})",
                     fix="give the environment's full folder instead of its name")
    return Check(label, FAIL, f"conda lists no environment named {name_or_path} ({why})",
                 fix="create it or name an existing one; one outside conda's envs folders is named by its full folder")


def check_repo_root(repo_root: Path) -> Check:
    cwd = Path.cwd().resolve()
    if cwd != Path(repo_root).resolve():
        return Check("repository root", WARN, f"current folder is {cwd}, not {repo_root}",
                     fix="start Claude Code in the repository's top folder: in a subfolder the skills load, but the "
                         "guard does not")
    return Check("repository root", PASS, f"running inside {repo_root}")


def _is_filled(path: Path) -> bool | None:
    """Whether path is a folder or a file that holds something; None when it cannot be read, as a dead link."""
    try:
        return path.is_dir() or path.stat().st_size > 0
    except OSError:
        return None


def check_paths_exist(items: list[tuple[str, Path, list[str]]]) -> list[Check]:
    """One Check per folder: FAIL when it, or something for one of its markers (names or patterns), is not
    there, and WARN when only files of 0 bytes are there for a marker, as a cut-off download leaves them."""
    checks = []
    for label, folder, markers in items:
        folder = Path(folder)
        if not folder.is_dir():
            checks.append(Check(label, FAIL, f"{folder} does not exist",
                                fix=f"set the {label} location or install it"))
            continue
        missing, empty = [], []
        for marker in markers:
            seen = set()
            for match in folder.glob(marker):
                seen.add(_is_filled(match))
                if True in seen:
                    break
            if True not in seen:
                (empty if False in seen else missing).append(marker)
        if missing:
            checks.append(Check(label, FAIL, f"{folder} lacks {missing[0]}",
                                fix=f"the {label} folder looks incomplete; re-install it"))
        elif empty:
            checks.append(Check(label, WARN, f"{folder}: {', '.join(empty)} {'is' if len(empty) == 1 else 'are'} empty",
                                fix="the download may have been cut off, or the disk was full: check it or re-install"))
        else:
            checks.append(Check(label, PASS, f"{folder} looks complete"))
    return checks


# ------------------------------------------------- local reads (never printed)

def _open_text(path: Path):
    path = Path(path)
    with open(path, "rb") as raw:
        packed = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if packed else open
    return opener(path, "rt", encoding="utf-8", errors="replace")


def fastq_header_tag(path: Path, tag: str = "basecall_model_version_id") -> str | None:
    with _open_text(path) as handle:
        first = handle.readline()
    match = re.search(rf"(?:^|\s){re.escape(tag)}=(\S+)", first)
    return match.group(1) if match else None


def sample_reads(path: Path, n: int = 2000) -> Iterator[tuple[str, str]]:
    with _open_text(path) as handle:
        for _ in range(n):
            header = handle.readline()
            if not header:
                return
            seq = handle.readline()
            handle.readline()
            qual = handle.readline()
            if not qual:  # a truncated record: stop, do not yield half of it
                return
            yield seq.rstrip("\n"), qual.rstrip("\n")
