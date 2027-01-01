# bioflux-agent-template 0.3.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import ast
import json
import os
import re
import resource
import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from functools import cache
from itertools import pairwise
from pathlib import Path

import guard
import pytest

GUARD = Path(guard.__file__)
WORK_SECONDS = 0.2  # what the work of slowness() takes on a fast machine


@pytest.fixture
def tree(tmp_path, monkeypatch):
    for folder in ("db/gtdb", "db/my folder", "reads", "out_done/04.annotation", "out_failed/tmp", "scratch"):
        (tmp_path / folder).mkdir(parents=True)
    for out, last in (("out_done", "exit 0 2026-11-16 10:00:00"), ("out_failed", "exit 1 2026-11-16 10:00:00")):
        record = tmp_path / out / "bioflux/runs/20261116-090000-x"
        record.mkdir(parents=True)
        (record / "status.txt").write_text(f"started 2026-11-16 09:00:00\n{last}\n")
    config = tmp_path / "cfg"
    config.mkdir()
    (config / "machine.json").write_text(json.dumps(
        {"protected_roots": [str(tmp_path / "db"), str(tmp_path / "reads")]}))
    monkeypatch.setenv("BIOFLUX_CONFIG_DIR", str(config))
    return tmp_path


def run_guard(payload, *args):
    raw = payload if isinstance(payload, str) else json.dumps(payload)
    proc = subprocess.run([sys.executable, str(GUARD), *args], input=raw, capture_output=True, text=True,
                          check=False)
    return proc.returncode, proc.stdout, proc.stderr


@cache
def slowness():
    """How many times longer than on a fast machine a fixed piece of work takes here in processor time, at least 1."""
    start = time.process_time()
    for n in range(20_000):
        shlex.split(f"rm -rf folder/{n}")
    return max(1, (time.process_time() - start) / WORK_SECONDS)


@contextmanager
def in_few_seconds(label="one command", limit=5):
    """Fails when the hooks that run_guard starts in this block use limit seconds or more of processor time, or as much
    longer as this machine is slower. The time on the clock would also count how busy the machine is."""
    limit *= slowness()
    def used():
        children = resource.getrusage(resource.RUSAGE_CHILDREN)  # the processes that ended and were waited for
        return children.ru_utime + children.ru_stime
    before = used()
    yield
    seconds = used() - before
    assert seconds < limit, f"{seconds:.1f} s of processor time; {label}"


def bash(command, cwd):
    return {"hook_event_name": "PreToolUse", "tool_name": "Bash", "cwd": str(cwd),
            "tool_input": {"command": command}}


def run_with_deadline(payload, *args, seconds=1, prelude="", limit=60):
    """Runs the hook's entry function (guard.run) in a fresh process with a deadline of seconds, the real alarm
    and its handler, and the hook JSON on stdin (None leaves stdin open). prelude runs after import guard. A call
    still running limit seconds after it started is killed, and the test fails."""
    code = "\n".join(["import sys", f"sys.path.insert(0, {str(GUARD.parent)!r})", "import guard", prelude,
                      f"sys.exit(guard.run(sys.argv[1:], {seconds}))"])
    with subprocess.Popen([sys.executable, "-c", code, *args], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True) as proc:
        try:
            if payload is not None:
                out, err = proc.communicate(json.dumps(payload), timeout=limit)
            else:  # only the deadline can end the read
                proc.wait(timeout=limit)
                out, err = proc.stdout.read(), proc.stderr.read()
        except subprocess.TimeoutExpired:
            proc.kill()  # else leaving the with block would wait for the call without a limit
            proc.communicate()
            pytest.fail(f"the deadline did not end the call within {limit} s, so it was killed")
        return proc.returncode, out, err


def run_all(calls):
    """The answers of calls (each a function that runs the hook), run at the same time."""
    with ThreadPoolExecutor(len(calls)) as pool:
        return list(pool.map(lambda call: call(), calls))


CASES = [
    ("rm in db", "rm -rf {t}/db/gtdb", True),
    ("relative rm after cd", "cd {t} && rm -rf db/gtdb", True),
    ("cleanup by path", "./workflow/scripts/clean_workdir.sh --run", True),
    ("cleanup through bash", "bash workflow/scripts/clean_workdir.sh --run", True),
    ("cleanup through sh -c", "sh -c 'clean_workdir.sh --run'", True),
    ("cleanup listing only", "workflow/scripts/clean_workdir.sh", False),
    ("find -delete", "find {t}/db -name '*.tmp' -delete", True),
    ("find -exec rm", "find {t}/db -name '*.tmp' -exec rm {{}} +", True),
    ("mv out of reads", "mv {t}/reads/s1_R1.fastq.gz {t}/scratch/", True),
    ("mv into db", "mv {t}/scratch/x {t}/db/", True),
    ("rsync --delete into db", "rsync -a --delete {t}/scratch/ {t}/db/", True),
    ("redirect into db", "echo x > {t}/db/version.txt", True),
    ("rm in finished output", "rm -rf {t}/out_done/04.annotation", True),
    ("rm in failed output", "rm -rf {t}/out_failed/tmp", True),
    ("rm in scratch", "rm -rf {t}/scratch", False),
    ("wrapper and assignment", "FOO=1 nice -n 19 rm -r {t}/db/gtdb", True),
    ("a descriptor above 9 after the command", "rm -rf {t}/db/gtdb 2000>/dev/null", True),
    ("a descriptor above 9 before the command", "2000>/dev/null rm -rf {t}/db/gtdb", True),
    ("a descriptor above 9 into db", "echo x 10>{t}/db/version.txt", True),
    ("glob in db", "rm {t}/db/*.k2d", True),
    ("quoted path with space", 'rm -rf "{t}/db/my folder"', True),
    ("reading is fine", "ls {t}/db; cat {t}/db/version.json | head", False),
    ("dry run is fine", "snakemake -n --configfile config/x.yaml", False),
]


@pytest.mark.parametrize("label,command,blocked", CASES, ids=[c[0] for c in CASES])
def test_bash_commands(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# How the guard reads bash beyond the cases above: comments, here-documents, line
# continuations, quoted operators, file descriptors, reserved words and wrapper options.
PARSING_CASES = [
    ("comment ends at the newline", "cd {t} # into the tree\nrm -rf db/gtdb", True),
    ("apostrophe in a comment", "# let's tidy up\nrm -rf {t}/db/gtdb", True),
    ("here-document body is not run", "cat > {t}/scratch/a.sh <<'EOF'\nrm -rf {t}/db\nEOF", False),
    ("command after a here-document", "cat > {t}/scratch/a.md <<'EOF'\nIt's done.\nEOF\nrm -rf {t}/db/gtdb", True),
    ("line continuation", "rm -rf \\\n{t}/db/gtdb", True),
    ("quoted > is not a redirection", "grep -c '>' {t}/reads/s1.fa", False),
    ("escaped find parentheses", "find {t}/db \\( -name a -o -name b \\) -delete", True),
    ("file descriptor is not a target", "cd {t}/db && rm -f {t}/scratch/x 2>/dev/null", False),
    ("number before a spaced >", "cd {t}/db && rm -rf 2018 >/dev/null", True),
    ("reserved word before rm", "if [ -d {t}/db ]; then rm -rf {t}/db/gtdb; fi", True),
    ("sudo option cluster", "sudo -Eu root rm -rf {t}/db", True),
    ("command substitution", "echo $(rm -rf {t}/db/gtdb)", True),
    ("cd inside sh -c stays there", "sh -c 'cd {t}/db'; rm -rf gtdb", False),
    ("a path in $'...'", "rm -rf $'{t}/db/gtdb'", True),
    ("bash -c $'...'", "bash -c $'rm -rf {t}/db'", True),
    ("two lines in bash -c $'...'", "bash -c $'cd {t}\\nrm -rf db'", True),
    ("an escaped quote in $'...'", "printf $'it\\'s # 1\\n'; rm -rf {t}/db/gtdb", True),
    ("an escaped backslash ends $'...'", "printf $'a\\\\'; rm -rf {t}/db/gtdb", True),
    ("a quote after $$ is a plain one", "echo $$'a\\'; rm -rf {t}/db/gtdb", True),
    ("a $'...' left open on a later line", "rm -rf {t}/db/gtdb\necho $'it\\'s", True),
    ("the text in $'...' is not run", "printf '%s' $'don\\'t; rm -rf {t}/db/gtdb'", False),
]


@pytest.mark.parametrize("label,command,blocked", PARSING_CASES, ids=[c[0] for c in PARSING_CASES])
def test_bash_parsing(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Reaching a protected place without naming a path inside it: through a parent, a glob or
# brace group that covers it, a wrapper, or a command that writes into it.
REACH_CASES = [
    ("rm the parent of db", "rm -rf {t}", True),
    ("rm * in the parent", "cd {t} && rm -rf *", True),
    ("glob prefix is an ancestor", "rm -rf {t}/d*", True),
    ("brace alternative names db", "rm -rf {t}/{{db,x}}", True),
    ("glob that cannot reach a place", "rm -f {t}/*.log", False),
    ("parent of a finished output", "rm -rf {t}/out*", True),
    ("mv the parent of reads", "mv {t} {t}.old", True),
    ("mv into a parent is fine", "mv {t}/scratch/x {t}/", False),
    ("find -delete from a parent", "find {t} -name '*.tmp' -delete", True),
    ("rsync --delete into a parent", "rsync -a --delete {t}/scratch/ {t}/", True),
    ("env options and assignments", "env -i FOO=1 rm -rf {t}/db/gtdb", True),
    ("env -C", "env -C {t}/db rm -rf gtdb", True),
    ("env -S", "env -S 'rm -rf {t}/db'", True),
    ("env -a", "env -a cleaner rm -rf {t}/db", True),
    ("env --argv0", "env --argv0 cleaner rm -rf {t}/db", True),
    ("exec", "exec rm -rf {t}/db", True),
    ("eval", "eval 'rm -rf {t}/db/gtdb'", True),
    ("cd inside eval carries on", "eval cd {t}/db; rm -rf gtdb", True),
    ("zsh -c", "zsh -c 'rm -rf {t}/db'", True),
    ("dash -c", "dash -c 'rm -rf {t}/db'", True),
    ("ksh -c", "ksh -c 'rm -rf {t}/db'", True),
    ("bash -euo pipefail -c", "bash -euo pipefail -c 'rm -rf {t}/db'", True),
    ("bash -eo pipefail -c, after a cd", "bash -eo pipefail -c 'cd {t} && mv db x'", True),
    ("bash -c, then -o with its value", "bash -c -eo pipefail 'rm -rf {t}/db'", True),
    ("bash -O extglob -euo pipefail -c", "bash -O extglob -euo pipefail -c 'rm -rf {t}/db'", True),
    ("bash -login -c", "bash -login -c 'rm -rf {t}/db'", True),
    ("bash -noprofile -norc -c", "bash -noprofile -norc -c 'rm -rf {t}/db'", True),
    ("bash --noprofile -posix -c", "bash --noprofile -posix -eo pipefail -c 'rm -rf {t}/db'", True),
    ("bash --rcfile FILE -c", "bash --rcfile ~/.bashrc -c 'rm -rf {t}/db'", True),
    ("bash -init-file FILE -ic", "bash -init-file ~/.bashrc -ic 'rm -rf {t}/db'", True),
    ("cleanup through bash -norc", "bash -norc workflow/scripts/clean_workdir.sh --run", True),
    ("bash -login -c in scratch is fine", "bash -login -c 'rm -rf {t}/scratch/x'", False),
    ("cleanup through bash -euo pipefail", "bash -euo pipefail workflow/scripts/clean_workdir.sh --run", True),
    ("snakemake in bash -euo pipefail -c",
     "bash -euo pipefail -c 'snakemake --delete-all-output -c 8 2>&1 | tee run.log'", True),
    ("bash -euo pipefail -c in scratch is fine", "bash -euo pipefail -c 'rm -rf {t}/scratch/x | tee log'", False),
    ("cleanup through exec", "exec ./clean_workdir.sh --run", True),
    ("cp into db", "cp {t}/scratch/x {t}/db/", True),
    ("cp -t into db", "cp -t {t}/db {t}/scratch/x", True),
    ("cp out of db is fine", "cp {t}/db/version.json {t}/scratch/", False),
    ("install into reads", "install -m 644 {t}/scratch/x {t}/reads/x", True),
    ("ln into db", "ln -sf {t}/scratch/x {t}/db/x", True),
    ("ln pointing into db is fine", "ln -s {t}/db/gtdb {t}/scratch/gtdb", False),
    ("tee into db", "echo x | tee -a {t}/db/log", True),
    ("dd of= into reads", "dd if=/dev/zero of={t}/reads/x bs=1 count=1", True),
    ("dd reading reads is fine", "dd if={t}/reads/x of={t}/scratch/x", False),
    ("rsync --remove-source-files from reads", "rsync -a --remove-source-files {t}/reads/ {t}/scratch/", True),
    ("rsync copying reads is fine", "rsync -a {t}/reads/ {t}/scratch/", False),
]


@pytest.mark.parametrize("label,command,blocked", REACH_CASES, ids=[c[0] for c in REACH_CASES])
def test_bash_reach(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_parent_reason_names_the_place(tree):
    code, _, err = run_guard(bash(f"rm -rf {tree}", tree))
    expected = (f"{tree} contains {tree}/db, which BioFlux treats as read-only (database, input or run output). "
                "Do not try another way. To write a new file, choose a folder outside it. If the user wants this "
                "change, show them the exact command; they run it themselves in a terminal.\n")
    assert (code, err) == (2, expected)


# A block that rests on a variable tells the way out; one that names the path does not. Each runs from db.
VARIABLE_CASES = [
    ("$NAME", 'ls > "$OUT/list.txt"', True),
    ("${NAME}", "OUT={t}/scratch; ls > ${{OUT}}/list.txt", True),
    ("a variable of the hook's environment", "rm -rf $BIOFLUX_CONFIG_DIR/../db", True),
    ("a substitution", "ls > $(pwd)/list.txt", False),
    ("a path written out", "ls > {t}/db/list.txt", False),
]


@pytest.mark.parametrize("label,command,noted", VARIABLE_CASES, ids=[c[0] for c in VARIABLE_CASES])
def test_reason_for_a_variable_tells_the_way_out(tree, label, command, noted):
    code, _, err = run_guard(bash(command.format(t=tree), tree / "db"))
    note = ("The guard cannot be sure of the variable's value here: if it names another folder, write the path out "
            "in full, or give the variable a name that the command has not used before. Do not try another way.")
    assert code == 2 and (note in err) is noted, err


def test_symlink_into_db_is_blocked(tree):
    (tree / "scratch/link").symlink_to(tree / "db/gtdb")
    assert run_guard(bash(f"rm -rf {tree}/scratch/link/", tree))[0] == 2
    write = {"tool_name": "Write", "cwd": str(tree), "tool_input": {"file_path": str(tree / "scratch/link/x.txt")}}
    assert run_guard(write)[0] == 2
    assert run_guard(bash(f"rm -rf {tree}/scratch", tree)) == (0, "", "")  # rm -rf does not follow it


@pytest.fixture
def links_tree(tree):
    """The tree plus a file f in db/gtdb and in <t>/new; a folder <t>/links with a symlink db to db/gtdb, a symlink
    f to the file there and a symlink s to scratch; <t>/plain, a folder with a file f; and <t>/newlinks, whose f is a
    symlink."""
    for folder in ("new", "links", "plain", "newlinks", "deep/a"):
        (tree / folder).mkdir(parents=True)
    for path in ("db/gtdb/f", "new/f", "new/other", "plain/f", "scratch/x.txt"):
        (tree / path).write_text("x\n")
    (tree / "links/db").symlink_to(tree / "db/gtdb")
    (tree / "links/f").symlink_to(tree / "db/gtdb/f")
    (tree / "links/s").symlink_to(tree / "scratch")
    (tree / "newlinks/f").symlink_to(tree / "new/f")
    (tree / "deep/a/links").symlink_to(tree / "links")
    return tree


# What a pattern reaches through symlinks that it matches itself. rm, find and mv take a symlink that is the last
# match away and leave its target alone, except with a / after it; other commands write through it. Each runs from
# <t>.
LINK_PATTERN_CASES = [
    ("rm through a matched link", "rm -rf links/*/*", True),
    ("rm a file through a matched link", "rm -f links/*/f*", True),
    ("rm a name behind a matched link", "rm -f links/d*/f", True),
    ("rm through two links", "rm -f deep/*/*/*/f", True),
    ("rm behind a link after the pattern", "rm -f dee*/a/links/db/f", True),
    ("find -delete behind a matched link", "find links/d*/* -delete", True),
    ("mv out from behind a matched link", "mv links/*/f scratch/", True),
    ("rm -rf empties a linked folder named with /", "rm -rf links/*/", True),
    ("find -delete in a linked folder named with /", "find links/*/ -delete", True),
    ("truncate a matched link", "truncate -s 0 links/f*", True),
    ("shred a matched link", "shred links/f*", True),
    ("tee to a matched link", "echo x | tee links/?", True),
    ("a redirection to a matched link", "echo x > links/f*", True),
    ("rsync --delete into a matched link", "rsync -a --delete new/ links/d*", True),
    ("sed -i --follow-symlinks on a matched link", "sed -i --follow-symlinks s/x/y/ links/f*", True),
    ("sed -i behind a matched link", "sed -i s/x/y/ links/d*/f", True),
    ("sed -i replaces a matched link", "sed -i s/x/y/ links/f*", False),
    ("sed -i replaces a matched link, in a loop", 'for f in links/f*; do sed -i.old s/x/y/ "$f"; done', False),
    ("cp onto what a pattern may match", "true; cp new/* links/", True),
    ("rm the links", "rm -f links/*", False),
    ("rm a link behind a matched link", "rm -f deep/*/links/f", False),
    ("mv the links", "mv links/* scratch/", False),
    ("mv replaces a link", "true; mv new/* links/", False),
    ("rm a name that no linked folder holds", "rm -f links/*/*.log", False),
    ("rm in folders without links", "rm -f plain/*; rm -rf p*/f", False),
    ("truncate in a folder without links", "truncate -s 0 plain/*", False),
]


@pytest.mark.parametrize("label,command,blocked", LINK_PATTERN_CASES, ids=[c[0] for c in LINK_PATTERN_CASES])
def test_a_pattern_is_followed_through_symlinks(links_tree, label, command, blocked):
    code, _, err = run_guard(bash(command, links_tree))
    assert (code, f"{links_tree}/db," in err) == ((2, True) if blocked else (0, False)), err


# cp writes through a symlink that is already where a file lands; rsync replaces it. Each runs from <t>.
LINK_COPY_CASES = [
    ("cp -r of the contents", "cp -r new/. links/", True),
    ("cp -a of the contents", "cp -a new/. links", True),
    ("cp -rT", "cp -rT new links", True),
    ("cp -r into a folder of its name", "cp -r new up/", True),
    ("cp -r of a pattern that matches a folder", "cp -r n[e]w up/", True),
    ("into a folder without links", "cp -r new/. plain/", False),
    ("from a folder of links", "cp -r newlinks/. links/", False),
    ("rsync of the contents", "rsync -a new/ links/", False),
    ("cp -r --remove-destination", "cp -r --remove-destination new/. links/", False),
    ("cp -n keeps what is there", "cp -rn new/. links/", False),
    ("cp --no-clobber", "cp -a --no-clobber new/. links/", False),
    ("cp --update=none", "cp -r --update=none new/. links/", False),
    ("cp -n of a pattern", "true; cp -n new/* links/", False),
    ("cp -n, then -i", "cp -rni new/. links/", True),
    ("cp --update=none, then -u", "cp -r --update=none -u new/. links/", True),
    ("cp --update=all", "cp -r --update=all new/. links/", True),
    ("cp -s, which makes symlinks", "cp -rs $PWD/new/. links/", False),
    ("cp -l, which makes hard links", "cp --recursive --link new/. links/", False),
    ("from a folder of links, whose files are copied", "cp -rL newlinks/. links/", True),
]


@pytest.mark.parametrize("label,command,blocked", LINK_COPY_CASES, ids=[c[0] for c in LINK_COPY_CASES])
def test_cp_of_a_folder_onto_links(links_tree, label, command, blocked):
    (links_tree / "up").mkdir()
    (links_tree / "up/new").symlink_to(links_tree / "links")
    code, _, err = run_guard(bash(command, links_tree))
    assert (code, f"{links_tree}/db," in err) == ((2, True) if blocked else (0, False)), err


# A symlink named outright: a program that removes, renames or replaces it leaves what it leads to alone, one that
# writes through it does not. Each runs from <t>; up/all leads to <t>, which contains db.
LINK_NAME_CASES = [
    ("rm", "rm -f links/f", False),
    ("rm -rf of a link to a folder", "rm -rf links/db", False),
    ("rm in a loop over names", "for s in f db; do rm -rf links/$s; done", False),
    ("rm of a link to a folder that contains db", "rm up/all", False),
    ("rm of a link to a run output", "rm up/out", False),
    ("unlink", "unlink links/f", False),
    ("mv away", "mv links/f links/db scratch/", False),
    ("mv in a loop over names", "for s in f; do mv links/$s links/${{s}}_1; done", False),
    ("mv onto a link", "mv new/f links/f", False),
    ("mv onto a link in a folder", "mv new/f links/", False),
    ("mv -T onto a link to a folder", "mv -T new/f links/db", False),
    ("ln -sf onto a link", "ln -sf {t}/new/f links/f", False),
    ("ln -sf in a loop over names", "for s in f; do ln -sf {t}/db/gtdb/$s links/$s; done", False),
    ("ln -sfn onto a link to a folder", "ln -sfn {t}/new links/db", False),
    ("ln -sfn onto a link from one of two folders", "cd plain || cd new; ln -sfn {t}/new {t}/links/db", False),
    ("ln -sfn onto a link beside a variable", "n=new; ln -sfn {t}/$n links/db", False),
    ("rename", "rename s/f/g/ links/f", False),
    ("git clean", "git clean -fdx links/db", False),
    ("git stash -u", "git stash push -u links/db", False),
    ("tar --remove-files", "tar -cf o.tar --remove-files links/f links/db", False),
    ("tar -h --remove-files of a link to a file", "tar -chf o.tar --remove-files links/f", False),
    ("zip -m", "zip -m o.zip links/f links/db", False),
    ("zip -rm of a link to a file", "zip -rm o.zip links/f", False),
    ("zip -rmy", "zip -rmy o.zip links/db", False),
    ("gunzip -k", "gunzip -k links/f", False),
    ("gunzip -k, a pattern", "gunzip -k links/*", False),
    ("xz, bzip2 and zstd", "xz -k links/f; bzip2 -f links/f; unzstd --rm -f links/f", False),
    ("mv from a folder that the call makes", "mkdir -p run/a && cd run/a && mv ../../links/f .", False),
    ("rm from a folder that the call makes", "mkdir -p run/a && cd run/a && rm ../../links/f", False),
    ("ln -sfn from a folder that the call makes",
     "mkdir -p run/a && cd run/a && ln -sfn {t}/new ../../links/db", False),
    ("mv in a loop that makes the folders",
     "for s in f; do mkdir -p run/$s && cd run/$s && mv ../../links/$s . && cd ../..; done", False),
    ("rm -rf with a /", "rm -rf links/db/", True),
    ("rm -rf with a /.", "rm -rf links/db/.", True),
    ("git -C clean", "git -C links/db clean -fdx", True),
    ("git -C clean, a link to a folder that contains db", "git -C up/all clean -fdx", True),
    ("git --work-tree clean", "git --work-tree links/db clean -fdx", True),
    ("git --work-tree= clean", "git --work-tree=links/db clean -fdx", True),
    ("git -C clean, a harmless folder", "git -C plain clean -fdx", False),
    ("git clean in a harmless folder", "cd plain && git clean -fdx", False),
    ("rm behind a link", "rm links/db/f", True),
    ("rm a pattern behind a link", "rm -rf links/db/*", True),
    ("rm a link that lies in db", "rm db/inner", True),
    ("rm behind a link from a folder that the call makes", "mkdir -p run/a && cd run/a && rm -r ../../links/db/", True),
    ("cp onto a link from a folder that the call makes",
     "mkdir -p run/a && cd run/a && cp {t}/new/f ../../links/f", True),
    ("rm a link that lies in db, named through a link", "rm up/all/db/inner", True),
    ("rm a link that lies in a run output", "rm out_done/inner", True),
    ("ln -sfn onto a link that lies in db", "ln -sfn {t}/new db/inner", True),
    ("mv a file into a link to a folder", "mv new/f links/db", True),
    ("mv into a link to a folder named by a pattern", "mv new/f links/d*", True),
    ("ln into a link to a folder named by a pattern", "ln -s {t}/new links/d*", True),
    ("mv into a link to a folder, from a linked folder", "cd links/s && mv x.txt ../links/db", True),
    ("mv into a link to a folder, over a linked folder", "mv new/f links/s/../links/db", True),
    ("ln into a link to a folder, from a linked folder", "pushd links/s && ln -s x.txt ../links/db", True),
    ("cp into a link to a folder, from a linked folder",
     "env -C links/s cp --remove-destination x.txt ../links/db", True),
    ("mv onto a link to a file, from a linked folder", "cd links/s && mv x.txt ../links/f", False),
    ("rm -rf above a linked folder", "env -C links/s/.. rm -rf db", True),
    ("rm -rf above the linked folder that bash is in", "cd links/s && env -C .. rm -rf db", True),
    ("rm -rf above a linked folder, in a new shell", "env -C links/s bash -c 'cd .. && rm -rf db'", True),
    ("rm -rf after cd -", "cd links && ls -l && cd - > /dev/null && rm -rf db", True),
    ("mv after a cd to $OLDPWD", 'cd links; cd "$OLDPWD"; mv db db.old', True),
    ("rm -rf after cd ~-", "cd links; cd ~-; rm -rf db", True),
    ("rm -rf after popd +0", "pushd links; pushd ..; cd links; popd +0; rm -rf db", True),
    ("ln -sfn after a cd to a substitution",
     'cd links; cd "$(git rev-parse --show-toplevel)"; ln -sfn {t}/new db', True),
    ("mv after a cd to a variable that holds one", 'here=$(pwd); cd links; ls; cd "$here"; mv db db.old', True),
    ("mv after a cd to a part of a value", "d={t}/links; cd links; cd ${{d%/*}}; mv db db.old", True),
    ("mv after a cd by a pattern", "cd links; cd ../ne?/..; mv db db.old", True),
    ("rm -rf after cd - in a new shell", "cd links; bash -c 'cd -; rm -rf db'", True),
    ("rm -rf after a cd into a folder that is gone", "mv links old; cd links; rm -rf db", True),
    ("rm -rf after a cd into a folder that is gone, by its whole path", "rm -rf links; cd {t}/links; rm -rf db", True),
    ("rm -rf after a cd into a link that is gone, and back",
     "cd plain; rm ../links/db; cd ../links/db; cd ..; rm -rf db", True),
    ("rm -rf after a cd behind a link that is gone, and back",
     "cd db/gtdb; rm ../../links/top; cd ../../links/top/gtdb; cd ../..; rm -rf db", True),
    ("rm -rf after a cd by a nested command into a folder that is gone",
     "mv links old; eval 'cd links'; rm -rf db", True),
    ("rm after a cd into a folder that is gone, from an unknown one",
     "cd -; rm -rf {t}/links; cd {t}/links; rm -f f", True),
    ("rm in a linked folder made again", "rm -rf links; mkdir links; cd links; ln -s ../new/f .; rm -f f", False),
    ("gzip * in a folder that is made again", "rm -rf plain; mkdir plain; cd plain; gzip *", False),
    ("rm in a copy with the name of a folder that is gone",
     "mv plain old; cp -r new plain; cd plain; rm -rf */x", False),
    ("rm -rf by env -C with a substitution", 'cd links; env -C "$(pwd)/.." rm -rf db', True),
    ("rm -rf by env -C with a variable without a value", 'cd links; env -C "$NONE/.." rm -rf db', True),
    ("rm -rf above a folder in an unknown variable", "rm -rf links/$NONE/../db", True),
    ("mv above one, in quotes", 'mv "links/${{NONE}}/../db" old', True),
    ("ln -sfn above one that a substitution names", 'ln -sfn {t}/new "links/$(echo n)/../db"', True),
    ("rm a link above a folder in a known variable", "d=s; rm links/$d/../new/f", False),
    ("rm a link beside a variable in its name", 'mv links/db "links/db.$NONE" && ls', False),
    ("rm a link by its whole path after cd -", "cd links; cd -; rm {t}/links/db", False),
    ("rm a link after cd - in a subshell", "(cd links; cd -); rm links/db", False),
    ("rm a link after cd - and a cd to a whole path", "cd links; cd -; cd {t}/links && rm f db", False),
    ("rm a link before cd -", 'cd links && rm f && cd - && ls "$(pwd)"', False),
    ("rm a link after a cd to a value", "for d in links; do cd $d && rm f && cd ..; done", False),
    ("rm a link after a cd to $PWD", "cd $PWD/links && rm f && cd ..", False),
    ("rm a link beside it", "env -C links/s rm ../links/db", False),
    ("rm in the folder of links", "env -C links rm -f f db", False),
    ("mv a folder with a / after the link", "mv links/db/ scratch/", True),
    ("ln -sf into a link to a folder", "ln -sf {t}/new links/db", True),
    ("tar --remove-files with a /", "tar -cf o.tar --remove-files links/db/", True),
    ("zip -rm goes through the link", "zip -rm o.zip links/db", True),
    ("zip -rmy with a /", "zip -rmy o.zip links/db/", True),
    ("gzip of a file behind a link", "gzip links/db/f", True),
    ("pigz, not tried", "pigz -dk links/f", True),
    ("bgzip, not tried", "bgzip -d -k links/f", True),
    ("cp", "cp new/f links/f", True),
    ("install", "install new/f links/f", True),
    ("shred", "shred links/f", True),
    ("find -exec shred", "find links/f -exec shred {{}} +", True),
    ("find -L -exec shred -u", "find -L links/f -type f -exec shred -u {{}} ';'", True),
    ("find -L -delete", "find -L links/f -delete", False),
    ("truncate", "truncate -s 0 links/f", True),
    ("tee", "echo x | tee links/f", True),
    ("a redirection", "echo x > links/f", True),
    ("sed -i", "sed -i s/x/y/ links/f", False),
    ("sed -i in a loop over names", "for s in f; do sed -i -e s/x/y/ links/$s; done", False),
    ("sed -i with a suffix keeps the link under a new name", "sed -i.old s/x/y/ links/f", True),
    ("sed --in-place with a suffix", "sed --in-place=.old s/x/y/ links/f", True),
    ("sed -i --follow-symlinks", "sed -i --follow-symlinks s/x/y/ links/f", True),
    ("sed -i behind a link", "sed -i s/x/y/ links/db/f", True),
]


@pytest.fixture
def named_tree(links_tree):
    (links_tree / "up").mkdir()
    for link, target in (("up/all", ""), ("up/out", "out_done"), ("db/inner", "scratch"), ("out_done/inner", "scratch"),
                         ("links/top", "db")):
        (links_tree / link).symlink_to(links_tree / target)
    return links_tree


@pytest.mark.parametrize("label,command,blocked", LINK_NAME_CASES, ids=[c[0] for c in LINK_NAME_CASES])
def test_a_symlink_named_outright(named_tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=named_tree), named_tree))
    assert (code, "read-only" in err) == ((2, True) if blocked else (0, False)), err


# A loop or a function runs its commands again, when a cd in it or after it has led to another folder: a name that is a
# symlink into a protected place in one can be the place itself in the next. deep/a/db is a symlink to db/gtdb. Each
# runs from <t>.
AGAIN_CASES = [
    ("a cd that fails leads up", "cd links; for s in x y; do cd $s; rm -rf db; cd ..; done", True),
    ("&& after the cd", "cd links; for s in x y; do cd $s && rm -rf db; cd ..; done", True),
    ("ln -sfn", "cd links; for s in x y; do cd $s; ln -sfn {t}/new db; cd ..; done", True),
    ("mv onto it", "cd links; for s in x y; do cd $s; mv -T {t}/new db; cd ..; done", True),
    ("up twice", "cd deep/a; for s in x y z; do cd $s; rm -rf db; cd ..; done", True),
    ("down into it", "cd links; for i in 1 2; do rm -f f; cd db; done", True),
    ("the condition of a while", "cd links; while rm -rf db; do cd ..; done", True),
    ("the condition of an until", "cd links; until rm -rf db; cd ..; [ -e x ]; do :; done", True),
    ("popd", "pushd links; for i in 1 2; do rm -rf db; popd; done", True),
    ("cd -", "cd links; for i in 1 2; do rm -rf db; cd -; done", True),
    ("cd - before a function runs", "cd links; clean() {{ rm -rf db; }}; cd -; clean", True),
    ("to where the guard cannot tell", "cd links; for i in 1 2; do rm -f f; cd $(cat list); done", True),
    ("a function that runs elsewhere", "cd links; clean() {{ rm -rf db; }}; cd ..; clean", True),
    ("function without ()", "cd links; function clean {{ rm -rf db; }}; cd ..; clean", True),
    ("a function with a cd", "back() {{ cd ..; }}; cd links; back; rm -rf db", True),
    ("a nested shell", "cd links; for s in x y; do cd $s; bash -c 'rm -rf db'; cd ..; done", True),
    ("the same nested shell before it",
     "cd links; bash -c 'rm -f f'; for i in 1 2; do bash -c 'rm -f f'; cd db; done", True),
    ("eval in the loop", 'cd links; for s in x y; do eval "cd $s; rm -rf db; cd .."; done', True),
    ("the loop in eval", "cd links; eval 'for s in x y; do cd $s; rm -rf db; cd ..; done'", True),
    ("names of a variable", "cd links; for s in f db; do rm -rf $s; cd ..; done", True),
    ("a name that is none in the other folders", "cd links; for s in x y; do cd $s; rm -f f; cd ..; done", False),
    ("a loop over folders of links", "for d in links; do cd $d; ln -sfn {t}/new/f f; cd ..; done", False),
    ("a loop over folders of links, cd -", "for d in links; do cd $d; rm -f f; cd -; done", False),
    ("a loop after it", "cd links; rm -rf db; cd ..; for s in x y; do cd $s; ls; cd ..; done", False),
    ("a loop before it", "for s in x y; do cd $s; ls; cd ..; done; cd {t}/links; rm -rf db", False),
    ("a loop with a cd before one without",
     "for s in x; do cd $s; ls; cd ..; done; cd {t}/links; for s in db f; do ln -sfn {t}/new $s; done", False),
    ("cd - to a folder without that name", "cd links; for i in 1 2; do rm -f f; cd -; done", False),
    ("mv from one of two folders", "cd links; ls && cd ../deep/a; env -C {t} mv $PWD/db scratch/", False),
    ("a cd back by the whole path", "cd links; for i in 1 2; do rm -rf db; cd {t}/links; done", False),
    ("a cd into db before a loop",
     "cd {t}/db/gtdb; ls; cd {t}/links; for s in f; do ln -sfn {t}/new/$s $s; done", False),
    ("a cd into db before a loop with a cd",
     "cd {t}/db/gtdb; ls; cd {t}/links; for s in f; do ln -sfn {t}/new/$s $s; cd {t}/links; done", False),
    ("a function that has nothing to do with it", "log() {{ echo $1; }}; cd links; rm -f f; log done", False),
    ("ln -sf puts the second one into the first", "for t in db new; do ln -sf {t}/$t links/f; done", True),
    ("ln -sfn replaces the first", "for t in db new; do ln -sfn {t}/$t links/f; done", False),
    ("ln -sf, one for each name", "for s in f; do ln -sf {t}/new/$s links/$s; done", False),
    ("ln -sf for each name after an rm", "rm links/f; for s in f; do ln -sf {t}/new/$s links/$s; done", False),
    ("ln -sf beside a loop", "for s in a b; do echo $s; done; ln -sf {t}/new/f links/f", False),
]


@pytest.mark.parametrize("label,command,blocked", AGAIN_CASES, ids=[c[0] for c in AGAIN_CASES])
def test_a_command_that_runs_again_in_another_folder(named_tree, label, command, blocked):
    (named_tree / "deep/a/db").symlink_to(named_tree / "db/gtdb")
    code, _, err = run_guard(bash(command.format(t=named_tree), named_tree))
    assert (code, any(part in err for part in ("read-only", "in this call", "which folder bash is in"))) == (
        (2, True) if blocked else (0, False)), err


def test_a_symlink_that_is_a_root_or_leads_to_one_stays(tree):
    (tree / "dblink").symlink_to(tree / "db")
    (tree / "here").symlink_to(tree)
    config = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    for root in ("dblink", "dblink/gtdb", "here/dblink"):
        config.write_text(json.dumps({"protected_roots": [str(tree / root)]}))
        for command in ("rm dblink", "rm -rf dblink", "mv dblink old", "rm here/dblink"):
            assert run_guard(bash(command, tree))[0] == 2, (root, command)
    config.write_text(json.dumps({"protected_roots": [str(tree / "dblink")]}))
    assert run_guard(bash("ln -sfn scratch dblink", tree))[0] == 2


# A call may remove, rename or replace a symlink into a protected place by its name, but the disk does not show that to
# the rest of the call before it runs. So the call may not change anything through the old name as well, and one that
# gives the symlink a new name may change nothing else at all. links/f2 is a second symlink to a file in db, work an
# empty folder, up/s a symlink to scratch, up/db one to plain, up/links one to links and up/all one to <t>, which
# contains db. Each runs from <t>.
MOVED_LINK_CASES = [
    # a write or a deletion behind the new name
    ("a redirection", "mv links/f work/ && echo x > work/f", True),
    ("cp onto the new name", "mv links/f work/g && cp new/f work/g", True),
    ("cp -r of the contents into its folder", "mkdir -p w2 && mv links/f w2/ && cp -r new/. w2/", True),
    ("rm -rf of what is behind it", "mv links/db x && rm -rf x/*", True),
    ("rm in it after a cd", "mv links/db x && cd x && rm -rf f", True),
    ("rm of a protected folder that is behind it", "mv up/all x && rm -rf x/db", True),
    ("rm in it after a cd to a variable", "mv links/db x; to=x; cd $to && rm -f f", True),
    ("rm of a path out of it", "mv links/db x && rm -rf x/../gtdb", True),
    ("mv of another symlink into it", "mv links/db x; mv links/f x", True),
    ("mv -t", "mv -t work links/f && truncate -s 0 work/f", True),
    ("the same mv again, in it", "t=$PWD; cd links; for i in 1 2; do mv db f $t/work/; cd $t/work/db; done", True),
    ("the same mv again, in it, by eval",
     "t=$PWD; cd links; for i in 1 2; do eval 'mv db f $t/work/; cd $t/work/db'; done", True),
    ("the same mv again, in it, in a function",
     "t=$PWD; again() { mv db f $t/work/; cd $t/work/db; }; cd links; again; again", True),
    ("a file onto the new symlink", "ln -sfn $PWD/db/gtdb links/f; mv new/f links/f", True),
    ("a symlink onto the new one", "ln -sf $PWD/db/gtdb links/f && ln -sf $PWD/new/f links/f", True),
    ("a file onto the new symlink, after rm", "rm links/f && ln -s $PWD/db/gtdb links/f && mv new/f links/f", True),
    ("a file onto a copied symlink", "cp -a --remove-destination links/db links/f; mv new/f links/f", True),
    ("a symlink in the place of the folder", "rm -rf links && ln -s db/gtdb links && ln -sf $PWD/new/f links/f", True),
    ("mv into it", "mv links links.old && ln -s $PWD/db/gtdb links && mv new/f new/other links/", True),
    ("rm in it, after a cd", "rm -rf links; ln -s db/gtdb links; cd links && rm -f f", True),
    ("gzip in it", "rm -rf lin*; ln -sfn db/gtdb links; gzip links/f", True),
    ("a symlink in the place of one to the folder", "ln -sfn $PWD/db/gtdb up/links; rm up/links/f", True),
    ("symlinks in the same folder, made again",
     "rm -rf links && mkdir links && ln -s $PWD/new/f links/ && ln -s $PWD/new/f links/f2", False),
    ("symlinks in the same folder, made again, after a cd",
     "rm -rf links && mkdir links && cd links && ln -s ../new/f . && ln -s ../new/f f2 && ls -l", False),
    ("rm of the new symlink", "ln -sf $PWD/new/f links/f && ls -lL links && rm links/f", False),
    ("a new symlink by another name first", "ln -s $PWD/new/f links/f.new && mv -T links/f.new links/f", False),
    ("a new symlink for each", "ln -sf $PWD/new/f links/f; ln -sf $PWD/new/f links/f2; date", False),
    ("a cd before it, and a loop", "cd links && mv f ../work/ && for s in f; do ls -l ../work/$s; done", False),
    ("a cd before it, in a subshell", "(cd links && mv f ../work/)", False),
    ("mv -t in a variable", 'to="-t work"; mv $to links/f; echo x > work/f', True),
    ("mv to a folder that the call makes", "mkdir run && cd run && mv ../links/f . && echo x > f", True),
    ("a new name that a variable holds", "x=data/g; mv links/f work/${x##*/}; echo x > work/g", True),
    ("a program that makes up the name", "mv links/f work/ && cd work && unpigz f.gz", True),
    ("a program that the guard does not know", "mv links/f work/ && python3 fill.py work/f", True),
    ("xargs", "mv links/db x; ls x | xargs -I{} rm x/{}", True),
    ("a script", "mv links/f work/ && bash fill.sh", True),
    ("a command that a substitution prints", "mv links/db x; $(echo rm -f x/f)", True),
    ("a command that a substitution prints before another", "mv links/db x; $(echo rm -f x/f) ls", True),
    ("a command that a substitution prints in part", "mv links/db x; $(echo rm -f x/f; echo)ls", True),
    ("a command that a substitution runs in a here-string", 'mv links/db x; cat <<< "$(rm -f x/f)"', True),
    ("a command in a variable", "mv links/db x; $TIDY", True),
    ("bash -c of a file", 'mv links/db x; bash -c "$(cat fill.sh)"', True),
    ("bash -c of a file, not quoted", "mv links/db x; bash -c $(cat fill.sh)", True),
    ("eval of a file", 'mv links/db x; eval "$(cat fill.sh)"', True),
    ("mkdir", "mv links/db x; mkdir -p x/new", True),
    ("a source of the same mv", "mv links/db work/db/f work/", True),
    ("a source of the same mv, behind another symlink", "mv links/db up/db/f up/", True),
    ("a source of the same mv, its destination in a variable", "d=up; mv links/db up/db/f $d/", True),
    # where bash runs it, or how often, does not matter
    ("a write further up in a loop", "for i in 1 2; do cp new/f work/f; mv links/f work/; done", True),
    ("a redirection of the mv in a loop", "for i in 1 2; do mv -v links/f work/f > work/f; done", True),
    ("the same mv again", "mv links/db x; ln -sfn ../new links/db; mv links/db x", True),
    ("the same mv in a loop", "for i in 1 2; do mv links/db x; ln -sfn ../new links/db; done", True),
    ("the same words in another folder", "mkdir up/db2; cd links && mv db ../x && cd ../up && mv db ../x", True),
    ("a function", "note() { echo x > work/f; }; mv links/f work/; note", True),
    ("mkdir in a function", "note() { mkdir -p x/new; }; mv links/db x; note", True),
    ("mkdir in a loop", "for d in x x/new; do mkdir -p $d; mv links/db x; done", True),
    ("mkdir in the background", "mkdir -p x/new & mv links/db x", True),
    ("mkdir in a subshell in the background", "(mkdir -p x/new) & mv links/db x", True),
    ("mkdir in a group in the background", "{ mkdir -p x/new; } & mv links/db x", True),
    ("mkdir in a nested shell in a loop", "for i in 1 2; do bash -c 'mkdir -p x/new'; mv links/db x; done", True),
    ("a trap", "trap 'rm -rf x/*' EXIT; mv links/db x", True),
    ("a nested shell", "mv links/f work/ && bash -c 'echo x > work/f'", True),
    ("a mv in a nested shell", "bash -c 'mv links/f work/' && echo x > work/f", True),
    ("eval", "eval 'mv links/f work/'; echo x > work/f", True),
    ("a substitution", 'mv links/f work/; echo "$(echo x > work/f)"', True),
    ("two moves that one reading sees", "bash -c 'mv links/db x'; echo \"$(mv links/f x)\"", True),
    ("a move that one reading sees, between two commands alike",
     "bash -c ls; echo \"$(mv links/f work/)\"; bash -c ls; echo x > work/f", True),
    ("two moves alike in nested shells",
     "bash -c 'mv links/f x'; ln -sf ../new/f links/f; bash -c 'mv links/f x'", True),
    ("a write beside it", "mkdir -p old && mv links/db old/ && echo moved > old/README", True),
    ("a new symlink in the old place", "mv links/db links/db.old && ln -sfn ../new links/db", True),
    ("a file read by .", "mv links/db x; . ./fill.sh", True),
    ("a here-document read by bash", "mv links/db x; bash <<'EOF'\nrm -f x/f\nEOF", True),
    # nothing else changes
    ("alone", "mv links/db links/db.old", False),
    ("a look at it by many commands",
     "mv links/db x; pushd x; popd; pwd; cat x/f; tail -1 x/f; wc -l x/f; stat x", False),
    ("paths and tests", "mv links/db x; readlink x; realpath x; basename x; dirname x; test -e x; [[ -e x ]]", False),
    ("commands of the shell", "mv links/db x; printf a; grep k x/f; true; false; :; exit", False),
    ("in a nested shell, a variable in its new name", 'n=1; bash -c "mv links/db links/db.$n"', False),
    ("in a nested shell in a loop, a variable in its new name",
     'for s in old; do bash -c "mv links/db links/$s"; done', False),
    ("two in a nested shell, a variable in the second", 'n=1; bash -c "mv links/f x; mv links/db x/$n"', True),
    ("two at once", "mv links/f links/db scratch/", False),
    ("into a folder that the call makes", "mkdir -p old && mv links/db old/", False),
    ("into a folder in a variable", "d=work; mv links/f $d/ && ls $d", False),
    ("into a folder in an exported variable", 'export d=work; mv links/f "$d/" && sleep 1 && du -shL "$d"', False),
    ("from a folder that the call makes", "mkdir run && cd run && mv ../links/f . && ls", False),
    ("a look at it", "mv links/db work/ && cd work/db && ls -l | head -3", False),
    ("a test before and a message after", "set -e; [ -L links/db ] && mv links/db x 2>/dev/null; echo done >&2", False),
    ("in an if", "if [ -L links/db ]; then mv links/db x; echo moved; fi", False),
    ("in a loop", "for i in 1 2; do mv links/db x; done", False),
    ("in a group", "cd links && { mv db ../x; pwd; }", False),
    ("in a nested shell", "sudo bash -c 'mv links/db x'", False),
    ("a date in its new name", "mv links/db links/db_$(date +%F)", False),
    ("a quoted date in its new name", 'mv links/db "links/db.$(date +%F)" && echo "on $(date)"', False),
    ("a date in a variable", "day=$(date +%F); mv links/db links/db.$day", False),
    ("a symlink to a harmless folder", "mv links/s work/ && cp new/f work/s/ && echo x > work/log", False),
    # the old name leads where the disk shows it
    ("rm, then a new symlink", "rm links/db && ln -s ../new links/db", True),
    ("rm, then a new file", "rm links/f && cp new/f links/f", True),
    ("rm, then a new file by a pattern", "rm links/f; cp new/* links/", True),
    ("rm, then a new file in a loop", "rm links/f; for s in f; do cp new/$s links/$s; done", True),
    ("rm of the rest by a pattern", "rm links/f links/*; cp new/* links/", True),
    ("rm of a file of that name elsewhere", "rm -f links/s/../f && cp new/f links/f", True),
    ("ln -sfn, then a file into it", "ln -sfn ../new links/db; cp new/other links/db/", True),
    ("gzip -f, then a write", "gzip -f links/f; echo x > links/f", True),
    ("sed -i, then a write", "sed -i s/x/y/ links/f; echo x > links/f", True),
    ("mv -b keeps the symlink under a new name", "mv -b new/f links/f && echo x > links/f~", True),
    ("cp -b --remove-destination", "cp -b --remove-destination new/f links/f && echo x > links/f~", True),
    ("ln -sfb", "ln -sfb ../new/f links/f && echo x > links/f~", True),
    ("ln --backup", "ln -sf --backup=numbered ../new/f links/f && echo x > links/f.~1~", True),
    ("mv -S", "mv -S .old new/f links/f && echo x > links/f.old", True),
    ("mv --exchange", "mv --exchange new/f links/f && echo x > new/f", True),
    ("rm and a write elsewhere", "rm links/f links/db && cp new/f work/ && echo done > work/log", False),
    ("one new symlink after the other", "ln -sfn ../new links/db && ln -sf ../new/f links/f && rm links/f2", False),
    ("a new file in its place", "mv new/f links/f && echo done > work/log", False),
]


@pytest.fixture
def moved_tree(links_tree):
    for folder in ("work", "up"):
        (links_tree / folder).mkdir()
    for link, target in (("links/f2", "db/gtdb/f"), ("links/.f", "db/gtdb/f"), ("up/s", "scratch"), ("up/db", "plain"),
                         ("up/links", "links"), ("up/all", ".")):
        (links_tree / link).symlink_to(links_tree / target)
    return links_tree


@pytest.mark.parametrize("label,command,blocked", MOVED_LINK_CASES, ids=[c[0] for c in MOVED_LINK_CASES])
def test_a_symlink_that_the_call_renames_or_removes(moved_tree, label, command, blocked):
    code, out, err = run_guard(bash(command, moved_tree))
    if blocked:
        assert (code, "BioFlux treats as read-only" in err) == (2, True), err
    else:
        assert (code, out, err) == (0, "", "")


@pytest.mark.parametrize("command,link,other", [
    ("mv links/db work/ && rm -rf work/db/x", "links/db", "rm"),
    ("mv links/db x; echo moved >> notes.txt; echo x > x/new", "links/db", "the write to notes.txt"),
    ("mv links/db x; $(cat fill.sh)", "links/db", "a command that a substitution prints"),
    ("mv links/db ../x; bash fill.sh", "links/db", "bash"),
    ("rm links/db; ln -s ../new links/db", "links/db", "the change of <t>/links/db"),
    ("rm links/f; cp new/f links/f", "links/f", "the change of <t>/links/f"),
    ("rm links/db links/f; rm -rf links/db/x", "links/db", "the change of <t>/links/db/x"),
    ("rm links/db; mkdir links/db; cp new/f links/db/", "links/db", "the change of <t>/links/db"),
    ("cd links; rm ./db; cp ../new/f db", "links/db", "the change of <t>/links/db"),
    ("rm links/db; rm -f links/f*; cp new/* links/", "links/db", "the change of <t>/links/f"),
])
def test_the_message_names_the_symlink_and_the_way_out(links_tree, command, link, other):
    code, _, err = run_guard(bash(command, links_tree))
    assert code == 2 and "Split the call, in the same order" in err, err
    assert f"{links_tree / link} is a symlink to {(links_tree / link).resolve()}," in err, err
    assert f"cannot tell whether {other.replace('<t>', str(links_tree))} goes through it" in err, err


# What the message says to do instead, and a call that does it (None: the message must not say it).
NOTE_CASES = [
    ("[ -L links/db ] || ln -s {t}/new links/db", "ln -sfn", "ln -sfn {t}/new links/db"),
    ("for s in db; do ln -s {t}/new links/$s; done", "ln -sfn", "for s in db; do ln -sfn {t}/new links/$s; done"),
    ("for l in links/*; do ln -sf {t}/new $l; done", "ln -sfn", "for l in links/*; do ln -sfn {t}/new $l; done"),
    ("ln -sfb {t}/new/f links/f", "ln -sfn without -b", "ln -sfn {t}/new/f links/f"),
    ("ln -s {t}/new db/x", "ln -sfn", None),
    ("cp new/f links/db/", "ln -sfn", None),
    ("rm -r links/db/", "Without the / at its end", "rm -r links/db"),
    ("mv links/db/ links/db.old", "Without the / at its end", "mv links/db links/db.old"),
    ("ln -sfn {t}/new links/db/", "Without the / at its end", "ln -sfn {t}/new links/db"),
    ("rm -rf db/gtdb/", "Without the / at its end", None),
    ("rm links/db/f", "Without the / at its end", None),
    ("cp new/f links/f", "cp --remove-destination", "cp --remove-destination new/f links/f"),
    ("cp new/f new/other links/", "cp --remove-destination", "cp --remove-destination new/f new/other links/"),
    ("cp -r new/. links/", "cp --remove-destination", "cp -r --remove-destination new/. links/"),
    ("true; cp new/* links/", "cp --remove-destination", "true; cp --remove-destination new/* links/"),
    ("cp new/f links/db/", "cp --remove-destination", None),
    ("cp new/f db/", "cp --remove-destination", None),
    ("echo x > links/f", "cp --remove-destination", None),
    ("find links -mindepth 1 -delete && cp new/* links/", "takes the symlink away", "find links -mindepth 1 -delete"),
    ("ls links | while read s; do rm links/$s; done; cp -r new/. links/", "takes the symlink away",
     "ls links | while read s; do rm links/$s; done"),
    ("rm -rf links && mkdir links && cp new/f links/f", "takes the symlink away", "rm -rf links && mkdir links"),
    ("tidy links; echo x > links/f", "takes the symlink away", "tidy links"),
    ("ls; cp new/f db/", "takes the symlink away", None),
    ("for d in links/db; do cd $d; ls; cd - >/dev/null; done; echo done > work.log", "takes the symlink away", None),
    ("for d in db/gtdb db; do cd $d; ls; cd {t}; done; echo done > work.log", "use an absolute path",
     "for d in db/gtdb db; do cd $d; ls; cd {t}; done; echo done > {t}/work.log"),
    ("for i in 1 2; do cd db/gtdb; ls; cd ../..; done; rm -f scratch/x", "use an absolute path",
     "for i in 1 2; do cd db/gtdb; ls; cd ../..; done; rm -f {t}/scratch/x"),
    ("for d in db; do cd $d; ls; cd ..; done; for s in x; do echo $s > $s; done", "use an absolute path",
     "for d in db; do cd $d; ls; cd ..; done; for s in x; do echo $s > {t}/$s; done"),
    ("cd links/db && ls && cd - && echo ok > scratch/x", "use an absolute path",
     "cd links/db && ls && cd - && echo ok > {t}/scratch/x"),
    ("cd links/db && ls && cd {t} && echo ok > scratch/x", "use an absolute path",
     "cd links/db && ls && cd {t} && echo ok > {t}/scratch/x"),
    ("mkdir -p run && cd {t}/run && ln -s {t}/db db", "use an absolute path",
     "mkdir -p run && cd {t}/run && ln -s {t}/db {t}/run/db"),
    ("for i in 1 2; do cd db/gtdb; ls; cd ../..; done; rm -f {t}/db/x", "use an absolute path", None),
    ("cd db && rm -f x", "use an absolute path", None),
    ('for l in *; do [ -L "$l" ] && mv "$l" scratch/; done', "use a pattern that matches only",
     'for l in x*; do [ -L "$l" ] && mv "$l" scratch/; done'),
    ('for f in *.log *; do echo x > "$f"; done', "use a pattern that matches only",
     'for f in *.log; do echo x > "$f"; done'),
    ('D=db; D=scratch; rm -rf "$D/gtdb"', "use a pattern that matches only", None),
]


@pytest.mark.parametrize("command,note,instead", NOTE_CASES)
def test_the_message_names_a_form_that_passes(links_tree, command, note, instead):
    code, _, err = run_guard(bash(command.replace("{t}", str(links_tree)), links_tree))
    assert (code, note in err) == (2, instead is not None), err
    if instead:
        assert run_guard(bash(instead.replace("{t}", str(links_tree)), links_tree)) == (0, "", "")


# The guard does not follow a symlink that the call renames or removes by a variable or a pattern, or with its folder.
# What it checks beyond the names in the command, it leaves out where the call has taken the symlink away before.
# Each runs from <t>, with the folders and symlinks of the cases above.
TAKEN_AWAY_CASES = [
    ("its folder deleted and filled again", "rm -rf links; mkdir -p links; cp new/* links/", False),
    ("its folder moved away and filled again", "mv links old && mkdir links && cp -r new/. links/", False),
    ("a folder of links emptied and filled again", "rm -rf links/*; cp new/* links/", False),
    ("new symlinks in a loop", "for s in db f; do rm links/$s; ln -s ../new links/$s; done", False),
    ("new symlinks in a loop, the old ones kept",
     "for s in db f; do mv links/$s links/$s.old; ln -s ../new links/$s; done", False),
    ("ln -sfn in a loop", "for s in db f; do mv links/$s links/$s.old; ln -sfn ../new links/$s; done", False),
    ("copies in a loop", 'for s in f f2; do cp --remove-destination "$(readlink links/$s)" links/$s; done', False),
    ("a line for each", "mkdir -p old && for s in f db; do mv links/$s old; echo $s >> old/moved.txt; done", False),
    ("a folder for each", "for s in f db; do mkdir -p old/$s; mv links/$s old/$s; cp new/other old/$s/; done", False),
    ("a folder that mktemp makes",
     "old=$(mktemp -d); for s in db f; do mv links/$s $old/; echo $s >> $old/list; done", False),
    ("a folder that rsync fills", "rsync -a --delete plain/ work/; for s in db f; do mv links/$s work; done", False),
    ("two symlinks that change places", "a=links/db; b=links/f; mv $a links/tmp && mv $b $a && mv links/tmp $b", False),
    ("one that the call names as well", "rm links/f; rm -rf links/*; cp new/* links/", True),
    ("another folder", "rm -rf work/*; cp new/* links/", True),
    ("the other symlinks", "rm -rf links/d*; cp new/* links/", True),
    ("a pattern that matches fewer names", "rm -rf ?; rm -rf *", True),
    ("a pattern that matches other names", "rm -rf [!dro]*; rm -rf */gtdb", True),
    ("a folder that may still be there", "false && rm -rf links; rm -rf links/db/*", True),
    ("a name behind a symlink in another folder", "rm -f links/s/../f*; rm links/db; cp new/* links/", True),
    ("an empty name", "rm -f ''; for s in f; do cp new/$s links/$s; done", True),
    ("a copy inside quotes before it", 'echo "$(cp -v new/* links/ | wc -l) copied"; rm -f links/*', True),
    ("the folder behind another symlink", "rm -rf links/*; cp new/* up/links/", False),
    ("a symlink to its folder, with a / after it", "rm -rf up/links/; cp new/* links/", True),
    ("some changed by a pattern", "rm -rf links/*; cp new/* links/; truncate -s 0 links/f*", False),
    ("more changed than deleted", "rm -rf links/?; truncate -s 0 links/*", True),
    ("a class of characters deleted", "rm -rf links/[[:digit:]]*; cp new/* links/", True),
    ("a hidden symlink, which * leaves", "rm -rf links/*; for s in .f; do cp new/f links/$s; done", True),
    ("a path that goes up behind a symlink", "rm -rf links/gt*; s=db/../gtdb; cp new/f links/$s/f", True),
    ("only a file in it", "rm -f work/x; s={t}; rm -rf $s", True),
    ("rmdir, which leaves symlinks alone", "rmdir links/* 2>/dev/null; cp new/* links/", True),
    ("in a nested shell, read twice", "bash -c 'rm -f links/*'; cp new/* links/; echo \"$(date)\"", False),
    # symlinks that the call makes itself are not followed
    ("a link in each folder", "mkdir run1 run2 && for d in run1 run2; do ln -s {t}/db $d/db; done", False),
    ("a link in each numbered folder", "mkdir run{1..3}; for n in {1..3}; do ln -sfn {t}/db run$n/db; done", False),
    ("a new folder, a link and a log in it", "mkdir run && cd run && ln -s ../db . && echo x > log", False),
]


@pytest.mark.parametrize("label,command,blocked", TAKEN_AWAY_CASES, ids=[c[0] for c in TAKEN_AWAY_CASES])
def test_symlinks_that_the_call_has_taken_away(moved_tree, label, command, blocked):
    code, out, err = run_guard(bash(command.replace("{t}", str(moved_tree)), moved_tree))
    if blocked:
        assert (code, f"{moved_tree}/db" in err) == (2, True), err
    else:
        assert (code, out, err) == (0, "", "")


def test_odd_operands_do_not_stop_the_check(links_tree):
    # An error inside the guard would let the call through.
    for command in (
            "mv links/f /", "mv links/f //tmp", "mv / x", "cp -r / x", "ln -s / x", "mv links/f", "mv", "ln -s",
            "cp -t", "mv -t", "mv links/f ''", "mv '' ''", "cp '' x", "rm links/f ''", "rm ''", "mkdir", "mkdir ''",
            "rsync -a",
            "mv links/f .", "mv links/f ..", "mv links/f work/.", "mv ./links/f ./", 'mv links/f "$(date)"', "mv $x",
            "mv links/f links/f", "mv links/f '' x", "> x", "{ }", "()", "$(mv links/f x)", "mv links/f x > ''",
            "find -L", "find -L -delete -maxdepth", "echo {1..x} {..} {1..} {1..2..x} {01..-3..0}"):
        code, _, err = run_guard(bash(f"{command}; rm -rf {links_tree}/db/x", links_tree))
        assert code == 2 and "guard:" not in err, (command, err)
        code, _, err = run_guard(bash(f"{command}; mv links/db old; rm -rf old/x", links_tree))
        assert code == 2 and "guard:" not in err, (command, err)


def test_calls_with_many_links_or_names_finish_in_time(links_tree):
    for n in range(200):
        (links_tree / f"links/s{n}").symlink_to(links_tree / "db/gtdb/f")
        (links_tree / f"new/s{n}").write_text("x\n")
    folders = "; ".join(f"mkdir -p old/{n}; mv links/s old/{n}/; echo x > old/{n}.log" for n in range(1000))
    names = "rm -f " + " ".join(f"x{n}" for n in range(10000))
    patterns = "; ".join(f"rm -f links/s{n}[0-9]" for n in range(20)) + "; rm -f links/s?; cp new/s* links/"
    singly = "; ".join(f"for s in s{n}; do rm links/$s; cp new/$s links/$s; done" for n in range(200))
    for command in (folders, names, patterns, singly):
        with in_few_seconds(command[:40]):
            assert run_guard(bash(command, links_tree)) == (0, "", ""), command[:40]


@pytest.mark.parametrize("word", [
    "d{1..3}", "d{3..1}", "d{08..11}", "d{-01..1}", "{-1..1}d", "d{1..10..4}", "d{10..1..4}", "d{1..10..-4}",
    "d{1..3..0}", "d{5..5}", "{1..2}/{3..4}", "d{1..64}"])
def test_a_short_sequence_is_spelled_out_as_bash_does(word):
    spelled = subprocess.run(["bash", "-c", f"echo {word}"], capture_output=True, text=True, check=True).stdout.split()
    budget = [guard.BRACE_WORK_LIMIT, 0, {}, set(), [0], set(), guard.BRACE_WORK_LIMIT]
    assert guard._expand_words([word], budget) == [spelled]


def test_a_long_sequence_or_one_of_letters_stays_a_pattern():
    budget = [guard.BRACE_WORK_LIMIT, 0, {}, set(), [0], set(), guard.BRACE_WORK_LIMIT]
    assert guard._expand_words(["d{1..65}", "d{a..c}", "d{1..x}"], budget) == [["d*", "d*", "d{1..x}"]]


# These delete behind the symlinks to folders that they meet. Each runs from <t>; hold/a/b leads to <t>/links, and
# whole/t to <t>, which contains db.
THROUGH_CASES = [
    ("zip -rm", "zip -rm o.zip links", True),
    ("zip -rm of a pattern", "zip -rm o.zip links/*", True),
    ("zip --recurse-paths --move", "zip --recurse-paths --move o.zip links", True),
    ("zip -rm, a link deeper", "zip -rm o.zip hold", True),
    ("zip -rm, a link to a folder that contains db", "zip -rm o.zip whole", True),
    ("tar -h", "tar -chf o.tar --remove-files links", True),
    ("tar h without a dash", "tar chf o.tar links --remove-files", True),
    ("tar --dereference -C", "tar --dereference -cf o.tar --remove-files -C hold a", True),
    ("gzip -rf", "gzip -rf links", True),
    ("find -L -delete", "find -L links -type f -delete", True),
    ("find -follow -exec rm", "find links -follow -type f -exec rm {} +", True),
    ("find -L -delete, a link deeper", "find -L hold -name f -delete", True),
    ("find -L -delete, all but dead links", "find -L links ! -type l -delete", True),
    ("find -L -delete, dead links or others", "find -L links '(' -type l -o -name f ')' -delete", True),
    ("zip -rmy", "zip -rmy o.zip links hold", False),
    ("zip -m", "zip -m o.zip links/*", False),
    ("zip -r", "zip -r o.zip links", False),
    ("zip -rm, a folder without links", "zip -rm o.zip new", False),
    ("zip -rm, links to files", "zip -rm o.zip files", False),
    ("zip -rm, links to harmless folders", "zip -rm o.zip harmless", False),
    ("tar without -h", "tar -cf o.tar --remove-files links hold", False),
    ("tar -h without --remove-files", "tar -chf o.tar links", False),
    ("gzip -r", "gzip -r links", False),
    ("find without -L", "find links hold -name '*.old' -delete", False),
    ("find -L -P", "find -L -P links -type l -delete", False),
    ("find -L without -delete", "find -L links -type f", False),
    ("find -L -delete, links to harmless folders", "find -L harmless -type f -delete", False),
    ("find -L -delete, dead links alone", "find -L links -type l -delete", False),
    ("find -L -delete in the folder alone", "find -L links -maxdepth 1 -name '*.old' -delete", False),
    ("find -L -delete, dead links but one", "find -L links -type l ! -name keep -not -path '*/old/*' -delete", False),
    ("find -L -delete before the test for dead links", "find -L links -delete -type l", True),
    ("find -L -exec before the test for dead links", "find -L links -exec rm {} ';' -type l", True),
    ("find -L -delete, all but dead links, in brackets", "find -L links -not '(' -type l ')' -delete", True),
]


@pytest.mark.parametrize("label,command,blocked", THROUGH_CASES, ids=[c[0] for c in THROUGH_CASES])
def test_programs_that_delete_behind_symlinks(named_tree, label, command, blocked):
    for folder in ("hold/a", "files", "harmless", "whole"):
        (named_tree / folder).mkdir(parents=True)
    (named_tree / "hold/a/b").symlink_to(named_tree / "links")
    (named_tree / "whole/t").symlink_to(named_tree)
    (named_tree / "files/f").symlink_to(named_tree / "db/gtdb/f")
    (named_tree / "harmless/s").symlink_to(named_tree / "scratch")
    (named_tree / "scratch/round").symlink_to(named_tree / "harmless")
    code, _, err = run_guard(bash(command, named_tree))
    assert (code, f"{named_tree}/db" in err) == ((2, True) if blocked else (0, False)), err


def test_the_search_behind_symlinks_is_bounded(links_tree, monkeypatch):
    (links_tree / "a/b/c").mkdir(parents=True)
    (links_tree / "a/b/c/db").symlink_to(links_tree / "db")
    found = [str(links_tree / "a"), str(links_tree / "db")]
    assert list(guard._linked_folders(found[0])) == found
    monkeypatch.setattr(guard, "SEARCH_DEPTH", 1)
    assert list(guard._linked_folders(found[0])) == found[:1]
    monkeypatch.setattr(guard, "SEARCH_DEPTH", 6)
    monkeypatch.setattr(guard, "SEARCH_BUDGET", 2)
    assert list(guard._linked_folders(found[0])) == found[:1]


def test_a_folder_that_many_links_lead_to_is_read_once(tree, monkeypatch):
    (tree / "ref/genome").mkdir(parents=True)
    for k in range(20):
        (tree / f"samples/s{k}").mkdir(parents=True)
        (tree / f"samples/s{k}/ref").symlink_to(tree / "ref")
    read, entries = [], guard._entries
    monkeypatch.setattr(guard, "_entries", lambda folder, part: read.append((folder, part)) or entries(folder, part))
    assert str(tree / "ref/genome") in guard._linked_folders(f"{tree}/samples/*/*/*")
    assert len(read) == len(set(read))


# The text of a "$( )" is a command, not a path. Each runs from <t>/run/a, which the call makes.
SUBSTITUTED_NAME_CASES = [
    ("a link for each", 'for f in ../../db/gtdb/*; do ln -s "$f" "$(basename "$f")"; done', False),
    ("a link, written out", 'ln -s ../../db/gtdb/f "$(basename ../../db/gtdb/f)"', False),
    ("a file for each", 'for f in ../../db/gtdb/*; do gzip -c "$f" > "$(basename "$f").gz"; done', False),
    ("a file for each, with backticks", 'for f in ../../db/gtdb/*; do head -1 $f > "`basename $f`.txt"; done', False),
    ("a name in a name", 'for f in ../../db/gtdb/*; do cp $f "$(basename "$(dirname "$f")").fa"; done', False),
    ("a file in db for each", 'for f in ../../new/*; do cp "$f" "../../db/$(basename "$f")"; done', True),
    ("a file in db, the folder in a variable", 'd=../../db; echo x > "$d/$(date +%F).log"', True),
    ("a file in db, after a substitution", 'd=../../db; cp f "$d/$(date +%F)/x"', True),
    ("two in a name", 'cp ../../db/gtdb/f "$(basename "$PWD")_$(basename ../../db/gtdb).fa"', False),
    ("brackets in one", 'cp ../../db/gtdb/f "$(echo $((2 * (1 + 2)))).fa"', False),
    ("a file in db, between two", 'mkdir x; rm -f "$(echo x)/../../../db/gtdb/f$(true)"', True),
    ("a file in db, between two, without quotes", "mkdir x; rm -f $(echo x)/../../../db/gtdb/f$(true)", True),
    ("a file in db, between two, with backticks", 'mkdir x; echo y > "`echo x`/../../../db/gtdb/`echo f`"', True),
    ("a file in db, after one in one", 'mkdir x; rm -f "$(echo $(echo x))/../../../db/gtdb/f$(true)"', True),
]


@pytest.mark.parametrize("label,command,blocked", SUBSTITUTED_NAME_CASES, ids=[c[0] for c in SUBSTITUTED_NAME_CASES])
def test_the_text_of_a_substitution_is_no_path(links_tree, label, command, blocked):
    code, _, err = run_guard(bash(f"mkdir -p run/a && cd run/a && {command}", links_tree))
    assert (code, f"{links_tree}/db" in err) == ((2, True) if blocked else (0, False)), err


def test_a_pattern_that_fnmatch_cannot_read_counts_as_a_match(monkeypatch):
    def unreadable(name, pattern):  # older versions of Python cannot read a range such as [z-a]
        raise re.error("bad character range z-a")
    monkeypatch.setattr(guard.fnmatch, "fnmatchcase", unreadable)
    assert guard._matches("b", "[z-a]")


# cp of a pattern into a folder of symlinks, where the names are not read (something stands before the cp). Only a
# name that the source folder holds now lands on a symlink. Each runs from <t>.
PATTERN_ONTO_LINKS_CASES = [
    ("no name in common", "mkdir -p links && cp other/* links/", False),
    ("no name in common, -t", "ls other && cp -t links other/*", False),
    ("a name in common that the pattern leaves out", "true; cp new/o* links/", False),
    ("a name in common", "true; cp new/* links/", True),
    ("a name in common, a loop", "for d in new other; do cp $d/* links/; done", True),
    ("a name in common that is a link", "true; cp newlinks/* links/", True),
    ("the source folder is a pattern", "true; cp n*w/* links/", True),
    ("the source folder is not there yet", "true; cp later/* links/", True),
    ("the destination is a pattern", "true; cp new/* link*/", True),
    ("a file into a folder named by a pattern", "true; cp new/f link*/", True),
    ("links copied as links", "true; cp -a newlinks/* links/", False),
    ("links copied as links, -P", "true; cp -P newlinks/* links/", False),
    ("links copied as links, in a loop", 'for l in newlinks/*; do cp -d "$l" links/; done', False),
    ("the files that links lead to", "true; cp -rL newlinks/* links/", True),
    ("files copied by cp -a", "true; cp -a new/* links/", True),
    ("into db", "true; cp other/* db/", True),
    ("into a link to db", "true; cp other/* links/db/", True),
]


@pytest.mark.parametrize("label,command,blocked", PATTERN_ONTO_LINKS_CASES, ids=[c[0] for c in PATTERN_ONTO_LINKS_CASES])
def test_cp_of_a_pattern_onto_links(links_tree, label, command, blocked):
    (links_tree / "other").mkdir()
    (links_tree / "other/s9.gz").write_text("x")
    code, _, err = run_guard(bash(command, links_tree))
    assert (code, f"{links_tree}/db" in err) == ((2, True) if blocked else (0, False)), err


# After a cd into a folder that the call makes first, a relative path goes through a folder that is not on the disk yet.
# Each runs from <t>/tmp/x or <t>/tmp.X, and {up} is <t>.
NEW_FOLDER_CASES = [
    ("cp of a pattern", "cp {up}/new/f* {up}/links/", True),
    ("cp of a pattern, no / at the end", "cp {up}/new/f* {up}/links", True),
    ("cp -r of the contents", "cp -r {up}/new/. {up}/links", True),
    ("cp -rT", "cp -rT {up}/new {up}/links", True),
    ("zip -rm", "zip -rm a.zip {up}/links", True),
    ("zip -rm of a pattern", "zip -rm a.zip {up}/links/*", True),
    ("tar -h --remove-files", "tar -chf a.tar --remove-files {up}/links", True),
    ("gzip -rf", "gzip -rf {up}/links", True),
    ("cp of a file that no link is named like", "cp {up}/new/other {up}/links", False),
    ("cp of a pattern without a name in common", "cp {up}/new/o* {up}/links", False),
    ("zip -rmy", "zip -rmy a.zip {up}/links", False),
]


@pytest.mark.parametrize("enter,up", [("mkdir -p tmp/x && cd tmp/x", "../.."), ("cd $(mktemp -d -p .)", "..")],
                         ids=["mkdir", "mktemp"])
@pytest.mark.parametrize("label,command,blocked", NEW_FOLDER_CASES, ids=[c[0] for c in NEW_FOLDER_CASES])
def test_links_are_read_from_a_folder_that_is_not_there_yet(links_tree, enter, up, label, command, blocked):
    code, _, err = run_guard(bash(f"{enter} && {command.format(up=up)}", links_tree))
    assert (code, f"{links_tree}/db" in err) == ((2, True) if blocked else (0, False)), err


def test_cp_onto_links_sees_every_name(links_tree):
    for k in range(guard.GLOB_LIMIT + 50):
        (links_tree / f"new/a{k}").write_text("")
        (links_tree / f"links/a{k}").symlink_to(links_tree / "scratch/x.txt")
    assert run_guard(bash("cp -r new/. links/", links_tree))[0] == 2


def test_symlinked_root_is_resolved(tree):
    (tree / "dblink").symlink_to(tree / "db")
    (Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json").write_text(
        json.dumps({"protected_roots": [str(tree / "dblink")]}))
    assert run_guard(bash(f"rm -rf {tree}/db/gtdb", tree))[0] == 2


def test_a_root_may_be_written_with_a_variable(tree, monkeypatch):
    monkeypatch.setenv("BIOFLUX_TEST_DISK", str(tree))
    (Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json").write_text(
        json.dumps({"protected_roots": ["$BIOFLUX_TEST_DISK/db"]}))
    assert run_guard(bash(f"rm -rf {tree}/db/gtdb", tree))[0] == 2


def test_a_run_output_far_below_a_deleted_folder_is_found(tree):
    record = tree / "projects/a/b/c/d/out/bioflux/runs/x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    code, _, err = run_guard(bash(f"rm -rf {tree}/projects", tree))
    assert code == 2 and f"{tree}/projects/a/b/c/d/out," in err, err


# Brace groups, folder destinations, rsync --remove-source-files on a parent,
# cd inside ( ) and $( ), and here-documents read by a shell. Each case runs from the tree or
# from a folder in it; place is the protected place the reason must name, or None when the
# command must pass with nothing on stderr.
GROUP_AND_DESTINATION_CASES = [
    ("brace group holding a path", "rm -rf {t}/{{db/gtdb,x}}", "", "db"),
    ("brace group starting the target", "rm -rf {{{t}/db,/tmp/x}}", "", "db"),
    ("brace group holding ..", "rm -rf {t}/scratch/{{..,y}}", "", "db"),
    ("brace sequence", "rm -rf {t}/db/{{1..3}}", "", "db"),
    ("brace alternatives in scratch", "rm -rf {t}/scratch/{{a,b}} {t}/{{x,y}}", "", None),
    ("cp -r into a parent folder", "cp -r {t}/scratch/db {t}/", "", "db"),
    ("cp -r -t a parent folder", "cp -r -t {t} {t}/scratch/db", "", "db"),
    ("cp -r of another name into a parent", "cp -r {t}/scratch/a {t}/", "", None),
    ("mv into an existing parent folder", "mv {t}/scratch/reads {t}", "", "reads"),
    ("install into a parent folder", "install {t}/scratch/reads {t}/", "", "reads"),
    ("plain rsync into db", "rsync -a {t}/scratch/ {t}/db/", "", "db"),
    ("rsync without a trailing slash into a parent", "rsync -a {t}/scratch/db {t}/", "", "db"),
    ("rsync with a trailing slash out of db", "rsync -a {t}/db/ {t}/scratch/copy/", "", None),
    ("rsync --remove-source-files on a parent", "rsync -a --remove-source-files {t}/ /x/", "", "db"),
    ("rsync --remove-source-files from scratch", "rsync -a --remove-source-files {t}/scratch/ /x/", "", None),
    ("cd inside ( ) stays there", "(cd /tmp && ls); rm -rf db/gtdb", "", "db"),
    ("cd inside $( ) stays there", "X=$(cd /tmp && pwd); rm -rf db/gtdb", "", "db"),
    ("cd into db inside ( ), rm gtdb from scratch", "(cd {t}/db && ls); rm -rf gtdb", "scratch", None),
    ("cd into db inside ( ), rm x from scratch", "(cd {t}/db && ls); rm -rf x", "scratch", None),
    ("cd inside (...)>file stays there", "(cd /tmp; ls)>{t}/scratch/o; rm -rf db/gtdb", "", "db"),
    ("process substitution keeps the folder", "diff <(ls) x; rm -rf db/gtdb", "", "db"),
    ("unbalanced ) keeps the folder", "cd {t}/scratch; ls ); rm -rf ../db/gtdb", "", "db"),
    ("cd inside ( ) around <( )", "(diff <(ls) x; cd /tmp); rm -rf db/gtdb", "", "db"),
    ("here-document read by bash", "bash <<'EOF'\nrm -rf {t}/db\nEOF", "", "db"),
    ("here-document piped into bash", "cat <<'EOF' | bash\nrm -rf {t}/db\nEOF", "", "db"),
    ("here-document written to a file", "cat > notes.txt <<'EOF'\nrm -rf {t}/db\nEOF", "", None),
    ("harmless here-document read by bash", "bash <<'EOF'\necho hi\nEOF", "", None),
]


@pytest.mark.parametrize("label,command,cwd,place", GROUP_AND_DESTINATION_CASES,
                         ids=[c[0] for c in GROUP_AND_DESTINATION_CASES])
def test_groups_destinations_and_here_documents(tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


@pytest.fixture
def copy_tree(tree):
    """The tree plus a third root <t>/srv/db/kraken2; a download <t>/dl/db that holds kraken2,
    a new database <t>/dl/newdb that does not, and a scratch folder holding db/kraken2."""
    for path in ("srv/db/kraken2", "dl/db/kraken2", "dl/newdb", "scratch/db/kraken2"):
        (tree / path).mkdir(parents=True)
        (tree / path / "hash.k2d").write_text("x\n")
    machine = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    roots = json.loads(machine.read_text())["protected_roots"] + [str(tree / "srv/db/kraken2")]
    machine.write_text(json.dumps({"protected_roots": roots}))
    return tree


@pytest.fixture
def ln_tree(tree):
    """The tree plus two more roots in <t>/data, a file x.dmnd and a symlink kraken to k_v1; new ones in
    <t>/scratch; <t>/data/gtdb, a plain symlink to db/gtdb; and a symlink <t>/now to data."""
    for folder in ("data/k_v1", "scratch/kraken", "scratch/sub"):
        (tree / folder).mkdir(parents=True)
    for path in ("data/x.dmnd", "scratch/x.dmnd", "scratch/y.dmnd"):
        (tree / path).write_text("x\n")
    (tree / "data/kraken").symlink_to(tree / "data/k_v1")
    (tree / "data/gtdb").symlink_to(tree / "db/gtdb")
    (tree / "now").symlink_to(tree / "data")
    machine = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    roots = [*json.loads(machine.read_text())["protected_roots"], f"{tree}/data/x.dmnd", f"{tree}/data/kraken"]
    machine.write_text(json.dumps({"protected_roots": roots}))
    return tree


# ln puts a link of the source's name in a folder destination, in place of what has that name there. place is the
# protected place the reason must name, or None when the command must pass silently.
LN_CASES = [
    ("a file root in a folder", "ln -sf {t}/scratch/x.dmnd {t}/data/", "data/x.dmnd"),
    ("a file root with -t", "ln -sf -t {t}/data {t}/scratch/x.dmnd", "data/x.dmnd"),
    ("a file root in the working folder", "cd {t}/data && ln -sf ../scratch/x.dmnd .", "data/x.dmnd"),
    ("a symlink root in a folder", "ln -sfn {t}/scratch/kraken {t}/data/", "data/kraken"),
    ("through a symlink to the folder", "ln -sf {t}/scratch/x.dmnd {t}/now/", "data/x.dmnd"),
    ("a pattern that matches the root's name", "ln -sf {t}/scratch/*.dmnd {t}/data/", "data/x.dmnd"),
    ("a pattern that matches other names", "ln -sf {t}/scratch/y* {t}/data/", None),
    ("a new name beside the roots", "ln -s {t}/scratch/y.dmnd {t}/data/", None),
    ("a link into a database, made again", "ln -sf {t}/db/gtdb {t}/data/", None),
    ("a symlink itself with -n", "ln -sfn {t}/data/kraken {t}/now", None),
    ("a link of a protected folder's name", "ln -s {t}/scratch/db {t}/", None),
    ("the same with -b, which renames the folder", "ln -sb {t}/scratch/db {t}/", "db"),
]


@pytest.mark.parametrize("label,command,place", LN_CASES, ids=[c[0] for c in LN_CASES])
def test_ln_into_a_folder(ln_tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=ln_tree), ln_tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{ln_tree}/{place}," in err, err


# A copy into the folder above a protected place overwrites the place when the
# source holds the same path, or may when the source cannot be inspected. place is the
# protected place the reason must name, or None when the command must pass silently.
COPY_CASES = [
    ("cp -r a folder into the parent of its twin", "cp -r {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("rsync folder contents onto its twin", "rsync -av {t}/dl/db/ {t}/srv/db/", "srv/db/kraken2"),
    ("rsync a folder into the parent of its twin", "rsync -av {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("rsync scratch contents onto the tree", "rsync -a {t}/scratch/ {t}/", "db"),
    ("cp -r scratch/. onto the tree", "cp -r {t}/scratch/. {t}/", "db"),
    ("cp -rT onto the twin", "cp -rT {t}/dl/db {t}/srv/db", "srv/db/kraken2"),
    ("cp --no-target-directory onto the twin", "cp -r --no-target-directory {t}/dl/db {t}/srv/db", "srv/db/kraken2"),
    ("cp -r -t the parent of the twin", "cp -r -t {t}/srv {t}/dl/db", "srv/db/kraken2"),
    ("mv a folder into the parent of its twin", "mv {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("cp a source that does not exist yet", "cp -r {t}/dl/missing/. {t}/srv/db/", "srv/db/kraken2"),
    ("rsync a pattern onto the twin", "rsync -a {t}/dl/d*/ {t}/srv/db/", "srv/db/kraken2"),
    ("rsync from another machine onto the twin", "rsync -a server:/data/db/ {t}/srv/db/", "srv/db/kraken2"),
    ("cp -r a new database beside the root", "cp -r {t}/dl/newdb {t}/srv/", None),
    ("rsync a folder without the root's path onto the twin", "rsync -a {t}/dl/newdb/ {t}/srv/db/", None),
    ("cp -r newdb/. onto the twin", "cp -r {t}/dl/newdb/. {t}/srv/db", None),
    ("cp a file into the parent of the root", "cp {t}/dl/newdb/hash.k2d {t}/srv/db/", None),
    # a pattern is read as the names it matches
    ("cp -r a pattern whose names lack the root's path", "cp -r {t}/dl/newdb/* {t}/srv/", None),
    ("cp -r a pattern whose names hold it", "cp -r {t}/dl/* {t}/srv/", "srv/db/kraken2"),
]


@pytest.mark.parametrize("label,command,place", COPY_CASES, ids=[c[0] for c in COPY_CASES])
def test_copy_one_level_up(copy_tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=copy_tree), copy_tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{copy_tree}/{place}," in err, err


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root reads any folder")
def test_copy_from_an_unreadable_folder_is_blocked(copy_tree):
    locked = copy_tree / "dl/locked"
    locked.mkdir()
    locked.chmod(0)
    try:
        code, _, err = run_guard(bash(f"cp -r {locked}/. {copy_tree}/srv/db/", copy_tree))
    finally:
        locked.chmod(0o755)
    assert code == 2 and "cannot be read" in err, err


def add_run(folder):
    record = folder / "bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")


# A delete or a move of a folder is blocked for a run output at any depth in it, below a folder of any name and
# beside any number of other folders. Each runs from <t>/work.
BELOW_CASES = [
    ("rm below a folder named bioflux", "rm -rf proj", "proj/bioflux/run1"),
    ("rm a pattern above it", "rm -rf proj/*", "proj/bioflux/run1"),
    ("mv the folder above it", "mv proj old", "proj/bioflux/run1"),
    ("rsync --delete into the folder above it", "rsync -a --delete ../scratch/ proj/", "proj/bioflux/run1"),
    ("rm beside many folders", "rm -rf results", "results/2026/soil/run1"),
    ("rm a pattern beside many folders", "rm -rf results/2026*", "results/2026/soil/run1"),
    ("mv beside many folders", "mv results old", "results/2026/soil/run1"),
    ("find -delete beside many folders", "find results -name '*.tmp' -delete", "results/2026/soil/run1"),
    ("rm far above", "rm -rf far", "far/a/b/c/d/e/f/g/run1"),
    ("rm a pattern that ends above it", "rm -rf far/*/b/*", "far/a/b/c/d/e/f/g/run1"),
    ("rm the folders beside it", "rm -rf results/2024*", None),
    ("rm a pattern with no run below it", "rm -rf far/*/x* results/*/t1", None),
    ("cp into the folder with many folders", "cp ../scratch/x results/", None),
]


@pytest.fixture
def work_tree(tree):
    """The tree plus run outputs in <t>/work, one of them beside 2,100 folders of <t>/work/results/2024."""
    for run in ("proj/bioflux/run1", "results/2026/soil/run1", "far/a/b/c/d/e/f/g/run1"):
        add_run(tree / "work" / run)
    for k in range(2100):
        (tree / f"work/results/2024/t{k % 20}/s{k}").mkdir(parents=True)
    return tree


def test_run_outputs_are_found_at_any_depth(work_tree):
    for label, command, place in BELOW_CASES:
        code, _, err = run_guard(bash(command, work_tree / "work"))
        if place is None:
            assert (code, err) == (0, ""), (label, err)
        else:
            assert code == 2 and f"contains {work_tree}/work/{place}," in err, (label, err)


def test_only_the_folders_a_pattern_matches_are_searched(tree, monkeypatch):
    for folder in ("a1/x/y", "a2/x", "b1/x"):
        (tree / "scratch" / folder).mkdir(parents=True)
    read = []
    subfolders = guard._subfolders
    monkeypatch.setattr(guard, "_subfolders",
                        lambda folder: read.append(os.path.relpath(folder, tree / "scratch")) or subfolders(folder))
    assert guard.check_bash(f"rm -rf {tree}/scratch/a*/x", tree, [], []) is None
    assert sorted(read) == [".", "a1", "a1/x", "a1/x/y", "a2", "a2/x"]
    read.clear()
    assert guard.check_bash(f"echo x > {tree}/scratch/a*", tree, [], []) is None  # writes to one name: no deeper
    assert sorted(read) == [".", "a1", "a2"]


def test_copy_reasons_leave_the_command_to_the_user(copy_tree):
    for source, words in (("dl/db", " holds "), ("later/db", " does not exist yet, ")):
        code, _, err = run_guard(bash(f"cp -r {copy_tree}/{source} {copy_tree}/srv/", copy_tree))
        assert code == 2 and words in err, err
        assert err.endswith(" Use a new folder, or show the user the command; they run it themselves.\n"), err


def test_running_and_failed_outputs_are_protected(tree):
    record = tree / "out_running/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    for out in ("out_running", "out_failed"):  # no exit line yet; exit 1
        for command in (f"rm -rf {tree}/{out}", f"rm -rf {tree}/{out}/tmp"):
            code, _, err = run_guard(bash(command, tree))
            assert code == 2 and f"{tree}/{out}," in err, err
        edit = {"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(tree / out / "notes.txt")}}
        code, _, err = run_guard(edit)
        assert code == 2 and "read-only" in err, err


# Wrappers, pushd and popd, in-place compressors, sed -i, extraction,
# downloads and Snakemake's own deletes. Each runs from a folder in the tree (cwd).
GAP_CASES = [
    ("conda run a clean-up script", "conda run -n x bash clean_workdir.sh --run", "", True),
    ("conda run rm", "conda run -n x rm -rf {t}/db", "", True),
    ("conda run --cwd", "conda run --cwd {t}/db -n x rm -rf gtdb", "scratch", True),
    ("conda run --name= and flags", "conda run --name=x --no-capture-output --live-stream rm -rf {t}/db/gtdb", "", True),
    ("mamba run a clean-up script", "mamba run -n x bash clean_workdir.sh --run", "", True),
    ("mamba run rm", "mamba run -p {t}/scratch/env rm -rf {t}/db", "", True),
    ("micromamba run rm", "micromamba run -n x --debug-wrapper-scripts rm -rf {t}/reads", "", True),
    ("conda run rm in scratch is fine", "conda run -n x rm -rf {t}/scratch/tmp", "", False),
    ("sudo -D", "sudo -D {t}/db rm -rf gtdb", "scratch", True),
    ("stdbuf -o with its value apart", "stdbuf -o L rm -rf {t}/db", "", True),
    ("a [:class:] in a pattern", "rm -rf {t}/d[[:alpha:]]", "", True),
    ("rsync --del", "rsync -a --del {t}/scratch/ {t}/db/..", "", True),
    ("rsync --delete-after", "rsync -a --delete-after {t}/scratch/ {t}/db/..", "", True),
    ("cp --target-directory=", "cp --target-directory={t}/db {t}/scratch/x", "", True),
    ("install -d makes each folder", "install -d {t}/db/new {t}/scratch/new", "", True),
    ("ln -s with a target alone writes here", "cd {t}/db && ln -s /etc/hosts", "", True),
    (">| into db", "echo x >| {t}/db/f", "", True),
    ("&>> into db", "echo x &>> {t}/db/f", "", True),
    ("pushd, then rm", "pushd {t}; rm -rf db", "scratch", True),
    ("popd on an empty stack stays", "popd; rm -rf db", "", True),
    ("popd goes back", "pushd {t}/db && popd && rm -rf gtdb", "scratch", False),
    ("popd goes back one folder", "pushd {t}/scratch; pushd {t}; popd; rm -rf db", "", False),
    ("pushd inside ( ) stays there", "(pushd {t}); rm -rf db", "scratch", False),
    ("gunzip reads", "gunzip {t}/reads/s1_R1.fastq.gz", "", True),
    ("gzip reads", "gzip {t}/reads/s1_R1.fastq", "", True),
    ("pigz -d reads", "pigz -d -p 8 {t}/reads/s1_R1.fastq.gz", "", True),
    ("unpigz reads", "unpigz {t}/reads/s1_R1.fastq.gz", "", True),
    ("bgzip in db", "bgzip -@ 4 {t}/db/variants.vcf", "", True),
    ("bgzip -l is a level", "bgzip -l 9 {t}/db/variants.vcf", "", True),
    ("xz in db", "xz -T 4 {t}/db/table.tsv", "", True),
    ("unxz in db", "unxz {t}/db/table.tsv.xz", "", True),
    ("bzip2 -k in db", "bzip2 -k {t}/db/table.tsv", "", True),
    ("bunzip2 in db", "bunzip2 {t}/db/table.tsv.bz2", "", True),
    ("zstd --rm in db", "zstd --rm {t}/db/table.tsv", "", True),
    ("unzstd in db", "cd {t}/db && unzstd table.tsv.zst", "", True),
    ("gzip -r on a parent", "gzip -r {t}", "", True),
    ("gzip -c to scratch", "gzip -c {t}/reads/s1_R1.fastq > {t}/scratch/x.gz", "", False),
    ("pigz -l and gzip -t only read", "pigz -l {t}/reads/a.gz && gzip -t {t}/reads/a.gz", "", False),
    ("gunzip -dc to a pipe", "gunzip -dc {t}/reads/a.gz | head", "", False),
    ("gzip -c into db", "gzip -c {t}/scratch/x > {t}/db/x.gz", "", True),
    ("sed -i", "sed -i 's/a/b/' {t}/db/version.txt", "", True),
    ("sed -i.bak -e", "sed -i.bak -e 's/a/b/' {t}/db/version.txt", "", True),
    ("sed --in-place", "sed --in-place -E 's/a/b/' {t}/db/version.txt", "", True),
    ("sed -i on a relative file", "sed -i -e s/a/b/ version.txt", "db", True),
    ("sed without -i only reads", "sed -n 1p {t}/db/version.txt", "", False),
    ("sed -i in scratch", "sed -i 's/a/b/' {t}/scratch/x.txt", "", False),
    ("tar -x -C db", "tar -xzf {t}/scratch/a.tar.gz -C {t}/db", "", True),
    ("tar --directory=", "tar --extract --file=a.tar --directory={t}/db", "scratch", True),
    ("tar old style in db", "tar xzf {t}/scratch/a.tar.gz", "db", True),
    ("tar -x in reads", "tar -x -f {t}/scratch/a.tar", "reads", True),
    ("tar --get", "tar --get -f a.tar -C {t}/db", "scratch", True),
    ("tar -x -C scratch", "tar -xzf a.tar.gz -C {t}/scratch", "", False),
    ("tar -t in db only lists", "tar -tzf a.tar.gz", "db", False),
    ("tar -xO to stdout", "tar -xOzf {t}/db/a.tar.gz member | head", "db", False),
    ("unzip -d db", "unzip -o {t}/scratch/x.zip -d {t}/db", "", True),
    ("unzip in db", "unzip -q x.zip", "db", True),
    ("unzip -d scratch", "unzip {t}/db/x.zip -d {t}/scratch", "", False),
    ("unzip -l in db only lists", "unzip -l x.zip", "db", False),
    ("wget -O into db", "wget -O {t}/db/x.tar.gz https://example.org/x.tar.gz", "", True),
    ("wget -P into db", "wget -q -P {t}/db https://example.org/x.tar.gz", "", True),
    ("wget in db", "wget https://example.org/x.tar.gz", "db", True),
    ("wget -O into scratch", "wget -O {t}/scratch/x.tar.gz https://example.org/x.tar.gz", "db", False),
    ("wget -O - to a pipe", "wget -qO- https://example.org/x | head", "db", False),
    ("curl -o into db", "curl -fsSL -o {t}/db/x.tar.gz https://example.org/x.tar.gz", "", True),
    ("curl -O in db", "curl -O https://example.org/x.tar.gz", "db", True),
    ("curl --output-dir db", "curl --output-dir {t}/db -O https://example.org/x.tar.gz", "", True),
    ("curl -o into scratch", "curl -o {t}/scratch/x https://example.org/x", "db", False),
    ("curl to stdout", "curl -s https://example.org/x | head", "db", False),
    ("snakemake --delete-all-output", "snakemake --delete-all-output --cores 1", "", True),
    ("snakemake --delete-temp-output", "snakemake -n --delete-temp-output", "", True),
    ("abbreviated --delete-all", "snakemake --delete-all --cores 1", "", True),
    ("python -m snakemake --delete-all-output", "python -u -m snakemake --delete-all-output", "", True),
    ("python -msnakemake --delete-all-output", "python -msnakemake --delete-all-output", "", True),
    ("launch.py -- --delete-all-output", "python tools/launch.py --config c.yaml --name x -- --delete-all-output", "", True),
    ("conda run snakemake --delete-temp-output", "conda run -n x snakemake --delete-temp-output", "", True),
    ("snakemake dry run", "snakemake -n --cores 1", "", False),
    ("launch.py dry run", "python tools/launch.py --config c.yaml --name x --dry-run", "", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", GAP_CASES, ids=[c[0] for c in GAP_CASES])
def test_everyday_forms(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Wrappers that start a command of their own, and programs that delete or rename what they are given. Each runs
# from a folder in the tree (cwd).
PROGRAM_CASES = [
    ("ionice", "ionice -c3 rm -rf {t}/out_done", "", True),
    ("ionice with values, then nice", "ionice -c 2 -n 7 nice -n 19 rm -rf {t}/out_done", "", True),
    ("ionice around a copy out of db", "ionice -c3 cp -r {t}/db/gtdb {t}/scratch/", "", False),
    ("setsid", "setsid -f rm -rf {t}/out_done", "", True),
    ("setsid of a harmless command", "setsid true", "", False),
    ("screen", "screen -dmS x bash -c 'rm -rf {t}/out_done'", "", True),
    ("screen, a cd and a relative path", "screen -d -m -S x bash -c 'cd {t}/db && rm a.tar.gz'", "", True),
    ("screen -Logfile", "screen -L -Logfile {t}/scratch/x.log -dmS x bash -c 'rm -rf {t}/out_done'", "", True),
    ("screen -Logfile, last", "screen -dmS x -L -Logfile x.log rm -rf {t}/out_done", "", True),
    ("screen with a harmless command", "screen -dmS x bash -c 'cd {t}/scratch && rm a.tar.gz'", "", False),
    ("screen -ls", "screen -ls x", "db", False),
    ("screen -X quit", "screen -S x -X quit", "db", False),
    ("tar --remove-files", "tar -czf {t}/scratch/o.tgz --remove-files {t}/out_done", "", True),
    ("tar --remove-files, -C", "tar --remove-files -czf {t}/scratch/o.tgz -C {t} out_done", "scratch", True),
    ("tar --remove-files after its operand", "tar czf o.tgz ../out_done --remove-files", "scratch", True),
    ("tar --remove-files, -C twice", "tar --remove-files -cf o.tar -C {t} -C db gtdb", "scratch", True),
    ("tar --remove-files, --", "tar -cf o.tar --remove-files -C {t} -- db", "scratch", True),
    ("tar --remove-files, an absolute path after -C", "tar -cf o.tar --remove-files -C /tmp $BIOFLUX_CONFIG_DIR/../db",
     "scratch", True),
    ("tar --remove-files of a parent", "tar -czf /tmp/o.tgz --remove-files {t}", "", True),
    ("tar --remove-files in scratch", "tar -czf o.tgz --remove-files -C {t}/scratch old", "", False),
    ("tar --remove-files --exclude", "tar -czf o.tgz --exclude db --remove-files scratch/old", "", False),
    ("tar -c of db", "tar -czf {t}/scratch/db.tgz -C {t} db", "", False),
    ("tar -x --remove-files keeps its members", "tar -xf a.tar --remove-files db", "scratch", False),
    ("zip -rm", "zip -rm {t}/scratch/o.zip {t}/out_done", "", True),
    ("zip --move, last", "zip -r {t}/scratch/o.zip out_done --move", "", True),
    ("zip -m, an option with a value", "zip -b /tmp -r -m o.zip {t}/out_done", "scratch", True),
    ("zip -rm in scratch", "zip -rm {t}/scratch/o.zip {t}/scratch/old", "", False),
    ("zip -r of db", "zip -r {t}/scratch/db.zip {t}/db", "", False),
    ("zip -x with its value glued to it", "zip -r o.zip {t}/out_done -x\\*.bam", "scratch", False),
    ("zip -n and -s with their values", "zip -r -n.bam:.gz -s64m o.zip {t}/out_done", "scratch", False),
    ("zip -m before -x", "zip -rmx\\*.bam o.zip {t}/out_done", "scratch", True),
    ("zip -m after two-letter options", "zip -nwicdbm o.zip {t}/out_done", "scratch", True),
    ("rename", "rename _1 _R1 {t}/reads/*.gz", "", True),
    ("rename with a Perl expression", "rename 's/_1/_R1/' s1_1.fastq.gz", "reads", True),
    ("rename -e", "rename -e 's/_1/_R1/' {t}/reads/s1_1.fastq.gz", "", True),
    ("rename.ul of a run output", "rename.ul -v out_done old {t}/out_done", "", True),
    ("rename, -n too late", "rename.ul _1 _R1 {t}/reads/s1_1.fastq.gz -n", "", True),
    ("rename -n", "rename -n 's/_1/_R1/' {t}/reads/*.gz", "", False),
    ("rename -vn", "rename.ul -vn _1 _R1 {t}/reads/*.gz", "", False),
    ("rename in scratch", "rename _1 _R1 {t}/scratch/*.gz", "", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", PROGRAM_CASES, ids=[c[0] for c in PROGRAM_CASES])
def test_wrappers_and_programs_that_remove(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# git clean and git stash take away what git does not track. <t>/repo is a repository with a run output in it,
# <t>/bare one without. Each runs from a folder in the tree (cwd).
GIT_CASES = [
    ("clean -fd", "git clean -fd", "repo", True),
    ("clean -fdx", "git clean -fdx", "repo", True),
    ("clean -i", "git clean -i", "repo", True),
    ("clean from inside the output", "git clean -f", "repo/out/tmp", True),
    ("clean, a path", "git clean -fdx -- out", "repo", True),
    ("clean, the top folder", "git clean -fdx :/", "repo/sub", True),
    ("clean, a pattern that git reads", "git clean -fdx '*.log'", "repo", True),
    ("clean, a pattern below the output", "git clean -f 'out/*.log'", "repo", True),
    ("clean -C", "git -C {t}/repo clean -fd", "", True),
    ("clean -C twice", "git -C {t} -C repo clean -fd", "scratch", True),
    ("clean -C, an absolute path", "git -C {t}/bare clean -fd $BIOFLUX_CONFIG_DIR/../db", "", True),
    ("clean -C to a substitution", 'git -C "$(git rev-parse --show-toplevel)" clean -fdx', "repo", True),
    ("clean after options with values",
     "git --git-dir {t}/repo/.git --work-tree {t}/repo -c clean.requireForce=false --no-pager clean -d", "scratch", True),
    ("clean --work-tree=, a path", "git --git-dir=x --work-tree={t}/repo clean -fd out", "scratch", True),
    ("clean --work-tree, a path from the working folder", "git --git-dir=../.git --work-tree=.. clean -fd ../out", "repo/sub",
     True),
    ("clean -e with a value", "git clean -fd -e -n", "repo", True),
    ("clean behind a wrapper", "nice git clean -fdx", "repo", True),
    ("stash -u", "git stash -u", "repo", True),
    ("stash -u in a subfolder", "git stash -u", "repo/sub", True),
    ("stash --all", "git stash --all", "repo", True),
    ("stash push -a", "git stash push -a -m wip", "repo", True),
    ("stash push -um", "git stash push -um wip", "repo", True),
    ("stash save --include-untracked", "git stash save --include-untracked sub", "repo", True),
    ("stash -C", "git -C {t}/repo/sub stash -u", "", True),
    ("stash, a path", "git stash push -u out", "repo", True),
    ("clean -n", "git clean -n", "repo", False),
    ("clean -nfd", "git clean -nfd", "repo", False),
    ("clean --dry-run", "git clean -fdx --dry-run", "repo", False),
    ("clean --help", "git clean --help", "repo", False),
    ("--help clean", "git --help clean", "repo", False),
    ("clean of a harmless path", "git clean -fd sub", "repo", False),
    ("clean of a harmless pattern", "git clean -fd 'sub/*.log' 'tmp*'", "repo", False),
    ("clean in a harmless subfolder", "git clean -fd", "repo/sub", False),
    ("clean of another repository", "git -C {t}/bare clean -fdx", "repo", False),
    ("stash", "git stash", "repo", False),
    ("stash push -m", "git stash push -m -u", "repo", False),
    ("stash list and pop", "git stash list && git stash pop && git stash show -u", "repo", False),
    ("stash push -u of a harmless path", "git stash push -u -- sub", "repo", False),
    ("stash -u in another repository", "git stash -u", "bare", False),
    ("a commit about git clean", "git commit -m 'git clean -fdx'", "repo", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", GIT_CASES, ids=[c[0] for c in GIT_CASES])
def test_git_clean_and_stash(tree, label, command, cwd, blocked):
    for folder in ("repo/.git", "repo/sub", "repo/out/tmp", "repo/out/bioflux/runs/r1", "bare/.git"):
        (tree / folder).mkdir(parents=True)
    (tree / "repo/out/bioflux/runs/r1/status.txt").write_text("started 2026-11-16 09:00:00\n")
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_a_block_of_git_names_the_way_out(tree):
    (tree / ".git").mkdir()
    note = ("Name the files or folders it should take (git clean -fd docs, git stash push -u docs), or leave out -u. "
            "Do not try another way.")
    for command, noted in (("git stash -u", True), ("git clean -fd", True), ("rm -rf .", False)):
        code, _, err = run_guard(bash(command, tree))
        assert code == 2 and (note in err) is noted, err


# bgzip -o, and zstd or unzstd -o without --rm, keep their input files, so only
# the -o file is a write. place is the protected place the reason must name, or None when the
# command must pass with nothing on stderr.
OUTPUT_CASES = [
    ("zstd -d -o out of db", "zstd -d -o /tmp/table.tsv {t}/db/table.tsv.zst", None),
    ("bgzip -d -o out of db", "bgzip -d -o /tmp/v.vcf {t}/db/v.vcf.gz", None),
    ("zstd -o= out of db", "zstd -d -o=/tmp/table.tsv {t}/db/table.tsv.zst", None),
    ("unzstd -o out of reads", "unzstd -o /tmp/s1.fastq {t}/reads/s1.fastq.zst", None),
    ("bgzip --output and --output= out of db",
     "bgzip -d --output /tmp/v.vcf {t}/db/v.vcf.gz; bgzip -d --output=/tmp/w.vcf {t}/db/w.vcf.gz", None),
    ("zstd --rm -o deletes its input", "zstd -d --rm -o /tmp/x {t}/db/x.zst", "db"),
    ("bgzip -o into db", "bgzip -d -o {t}/db/out.vcf /tmp/v.vcf.gz", "db"),
    ("bgzip -oFILE into db", "bgzip -d -o{t}/db/out.vcf /tmp/v.vcf.gz", "db"),
    ("zstd -o= into reads", "zstd -o={t}/reads/s1.fastq.zst /tmp/s1.fastq", "reads"),
    ("zstd --output-dir-flat into db", "zstd --output-dir-flat {t}/db /tmp/table.tsv", "db"),
    ("zstd --output-dir-mirror= into db", "zstd -r --output-dir-mirror={t}/db /tmp/tables", "db"),
    ("unzstd --output-dir-flat out of db", "unzstd --output-dir-flat /tmp {t}/db/table.tsv.zst", None),
]


@pytest.mark.parametrize("label,command,place", OUTPUT_CASES, ids=[c[0] for c in OUTPUT_CASES])
def test_compressor_output_keeps_the_input(tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


def test_snakemake_deletes_leave_it_to_the_user(tree):
    code, _, err = run_guard(bash("snakemake --delete-all-output", tree))
    assert code == 2 and "--delete-all-output" in err and "user's job" in err


def test_symlink_before_dotdot_is_resolved(tree):
    (tree / "scratch/link2").symlink_to(tree / "db/gtdb")
    for command in (f"rm -rf {tree}/scratch/link2/../x", f"cd {tree}/scratch/link2 && rm -rf ../x"):
        code, _, err = run_guard(bash(command, tree))
        assert code == 2 and f"{tree}/db," in err, err
    # bash's cd is logical, so cd link2/.. lands in scratch and rm -rf x stays there
    assert run_guard(bash(f"cd {tree}/scratch/link2/.. && rm -rf x", tree)) == (0, "", "")


def test_edit_inside_db_is_blocked(tree):
    payload = {"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(tree / "db/notes.txt")}}
    code, _, err = run_guard(payload)
    assert code == 2 and "read-only" in err


def test_write_elsewhere_is_allowed(tree):
    payload = {"tool_name": "Write", "cwd": str(tree), "tool_input": {"file_path": str(tree / "scratch/run.yaml")}}
    assert run_guard(payload)[0] == 0
    # a file name is no pattern: d[b] is a folder of its own beside db
    payload["tool_input"]["file_path"] = str(tree / "d[b]/x")
    assert run_guard(payload) == (0, "", "")


@pytest.mark.parametrize("raw", ["not json", "{}", '{"tool_name": "Read", "tool_input": {}}',
                                 '{"tool_name": "Bash", "tool_input": {}}'])
def test_unexpected_input_fails_open(tree, raw):
    code, _, err = run_guard(raw)
    assert code == 0 and "Traceback" not in err


def test_input_nested_too_deeply_still_fails_open(tree):
    # A RecursionError blocks only inside the checks; one while the hook reads its input is a problem
    # with that input, which allows the call. Python 3.14 goes by the real stack size: with a big one (as on GitHub's
    # runners) it reads all of this input and finds it unfinished, which allows the call with the other message.
    code, out, err = run_guard("[" * 100000)
    assert (code, out) == (0, "") and err.count("\n") == 1
    assert err.startswith(("guard: internal error RecursionError(", "guard: the hook input is not JSON"))


def test_malformed_machine_facts_keeps_cleanup_protection(tree):
    (Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json").write_text("{broken")
    assert run_guard(bash("bash clean_workdir.sh --run", tree), "--cleanup-script", "clean_workdir.sh")[0] == 2
    assert run_guard(bash(f"rm -rf {tree}/db/gtdb", tree))[0] == 0


# A machine.json that is there and cannot be used, and what the message says of it.
UNUSABLE_FACTS = [
    ("a comma too many", b'{"protected_roots": ["/x"],}', "it is not valid JSON: "),
    ("empty", b"", "it is not valid JSON: "),
    ("a byte order mark", b'\xef\xbb\xbf{"protected_roots": []}', "it is not valid JSON: "),
    ("not UTF-8", b'{"protected_roots": ["/\xe4"]}', "it is not UTF-8 text)"),
    ("nested too deeply", b"[" * 200_000, "it is not valid JSON: "),
    ("a list", b"[]", "it is not a JSON object)"),
    ("roots that are no list", b'{"protected_roots": "/x"}', "its protected_roots is not a list)"),
    ("a folder", None, "it cannot be read: "),
]


@pytest.mark.parametrize("label,content,reason", UNUSABLE_FACTS, ids=[c[0] for c in UNUSABLE_FACTS])
def test_unusable_machine_facts_are_reported(tree, label, content, reason):
    facts = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    facts.unlink()
    if content is None:
        facts.mkdir()
    else:
        facts.write_bytes(content)
    calls = [bash(f"rm -rf {tree}/db/gtdb", tree)] + [
        {"tool_name": tool, "cwd": str(tree), "tool_input": {"file_path": f"{tree}/db/x"}} for tool in ("Edit", "Write")]
    for call in calls:
        code, out, err = run_guard(call)
        message = json.loads(out)["systemMessage"]
        assert (code, err) == (0, "") and list(json.loads(out)) == ["systemMessage"]
        assert message.startswith(f"guard: {facts} cannot be used ({reason}"), message
        assert message.endswith("), so no database or input folder is protected. Ask the user to repair it; do not "
                                "remove it: it lists the protected folders of all workflows."), message
    code, out, err = run_guard(bash(f"rm -rf {tree}/out_done", tree))
    assert (code, out) == (2, "") and "is inside" in err  # a run output stays protected
    edited_call = {"hook_event_name": "PostToolUse", "tool_name": "Edit", "tool_input": {"file_path": "a.txt"}}
    assert run_guard(edited_call, "--config-reminder") == (0, "", "")


def test_missing_machine_facts_or_roots_stay_silent(tree):
    facts = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    facts.write_text("{}")
    assert run_guard(bash("ls", tree)) == (0, "", "")
    facts.unlink()
    assert run_guard(bash("ls", tree)) == (0, "", "")
    facts.symlink_to(tree / "gone.json")  # the link is there, the file is not
    assert "cannot be used" in run_guard(bash("ls", tree))[1]


def test_config_reminder(tree):
    payload = {"hook_event_name": "PostToolUse", "tool_name": "Edit", "cwd": str(tree),
               "tool_input": {"file_path": str(tree / "scratch/run.yaml")}}
    code, out, err = run_guard(payload, "--config-reminder")
    assert code in (0, 2) and "snakemake -n --configfile" in out + err
    payload["tool_input"]["file_path"] = str(tree / "scratch/notes.txt")
    assert run_guard(payload, "--config-reminder")[:2] == (0, "")


def edited(tree, name="scratch/run.yaml"):
    return {"hook_event_name": "PostToolUse", "tool_name": "Edit", "cwd": str(tree),
            "tool_input": {"file_path": str(tree / name)}}


def test_reminder_default_is_unchanged(tree):
    path = str(tree / "scratch/run.yaml")
    context = f"You edited {path}. Run the dry run (snakemake -n --configfile {path}) before launching."
    answer = {"hookSpecificOutput": {"hookEventName": "PostToolUse", "additionalContext": context}}
    assert run_guard(edited(tree), "--config-reminder") == (0, json.dumps(answer) + "\n", "")


def test_reminder_uses_the_check_command(tree):
    # {file} is replaced as plain text: the other braces of a command, such as ${OUT}, stay as written
    command = "Rscript scripts/run.R {file} --out ${OUT} --check"
    code, out, err = run_guard(edited(tree), "--config-reminder", "--check-command", command)
    assert (code, err) == (0, "")
    path = str(tree / "scratch/run.yaml")
    assert json.loads(out)["hookSpecificOutput"]["additionalContext"] == (
        f"You edited {path}. Run the dry run (Rscript scripts/run.R {path} --out ${{OUT}} --check) before launching.")
    notes = edited(tree, "scratch/notes.txt")
    assert run_guard(notes, "--config-reminder", "--check-command", command) == (0, "", "")


@pytest.mark.parametrize("args", [["--check-command", "make check"], ["--check-command", ""], ["--check-command"]],
                         ids=["no {file}", "empty", "no value"])
def test_check_command_without_file_is_ignored(tree, args):
    # as --cleanup-script without a name is: the option changes nothing
    default = run_guard(edited(tree), "--config-reminder")
    assert run_guard(edited(tree), "--config-reminder", *args) == default


def test_settings_command_line_runs_the_guard(tree):
    settings = json.loads((GUARD.parents[1] / "settings.json").read_text())
    bash_hook = settings["hooks"]["PreToolUse"][0]
    assert bash_hook["matcher"] == "Bash"
    command = bash_hook["hooks"][0]["command"]
    # A filled settings.json names the workflow's own clean-up scripts, or none: run the first one, else
    # delete inside a protected root.
    names = [value for option, value in pairwise(shlex.split(command)) if option == "--cleanup-script"]
    blocked = f"bash {shlex.quote(names[0])} --run" if names else f"rm -rf {tree}/db/gtdb"
    env = dict(os.environ, CLAUDE_PROJECT_DIR=str(GUARD.parents[2]))
    proc = subprocess.run(["sh", "-c", command], input=json.dumps(bash(blocked, tree)),
                          capture_output=True, text=True, env=env, check=False)
    # The guard's own message, as python3 exits 2 too when it cannot open the file
    message = (guard.CLEANUP_MESSAGE.format(name=names[0]) if names else
               guard.INSIDE_MESSAGE.format(target=f"{tree}/db/gtdb", place=f"{tree}/db"))
    assert (proc.returncode, proc.stderr) == (2, message + "\n"), proc.stderr


def test_settings_give_each_guard_hook_a_timeout():
    # Past the hook's timeout Claude Code runs the call unchecked, so each entry that runs the guard
    # sets it to twice DEADLINE_SECONDS (the default may differ), which leaves half of it as margin.
    settings = json.loads((GUARD.parents[1] / "settings.json").read_text())
    entries = [hook for groups in settings["hooks"].values() for group in groups for hook in group["hooks"]
               if "/.claude/hooks/guard.py" in hook["command"]]
    assert [hook.get("timeout") for hook in entries] == [2 * guard.DEADLINE_SECONDS] * 3 == [60] * 3


# Template 0.2, fail-open gaps: commands that exited 0 although they delete or write inside a
# protected place, or made the guard raise (a raising hook allows the call).

def test_long_brace_words_finish_in_time(tree):
    # 1,020 characters with 980 braces (972 unpaired, then eight {a,b}) once took about 11 s,
    # and a hook killed at its timeout cannot block; paired braces without a comma cost about as
    # much (three words of 1,024 characters took about 11 s).
    unpaired = "db/gtdb/" + "{" * 972 + "{a,b}" * 8
    paired = "db/" + "{,}" * 8 + "{" * 500 + "}" * 497
    assert (len(unpaired), unpaired.count("{"), len(paired)) == (1020, 980, 1024)
    for words in (unpaired, " ".join([paired] * 3)):
        with in_few_seconds():
            code, _, err = run_guard(bash(f"rm -rf {words}", tree))
        assert code == 2 and f"{tree}/db," in err, err


def test_brace_work_budget_covers_the_whole_command(tree):
    # Once the command's brace expansions have made BRACE_WORK_LIMIT words, a word is
    # checked as a glob over the part before its first brace.
    eight = "{a,b}" * 8  # makes 510 words, keeps 256
    words = [f"scratch/{eight}"] * 20 + ["db/{x,y}"]
    budget = [guard.BRACE_WORK_LIMIT, guard.NAMES_LIMIT, {}, set(), [guard.SEARCH_BUDGET], set(), guard.BRACE_WORK_LIMIT]
    (expanded,) = guard._expand_words(words, budget)  # one list: both brace counts run out at the same word
    assert len(expanded) == 19 * 256 + 2 and expanded[-2:] == ["scratch/*", "db/*"]
    code, _, err = run_guard(bash("rm -rf " + " ".join(words), tree))
    assert code == 2 and f"{tree}/db," in err, err


def test_long_body_mark_is_not_a_body(tree):
    # int() refuses more than 4,300 digits (Python >= 3.11), so a long mark would make the guard raise.
    code, _, err = run_guard(bash(f"cat <{guard.BODY}{'1' * 5000}{guard.BODY}; rm -rf {tree}/db/gtdb", tree))
    assert code == 2 and f"{tree}/db," in err, err
    assert guard.BODY_MARK.fullmatch(guard.BODY + "1" * 9 + guard.BODY)
    assert guard.BODY_MARK.fullmatch(guard.BODY + "1" * 10 + guard.BODY) is None


# A | after the ) or } that ends a group pipes the group's here-document into the shell.
GROUP_PIPE_CASES = [
    ("( ) | bash", "(cat <<'EOF') | bash\nrm -rf {t}/db\nEOF", True),
    ("{ } | bash", "{{ cat <<'EOF'; }} | bash\nrm -rf {t}/db\nEOF", True),
    ("( ) 2>/dev/null | bash", "(cat <<'EOF') 2>/dev/null | bash\nrm -rf {t}/db\nEOF", True),
    ("{ } 2>/dev/null | sh", "{{ cat <<'EOF'; }} 2>/dev/null | sh\nrm -rf {t}/db\nEOF", True),
    ("( ) | grep", "(cat <<'EOF') | grep rm\nrm -rf {t}/db\nEOF", False),
    ("{ } > file", "{{ cat <<'EOF'; }} > {t}/scratch/a.sh\nrm -rf {t}/db\nEOF", False),
]


@pytest.mark.parametrize("label,command,blocked", GROUP_PIPE_CASES, ids=[c[0] for c in GROUP_PIPE_CASES])
def test_pipe_after_a_group(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# A case pattern and its ) are neither a command nor the end of a subshell. Each runs
# from a folder in the tree (cwd).
CASE_CASES = [
    ("cd in a subshell after a case", "(case x in x) echo;; esac; cd /tmp); rm -rf db/gtdb", "", True),
    ("patterns with ( and |", "(case x in (a|b) echo;; c) echo;; esac; cd /tmp); rm -rf db/gtdb", "", True),
    ("a pattern named cd", "case x in\ncd) echo;;\nesac\nrm -rf db/gtdb", "", True),
    ("lines ending in ; and a subshell",
     "case $1 in\n  build) echo building;\n    (cd /tmp && make)\n    ;;\nesac\nrm -rf db/gtdb", "", True),
    ("cd in a case carries on", "case x in x) cd {t}/db;; esac; rm -rf gtdb", "scratch", True),
    ("cd in a case in a subshell stays there", "(case x in x) cd {t}/db;; esac); rm -rf gtdb", "scratch", False),
    # a quoted case, in or esac is a plain word in bash, so what follows still runs
    ("a quoted case before a subshell", "\"case\" x in\n(rm -rf {t}/db)", "", True),
    ("a quoted case inside a subshell", "(cd /tmp; \"case\" x in\nfoo); rm -rf db/gtdb", "", True),
    ("an escaped case", "\\case x in\nrm -rf {t}/db\nls", "", True),
    ("a quoted esac", "(case x in a) ;; 'esac') ;; b) ;; esac; cd /tmp); rm -rf db/gtdb", "", True),
]


@pytest.mark.parametrize("label,command,cwd,blocked", CASE_CASES, ids=[c[0] for c in CASE_CASES])
def test_case_patterns(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Backticks are looked into like $( ), whose command keeps the words after it, and
# find -exec shred (or rmdir, unlink) deletes what it finds. Each runs from a folder in the tree.
SUBSTITUTION_CASES = [
    ("rm in backticks", "echo `rm -rf {t}/db/gtdb`", "", True),
    ("rm in backticks in an assignment", "X=`rm -rf {t}/db/gtdb`", "", True),
    ("2> inside backticks", "X=`2>/dev/null rm -rf {t}/db/gtdb`", "", True),
    ("a comment in backticks ends at the backtick", "echo `ls # x`; rm -rf {t}/db/gtdb", "", True),
    ("words after backticks", "rm -rf `echo x` {t}/db/gtdb", "", True),
    ("words after $( )", "rm -rf $(echo x) {t}/db/gtdb", "", True),
    ("cp after $( )", "cp $(ls) {t}/db/", "", True),
    ("rm in <( )", "diff <(rm -rf {t}/db/gtdb) x", "", True),
    ("cd in backticks stays there", "X=`cd {t}/db`; rm -rf gtdb", "scratch", False),
    ("backticks in single quotes are text", "echo '`rm -rf {t}/db`'", "", False),
    ("ls in backticks", "echo `ls {t}/db` $(ls {t}/reads)", "", False),
    ("echo after $( ) only prints", "echo $(date) rm -rf {t}/db", "", False),
    ("find -exec shred", "find {t}/db -name '*.k2d' -exec shred -u {{}} +", "", True),
    ("find -execdir shred from a parent", "find {t} -execdir shred {{}} \\;", "", True),
    ("find -exec unlink", "find {t}/reads -type f -exec unlink {{}} \\;", "", True),
    ("find -exec shred in scratch", "find {t}/scratch -exec shred -u {{}} +", "", False),
    ("find -exec ls in db", "find {t}/db -exec ls -l {{}} +", "", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", SUBSTITUTION_CASES, ids=[c[0] for c in SUBSTITUTION_CASES])
def test_substitutions_and_find_exec(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# A substitution standing as a whole word before the command can print
# nothing, so the words after it are the command; a folder it gives env -C, sudo -D or
# conda run --cwd is unknown, so the current one is kept. Text glued after its ) stays on its word.
# A redirection before case makes case a plain word. Each runs from a folder in the tree (cwd).
LEADING_SUBSTITUTION_CASES = [
    ("$( ) before rm", "$(true) rm -rf {t}/db/gtdb", "", True),
    ("$( ) after ;", "ls; $(:) rm -rf {t}/db/gtdb", "", True),
    ("backticks before rm", "`true` rm -rf {t}/db/gtdb", "", True),
    ("two $( ) in one word", "$(true)$(true) rm -rf {t}/db/gtdb", "", True),
    ("env $( ) snakemake", "env $(cat .env) snakemake --delete-all-output", "", True),
    ("env $( ) clean-up script", "env $(grep -v '^#' .env | xargs) ./workflow/scripts/clean_workdir.sh --run", "", True),
    ("sudo $( ) rm", "sudo $(true) rm -rf {t}/db/gtdb", "", True),
    ("nice $( ) rm", "nice $(true) rm -rf {t}/db/gtdb", "", True),
    ("assignment and $( )", "X=1 $(true) rm -rf {t}/db/gtdb", "", True),
    ("eval $( ) rm", "eval $(true) rm -rf {t}/db/gtdb", "", True),
    ("env -C $( )", "env -C $(pwd) rm -rf db/gtdb", "", True),
    ("sudo -D $( )", "sudo -D $(pwd) rm -rf db/gtdb", "", True),
    ("conda run --cwd $( )", "conda run --cwd $(pwd) -n x rm -rf db/gtdb", "", True),
    ("bash $( ) script", "bash $(true) clean_workdir.sh --run", "", True),
    ("sh -c after $( )", "sh -c $(true) 'rm -rf {t}/db/gtdb'", "", True),
    ("python $( ) -m snakemake", "python $(true) -m snakemake --delete-all-output", "", True),
    ("a value from $( ) is a value", "timeout $(echo 5) rm -rf {t}/db/gtdb", "", True),
    ("$( ) glued before rm", "$(true)rm -rf {t}/db/gtdb", "", True),
    ("backticks glued before rm", "`true`rm -rf {t}/db/gtdb", "", True),
    ("sudo $( ) glued before rm", "sudo $(true)rm -rf {t}/db/gtdb", "", True),
    ("env $( ) glued before snakemake", "env $(true)snakemake --delete-all-output", "", True),
    ("bash $( ) glued before a script", "bash $(true)clean_workdir.sh --run", "", True),
    ("python $( ) glued before launch.py", "python $(true)launch.py -- --delete-all-output", "", True),
    ("$( ) glued before --run", "clean_workdir.sh $(true)--run", "", True),
    ("$( ) glued before cd", "$(true)cd {t}/db; rm -rf gtdb", "scratch", True),
    ("$( ) before ls", "$(true) ls {t}/db", "", False),
    ("env -C $( ) ls", "env -C $(pwd) ls", "", False),
    ("$( )/* from scratch", "rm -rf $(pwd)/*", "scratch", False),
    ("backticks/* from scratch", "rm -rf `pwd`/*", "scratch", False),
    ("find $( )/ from scratch", "find $(pwd)/ -name '*.tmp' -delete", "scratch", False),
    ("text after $( ) inside db", "rm -rf {t}/db/$(date)x", "", True),
    ("a # after $( ) is no comment", "echo $(echo a)#b; rm -rf {t}/db/gtdb", "", True),
    ("> before case", "(>/dev/null case x in; rm -rf {t}/db/gtdb)", "", True),
    ("2> before case, then |", "(2>/dev/null case x in | rm -rf {t}/db/gtdb)", "", True),
    ("< before case, then a newline", "(</dev/null case x in\nrm -rf {t}/db/gtdb)", "", True),
    ("> before case in braces", "{{ >/dev/null case x in a | rm -rf {t}/db/gtdb; }}", "", True),
    ("> before case in $( )", "echo $(>/dev/null case x in; rm -rf {t}/db/gtdb)", "", True),
    ("a quoted case, unbalanced quote later", "(\"case\" x in; rm -rf {t}/db/gtdb)\necho \"", "", True),
    ("a dropped case keeps commands apart at |", "case x in a | rm -rf {t}/db/gtdb; ls", "", True),
]


@pytest.mark.parametrize("label,command,cwd,blocked", LEADING_SUBSTITUTION_CASES,
                         ids=[c[0] for c in LEADING_SUBSTITUTION_CASES])
def test_substitutions_before_a_command(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_long_crafted_commands_finish_in_time(tree):
    # A run of reserved words before in, or of ) |, once made the case-header and pipe checks
    # quadratic (19 s at 80 KB), and a hook killed at its timeout cannot block.
    forms = ["{ " * 20000 + " in" * 20000, "x" + " ) |" * 25000, "(" * 20000 + "x" + " ) |" * 20000]
    for command in forms:
        with in_few_seconds(command[:20]):
            run_guard(bash(command, tree))


# The values of truncate's and shred's options are no files. rsync's operands on another machine are
# no local paths, while the local side of a copy from or to one is still checked. rmdir, unlink,
# shred and truncate inside a root are blocked. Each runs from a folder in the tree (cwd).
OPTION_AND_REMOTE_CASES = [
    ("truncate -s 0 from db", "truncate -s 0 {t}/scratch/x.log", "db", False),
    ("truncate -r from db", "truncate -r version.txt {t}/scratch/x.log", "db", False),
    ("shred -n 3 from db", "shred -n 3 -u {t}/scratch/x", "db", False),
    ("shred --iterations and --random-source from db",
     "shred --iterations 3 --random-source /dev/urandom {t}/scratch/x", "db", False),
    ("rsync to user@host:/path from an output", "rsync -av 04.annotation/ user@host:/backup/", "out_done", False),
    ("rsync to host:path from db", "rsync -a {t}/scratch/x host:backup", "db", False),
    ("rsync to host::module from db", "rsync -a {t}/scratch/ host::module/x", "db", False),
    ("rsync --delete to rsync:// from db", "rsync -a --delete {t}/scratch/ rsync://host/module/", "db", False),
    ("rsync --remove-source-files from a host, in db",
     "rsync -a --remove-source-files host:/x/ {t}/scratch/", "db", False),
    ("rsync --remove-source-files to a host", "rsync -a --remove-source-files {t}/reads/ user@host:/x/", "", True),
    ("rsync from a host into db", "rsync -a host:/data/x {t}/db/", "", True),
    ("rsync --max-delete after the paths", "rsync -a --delete {t}/scratch/ {t}/db/ --max-delete 100", "", True),
    ("rsync --info after the paths", "rsync -a {t}/scratch/ {t}/db/ --info progress2", "", True),
    ("rsync -M and -B after the paths", "rsync -a {t}/scratch/ {t}/db/ -M --fake-super -B 4096", "", True),
    ("rsync -avn", "rsync -avn {t}/scratch/ {t}/out_done/", "", False),
    ("rsync -n --delete", "rsync -a -n -i --delete {t}/scratch/ {t}/out_done/", "", False),
    ("rsync --dry-run --remove-source-files",
     "rsync -a --remove-source-files {t}/reads/ {t}/scratch/ --dry-run", "", False),
    ("rsync without -n", "rsync -av {t}/scratch/ {t}/out_done/", "", True),
    ("the -n of a remote shell", "rsync -a -e 'ssh -n' {t}/scratch/ {t}/db/", "", True),
    ("the -n of --remote-option", "rsync -a -M -n {t}/scratch/ {t}/db/", "", True),
    ("a colon after a slash is local", "rsync -a scratch/x db/a:b", "", True),
    ("rmdir in db", "rmdir {t}/db/gtdb", "", True),
    ("unlink in reads", "unlink {t}/reads/s1.fastq.gz", "", True),
    ("shred -n 3 -u in db", "shred -n 3 -u {t}/db/x", "", True),
    ("truncate -s 0 in reads", "truncate -s 0 {t}/reads/x", "", True),
]


@pytest.mark.parametrize("label,command,cwd,blocked", OPTION_AND_REMOTE_CASES,
                         ids=[c[0] for c in OPTION_AND_REMOTE_CASES])
def test_option_values_and_remote_operands(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_remote_source_cannot_be_inspected(copy_tree):
    # A source on another machine is named as written, never joined to the working folder.
    code, _, err = run_guard(bash(f"rsync -a server:/data/db/ {copy_tree}/srv/db/", copy_tree / "scratch"))
    assert code == 2 and err.startswith("server:/data/db/ is on another machine, so the guard cannot tell"), err


@pytest.fixture
def glob_tree(tree):
    """The tree plus scratch/a.txt and scratch/sub, a staging folder <t>/stage that holds db and x.txt,
    and <t>/nested/sub/db."""
    (tree / "scratch/a.txt").write_text("x\n")
    (tree / "scratch/sub").mkdir()
    (tree / "stage/db").mkdir(parents=True)
    (tree / "stage/x.txt").write_text("x\n")
    (tree / "nested/sub/db").mkdir(parents=True)
    return tree


# A pattern among a copy's sources is read as the names it matches, so it lands on a
# protected place only when one of them does. It stays a pattern when it matches nothing, or when
# a command other than cd, pushd or popd runs before the copy in the call: either may create a
# match before the copy runs. place is the protected place the reason must name, or None when
# the command must pass silently. Each runs from a folder in the tree (cwd).
GLOB_SOURCE_CASES = [
    ("cd, then mv * ..", "cd {t}/scratch && mv * ..", "", None),
    ("pushd >/dev/null, then mv * ..", "pushd {t}/scratch >/dev/null && mv * ..", "", None),
    ("a match an earlier command creates", "mkdir -p {t}/scratch/db/gtdb && cp -r {t}/scratch/* {t}/", "", "db"),
    ("a match created inside sh -c", "sh -c 'mkdir -p {t}/scratch/db && cp -r {t}/scratch/* {t}/'", "", "db"),
    ("a match created before sh -c", "mkdir -p {t}/scratch/db && sh -c 'cp -r {t}/scratch/* {t}/'", "", "db"),
    ("a match created in a substitution", "cp -r $(mkdir -p {t}/scratch/db) {t}/scratch/* {t}/", "", "db"),
    ("mv * .. from scratch", "mv * ..", "scratch", None),
    ("cp -r scratch/* into the tree", "cp -r {t}/scratch/* {t}/", "", None),
    ("rsync scratch/* into the tree", "rsync -a {t}/scratch/* {t}/", "", None),
    ("mv *.txt .. from stage", "mv *.txt ..", "stage", None),
    ("mv * .. from stage", "mv * ..", "stage", "db"),
    ("cp -r stage/* into the tree", "cp -r {t}/stage/* {t}/", "", "db"),
    ("cp -rt the tree stage/d?", "cp -rt {t} {t}/stage/d?", "", "db"),
    ("rsync the contents of stage/*/ into the tree", "rsync -a {t}/stage/*/ {t}/", "", None),
    ("rsync the contents of s*/ into the tree", "rsync -a s*/ .", "", "db"),
    ("a pattern that matches nothing yet", "mkdir -p {t}/new/db && mv {t}/new/* {t}/", "", "db"),
]


@pytest.mark.parametrize("label,command,cwd,place", GLOB_SOURCE_CASES, ids=[c[0] for c in GLOB_SOURCE_CASES])
def test_pattern_sources_are_read_as_their_names(glob_tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{glob_tree}/{place}," in err, err


def test_pattern_source_names_the_match_that_holds_the_path(copy_tree):
    code, _, err = run_guard(bash(f"cp -r {copy_tree}/dl/* {copy_tree}/srv/", copy_tree))
    assert code == 2 and err.startswith(f"{copy_tree}/dl/db holds kraken2, so copying or moving it"), err


def test_brace_fallbacks_see_absolute_alternatives(tree, monkeypatch):
    # A word whose expansion is cut short (more than BRACE_LIMIT words, longer than
    # BRACE_WORD_LIMIT, or met after the command has made BRACE_WORK_LIMIT words) is
    # checked as a glob over the part before its first brace group, which a ${ does not start, and,
    # for a word that starts with a group, over the start its absolute alternatives share.
    monkeypatch.setenv("HOME", str(tree))
    many = ",".join(f"a{k}" for k in range(300))
    spent = " ".join(["x/{a,b}" * 8] * 20)  # 20 words of 256: the budget runs out in the 20th
    blocked = ["{" + f"{tree}/db," + many + "}",           # too many alternatives
               "{" + f"{tree}/db," + "x" * 1100 + "}",     # too long
               spent + " {" + f"{tree}/db/gtdb,x" + "}",   # after the budget
               "{~/db," + many + "}",                      # a ~ alternative
               "${HOME}/db/" + "y" * 1100 + "{a,b}"]       # too long, and not cut at ${
    for words in blocked:
        code, _, err = run_guard(bash(f"rm -rf {words}", tree / "scratch"))
        assert code == 2 and f"{tree}/db," in err, (words[:40], err)
    for words in ("{b," + many + "}", "{a,b}" + "y" * 1100, spent + " {a,b}"):  # all in scratch
        assert run_guard(bash(f"rm -rf {words}", tree / "scratch")) == (0, "", ""), words[:40]


# A folder that a substitution gives cd or pushd is unknown, so the current folder
# is kept, as for env -C; quoted or not, and also with text glued to it. Each runs from a folder in
# the tree (cwd).
CD_SUBSTITUTION_CASES = [
    ("cd $( ), then a relative rm", "cd $(git rev-parse --show-toplevel) && rm -rf db/gtdb", "", True),
    ("cd \"$( )\", then a relative rm", "cd \"$(git rev-parse --show-toplevel)\" && rm -rf db/gtdb", "", True),
    ("cd backticks, then a relative rm", "cd `pwd`; rm -rf db/gtdb", "", True),
    ("pushd $( ), then a relative rm", "pushd $(pwd) && rm -rf db/gtdb", "", True),
    ("cd $( )/sub keeps the folder too", "cd $(pwd)/sub && rm -rf db/gtdb", "", True),
    ("pushd $( )/sub, then popd", "pushd $(pwd)/sub && popd && rm -rf db/gtdb", "", True),
    ("env -C \"$( )\", then a relative rm", "env -C \"$(pwd)\" rm -rf db/gtdb", "", True),
    ("cd $( ) from scratch", "cd $(pwd) && rm -rf x", "scratch", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", CD_SUBSTITUTION_CASES,
                         ids=[c[0] for c in CD_SUBSTITUTION_CASES])
def test_cd_to_a_substitution_keeps_the_folder(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_source_of_a_cleanup_script_with_run_is_blocked(tree):
    # source and . run the script in the current shell.
    expected = ("Running clean_workdir.sh with --run deletes downloaded databases and working files. "
                "Show the user the command instead; they run it themselves.\n")
    for command in ("source workflow/scripts/clean_workdir.sh --run", ". ./clean_workdir.sh --run"):
        code, _, err = run_guard(bash(command, tree), "--cleanup-script", "clean_workdir.sh")
        assert (code, err) == (2, expected), command
    assert run_guard(bash("source clean_workdir.sh", tree), "--cleanup-script", "clean_workdir.sh") == (0, "", "")


def test_edit_inside_a_finished_output_is_blocked(tree):
    # out_done's run record has an exit 0 line.
    path = tree / "out_done/04.annotation/genes.tsv"
    code, _, err = run_guard({"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(path)}})
    expected = f"{path} is inside {tree}/out_done, which BioFlux treats as read-only. Write a new file elsewhere.\n"
    assert (code, err) == (2, expected)


# A pattern is read as names only while the guard's folder is bash's folder and nothing
# else can have created a match: not after a cd it cannot follow (a substitution, -, pushd -n, a cd in a
# pipeline, in the background, after ||, in a case body, into a missing folder, or through sudo), not in
# a loop or a function, not after ( ), and not after <>, exec N<> or >&FILE. It is read as a superset
# of what bash's glob options can match: any case, dot files too, and ** stays a pattern. place is the
# protected place the reason must name. Each runs from a folder in the tree (cwd).
FRESH_CASES = [
    ("cd \"$( )\", then cp *", "cd \"$(echo {t}/stage)\" && cp -r * {t}/", "scratch", "db"),
    ("cd quoted backticks, then rsync *", "cd \"`echo {t}/stage`\" && rsync -a * {t}/", "scratch", "db"),
    ("cd $(<file), then cp *", "cd $(<{t}/pathfile) && cp -r * {t}/", "scratch", "db"),
    ("cd $(), then cp *", "cd $() && cp -r * {t}/", "scratch", "db"),
    ("cd -, then cp *", "cd {t}/stage; cd {t}/scratch; cd - >/dev/null && cp -r * {t}/", "scratch", "db"),
    ("pushd -n and popd, then cp *", "pushd -n {t}/stage >/dev/null; popd >/dev/null && cp -r * {t}/", "scratch", "db"),
    ("cd in a pipeline, then cp *", "cd {t}/scratch | cp -r * {t}/", "stage", "db"),
    ("cd in the background, then cp *", "cd {t}/scratch & cp -r * {t}/", "stage", "db"),
    ("a cd after ||, then cp *", "cd {t}/stage 2>/dev/null || cd {t}/scratch; cp -r * {t}/", "", "db"),
    ("a cd in a case body, then cp *", "case x in x) cd {t}/stage;; y) cd {t}/scratch;; esac; cp -r * {t}/", "scratch",
     "db"),
    ("a cd into a missing folder, then cp *", "cd {t}/missing && cd {t}/scratch; cp -r * {t}/", "stage", "db"),
    ("sudo cd, then cp *", "sudo cd {t}/scratch; cp -r * {t}/", "stage", "db"),
    ("a copy in a while condition",
     "while cp -r {t}/scratch/* {t}/ && [ ! -e {t}/scratch/db ]; do mkdir -p {t}/scratch/db/gtdb; done", "", "db"),
    ("a copy in an until condition",
     "until cp -r {t}/scratch/* {t}/ && [ -e {t}/scratch/db ]; do mkdir -p {t}/scratch/db/gtdb; done", "", "db"),
    ("a copy in a for loop", "for i in 1 2; do cp -r {t}/scratch/* {t}/; mkdir -p {t}/scratch/db; done", "", "db"),
    ("a copy in a function", "f() {{ cp -r {t}/scratch/* {t}/; }}; f; mkdir -p {t}/scratch/db; f", "", "db"),
    ("a loop inside sh -c", "sh -c 'while cp -r {t}/scratch/* {t}/; do mkdir -p {t}/scratch/db; done'", "", "db"),
    ("<> creates a match", "<>{t}/scratch/db; rsync -a --force {t}/scratch/* {t}/", "", "db"),
    ("exec 3<> creates a match", "exec 3<>{t}/scratch/db; rsync -a --force {t}/scratch/* {t}/", "", "db"),
    (">&FILE creates a match", ">&{t}/scratch/db; rsync -a --force {t}/scratch/* {t}/", "", "db"),
    ("** stays a pattern", "cp -r {t}/nested/** {t}/", "", "db"),
    ("a pattern matches any case", "cp -r {t}/stage/D* {t}/", "", "db"),
    ("control: a literal cd, then cp *", "cd {t}/scratch >/dev/null && cp -r * {t}/", "stage", None),
    ("control: the same in the background", "cd {t}/scratch >/dev/null && cp -r * {t}/ &", "stage", None),
    # only a plain chain of cds reads names, so ( ) ends it
    ("a cd in ( ), then cp *", "(cd {t}/stage) && cp -r * {t}/", "scratch", "db"),
]


@pytest.mark.parametrize("label,command,cwd,place", FRESH_CASES, ids=[c[0] for c in FRESH_CASES])
def test_pattern_reading_needs_a_known_folder(glob_tree, label, command, cwd, place):
    (glob_tree / "pathfile").write_text(f"{glob_tree}/stage\n")
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{glob_tree}/{place}," in err, err


def test_pattern_reading_includes_dot_files(glob_tree):
    # dotglob: * may match dots/.results, which then lands on <t>/.results, a run output folder.
    record = glob_tree / ".results/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 0 2026-11-16 10:00:00\n")
    (glob_tree / "dots/.results").mkdir(parents=True)
    (glob_tree / "dots/a.txt").write_text("x\n")
    code, _, err = run_guard(bash(f"cp -r {glob_tree}/dots/* {glob_tree}/", glob_tree))
    assert code == 2 and f"{glob_tree}/.results," in err, err


# bash runs a cd in a pipeline, in the background or in a piped { } group in a subshell,
# so the folder stays; and <>, N<> and >&FILE write their file. Each runs from the tree.
SUBSHELL_AND_REDIRECT_CASES = [
    ("cd in a pipeline is not followed", "cd {t}/scratch | rm -rf db", True),
    ("cd in the background is not followed", "cd {t}/scratch & rm -rf db", True),
    ("the last cd of a pipeline is not followed", "true | cd {t}/scratch; rm -rf db", True),
    ("a piped { } group keeps the folder", "{{ cd {t}/scratch; }} | cat; rm -rf db", True),
    ("a { } group in the background keeps the folder", "{{ cd {t}/scratch; }} & rm -rf db", True),
    ("a && list in the background keeps the folder", "cd {t}/scratch && sleep 0 & rm -rf db", True),
    ("a || list in the background keeps it", "cd {t}/scratch || exit & rm -rf db", True),
    ("a && list with a pipeline in the background keeps it", "cd {t}/scratch && ls | cat & rm -rf db", True),
    ("a && list on two lines in the background keeps it",
     "cd {t}/scratch &&\n  sleep 0 > log.txt 2>&1 &\nrm -rf db", True),
    ("a && list with a { } in the background keeps it", "cd {t}/scratch && {{ sleep 0; }} & rm -rf db", True),
    ("a && list after a { } in the background keeps it", "{{ cd {t}/scratch; }} && sleep 0 & rm -rf db", True),
    ("a && list with a $( ) in the background keeps it", "cd {t}/scratch && echo $(true; date) & rm -rf db", True),
    ("a && list in the background in a loop keeps it",
     "for s in a; do cd {t}/scratch && sleep 0 & done; rm -rf db", True),
    ("a && list in the background in a case keeps it", "case x in x) cd {t}/scratch && ls & ;; esac; rm -rf db", True),
    ("control: a cd before the list in the background", "cd {t}/scratch; true && sleep 0 & rm -rf db", False),
    ("control: a cd before a ( ) in the background", "cd {t}/scratch; (cd {t} && ls) & rm -rf db", False),
    ("control: inside the list in the background", "cd {t}/scratch && rm -rf db &", False),
    ("control: after a loop with a list in the background",
     "cd {t}/scratch; for s in a; do true && sleep 0 & done; rm -rf db", False),
    ("control: a { } group runs in the shell", "{{ cd {t}/scratch; }}; rm -rf db", False),
    ("control: cd, then rm", "cd {t}/scratch && rm -rf db", False),
    (">&FILE writes", "echo x >&{t}/db/f", True),
    ("<> writes", "echo x <>{t}/db/f", True),
    ("exec N<> writes", "exec 3<>{t}/db/f", True),
    ("redirections alone write", "<>{t}/db/f", True),
    ("control: >&2 and >&- copy or close", "echo x >&2; ls {t}/db >&-", False),
    ("control: 2>&1 into a pipe", "ls {t}/db 2>&1 | head", False),
]


@pytest.mark.parametrize("label,command,blocked", SUBSHELL_AND_REDIRECT_CASES,
                         ids=[c[0] for c in SUBSHELL_AND_REDIRECT_CASES])
def test_subshell_cd_and_write_redirections(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_pattern_names_on_a_symlink_into_a_root(copy_tree):
    # A name's landing that is a symlink is checked through it, as a literal source's is.
    (copy_tree / "dest").mkdir()
    (copy_tree / "dest/x").symlink_to(copy_tree / "srv/db")
    (copy_tree / "src/x/kraken2").mkdir(parents=True)
    code, _, err = run_guard(bash(f"cp -r {copy_tree}/src/* {copy_tree}/dest/", copy_tree))
    assert code == 2 and f"{copy_tree}/srv/db/kraken2," in err, err


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root reads any folder")
def test_pattern_name_that_cannot_be_read(copy_tree):
    locked = copy_tree / "dl/db"
    locked.chmod(0)
    try:
        code, _, err = run_guard(bash(f"cp -r {copy_tree}/dl/* {copy_tree}/srv/", copy_tree))
    finally:
        locked.chmod(0o755)
    assert code == 2 and f"{locked} cannot be read" in err, err


def test_repeated_targets_finish_in_time(tree):
    # <> and >&FILE are writes, and a target that separate commands repeat is checked once a call
    # (at these sizes, >f; >f; ... and rm -f x; rm -f x; ... once took about 10 s).
    for command in ("<>f; " * 25000, "echo x >&f; " * 14000, ">f; " * 56000, "rm -f x; " * 50000):
        with in_few_seconds(command[:12]):
            assert run_guard(bash(command, tree / "scratch"))[0] == 0


def test_pattern_reading_is_bounded_per_call(tmp_path, monkeypatch):
    # A call lists each folder once, keeps each name once, and compares at most
    # NAMES_LIMIT names; the patterns past that stay patterns.
    src, dest = tmp_path / "src", tmp_path / "dest"
    src.mkdir()
    dest.mkdir()
    for k in range(guard.GLOB_LIMIT):
        (src / f"n{k:04d}").write_text("")
    listed = []
    scandir = guard.os.scandir
    monkeypatch.setattr(guard.os, "scandir", lambda path: listed.append(path) or scandir(path))
    patterns = [f"[!q{k}]*" for k in range(40)]  # each matches all GLOB_LIMIT names
    budget = [guard.BRACE_WORK_LIMIT, guard.NAMES_LIMIT, {}]
    _, landings, groups = guard._targets("cp", ["-r", *patterns, f"{dest}/"], str(src), budget)
    read = guard.NAMES_LIMIT // guard.GLOB_LIMIT
    assert len(listed) == 1 and [len(names) for names in groups.values()] == [guard.GLOB_LIMIT]
    assert [source for source, _, _ in landings] == patterns[read:]
    # A new folder is listed only while GLOB_LIMIT names may still be compared.
    for k in range(300):
        (tmp_path / f"f{k:03d}").mkdir()
        for j in range(8):
            (tmp_path / f"f{k:03d}" / f"n{j}").write_text("")
    listed.clear()
    budget = [guard.BRACE_WORK_LIMIT, guard.NAMES_LIMIT, {}]
    guard._targets("cp", ["-r", *(f"f{k:03d}/*" for k in range(300)), f"{dest}/"], str(tmp_path), budget)
    assert len(listed) == (guard.NAMES_LIMIT - guard.GLOB_LIMIT) // 8 + 1


# The kernel resolves .. after a symlink physically, so a pattern's folder part
# is listed, and its names inspected, as the kernel resolves it (w/plink/.. is stage, not w). Each
# runs from a folder in the tree (cwd).
SYMLINK_DOTDOT_CASES = [
    ("cd into the symlink, then cp ../*", "cd {t}/w/plink && cp -r ../* {t}/", "scratch"),
    ("cp symlink/../*", "cp -r {t}/w/plink/../* {t}/", ""),
    ("the working folder is the symlink", "cp -r ../* {t}/", "w/plink"),
]


@pytest.mark.parametrize("label,command,cwd", SYMLINK_DOTDOT_CASES, ids=[c[0] for c in SYMLINK_DOTDOT_CASES])
def test_pattern_folder_with_a_symlink_before_dotdot(glob_tree, label, command, cwd):
    (glob_tree / "stage/inner").mkdir()
    (glob_tree / "w").mkdir()
    (glob_tree / "w/keep.txt").write_text("x\n")
    (glob_tree / "w/plink").symlink_to(glob_tree / "stage/inner")
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


def test_pattern_names_hold_through_a_symlink_before_dotdot(tree):
    # stage2/sub holds db/x.txt, so copying w2/plink2/../* (stage2) into dest overwrites dest/sub/db.
    for path in ("dest/sub/db", "stage2/inner", "stage2/sub/db", "w2"):
        (tree / path).mkdir(parents=True)
    (tree / "stage2/sub/db/x.txt").write_text("x\n")
    (tree / "w2/plink2").symlink_to(tree / "stage2/inner")
    machine = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    machine.write_text(json.dumps({"protected_roots": [str(tree / "dest/sub/db")]}))
    for command in (f"cp -r {tree}/w2/plink2/../* {tree}/dest/", f"cd {tree}/w2/plink2 && cp -r ../* {tree}/dest/"):
        code, _, err = run_guard(bash(command, tree))
        assert code == 2 and f"{tree}/dest/sub/db," in err, (command, err)


# bash runs a compound command ({ }, if, while, until, for, select, case) that is
# piped, on either side of the |, or run after &, as a whole in one subshell: a cd inside holds for the
# rest of the compound, and the folder comes back after it. A cd there still ends pattern reading
# (lastpipe may run the last one in the shell). Each runs from a folder in the tree (cwd).
PIPED_COMPOUND_CASES = [
    ("{ } after |", "true | {{ cd {t}; rm -rf db; }}", "scratch", True),
    ("{ } after |, &&", "true | {{ cd {t} && rm -rf db; }}", "scratch", True),
    ("if after |", "true | if cd {t}; then rm -rf db; fi", "scratch", True),
    ("case after |", "true | case x in x) cd {t}; rm -rf db;; esac", "scratch", True),
    ("while after |", "true | while cd {t}; do rm -rf db; break; done", "scratch", True),
    ("pushd in { } after |", "true | {{ pushd {t} >/dev/null; rm -rf db; }}", "scratch", True),
    ("eval cd in { } after |", "true | {{ eval cd {t}; rm -rf db; }}", "scratch", True),
    ("{ } after |&", "true |& {{ cd {t}; rm -rf db; }}", "scratch", True),
    ("a write in { } after |", "echo x | {{ cd {t}; cat > db/gtdb/orig.txt; }}", "scratch", True),
    ("read names into rm", "printf 'gtdb\\n' | {{ cd {t}/db && while read f; do rm -rf \"$f\"; done; }}", "scratch",
     True),
    ("the folder comes back after a piped { }", "true | {{ echo; cd {t}/scratch; }}; rm -rf db", "", True),
    ("the folder comes back after a piped if", "if true; then cd {t}/scratch; fi | cat; rm -rf db", "", True),
    ("a cd in a piped { } ends pattern reading", "true | {{ cd {t}/stage; }}; cp -r * {t}/", "scratch", True),
    ("control: if runs in the shell", "if cd {t}/scratch; then rm -rf db; fi", "", False),
    ("control: ( ) after |", "true | ( cd {t}/scratch; rm -rf db )", "", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", PIPED_COMPOUND_CASES, ids=[c[0] for c in PIPED_COMPOUND_CASES])
def test_compound_commands_in_a_pipeline(glob_tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_symlinked_landings_finish_in_time(tree):
    # Names whose landings are symlinks into one big folder were once each searched
    # twice below it (about 10 s for these 160 names, 2,100 subfolders); the call now shares
    # SEARCH_BUDGET folders.
    for k in range(2100):
        (tree / f"big/d{k:04d}").mkdir(parents=True)
    (tree / "src").mkdir()
    (tree / "dest").mkdir()
    for k in range(160):
        (tree / f"src/n{k:03d}").write_text("")
        (tree / f"dest/n{k:03d}").symlink_to(tree / "big")
    with in_few_seconds():
        assert run_guard(bash(f"cp -r {tree}/src/* {tree}/./src/* {tree}/dest/", tree))[0] == 0


def test_pattern_names_on_a_symlink_into_a_run_output(tree):
    # dest/x leads to a folder that holds the run output run1; the source's x holds run1 too.
    record = tree / "results/run1/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\nexit 0 2026-11-16 10:00:00\n")
    (tree / "dest").mkdir()
    (tree / "dest/x").symlink_to(tree / "results")
    (tree / "src/x/run1").mkdir(parents=True)
    code, _, err = run_guard(bash(f"cp -r {tree}/src/* {tree}/dest/", tree))
    assert code == 2 and err.startswith(f"{tree}/src/x holds run1, so copying or moving it to {tree}/dest/x"), err


# A guard that pairs a closer with the wrong opener (after time, time -p, function NAME or a redirection)
# drops a cd that bash runs in the shell. So this one follows every cd in text order, and keeps the
# folder from before a cd that bash may run in a subshell, or may not run at all, as a second possible
# folder: relative targets are checked in every possible folder. Each runs from a folder in the tree (cwd).
TRACKER_CASES = [
    ("time { } piped in an if", "if cd {t}/db; then time {{ ls; }} 2>&1 | tee -a {t}/scratch/log.txt; rm -rf gtdb; fi",
     "scratch"),
    ("time { } piped in a for loop", "for s in a; do cd {t}; time {{ echo $s; }} 2>&1 | tee -a log.txt; done; rm -rf db",
     "scratch"),
    ("time { } | in an if", "if cd {t}; then time {{ :; }} | cat; rm -rf db; fi", "scratch"),
    ("time { } | in a case body", "case x in x) cd {t}; time {{ :; }} | cat; rm -rf db;; esac", "scratch"),
    ("time { } | in a while-read loop", "while read d; do cd {t}; time {{ :; }} | cat; done <<< x; rm -rf db",
     "scratch"),
    ("time if | in { }", "{{ cd {t}; time if :; then :; fi | cat; rm -rf db; }}", "scratch"),
    ("time { } & in a while loop", "while cd {t}; do time {{ :; }} & rm -rf db; break; done; wait", "scratch"),
    ("time { } >log & in a for loop", "for s in a; do cd {t}; time {{ :; }} >log.txt 2>&1 & done; wait; rm -rf db",
     "scratch"),
    ("( time { } | cat ) in { }", "{{ cd {t}; ( time {{ :; }} | cat ); rm -rf db; }}", "scratch"),
    (">x fi | cat in an if", "if cd {t}; then :; >x fi | cat; rm -rf db; fi", "scratch"),
    (">x done | cat in a while loop", "while cd {t}; do :; >x done | cat; rm -rf db; break; done", "scratch"),
    ("function f { } | in an if", "if cd {t}; then function f {{ :; }} | cat; rm -rf db; fi", "scratch"),
    ("time { } | in { }", "{{ cd {t}; time {{ :; }} | cat; rm -rf db; }}", "scratch"),
    ("time -p { } | in { }", "{{ cd {t}; time -p {{ :; }} 2>/dev/null | cat; rm -rf db; }}", "scratch"),
    (">x } | cat in { }", "{{ cd {t}; >x }} | cat; rm -rf db; }}", "scratch"),
    ("2>/dev/null } & in { }", "{{ cd {t}; 2>/dev/null }} & rm -rf db; }}", "scratch"),
    ("function f { } | in { }", "{{ cd {t}; function f {{ :; }} | cat; rm -rf db; }}", "scratch"),
    (">x { takes no closer", "true | {{ cd {t}/scratch; >x {{ ; }} ; rm -rf db", ""),
    # lastpipe: the last command of a pipeline may run in the shell, so both folders are checked
    ("a delete after | cd (lastpipe)", "true | cd {t}/db; rm -rf gtdb", "scratch"),
    ("a delete after a piped { } (lastpipe)", "true | {{ cd {t}/db; }}; rm -rf gtdb", "scratch"),
    # pattern reading only in a plain chain of cds (real bash stays in stage, where * holds db)
    ("time { cd } | cat, then cp *", "time {{ cd {t}/scratch; }} | cat; cp -r * {t}/", "stage"),
    # a cd that bash may not run keeps the folder from before it too
    ("a cd after || may not run", "cd {t} || cd {t}/scratch; rm -rf db", "scratch"),
    # a newline after &&, || or | does not end the list
    ("a cd on the line after &&", "[ -d missing ] &&\n  cd {t}/scratch\nrm -rf db", ""),
    ("a cd after &&, a comment and an empty line", "[ -d missing ] && # new run\n\ncd {t}/scratch\nrm -rf db", ""),
    ("a cd on the line after ||", "true ||\ncd {t}/scratch\nrm -rf db", ""),
    ("a cd on the line after |", "true |\ncd {t}/scratch\nrm -rf db", ""),
    ("a {{ }} on the line after &&", "false &&\n{{ cd {t}/scratch; }}\nrm -rf db", ""),
    ("sudo cd runs no cd", "sudo cd {t}/scratch; rm -rf db", ""),
    ("a cd in a function that is not called", "f() {{ cd {t}/scratch; }}; rm -rf db", ""),
    ("a cd in a one-line function body", "function f {{ cd {t}; }}; f; rm -rf db", "scratch"),
    ("cd DIR extra fails", "cd {t}/scratch extra; cp -r * {t}/", "stage"),
    ("popd on an empty stack fails", "popd && cd {t}/scratch; cp -r * {t}/", "stage"),
    ("a failed redirection skips the cd", "<{t}/missing && cd {t}/scratch; cp -r * {t}/", "stage"),
    ("time -f runs no cd", "time -f %e cd {t}/scratch; cp -r * {t}/", "stage"),
    ("command -v runs no cd", "command -v cd {t}/scratch; cp -r * {t}/", "stage"),
]


@pytest.mark.parametrize("label,command,cwd", TRACKER_CASES, ids=[c[0] for c in TRACKER_CASES])
def test_every_folder_bash_may_be_in_is_checked(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db" in err, err


# Controls: a cd that surely runs in the shell still replaces the folder (an if condition, a { } in
# the shell, a cd before && in a plain chain), so these pass.
SURE_CD_CASES = [
    ("an if condition runs", "if cd {t}/scratch; then rm -rf db; fi", ""),
    ("a { } runs in the shell", "{{ cd {t}/scratch; }}; rm -rf db", ""),
    ("cd && cd", "cd {t} && cd {t}/scratch && rm -rf db", ""),
    ("cd && cd on lines of their own", "cd {t} &&\ncd {t}/scratch &&\nrm -rf db", ""),
    ("a plain chain reads names", "cd {t}/scratch >/dev/null && cp -r * {t}/", "stage"),
]


@pytest.mark.parametrize("label,command,cwd", SURE_CD_CASES, ids=[c[0] for c in SURE_CD_CASES])
def test_a_sure_cd_replaces_the_folder(glob_tree, label, command, cwd):
    assert run_guard(bash(command.format(t=glob_tree), glob_tree / cwd)) == (0, "", "")


# A cd, pushd or popd that bash refuses or skips must not be taken as sure, or a copy's pattern is read
# from a folder that bash never enters. A cd is sure only when bash runs the builtin (no function of
# that name is defined in the call), with no option it refuses and no redirection that can fail (only
# /dev/null and the descriptors 0, 1 and 2 are safe), into a folder the user can enter. Each runs from
# a folder in the tree (cwd) and must name <t>/db.
UNSURE_CD_CASES = [
    ("cd <missing", "cd {t}/scratch <{t}/missing; cp -r * {t}/", "stage"),
    ("cd 0<missing", "cd {t}/scratch 0<{t}/missing; cp -r * {t}/", "stage"),
    ("cd 3<missing", "cd {t}/scratch 3<{t}/missing && cp -r * {t}/", "stage"),
    ("cd >&7", "cd {t}/scratch >&7; cp -r * {t}/", "stage"),
    ("cd <&7", "cd {t}/scratch <&7; cp -r * {t}/", "stage"),
    ("cd 2>&7", "cd {t}/scratch 2>&7; cp -r * {t}/", "stage"),
    ("cd 2>/dev/null <missing", "cd {t}/scratch 2>/dev/null <{t}/missing; cp -r * {t}/", "stage"),
    ("cd <missing || cp", "cd {t}/scratch <{t}/missing || cp -r * {t}/", "stage"),
    ("cd <missing, then rsync *", "cd {t}/scratch <{t}/missing; rsync -a * {t}/", "stage"),
    ("pushd <missing", "pushd {t}/scratch <{t}/missing; cp -r * {t}/", "stage"),
    ("cd -x", "cd -x {t}/scratch; cp -r * {t}/", "stage"),
    ("cd -@", "cd -@ {t}/scratch; cp -r * {t}/", "stage"),
    ("cd DIR -L", "cd {t}/scratch -L; cp -r * {t}/", "stage"),
    ("pushd -x", "pushd -x {t}/scratch; cp -r * {t}/", "stage"),
    ("popd -x", "pushd {t}/stage >/dev/null; popd -x; cp -r * {t}/", "scratch"),
    ("cd '' fails before &&", "cd '' && cd {t}/scratch; cp -r * {t}/", "stage"),
    ("cd <missing, then rm", "cd {t}/scratch <{t}/missing; rm -rf db", ""),
    ("cd() defines a function", "cd() {{ :; }}; rm -rf db", ""),
    ("a cd after cd() runs the function", "cd() {{ :; }}; cd {t}/scratch; rm -rf db", ""),
    ("a cd after function cd", "function cd {{ :; }}; cd {t}/scratch && cp -r * {t}/", "stage"),
    ("a cd after function cd, then rm", "function cd {{ :; }}; cd {t}/scratch; rm -rf db", ""),
    ("a pushd after pushd()", "pushd() {{ :; }}; pushd {t}/scratch; rm -rf db", ""),
    ("a cd after cd() in eval", "eval 'cd() {{ :; }}'; cd {t}/scratch; rm -rf db", ""),
]


@pytest.mark.parametrize("label,command,cwd", UNSURE_CD_CASES, ids=[c[0] for c in UNSURE_CD_CASES])
def test_a_cd_that_bash_may_refuse_or_skip_is_not_sure(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db" in err, err


# Controls: these cds are sure, so the copy's pattern is read as the names in scratch and passes.
PLAIN_CD_CASES = [
    ("cd >/dev/null 2>&1", "cd {t}/scratch >/dev/null 2>&1 && cp -r * {t}/"),
    ("cd --", "cd -- {t}/scratch; cp -r * {t}/"),
    ("cd -L", "cd -L {t}/scratch && cp -r * {t}/"),
    ("cd -P into a folder that is no symlink", "cd -P {t}/scratch && cp -r * {t}/"),
    ("pushd --", "pushd -- {t}/scratch >/dev/null; cp -r * {t}/"),
]


@pytest.mark.parametrize("label,command", PLAIN_CD_CASES, ids=[c[0] for c in PLAIN_CD_CASES])
def test_a_plain_cd_with_safe_options_and_redirections_is_sure(glob_tree, label, command):
    assert run_guard(bash(command.format(t=glob_tree), glob_tree / "stage")) == (0, "", "")


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root enters any folder")
def test_a_cd_into_a_folder_without_search_permission_is_not_sure(glob_tree):
    locked = glob_tree / "locked"
    locked.mkdir(mode=0o600)
    try:
        code, _, err = run_guard(bash(f"cd {locked}; cp -r * {glob_tree}/", glob_tree / "stage"))
    finally:
        locked.chmod(0o755)
    assert code == 2 and f"{glob_tree}/db" in err, err


def test_cd_physical_through_a_symlink_checks_both_folders(glob_tree):
    # cd -P link/.. goes up from the link's target (stage), where * holds db; without -P bash goes
    # back to scratch. The guard checks both, and reads no names.
    (glob_tree / "scratch/sub/link").symlink_to(glob_tree / "stage/db")
    code, _, err = run_guard(bash(f"cd -P {glob_tree}/scratch/sub/link/..; cp -r * {glob_tree}/", glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db" in err, err
    (glob_tree / "scratch/sub/up").symlink_to(glob_tree / "db")
    code, _, err = run_guard(bash(f"cd -P {glob_tree}/scratch/sub/up/..; rm -rf db", glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db" in err, err


@pytest.fixture
def walk_tree(glob_tree):
    """glob_tree plus folders that a cd cannot walk through or that lead elsewhere: a plain file
    (afile), a dangling symlink (scratch/dangling), a folder without search permission (locked),
    scratch2, and lnk, a symlink to real, which holds proj/src, proj/build and proj/results."""
    (glob_tree / "afile").write_text("x\n")
    (glob_tree / "scratch/dangling").symlink_to(glob_tree / "nowhere")
    (glob_tree / "locked/in").mkdir(parents=True)
    (glob_tree / "locked").chmod(0o600)
    (glob_tree / "scratch2").mkdir()
    (glob_tree / "scratch2/b.txt").write_text("x\n")
    for name in ("src", "build", "results"):
        (glob_tree / "real/proj" / name).mkdir(parents=True)
    (glob_tree / "lnk").symlink_to(glob_tree / "real")
    yield glob_tree
    (glob_tree / "locked").chmod(0o755)


# bash walks a cd's path as written, so a .. after a part that it cannot walk
# (a missing folder, a file, a dangling symlink, a folder without search permission) makes it refuse
# the cd, although the shortened path exists. A redirection that can fail on the closer of a compound
# command makes bash skip the whole compound, and a descriptor above 9 may not be open-able. Each
# runs from a folder in the tree (cwd) and must name <t>/db.
UNWALKABLE_CD_CASES = [
    ("cd missing/../scratch", "cd {t}/missing/../scratch; cp -r * {t}/", "stage"),
    ("cd afile/../scratch", "cd {t}/afile/../scratch; cp -r * {t}/", "stage"),
    ("cd dangling/..", "cd {t}/scratch/dangling/..; cp -r * {t}/", "stage"),
    ("cd locked/in/../../scratch", "cd {t}/locked/in/../../scratch; cp -r * {t}/", "stage"),
    ("cd -P missing/../scratch", "cd -P {t}/missing/../scratch; cp -r * {t}/", "stage"),
    ("pushd missing/../scratch", "pushd {t}/missing/../scratch; cp -r * {t}/", "stage"),
    ("cd 2000>/dev/null", "cd {t}/scratch 2000>/dev/null; cp -r * {t}/", "stage"),
    ("cd 10<&0", "cd {t}/scratch 10<&0; cp -r * {t}/", "stage"),
    ("{ cd; } <missing", "{{ cd {t}/scratch; }} <{t}/missing; rm -rf db", ""),
    ("if cd; then :; fi <missing", "if cd {t}/scratch; then :; fi <{t}/missing; rm -rf db", ""),
    ("{ cd; } 2>&7", "{{ cd {t}/scratch; }} 2>&7; rm -rf db", ""),
    ("while cd; false; do :; done <missing", "while cd {t}/scratch; false; do :; done <{t}/missing; rm -rf db", ""),
    ("{ cd; } >missing/x", "{{ cd {t}/scratch; }} >{t}/missing/x; rm -rf db", ""),
    ("{ cd; } 2000>/dev/null", "{{ cd {t}/scratch; }} 2000>/dev/null; rm -rf db", ""),
    ("{ { cd; }; } <missing", "{{ {{ cd {t}/scratch; }}; }} <{t}/missing; rm -rf db", ""),
]


@pytest.mark.parametrize("label,command,cwd", UNWALKABLE_CD_CASES, ids=[c[0] for c in UNWALKABLE_CD_CASES])
def test_a_cd_through_a_path_bash_cannot_walk_or_in_a_skipped_compound_is_not_sure(walk_tree, label, command, cwd):
    if "locked" in command and hasattr(os, "geteuid") and os.geteuid() == 0:
        pytest.skip("root enters any folder")
    code, _, err = run_guard(bash(command.format(t=walk_tree), walk_tree / cwd))
    assert code == 2 and f"{walk_tree}/db" in err, err


# Controls: bash can walk each of these paths and no redirection can fail, so the cd is sure.
WALKABLE_CD_CASES = [
    ("cd scratch/../scratch2 reads names", "cd {t}/scratch/../scratch2 && cp -r * {t}/", "stage"),
    ("cd 3>/dev/null reads names", "cd {t}/scratch 3>/dev/null && cp -r * {t}/", "stage"),
    ("{ cd; } >/dev/null", "{{ cd {t}/scratch; }} >/dev/null; rm -rf db", ""),
    ("three cd -P hops from a symlinked folder",
     "cd -P src; cd -P ../build; cd -P ../results; rm -rf old", "lnk/proj"),
]


@pytest.mark.parametrize("label,command,cwd", WALKABLE_CD_CASES, ids=[c[0] for c in WALKABLE_CD_CASES])
def test_a_cd_through_a_path_bash_can_walk_is_sure(walk_tree, label, command, cwd):
    assert run_guard(bash(command.format(t=walk_tree), walk_tree / cwd)) == (0, "", "")


def test_cd_physical_through_a_symlink_keeps_both_folders_and_reads_no_names(walk_tree):
    # After a sure cd -P through a symlink the guard keeps both spellings of the folder, so a
    # relative target is checked from each, and a copy's pattern stays a pattern.
    (walk_tree / "real/proj/src/db").mkdir()
    code, _, err = run_guard(bash(f"cd -P src; cp -r * {walk_tree}/", walk_tree / "lnk/proj"))
    assert code == 2 and f"{walk_tree}/db" in err, err
    (walk_tree / "scratch/sub/up").symlink_to(walk_tree / "db")
    code, _, err = run_guard(bash(f"cd -P {walk_tree}/scratch/sub/up; rm -rf gtdb", walk_tree / "scratch"))
    assert code == 2 and f"{walk_tree}/db" in err, err


def test_a_cd_whose_shortened_folder_is_missing_ends_in_the_physical_folder(glob_tree):
    # cd link/../deep: bash drops link/.. first; that folder (scratch/sub/deep) does not exist, so
    # bash walks the path as written and ends next to the link's target, in <t>/db/deep.
    (glob_tree / "db/deep").mkdir()
    (glob_tree / "scratch/sub/link").symlink_to(glob_tree / "db/gtdb")
    code, _, err = run_guard(bash(f"cd {glob_tree}/scratch/sub/link/../deep; rm -rf old", glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db" in err, err


def test_a_cd_that_bash_cannot_shorten_reads_no_names(glob_tree):
    # cd link/../only/../here: scratch/sub/only does not exist, so bash cannot drop only/.. and walks
    # the path as written, into stage/here, where * holds db; the shortened scratch/sub/here exists too.
    for folder in ("stage/only", "stage/here/db", "scratch/sub/here"):
        (glob_tree / folder).mkdir(parents=True)
    (glob_tree / "scratch/sub/here/a.txt").write_text("x\n")
    (glob_tree / "scratch/sub/link").symlink_to(glob_tree / "stage/db")
    command = f"cd {glob_tree}/scratch/sub/link/../only/../here; cp -r * {glob_tree}/"
    code, _, err = run_guard(bash(command, glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db" in err, err


@pytest.fixture
def digits_tree(tree):
    """A folder <t>/hd holding two more roots whose names end in digits, 42 and run42 (42 first, so that
    a path that holds both names 42), a run output out42, and stage/db/x.txt."""
    folder = tree / "hd"
    for name in ("42", "run42", "stage/db"):
        (folder / name).mkdir(parents=True)
        (folder / name / "x.txt").write_text("x\n")
    record = folder / "out42/bioflux/runs/20261201-000000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-12-01 00:00:00\n")
    machine = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    roots = json.loads(machine.read_text())["protected_roots"] + [str(folder / "42"), str(folder / "run42")]
    machine.write_text(json.dumps({"protected_roots": roots}))
    return folder


# After a line continuation, bash joins the lines, so the digits before > end the word
# before them (rm -rf ru*\<newline>42>x deletes run42). The guard takes the digits for a descriptor and
# drops them; the stand-in for a descriptor above 9 must not stick to that word, which is checked as it
# reads without the digits. Each runs from <t>/hd and must name the protected place there.
HIGH_DESCRIPTOR_CASES = [
    ("a pattern, a line continuation, 42>", "rm -rf {t}/ru*\\\n42>/dev/null", "run42"),
    ("a folder, a line continuation, 42>", "rm -rf {t}/\\\n42>/dev/null", "42"),
    ("a run output pattern, a line continuation, 42>", "rm -rf {t}/out*\\\n42>/dev/null", "out42"),
    ("a copy onto a pattern, a line continuation, 42>", "cp -r {t}/stage/db/. {t}/ru*\\\n42>/dev/null", "run42"),
]


@pytest.mark.parametrize("label,command,place", HIGH_DESCRIPTOR_CASES, ids=[c[0] for c in HIGH_DESCRIPTOR_CASES])
def test_the_high_descriptor_stand_in_keeps_apart_from_the_word_before(digits_tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=digits_tree), digits_tree))
    assert code == 2 and f"{digits_tree}/{place}," in err, err


# shlex returns a run of operator characters as one token (;<, &&>, &;;). Read as one redirection or one
# separator, it would merge the command after it into the one before, or drop the file it writes. So a run
# is split into bash's operators by longest match, as bash reads it, and a glued form reads as its spaced
# form; quoted text stays a word. place is the protected place the reason must name, or None when the
# command must pass silently. Each runs from a folder in the tree (cwd).
GLUED_CASES = [
    ("; then <", "true;</dev/null rm -rf {t}/db", "", "db"),
    ("&& then <", "true&&</dev/null rm -rf {t}/db", "", "db"),
    ("| then >", "true|>/dev/null rm -rf {t}/db", "", "db"),
    ("; then > into db", "true;>{t}/db/new1", "", "db"),
    ("&& then > into db", "true&&>{t}/db/new2", "", "db"),
    ("|| then > into db", "true||>{t}/db/new3", "", "db"),
    ("; then >> into db", "true;>>{t}/db/new4", "", "db"),
    ("; then <<<", "true;<<<x rm -rf {t}/db", "", "db"),
    ("|& then >", "true|&>/dev/null rm -rf {t}/db", "", "db"),
    ("; then (", "true;(rm -rf {t}/db)", "", "db"),
    ("&& then (", "true&&(rm -rf {t}/db)", "", "db"),
    ("| then (", "true|(rm -rf {t}/db)", "", "db"),
    ("; then < inside $( )", "echo $(true;</dev/null rm -rf {t}/db)", "", "db"),
    ("& then ;; ends a case item", "( case x in x) :&;; y) cd {t}/scratch;; esac ); rm -rf db", "", "db"),
    # the guard drops a descriptor's digits before shlex runs: the & stays apart from the >
    ("& then 2>", "true&2>/dev/null rm -rf {t}/db", "", "db"),
    ("& then 2>&1", "cd {t}/scratch&2>&1 rm -rf {t}/db", "", "db"),
    ("a quoted ;< is a word", "echo ';<' x", "", None),
    ("a quoted |> is a word", "echo \"|>\" y", "", None),
    ("2>&1 then |", "ls 2>&1|tee log.txt", "scratch", None),
    ("> then 2>&1 then ;", "make>log.txt 2>&1;echo done", "scratch", None),
    ("&& then > reads as cd && >log", "cd {t}/scratch&&>log; rm -rf db", "", None),
]


@pytest.mark.parametrize("label,command,cwd,place", GLUED_CASES, ids=[c[0] for c in GLUED_CASES])
def test_a_run_of_operator_characters_is_split_as_bash_reads_it(tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


# bash opens the redirections on a compound command's closer (}, fi, done, esac, and the
# ) of a subshell) before the compound runs, in the folder before it, so a closer's writes are checked
# from where its own compound starts, and still from where it ends. place is the protected place the
# reason must name, or None when the command must pass silently. Each runs from a folder in the tree (cwd).
CLOSER_WRITE_CASES = [
    ("{ cd; } >db/new.txt", "{{ cd {t}/scratch; }} >db/new.txt", "", "db"),
    ("if cd; then :; fi >db/new.txt", "if cd {t}/scratch; then :; fi >db/new.txt", "", "db"),
    ("{ cd; } 2>db/err.txt", "{{ cd {t}/scratch; }} 2>db/err.txt", "", "db"),
    ("while cd; false; do :; done >db/new.txt", "while cd {t}/scratch; false; do :; done >db/new.txt", "", "db"),
    ("case x in *) cd;; esac >db/new.txt", "case x in *) cd {t}/scratch;; esac >db/new.txt", "", "db"),
    ("( cd ) >db/new.txt", "( cd {t}/scratch ) >db/new.txt", "", "db"),
    ("the outer closer, from where the outer compound starts", "{{ {{ cd {t}/scratch; }}; }} >db/new.txt", "", "db"),
    ("the inner closer, from where the inner compound starts", "{{ cd {t}; {{ cd {t}/scratch; }} >db/new.txt; }}",
     "scratch", "db"),
    ("{ cd; } >log.txt", "{{ cd {t}/scratch; }} >log.txt", "scratch", None),
    ("{ cd && make; } >build.log 2>&1", "{{ cd {t}/scratch && make; }} >build.log 2>&1", "scratch", None),
]


@pytest.mark.parametrize("label,command,cwd,place", CLOSER_WRITE_CASES, ids=[c[0] for c in CLOSER_WRITE_CASES])
def test_a_closers_writes_are_checked_from_where_its_compound_starts(tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


# After the & of <& or >&, bash reads the digits as the copy's word, also across blanks
# and line continuations (>&5>f and >& 5>f are >&5 then >f), not as the descriptor of the next redirection. A
# copy of a descriptor other than 0, 1 or 2 can fail, and bash then skips the command or the compound. place
# is the protected place the reason must name, or None when the command must pass silently. Each runs from
# the tree.
COPY_WORD_CASES = [
    ("cd >&5>/dev/null", "cd {t}/scratch >&5>/dev/null; rm -rf db", "db"),
    ("cd <&5>/dev/null", "cd {t}/scratch <&5>/dev/null; rm -rf db", "db"),
    ("cd 2>&5>/dev/null", "cd {t}/scratch 2>&5>/dev/null; rm -rf db", "db"),
    ("cd >&7>>/dev/null", "cd {t}/scratch >&7>>/dev/null; rm -rf db", "db"),
    ("cd >&5>|/dev/null", "cd {t}/scratch >&5>|/dev/null; rm -rf db", "db"),
    ("pushd >&5>/dev/null", "pushd {t}/scratch >&5>/dev/null; rm -rf db", "db"),
    ("{ cd; } >&5>/dev/null", "{{ cd {t}/scratch; }} >&5>/dev/null; rm -rf db", "db"),
    ("cd >& 5>/dev/null", "cd {t}/scratch >& 5>/dev/null; rm -rf db", "db"),
    ("cd <& 5>/dev/null", "cd {t}/scratch <& 5>/dev/null; rm -rf db", "db"),
    ("cd >&5 >/dev/null", "cd {t}/scratch >&5 >/dev/null; rm -rf db", "db"),
    ("cd <&5 >/dev/null", "cd {t}/scratch <&5 >/dev/null; rm -rf db", "db"),
    ("cd <&5</dev/null", "cd {t}/scratch <&5</dev/null; rm -rf db", "db"),
    ("cd >&3<>/dev/null", "cd {t}/scratch >&3<>/dev/null; rm -rf db", "db"),
    ("cd >&, a line continuation, 5>/dev/null", "cd {t}/scratch >&\\\n5>/dev/null; rm -rf db", "db"),
    ("pushd <&1>&3>>/dev/null", "pushd {t}/scratch <&1>&3>>/dev/null ; rm -rf db", "db"),
    ("cd 0>&3>|/dev/null", "cd {t}/scratch 0>&3>|/dev/null\nrm -rf db", "db"),
    ("if cd; then :; fi 2<&9>&0", "if cd {t}/scratch; then :; fi 2<&9>&0 ; echo x >db/new.txt", "db"),
    ("while cd; false; do :; done 1<&5<&1", "while cd {t}/scratch; false; do :; done 1<&5<&1\nrm -rf db", "db"),
    ("cd 2>&1>/dev/null", "cd {t}/scratch 2>&1>/dev/null; rm -rf db", None),
    ("cd >&1>/dev/null", "cd {t}/scratch >&1>/dev/null; rm -rf db", None),
]


@pytest.mark.parametrize("label,command,place", COPY_WORD_CASES, ids=[c[0] for c in COPY_WORD_CASES])
def test_the_digits_after_a_descriptor_copy_are_its_word(tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


# bash removes a line continuation before it reads words, so digits on both sides of one
# are one number (>&1\<newline>5 is >&15), and digits right after one join the word before it
# (>|/dev/null\<newline>2>&2 writes /dev/null2). A copy whose word is split that way still can fail, and a
# write to a joined word is no write to /dev/null. Each must name the protected place; it runs from a folder
# in the tree (cwd), and each cd goes to a folder that exists (elsewhere holds only c.txt, so a copy's
# pattern read there would pass).
COPY_CONTINUATION_CASES = [
    ("pushd <&2, 2<&<tab>1 split", "pushd {t}/scratch <&2\\\n2<&\t1>&2<&0 || rm -rf db", ""),
    ("pushd 5>& split twice", "pushd {t}/scratch \\\n 5>&\\\n\\\n1\\\n5>&2>/dev/null\\\n2>/dev/null ; rm -rf db", ""),
    ("pushd >& 1, 0 split", "pushd {t}/scratch \\\n 0<&0>&\\\n1\\\n0>/dev/null ; rm -rf db", ""),
    ("{ } >|/dev/null joined to 2", "{{ cd {t}/scratch; }} >|/dev/null\\\n2>&2\\\n2>&1>/dev/null||echo x >db/new.txt", ""),
    ("done 1>/dev/null joined to >&1", "while cd {t}/scratch; false; do :; done 1>/dev/null\\\n>&1>|/dev/null\\\n0<&0 || rm -rf db",
     ""),
    ("cd >& 1, 1 split, from stage", "cd {t}/elsewhere >&\\\n1\\\n1>/dev/null\ncp -r * {t}/", "stage"),
    ("pushd 2<& 1, 01 split, from stage", "pushd {t}/scratch \\\n 1>&2 2<& 1\\\n01>&2 || cp -r * {t}/", "stage"),
    ("cd <& 2, 2 split, from stage", "cd {t}/elsewhere 2>/dev/null<&0<&\\\n2\\\n2<&0;cp -r * {t}/", "stage"),
    ("cd <& 1, 5 split", "cd scratch 2>&1<& \\\n1\\\n5>>/dev/null||rm -rf db", ""),
    ("cd <&<tab>1, 5 split", "cd scratch 0<&0<&\t1\\\n5<&0;rm -rf db", ""),
    ("fi <& 1, 5 split", "if cd {t}/scratch; then :; fi >&2<&\\\n\\\n1\\\n5>&1 \necho x >db/new.txt", ""),
    ("pushd 0>&1, 0 split", "pushd {t}/scratch \\\n 0>&1\\\n0>&2>>/dev/null \nrm -rf db", ""),
    ("cd 5<& 1, 5 split", "cd {t}/scratch 5<& \\\n1\\\n5<&0>>/dev/null||echo x >db/new.txt", ""),
    ("cd >&1, 0 split", "cd {t}/scratch >&1\\\n0>/dev/null; rm -rf db", ""),
    ("cd >& 1, 0 split", "cd {t}/scratch >&\\\n1\\\n0>/dev/null; rm -rf db", ""),
    ("cd 2>&1, 0 split", "cd {t}/scratch 2>&1\\\n0>/dev/null; rm -rf db", ""),
    ("cd <&1, 5 split", "cd {t}/scratch <&1\\\n5>/dev/null; rm -rf db", ""),
    ("{ cd; } >&1, 5 split", "{{ cd {t}/scratch; }} >&1\\\n5>/dev/null; rm -rf db", ""),
]


@pytest.mark.parametrize("label,command,cwd", COPY_CONTINUATION_CASES, ids=[c[0] for c in COPY_CONTINUATION_CASES])
def test_a_line_continuation_joins_a_copys_digits(glob_tree, label, command, cwd):
    (glob_tree / "elsewhere").mkdir()
    (glob_tree / "elsewhere/c.txt").write_text("x\n")
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


# Only the line continuations bash drops join text. A backslash at the end of a comment
# does not continue the line (bash ends the comment at the newline), an escaped backslash before a newline
# is no continuation, a # right after a continuation does not start a comment when the text before the
# continuation is a word (x\<newline>#c is the word x#c), and <\<newline><< is the here-string <<<, whose next
# lines run. Each must name <t>/db; it runs from a folder in the tree (cwd).
COMMENT_CONTINUATION_CASES = [
    ("a comment ends in a backslash, then 2> cd", "true #c\\\n2>/dev/null cd {t}; rm -rf db", "scratch"),
    ("a comment line alone, then 2> cd", "#c\\\n2>/dev/null cd {t}; rm -rf db", "scratch"),
    ("a comment, then 2> cd &&", "true #c\\\n2>/dev/null cd {t} && rm -rf db", "scratch"),
    ("a comment, then 5< pushd", "true #c\\\n5</dev/null pushd {t}; rm -rf db", "scratch"),
    ("a comment, then 2> cd ..", "true #c\\\n2>/dev/null cd ..; rm -rf db", "scratch"),
    ("a comment, then 2> cd, then a copy", "true #c\\\n2>/dev/null cd {t}/stage; cp -r db/. {t}/db/", "scratch"),
    ("a comment, then 2000> cd", "true #c\\\n2000>/dev/null cd {t}/scratch; rm -rf db", ""),
    ("a comment, then 10>&- cd", "true #c\\\n10>&- cd {t}/scratch; rm -rf db", ""),
    ("a comment, then 2> rm", "true #c\\\n2>/dev/null rm -rf {t}/db", ""),
    ("a comment, then 2> into db", "true #c\\\n2>db/new.txt", ""),
    ("a comment, then 2> cd, a continuation before ;", "true #c\\\n2>/dev/null cd {t}\\\n; rm -rf db", "scratch"),
    ("a comment ends in digits, then 2> rm", "echo # 1\\\n2>/dev/null rm -rf {t}/db", ""),
    ("a comment ends in digits, then 2> cd", "true # 1\\\n2>/dev/null cd {t}; rm -rf db", "scratch"),
    ("rm db, a comment ends in 123, then 4>", "rm -rf {t}/db # 123\\\n4>/dev/null", ""),
    ("rm db, a comment ends in 12, then 3>", "rm -rf {t}/db # 12\\\n3>/dev/null", ""),
    ("rm db, a comment ends in 1234, then 5>", "rm -rf db # 1234\\\n5>/dev/null", ""),
    ("cp into db, a comment ends in 123, then 4>", "cp -r {t}/stage/db/. {t}/db # 123\\\n4>/dev/null", ""),
    ("a here-document word of digits, no line 1", "bash << 1\\\n2>/dev/null\nrm -rf {t}/db\n12", ""),
    ("rm db, a comment ends in 123, then >", "rm -rf {t}/db # 123\\\n>/dev/null", ""),
    ("rm db, a comment ends in 123, then <<<", "rm -rf {t}/db # step 1 of 123\\\n<<<x cat", ""),
    ("a comment ends in >&, then 5> cd", "true # x>&\\\n5>/dev/null cd {t}; rm -rf db", "scratch"),
    ("a comment ends in <&, then 2> rm", "true # x<&\\\n2>/dev/null rm -rf {t}/db", ""),
    ("a comment ends in >& and a blank, then 2> rm", "true # >& \\\n2>/dev/null rm -rf {t}/db", ""),
    ("x, a continuation, #c is one word", "rm -rf x\\\n#c {t}/db", ""),
    ("a, a continuation, #c; is one word", "echo a\\\n#c; rm -rf {t}/db", ""),
    ("an escaped backslash before a newline, then 2> cd", "echo x\\\\\n2>/dev/null cd {t}; rm -rf db", "scratch"),
    ("an escaped backslash before a newline, then 2> rm", "echo x\\\\\n2>/dev/null rm -rf {t}/db", ""),
    ("three escaped backslashes before a newline, then 5< pushd", "echo \\\\\\\\\\\\\n5</dev/null pushd {t}; rm -rf db",
     "scratch"),
    ("<, a continuation, << is a here-string", "cat <\\\n<<EOF x\nrm -rf {t}/db\nEOF", ""),
]


@pytest.mark.parametrize("label,command,cwd", COMMENT_CONTINUATION_CASES,
                         ids=[c[0] for c in COMMENT_CONTINUATION_CASES])
def test_only_the_continuations_bash_drops_join_text(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


# What stands before a #, a << or a ( is judged from what the guard has written for it, never from the raw
# text: an escaped or quoted blank or operator is a word character, a dropped line continuation is nothing,
# and an opening backtick starts a word. bash ends a `...` at the first backtick that no backslash escapes,
# whatever quote, comment or here-document is open inside it. Each must name <t>/db; it runs from a folder
# in the tree (cwd).
LOOK_BEHIND_CASES = [
    # a # after an opening backtick and a continuation is a comment that ends at the closing backtick
    ("a quote in a comment in backticks", "echo `\\\n#a'` ; rm -rf {t}/db ; echo `#'`", ""),
    ("<< in a comment in backticks", "echo `\\\n#<<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("a double quote in a comment in backticks", "echo `\\\n#a\"` ; rm -rf {t}/db ; echo `#\"`", ""),
    ("a quote in a comment in backticks, then cd", "echo `\\\n#'`; cd {t}; echo `#'`; rm -rf db", "scratch"),
    ("an assignment from backticks", "x=`\\\n#'`; rm -rf {t}/db; y=`#'`", ""),
    ("<< in a comment in backticks, then cd", "echo `\\\n#<<EOF`\ncd {t}\nEOF\nrm -rf db", "scratch"),
    ("two continuations", "echo `\\\n\\\n#a'` ; rm -rf {t}/db ; echo `#'`", ""),
    ("<<'EOF' in a comment in backticks", "echo `\\\n#<<'EOF'`\nrm -rf {t}/db\nEOF", ""),
    ("a # right after the opening backtick", "echo `#a'` ; rm -rf {t}/db ; echo `#'`", ""),
    ("a #<< right after the opening backtick", "echo `#<<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("a # after a continuation in $( )", "echo $(\\\n#a'\n) ; rm -rf {t}/db", ""),
    ("a blank before the continuation", "echo ` \\\n#a'` ; rm -rf {t}/db ; echo ` #'`", ""),
    # a word, a continuation, then #: one word for bash, and the quote or << in it ends at the closing backtick
    ("a quote in a joined word in backticks", "true `a\\\n#'` ; rm -rf {t}/db ; true `#'`", ""),
    ("<< after a joined word in backticks", "true `a\\\n#<<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("a double quote in a joined word", "x=`a\\\n#\"`\nrm -rf {t}/db\nx=`#\"`", ""),
    ("a quote in a joined word, then cd", "true `a\\\n#'`; cd {t}; true `#'`; rm -rf db", "scratch"),
    ("a joined word in backticks is a word", "echo `rm -rf x\\\n#c {t}/db`", ""),
    ("a joined word in backticks, after cd", "x=`cd {t}; rm -rf x\\\n#c db`", "scratch"),
    ("a quote open at the closing backtick", "true `a'` ; rm -rf {t}/db ; true `'`", ""),
    ("<< open at the closing backtick", "true `a<<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("cat << open at the closing backtick", "echo `cat <<EOF`\nrm -rf {t}/db\nEOF", ""),
    ("a body cut short by the closing backtick", "echo `cat <<EOF\nx` \nrm -rf {t}/db\nEOF", ""),
    ("a << in backticks after one before them", "cat <<A `true <<B`\nA\nrm -rf {t}/db\nB", ""),
    ("a << before backticks: its body comes after their line", "cat <<A `true\ntrue`\ncd {t}/scratch\nA\nrm -rf db", ""),
    ("a << before backticks: their lines run", "cat <<A `true\nrm -rf {t}/db`\nA", ""),
    ("a body cut short by the closing backtick, then cd", "echo `cat <<EOF\nx`\ncd {t}\nEOF\nrm -rf db", "scratch"),
    ("a << before backticks that hold a whole one", "cat <<A `cat <<B\nx\nB\n`\ncd {t}/scratch\nA\nrm -rf db",
     ""),
    # an escaped backtick does not end a comment in backticks
    ("an escaped backtick in a comment", "echo `# \\``; cd {t}; echo `# \\``; rm -rf db", "scratch"),
    ("an escaped backtick, then a quote", "echo `#\\`'`; rm -rf {t}/db; echo `#'`", ""),
    ("a comment in nested backticks ends with them", "echo `echo \\` #c\\`; rm -rf {t}/db`", ""),
    # an escaped < is a word character: the << after it opens a here-document
    ("an escaped <, a continuation, <<", "true \\<\\\n<<EOF\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    ("an escaped <, a continuation, <<, a double quote in the body",
     "true \\<\\\n<<EOF\nsay \"hi\nEOF\nrm -rf {t}/db\necho \\\"", ""),
    ("an escaped <, a continuation, <<, then cd", "true \\<\\\n<<EOF\nit's\nEOF\ncd {t}\necho \\'; rm -rf db",
     "scratch"),
    ("x and an escaped <, then <<-", "true x\\<\\\n<<-EOF\nit's\n\tEOF\nrm -rf {t}/db\necho \\'", ""),
    ("an escaped <, then <<'EOF'", "true \\<\\\n<<'EOF'\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    ("an escaped < right before <<", "true \\<<<EOF\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    ("a quoted <, a continuation, <<", "true '<'\\\n<<EOF\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    ("a blank after the continuation", "true \\<\\\n <<EOF\nit's\nEOF\nrm -rf {t}/db\necho \\'", ""),
    # an escaped blank or operator before a # is a word character, so the # starts no comment
    ("an escaped ; before #", "echo \\;# ; rm -rf {t}/db", ""),
    ("an escaped blank before #", "echo \\ # ; rm -rf {t}/db", ""),
    ("an escaped < before #", "echo \\<# ; rm -rf {t}/db", ""),
    ("a continuation, an escaped blank, #", "echo a\\\n\\ # ; rm -rf {t}/db", ""),
    ("a # after a $( ) with a continuation in its $(", "x=$\\\n(true)#c; rm -rf {t}/db", ""),
    # an escaped or quoted < or > before & is no descriptor copy: the digits after the & are a descriptor
    ("an escaped <, &, a continuation, 2>>", "true \\<&\\\n2>>/dev/null rm -rf {t}/db", ""),
    ("an escaped >, &, a blank, 42>&-", "true\\>& 42>&- cd {t}; rm -rf db", "scratch"),
    ("an escaped <, &, 01>", "echo x \\<&01>/dev/null cd {t}; rm -rf db", "scratch"),
    ("a quoted >, &, 2>", "echo '>'&2>/dev/null rm -rf {t}/db", ""),
    ("an escaped >, &, 9>", "rm -rf {t}/d \\>&9>/dev/null cd {t}; rm -rf db", "scratch"),
]


@pytest.mark.parametrize("label,command,cwd", LOOK_BEHIND_CASES, ids=[c[0] for c in LOOK_BEHIND_CASES])
def test_look_behinds_read_what_the_guard_wrote(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


# Inside `...` the guard's reading may differ from bash's: bash turns \\ into \ before it reads the text, a
# nested \`...\` ends its own quote, and a comment runs on past an escaped backtick. So a quote open at the
# closing backtick is also read as unbalanced, with every quote mark a word character. A << before a `...` that
# spans lines may be no here-document (an arithmetic shift) or have a longer word than the guard reads: its
# body is also looked for from the first line inside the backticks. A command is
# blocked when any of these readings blocks it. bash ends a `...` at its closing backtick whatever is open
# inside it: a ( , $( or case too. Each must name <t>/db; it runs from a folder in the tree (cwd).
FAIL_CLOSED_CASES = [
    # \\ then a quote mark: an escaped quote for bash
    ("an escaped backslash, a quote, a line", "echo `echo \\\\'\nrm -rf {t}/db`", ""),
    ("an escaped backslash, a double quote, a line", "echo `echo \\\\\"\nrm -rf {t}/db`", ""),
    ("an escaped backslash, a quote in an assignment, then ;", "x=`true \\\\'; rm -rf {t}/db`", ""),
    ("an escaped backslash, a quote, then cd on its own line", "echo `echo \\\\'\ncd {t}\nrm -rf db`", "scratch"),
    ("an escaped backslash, a quote, then cp", "echo `echo \\\\'; cp -r {t}/stage/db/. {t}/db/`", ""),
    ("an escaped backslash, a quote inside a word", "echo `echo a\\\\'b; rm -rf {t}/db`", ""),
    # a quote in a nested \`...\` ends with it
    ("a quote in nested backticks, a line", "echo `echo \\`echo it's\\`\nrm -rf {t}/db`", ""),
    ("a quote in nested backticks, then ;", "echo `echo \\`a'\\`; rm -rf {t}/db`", ""),
    ("a double quote in nested backticks, then ;", "x=`true \\`\"\\`; rm -rf {t}/db`", ""),
    # a comment in backticks runs on past an escaped backtick, to its newline
    ("a quote after an escaped backtick in a comment", "echo `# \\` it's\nrm -rf {t}/db`", ""),
    ("a double quote after an escaped backtick in a comment", "echo `# \\` a\"\nrm -rf {t}/db`", ""),
    ("a quote after an escaped backtick in a comment, then cd on its own line",
     "echo `# \\` it's\ncd {t}\nrm -rf db`", "scratch"),
    ("a quote after an escaped backtick in a comment, in an assignment", "x=`#\\`'\nrm -rf {t}/db`", ""),
    ("an escaped backtick in a comment, a newline before the closing backtick", "echo `#c \\` '\nrm -rf {t}/db\n`", ""),
    ("an escaped backtick in a comment after a continuation", "true `\\\n#\\`'\nrm -rf {t}/db`", ""),
    ("an escaped backtick in a comment, then cp", "echo `# \\` it's\ncp -r {t}/stage/db/. {t}/db/`", ""),
    ("an escaped backtick in a comment, then a $'", "echo `# \\` $'a\nrm -rf {t}/db`", ""),
    ("an escaped backtick in a comment, a nested one, then a quote", "echo `# \\` \\`it's\nrm -rf {t}/db`", ""),
    ("an escaped backtick in a comment, two lines later", "echo `# \\`'\ntrue\nrm -rf {t}/db`", ""),
    ("an escaped backtick in a comment, a ; on the next line", "echo `#\\`'\ntrue; rm -rf {t}/db`", ""),
    ("an escaped backtick in a comment, then a write", "echo `# \\` it's\necho x >{t}/db/new`", ""),
    ("an escaped backtick in a comment, then mv", "echo `# \\` it's\nmv {t}/stage/b.txt {t}/db/`", ""),
    # an arithmetic << before backticks that span lines: bash opens no here-document
    ("$(( << )), its digit on a line in the backticks", "echo $((1<<2)) `true\n2\ntrue`\nrm -rf {t}/db\n2", ""),
    ("(( << )), then cd", "(( x = 1<<2 )); echo `true\n2\n`\ncd {t}\n2\nrm -rf db", "scratch"),
    ("an assignment from $(( << )), then cp", "x=$((y<<1)) `:\n1\n:`\ncp -r {t}/stage/db/. {t}/db/\n1", ""),
    # a here-document word that bash reads as longer
    ("<<E\\$F", "cat <<E\\$F `true\nE\ntrue`\nbody\nE$F\nrm -rf {t}/db\nE", ""),
    ("<<E'F', then cd", "cat <<E'F' `true\nE\n`\nbody\nEF\ncd {t}\nE\nrm -rf db", "scratch"),
    ("a longer word, its short form only after the backticks",
     "cat <<E'F' `cd {t}\ntrue`\ncd {t}/scratch\nEF\ncd {t}\nE\nrm -rf db", "scratch"),
    ("a here-document, then an arithmetic <<, each before backticks",
     "cat <<A `true\ntrue`\nA\necho $((1<<2)) `true\n2\ntrue`\nrm -rf {t}/db\n2", ""),
    # a ( , $( or case open at the closing backtick ends there, and the words after the backticks stay on their
    # command; so does a ) that closes nothing opened in the backticks
    ("a $( after a # that is on a word", "rm -rf x`\\;# $(\\\n` {t}/db", ""),
    ("a ( after a # that is on a word", "rm -rf x`\\;# (` {t}/db", ""),
    ("a case after a # that is on a word", "rm -rf x`\\;#; case a in` {t}/db", ""),
    ("a $( after a word, a continuation and #", "rm -rf x`a\\\n# $(` {t}/db", ""),
    ("a $( after $, a continuation, ( ) and #", "rm -rf x`$\\\n(true)# $(` {t}/db", ""),
    ("a lone ( in backticks", "rm -rf x`(` {t}/db", ""),
    ("a lone case in backticks", "rm -rf x`case a in` {t}/db", ""),
    ("a case pattern left open", "rm -rf x`\\ #; case a in b` {t}/db", ""),
    ("a ) alone in backticks, in a subshell after cd", "(cd {t}; echo `)`; rm -rf db)", "scratch"),
    ("a $( left open, then cp's destination", "cp -r {t}/stage/db/. `\\;# $(` {t}/db/", ""),
    ("a ) after a # that is on a word", "rm -rf x`\\;# )` {t}/db", ""),
    # a quote left open ends with its backticks, and a here-document's body starts after them
    ("a quoted path with a blank after a quote open in backticks", "true `a'`; rm -rf \"{t}/db/my file\"", ""),
    ("a here-document before backticks takes its body after them", "cat <<A `true\ntrue`\ncd {t}/scratch\nA\nrm -rf db",
     ""),
]


@pytest.mark.parametrize("label,command,cwd", FAIL_CLOSED_CASES, ids=[c[0] for c in FAIL_CLOSED_CASES])
def test_backticks_are_checked_under_every_reading(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


def test_a_quote_open_in_backticks_blocks_nothing_harmless(glob_tree):
    # bash refuses each substitution and deletes nothing protected
    scratch = glob_tree / "scratch"
    assert run_guard(bash("echo `echo it'` x >/dev/null", scratch)) == (0, "", "")
    assert run_guard(bash("true `a'`; rm -rf x", scratch)) == (0, "", "")
    assert run_guard(bash("rm -rf x`(` y; echo `case a in a) echo b;; esac` `)`", scratch)) == (0, "", "")


# Every reading of a command starts with the brace budget the call had before its first reading,
# so a later reading, or a nested command read several ways (eval, bash -c, a body fed to a shell), never leaves
# the words after it to the fallback, which turns {x,../db} into *. B is {a,b} nine times (512 words), W one group
# of 500. The last three rows are controls. Each runs from <t>/scratch and must name <t>/db.
B = "{{a,b}}" * 9
W = "{{" + ",".join(["a"] * 500) + "}}"
BUDGET_CASES = [
    ("eval, 10 B, `(` x", "eval 'echo " + " ".join([B] * 10) + " `(` x'; rm -rf {{x,../db}}"),
    ("eval, 15 W, `(` x", "eval 'echo " + " ".join([W] * 15) + " `(` x'; rm -rf {{x,../db}}"),
    ("bash -c, 15 W, `(` x", "bash -c 'echo " + " ".join([W] * 15) + " `(` x'; rm -rf {{x,../db}}"),
    ("eval, 15 W, `(` x, then cp", "eval 'echo " + " ".join([W] * 15) + " `(` x'; cp -r {t}/stage/db/. {{x,../db}}/"),
    ("a body fed to bash, 15 W", "bash <<E\necho " + " ".join([W] * 15) + " `(` x\nE\nrm -rf {{x,../db}}"),
    ("bash -c, a here-document before backticks, 20 B after them",
     "bash -c 'cat <<A `true\nA\ntrue`\necho " + " ".join([B] * 20) + "\nA'; rm -rf {{x,../db}}"),
    ("19 B, an arithmetic << before backticks",
     "echo " + " ".join([B] * 19) + " $((1<<2)) `true\n2\ntrue`\nrm -rf {{x,../db}}\n2"),
    ("19 B, <<E\\$F before backticks",
     "cat " + " ".join([B] * 19) + " <<E\\$F `true\nE\ntrue`\nbody\nE$F\nrm -rf {{x,../db}}\nE"),
    ("19 B, then an escaped backslash and a quote in backticks",
     "echo " + " ".join([B] * 19) + "; echo `echo \\\\'\nrm -rf {{x,../db}}`"),
    ("19 B, then a quote after an escaped backtick in a comment",
     "echo " + " ".join([B] * 19) + "; echo `# \\` it's\nrm -rf {{x,../db}}`"),
    ("19 B, then a quote in nested backticks", "echo " + " ".join([B] * 19) + "; echo `echo \\`a'\\`; rm -rf {{x,../db}}`"),
    ("19 B, then a $( after a # that is on a word", "rm -rf " + " ".join([B] * 19) + " x`\\;# $(\\\n` {{x,../db}}"),
    ("control: eval, 15 W, no trigger", "eval 'echo " + " ".join([W] * 15) + " x'; rm -rf {{x,../db}}"),
    ("control: eval, 10 B, no trigger", "eval 'echo " + " ".join([B] * 10) + " x'; rm -rf {{x,../db}}"),
    ("control: 5 B", "echo " + " ".join([B] * 5) + " $((1<<2)) `true\n2\ntrue`\nrm -rf {{x,../db}}\n2"),
]


@pytest.mark.parametrize("label,command", BUDGET_CASES, ids=[c[0] for c in BUDGET_CASES])
def test_every_reading_starts_with_the_same_brace_budget(glob_tree, label, command):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db," in err, err


# The readings of a command spend a second brace count in turn, except a reading that takes a $( ) inside double quotes
# as a substitution: it starts with what the count held before the readings, and hands nothing on. A word met after the
# count has run out is checked as the globs of _brace_fallback too, besides its words: ../{gtdb,sub} as ../*, {$D,x}
# as *. Where the guard's folder or a variable is not bash's (a cd into a substitution, D=db), only that glob blocks.
# Each must name <t>/db.
TEN = " ".join([B] * 10)
SHARED_BUDGET_CASES = [
    ("cd \"$( )\", nested eval readings, ../{gtdb,sub}",
     "cd \"$(echo {t}/db/sub)\"; eval 'echo " + TEN + " `(` x'; rm -rf ../{{gtdb,sub}}", "scratch"),
    ("cd \"$( )\", top-level readings, ../{gtdb,sub}",
     "cd \"$(echo {t}/db/sub)\"; echo " + TEN + " `(` x; rm -rf ../{{gtdb,sub}}", "scratch"),
    ("cd $(...) unquoted, top-level readings",
     "cd $(echo {t}/db/sub); echo " + TEN + " `(` x; rm -rf ../{{gtdb,sub}}", "scratch"),
    ("D=db; nested eval readings; rm -rf {$D,x}", "D=db; eval 'echo " + TEN + " `(` x'; rm -rf {{$D,x}}", ""),
]


@pytest.mark.parametrize("label,command,cwd", SHARED_BUDGET_CASES, ids=[c[0] for c in SHARED_BUDGET_CASES])
def test_a_word_is_also_checked_as_one_shared_brace_count_left_it(glob_tree, label, command, cwd):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / cwd))
    assert code == 2 and f"{glob_tree}/db," in err, err


# Inside double quotes, $( ) and backticks run commands, as bash reads them, and the guard checks
# them as it checks an unquoted substitution: one runs before the command it is part of, so that command's patterns
# are not read as names (the nested cp). Text stays text: single quotes, an escaped \$( or \`, and $$ (the shell's
# process id) before a (. A here-document inside the substitution is data. Inside "`...`" bash reads \" as ". The
# command is still read with the quoted text as text too, as before, so a block from that reading stays (the last
# two rows: bash reads no here-document there, and runs the case). Each runs from <t>/scratch and must name <t>/db.
QUOTED_SUBSTITUTION_CASES = [
    ("echo \"$( )\"", "echo \"$(rm -rf {t}/db)\""),
    ("an assignment from \"$( )\"", "X=\"$(rm -rf {t}/db)\""),
    ("text around \"$( )\"", "echo \"a $(rm -rf {t}/db) b\""),
    ("echo \"`...`\"", "echo \"`rm -rf {t}/db`\""),
    ("\"$( )\" inside \"$( )\"", "echo \"$(echo \"$(rm -rf {t}/db)\")\""),
    ("cd inside \"$( )\"", "echo \"$(cd {t} && rm -rf db)\""),
    ("a write inside \"$( )\"", "echo \"$(echo x >{t}/db/new.txt)\""),
    ("; then < inside \"$( )\"", "echo \"$(true;</dev/null rm -rf {t}/db)\""),
    ("cd to \"$( )\" that deletes", "cd \"$(rm -rf {t}/db; echo {t}/scratch)\""),
    ("\\\" inside \"`...`\"", "echo \"`rm -rf \\\"{t}/db\\\"`\""),
    ("$$ then $( )", "echo \"$$$(rm -rf {t}/db)\""),
    ("a match created in \"$( )\" before a nested cp",
     "bash -c 'cp -r {t}/scratch/* {t}/' \"$(cp -r {t}/stage/db {t}/scratch/)\""),
    ("an arithmetic << inside \"$( )\"", "echo \"$(echo $((1<<2)))\"\nrm -rf {t}/db\n2"),
    ("a comment with a quote, then case, inside \"$( )\"", "echo \"$(# a\"b\ncase x in x) rm -rf {t}/db;; esac)\""),
    ("an eval inside \"$( )\"", "echo \"$(eval 'rm -rf {t}/db')\""),
    ("a bash -c inside \"$( )\"", "echo \"$(bash -c 'rm -rf {t}/db')\""),
]


@pytest.mark.parametrize("label,command", QUOTED_SUBSTITUTION_CASES, ids=[c[0] for c in QUOTED_SUBSTITUTION_CASES])
def test_a_substitution_inside_double_quotes_is_checked(glob_tree, label, command):
    code, _, err = run_guard(bash(command.format(t=glob_tree), glob_tree / "scratch"))
    assert code == 2 and f"{glob_tree}/db," in err, err


QUOTED_TEXT_CASES = [
    ("echo \"$(date)\"", "echo \"$(date)\""),
    ("an assignment from \"$(git ...)\"", "X=\"$(git rev-parse --show-toplevel)\""),
    ("cd to \"$(git ...)\", then ls", "cd \"$(git rev-parse --show-toplevel)\" && ls"),
    ("single quotes", "echo '$(rm -rf {t}/db)'"),
    ("an escaped $(", "echo \"\\$(rm -rf {t}/db)\""),
    ("escaped backticks", "echo \"\\`rm -rf {t}/db\\`\""),
    ("$$ then (", "echo \"$$(rm -rf {t}/db)\""),
    ("a commit message in a here-document", "git commit -m \"$(cat <<'EOF'\nfix: x\n\ndo not rm -rf {t}/db\nEOF\n)\""),
]


@pytest.mark.parametrize("label,command", QUOTED_TEXT_CASES, ids=[c[0] for c in QUOTED_TEXT_CASES])
def test_text_inside_double_quotes_stays_text(glob_tree, label, command):
    assert run_guard(bash(command.format(t=glob_tree), glob_tree / "scratch")) == (0, "", ""), label


def test_a_nested_shell_is_not_checked_again_for_a_quoted_substitution(monkeypatch):
    # A reading with substitute takes the plain reading's result for a nested shell that the plain
    # reading checked with the same text, from the same places and with the same budgets (see _check), instead of
    # checking it again (else the work would double at every level of nested shells). One inside the substitution
    # is checked, and so is one whose patterns the substitution keeps from being read as names (the nested cp above).
    read = []  # the commands whose readings were made: each command checked, not taken from an earlier check
    readings = guard._readings
    monkeypatch.setattr(guard, "_readings", lambda command: read.append(command) or readings(command))
    assert guard.check_bash("true; bash -c 'echo x' \"$(bash -c 'echo y')\"", Path("/"), [], []) is None
    assert (read.count("echo x"), read.count("echo y")) == (1, 1)


def test_a_nested_command_is_checked_again_once_a_function_is_defined(tree):
    # The plain reading pairs the " inside '"' with the one before it, so it reads
    # function cd { :; } as quoted text; the reading with substitute reads it as bash does. In that reading the
    # eval's cd scratch runs the function (bash stays in <t>), so the eval is checked again, not taken from the
    # plain reading's check, made when no function was defined.
    command = "A=\"$(echo '\"')\"; function cd { :; }; B=\"$(echo '\"')\"; eval 'cd scratch; rm -rf db'"
    code, _, err = run_guard(bash(command, tree))
    assert code == 2 and f"{tree}/db," in err, err


# The part in « » is hidden from the plain reading in this way. A nested command that both readings read is allowed in
# the first. In the second it is checked again when the hidden part has changed what its check depends on; else its
# first check stands, with the names and folders that it noted. Each is blocked, and allowed without the hidden part.
HIDDEN_CASES = [
    ("a cd that the guard cannot follow", "cd links; «cd -»; bash -c 'rm -rf db'"),
    ("the start of a loop", "(cd links; «while :; do :»; bash -c 'rm -rf db'; cd ..; done)"),
    ("a cd in the loop", "cd links; for i in 1 2; do bash -c 'rm -rf db'; «cd ..»; done"),
    ("a delete before the cd in the loop", "touch y; cd links; for i in 1 2; do «rm -rf db»; eval 'cd ..'; done"),
    ("an mv before it", "«mv links/db x»; bash -c 'rm -rf x/f'"),
    ("a change before an mv", "«touch y»; bash -c 'mv links/db x'"),
    ("( ) around the mkdir", "«( :»; bash -c 'mkdir x'; «: )»; mv links/db x/"),
    ("a symlink put there before it", "touch y; «ln -sf {t}/new links/f»; bash -c 'ln -sf {t}/plain links/f'"),
    ("a write that was read with a value before",
     "rm -rf links; D='echo x > links/db/f'; bash -c \"$D\"; «bash -c \"echo x > links/db/f\"»"),
]


@pytest.mark.parametrize("label,command", HIDDEN_CASES, ids=[c[0] for c in HIDDEN_CASES])
def test_a_nested_command_behind_a_hidden_part(links_tree, label, command):
    command = command.format(t=links_tree)
    assert run_guard(bash(re.sub("«.*?»", ":", command), links_tree)) == (0, "", "")
    hidden = re.sub("«(.*?)»", lambda part: f"A=\"$(echo '\"')\"; {part[1]}; B=\"$(echo '\"')\"", command)
    code, _, err = run_guard(bash(hidden, links_tree))
    assert (code, "protected" in err or "read-only" in err or "in this call" in err) == (2, True), err


def test_a_deeply_nested_eval_is_checked(tree):
    # A nested command costs the guard two frames of Python's stack an eval, so 400 nested evals still get a full
    # check; with a third frame an eval they would run out of stack.
    code, _, err = run_guard(bash("eval " * 400 + f"rm -rf {tree}/db", tree))
    assert code == 2 and f"{tree}/db," in err, err


# A call that the guard cannot finish checking is blocked, each with a message of its own: one
# still being checked DEADLINE_SECONDS after the hook started, and one nested deeper than Python's stack allows.
def stand_in(name, path, seconds=10):
    """A prelude for run_with_deadline: os.<name> sleeps seconds before it reads path, as on a mount that hangs."""
    return "\n".join(["import os, time", f"real = os.{name}", "def stand_in(given, *rest, **options):",
                      f"    if str(given) == {str(path)!r}:", f"        time.sleep({seconds})",
                      "    return real(given, *rest, **options)", f"os.{name} = stand_in"])


def test_a_call_still_being_checked_at_the_deadline_is_blocked(tree):
    # With a deadline of 1 s: while the check waits in a step whose errors the guard takes (an os.scandir of
    # <t>/scratch in _run_outputs_below, whose except (OSError, ValueError) would take a TimeoutError), while the
    # hook waits for its input, and in an Edit check.
    edit = {"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(tree / "scratch/notes.txt")}}
    answers = run_all([
        lambda: run_with_deadline(bash(f"rm -rf {tree}/scratch", tree), prelude=stand_in("scandir", tree / "scratch")),
        lambda: run_with_deadline(None),
        lambda: run_with_deadline(edit, prelude=stand_in("path.realpath", tree / "scratch/notes.txt"))])
    assert answers == [(2, "", guard.DEADLINE_MESSAGE + "\n")] * 3
    assert guard.DEADLINE_MESSAGE == ("could not finish checking this command within 30 s: split it into smaller "
                                      "commands, or ask the user to run it")


# Objects whose finalizer sleeps 10 s, each dropped at once by drop(): a __del__, and a generator closed while it is
# suspended in a try, as pathlib's glob is in _holds_run_record.
FINALIZERS = {
    "__del__": ["class Slow:", "    def __del__(self):", "        time.sleep(10)", "def drop():", "    Slow()"],
    "a generator's close": ["def slow():", "    try:", "        yield", "    finally:", "        time.sleep(10)",
                            "def drop():", "    next(slow())"],
}


def finalizer_stand_in(name, path, finalizer):
    """A prelude for run_with_deadline: os.<name>, given path, first drops an object of FINALIZERS[finalizer]."""
    return "\n".join(["import os, time", *FINALIZERS[finalizer], f"real = os.{name}",
                      "def stand_in(given, *rest, **options):", f"    if str(given) == {str(path)!r}:", "        drop()",
                      "    return real(given, *rest, **options)", f"os.{name} = stand_in"])


def test_a_deadline_inside_a_finalizer_still_blocks(tree):
    # Python prints and drops an exception raised inside a finalizer, so an alarm that raised one there would be
    # lost ("Exception ignored in ...") and the check would go on without a deadline. The alarm writes the message
    # and ends the hook itself.
    command = bash(f"rm -rf {tree}/scratch", tree)
    answers = run_all([lambda finalizer=finalizer: run_with_deadline(
        command, prelude=finalizer_stand_in("scandir", tree / "scratch", finalizer)) for finalizer in FINALIZERS])
    assert answers == [(2, "", guard.DEADLINE_MESSAGE + "\n")] * len(FINALIZERS)


def test_a_call_that_the_deadline_does_not_end_fails_at_the_helpers_limit(tree):
    # run_with_deadline kills a call still running at its limit and fails the test, so that a
    # broken alarm cannot make a test wait out a whole check. Here no alarm is set (no setitimer, as on Windows): the
    # check hangs for 30 s, or the hook waits for input that never ends.
    no_alarm = "import signal\ndel signal.setitimer"

    def failure(payload, prelude):
        with pytest.raises(pytest.fail.Exception) as caught:
            run_with_deadline(payload, prelude=prelude, limit=1)
        return str(caught.value)

    messages = run_all([lambda: failure(bash(f"rm -rf {tree}/scratch", tree),
                                        no_alarm + "\n" + stand_in("scandir", tree / "scratch", 30)),
                        lambda: failure(None, no_alarm)])
    assert messages == ["the deadline did not end the call within 1 s, so it was killed"] * 2


def test_a_command_nested_too_deeply_is_blocked(tree):
    # Two frames an eval: 1,000 nested evals run out of Python's stack, which allowed the call (400 still get a full
    # check, see above). The delete at the end is harmless: the depth alone blocks.
    command = "eval " * 1000 + f"rm -rf {tree}/scratch/x"
    assert run_guard(bash(command, tree), "--cleanup-script", "clean_workdir.sh") == (2, "", guard.DEPTH_MESSAGE + "\n")
    assert guard.DEPTH_MESSAGE == ("could not finish checking this command, which nests too deeply: split it into "
                                   "smaller commands, or ask the user to run it")


# The forms that once took the guard past the hook's timeout, or that it had stopped blocking, kept as data. Each
# builder gives the command and the folder under <t> that it runs from. Each must be blocked. A form that the guard
# checks within a few seconds runs through the hook command; one that takes longer runs with a deadline of 1 s, and a
# smaller form of the same shape, through the hook command, pins what its check finds.
LEVEL = "cat <<A `true\nA\ntrue`\nx\nA\nbash -c {} `(` x `a'` y"  # a nested form with 12 readings a level
ROWS = {  # what comes after nested bodies: the command (@T for <t>), and the folder under <t>
    "10 brace words in an eval": ("eval 'echo " + " ".join(["{a,b}" * 9] * 10) + " `(` x'; rm -rf {x,../db}", "scratch"),
    "15 long groups in an eval": (
        "eval 'echo " + " ".join(["{" + ",".join("a" * 500) + "}"] * 15) + " `(` x'; rm -rf {x,../db}", "scratch"),
    "15 long groups in a bash -c": (
        "bash -c 'echo " + " ".join(["{" + ",".join("a" * 500) + "}"] * 15) + " `(` x'; rm -rf {x,../db}",
        "scratch"),
    "19 brace words, nested backticks": (
        "echo " + " ".join(["{a,b}" * 9] * 19) + "; echo `echo \\`a'\\`; rm -rf {x,../db}`", "scratch"),
    "mixed quotes, then mv": ("cp \"\\``&&$$))\\\\\"$((`#\" ]; mv @T/stage/b.txt @T/db/\nE", ""),
    "braces and a backtick, then cd": ("echo a \"${y}`\"{x,y}\\{x,y}`#\"; cd @T\nrm -rf db\nE", "scratch"),
}


def nested_shells(depth, level=LEVEL):
    inner = "echo `(` x"
    for _ in range(depth):
        inner = level.format(shlex.quote(inner))
    return inner


def bodies(depth):
    """A body fed to bash at each of depth levels, each after X="$(echo {a,b})"."""
    text = "true"
    for k in range(depth):
        text = 'X="$(echo {a,b})"\n' + f"bash <<'E{k}'\n{text}\nE{k}"
    return text


def form_quoted_words(t, words=39):
    """In a "$( )" inside bash -c, 39 brace words of 128 spellings each of <t>/scratch/big (1.8 KB)."""
    rm = "rm -rf " + " ".join(f"big/w{k}" + "{a,b}" * 7 + "/.." for k in range(words))
    return "bash -c 'echo \"$(" + rm + ")\"'; rm -rf " + f"{t}/db", "scratch"


def form_plain_words(t, words=39):
    """The same words unquoted, which every version reads as commands."""
    return "rm -rf " + " ".join(f"big/w{k}" + "{a,b}" * 7 + "/.." for k in range(words)) + f"; rm -rf {t}/db", "scratch"


def form_many_places(t, spellings=600):
    """From eight places (seven cds on the right of a |), 600 spellings of <t>/scratch/big (15 KB)."""
    hops = "".join(f"true | cd {t}/f{k}; " for k in range(1, 8))
    return hops + "".join(f"rm -rf ../scratch/big/s{k:04d}/..; " for k in range(spellings)) + f"rm -rf {t}/db/x", "f0"


def form_nest(t, depth=8):
    """Shells nested depth deep, with backtick triggers at each level (59 KB at depth 8)."""
    return "bash -c " + shlex.quote(nested_shells(depth)) + f"; rm -rf {t}/db", ""


def form_three_nests(t, depths=(7, 6, 6)):
    """Three such nests with "$(true)" at each level, in one bash -c (33 KB)."""
    level = LEVEL + ' "$(true)"'
    return "bash -c " + shlex.quote("\n".join(nested_shells(depth, level) for depth in depths)) + f"; rm -rf {t}/db", ""


def form_bodies(t, depth=19):
    """Bodies nested depth deep, then the delete."""
    return bodies(depth) + f"\nrm -rf {t}/db", ""


def form_row(t, row, depth=16):
    """Bodies nested depth deep, then a row of ROWS."""
    command, folder = ROWS[row]
    return bodies(depth) + "\n" + command.replace("@T", str(t)), folder


FAST_FORMS = [("quoted brace words", form_quoted_words), ("plain brace words", form_plain_words),
              ("many places", form_many_places)]
DEADLINE_FORMS = [("a nest at depth 7", lambda t: form_nest(t, 7)), ("a nest at depth 8", form_nest),
                  ("three nests", form_three_nests), ("nested bodies", form_bodies),
                  *((f"nested bodies, {row}", lambda t, row=row: form_row(t, row)) for row in ROWS)]
SMALL_FORMS = [("a nest at depth 3", lambda t: form_nest(t, 3)),
               ("three nests at depths 3, 2, 2", lambda t: form_three_nests(t, (3, 2, 2))),
               ("nested bodies at depth 2", lambda t: form_bodies(t, 2)),
               *((f"bodies at depth 2, {row}", lambda t, row=row: form_row(t, row, 2)) for row in ROWS)]


def test_slow_forms_that_the_guard_checks_in_seconds_are_blocked(tree):
    for k in range(2100):
        (tree / f"scratch/big/s{k:04d}").mkdir(parents=True)
    for k in range(8):
        (tree / f"f{k}").mkdir()
    for label, build in FAST_FORMS:
        command, folder = build(tree)
        code, _, err = run_guard(bash(command, tree / folder), "--cleanup-script", "clean_workdir.sh")
        assert code == 2 and f"{tree}/db" in err, (label, err)


def test_slow_forms_are_blocked_at_the_deadline(glob_tree):
    (glob_tree / "stage/b.txt").write_text("x\n")
    payloads = [bash(command, glob_tree / folder) for command, folder in (build(glob_tree) for _, build in DEADLINE_FORMS)]
    answers = run_all([lambda payload=payload: run_with_deadline(payload, "--cleanup-script", "clean_workdir.sh")
                       for payload in payloads])
    for (label, _), (code, _, err) in zip(DEADLINE_FORMS, answers, strict=True):
        assert code == 2 and (err == guard.DEADLINE_MESSAGE + "\n" or f"{glob_tree}/db," in err), (label, err)


@pytest.mark.parametrize("label,build", SMALL_FORMS, ids=[form[0] for form in SMALL_FORMS])
def test_small_forms_of_the_slow_shapes_are_blocked(glob_tree, label, build):
    (glob_tree / "stage/b.txt").write_text("x\n")
    command, folder = build(glob_tree)
    code, _, err = run_guard(bash(command, glob_tree / folder), "--cleanup-script", "clean_workdir.sh")
    assert code == 2 and f"{glob_tree}/db," in err, err


# Commands of a working day in a workflow repository, through the hook command: each is allowed. Each runs from a
# folder in the tree (cwd).
EVERYDAY_CASES = [
    ("git status", "git status", ""),
    ("git log", "git log --oneline -n 20", ""),
    ("git diff", "git diff -- config/config.yaml", ""),
    ("git clean -n", "git clean -nd", ""),
    ("a commit message in a here-document", "git commit -m \"$(cat <<'EOF'\nfix: x\n\nEOF\n)\"", ""),
    ("ls", "ls -la {t}/out_done", ""),
    ("du", "du -sh {t}/out_done {t}/out_failed", ""),
    ("find", "find {t}/out_failed -name '*.log' -newer {t}/out_done", ""),
    ("grep, then head", "grep -rn 'Error in rule' {t}/out_failed | head -n 20", ""),
    ("tail a status file", "tail -n 50 {t}/out_failed/bioflux/runs/20261116-090000-x/status.txt", ""),
    ("status.py", "python tools/status.py --output-dir {t}/out_done", ""),
    ("the dry run", "snakemake -n --cores 1 --configfile config/config.yaml", ""),
    ("conda env list", "conda env list", ""),
    ("screen -ls", "screen -ls", ""),
    ("a loop over the reads", "for f in {t}/reads/*.fq.gz; do zcat \"$f\" | head -n 4; done", ""),
    ("cd, then ls", "cd {t}/scratch && ls", ""),
    ("delete in scratch", "rm -rf {t}/scratch/tmp", ""),
    ("delete a relative path in scratch, then make it again", "rm -rf tmp && mkdir -p tmp", "scratch"),
    ("copy a database into scratch", "cp -r {t}/db/gtdb {t}/scratch/", ""),
    ("write a file in scratch", "echo done > {t}/scratch/note.txt", ""),
]


@pytest.mark.parametrize("label,command,cwd", EVERYDAY_CASES, ids=[c[0] for c in EVERYDAY_CASES])
def test_everyday_commands_are_allowed(tree, label, command, cwd):
    assert run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")[0] == 0


def test_possible_folders_are_bounded(tree):
    # Each cd on the right of a | keeps the folder from before it too; past CANDIDATE_LIMIT possible
    # folders, a relative target is blocked, an absolute one is still checked, and a sure absolute cd
    # starts again from one folder.
    hops = "".join(f"true | cd {tree}/f{k}; " for k in range(guard.CANDIDATE_LIMIT + 1))
    code, _, err = run_guard(bash(hops + "rm -rf x", tree / "scratch"))
    assert code == 2 and "cannot tell which folder" in err, err
    assert run_guard(bash(hops + f"rm -rf {tree}/scratch/x", tree / "scratch")) == (0, "", "")
    assert run_guard(bash(hops + f"cd {tree}/scratch; rm -rf x", tree / "scratch")) == (0, "", "")


def test_closed_compounds_finish_in_time(tree):
    # A compound command closed early (by a } in a case body) once made each
    # later case scan the whole stack (7.8 s for this 220 KB form).
    with in_few_seconds():
        run_guard(bash("{ " * 50000 + "case x in x) } ;; esac; " * 5000 + "rm -rf db", tree / "scratch"))


def test_names_read_with_values_leave_the_plain_reading_its_own(links_tree):
    # With its value, each cp $F reads the 250 names of big. The substitution in quotes makes a second reading, in which
    # the first cp needs them again: with fewer than 250 of NAMES_LIMIT left, big/* stays a pattern and it is blocked.
    (links_tree / "big").mkdir()
    for n in range(250):
        (links_tree / f"big/n{n}").write_text("")
    command = "cp big/* .; F='big/*'; " + "cp $F .; " * 8 + 'echo "$(date)"'
    assert run_guard(bash(command, links_tree)) == (0, "", "")


def test_pattern_folder_is_resolved_once_per_call(tmp_path, monkeypatch):
    # Once a folder's listing is spent, a further pattern in it must not resolve the folder's
    # symlinks again.
    (tmp_path / "big").mkdir()
    for k in range(guard.GLOB_LIMIT + 1):
        (tmp_path / f"big/n{k:03d}").write_text("")
    resolved = []
    real = guard._real
    monkeypatch.setattr(guard, "_real", lambda path: resolved.append(path) or real(path))
    budget = [guard.BRACE_WORK_LIMIT, guard.NAMES_LIMIT, {}]
    guard._targets("cp", ["-r", *(f"big/w{k}*" for k in range(50)), f"{tmp_path}/dest/"], str(tmp_path), budget)
    assert len(resolved) == 1


def test_run_records_are_read_again_each_call(tree):
    # Run records are read once a call (the disk does not change while the guard checks), not once
    # a process: a folder that becomes a run output is protected at the next call.
    command, roots = f"rm -rf {tree}/scratch/x", [tree / "db", tree / "reads"]
    assert guard.check_bash(command, tree, roots, []) is None
    record = tree / "scratch/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    assert guard.check_bash(command, tree, roots, []) is not None


def test_a_folder_is_searched_for_run_outputs_once_per_call(tree, monkeypatch):
    # The disk does not change while the guard checks, so the search of what a command deletes or moves is made
    # once a call for each folder (600 spellings of one big folder made 600 searches of it). A search that spends
    # a shared budget depends on what is left of it, so it is made each time. Both are made again at the next call.
    searched, read = [], []
    search, subfolders = guard._run_outputs_below, guard._subfolders
    monkeypatch.setattr(guard, "_run_outputs_below",
                        lambda folder, shared=None: searched.append((folder, shared is None)) or search(folder, shared))
    monkeypatch.setattr(guard, "_subfolders", lambda folder: read.append(folder) or subfolders(folder))
    roots, scratch = [tree / "db", tree / "reads"], str(tree / "scratch")
    command = "; ".join(f"rm -rf {tree}/scratch/s{k}/.." for k in range(5))  # five spellings of <t>/scratch
    for _ in range(2):
        read.clear()
        assert guard.check_bash(command, tree, roots, []) is None
        assert read == [scratch]
    (tree / "src").mkdir()
    (tree / "dest").mkdir()
    for name in ("n0", "n1"):
        (tree / "src" / name).write_text("")
        (tree / "dest" / name).symlink_to(tree / "scratch")
    for _ in range(2):
        searched.clear()
        assert guard.check_bash(f"cp -r {tree}/src/* {tree}/dest/", tree, roots, []) is None
        assert searched.count((scratch, False)) == 2


def test_cd_folders_are_looked_at_again_each_call(tree):
    # Whether bash can enter a folder is read once a call, not once a process: a folder made
    # between two calls is entered at the second.
    command, roots = f"cd {tree}/new; rm -rf db", [tree / "db", tree / "reads"]
    assert guard.check_bash(command, tree, roots, []) is not None
    (tree / "new").mkdir()
    assert guard.check_bash(command, tree, roots, []) is None


# A variable that the call itself sets to plain text is read with every value given to it before that point. The
# command is still checked as written too. Each runs from <t>/scratch and must name <t>/db.
VARIABLE_CASES = [
    ("$D/x", 'D={t}/db; rm -rf "$D/gtdb"'),
    ("${D:?}", 'D={t}/db; rm -rf "${{D:?}}/gtdb"'),
    ("${D:?text}", 'D={t}/db; rm -rf "${{D:?not set}}"/gtdb'),
    ("${D:-other}", 'D={t}/db; rm -rf "${{D:-/tmp/x}}/gtdb"'),
    ("a letter after the closing quote", 'D={t}/; rm -rf "$D"db/gtdb'),
    ("a letter after an opening quote", 'D={t}/; rm -rf $D"db/gtdb"'),
    ("another quoted text after it", "D={t}/; rm -rf \"$D\"'db/gtdb'"),
    ("a _ after the closing quote", 'P={t}/db/f; echo x > "$P"_new.txt'),
    ("a digit after the closing quote, in a value", 'P={t}/db/f; Q="$P"2; mv "$Q" .'),
    ("a letter after the closing quote, in $( )", 'D={t}/; echo "$(rm -rf "$D"db/gtdb)"'),
    ("a value made from another", "R={t}; D=$R/db; rm -rf $D/gtdb"),
    ("export", "export D={t}/db && rm -rf $D/gtdb"),
    ("local in a function", "f() {{ local D={t}/db; rm -rf $D/gtdb; }}; f"),
    ("+=", "D={t}; D+=/db; rm -rf $D/gtdb"),
    ("+= after an empty value", 'D=""; D+="{t}/db"; rm -rf "$D"'),
    ("+= without a value before", "D+={t}/db; rm -rf $D"),
    ("set twice, the second counts", "D={t}/scratch; D={t}/db; rm -rf $D/gtdb"),
    ("set twice, the first is kept", "D={t}/db; true && D={t}/scratch; rm -rf $D/gtdb"),
    ("set in a branch that may not run", "D={t}/scratch; if [ -n \"$X\" ]; then D={t}/db; fi; rm -rf $D/gtdb"),
    ("a relative value", "D=../db; rm -rf $D/gtdb"),
    ("a value with a blank", 'D="{t}/db/my folder"; rm -rf "$D"'),
    ("a loop over a pattern", 'for f in {t}/db/*.tmp; do rm "$f"; done'),
    ("a loop over names", 'for d in scratch db; do rm -rf "{t}/$d"; done'),
    ("a loop over a list in a variable", 'L="scratch db"; for d in $L; do rm -rf {t}/$d; done'),
    ("bash -c, double quotes", 'D={t}/db; bash -c "rm -rf $D/gtdb"'),
    ("bash -c, single quotes", "export D={t}/db; bash -c 'rm -rf $D/gtdb'"),
    ("set before bash -c", "D={t}/db bash -c 'rm -rf $D/gtdb'"),
    ("set by env", "env D={t}/db bash -c 'rm -rf $D/gtdb'"),
    ("a here-document read by bash", "D={t}/db; bash <<EOF\nrm -rf $D/gtdb\nEOF"),
    ("inside $( )", "D={t}/db; x=$(rm -rf $D/gtdb)"),
    ("inside \"$( )\"", 'D={t}/db; echo "$(rm -rf "$D/gtdb")"'),
    ("the command in a variable", 'RM="rm -rf"; $RM {t}/db/gtdb'),
    ("the command in a variable, in a loop", 'RM="rm -rf"; for i in gtdb; do $RM {t}/db/$i; done'),
    ("the command in a variable, after then", 'RM="rm -rf"; if true; then $RM {t}/db/gtdb; fi'),
    ("the command in a variable, after {", 'RM="rm -rf"; {{ $RM {t}/db/gtdb; }}'),
    ("the command in a variable, after !", 'RM="rm -rf"; ! $RM {t}/db/gtdb'),
    ("the command in a variable, after X=1", 'RM="rm -rf"; X=1 $RM {t}/db/gtdb'),
    ("the command in a variable, after nice", 'RM="rm -rf"; nice $RM {t}/db/gtdb'),
    ("the command in a variable, after timeout", 'RM="rm -rf"; timeout 5 $RM {t}/db/gtdb'),
    ("the command after a value with a variable and a blank", 'D={t}/db; M="$D done" rm -rf "$D"'),
    ("eval of a variable", "C='rm -rf {t}/db/gtdb'; eval \"$C\""),
    ("set in eval", "eval 'D={t}/db'; rm -rf $D/gtdb"),
    ("cd, then a relative path", 'D={t}/db; cd "$D" && rm -rf gtdb'),
    ("cd into the folder above", 'D={t}; cd "$D" && rm -rf db'),
    ("cd in bash -c", "D={t}/db; bash -c \"cd $D && rm -rf gtdb\""),
    ("pushd", "D={t}/db; pushd $D; rm -rf gtdb"),
    ("sudo -D", "D={t}/db; sudo -D $D rm -rf gtdb"),
    ("a redirection", "D={t}/db; echo x > $D/a.txt"),
    ("sed -i", "D={t}/db; sed -i s/a/b/ $D/a.txt"),
    ("a brace group", "D={t}; rm -rf $D/{{x,db}}"),
]


@pytest.mark.parametrize("label,command", VARIABLE_CASES, ids=[c[0] for c in VARIABLE_CASES])
def test_a_variable_set_in_the_call_is_read(tree, label, command):
    code, _, err = run_guard(bash(command.format(t=tree), tree / "scratch"))
    assert code == 2 and f"{tree}/db," in err, err


# The value that is blocked can be an old one, so the message says once what to do then. Each runs from <t>/scratch.
VALUE_NOTE_CASES = [
    ("an old value", 'D={t}/db/gtdb; D={t}/scratch/x; rm -rf "$D"', 1),
    ("not at the start of the path", 'd=db; d=scratch; rm -rf "{t}/$d"', 1),
    ("a redirection", "D={t}/db; D=.; echo x > $D/a.txt", 1),
    ("in bash -c", 'D={t}/db; D=.; bash -c "rm -rf $D/x"', 1),
    ("in eval", 'D={t}/db; D=.; eval "rm -rf $D/x"', 1),
    ("a value that starts with a variable", "D=$BIOFLUX_CONFIG_DIR/../db; rm -rf $D/x", 1),
    ("a copy onto a protected place", "D={t}; D=.; cp -r new/db $D", 1),
    ("a copy of a folder that holds the same name", "D={t}; D=.; cp -r new/. $D", 1),
    ("the path itself, beside a variable", 'D={t}/scratch; rm -rf "$D/x" {t}/db/x', 0),
]


@pytest.mark.parametrize("label,command,times", VALUE_NOTE_CASES, ids=[c[0] for c in VALUE_NOTE_CASES])
def test_a_block_for_a_value_set_in_the_call_tells_the_way_out(tree, label, command, times):
    (tree / "scratch/new/db/gtdb").mkdir(parents=True)
    code, _, err = run_guard(bash(command.format(t=tree), tree / "scratch"))
    assert (code, err.count(guard.VARIABLE_NOTE)) == (2, times), err
    if times:
        after = err.split(guard.VARIABLE_NOTE)[1]
        assert after.startswith(("Do not try another way.", "Use a new folder")), err


# A loop over a pattern that copies into the folder of db, run from <t>: what lands there is read from the disk. names
# holds a folder db with gtdb/f in it.
LOOP_COPY_CASES = [
    ("cp", 'for f in new/*; do cp "$f" .; done', False),
    ("cp by the whole path", 'for f in {t}/new/*; do cp -v "$f" {t}/; done', False),
    ("mv", 'for f in new/*; do mv "$f" .; done', False),
    ("rsync", 'for f in new/*; do rsync -a "$f" .; done', False),
    ("install", 'for f in new/*; do install -m 644 "$f" .; done', False),
    ("folders, of which there are none", 'for d in new/*/; do cp -r "$d" .; done', False),
    ("the pattern in part of the path", "for f in f*; do cp new/$f .; done", False),
    ("after another command", 'ls new; for f in new/*; do mv "$f" .; done', False),
    ("from a folder that the call makes", 'mkdir out; touch out/a; for f in out/*; do cp "$f" .; done', False),
    ("into a folder that the call makes", 'mkdir -p run/a && cd run/a && for f in ../../new/*; do cp "$f" .; done',
     False),
    ("a folder of its name", 'for d in names/*; do cp -r "$d" .; done', True),
    ("a folder of its name, rsync", 'for d in names/*; do rsync -a "$d" .; done', True),
    ("a folder of its name, mv", 'for d in names/*; do mv "$d" .; done', True),
    ("its own name in part of the path", "for d in d*; do cp -r names/$d .; done", True),
    ("into each folder", 'for d in */; do cp new/f "$d"; done', True),
    ("onto a symlink", 'for f in new/*; do cp "$f" links/; done', True),
    ("onto symlinks, from a folder that the call makes",
     'mkdir out; cp new/f out/; for f in out/*; do cp "$f" links/; done', True),
    ("away", 'for d in *; do mv "$d" scratch/; done', True),
]


@pytest.mark.parametrize("label,command,blocked", LOOP_COPY_CASES, ids=[c[0] for c in LOOP_COPY_CASES])
def test_a_loop_that_copies_into_the_folder_of_db(links_tree, label, command, blocked):
    (links_tree / "names/db/gtdb").mkdir(parents=True)
    (links_tree / "names/db/gtdb/f").write_text("y\n")
    code, _, err = run_guard(bash(command.format(t=links_tree), links_tree))
    assert (code, f"{links_tree}/db" in err) == ((2, True) if blocked else (0, False)), err


# Each runs from <t>/scratch and must pass silently.
HARMLESS_VARIABLE_CASES = [
    ("a delete in scratch", 'D={t}/scratch/x; rm -rf "$D"'),
    ("only read", "D={t}/db; ls $D > {t}/scratch/list.txt; cp $D/a.txt {t}/scratch/"),
    ("cd into scratch", 'D={t}/scratch; cd "$D" && rm -rf x'),
    ("a loop that reads", 'for f in {t}/reads/*.gz; do zcat "$f" > "{t}/scratch/$(basename "$f").txt"; done'),
    ("the name without $", "D={t}/db; rm -rf {t}/scratch/D"),
    ("another variable whose name starts the same", "D={t}/db; rm -rf {t}/scratch/$DIR"),
    ("another variable whose name starts the same, in quotes", 'D={t}/db; DIR=x; rm -rf "$DIR"'),
    ("a name in single quotes", "D={t}/db; rm -rf '$D'x"),
    ("set after the delete", 'D=x; rm -rf "$D"; D={t}/db; n="$(ls $D | wc -l)"'),
    ("a loop with cd over more folders than are followed, then a write",
     "for s in s1 s2 s3 s4 s5 s6 s7 s8 s9; do cd $s; echo x > log; cd ..; done; cat log > all.txt"),
    ("cd to three variables, then a write", "A=/x/a; B=/x/b; C=/x/c; cd $A; cd $B; cd $C; echo x > log"),
]


@pytest.mark.parametrize("label,command", HARMLESS_VARIABLE_CASES, ids=[c[0] for c in HARMLESS_VARIABLE_CASES])
def test_a_variable_that_leads_to_no_protected_place_is_allowed(tree, label, command):
    assert run_guard(bash(command.format(t=tree), tree / "scratch")) == (0, "", "")


# $PWD is the folder that bash is in by then, not the hook's own: that one is <t>/scratch here. Each runs from there.
PWD_CASES = [
    ("after a cd", 'cd {t}/db && rm -rf "$PWD/gtdb"'),
    ("${PWD}", "cd {t}/db; rm -rf ${{PWD}}/gtdb"),
    ("${PWD:?}", 'cd {t}/db; rm -rf "${{PWD:?}}/gtdb"'),
    ("the folder itself", "cd {t}/db && rm -rf $PWD"),
    ("a cd that is not sure", "false || cd {t}/db; rm -rf $PWD/gtdb"),
    ("a cd with $PWD", "cd {t}; cd $PWD/db && rm -rf gtdb"),
    ("a redirection", "cd {t}/db; echo x > $PWD/a.txt"),
    ("the destination of a copy", "cd {t}/db; cp {t}/scratch/a.txt $PWD/"),
    ("git -C", "cd {t}; git -C $PWD/db clean -fd"),
    ("a brace group", "cd {t}; rm -rf $PWD/{{x,db}}"),
    ("kept in a variable, then a cd", 'cd {t}/db; HERE=$PWD; cd {t}/scratch; rm -rf "$HERE/gtdb"'),
    ("a loop over a pattern", "cd {t}/db; for f in $PWD/*.tmp; do rm $f; done"),
    ("filled in before bash -c moves", 'cd {t}/db; bash -c "cd {t}/scratch; rm -rf $PWD/gtdb"'),
    ("bash -c, single quotes", "bash -c 'cd {t}/db; rm -rf $PWD/gtdb'"),
    ("filled in before eval moves", 'cd {t}/db; eval "cd {t}/scratch; rm -rf $PWD/gtdb"'),
    ("a here-document read by bash", "cd {t}/db; bash <<EOF\ncd {t}/scratch; rm -rf $PWD/gtdb\nEOF"),
    ("env -C moves after $PWD is filled in", "cd {t}/db; env -C {t}/scratch rm -rf $PWD/gtdb"),
    ("env -C with $PWD", "cd {t}; env -C $PWD/db rm -rf gtdb"),
    ("back with cd -", "cd {t}; cd -; rm -rf $PWD/../db"),
    ("back with cd - and a cd after it", "cd {t}; cd -; cd {t}/db; rm -rf $PWD/gtdb"),
    ("back with a substitution", 'cd {t}; cd "$(git rev-parse --show-toplevel)"; rm -rf $PWD/../db'),
    ("back with $OLDPWD", 'cd {t}; cd "$OLDPWD"; rm -rf $PWD/../db'),
    ("set by the call, then a cd", "PWD=/x; cd {t}/db; rm -rf $PWD/gtdb"),
    ("set by the call", "PWD={t}/db; rm -rf $PWD/gtdb"),
]


@pytest.mark.parametrize("label,command", PWD_CASES, ids=[c[0] for c in PWD_CASES])
def test_pwd_is_the_folder_that_bash_is_in(tree, monkeypatch, label, command):
    monkeypatch.setenv("PWD", str(tree / "scratch"))
    code, _, err = run_guard(bash(command.format(t=tree), tree / "scratch"))
    assert code == 2 and f"{tree}/db," in err, err


# Ways back into <t>/db, where the call starts, that the guard does not follow: $PWD is read as the hook's own too.
PWD_BACK_CASES = [
    ("cd -", "cd {t}/scratch; cd -; rm -rf $PWD/gtdb"),
    ("cd -, then kept in a variable", "cd {t}/scratch; cd -; H=$PWD; rm -rf $H/gtdb"),
    ("cd -, then a loop over a pattern", "cd {t}/scratch; cd -; for f in $PWD/*; do rm -rf $f; done"),
    ("cd -, the command in a variable", 'RM="rm -rf"; cd {t}/scratch; cd -; $RM $PWD/gtdb'),
    ("a function called later", "cd {t}/scratch; f(){{ rm -rf $PWD/gtdb; }}; cd {t}/db; f"),
    ("a function that goes back", "cd {t}/scratch; g(){{ cd {t}/db; }}; cd {t}/scratch; g; rm -rf $PWD/gtdb"),
    ("the next round of a loop", "cd {t}/scratch; for i in 1 2; do rm -rf $PWD/gtdb; cd {t}/db; done"),
    ("CDPATH", "cd {t}/scratch; CDPATH={t}; cd db; rm -rf $PWD/gtdb"),
    ("eval of a variable", 'cd {t}/scratch; C="cd {t}/db"; eval "$C"; rm -rf $PWD/gtdb'),
    ("a sourced file", "cd {t}/scratch; . ./back.sh; rm -rf $PWD/gtdb"),
    ("set by a substitution", "cd {t}/scratch; PWD=$(echo {t}/db); rm -rf $PWD/gtdb"),
]


@pytest.mark.parametrize("label,command", PWD_BACK_CASES, ids=[c[0] for c in PWD_BACK_CASES])
def test_pwd_is_read_as_the_folder_of_the_hook_too(tree, monkeypatch, label, command):
    monkeypatch.setenv("PWD", str(tree / "db"))
    code, _, err = run_guard(bash(command.format(t=tree), tree / "db"))
    assert code == 2 and f"{tree}/db," in err, err


# The hook's $PWD is <t>/db, the call runs from <t>/scratch. The guard cannot rule out every way back into the folder
# of the hook, so a harmless call that uses $PWD elsewhere is blocked while that folder is a protected one.
LEFT_PWD_CASES = [
    ("after a cd", 'cd {t}/scratch && rm -rf "$PWD/x"'),
    ("without a cd", "rm -rf $PWD/x; echo x > ${{PWD}}/log"),
    ("env -C", "env -C {t}/db rm -rf $PWD/x"),
    ("bash -c", 'bash -c "cd {t}/scratch; rm -rf $PWD/x"'),
]


@pytest.mark.parametrize("label,command", LEFT_PWD_CASES, ids=[c[0] for c in LEFT_PWD_CASES])
def test_pwd_of_the_hook_in_a_protected_place_blocks(tree, monkeypatch, label, command):
    monkeypatch.setenv("PWD", str(tree / "db"))
    code, _, err = run_guard(bash(command.format(t=tree), tree / "scratch"))
    assert code == 2 and f"{tree}/db," in err, err
    monkeypatch.setenv("PWD", str(tree / "scratch"))
    assert run_guard(bash(command.format(t=tree), tree / "scratch")) == (0, "", "")


def test_a_variable_whose_name_starts_with_pwd_is_another_one(tree, monkeypatch):
    monkeypatch.setenv("PWD", str(tree / "db"))
    assert run_guard(bash(f"cd {tree}/db; ls; rm -rf {tree}/scratch/$PWDX", tree / "scratch")) == (0, "", "")


def test_pwd_in_a_folder_that_the_guard_cannot_tell(tree):
    moves = "; ".join(f"cd x{n} || true" for n in range(9))
    code, _, err = run_guard(bash(f"{moves}; rm -rf $PWD/x", tree / "scratch"))
    assert code == 2 and "cannot tell which folder" in err, err


def test_the_values_of_a_variable_are_bounded(tree):
    # The newest VALUES_LIMIT values of a variable are read, and at most CHOICES_LIMIT choices of values for a
    # command. A value that doubles, and a long one used many times, must not fill the memory.
    count = guard.VALUES_LIMIT
    names = [f"x{n}" for n in range(count - 1)]
    for words, blocked in ((["db", *names], True), ([*names, "y", "db"], True), (["db", *names, "y"], False)):
        command = f"for d in {' '.join(words)}; do rm -rf {tree}/$d; done"
        assert (run_guard(bash(command, tree / "scratch"))[0] == 2) is blocked, words
    values: dict = {}
    left = [guard.FILLED_COMMANDS]
    for name in "AB":
        guard._set_values([], ["for", name, "in", *names, "y", "z"], values, left)
    assert [len(known) for known in values.values()] == [count, count]
    made = [words[0] for words in guard._filled(["$A$B"], values, left)]
    assert len(made) == len(set(made)) == guard.CHOICES_LIMIT
    with in_few_seconds():
        code, _, err = run_guard(bash("D=aa; " + "D=$D$D; " * 28 + f"rm -rf {tree}/db", tree / "scratch"))
        assert code == 2 and f"{tree}/db" in err, err
        assert run_guard(bash(f"D={'a' * 50000}; rm -rf x{'$D' * 10000}", tree / "scratch")) == (0, "", "")


def test_the_newest_value_is_read_first(tree):
    # Of more values, or more choices of values, than are read, those that bash uses now are among them.
    many, some = (" ".join(f"s{n}" for n in range(count)) for count in (63, 39))
    more = " ".join(f"s{n}" for n in range(guard.VALUES_LIMIT + 6))
    start = f"D={tree}/scratch; ls $D; D={tree}/db; "
    for command in (start + f'for s in {many} gtdb; do rm -r "$D/$s"; done',
                    start + f'for s in gtdb {some}; do for t in a b; do rm -r "$D/$s/$t"; done; done',
                    f"D={tree}/db; " + start + f'for s in {many} gtdb; do rm -r "$D/$s"; done',
                    start + f'E=$D/gtdb; for s in {many} s63; do rm -r "$E/$s"; done',
                    f'for s in {more}; do ls $s; done; s={tree}/db; rm -rf "$s/x"'):
        code, _, err = run_guard(bash(command, tree / "scratch"))
        assert code == 2 and f"{tree}/db," in err, command


def test_the_choices_of_nested_loops_are_read_whole(tree):
    # Every value of each variable is read at least once, and four folders with 64 names in every pair.
    names, t = " ".join(f"s{n}" for n in range(guard.VALUES_LIMIT)), str(tree)
    pairs = " ".join(f"s{n}" for n in range(guard.VALUES_LIMIT - 1))
    remove = 'rm -r "$D/$s"'
    for command in (f"for D in {t}/db {t}/scratch; do for s in {names}; do {remove}; done; done",
                    f"for D in {t}/scratch {t}/db; do for s in {names}; do {remove}; done; done",
                    f"for s in {names}; do for D in {t}/db {t}/scratch; do {remove}; done; done",
                    f"for s in {names}; do for D in {t}/scratch {t}/db; do {remove}; done; done",
                    f"for D in {t}/scratch {t}; do for s in {pairs} db; do {remove}; done; done",
                    f"for D in {t} {t}/scratch; do for s in db {pairs}; do {remove}; done; done",
                    f"for D in {t} {t}/a {t}/b {t}/c; do for s in db {pairs}; do {remove}; done; done"):
        code, _, err = run_guard(bash(command, tree / "scratch"))
        assert code == 2 and f"{tree}/db," in err, command
    values = {"A": tuple("abc"), "B": tuple("xyzw")}
    made = [words[0] for words in guard._filled(["$A$B"], values, [guard.FILLED_COMMANDS])]
    assert made[:4] == ["cw", "bz", "ay", "cx"] and len(made) == len(set(made)) == 12


def test_the_commands_read_with_values_are_bounded_for_the_whole_call(tree, monkeypatch):
    # Each nested shell multiplies the values of a variable that is set from itself. After FILLED_COMMANDS commands
    # each later one is read once more, with the newest values. Counted, not timed.
    made = []
    filled = guard._filled

    def counted(*args):
        for words in filled(*args):
            made.append(words)
            yield words

    monkeypatch.setattr(guard, "_filled", counted)
    roots = [tree / "db"]
    nested = ("export PATH=/a/bin:$PATH; bash -c \"export PATH=/b/bin:$PATH; "
              "bash -c 'export PATH=/c/bin:$PATH; ls'\"")
    loops = ("for s in " + " ".join(f"s{n}" for n in range(64)) + "; do\n"
             + "\n".join(f"tool{n} $s > out/$s.{n}" for n in range(300)) + "\ndone")
    for command in (nested, loops):
        made.clear()
        assert guard.check_bash(command, tree / "scratch", roots, []) is None
        assert guard.FILLED_COMMANDS <= len(made) < 1.5 * guard.FILLED_COMMANDS, command[:80]
        assert guard.check_bash(f"{command}\nrm -rf {tree}/db", tree / "scratch", roots, []) is not None
        value = f"{command}\nD={tree}/scratch; ls $D; D={tree}/db; rm -rf $D"
        assert guard.check_bash(value, tree / "scratch", roots, []) is not None
    made.clear()
    assert guard.check_bash(f"D={tree}/db; rm -rf $D", tree / "scratch", roots, []) is not None  # a new call: a new count
    assert made


def test_values_take_nothing_from_the_brace_budget(tree):
    # The words that a brace group makes with the values are not counted: the group after them is still read as its
    # words. The fallback would read it as a pattern and block it.
    group = "{" + ",".join(["$D"] * 200) + "}"
    command = f"for D in {' '.join(f'x{n}' for n in range(64))}; do rm -rf {group}; done; rm -rf {tree}/{{x,y}}"
    assert run_guard(bash(command, tree / "scratch")) == (0, "", "")


def test_a_nested_command_is_checked_again_once_a_value_is_known(tree):
    # The plain reading pairs the " inside '"' with the one before it and reads D=<t>/db as quoted text; the
    # reading with substitute reads it as bash does. Its bash -c is checked again there, not taken from the plain one.
    command = f"A=\"$(echo '\"')\"; D={tree}/db; B=\"$(echo '\"')\"; bash -c 'rm -rf $D/gtdb'"
    code, _, err = run_guard(bash(command, tree / "scratch"))
    assert code == 2 and f"{tree}/db," in err, err


def test_guard_stays_python38_compatible():
    source = GUARD.read_text()
    ast.parse(source, feature_version=(3, 8))
    for name in ("is_relative_to", "removeprefix", "removesuffix", "functools.cache", "import yaml"):
        assert name not in source
