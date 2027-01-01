# bioflux-agent-template 0.3.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Claude Code hook that keeps databases, inputs and run outputs read-only.

    guard.py [--cleanup-script NAME]... [--config-reminder] [--check-command COMMAND]    (hook JSON on stdin)

PreToolUse on Bash blocks:
- a clean-up script run with --run;
- snakemake, python -m snakemake or launch.py with --delete-all-output or --delete-temp-output;
- rm, rmdir, unlink, shred, find -delete or -exec (-execdir) with one of these four,
  rsync --delete*, the sources of mv and of rsync --remove-source-files, when a target is
  inside a protected place or contains one;
- in the same way, what tar --remove-files and zip -m pack, the files of rename (not with -n), and the
  folder or paths of git clean (not with -n), git stash -u and git stash -a. A run output that git
  ignores counts too, although git clean without -x and git stash -u leave it. With zip -r (without -y),
  tar -h, gzip -rf and a find that deletes with -L or -follow, which go on behind symlinks, also when a
  symlink in the folder leads to a folder in a protected place or to one that contains one;
- truncate, the destinations of mv, cp, install, ln and rsync (and, for a folder destination,
  where each source lands in it), the files of tee, dd of=, and of the redirections >, >>, >|,
  &>, <> and >&FILE, when the target is inside a protected place;
- a copy by cp of a folder, when a file directly in it lands on a symlink that leads into a
  protected place (cp writes through it, but not with --remove-destination, -n, -s or -l, and not where
  it copies a symlink as one: -r, -a, -d, -P);
- a copy by cp, install, mv or rsync into a folder that holds a protected place, when the
  source holds the same path below it or cannot be inspected (it does not exist yet, cannot be
  read, is on another machine, or is a pattern that stays one); with cp -T,
  --no-target-directory, src/. or rsync's src/, the source lands in the destination itself.
  A pattern in the last part of a copy's source is read as the names that bash could match
  there under any glob options (any case, dot files too), where the kernel finds them (.. after
  a symlink goes up from its target), but only after a plain chain: nothing before the copy in
  the call but cd, pushd and popd written plainly and joined by ;, && or newlines, each of them
  sure. A cd, pushd or popd is sure when bash runs it in the shell itself, as the builtin (the
  call defines no function of that name before it), with no option that bash may refuse (only
  -L, -P and -- for cd and -- for pushd and popd count as known), with no redirection that can
  fail (only a write to /dev/null and a copy of descriptor 0, 1 or 2, as in 2>&1, count as safe,
  on a descriptor from 0 to 9: not <FILE, <>, a here-document, a here-string, >&7, >&- or
  2000>/dev/null), and into a folder that it names outright (not -, -n, +N, a substitution or a
  pattern; variables are read from the hook's own environment), that exists and that the user
  can enter (search permission). Both refer to the path as written, joined to the current folder
  and not shortened, because bash walks it that way: it refuses cd missing/../x although x
  exists. Without -P the folder must also be where bash's own shortening leads (each a/.. dropped,
  a being a folder), and with -P it must be the same with symlinks resolved, or no names are
  read. Anything else before the copy (a |, |&, &, ||, ( ), substitution, compound command, time,
  ! or function) keeps it a pattern, as does a loop or a function around it, holding **,
  matching nothing, a folder of more than GLOB_LIMIT names, a call that has compared NAMES_LIMIT
  names, starting with a dot or holding a [:class:], or a match that holds a glob character. An
  rsync operand on another machine (HOST:PATH, HOST::PATH, rsync://...) is no local path,
  and rsync -n (--dry-run) changes nothing, so it is allowed;
- the files that gzip, gunzip, pigz, unpigz, bgzip, xz, unxz, bzip2, bunzip2, zstd and unzstd
  rewrite (not with -c, -t or -l, which only read, nor when -o FILE keeps them: bgzip, and zstd
  and unzstd without --rm) and the FILE of -o, the files of sed -i, the folder tar -x and unzip
  extract into (-C or -d, else the working folder), and what wget (-O, -P, else the working
  folder) and curl (-o, and -O into the working folder) download, when inside a protected place.
Brace groups are expanded as bash does. Wrappers (nice, nohup, time, timeout, stdbuf,
command, builtin, sudo, env, exec, ionice, setsid, screen, conda run, mamba run, micromamba run), eval,
sh/bash/zsh/dash/ksh -c, command substitutions ($( ), `...`, <( ) and >( ), and the $( ) and
`...` inside double quotes), and here-documents read by a shell are looked through. Where the
guard cannot tell how bash reads a `...` (a quote, ( , $( or case is left open inside it, a )
inside it closes nothing opened there, or a << stands before one that spans lines), the call is
checked under each reading and blocked when any of them blocks it, so a harmless call of these
kinds may be blocked; a call with a $( ) or `...` inside double quotes is also read with that
text as quoted text. cd, pushd and popd are followed in text
order, and a relative path is checked from every folder that bash may be in by then. A call that
names $PWD is checked twice: with $PWD as each of these folders (in a text for eval or a new shell also as
the folder from before the text, as bash fills it in there unless single quotes keep it), and with the
hook's own $PWD and what the call itself gives it, since bash can come back to where the call starts in a
way that the guard does not follow. Either blocks, so a harmless call that uses $PWD after it has left a
protected folder is blocked. Where bash may run a cd in a subshell (it is piped, on either side of
the |, or run after &, or it is
inside a compound command ({ }, if, while, until, for, select, case) that is) or the cd is not
sure in the sense above (also: after ||, after a command before && that may fail, through a
wrapper, in a branch, loop body, case body or function body, where name() defines a function),
the folder from before it stays possible too. So it does after a compound command whose closer
(}, fi, done, esac) has a redirection that can fail, as in { cd x; } <file: bash then skips the
whole compound. The files that a closer's redirections write are checked from the folders before
the compound too: bash opens them before it runs ({ cd x; } >f writes f in the folder bash was in
before x). cd -P is followed both to the folder as written and to the one with symlinks
resolved; after one that is sure, the folder from before it is dropped. A cd without -P whose
shortened folder is missing or cannot be entered is also followed to the physical folder, when
bash can walk the path as written (cd link/../x). Past CANDIDATE_LIMIT possible folders, a
relative path that a command deletes or writes is blocked, until a cd into an absolute folder.
A cd inside ( ) or a command substitution stays there. PreToolUse on Edit and Write blocks a
file_path inside a protected place. PostToolUse with --config-reminder reminds the session to
run the dry run after an edit of a .yaml or .yml file. The reminder names snakemake -n, or
--check-command's COMMAND with the edited file's path in place of {file}, replaced as plain text;
a COMMAND without {file} is ignored.

Protected places: the protected_roots in machine.json (in $BIOFLUX_CONFIG_DIR, default
~/.config/bioflux), and every run output folder, that is a folder holding a run record
(bioflux/runs/*/status.txt), whatever the run's state: running, failed or finished. Paths are
compared both as written and with symlinks resolved. A pattern is also followed through the
symlinks that it matches (rm -rf links/*/x); a symlink that is itself the last match counts for a
command that writes through it (truncate, tee, cp, shred ...) and for one ending in / (rm -rf links/*/),
not for rm, find, mv, install, ln and rsync, which remove or replace the link. A symlink named outright is
not followed either where the program only removes, renames or replaces it: rm, unlink, mv, rename, git
clean, git stash -u, tar --remove-files, zip -m, the name at which ln, mv and cp --remove-destination put
something (not with -b, --backup, -S or --exchange, which keep the old one under a new name), and the files of
sed -i (not with a suffix or --follow-symlinks), gzip, xz, bzip2 and zstd. It is followed with a / after it, and
as a folder that something is moved or linked into; and it is protected itself inside a protected place, as a
protected root, and when the path of one goes through it. What a command deletes or moves is searched for run
outputs to the end, however large, up to the deadline.

Every command is judged by the disk as it is before the call. So the name of a symlink into a protected place
still counts as that symlink after a command of the same call that removes or replaces it: rm links/db && ln -s
../new links/db is blocked, while ln -sfn ../new links/db passes, and so does a call for each of the two. For the
same reason a call may not remove or replace what its own ln, mv or cp has put at such a name before. A call
that moves such a symlink to a new name (mv links/db old/) must change nothing else, as the disk does not show
the new name yet: beside the mv only the commands in QUIET may stand, which change no file, and a mkdir before
it that surely runs, and once (not in ( ), a loop, a pipeline or the background). What a pattern, a variable's
value or a cp -r reaches below something that the call has deleted or moved away by then (with rm, unlink, mv or
git clean, not find, xargs or rsync --delete) counts as gone (rm -rf links/*; cp new/* links/), unless the call
also removes, renames or replaces such a symlink by its name.

A relative name can be such a symlink in one folder and the place itself in another (links/db and db). So it is
followed after all where the guard cannot tell which folder bash is in: after cd -, cd "$(...)", cd run* and the
like, up to a sure cd with a whole path, and behind an unknown $X/.. in the path. And a loop or a function runs
its commands again, so there such a name is also checked from every folder that a cd in the loop, or after the
start of the function, leads to; and from those above, when that cd goes up. cd links; for s in a b; do cd $s; rm
-f db; cd ..; done is blocked: where cd a fails, the second rm runs in the folder above links. A cd into a folder
that the call has removed or moved away fails too, unless the call has made it again: from there on such a name is
also checked from the folders that bash was in before.

Exit 0 allows the call; exit 2 blocks it, and stderr tells Claude why. A call that the guard
cannot finish checking is blocked too, with a message that asks Claude to split it or to ask
the user: one still being checked DEADLINE_SECONDS (30 s) after the hook started, and one
nested deeper than Python's stack allows (several hundred levels of eval or bash -c). At the
deadline an alarm writes that message and ends the hook with exit 2 itself, whatever the
check is doing. A problem with the hook's own input allows the call, with at most one
"guard:" line on stderr, and so does any other error inside the guard. When machine.json is there
but cannot be used, only the run outputs are protected, and each call that is allowed says so on
stdout ("systemMessage"), which Claude Code shows to the user. The guard is
pattern-based and best effort: a second line of defence behind scripts that never delete
and the user's approval steps, not a shell parser.

Not covered, so never count on the guard alone:
- interpreters: code given inline (python -c, perl -e, Rscript -e) or in a script file;
- ssh, or anything else that runs a command on another machine;
- xargs, which takes its targets from stdin;
- a command given to tmux, srun, sbatch --wrap, flock, parallel, docker run or screen -X stuff;
- git rm, git checkout, git restore, git reset --hard and git worktree remove, and git clean through an
  alias or git submodule foreach;
- the delete and move options of other programs (7z -sdel, rclone move), and trash tools (trash-put,
  gio trash);
- names that a program reads from a file or stdin (tar -T, zip -@, rename without files), and zip -Rm, which
  looks for its patterns in every folder below;
- symlinks to folders that zip -rm, tar -h --remove-files and gzip -rf meet further down than SEARCH_DEPTH
  levels, or after SEARCH_BUDGET folders;
- rsync -L (--copy-links) with --remove-source-files, which can delete behind the symlinks to folders in its
  source (3.5.2 refuses to; older versions may not);
- variables whose value the call does not spell out: one from an earlier call that is not in the hook's
  environment, set by a command substitution, wholly or in part (D=$(cat path), D=/data/x_$(date)), by read or
  in a sourced file, an array, $1 in a function, and ${D%/*}, ${D/a/b} and the like; a default
  (${D:-/data/db}, ${D:=/data/db}), and ${D:?...} whose text holds quotes. One that the call sets to plain
  text (D=/data/db; rm -rf "$D/x"; export D=...; D=... bash -c '...'; for D in /data/a /data/b) is read as $D,
  "$D"x, ${D}, ${D:?...} and ${D:-...} with every value given to it further up in the call (an old one too), besides
  the check of the command as written, so a harmless call may be blocked. The newest VALUES_LIMIT values of a
  variable are read, and at most CHOICES_LIMIT choices of values for a command, among them each value at least
  once; after FILLED_COMMANDS commands read with values, each later one is read once with the newest values. A
  value with blanks is read as one word, but in the list of a for loop and as the command itself as several
  too. A cd into such a folder is followed only when the folder is inside a protected place or holds one, so
  rm -rf ../x after it may be missed, and a cd that stands in a variable itself (C="cd /data/db"; eval "$C")
  is not followed;
- the command of trap '...';
- what a command substitution prints: rm -rf $(cat list) is checked without the names in
  list, one in the word that names the command is taken to print nothing ($(true)rm is rm),
  and a folder that holds one, quoted or not (cd "$(git rev-parse --show-toplevel)",
  env -C $(pwd)/x), is taken to be the current folder; elsewhere it stands for unknown text,
  so $(true)/abs/path reads as a relative path, and an option glued after one is not seen
  (find DIR $(true)-delete, cp $(true)-t DIR, dd $(true)of=FILE, tar -x $(true)-C DIR,
  sed $(true)-i);
- the commands of backticks nested inside backticks (escaped with a backslash);
- inside `...`, a \\\\ followed by a character that it escapes for bash, which first turns \\\\
  into \\ (echo `echo \\\\ #c ; rm -rf x` runs the rm, where the guard reads a comment), and a
  comment that holds an escaped backtick: the guard ends the comment there and bash at the end
  of its line, so a here-document or a quote after that backtick can hide lines that bash runs;
- a nested command written in double quotes (bash -c "...", eval "..."): the guard keeps the
  backslash before $ and before a backtick, which bash drops, so a substitution written escaped
  inside it can be read as text (eval "echo \\`rm -rf x\\`" runs the rm);
- a case statement after time or after 17 or more reserved words ({, !, then ...), or with
  its in on the next line: it is read as plain commands, so a ) that ends one of its patterns
  is taken for the end of a ( ) around it;
- a case statement inside a $( ) inside double quotes: a ) that ends one of its patterns is
  taken for the end of the $( ), and the text after it for quoted text;
- files that an earlier command of the same call creates in a copy's source: the source is
  inspected before the call runs (mkdir -p new/db && cp -r new/. /data/ when new exists);
- where a cd goes when bash finds its folder another way: CDPATH, cd - or cd "$OLDPWD", and
  the shell options set -P (every cd resolves symlinks) and cdable_vars; a path with $PWD after it is still
  checked from the hook's own $PWD; and a cd after coproc, which is taken to run in the shell;
- a cd, pushd or popd that bash skips or refuses for a reason that is not in the call's own text
  or on disk before it runs:
  - an alias for it, enable -n, or a function of that name (or named command or builtin) from the
    session, or defined in code the guard does not read: source <(...), . /dev/stdin <<< ...,
    eval "$(...)", a script file;
  - such a function defined after the cd in the text but before it runs (a cd in a loop, or in a
    function called later);
  - a restricted shell (set -r), which refuses every cd; a DEBUG trap with extdebug, which can
    skip any command; break or continue before it in a loop's condition (while break; cd x; do);
  - a redirection to descriptor 0, 1 or 2 after the call has closed it (exec 1>&-; cd x 2>&1),
    or to a descriptor from 3 to 9 under an open-file limit below it (ulimit -n 4);
  - a folder that an earlier command of the same call removes, renames, locks or replaces by a
    symlink: the folder is looked at before the call runs (mv x y; cd x);
- a function's commands are checked where it is defined, not where it is called, and a call of one that has the
  name of a program (rm() { ... }) is read as that program;
- text that bash evaluates as arithmetic or as a prompt: the index of an array in printf -v, test -v and
  [[ ... -eq ... ]], and PS4;
- shell options: extglob (the parentheses of !(x) or @(a|b) are read as a subshell), and
  nocaseglob and globstar for every pattern not read as names (rm -rf D* can delete db).
  lastpipe leaves no gap: after a cd or compound command that ends a pipeline, a relative path
  is checked both from the folder it moves to and from the folder before it;
- find ... -exec or -execdir with a command other than rm, rmdir, unlink or shred (mv,
  sh -c ...), and -ok; and what find -H, or find -L with -maxdepth 1, deletes behind the symlinks that a pattern
  or a variable names as its start folders;
- tar -x or unzip into a folder that holds a protected place, or a symlink to a folder in one (the archive is
  not read), and commands not named above; the archive that tar -c -f or zip writes, and a program's own output
  options (sort -o, time -o, rsync --log-file);
- run outputs far below the destination of a copy (cp, install, mv or rsync without --delete):
  the search for them reads at most SEARCH_BUDGET folders, SEARCH_DEPTH levels deep, so that a
  copy into a large folder is not blocked for its size; a protected root is always found;
- symlinks that a copy meets deeper than the first level of the copied folder (cp -r new/. links/ with
  links/sample/f a symlink), cp -L from a folder of symlinks into another, and symlinks that the contents of
  a folder named by a pattern land on (cp -r n*w/. links/);
- where a symlink leads that the call makes itself (ln -s, cp -P, cp -a, rsync -a), or moves by a variable, by a
  pattern, by rename or with the folder that holds it (mv links/* work/ && echo x > work/f);
- what a pattern or a variable's value changes below something that a command before it in the call was to delete
  or move away, when that command never ran, failed or left some of it ([ -n "$CLEAN" ] && rm -rf links; cp new/*
  links/, and the same after git clean, mv -n or rm -i);
- hard links (ln, link, cp -l) to files in a protected place: what is written into one is in the other too;
- find -exec shred, which writes through the symlinks that it is given;
- cp --parents and rsync -R (--relative), which keep the source's path below the
  destination: a source is taken to land under its last part only;
- wget -o LOGFILE: the log file is not checked;
- combined option letters, such as python -um snakemake (-m is read only on its own, or
  as -msnakemake);
- micromamba run -e VAR=..., and the other run options of conda, mamba and micromamba that
  take a value, beyond -n, -p and --cwd: they are read as flags, so the words after them can
  be taken for the command;
- abbreviated long options, such as tar --dir for --directory (only Snakemake's deleting
  flags are recognised abbreviated);
- pushd -n DIR, which puts DIR on the folder stack without going there, so a later popd
  into DIR is not followed;
- NotebookEdit calls: the settings matchers are Edit|Write;
- an output folder equal to the repository makes the whole repository read-only once a run
  has been launched in it;
- a word with more than BRACE_LIMIT brace alternatives, longer than BRACE_WORD_LIMIT, or met
  after the command's brace expansions have made BRACE_WORK_LIMIT words is checked as a
  glob over the part before its first brace group (a ${ starts none) and, for a word that
  starts with a group, as a glob over the start its absolute alternatives share; so
  alternatives that climb out with .. are not followed;
- a hook that dies or hangs before it answers: an out-of-memory kill or a crash of the
  interpreter, or a system call that hangs where the alarm cannot interrupt it (a hung network
  mount). Claude Code then runs the call, at once or when the hook's timeout (60 s in
  settings.json) has passed. Where Python has no signal.setitimer (Windows), the guard checks
  without a deadline, so a check longer than that timeout lets the call run too;
- a here-document body is checked only when a shell reads it (bash <<EOF, or
  cat <<EOF | bash, also when cat ends a ( ) or { } group before the |); a body that reaches a
  shell another way, such as eval "$(cat <<EOF ...)", (cat <<EOF; echo) | bash or sudo -s <<EOF, is not, nor
  are the $( ) and backticks that bash runs in an unquoted body (<<EOF, not <<'EOF');
- the << of a shift in $(( )) or (( )): it is read as a here-document, whose body hides lines
  that bash runs, unless it stands before a `...` that spans lines or inside double quotes,
  where the call is read both ways;
- here-document words that bash reads otherwise: longer ones (bash ends <<E\\$F at a line E$F,
  the guard at a line E), words with characters outside [\\w.-], and a line continuation between
  << and its word or inside it;
- a here-document opened before a $( ) that spans lines, inside double quotes or not: bash
  reads its body after the line where the $( ) ends, the guard from the line after the <<,
  inside the $( ), so it takes the commands there for the body;
- a # inside an unquoted ${...} (name=${line% #*}), or after the ( or | of a pattern in [[ =~ ]]
  ([[ $l =~ ^(#|$) ]]): it is read as the start of a comment, so nothing after it on that line is
  checked. Quote the first ("${line% #*}"), and put the commands after the second on a line of
  their own;
- a > inside (( )) or [[ ]]: it compares, but is read as a write into a file of that name, so in a
  protected folder a harmless (( n > 5 )) is blocked. Write [ $n -gt 5 ] instead;
- text given to a shell by <<< (bash <<< "rm -rf x"), or printed into one by another command
  (echo "rm -rf x" | bash);
- in $'...', the escapes for a character by its number (\\x2f, \\057, \\u00e9) and the rare ones (\\a,
  \\cx ...): they stay as written. A $'...' inside `...`, or with no closing quote, and a $"..." keep
  their $, so their path is not recognised;
- a call whose quotes do not balance, as when a quote opens on a later line (bash runs the
  lines before it): it is read with each quote mark as a plain character, so a quoted path with
  a blank is split at the blank;
- a process substitution (<( ) or >( )), for which bash adds a word (a /dev/fd path) and the
  guard none: cd x >(cat) is taken for a cd that bash runs, although bash refuses its two words;
- a non-ASCII digit after >& (such as a superscript two): it is read as a descriptor, where
  bash writes a file of that name.

It runs under whatever python3 is first on PATH: Python >= 3.8, standard library only.
"""
from __future__ import annotations

import fnmatch
import itertools
import json
import os
import re
import shlex
import signal
import string
import sys
from collections import Counter, deque
from functools import lru_cache
from pathlib import Path
from typing import Iterator

CLEANUP_MESSAGE = ("Running {name} with --run deletes downloaded databases and working files. "
                   "Show the user the command instead; they run it themselves.")
SNAKEMAKE_MESSAGE = ("{flag} makes Snakemake delete the workflow's outputs. Deleting outputs is the "
                     "user's job, never the assistant's: show the user the command; they run it themselves.")
# The hook takes no yes: a call that the user agrees to is blocked again, so the messages leave it to the user.
USER_RUNS = ("Do not try another way. To write a new file, choose a folder outside it. If the user wants this "
             "change, show them the exact command; they run it themselves in a terminal.")
INSIDE_MESSAGE = ("{target} is inside {place}, which BioFlux treats as read-only (database, input "
                  "or run output). " + USER_RUNS)
CONTAINS_MESSAGE = ("{target} contains {place}, which BioFlux treats as read-only (database, "
                    "input or run output). " + USER_RUNS)
# Stands before USER_RUNS when git clean or git stash -u is blocked.
GIT_NOTE = ("Name the files or folders it should take (git clean -fd docs, git stash push -u docs), or leave out "
            "-u. ")
# The same when only a symlink leads to the protected place: the guard sees it also where the call has removed it.
SYMLINK_NOTE = ("{target} leads there through a symlink: if a command before it in this call takes the symlink away, "
                "run that one in a call of its own first. ")
# The same when ln has a symlink as its target, cp writes through one, or a / stands after the name of one.
LINK_NOTE = "Where {link} is a symlink, ln -sfn without -b puts the new one in its place. "
COPY_NOTE = "cp --remove-destination puts the file in the place of the symlink instead. "
SLASH_NOTE = "Without the / at its end the command takes only the symlink {link}. "
# The same when the target is a relative path, and bash can be in one of several folders by then.
FOLDERS_NOTE = "After the cd before it, bash can be in more than one folder: use an absolute path here. "
# Stands before USER_RUNS when the command names the target with a variable in front, and before USER_RUNS or
# NEW_FOLDER when the block rests on a value that the call itself gave a variable: it can be an old one.
VARIABLE_NOTE = ("The guard cannot be sure of the variable's value here: if it names another folder, write the "
                 "path out in full, or give the variable a name that the command has not used before. ")
# The same for a value that is a pattern, as in a loop over one.
PATTERN_NOTE = ("The variable's value comes from a pattern, and the guard reads no test on it: use a pattern that "
                "matches only what you mean, or name the files. ")
NEW_FOLDER = "Use a new folder, or show the user the command; they run it themselves."
HOLDS_MESSAGE = ("{source} holds {below}, so copying or moving it to {landing} overwrites {place}, which "
                 "BioFlux treats as read-only (database, input or run output). " + NEW_FOLDER)
UNSEEN_MESSAGE = ("{source} {state}, so the guard cannot tell whether copying or moving it to {landing} "
                  "overwrites {place}, which BioFlux treats as read-only (database, input or run output). " + NEW_FOLDER)
FOLDER_MESSAGE = ("{target} is a relative path, and the guard cannot tell which folder bash is in by then: after "
                  "cd, pushd or popd that bash may or may not run, more than {limit} folders are possible. Use an "
                  "absolute path, or cd into an absolute folder first.")
FACTS_MESSAGE = ("guard: {path} cannot be used ({reason}), so no database or input folder is protected. Ask the user to "
                 "repair it; do not remove it: it lists the protected folders of all workflows.")
PATH_MESSAGE = "{path} is inside {place}, which BioFlux treats as read-only. Write a new file elsewhere."
# A call still being checked DEADLINE_SECONDS after the hook started is blocked (see run): settings.json gives
# the hook twice that, past which Claude Code would run the call unchecked.
DEADLINE_SECONDS = 30
DEADLINE_MESSAGE = (f"could not finish checking this command within {DEADLINE_SECONDS} s: split it into smaller "
                    "commands, or ask the user to run it")
DEPTH_MESSAGE = ("could not finish checking this command, which nests too deeply: split it into smaller commands, "
                 "or ask the user to run it")
RENAMED_MESSAGE = ("{link} is a symlink to {target}, which is or holds something that BioFlux treats as read-only "
                   "(database, input or run output). This call may remove, rename or replace the symlink, but the "
                   "guard cannot tell whether {other} goes through it. Split the call, in the same order, so that "
                   "the command on the symlink runs in a call of its own.")
REMINDER = "You edited {file}. Run the dry run ({check}) before launching."
CHECK_COMMAND = "snakemake -n --configfile {file}"  # the check REMINDER names without --check-command

DELETERS = {"rm", "rmdir", "unlink", "shred"}
SHELLS = {"sh", "bash", "zsh", "dash", "ksh"}
# bash's long options, which it takes with one - as well as with two: no letters together. Two of them take a file.
BASH_OPTIONS = {"login", "noediting", "noprofile", "norc", "posix", "protected", "restricted", "verbose"}
BASH_FILES = {"rcfile", "init-file"}
OPERATOR_CHARS = "();<>|&"
SEPARATOR_CHARS = set(";&|()")
WRITE_REDIRECTS = {">", ">>", ">|", "&>", "&>>", "<>"}  # and >&WORD for a WORD that is no descriptor
SAFE_DESCRIPTORS = {"0", "1", "2"}  # taken to be open, so that >&1, 2>&1 or <&0 cannot fail
GLOB_CHARS = "*?["
RESERVED_WORDS = {"!", "{", "if", "then", "elif", "else", "while", "until", "do"}
# Words before a command that bash may not run (in a branch, a loop's body or a function's body), or
# whose status it turns around (!).
UNSURE_WORDS = {"!", "then", "elif", "else", "do", "function"}
# Words that make commands run again later: loops, and function definitions (with name() too).
REPEATS = {"while", "until", "for", "select", "function"}
CONDITIONS = {"while", "until"}  # what follows runs again and again, up to the do
# Wrappers that run a cd in the shell itself: through any other wrapper (sudo, env ...) cd changes nothing.
SHELL_WRAPPERS = {"command", "builtin", "time"}
# The words that open a compound command where a command may start, and for each word that closes
# one, the openers it closes (case and esac are read with the case statement). After a reserved word
# in BRANCHES, the commands up to the closer may not run.
OPENERS = {"{", "if", "while", "until", "for", "select"}
LOOPS = {"while", "until", "for", "select"}
CLOSERS = {"}": {"{"}, "fi": {"if"}, "done": LOOPS}
BRANCHES = {"then", "elif", "else", "do"}
# Wrapper commands dropped in front of the real command:
# name -> (options that take a value, values that precede the command).
WRAPPERS = {
    "nice": ({"-n", "--adjustment"}, 0),
    "nohup": (set(), 0),
    "time": ({"-f", "--format", "-o", "--output"}, 0),
    "timeout": ({"-s", "--signal", "-k", "--kill-after"}, 1),
    "stdbuf": ({"-i", "--input", "-o", "--output", "-e", "--error"}, 0),
    "command": (set(), 0),
    "builtin": (set(), 0),
    "sudo": ({"-u", "--user", "-g", "--group", "-h", "--host", "-p", "--prompt", "-C",
              "--close-from", "-D", "--chdir", "-R", "--chroot", "-r", "--role", "-t", "--type",
              "-T", "--command-timeout", "-U", "--other-user"}, 0),
    "env": ({"-u", "--unset", "-C", "--chdir", "-S", "--split-string", "-a", "--argv0"}, 0),
    "exec": ({"-a"}, 0),
    "ionice": ({"-c", "--class", "-n", "--classdata"}, 0),
    "setsid": (set(), 0),
    "screen": ({"-S", "-c", "-T", "-s", "-t", "-h", "-p", "-e"}, 0),  # -Logfile FILE is read as letters up to -e FILE
}
CHDIR_OPTIONS = {"env": {"-C", "--chdir"}, "sudo": {"-D", "--chdir"}}
# conda run, mamba run and micromamba run: the options that take a value (--cwd also sets
# the folder the command runs in).
CONDA_RUNNERS = {"conda", "mamba", "micromamba"}
CONDA_RUN_OPTIONS = {"-n", "--name", "-p", "--prefix", "--cwd"}
COPY_OPTIONS = {"-t", "--target-directory", "-S", "--suffix"}
INSTALL_OPTIONS = COPY_OPTIONS | {"-m", "--mode", "-o", "--owner", "-g", "--group"}
SHRED_OPTIONS = {"-n", "--iterations", "-s", "--size", "--random-source"}
TRUNCATE_OPTIONS = {"-s", "--size", "-r", "--reference"}
RSYNC_OPTIONS = {"-e", "--rsh", "-f", "--filter", "--exclude", "--include", "--exclude-from",
                 "--include-from", "--files-from", "--log-file", "--password-file", "--rsync-path",
                 "-T", "--temp-dir", "--partial-dir", "--backup-dir", "--compare-dest",
                 "--copy-dest", "--link-dest", "--suffix", "--chmod", "--chown", "--max-size",
                 "--min-size", "--bwlimit", "--timeout", "--out-format",
                 "-B", "--block-size", "-M", "--remote-option", "-@", "--modify-window", "--max-delete",
                 "--max-alloc", "--info", "--debug", "--stderr", "--port", "--address", "--sockopts",
                 "--contimeout", "--compress-level", "--zl", "--compress-choice", "--zc",
                 "--compress-threads", "--zt", "--skip-compress", "--checksum-choice", "--cc",
                 "--checksum-seed", "--usermap", "--groupmap", "--copy-as", "--outbuf", "--log-format",
                 "--log-file-format", "--early-input", "--stop-after", "--time-limit", "--stop-at",
                 "--write-batch", "--only-write-batch", "--read-batch", "--protocol", "--iconv",
                 "--confine-root", "--nice", "--config", "--dparam"}
# An rsync operand on another machine: HOST: or USER@HOST: (HOST:: for a daemon) before any /,
# or rsync://.
REMOTE = re.compile(r"[^/:]+::?")
# Compressors that rewrite their files in place: name -> the options that take a value.
GZIP_OPTIONS = {"-S", "--suffix"}
PIGZ_OPTIONS = {"-A", "--alias", "-b", "--blocksize", "-C", "--comment", "-I", "--iterations",
                "-J", "--maxsplits", "-p", "--processes", "-S", "--suffix"}
BGZIP_OPTIONS = {"-b", "--offset", "-@", "--threads", "-l", "--compress-level", "-s", "--size",
                 "-I", "--index-name", "-o", "--output"}
XZ_OPTIONS = {"-S", "--suffix", "-F", "--format", "-C", "--check", "-T", "--threads", "-M",
              "--memlimit", "--block-size", "--block-list", "--memlimit-compress",
              "--memlimit-decompress"}
ZSTD_OPTIONS = {"-o", "-D", "--output-dir-flat", "--output-dir-mirror", "--filelist"}
COMPRESSORS = {"gzip": GZIP_OPTIONS, "gunzip": GZIP_OPTIONS, "pigz": PIGZ_OPTIONS,
               "unpigz": PIGZ_OPTIONS, "bgzip": BGZIP_OPTIONS, "xz": XZ_OPTIONS, "unxz": XZ_OPTIONS,
               "bzip2": set(), "bunzip2": set(), "zstd": ZSTD_OPTIONS, "unzstd": ZSTD_OPTIONS}
# Compressors with an output option, which keep the input files with it: bgzip (-o FILE, -oFILE, --output FILE or
# --output=FILE), and zstd and unzstd (-o FILE or -o=FILE, --output-dir-flat DIR, --output-dir-mirror DIR) unless --rm.
OUTPUT_OPTIONS = {"bgzip": ("-o", "--output"), "zstd": ("-o", "--output-dir-flat", "--output-dir-mirror"),
                  "unzstd": ("-o", "--output-dir-flat", "--output-dir-mirror")}
# Flags with which a compressor only reads its files (bgzip's -l takes a level instead).
READ_ONLY_FLAGS = {"-c", "--stdout", "--to-stdout", "-t", "--test", "-l", "--list"}
TAR_VALUE_LETTERS = set("fCTXbHKNLFgVI")  # tar's short options that take a value
TAR_OPTIONS = {"--after-date", "--blocking-factor", "--checkpoint-action", "--directory", "--exclude",
               "--exclude-from", "--exclude-ignore", "--exclude-ignore-recursive", "--exclude-tag",
               "--exclude-tag-all", "--exclude-tag-under", "--file", "--files-from", "--format", "--group",
               "--group-map", "--hole-detection", "--index-file", "--info-script", "--label", "--level",
               "--listed-incremental", "--mode", "--mtime", "--new-volume-script", "--newer", "--newer-mtime",
               "--no-quote-chars", "--owner", "--owner-map", "--quote-chars", "--quoting-style",
               "--record-size", "--rmt-command", "--rsh-command", "--sort", "--sparse-version",
               "--starting-file", "--strip-components", "--suffix", "--tape-length", "--to-command",
               "--transform", "--use-compress-program", "--volno-file", "--warning", "--xattrs-exclude",
               "--xattrs-include", "--xform"}
# git's options before its command that take the next word as their value (or their own text after =).
GIT_OPTIONS = {"-C", "-c", "--git-dir", "--work-tree", "--namespace", "--attr-source", "--config-env"}
STASH_OPTIONS = {"-m", "--message", "--pathspec-from-file"}
# Where the letters of a zip option (-r9m) end and a value begins that is glued to them (-x*.bam, -s64m).
ZIP_VALUE = re.compile(r"(?<![ds])b|(?<!l)i(?!c)|n(?!w)|[txPZO]|s(?=[0-9])|(?<!l)lf|TT")
RENAMERS = {"rename", "rename.ul", "prename", "file-rename", "perl-rename"}  # Perl's and util-linux's
# Compressors that leave alone what a symlink leads to: they refuse the link, or replace it with -f (tried).
# pigz, unpigz and bgzip were not tried.
LINK_KEEPERS = {"gzip", "gunzip", "xz", "unxz", "bzip2", "bunzip2", "zstd", "unzstd"}
# Two more answers to whether a protected place inside a target counts (see _target_reason). Both count it.
BY_NAME = "by name"  # the target is removed or renamed: a symlink of that name goes, what it leads to stays
THROUGH = "through"  # the program deletes in the folders behind symlinks too (zip -rm, tar -h, gzip -rf, find -L)
# Snakemake flags that delete outputs, with the shortest prefix argparse accepts for each.
SNAKEMAKE_DELETES = (("--delete-all-output", "--delete-a"), ("--delete-temp-output", "--delete-t"))
PYTHON = re.compile(r"python[0-9.]*$")
# How far below the destination of a copy the guard looks for run outputs: levels, and folders read in
# all, so that a harmless copy into a huge folder is not blocked at the deadline. What a command deletes
# or moves is searched to the end instead (see _first_output).
SEARCH_DEPTH = 6
SEARCH_BUDGET = 2000
# A pattern among a copy's sources is matched in a folder of at most GLOB_LIMIT names. One hook call
# compares at most NAMES_LIMIT names in all: each folder is listed once, and only while GLOB_LIMIT
# names may still be compared; a folder that cannot be listed counts as GLOB_LIMIT names.
GLOB_LIMIT = 256
NAMES_LIMIT = 1024
# Where bash may be is kept as at most CANDIDATE_LIMIT (folder, folder stack) pairs (see _moved). Past
# that, a relative path that a command deletes or writes is blocked, until a cd into an absolute folder.
CANDIDATE_LIMIT = 8
# Brace expansion stops at this many words, for a word longer than BRACE_WORD_LIMIT, or once
# the expansions of the whole command have made BRACE_WORK_LIMIT words (each step's words count).
BRACE_LIMIT = 256
BRACE_WORD_LIMIT = 1024
SEQUENCE_LIMIT = 64  # the longest {x..y} that is spelled out
BRACE_WORK_LIMIT = 10_000
# The text each brace alternative starts with: after a { (not ${) or a comma, up to the next {,
# comma or }, with a ${...} kept whole.
ALTERNATIVE = re.compile(r"(?:(?<!\$)\{|,)((?:\$\{[^{}]*\}|[^{},])*)")
ASSIGNMENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*\+?=")
NAME_CHARS = frozenset(string.ascii_letters + string.digits + "_'\"")  # of a variable, and the quotes that end one
LEADING_VARIABLE = re.compile(r"\$\{?[A-Za-z0-9_]")  # a target that starts with $NAME or ${NAME, no substitution
# A variable that the call may have set (see _filled): $D, ${D}, ${D:?text}, ${D?text}, ${D:-text} or ${D-text}.
VARIABLE = re.compile(r"\$(?:([A-Za-z_][A-Za-z0-9_]*)|\{([A-Za-z_][A-Za-z0-9_]*)(?::?[-?][^{}]*)?\})")
# The folder that bash is in: $PWD, ${PWD}, ${PWD:?text} or ${PWD:-text} (see _with_folder).
PWD = re.compile(r"\$(?:PWD(?![A-Za-z0-9_])|\{PWD(?::?[-?][^{}]*)?\})")
# The folder that bash was in before, as cd takes it. The hook's own $OLDPWD is that of another shell.
BACK = {"-", "~-", "$OLDPWD", "${OLDPWD}"}
# With these options mv, cp and ln keep what stood at the destination, under a new name.
KEEPS_OLD = {"-b", "--backup", "-S", "--suffix", "--exchange"}
WHOLE = {"-T", "--no-target-directory"}
NAMES_LINK = {"-n", "--no-dereference", *WHOLE}  # with these ln puts nothing into the folder behind a symlink
# Stands among the functions that a call has defined (budget[5]) after a cd to a folder that the call may have taken
# away: the cd can fail, so the name of a symlink is checked in the folder before it too, as after one in a function.
FAILED_CD = "\0"
DECLARERS = {"export", "declare", "typeset", "local", "readonly"}
# These change nothing on the disk: they may stand beside an mv of a symlink into a protected place (see _Links).
QUIET = {"ls", "cd", "pushd", "popd", "pwd", "echo", "printf", "cat", "zcat", "head", "tail", "wc", "grep", "cut",
         "cmp", "diff", "md5sum", "sha256sum", "stat", "du", "df", "readlink", "realpath", "basename", "dirname",
         "date", "sleep", "wait", "test", "[", "[[", "true", "false", ":", "set", "unset", "shift", "read", "break",
         "continue", "return", "exit", "for", "done", "fi", "}", *DECLARERS}
# The newest VALUES_LIMIT values are kept of a variable, and a command is read with at most CHOICES_LIMIT choices of
# values (loops over four folders and 64 names), and only as written when the values could add more than FILLED_LIMIT
# characters to it (D=$D$D; D=$D$D; ...).
VALUES_LIMIT = 64
CHOICES_LIMIT = 256
FILLED_LIMIT = 1_000_000
# After this many commands read with values in one call, each later one is read once, with the newest values.
FILLED_COMMANDS = 5_000
HEREDOC = re.compile(r"<<(-?)[ \t]*(['\"]?)\\?([\w.-]+)\2")
# The '...' of a $'...', in which a \' does not end the text, and the escapes in it that the guard reads.
ANSI_QUOTED = re.compile(r"'((?:[^'\\]|\\.)*)'", re.DOTALL)
ANSI_ESCAPE = re.compile(r"\\(['\"?\\nt])")
ANSI_ESCAPES = {"'": "'", '"': '"', "?": "?", "\\": "\\", "n": "\n", "t": "\t"}
SEQUENCE = re.compile(r"(-?[0-9]+\.\.-?[0-9]+|[A-Za-z]\.\.[A-Za-z])(\.\.-?[0-9]+)?")
# shlex returns ';' for both `a ; b` and `find ... \;`, and '>' for both `x > f` and
# `grep '>' f`. Quoted or escaped operator characters are therefore swapped for these
# private-use stand-ins before shlex runs, and swapped back in the words it returns.
HIDE = {char: chr(0xE000 + n) for n, char in enumerate(OPERATOR_CHARS)}
UNHIDE = str.maketrans({stand_in: char for char, stand_in in HIDE.items()})
# A here-document body is cut out of the command and replaced by BODY<index>BODY. The index has
# at most 9 digits: int() refuses more than 4,300 (Python >= 3.11), and a raising hook allows the call.
BODY = "\ue010"
BODY_MARK = re.compile(BODY + "([0-9]{1,9})" + BODY)
# Each quote or backslash outside quotes is marked with QUOTED, which _simple_commands drops
# from the words it returns: a word holding one ("case", \esac) is never a reserved word in bash.
QUOTED = "\ue011"
# Text glued after the ) of a $( ) or the closing backtick is marked with GLUE, so that it stays
# on the word the substitution is part of ($(pwd)/x is one word). In that word the substitution
# reads SUBSTITUTED: what it prints is unknown.
GLUE = "\ue012"
SUBSTITUTED = "$(...)"
# One in double quotes, which the plain reading keeps as text, with at most two pairs of ( ) inside each other in it.
SUBSTITUTION = re.compile(r"\$\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*\)|`[^`]*`")
# A descriptor number above 9 before a redirection (2000>file, 10<&0) is replaced by HIGH: bash may
# fail to open it (the open-file limit), and then skips the command. Lower numbers are dropped. HIGH
# follows a blank, so that it never sticks to the word before (after a line continuation nothing
# else ends that word), which is checked as it reads without the number.
HIGH = "\ue013"
# _prepare writes TICK for the backtick that opens a `...`, and after one of WORD_STARTS (a blank, a
# newline's " ; ", an operator or TICK) or at the start, a # starts a comment. A quoted or escaped
# character is written with its quoting or as a stand-in (see HIDE), a dropped line continuation
# as nothing, and the ) of a $( ) that text goes on with GLUE: after those, a # goes on the word.
TICK = "$("
# _prepare writes OPENED, a token of its own, after the TICK of a `...` and CLOSED before its ): bash
# ends a `...` at its closing backtick whatever is open inside it (see _simple_commands).
OPENED = "\ue014"
CLOSED = "\ue015"
# The plain reading of a command, (strict, inside, hard, substitute): see _prepare, _simple_commands and _readings.
PLAIN = (False, 0, False, False)
WORD_STARTS = frozenset((" ", "\t", " ; ", *OPERATOR_CHARS, TICK))
DIGITS = frozenset("0123456789")
# _simple_commands puts GROUP and GROUP_END around a compound command that bash runs in a subshell
# because it is piped (either side of the |) or run after &, or that bash skips when a redirection on
# its closer fails, and CASE where a case statement starts. Right after a GROUP comes a command of the
# closer's write redirections alone: bash opens them before the compound runs. BACKGROUND and GROUP_END
# go around a list with && or || that ends in &: bash runs all of it in a subshell (cd x && y & stays where it is).
GROUP = "{("
BACKGROUND = "&("
GROUP_END = "){"
CASE = "case"
# A folder stack that the guard has lost track of (see _change_folder).
LOST = ("?",)
# bash's operators, with the <( and >( that open a process substitution. shlex returns a run of
# unquoted operator characters as one token (;<, &&>, &;; or )|); _split_operators splits it into these
# by longest match from the left, as bash reads it: &&> is && then >, >>( is >> then (.
OPERATORS = {";;&", ";;", ";&", "||", "&&", "|&", ";", "&", "|", "(", ")", "<<<", "<<-", "<<", "<>", "<&",
             ">&", ">>", ">|", "&>>", "&>", "<", ">", "<(", ">("}


# ------------------------------------------------------------ protected places

def config_dir() -> Path:
    """The user's BioFlux folder, the same lookup as preflight_lib.config_dir()."""
    env = os.environ.get("BIOFLUX_CONFIG_DIR")
    return Path(env) if env else Path(os.path.expanduser(os.path.join("~", ".config", "bioflux")))


def load_roots() -> tuple[list[Path], str | None]:
    """The protected_roots in machine.json, and FACTS_MESSAGE when the file is there but cannot be used. A
    missing file, or one without protected_roots, gives no roots and no message: the preflight reports it."""
    path = config_dir() / "machine.json"
    problem, entries = "", None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        if isinstance(exc, (FileNotFoundError, NotADirectoryError)) and not path.is_symlink():
            return [], None
        problem = f"it cannot be read: {exc.strerror}"
    except UnicodeDecodeError:
        problem = "it is not UTF-8 text"
    except (ValueError, RuntimeError) as exc:  # RuntimeError: nested too deeply
        problem = f"it is not valid JSON: {exc}"
    else:
        if not isinstance(data, dict):
            problem = "it is not a JSON object"
        else:
            entries = data.get("protected_roots", [])
            if not isinstance(entries, list):
                problem = "its protected_roots is not a list"
    if problem:
        return [], FACTS_MESSAGE.format(path=path, reason=problem)
    roots = []
    for entry in entries:
        if isinstance(entry, str) and entry.strip():
            root = os.path.normpath(os.path.expandvars(os.path.expanduser(entry)))
            if os.path.isabs(root):
                roots.append(Path(root))
    return roots, None


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _holds_run_record(folder: str) -> bool:
    """Whether folder holds a run record (bioflux/runs/*/status.txt), whatever the run's state. Each
    folder is read once a hook call: check_bash and check_path clear what is kept (the disk does not
    change while the guard checks)."""
    runs = os.path.join(folder, "bioflux", "runs")
    try:
        return os.path.isdir(runs) and next(Path(runs).glob("*/status.txt"), None) is not None
    except (OSError, ValueError):
        return False


def run_output_root(path: Path) -> Path | None:
    """The nearest folder at or above path that holds a run record, or None."""
    folder = os.path.abspath(str(path))
    while not _holds_run_record(folder):
        if os.path.dirname(folder) == folder:
            return None
        folder = os.path.dirname(folder)
    return Path(folder)


def _subfolders(folder: str) -> list[tuple[str, str]]:
    """The (name, path) of each folder in folder, symlinks left out; none when it cannot be read."""
    try:
        with os.scandir(folder) as entries:
            return [(entry.name, entry.path) for entry in entries if entry.is_dir(follow_symlinks=False)]
    except (OSError, ValueError):
        return []


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _first_output(folder: str, pattern: tuple[str, ...], contains: bool) -> str | None:
    """The first run output folder, searched breadth first, that a path touches which goes on below folder
    with the parts of pattern (none for the folder itself), or None.

    Only the subfolders that the next part matches are searched. With contains, everything below the last
    part too, with no limit of folders or levels: a tree that cannot be read to the end in time ends at the
    deadline, which blocks the call. Symlinks are not followed (rm -rf does not follow them either). Each
    search is made once a hook call: check_bash and check_path clear what is kept.
    """
    queue = deque([(folder, 0)])
    while queue:
        path, depth = queue.popleft()
        subfolders = _subfolders(path)
        if depth and any(name == "bioflux" for name, _ in subfolders) and _holds_run_record(path):
            return path
        if depth < len(pattern):
            part = pattern[depth]
            queue.extend((sub, depth + 1) for name, sub in subfolders if name == part or _matches(name, part))
        elif contains:
            queue.extend((sub, depth + 1) for _, sub in subfolders)
    return None


def _run_outputs_below(folder: str, shared: list[int] | None = None) -> list[str]:
    """Run output folders below folder, the destination of a copy, searched breadth first.

    Symlinks are not followed, and at most
    SEARCH_BUDGET folders down to SEARCH_DEPTH levels are read, or shared[0] of them for
    searches that share one budget (this one spends what it reads), so a huge tree is checked
    only in part.
    """
    found = []
    queue = deque([(folder, 0)])
    budget = SEARCH_BUDGET if shared is None else shared[0]
    while queue and budget > 0:
        path, depth = queue.popleft()
        budget -= 1
        subfolders = _subfolders(path)
        if depth and any(name == "bioflux" for name, _ in subfolders) and _holds_run_record(path):
            found.append(path)
        elif depth < SEARCH_DEPTH:
            queue.extend((sub, depth + 1) for _, sub in subfolders)
    if shared is not None:
        shared[0] = budget
    return found


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _outputs_below(folder: str) -> tuple[str, ...]:
    """_run_outputs_below(folder) with a budget of its own, searched once a hook call for each folder:
    check_bash and check_path clear what is kept (the disk does not change while the guard checks).
    A search that spends a shared budget depends on what is left of it, so it is never kept."""
    return tuple(_run_outputs_below(folder))


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _real(path: str) -> str:
    """path with its symlinks resolved, looked up once a hook call for each path, as in _outputs_below."""
    try:
        return os.path.realpath(path)
    except (OSError, ValueError):
        return path


def _link_path(path: str) -> str:
    """path with the symlinks before its last part resolved, but not the last part itself."""
    return os.path.join(_real(os.path.dirname(path)), os.path.basename(path))


def _parts(path: str) -> list[str]:
    return [part for part in path.split(os.sep) if part]


def _root_forms(roots: list[Path]) -> list[tuple[str, list[str]]]:
    """Each root as (the place to name, its path parts): as written, with symlinks resolved, and with only those
    before its last part resolved (the root itself can be a symlink)."""
    forms = []
    for root in roots:
        place = os.path.normpath(str(root))
        if os.path.isabs(place):
            forms.extend((place, _parts(form)) for form in dict.fromkeys((place, _real(place), _link_path(place))))
    return forms


def _matches(name: str, pattern: str) -> bool:
    """Whether a path part matches a glob part, the shell's way."""
    if "[:" in pattern:  # POSIX character classes, which fnmatch lacks: assume a match
        return True
    try:
        return fnmatch.fnmatchcase(name, pattern.replace("[^", "[!"))
    except re.error:  # older versions of Python cannot read a range that runs backwards ([z-a])
        return True


def _relation(parts: list[str], place: list[str], literal: bool) -> str:
    """'inside' when the path lies at or under the place, 'contains' when the place lies
    under the path, '' otherwise. Parts with glob characters match the shell's way."""
    for part, place_part in zip(parts, place):
        if part != place_part and (literal or not _matches(place_part, part)):
            return ""
    return "inside" if len(parts) >= len(place) else "contains"


def _glob_base(path: str) -> str:
    """The folder part of path before its first glob character."""
    cut = min((path.index(char) for char in GLOB_CHARS if char in path), default=-1)
    return path if cut < 0 else os.path.dirname(path[:cut])


def _is_pattern(text: str) -> bool:
    return any(char in text for char in GLOB_CHARS)


def _entries(folder: str, part: str) -> list[tuple[str, bool, bool]]:
    """What a part of a path names in folder: each (path, whether it is a symlink, whether it is a folder,
    through a symlink too)."""
    if part == os.pardir:
        return [(os.path.dirname(folder), False, True)]
    if not _is_pattern(part):
        path = os.path.join(folder, part)
        return [(path, os.path.islink(path), os.path.isdir(path))] if os.path.lexists(path) else []
    found = []
    try:
        with os.scandir(folder) as entries:
            for entry in entries:
                if entry.name == part or _matches(entry.name, part):
                    link = entry.is_symlink()
                    is_folder = os.path.isdir(entry.path) if link else entry.is_dir(follow_symlinks=False)
                    found.append((entry.path, link, is_folder))
    except (OSError, ValueError):
        pass
    return found


def _through_links(joined: str, follow: bool) -> Iterator[str]:
    """For an absolute path with a pattern in it, the paths, with symlinks resolved, of what bash's matches
    reach by way of a symlink at the pattern or after it; those before it, realpath resolves.

    The path is walked part by part, only into folders that the part matches. A symlink that is itself the
    last part counts only with follow (the command writes or deletes through it, where rm removes the link),
    or when the path ends in / or /., with which rm -rf and find too go through a link to a folder. Matches
    of the last part in a folder behind a symlink are given once, as that folder joined to the part.
    """
    parts = [part for part in joined.split(os.sep) if part not in ("", os.curdir)]
    first = next((n for n, part in enumerate(parts) if _is_pattern(part)), None)
    if first is None:
        return
    folders_only = joined.endswith(("/", "/."))
    follow = follow or folders_only
    todo = [(_real(os.sep + os.sep.join(parts[:first])), first, False)]
    seen = set()
    while todo:
        step = todo.pop()
        folder, n, behind = step
        last = n == len(parts) - 1
        if step in seen or (last and not (behind or follow)):
            continue
        seen.add(step)
        entries = _entries(folder, parts[n])
        if last and behind and entries:
            yield os.path.join(folder, parts[n])
        for path, link, is_folder in entries:
            if last:
                if link and follow and (is_folder or not folders_only):
                    yield _real(path)
            elif is_folder:
                todo.append((_real(path) if link else path, n + 1, behind or link))


def _linked_folders(joined: str) -> Iterator[str]:
    """The folders that an absolute path, a pattern or not, names, and those that symlinks in them and further
    below lead to, all with symlinks resolved. At most SEARCH_BUDGET folders are read, SEARCH_DEPTH levels deep."""
    parts = [part for part in joined.split(os.sep) if part not in ("", os.curdir)]
    first = next((n for n, part in enumerate(parts) if _is_pattern(part)), len(parts))
    start = _real(os.sep + os.sep.join(parts[:first]))  # it may lead through a folder that is not on the disk yet
    named = [start] if os.path.isdir(start) else []
    for part in parts[first:]:
        found = (_real(path) for folder in named for path, _, is_folder in _entries(folder, part) if is_folder)
        named = list(dict.fromkeys(found))  # each once: many links can lead to one folder
    seen = set(named)
    yield from seen
    queue = deque((folder, 0) for folder in named)
    for _ in range(SEARCH_BUDGET):
        if not queue:
            return
        folder, depth = queue.popleft()
        for path, link, is_folder in _entries(folder, "*"):
            path = _real(path) if link and is_folder else path
            if not is_folder or path in seen:
                continue
            seen.add(path)
            if link:
                yield path
            if depth < SEARCH_DEPTH:
                queue.append((path, depth + 1))


def _protected(path: str, real: str, forms: list[tuple[str, list[str]]], contains: bool,
               literal: bool = False, link: bool = False) -> tuple[str, str, str] | None:
    """(relation, place, the path that matched) when path touches a protected place.

    path is absolute and normalised; real is the same path with symlinks resolved, taken
    before normalisation so that a .. after a symlink goes where the kernel goes. A place
    inside the path counts only with contains; glob characters count as patterns unless
    literal. link says that the path is a symlink which is taken for itself: nothing on disk is below it.
    """
    for variant in dict.fromkeys((path, real)):
        parts = _parts(variant)
        for place, place_parts in forms:
            relation = _relation(parts, place_parts, literal)
            if relation == "inside" or (relation and contains):
                return relation, place, variant
        base = variant if literal else _glob_base(variant)
        output = run_output_root(Path(os.path.dirname(base) if link else base))
        if output is not None:
            return "inside", str(output), variant
        if not link and (contains or base != variant):
            found = _first_output(base, tuple(parts[len(_parts(base)):]), contains)
            if found is not None:
                return _relation(parts, _parts(found), literal), found, variant
    return None


def _places_under(path: str, real: str, forms: list[tuple[str, list[str]]],
                  shared: list[int] | None = None) -> list[tuple[str, str]]:
    """The protected places below a folder: (the place to name, its path below the folder).

    path is absolute and normalised, real the same with symlinks resolved; glob characters
    in them count as patterns. Run outputs are searched as in _run_outputs_below (with shared), or
    once a hook call without it (see _outputs_below).
    """
    found = []
    for variant in dict.fromkeys((path, real)):
        parts = _parts(variant)
        base = _glob_base(variant)
        searched = _outputs_below(base) if shared is None else _run_outputs_below(base, shared)
        outputs = [(output, _parts(output)) for output in searched]
        for place, place_parts in [*forms, *outputs]:
            if _relation(parts, place_parts, literal=False) == "contains":
                found.append((place, os.sep.join(place_parts[len(parts):])))
    return found


def _resolve(target: str, folder: str) -> str:
    return os.path.normpath(os.path.join(folder, os.path.expandvars(os.path.expanduser(target))))


def _joined(target: str, folder: str) -> str:
    """target as the kernel walks it from folder: not normalised, as a .. after a symlink goes up from its target."""
    return os.path.join(folder, os.path.expandvars(os.path.expanduser(target)))


def _absolute(target: str) -> bool:
    return os.path.isabs(os.path.expandvars(os.path.expanduser(target)))


def _target_reason(target: str, folder: str, forms: list[tuple[str, list[str]]],
                   contains: bool | str | None, linked: bool = True) -> str | None:
    """Why a command must not delete, move or write target, or None. contains says whether a protected place
    inside target counts too (it is deleted or moved). A target that is a symlink is followed, but not with None,
    for a name that is replaced (by ln, mv ...), nor with BY_NAME, for one that is removed or renamed; both are
    otherwise like False and True. THROUGH is like True, and the symlinks to folders in target are followed too.
    Without linked, those that a pattern matches are not followed."""
    if not target:
        return None
    joined = _joined(target, folder)
    named = _link_path(joined)  # ../links/f cannot be opened from a folder that the call makes first
    # a / at the end leads through the symlink, and a pattern can match more than a symlink of that very name
    link = (contains in (None, BY_NAME) or (contains == THROUGH and not os.path.isdir(named))) and (
        os.path.islink(named) and not _is_pattern(joined))
    real = named if link or contains is None else _real(joined)
    paths = map(os.path.normpath, itertools.chain(_through_links(joined, contains is False) if linked else (),
                                                  _linked_folders(joined) if contains == THROUGH else ()))
    hit = _protected(os.path.normpath(joined), real, forms, bool(contains), link=link) or next(
        filter(None, (_protected(path, path, forms, bool(contains)) for path in paths)), None)
    if hit is None:
        return None
    relation, place, path = hit
    message = (INSIDE_MESSAGE if relation == "inside" else CONTAINS_MESSAGE).format(target=path, place=place)
    note = VARIABLE_NOTE if LEADING_VARIABLE.match(target) else ""
    here = os.path.normpath(_joined(target, _real(folder)))
    if path != os.path.normpath(joined) and _protected(here, here, forms, bool(contains)) is None:
        note = SYMLINK_NOTE.format(target=target) + note  # a symlink in target, not one that folder goes through
    return message.replace(USER_RUNS, note + USER_RUNS)


def _landing_reason(source: str, landing: str, folder: str | None, forms: list[tuple[str, list[str]]],
                    remote: bool = False) -> str | None:
    """Why copying source so that it lands at landing could overwrite a protected place
    below landing: the source holds the same path below it, or it cannot be inspected (remote:
    it is on another machine; or a relative path from an unknown folder, None)."""
    if not source or not landing:
        return None
    if folder is None and not _absolute(landing):
        return FOLDER_MESSAGE.format(target=landing, limit=CANDIDATE_LIMIT)
    joined = os.path.join(folder or os.sep, os.path.expandvars(os.path.expanduser(landing)))
    places = _places_under(os.path.normpath(joined), _real(joined), forms)
    if not places:
        return None
    if folder is None and not remote and not _absolute(source):
        return FOLDER_MESSAGE.format(target=source, limit=CANDIDATE_LIMIT)
    given = os.path.join(folder or os.sep, os.path.expandvars(os.path.expanduser(source)))
    names = {"source": source if remote else os.path.normpath(given), "landing": os.path.normpath(joined)}
    if remote:
        state = "is on another machine"
    elif any(char in source for char in GLOB_CHARS):
        state = "is a pattern"
    elif os.path.isdir(names["source"]) and not os.access(names["source"], os.R_OK | os.X_OK):
        state = "cannot be read"  # checked first: src/. of an unreadable src cannot even be seen
    elif not os.path.lexists(given):
        state = "does not exist yet"
    elif os.path.isdir(given):
        for place, below in places:
            if os.path.lexists(os.path.join(given, below)):
                return HOLDS_MESSAGE.format(below=below, place=place, **names)
        return None
    else:
        return None  # a file holds nothing below it
    return UNSEEN_MESSAGE.format(state=state, place=places[0][0], **names)


def _follows_links(name: str, args: list[str]) -> bool:
    """Whether the command writes through a symlink that it finds where a file lands. cp does, unless it makes links
    (-s, -l), replaces the symlink (--remove-destination) or keeps what is there (-n, --update=none; an -i or -u can
    take that back)."""
    if name != "cp":
        return False
    options = _split_arguments(args, COPY_OPTIONS)[1]
    keeps = not {"-n", "--no-clobber"}.isdisjoint(options) or options.get("--update") in ("none", "none-fail")
    return not (keeps and {"-i", "--interactive", "-u"}.isdisjoint(options)) and options.keys().isdisjoint(
        {"--remove-destination", "-s", "--symbolic-link", "-l", "--link"})


def _copies_links(options: dict) -> bool:
    """Whether cp with these options copies a symlink as a symlink, which takes the place of one where it lands: with
    -P or -d, and with -r or -a too, unless -L or -H is there."""
    return {"-L", "--dereference", "-H"}.isdisjoint(options) and not options.keys().isdisjoint(
        {"-P", "--no-dereference", "-d", "-r", "-R", "--recursive", "-a", "--archive"})


def _linked_reason(source: str, landing: str, folder: str, forms: list[tuple[str, list[str]]],
                   budget: list, as_links: bool) -> str | None:
    """Why cp must not copy the folder source so that it lands at landing: a symlink that landing holds leads
    to a protected file, and source holds a file of that name, which cp writes through the symlink (not when that
    is a symlink too and as_links, see _copies_links). Only the first level of both is read. The same for a source
    with a pattern in its last part, read as the names that it matches now: every name, when its folder cannot be
    read or is a pattern too. Both folders are resolved before they are read: folder can be one that the call makes
    first, and ../x cannot be opened from there yet."""
    given = _joined(source, folder)
    part = os.path.basename(landing)
    pattern = _is_pattern(part) and part == os.path.basename(source.rstrip("/"))
    if pattern:
        given, landing = os.path.dirname(given.rstrip("/")), os.path.dirname(landing)
    given = _real(given)
    readable = os.path.isdir(given) and os.access(given, os.R_OK | os.X_OK)
    lands_in = _real(_joined(landing, folder))
    if not pattern and not os.path.isdir(given):
        return None
    try:
        with os.scandir(lands_in) as entries:
            links = [entry.name for entry in entries if entry.is_symlink()]
    except (OSError, ValueError):
        return None
    for name in links:
        path = os.path.join(given, name)
        if as_links and os.path.islink(path):
            continue
        if _matches(name, part) and (not readable or os.path.lexists(path)) if pattern else os.path.isfile(path):
            reason = _checked_reason(os.path.join(landing, name), folder, forms, False, budget, True)
            if reason:
                return reason.replace(USER_RUNS, COPY_NOTE + USER_RUNS)
    return None


class _Links:
    """What a call does with symlinks into a protected place, budget[10] (see _check_items). It may remove, rename or
    replace one by its name, but the disk does not show that to the rest of the call before it runs. So the old name
    still counts as the symlink (see _checked_reason), and a call that gives one a new name may change nothing else
    (see _renamed_reason)."""

    def __init__(self) -> None:
        self.filled = False  # the command under way is read with values of its variables
        self.ordered = True  # it runs once, and before what stands behind it in the text
        self.looped = False  # it is in a loop or a function, so it can run again, in a folder that a later cd leads to
        # the relative names of such symlinks that commands like that change, each with its kind, and the folders that
        # bash may be in after a cd there (None: any), see _again_reason
        self.again: dict[tuple[str, bool | str | None], None] = {}
        self.folders: dict[str | None, None] = {}
        self.left: dict[str, None] = {}  # the folders that a cd may have left so far: cd - leads back to one
        self.number = 0  # counts the commands as they are read
        # for the reading under way: the first such symlink that gets a new name, by which command, what else changes,
        # and whether the guard cannot tell which folder bash is in, since a cd that it does not follow
        self.state: tuple[str | None, int, str | None, bool] = (None, 0, None, False)
        self.named: dict[tuple[str, ...], str] = {}  # the symlinks removed, renamed or replaced, by their parts
        # what else has been deleted or moved away so far and, behind a first part "/", the names at which ln, mv or cp
        # have put something, each with the number of its command
        self.gone: dict[tuple[str, ...], int] = {}
        self.waived: str | None = None  # the first change of what is not there any more by then

    def change(self, what: str) -> None:
        """Note what else the call changes."""
        moved, number, other, lost = self.state
        self.state = moved, number, other or what, lost

    def move(self, link: str) -> None:
        """Note that the command under way gives link a new name."""
        moved, number, other, lost = self.state
        if self.filled and link == moved:
            return  # the command as written has counted
        if moved and number != self.number:
            self.state = moved, number, other or "mv", lost
        else:
            self.state = link, self.number, other, lost


def _spelled(path: str) -> tuple[tuple[str, ...], ...]:
    """The parts of path with the folders before its last part resolved, and as written, unless a .. can go up from
    where a symlink leads."""
    path = path.rstrip("/") or os.sep
    ways = (_link_path(path),) if os.pardir in path.split(os.sep) else (path, _link_path(path))
    return tuple(dict.fromkeys(tuple(_parts(os.path.normpath(way))) for way in ways))


def _covers(place: str, part: str) -> bool:
    """Whether a part of what the call has deleted surely takes in part, a name or a pattern."""
    return place == part or (not part.startswith(".") and "[:" not in place and (
        place == "*" or (not _is_pattern(part) and _matches(part, place))))


def _is_gone(path: str, links: _Links) -> bool:
    """Whether the call has named path, or a folder above it, among what it has deleted or moved away."""
    return any(len(place) <= len(parts) and all(map(_covers, place, parts))
               for parts in _spelled(path) for place in links.gone)


def _may_be_gone(folder: str, links: _Links) -> bool:
    """Whether a cd to folder may fail: the call has taken away the folder, or a folder or a symlink on the way to it.
    It can have made it again."""
    return _is_gone(folder, links) or any(
        parts[:n] in links.named for parts in _spelled(folder) for n in range(1, len(parts) + 1))


def _renamed_message(link: str, other: str) -> str:
    return RENAMED_MESSAGE.format(link=link, target=_real(link), other=other)


def _note_links(name: str, targets: list, folder: str, forms: list[tuple[str, list[str]]],
                links: _Links, again: bool) -> str | None:
    """Add to links what a command removes, renames or replaces by its name (the targets with None or BY_NAME), and
    give the symlink into a protected place that it gives a new name, if any. Read with values of its variables, it
    counts for such a symlink only when the call names that one outright as well. An mv of several files surely does
    no more than that when they are all there and nothing is where they land: else one of them can be behind the new
    name of a symlink before it. again says that the command can meet what it has put there itself before."""
    moved = None
    for target, contains in targets:
        if not target:
            continue
        path = _joined(target, folder)
        link, spelled = _link_path(path), _spelled(path)
        if contains not in (None, BY_NAME):
            known = False
        elif links.filled:
            known = tuple(_parts(link)) in links.named
        else:
            known = os.path.islink(link) and _target_reason(target, folder, forms, contains == BY_NAME)
        if known:
            # the call may have put another symlink there, or in the place of a folder above it: rm removes that one
            within = {(os.sep, *parts[:n]) for parts in spelled for n in range(1, len(parts) + (contains is None))}
            if not links.filled and (
                    again or any(links.gone.get(parts, links.number) < links.number for parts in within)):
                links.waived = links.waived or f"the next change of {link}"
            links.named.update(dict.fromkeys(spelled, link))
            moved = moved or (link if name == "mv" and contains == BY_NAME else None)
        elif contains == BY_NAME and name != "rmdir":  # which leaves symlinks alone
            links.gone.update(dict.fromkeys(spelled, links.number))
        # ln also puts a symlink in the place of a folder that is gone
        if (contains is None and name in ("cp", "ln", "mv")) or (
                name == "ln" and os.path.basename(target) not in ("", ".", "..") and _is_gone(path, links)):
            for parts in spelled:
                links.gone.setdefault((os.sep, *parts), links.number)
    if moved:
        sources = [_joined(target, folder) for target, contains in targets if contains == BY_NAME]
        lands = [_joined(target, folder) for target, contains in targets if contains != BY_NAME][1:]
        if len(sources) > 1 and (any(map(os.path.lexists, lands)) or not all(map(os.path.lexists, sources))):
            links.change(name)
    return moved


def _renamed_reason(links: _Links) -> str | None:
    """Why the call must not remove, rename or replace a symlink into a protected place by its name: it gives the
    symlink a new name, which the disk does not show yet, and changes something else, which can go through that name;
    or it changes something that only another of its commands has taken away, as far as the guard can tell."""
    moved, _, other, _ = links.state
    if moved and other:
        return _renamed_message(moved, other)
    return _renamed_message(next(iter(links.named.values())), links.waived) if links.named and links.waived else None


def check_path(path: Path, roots: list[Path]) -> str | None:
    """Why an Edit or Write of path must be blocked, or None to allow it (DEPTH_MESSAGE when Python's
    stack runs out)."""
    _real.cache_clear()
    _holds_run_record.cache_clear()
    _outputs_below.cache_clear()
    _first_output.cache_clear()
    given = os.path.expanduser(str(path))
    try:
        hit = _protected(os.path.abspath(given), _real(given), _root_forms(roots), contains=False,
                         literal=True)
    except RecursionError:
        return DEPTH_MESSAGE
    return PATH_MESSAGE.format(path=hit[2], place=hit[1]) if hit else None


# ------------------------------------------------------------- brace groups

def _sequence(text: str) -> list[str]:
    """The numbers of x..y or x..y..step, as bash writes them: none for letters, or for more than SEQUENCE_LIMIT."""
    first, last, *rest = text.split("..")
    try:
        low, high, step = int(first), int(last), abs(int(rest[0])) or 1 if rest else 1
    except ValueError:
        return []
    if abs(high - low) // step >= SEQUENCE_LIMIT:
        return []
    zeros = any(re.match("-?0[0-9]", number) for number in (first, last))
    width = max(len(first), len(last)) if zeros else 0
    numbers = range(low, high + 1, step) if low <= high else range(low, high - 1, -step)
    return [f"{number:0{width}d}" for number in numbers]


def _brace_group(word: str) -> tuple[int, int, list[str]] | None:
    """The first brace group bash would expand in word, as (start, end, alternatives).

    alternatives are the comma-separated parts of {a,b}, nested groups left for later, the numbers of a
    {x..y} sequence (see _sequence), or ["*"] for one that is not spelled out. Other braces stay literal, and
    ${...} is not a group. One pass pairs all the braces, so unpaired or nested ones cost no more than the
    word's length.
    """
    first = None
    opened: list[list[int]] = []  # for each open brace: its index, then the commas directly inside
    for n, char in enumerate(word):
        if char == "{":
            opened.append([n])
        elif char == "," and opened:
            opened[-1].append(n)
        elif char == "}" and opened:
            cuts = opened.pop()
            start = cuts[0]
            if (first is None or start < first[0]) and word[start - 1:start] != "$" and (
                    len(cuts) > 1 or SEQUENCE.fullmatch(word, start + 1, n)):
                first = (start, n, cuts)
    if first is None:
        return None
    start, end, cuts = first
    if len(cuts) == 1:
        return start, end, _sequence(word[start + 1:end]) or ["*"]
    bounds = [*cuts, end]
    return start, end, [word[bounds[k] + 1:bounds[k + 1]] for k in range(len(cuts))]


def _brace_fallback(word: str, start: int) -> list[str]:
    """The globs checked for a word whose brace expansion is cut short: one over the part before
    its first brace group, which begins at start, and for a word that starts with a group, one
    over the start that its absolute alternatives (/, ~ or a variable of the hook's environment)
    share, the alternatives of nested and later groups included."""
    globs = [word[:start] + "*"]
    if start == 0:
        heads = {os.path.expandvars(os.path.expanduser(text)) for text in ALTERNATIVE.findall(word)
                 if text.startswith(("/", "~", "$"))}
        absolute = [head for head in heads if os.path.isabs(head)]
        if absolute:
            globs.append(os.path.commonprefix(absolute) + "*")
    return globs


def _expand_braces(word: str, budget: list) -> tuple[list[str], list[str] | None]:
    """The words bash makes of word by brace expansion, and the globs of _brace_fallback when the word
    is to be checked as them as well (else None).

    Past BRACE_LIMIT words, for a word longer than BRACE_WORD_LIMIT, or once budget[0] (how
    many more words the expansions of the reading may make, see _check) runs out, the word is
    checked instead as the globs of _brace_fallback. Once budget[6] (the same count, spent as
    when one count served every reading, see _check) runs out, a word still expanded is also
    checked as those globs.
    """
    if "{" not in word:
        return [word], None
    first = _brace_group(word)
    if first is None:
        return [word], None
    if len(word) > BRACE_WORD_LIMIT:
        return _brace_fallback(word, first[0]), None
    done: list[str] = []
    todo = [word]
    while todo:
        current = todo.pop()
        group = _brace_group(current)
        if group is None:
            done.append(current)
            continue
        start, end, alternatives = group
        todo.extend(current[:start] + alternative + current[end + 1:]
                    for alternative in reversed(alternatives))
        budget[0] -= len(alternatives)
        budget[6] -= len(alternatives)
        if len(done) + len(todo) > BRACE_LIMIT or budget[0] < 0:
            return _brace_fallback(word, first[0]), None
    return done, _brace_fallback(word, first[0]) if budget[6] < 0 else None


def _expand_words(words: list[str], budget: list) -> list[list[str]]:
    """The words bash makes of words by brace expansion and, when budget[6] has run out for one of
    them, the same list with each such word cut to its globs (see _expand_braces): the words that a
    single brace count for every reading without substitute checked (see _check). A command is checked
    with each list."""
    whole: list[str] = []
    cut: list[str] = []
    short = False
    for word in words:
        made, globs = _expand_braces(word, budget)
        whole.extend(made)
        cut.extend(made if globs is None else globs)
        short = short or globs is not None
    return [whole, cut] if short else [whole]


# --------------------------------------------------------- splitting commands

def _heredoc_bodies(command: str, start: int, limit: int, heredocs: list, bodies: list) -> int:
    """Cut out the bodies of heredocs, the here-documents (word, whether <<- strips tabs, index in
    bodies) opened on the line before start.

    Sets each one's body in bodies and returns the index past them. A body ends at the line that
    holds only its word; without that line before limit (the end of the command, or of the `...`
    the line is in) nothing is cut out (the bodies are empty and the lines are read as commands).
    """
    pos, found = start, []
    for word, strip_tabs, index in heredocs:
        lines = []
        while True:
            if pos >= limit:
                for _, _, unfound in heredocs:
                    bodies[unfound] = ""
                return start
            end = command.find("\n", pos, limit)
            end = limit if end < 0 else end
            line = command[pos:end].rstrip("\r")
            pos = end + 1
            if (line.lstrip("\t") if strip_tabs else line) == word:
                break
            lines.append(line)
        found.append((index, "\n".join(lines)))
    for index, body in found:
        bodies[index] = body
    return min(pos, limit)  # the last line may end at limit, where a closing backtick stands


def _joins(command: str, i: int) -> bool:
    """Whether command[i] goes on the word before it: it is no blank, operator or end."""
    return i < len(command) and not command[i].isspace() and command[i] not in OPERATOR_CHARS


def _copy_word(out: list[str], end: int) -> bool:
    """Whether the digits written from out[end] on are the word of a descriptor copy (<&N or >&N), not the
    descriptor of the redirection after them: bash reads the word after the &, also across blanks, so
    >&5>f and >& 5>f are >&5 then >f. An escaped or quoted < or > is written as a stand-in (see HIDE):
    after it the & is no part of a copy."""
    while end > 0 and out[end - 1] in (" ", "\t"):
        end -= 1
    return out[max(end - 2, 0):end] in (["<", "&"], [">", "&"])


def _opens_substitution(out: list[str]) -> bool:
    """Whether a ( written after out opens a $( ): out ends in an odd number of plain $ (bash reads $$ as the
    shell's process id, so in "$$(x)" the ( is text). An escaped \\$ is written as one string with its backslash,
    and a dropped line continuation as nothing (bash runs "$\\<newline>(x)")."""
    count = 0
    while count < len(out) and out[-1 - count] == "$":
        count += 1
    return count % 2 == 1


def _tick(command: str, i: int) -> int:
    """The index of the first backtick from command[i] on that no backslash escapes, or the end: there
    bash ends a `...`, whatever quote, comment or here-document is open inside it."""
    n = len(command)
    while i < n and command[i] != "`":
        i += 2 if command[i] == "\\" else 1
    return min(i, n)


def _end_name(out: list[str], after: str) -> None:
    """Put the name of a $NAME that out ends with in braces where a quote ends it and more of the word follows (after,
    the next character): "$D"x is ${D}x, not $Dx, once the quotes are gone."""
    at = len(out)
    while after in NAME_CHARS and at and out[at - 1] in NAME_CHARS:
        at -= 1
    if 0 < at < len(out) and out[at - 1] == "$":
        out[at:] = ["{", *out[at:], "}"]


def _prepare(command: str, reading: tuple = PLAIN, seen: set | None = None) -> tuple[str, list[str]]:
    """Rewrite command so that shlex splits it the way bash would run it.

    Drops line continuations and comments, cuts out here-document bodies (returned
    separately, see BODY), turns unquoted newlines into ' ; ' (spaced, so that a line ending
    in ; does not make the ;; that ends a case item), reads unquoted backticks as $( ) and $'...'
    (outside backticks) as a plain quoted text, marks
    quoting (see QUOTED) and glued text (see GLUE), and hides quoted or escaped operator
    characters (see HIDE).

    What stands before a #, a << or the digits of a descriptor is judged from out, the text written
    so far, never from command: there a quoted or escaped character differs from a plain one, and
    a dropped line continuation or comment has left nothing (see WORD_STARTS).

    reading is (strict, inside, hard, substitute), and seen gets "quote", "heredoc" or "substitution" where
    the reading matters (see _readings; for hard see _simple_commands):
    - a quote is open where a `...` ends: it ends there too, or with strict, ValueError is raised, so
      that the command is read as one with unbalanced quotes (see _simple_commands);
    - a here-document opened before a `...` is still without a body at a newline inside it: it waits
      for the line the `...` ends on, as in bash, or its body starts right there and ends before the
      end of the command (inside 1, which can hide the closing backtick) or of the `...` (inside 2);
    - a $( ) or `...` stands inside double quotes (not after a backslash, nor a ( after $$): with
      substitute it is read as bash runs it, as a substitution outside quotes would be ($(( too), and the
      double-quoted text goes on after its ) or closing backtick; inside "`...`" a \\" is a " (bash drops
      that backslash). Else it is text.
    """
    strict, inside, hard, substitute = reading
    seen = set() if seen is None else seen
    out = []
    bodies: list = []  # None for a here-document whose line is the command's last: no body is read
    quote = ""
    backtick = False  # inside an unquoted `...`
    tick_quoted = False  # that `...` stands inside double quotes (with substitute): they go on after it
    close = 0  # where that `...` ends (see _tick)
    ticked = 0  # how many of parens were open before it
    inner = 0  # how many of heredocs were opened before it: their bodies come after the line it ends on
    # for each unquoted ( still open: whether it opens a $( ); None when a line continuation parts the $ and the (;
    # '"' for a $( that stands inside double quotes (with substitute)
    parens: list = []
    heredocs: list = []  # those opened on this line and still without a body (see _heredoc_bodies)
    i, n = 0, len(command)
    while i < n:
        char = command[i]
        if quote and backtick and i == close:  # the `...` ends here, and the quote left open in it too
            seen.add("quote")
            if strict:
                raise ValueError("a quote is open at the closing backtick")
            out.append(quote)
            quote = ""
        if quote == "'":
            quote = "" if char == "'" else quote
            out.append(HIDE.get(char, char))
        elif char == "\\":
            escaped = command[i + 1:i + 2]
            if escaped == '"' and tick_quoted:  # inside "`...`" bash reads \" as "
                i += 1
                continue
            if escaped and escaped != "\n":  # a backslash before a newline joins the lines: nothing is written
                out.append(("" if quote else QUOTED) + char + HIDE.get(escaped, escaped))
            i += 2
            continue
        elif quote and ((char == "`" and not backtick) or (char == "(" and _opens_substitution(out))):
            seen.add("substitution")  # a $( ) or `...` inside double quotes
            if not substitute:
                out.append(HIDE.get(char, char))
            elif char == "(":
                out.extend(['"', "("])  # the double-quoted text ends before the (, so its $ stays on the word
                parens.append('"')
                quote = ""
            else:
                close, inner, ticked = _tick(command, i + 1), len(heredocs), len(parens)
                out.extend(['"', TICK, " " + OPENED, " "])
                backtick, tick_quoted, quote = True, True, ""
        elif quote:
            if char == '"':
                quote = ""
                _end_name(out, command[i + 1:i + 2])
            out.append(HIDE.get(char, char))
        elif char == "'" and not backtick and _opens_substitution(out) and (ansi := ANSI_QUOTED.match(command, i)):
            out.pop()  # $'...' is written as one quoted text, without its $
            text = ANSI_ESCAPE.sub(lambda escape: ANSI_ESCAPES[escape.group(1)], ansi.group(1))
            out.append(QUOTED + "'" + "".join(HIDE.get(c, c) for c in text).replace("'", "'\\''") + "'")
            i = ansi.end()
            continue
        elif char in "'\"":
            quote = char
            _end_name(out, command[i + 1:i + 2])
            out.append(QUOTED + char)
        elif char == "#" and (not out or out[-1] in WORD_STARTS):
            end = command.find("\n", i)
            end = n if end < 0 else end
            if backtick:  # inside `...` a comment ends at the closing backtick
                end = min(end, close)
                # or before an escaped one (the only kind before close): a nested `...` may end there
                tick = command.find("`", i, end)
                end = end if tick < 0 else tick - 1
            i = end
            continue
        elif char == "\n":
            out.append(" ; ")
            if backtick and inner:
                seen.add("heredoc")
            if backtick and not (inner and inside):
                i = _heredoc_bodies(command, i + 1, close, heredocs[inner:], bodies)
            else:
                i = _heredoc_bodies(command, i + 1, close if backtick and inside == 2 else n, heredocs, bodies)
                inner = 0
                if backtick and i > close:  # the body holds the closing backtick: the `...` ends at the next one
                    close = _tick(command, i)
            del heredocs[inner:]
            continue
        elif char == "`":
            if backtick:  # a here-document still open inside ends with it, its body empty
                for _, _, index in heredocs[inner:]:
                    bodies[index] = ""
                del heredocs[inner:]
                if hard:  # a ( left open inside ends with it
                    del parens[ticked:]
                out.extend([" " + CLOSED + " ", ")" + (GLUE if tick_quoted or _joins(command, i + 1) else "")])
                if tick_quoted:  # the double-quoted text goes on
                    out.append('"')
                    quote, tick_quoted = '"', False
            else:
                close, inner, ticked = _tick(command, i + 1), len(heredocs), len(parens)
                out.extend([TICK, " " + OPENED, " "])
            backtick = not backtick
        else:
            if char in "<>":
                # the digits written right before it, also across a line continuation (1\<newline>5 is 15)
                first = len(out)
                while first > 0 and out[first - 1] in DIGITS:
                    first -= 1
                number = "".join(out[first:])
                before = out[first - 1] if first else " "
                if number and before in WORD_STARTS and before not in ("<", ">") and not _copy_word(out, first):
                    del out[first:]  # the 2 of 2>file is a file descriptor, not a word
                    # a blank where it stood keeps an operator before it apart: x&2>f is x & >f, not x &>f
                    high = len(number.lstrip("0")) > 1 and before != ")"
                    out.append(" " + HIGH if high else " ")  # HIGH: a descriptor above 9, a token of its own
            match = None
            # after a < it is the here-string <<<, also past a line continuation: <\<newline><<
            if command.startswith("<<", i) and command[i + 2:i + 3] != "<" and out[-1:] != ["<"]:
                match = HEREDOC.match(command, i)
            if match:
                out.append(f"<< {BODY}{len(bodies)}{BODY} ")
                heredocs.append((match.group(3), match.group(1) == "-", len(bodies)))
                bodies.append(None)
                i = match.end()
                continue
            if char == "(":
                parens.append(True if command[i - 1:i] == "$" else None if out[-1:] == ["$"] else False)
            # with hard, a ) in a `...` closes only a ( opened inside it
            elif char == ")" and parens and not (hard and backtick and len(parens) <= ticked):
                substitution = parens.pop()
                if substitution == '"':  # the double-quoted text goes on, on the same word
                    out.extend([")" + GLUE, '"'])
                    quote = '"'
                    i += 1
                    continue
                if substitution is not False and _joins(command, i + 1):  # the text after $( ) is on its word
                    # after $\<newline>( ) the words are split as before, but the text starts no word: "" is written
                    out.extend([")" + GLUE] if substitution else [")", ""])
                    i += 1
                    continue
            out.append(char)
        i += 1
    return "".join(out), bodies


def _tokens(command: str, reading: tuple, seen: set) -> tuple[list[str], list[str]]:
    text, bodies = _prepare(command, reading, seen)
    lexer = shlex.shlex(text, posix=True, punctuation_chars=True)
    lexer.whitespace_split = True
    lexer.commenters = ""
    return list(lexer), bodies


def _is_operator(token: str) -> bool:
    return bool(token) and all(char in OPERATOR_CHARS for char in token)


def _split_operators(tokens: list[str]) -> list[str]:
    """tokens with each run of operator characters split into bash's operators (see OPERATORS). Quoted
    or escaped operator characters are hidden (see HIDE), so they stay in their words."""
    split: list[str] = []
    for token in tokens:
        if not _is_operator(token) or token in OPERATORS:
            split.append(token)
            continue
        i = 0
        while i < len(token):  # each operator character is an operator itself, so a size always fits
            size = next(size for size in (3, 2, 1) if token[i:i + size] in OPERATORS)
            split.append(token[i:i + size])
            i += size
    return split


def _case_header(words: list[str]) -> bool:
    """Whether words are `case WORD` after reserved words only (then, do, ! ...). words still
    hold their QUOTED marks, so a quoted "case" or "then" does not count. A real header is
    short; the bound keeps a long run of words cheap."""
    return 2 <= len(words) <= 18 and words[-2] == "case" and all(word in RESERVED_WORDS for word in words[:-2])


def _command(words: list[str], writes: list[str], reads: list[str], piped: bool, shell: bool = True,
             sure: bool = True, chained: bool = False) -> tuple:
    """A simple command as _simple_commands returns it: its words lose their QUOTED marks."""
    return [word.replace(QUOTED, "") for word in words], writes, reads, piped, shell, sure, chained


def _alternatives(items: list, words: list[str], bars: list[int]) -> list[str]:
    """For a pattern that turns out to be none: add the words before each of its | to items as
    commands piped into the next, and return the words after the last |."""
    cuts = [0, *bars]
    for start, end in zip(cuts, bars):
        if end > start:
            items.append(_command(words[start:end], [], [], True, False, False))
    return words[cuts[-1]:]


def _close_groups(groups: list, index: int) -> list | None:
    """Close groups[index:], compound commands open one inside the other; the outermost, or None."""
    closed = groups[index:]
    for entry in closed:
        entry[3] = False
    del groups[index:]
    return closed[0] if closed else None


def _end_group(groups: list, entry: list) -> list | None:
    """Close entry and the compound commands left open inside it; entry, or None when it was closed
    already. An open entry is in groups, looked for from the top: each step closes one."""
    if not entry[3]:
        return None
    index = len(groups) - 1
    while groups[index] is not entry:
        index -= 1
    return _close_groups(groups, index)


def _unsure(groups: list) -> bool:
    """Whether the commands in the innermost open compound command may not run (see _simple_commands)."""
    return bool(groups) and groups[-1][4]


def _may_fail(redirected: int, writes: list[str]) -> bool:
    """Whether a redirection of the command so far can fail (see _simple_commands): one that can by
    its kind, or a write into a file other than /dev/null."""
    return redirected > 1 or any(write != "/dev/null" for write in writes)


def _simple_commands(command: str, reading: tuple = PLAIN, seen: set | None = None) -> list:
    """Split command on ;, &&, ||, |, &, parentheses and newlines, a run of operator characters as bash
    splits it (true;>f is true ; >f, see OPERATORS). reading and seen are _prepare's. bash ends a `...`
    at its closing backtick whatever is open inside it. Where a ( , a $( or a case is still open there
    (it would take the ) written for the backtick, and the words after the `...` would leave their
    command), or a ) inside the `...` closes what was opened before it, seen gets "open". With hard,
    the last of reading, the closing backtick ends what is open inside, and such a ) is read as a ;.

    Returns "(" and ")" around each subshell, GROUP and GROUP_END around each compound command that
    bash runs in a subshell (piped on either side of the |, or run after &) or may skip (its closer
    has a redirection that can fail, as in { ...; } <file), the closer's writes again right after that
    GROUP (bash opens them before the compound runs, as in { cd x; } >f), BACKGROUND and GROUP_END
    around each list with && or || that ends in &, "$(" and ")" around the
    commands of each $( ), `...`, <( ) or >( ) substitution, CASE where a case statement starts, and
    for each simple command (redirections alone count too) a tuple (words, the files its
    redirections write, the here-document bodies it reads, whether its output is piped into the
    next command, whether it runs in the shell itself (not in a pipeline or after &), whether it
    surely runs once the commands before it have (not after ||, nor in a branch of an if, a loop's
    body, a case body, a function's body or a compound command after && or ||, nor with a
    redirection that can fail, after which bash skips the command: any but a write that needs no
    descriptor but its own (>, >>, >|, &> or >&FILE; _check asks that its file is /dev/null) and a
    copy of descriptor 0, 1 or 2, each on a descriptor from 0 to 9 (see HIGH)), whether it follows
    &&). A substitution comes before the command
    it is part of, which keeps the words around it, the substitution itself read as SUBSTITUTED.
    Case patterns are left out, and a | after the ) or } that ends a group pipes the group's last
    command.

    A compound command opens where a command may start, also after time, time -p and !, and as the
    body of name() or function name; a closer counts only as a command's first word and for an
    opener of its own kind; after a redirection a word does neither.
    """
    seen = set() if seen is None else seen
    hard = reading[2]
    try:
        tokens, bodies = _tokens(command, reading, seen)
    except ValueError:  # unbalanced quotes: bash refuses most of these; check the words anyway,
        # a quoted "case" still quoted, and a lone quote mark gone
        tokens, bodies = _tokens(command.replace("'", QUOTED).replace('"', QUOTED), reading, seen)
        tokens = [token for token in tokens if token.replace(QUOTED, "")]
    items: list = []
    words: list[str] = []  # with their QUOTED marks until _command drops them
    writes: list[str] = []
    reads: list[str] = []
    redirect = previous = ""
    # 1 when the command so far has a redirection (a word after it opens and closes nothing), 2 when
    # it has one that can fail
    redirected = 0
    bars: list[int] = []  # where in words each | of the pattern so far falls
    last = None  # the index in items of the last command; None after a ( or $(
    slot = glued = ""  # where the last word went ("words", "writes", "drop"); the same for a $( ) just closed
    after_pipe = after_or = after_and = False  # the command so far follows a |, a || or a &&
    leading = True  # the command so far holds reserved words only (or time, time -p), so a compound command may open
    naming = 0  # 1 after function at a command's start, 2 after its name: a compound command then is its body
    # The compound commands open, innermost last: [where in items it starts, after a |, its opener, whether
    # it is still open, whether the commands in it may not run (see _unsure), the begun before it].
    groups: list[list] = []
    begun: list = [0, False]  # where in items the list of commands so far begins, and whether it has a && or a ||
    closing = None  # the compound command that the command so far closes (a }, fi, done or esac)
    # the stretches of items that a subshell runs, each with the files its closer's redirections write (see GROUP),
    # or None for a list in the background
    wraps: list[tuple[int, int, list[str] | None]] = []
    # What is open, innermost last: ["(", groups open, begun] a subshell; ["$(", words, writes, reads,
    # redirected, slot, after_pipe, after_or, after_and, leading, closing, groups open, begun] a substitution,
    # with what the command it is part of had so far; ["case", state, depth, group] a case statement,
    # whose state is "start" (a pattern comes next), "pattern" or "body", depth counts the ( open
    # inside a pattern, as in @(a|b), and group is its entry in groups.
    nest: list[list] = []
    ticks: list[int] = []  # where in nest the $( of each `...` still open is
    queue = deque(_split_operators(tokens))
    while queue:
        token = queue.popleft()
        if token == OPENED:
            ticks.append(len(nest) - 1)
            continue
        if token == CLOSED:
            if ticks and len(nest) > ticks[-1] + 1:  # a ( , $( or case is still open in the `...`
                seen.add("open")
                if hard and nest[-1][0] == "case":  # it ends here, a pattern left open read as commands
                    entry = nest.pop()
                    _end_group(groups, entry[3])
                    if entry[1] != "body":
                        count = len(items)
                        words, bars = _alternatives(items, words, bars), []
                        last = len(items) - 1 if len(items) > count else last
                    queue.appendleft(token)
                    continue
                if hard:
                    queue.extendleft((token, ")"))  # a ) for it, then CLOSED again
                    continue
            if ticks:
                ticks.pop()
            continue
        if token == ")" and ticks and not (nest and nest[-1][0] == "case" and nest[-1][1] != "body"):
            index = len(nest) - 1
            while index >= 0 and nest[index][0] == "case":
                index -= 1
            if index <= ticks[-1]:  # it would close the `...` it is in, or what was opened before that
                seen.add("open")
                token = ";" if hard else token
        joins, glued = glued, ""
        held, slot = slot, ""
        if token.startswith(GLUE):  # text right after the ) of a $( ): it goes on the same word
            token = token[len(GLUE):]
            held_words = words if joins == "words" else writes if joins == "writes" else []
            if held_words:
                part = token.translate(UNHIDE)
                held_words[-1] += part if joins == "words" else part.replace(QUOTED, "")
                slot, previous = joins, token
                continue
            if joins == "drop" or not token:
                continue
        if token == HIGH:  # a descriptor above 9: the redirection that follows can fail
            redirected, leading, previous = 2, False, token
            continue
        top = nest[-1] if nest else [""]
        substitution = token in ("<(", ">(") or (token == "(" and previous.endswith("$"))
        previous = token
        if top[0] == "case" and top[1] != "body" and _is_operator(token) and not substitution and (
                token not in ("|", "(", ")", ";") or (token == ";" and top[1] == "pattern")):
            _end_group(groups, nest.pop()[3])  # no pattern goes on like this, and bash refuses it: read on as commands
            top = nest[-1] if nest else [""]
            count = len(items)
            words, bars = _alternatives(items, words, bars), []
            last = len(items) - 1 if len(items) > count else last
        if substitution:
            held_words = words if held == "words" else writes if held == "writes" else []
            if token == "(" and held_words and held_words[-1].endswith("$"):
                held_words[-1] = held_words[-1][:-1] + SUBSTITUTED  # the word $( ) is part of
            nest.append(["$(", words, writes, reads, redirected, held if token == "(" else "drop", after_pipe,
                         after_or, after_and, leading, closing, len(groups), begun])
            items.append("$(")
            last, begun = None, [len(items), False]
            words, writes, reads, redirect, redirected = [], [], [], "", 0
            after_pipe = after_or = after_and = False
            leading, closing = True, None
        elif top[0] == "case" and top[1] != "body":  # where a pattern goes: it runs nothing
            if token == "(" and top[1] == "start":
                top[1] = "pattern"  # the optional ( before a pattern
            elif token == "(":
                top[2] += 1
            elif token == ")" and top[2]:
                top[2] -= 1
            elif token == ")":
                words, bars, top[1], leading = [], [], "body", True
            elif token == "|":
                bars.append(len(words))
            elif token == "esac" and top[1] == "start":
                closing = _end_group(groups, nest.pop()[3])
            elif not _is_operator(token):
                words.append(token.translate(UNHIDE))  # dropped at its ), but a command if bash refuses
                slot, top[1] = "words", "pattern"
        elif not _is_operator(token):
            mark = BODY_MARK.fullmatch(token)
            slot = "drop"
            word = token.translate(UNHIDE).replace(QUOTED, "")
            if redirect in WRITE_REDIRECTS or (redirect == ">&" and not (word.isdigit() or word == "-")):
                writes.append(word)  # >&FILE writes FILE (the n of n>& is dropped by _prepare)
                slot = "writes"
                redirected = 2 if redirect == "<>" else redirected  # <> reads too
            elif redirect and mark:
                redirected = 2  # a here-document: bash may fail to set it up
                index = int(mark.group(1))
                if index < len(bodies) and bodies[index] is not None:
                    reads.append(bodies[index])
            elif redirect:  # what <, <<< or <& reads, the 1 of >&1 or the - of >&-
                redirected = redirected if redirect in (">&", "<&") and word in SAFE_DESCRIPTORS else 2
            elif token == "esac" and top[0] == "case" and not words and not redirected:
                closing = _end_group(groups, nest.pop()[3])
            elif token == "in" and not redirected and _case_header(words):
                # a | before the case is the compound's
                groups.append([len(items), after_pipe, "case", True, True, begun])
                nest.append(["case", "start", 0, groups[-1]])
                items.append(CASE)
                words, bars, after_pipe, begun = [], [], False, [len(items), False]
            else:
                if leading and token in OPENERS:  # a | before the command is the compound's
                    body = naming == 2 or (not words and items[-2:] == ["(", ")"])  # it runs when it is called
                    unsure = body or after_or or after_and or _unsure(groups)
                    groups.append([len(items), after_pipe, token, True, unsure, begun])
                    after_pipe, begun = False, [len(items), False]
                elif not words and not redirected and groups and groups[-1][2] in CLOSERS.get(token, ()):
                    closing = _close_groups(groups, len(groups) - 1)
                elif leading and token in BRANCHES and groups:
                    groups[-1][4] = True  # a branch of an if, or a loop's body
                timed = token == "time" or (token in ("-p", "--") and words[-1:] in (["time"], ["-p"]))
                naming = 1 if leading and token == "function" else 2 if naming == 1 else 0
                leading = leading and (token in RESERVED_WORDS or timed or naming > 0)
                words.append(token.translate(UNHIDE))
                slot = "words"
            redirect = ""
        elif token in ("(", ")"):
            if words or writes or reads or redirected:
                last = len(items)
                items.append(_command(words, writes, reads, False, not after_pipe,
                                      not (after_or or _unsure(groups) or redirected > 1), after_and))
            if closing is not None and (closing[1] or _may_fail(redirected, writes)):
                wraps.append((closing[0], len(items), writes))
            words, writes, reads, redirect, redirected = [], [], [], "", 0
            after_pipe = after_or = after_and = False  # a subshell's first command, or a | or ; still to come
            leading, closing = True, None  # after a ), a { opens a function's body
            if token == "(":
                nest.append(["(", len(groups), begun])
                last, begun = None, [len(items) + 1, False]
            else:
                while nest and nest[-1][0] not in ("(", "$("):
                    _end_group(groups, nest.pop()[3])  # a case statement left open inside it
                if nest and nest[-1][0] == "$(":  # the command resumes after its substitution
                    (_, words, writes, reads, redirected, glued, after_pipe, after_or, after_and, leading, closing,
                     depth, begun) = nest.pop()
                    _close_groups(groups, depth)
                elif nest:
                    _, depth, begun = nest.pop()
                    _close_groups(groups, depth)
            items.append(token)
        elif token == ";" and (after_pipe or after_or or after_and) and not (words or writes or reads or redirected):
            continue  # a newline after a |, || or &&: the list goes on (bash refuses a written ; there)
        elif set(token) <= SEPARATOR_CHARS:
            piped = "|" in token and "||" not in token
            ends_group = (words == ["}"] and closing is not None) or (not words and items[-1:] == [")"])
            if piped and last is not None and ends_group:
                items[last] = (*items[last][:3], True, *items[last][4:])  # ( ... ) | or { ...; } |: the group's last
            if words or writes or reads or redirected:
                last = len(items)
                items.append(_command(words, writes, reads, piped, not (piped or after_pipe or token == "&"),
                                      not (after_or or _unsure(groups) or redirected > 1), after_and))
            if closing is not None and (closing[1] or piped or token == "&" or _may_fail(redirected, writes)):
                wraps.append((closing[0], len(items), writes))  # { ...; } | x, x | { ...; }, { ...; } & or <file
            begun = closing[5] if closing is not None else begun
            if token in ("&&", "||"):
                begun[1] = True
            elif not piped:
                if token == "&" and begun[1]:
                    wraps.append((begun[0], len(items), None))
                begun = [len(items), False]
            words, writes, reads, redirect, redirected = [], [], [], "", 0
            after_pipe, after_or, after_and = piped, token == "||", token == "&&"
            leading, closing = True, None
            if top[0] == "case" and token in (";;", ";&", ";;&"):
                top[1] = "start"
        else:
            redirect, redirected, leading = token, redirected or 1, False
    if nest and nest[-1][0] == "case" and nest[-1][1] != "body":  # a pattern left open: bash refuses it
        words = _alternatives(items, words, bars)
    if words or writes or reads or redirected:
        items.append(_command(words, writes, reads, False, not after_pipe,
                              not (after_or or _unsure(groups) or redirected > 1), after_and))
    if closing is not None and (closing[1] or _may_fail(redirected, writes)):
        wraps.append((closing[0], len(items), writes))
    for part in reversed(nest):  # left open: close it, and check the command a substitution is part of
        if part[0] in ("(", "$("):
            items.append(")")
        if part[0] == "$(" and (part[1] or part[2] or part[3]):
            items.append(_command(part[1], part[2], part[3], False, not part[6],
                                  not (part[7] or _unsure(groups) or part[4] > 1), part[8]))
    if not wraps:
        return items
    starts = Counter((start, own is None) for start, end, own in wraps if end > start)
    ends = Counter(end for start, end, _ in wraps if end > start)
    # bash opens a closer's redirections before the compound runs: they are checked where it starts too, as a
    # command of their own (taken as piped, so that _feeds_shell reads on past it)
    opened: dict = {}
    for start, end, own in wraps:
        if end > start and own:
            opened.setdefault(start, []).append(_command([], own, [], True))
    wrapped: list = []
    for index, item in enumerate(items):
        wrapped += [GROUP_END] * ends[index] + [BACKGROUND] * starts[index, True] + [GROUP] * starts[index, False]
        wrapped += opened.get(index, [])
        wrapped.append(item)
    return wrapped + [GROUP_END] * ends[len(items)]


def _parse_option(words: list[str], i: int, takes_value: set[str]) -> tuple[list[tuple[str, str | None]], int]:
    """The (option, value or None) pairs in words[i], and the index after it and its value.

    Reads getopt style: -n 19, -n19, -Eu root, --signal=KILL, --signal KILL.
    """
    option = words[i]
    following = words[i + 1] if i + 1 < len(words) else ""
    if option.startswith("--"):
        key, equals, value = option.partition("=")
        if equals:
            return [(key, value)], i + 1
        if key in takes_value:
            return [(key, following)], i + 2
        return [(key, None)], i + 1
    pairs: list[tuple[str, str | None]] = []
    for n in range(1, len(option)):
        key = "-" + option[n]
        if key in takes_value:
            attached = option[n + 1:]
            return ([*pairs, (key, attached)], i + 1) if attached else ([*pairs, (key, following)], i + 2)
        pairs.append((key, None))
    return pairs, i + 1


def _split_arguments(args: list[str], takes_value: set[str]) -> tuple[list[str], dict[str, str | None]]:
    """A command's operands, and its options with their values (None for a flag)."""
    operands: list[str] = []
    options: dict[str, str | None] = {}
    i = 0
    while i < len(args):
        if args[i] == "--":
            operands.extend(args[i + 1:])
            break
        if args[i].startswith("-") and args[i] != "-":
            pairs, i = _parse_option(args, i, takes_value)
            options.update(pairs)
        else:
            operands.append(args[i])
            i += 1
    return operands, options


def _split_string(text: str) -> list[str]:
    try:
        return shlex.split(text)
    except ValueError:
        return text.split()


def _unsubstituted(word: str) -> str:
    """word as it reads if its substitutions print nothing, as is assumed for the words that
    decide the command ($(true)rm runs rm)."""
    return word.replace(SUBSTITUTED, "")


def _substituted(word: str) -> bool:
    """Whether word is nothing but substitutions: what they print may be nothing, and bash then
    drops the word, so a word after it can be the command."""
    return bool(word) and not _unsubstituted(word)


def _unknown_folder(value: str) -> bool:
    """Whether a folder value holds a command substitution, quoted ("$(...)", "`...`") or not
    (SUBSTITUTED): the folder it names is unknown, so the guard keeps the current one."""
    return "$(" in value or "`" in value


def _command_words(words: list[str]) -> tuple[list[str], str | None, bool, bool]:
    """Drop leading NAME=value assignments, reserved words (and function NAME before a function's
    body), substitutions and wrappers with their options.

    Returns the command's words, the first read as if its substitutions print nothing; the
    folder that env -C, sudo -D or conda run --cwd sets, if any; and whether a wrapper other than
    SHELL_WRAPPERS runs the command, or one of these may not run it (bash's time takes no option
    but -p, and command -v or -V only names it); and whether such a folder holds a substitution: it is
    unknown then, so the folder stays as it was (see _unknown_folder).
    """
    words = list(words)
    chdir = None
    wrapped = unknown = False
    start = True  # only reserved words, function NAME and time [-p] so far: bash's command position
    i = 0
    while i < len(words):
        if words[i] in RESERVED_WORDS or (words[i] == "function" and start):
            i += 2 if words[i] == "function" else 1
            continue
        if ASSIGNMENT.match(words[i]) or _substituted(words[i]):
            i, start = i + 1, False
            continue
        name = os.path.basename(_unsubstituted(words[i]))
        start = start and name == "time"
        if name in CONDA_RUNNERS and words[i + 1:i + 2] == ["run"]:
            wrapped = True
            i += 2
            while i < len(words) and words[i].startswith("-"):
                if words[i] == "--":
                    i += 1
                    break
                pairs, i = _parse_option(words, i, CONDA_RUN_OPTIONS)
                for key, value in pairs:
                    if key == "--cwd" and value is not None:
                        if _unknown_folder(value):
                            unknown = True
                        else:
                            chdir = value if chdir is None else os.path.join(chdir, value)
            continue
        if name not in WRAPPERS:
            break
        wrapped = wrapped or name not in SHELL_WRAPPERS
        takes_value, values = WRAPPERS[name]
        i += 1
        while i < len(words) and words[i].startswith("-"):
            if words[i] == "--":
                i += 1
                break
            pairs, i = _parse_option(words, i, takes_value)
            for key, value in pairs:
                wrapped = wrapped or (name == "time" and key != "-p") or (name == "command" and key in ("-v", "-V"))
                if value is not None and key in CHDIR_OPTIONS.get(name, ()):
                    if _unknown_folder(value):
                        unknown = True
                    else:
                        chdir = value if chdir is None else os.path.join(chdir, value)
                elif value is not None and name == "env" and key in ("-S", "--split-string"):
                    words[i:i] = _split_string(value)  # env -S splits its string into words
        start = start and not wrapped
        i += values
    if i < len(words):
        words[i] = _unsubstituted(words[i])
    return words[i:], chdir, wrapped, unknown


def _operands(args: list[str]) -> list[str]:
    """The arguments that are not options: everything after --, and a lone -."""
    operands, options_done = [], False
    for arg in args:
        if options_done or arg == "-" or not arg.startswith("-"):
            operands.append(arg)
        elif arg == "--":
            options_done = True
    return operands


def _shell_operands(args: list[str]) -> tuple[bool, list[str]]:
    """For a shell or source: whether -c was given, and the arguments after the options."""
    has_c, i = False, 0
    while i < len(args) and args[i][:1] in ("-", "+") and len(args[i]) > 1:
        option = args[i]
        i += 1
        if option == "--":
            break
        if option.lstrip("-") in BASH_FILES:
            i += 1
        elif not option.startswith("--") and option[1:] not in BASH_OPTIONS:
            has_c = has_c or (option.startswith("-") and "c" in option)
            i += option.count("o") + option.count("O")  # letters together, as in -euo pipefail: each takes a word
    return has_c, args[i:]


def _stdin_shell(words: list[str]) -> bool:
    """Whether words run a shell that reads its commands from stdin (a shell without -c)."""
    words = _command_words(words)[0]
    return bool(words) and os.path.basename(words[0]) in SHELLS and not _shell_operands(words[1:])[0]


def _feeds_shell(items: list, n: int) -> bool:
    """Whether the command at items[n], or one its output is piped into, is a stdin shell.

    The commands of a substitution, which come before the command it is part of, are passed over.
    """
    depth = 0
    for item in items[n:]:
        if item == "$(" or (item in ("(", GROUP, BACKGROUND) and depth):
            depth += 1
        elif item in (")", GROUP_END) and depth:
            depth -= 1
        elif not depth and not isinstance(item, str):
            words, piped = item[0], item[3]
            if _stdin_shell(words):
                return True
            if not piped:
                return False
    return False


def _folder_arguments(args: list[str]) -> tuple[list[str], list[str]]:
    """The options and the operands of cd, pushd or popd as bash reads them: the options come
    first, and end at --, at a lone - or at the first other word."""
    i = 0
    while i < len(args) and args[i].startswith("-") and args[i] not in ("-", "--"):
        i += 1
    return args[:i], args[i + 1:] if args[i:i + 1] == ["--"] else args[i:]


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _enters(path: str) -> bool:
    """Whether the user can enter path, walked as written (the kernel does not shorten a/..): every
    part of it exists and can be searched, and it is a folder. Each path is looked at once a hook
    call, like _shortens: check_bash clears what is kept (see _holds_run_record)."""
    try:
        return os.path.isdir(path) and os.access(path, os.X_OK)
    except (OSError, ValueError):
        return False


@lru_cache(maxsize=None)  # Python 3.8's functools has no cache decorator
def _shortens(path: str) -> bool:
    """Whether bash can drop each .. of the absolute path with the part before it, as a cd without
    -P does first: the path up to each .. must be a folder then."""
    if ".." not in path:
        return True
    kept: list[str] = []
    for part in path.split(os.sep):
        if part == "..":
            if kept and not os.path.isdir(os.sep + os.sep.join(kept)):
                return False
            del kept[-1:]
        elif part not in ("", "."):
            kept.append(part)
    return True


def _enter(operand: str, folder: str, alone: bool = True, physical: bool = False) -> list[tuple[str, bool]]:
    """The folders that cd or pushd OPERAND may go to from folder, each with whether the guard is
    sure bash goes there or to another folder returned as sure: bash takes the arguments and the
    operand is the only one (alone), it names the folder outright (no variable the hook cannot
    expand, no pattern, not empty), and the user can enter it by the path as written, joined to
    folder and not shortened (every part exists, with search permission: the kernel walks a/.. through
    a). One that holds a substitution is unknown: bash may stay, or go where the text reads as written.

    Without -P bash first shortens the path (a/.. is dropped where a is a folder) and goes to the
    result, the first folder returned. Where it cannot shorten the path, or cannot enter the result,
    it walks the path as written instead and ends in the physical folder (symlinks resolved): that
    one is possible too, and the guard is sure of neither. With cd -P, or an option that may hold it
    (physical), bash walks the path as written: where that leads elsewhere than the shortened path,
    both spellings are returned, both as sure when bash can walk it."""
    target = _resolve(operand, folder)
    if _unknown_folder(operand):
        return [(folder, False), (target, False)]
    written = os.path.expandvars(os.path.expanduser(operand))
    plain = alone and bool(written) and "$" not in written and not any(char in written for char in GLOB_CHARS)
    joined = os.path.join(folder, written)  # as the kernel walks it
    if physical:
        real = _real(joined)
        walks = plain and _enters(joined)
        return [(target, walks)] if real == target else [(target, walks), (real, walks)]
    if not plain:
        return [(target, False)]
    enters = _enters(target)
    walks = enters if joined == target else _enters(joined)
    if enters and _shortens(joined):
        return [(target, walks)]
    real = _real(joined) if walks else target
    return [(target, False)] if real == target else [(target, False), (real, False)]


def _change_folder(name: str, args: list[str], folder: str, stack: tuple | None) -> tuple[list, tuple | None]:
    """The folders bash may be in after cd, pushd or popd ARGS from folder, each with whether the
    guard is sure bash goes there or to another of them returned as sure (see _enter), and bash's
    folder stack after it.

    A stack is a pair (top, the stack below), None when empty, or LOST when the guard has lost
    track of it: a folder taken from LOST is None (unknown). `cd -` (see BACK), and the +N, -N and -n forms of
    pushd and popd, are not followed: the folder stays. bash refuses popd or pushd alone on an
    empty stack, popd DIR, two folders, and an option it does not know, so the guard is not sure of
    these: it is sure only of -L, -P and -- for cd (any other option, also -e, -@ or letters put
    together, counts as unknown), and of -- for pushd and popd.
    """
    options, operands = _folder_arguments(args)
    if name == "cd":
        if operands and operands[0] in BACK:
            return [(folder, False)], stack
        known = all(option in ("-L", "-P") for option in options)
        physical = any(option != "-L" for option in options)  # -P, or letters that may hold it
        return _enter(operands[0] if operands else "~", folder, known and len(operands) <= 1, physical), stack
    if "-n" in args or any(arg[:1] in "+-" and arg[1:].isdigit() for arg in args):
        return [(folder, False)], stack
    if name == "pushd" and operands:
        return _enter(operands[0], folder, not options and len(operands) == 1), (folder, stack)
    if stack is None:
        return [(folder, False)], stack
    if stack is LOST:
        return [(None, False)], stack
    if name == "popd":
        return [(stack[0], not options and not operands)], stack[1]
    return [(stack[0], not options)], (folder, stack[1])  # pushd alone swaps the folder and the top of the stack


def _bounded(places: list) -> list | None:
    """places once each (see _check), or None past CANDIDATE_LIMIT. A stack is told apart by its
    identity: hashing a deep one would cost its depth."""
    unique = list({(folder, id(stack)): (folder, stack) for folder, stack in places}.values())
    return unique if len(unique) <= CANDIDATE_LIMIT else None


def _union(first: list | None, second: list | None) -> list | None:
    """The places in first or second (see _check)."""
    return None if first is None or second is None else _bounded(first + second)


def _is_untold(args: list[str], values: dict) -> bool:
    """Whether the guard cannot tell where cd, pushd or popd ARGS leads: back (-, $OLDPWD), to a number in the folder
    stack, by a pattern, or to what a substitution prints or a variable holds that has no value in values or in the
    hook's environment."""
    known = {"PWD", *values, *os.environ} - {"OLDPWD"}
    for arg in args:
        text = VARIABLE.sub(lambda match: "" if (match.group(1) or match.group(2)) in known else match.group(),
                            os.path.expanduser(arg))
        if text == "-" or text[:1] == "~" or (text[:1] in "+-" and text[1:].isdigit()) or any(
                char in text for char in "$`" + GLOB_CHARS):
            return True
    return False


def _moved(name: str, args: list[str], places: list | None, certain: bool, budget: list) -> tuple[list | None, bool]:
    """The places bash may be in after cd, pushd or popd ARGS (see _check), and whether the guard
    is sure that bash goes to one of them from each place before (a cd -P through a symlink gives
    two for one: the folder as written and the physical one).

    certain says that bash surely runs the command, in the shell itself. When it does not, or the
    guard is not sure where it goes, the place before it stays possible too. From unknown places
    (None), only a certain cd that the guard follows into an absolute folder tells where bash is,
    with its folder stack LOST.
    """
    unknown = places is None
    if places is None:
        operands = _folder_arguments([_with_folder(arg, None, budget) for arg in args])[1]
        target = os.path.expandvars(os.path.expanduser(operands[0] if operands else "~"))
        if name != "cd" or not certain or not os.path.isabs(target):
            return None, False
        places = [(os.sep, LOST)]
    moved, sure = [], True
    for folder, stack in places:
        outcomes, after = _change_folder(name, [_with_folder(arg, folder, budget) for arg in args], folder, stack)
        followed = all(ok for _, ok in outcomes)
        sure = sure and followed
        if not (certain and followed):
            moved.append((folder, stack))  # bash may not run it, or it may fail
        for to, _ in outcomes:
            if to is None:
                return None, False
            moved.append((to, after))
    if unknown and not sure:
        return None, False
    return _bounded(moved), sure


def _new_shell(folders: list[str] | None) -> list | None:
    """The places of a new shell started in one of folders, None when unknown (see _check)."""
    return None if folders is None else [(folder, None) for folder in folders]


def _find_targets(args: list[str]) -> list[tuple[str, bool | str]]:
    """The start folders of a find that deletes (-delete, or -exec/-execdir with rm, rmdir, unlink or shred, which
    get the paths it finds), as in _targets. With -L or -follow it goes on behind the symlinks to folders that it
    finds, unless -maxdepth keeps it in the start folder, or it takes dead symlinks alone (-type l before it deletes,
    not negated and without an or). shred writes through a symlink that is a start folder itself."""
    runs = {n: os.path.basename(args[n + 1]) for n, arg in enumerate(args[:-1]) if arg in ("-exec", "-execdir")}
    deletes = [n for n, arg in enumerate(args) if arg == "-delete" or runs.get(n) in DELETERS]
    if not deletes:
        return []
    i = 0
    how: bool | str = THROUGH if "-follow" in args else True
    while i < len(args) and (args[i] in ("-H", "-L", "-P", "-D") or args[i].startswith("-O")):
        how = THROUGH if args[i] == "-L" else True if args[i] in ("-H", "-P") else how
        i += 2 if args[i] == "-D" else 1
    pairs, tests = set(zip(args, args[1:])), args[:deletes[0]]
    before = set(zip(tests, tests[1:]))
    if not pairs.isdisjoint((("-maxdepth", "0"), ("-maxdepth", "1"))) or (
            ("-type", "l") in before and {"-o", "-or", ","}.isdisjoint(args)
            and before.isdisjoint(itertools.product(("!", "-not"), ("-type", "(", "!", "-not")))):
        how = True
    starts = []
    for arg in args[i:]:
        if arg.startswith("-") or arg in ("(", "!", ","):
            break
        starts.append((arg, how))
    starts += [(start, False) for start, _ in starts if "shred" in runs.values()]
    return starts or [(".", how)]


def _is_folder(path: str, folder: str) -> bool:
    """Whether a destination is a folder: it ends in / or exists as one, where the kernel finds it (.. after a symlink
    goes up from its target) or, from a folder that the call makes first, as the path reads."""
    return path.endswith("/") or os.path.isdir(_joined(path, folder)) or os.path.isdir(_resolve(path, folder))


def _landing(source: str, destination: str) -> str:
    """Where a source copied into a folder destination lands: a subfolder of its own name,
    or the destination itself for src/. and src/.. (cp and rsync merge their contents)."""
    base = os.path.basename(source.rstrip("/"))
    return destination if base in ("", ".", "..") else os.path.join(destination, base)


def _listing(directory: str) -> list[tuple[str, bool]] | None:
    """The names in directory, each with whether it is a folder (through a symlink too); None when
    it cannot be read or holds more than GLOB_LIMIT names."""
    names: list[tuple[str, bool]] = []
    try:
        with os.scandir(directory) as entries:
            for entry in entries:
                if len(names) == GLOB_LIMIT:
                    return None
                names.append((entry.name, entry.is_dir()))
    except (OSError, ValueError):
        return None
    return names


def _guessed(source: str, filled: bool) -> bool:
    """Whether source, read with values of its variables (filled), ends in a pattern, when _pattern_names has given no
    names for it: where these land is then a guess, which blocks nothing. As written, such a copy is blocked."""
    return filled and _is_pattern(os.path.basename(source.rstrip("/")))


def _pattern_names(source: str, folder: str, reading: list | None) -> tuple[str, list[str]] | None:
    """For a copy's source with a pattern in its last part: its folder part and the names there
    that bash could match under any glob options (any case, as with nocaseglob; dot files too, as
    with dotglob; with a trailing /, folders only). None keeps it a pattern.

    reading is the call's budget (see _check) while the files on disk are still those the copy
    will meet, or when the copy is read with values of its variables (see _guessed), else None. The
    pattern also stays as it is when it matches nothing (bash then
    passes it on unchanged, and a match may still appear), when its folder holds more than
    GLOB_LIMIT names or the call's NAMES_LIMIT is spent, and when it cannot be matched faithfully
    here: ** (recursive with globstar), a pattern in a folder part, one that starts with a dot
    (older bash also matches . and ..), a [:class:], or a match that holds a glob character.
    """
    if reading is None or reading[1] < 1 or "**" in source:
        return None
    trail = source.endswith("/")
    head, last = os.path.split(os.path.expandvars(os.path.expanduser(source)).rstrip("/"))
    if (not any(char in last for char in GLOB_CHARS) or any(char in head for char in GLOB_CHARS)
            or last.startswith(".") or "[:" in last):
        return None
    directory = os.path.join(folder, head)  # not normalised: .. after a symlink goes up from its target
    spelled = ("spelled", directory)
    if spelled not in reading[2]:
        reading[2][spelled] = _real(directory)  # the folder the kernel lists, however it is spelled
    key = reading[2][spelled]
    if key not in reading[2]:
        if reading[1] < GLOB_LIMIT:  # a listing reads up to GLOB_LIMIT names: only while they can be compared
            return None
        reading[2][key] = _listing(directory)
        if reading[2][key] is None:
            reading[1] -= GLOB_LIMIT
    entries = reading[2][key]
    if entries is None or len(entries) > reading[1]:
        return None
    reading[1] -= max(len(entries), 1)
    lower = last.lower()
    names = [name for name, is_dir in entries
             if (is_dir or not trail) and (_matches(name, last) or _matches(name.lower(), lower))]
    if not names or any(char in name for name in names for char in GLOB_CHARS):
        return None
    return head, names


def _names_reason(head: str, names: dict, destination: str, whole: bool, folder: str,
                  forms: list[tuple[str, list[str]]], budget: list) -> str | None:
    """_landing_reason for the names that a pattern was read as in folder head (see
    _pattern_names), copied to destination: each into a subfolder of its own name or, when whole,
    into the destination itself.

    The places below the destination are searched once for all the names. A name whose landing
    is a symlink is also checked through it: the roots below where it leads, and the run outputs
    there, which all such checks of a call search within budget[4] folders. The names are read
    where the kernel finds them (.. after a symlink in head goes up from its target).
    """
    joined = os.path.join(folder, os.path.expandvars(os.path.expanduser(destination)))
    landing = os.path.normpath(joined)
    base = os.path.join(folder, head)  # not normalised, as in _pattern_names
    shown = os.path.normpath(base) if os.pardir not in Path(base).parts else _real(base)

    def check(name: str, inner: str, place: str, where: str) -> str | None:
        source = os.path.join(base, name)
        found = {"source": os.path.join(shown, name), "landing": where, "place": place}
        if os.path.isdir(source) and not os.access(source, os.R_OK | os.X_OK):
            return UNSEEN_MESSAGE.format(state="cannot be read", **found)
        if os.path.lexists(os.path.join(source, inner)):
            return HOLDS_MESSAGE.format(below=inner, **found)
        return None

    for place, below in _places_under(landing, _real(joined), forms):
        first, _, rest = below.partition(os.sep)
        pairs = [(name, below) for name in names] if whole else [(first, rest)] if rest and first in names else []
        for name, inner in pairs:
            reason = check(name, inner, place, landing if whole else os.path.join(landing, name))
            if reason:
                return reason
    for name in names if not whole else ():
        link = os.path.join(joined, name)
        if os.path.islink(link):
            target = _real(link)
            for place, below in _places_under(target, target, forms, budget[4]):
                reason = check(name, below, place, os.path.normpath(link))
                if reason:
                    return reason
    return None


def _remote_path(operand: str) -> str | None:
    """For an rsync operand on another machine (HOST:PATH, USER@HOST:PATH, HOST::PATH or
    rsync://HOST/PATH), the PATH there; None for a local operand."""
    if operand[:8].lower() == "rsync://":
        return operand[8:].partition("/")[2]
    match = REMOTE.match(operand)
    return operand[match.end():] if match else None


def _copy_targets(name: str, args: list[str], folder: str, reading: list | None, filled: bool) -> tuple:
    """mv, cp, install and ln: the targets (the destination, where each source lands in a
    folder destination, and the sources of mv), as in _targets; each (source, landing, False) of mv, cp and
    install; and the names that patterns among the sources were read as (see _pattern_names),
    by (their folder part, the destination, whether they land in the destination itself)."""
    operands, options = _split_arguments(args, INSTALL_OPTIONS if name == "install" else COPY_OPTIONS)
    if name == "install" and ("-d" in options or "--directory" in options):
        return [(operand, False) for operand in operands], [], {}  # install -d creates every operand
    destination, whole = options.get("-t") or options.get("--target-directory"), False
    if destination:
        sources, into = operands, True
    elif name == "ln" and len(operands) == 1:  # ln TARGET links into the working folder
        sources, destination, into = operands, os.path.basename(operands[0].rstrip("/")), False
    else:
        sources, destination = operands[:-1], (operands[-1] if operands else "")
        whole = not WHOLE.isdisjoint(options)  # it lands at the destination
        if name == "ln" and ("-n" in options or "--no-dereference" in options):  # and so does ln -n at a symlink
            whole = whole or _is_pattern(destination) or os.path.islink(_link_path(_joined(destination, folder)))
        into = not whole and bool(destination) and _is_folder(destination, folder)
    targets: list = [(source, BY_NAME) for source in sources] if name == "mv" else []
    # mv and ln put a new file or link in the place of a symlink, which then has no name unless they keep it; a pattern
    # can still match one to a folder, and then they put it into that
    renews = (name in ("mv", "ln") or "--remove-destination" in options) and KEEPS_OLD.isdisjoint(options) and (
        into or whole or not _is_pattern(destination)
        or not any(map(os.path.isdir, _through_links(_joined(destination, folder), True))))
    targets.append((destination, None if renews and not into else False))
    if not destination or (name == "ln" and not into):
        return targets, [], {}
    # cp -r src/db parent/ merges into parent/db, cp -r src/. dest/ and cp -rT src dest into dest
    landings: dict = {}
    groups: dict = {}
    for source in dict.fromkeys(sources):
        read = _pattern_names(source, folder, reading)
        if read is None:
            landings[(source, _landing(source, destination) if into else destination, False)] = None
        else:  # each name once, whatever the patterns that matched it
            groups.setdefault((read[0], destination, not into), {}).update(dict.fromkeys(read[1]))

    def stays(path: str) -> bool:
        """Whether ln leaves path as it is: it puts no link in the place of a folder, but -b renames that. A pattern
        in the names of links says nothing more than the destination."""
        return KEEPS_OLD.isdisjoint(options) and (
            _is_pattern(path) or (os.path.isdir(path) and not os.path.islink(path)))

    # only cp writes through a symlink: mv, ln and install replace it (a single name of install is checked as if it
    # did not). Where cp lands a pattern in a folder named outright, _linked_reason looks at the symlinks there.
    names_only = name != "cp" or (into and not _is_pattern(destination))
    targets += [(landing, None if renews or (names_only and _is_pattern(landing)) else False)
                for source, landing, _ in landings
                if not _guessed(source, filled) and (name != "ln" or not stays(_joined(landing, folder)))]
    as_links = name == "cp" and _copies_links(options)
    for (head, _, lands_whole), names in groups.items():
        for item in names if not lands_whole else ():
            replaces = renews or (as_links and os.path.islink(_joined(os.path.join(head, item), folder)))
            targets.append((os.path.join(destination, item), None if replaces else False))
    return (targets, [], {}) if name == "ln" else (targets, list(landings), groups)


def _rsync_targets(args: list[str], folder: str, reading: list | None, filled: bool) -> tuple:
    """rsync writes into its destination; --delete* also empties it, and
    --remove-source-files deletes the sources. Also each (source, landing, whether the source is
    on another machine): a source ending in / (or /.) lands in the destination itself, any other
    in its subfolder of a folder; and the names local patterns were read as, as in
    _copy_targets. An operand on another machine is no local target, and nothing lands here from
    a copy to one."""
    operands, options = _split_arguments(args, RSYNC_OPTIONS)
    if len(operands) < 2 or "-n" in options or "--dry-run" in options:
        return [], [], {}  # with one operand rsync only lists files, and a dry run changes nothing
    sources, destination = operands[:-1], operands[-1]
    removed = [(source, True) for source in sources
               if "--remove-source-files" in options and _remote_path(source) is None]
    if _remote_path(destination) is not None:
        return removed, [], {}
    deletes = any(key.startswith("--delete") or key == "--del" for key in options)
    into = _is_folder(destination, folder)
    landings: dict = {}
    groups: dict = {}
    for source in dict.fromkeys(sources):
        remote = _remote_path(source)
        whole = not into or source.endswith("/")
        read = None if remote is not None else _pattern_names(source, folder, reading)
        if read is None:
            named = source if remote is None else remote  # the name it lands under
            landings[(source, destination if whole else _landing(named, destination), remote is not None)] = None
        else:
            groups.setdefault((read[0], destination, whole), {}).update(dict.fromkeys(read[1]))
    # rsync goes through a symlink that is the destination, and replaces one below it
    targets: list = [(destination, deletes), (destination, False)]
    targets += [(landing, deletes or (None if _is_pattern(landing) else False))
                for source, landing, _ in landings if not _guessed(source, filled)]
    targets += [(os.path.join(destination, item), deletes) for key, names in groups.items() if not key[2] for item in names]
    return targets + removed, list(landings), groups


def _compressor_targets(name: str, args: list[str]) -> list[tuple[str, bool | str | None]]:
    """The files an in-place compressor rewrites (all of a folder with -r): none with a flag
    that only reads, nor when an output option keeps them (bgzip -o, and zstd or unzstd -o
    without --rm); and the file the output option names."""
    operands, options = _split_arguments(args, COMPRESSORS[name])
    outputs = [value for key, value in options.items() if key in OUTPUT_OPTIONS.get(name, ()) and value]
    if name != "bgzip":  # zstd reads -o=FILE as FILE
        outputs = [value[1:] if value.startswith("=") else value for value in outputs]  # Python 3.8's str has no method to remove a prefix
    written = [(value, False) for value in outputs if value]
    keeps_inputs = bool(written) and (name == "bgzip" or "--rm" not in options)
    if keeps_inputs or any(key in READ_ONLY_FLAGS and value is None for key, value in options.items()):
        return written
    how: bool | str | None = None if name in LINK_KEEPERS else False
    if "-r" in options or "--recursive" in options:  # with -f it goes into the folders behind symlinks as well
        how = THROUGH if "-f" in options or "--force" in options else True
    return [(operand, how) for operand in operands if operand != "-"] + written


def _sed_targets(args: list[str]) -> list[tuple[str, bool | None]]:
    """The files sed -i or --in-place rewrites, as in _targets: the operands after the script (which is the
    first operand unless -e, -f, --expression or --file gives it). It puts a new file in the place of a symlink,
    unless --follow-symlinks is there; with a suffix the symlink stays, under a new name."""
    in_place, suffix, scripted, operands = False, False, False, []
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg == "--":
            operands += args[i:]
            break
        if arg.startswith("--"):
            key, equals, value = arg.partition("=")
            in_place, suffix = in_place or key == "--in-place", suffix or (key == "--in-place" and bool(value))
            scripted = scripted or key in ("--expression", "--file")
            if key in ("--expression", "--file", "--line-length") and not equals:
                i += 1
        elif arg.startswith("-") and arg != "-":
            for n, letter in enumerate(arg[1:], 1):
                if letter == "i":  # -i[SUFFIX]: the rest of the word is the suffix
                    in_place, suffix = True, suffix or bool(arg[n + 1:])
                    break
                if letter in "efl":  # the rest of the word, or else the next word, is the value
                    scripted = scripted or letter != "l"
                    i += 0 if arg[n + 1:] else 1
                    break
        else:
            operands.append(arg)
    if not in_place:
        return []
    return [(file, None if "--follow-symlinks" not in args and (not suffix or _is_pattern(file)) else False)
            for file in (operands if scripted else operands[1:])]


def _below(folder: str, path: str) -> str:
    """path as a command reads it from folder ("" for the folder it starts in)."""
    return os.path.join(folder, path) if folder and not _absolute(path) else path


def _tar_targets(args: list[str]) -> list[tuple[str, bool | str]]:
    """Where tar -x (--extract, --get) extracts: each -C or --directory folder, taken one after
    the other, else the working folder; nothing with -O (--to-stdout). Without -x, --remove-files
    deletes what tar packs: each operand, read from the last -C folder before it; with -h (--dereference) what is
    behind symlinks too."""
    extract, to_stdout, removes, how, folders, packed = False, False, False, BY_NAME, [""], []
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg == "--":
            packed += [_below(folders[-1], operand) for operand in args[i:]]
            break
        if arg.startswith("--"):
            key, equals, value = arg.partition("=")
            extract = extract or key in ("--extract", "--get")
            to_stdout = to_stdout or key == "--to-stdout"
            removes = removes or key == "--remove-files"
            how = THROUGH if key == "--dereference" else how
            if key in TAR_OPTIONS and not equals:
                value, i = (args[i] if i < len(args) else ""), i + 1
            if key == "--directory":
                folders.append(_below(folders[-1], value))
            continue
        old_style = i == 1 and not arg.startswith("-")  # tar xzf a.tar.gz: values follow in order
        if not old_style and (not arg.startswith("-") or len(arg) < 2):
            packed.append(_below(folders[-1], arg))
            continue
        letters = arg if old_style else arg[1:]
        for n, letter in enumerate(letters):
            extract = extract or letter == "x"
            to_stdout = to_stdout or letter == "O"
            how = THROUGH if letter == "h" else how
            if letter not in TAR_VALUE_LETTERS:
                continue
            if old_style or not letters[n + 1:]:
                value, i = (args[i] if i < len(args) else ""), i + 1
            else:
                value = letters[n + 1:]
            if letter == "C":
                folders.append(_below(folders[-1], value))
            if not old_style:
                break
    if extract:
        return [] if to_stdout else [(target, False) for target in folders[1:] or ["."]]
    return [(target, how) for target in packed] if removes else []


def _unzip_targets(args: list[str]) -> list[str]:
    """Where unzip extracts: -d DIR, else the working folder. Nothing in the modes that only
    list, test or print (-l, -t, -v, -z, -Z, and -c and -p to stdout)."""
    destination = "."
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg.startswith("--") or not arg.startswith("-") or len(arg) < 2:
            continue
        for n, letter in enumerate(arg[1:], 1):
            if letter in "lptvczZ":
                return []
            if letter in "Pd":  # the rest of the word, or else the next word, is the value
                value = arg[n + 1:]
                if not value:
                    value, i = (args[i] if i < len(args) else ""), i + 1
                destination = value if letter == "d" else destination
                break
    return [destination or "."]


def _option_pairs(args: list[str], takes_value: set[str]) -> list[tuple[str, str | None]]:
    """Every (option, value or None) in args, in order and with repeats, up to --."""
    pairs: list[tuple[str, str | None]] = []
    i = 0
    while i < len(args) and args[i] != "--":
        if args[i].startswith("-") and args[i] != "-":
            found, i = _parse_option(args, i, takes_value)
            pairs += found
        else:
            i += 1
    return pairs


def _wget_targets(args: list[str]) -> list[str]:
    """What wget writes: the -O file and the -P folder, else the working folder; nothing with -O -."""
    pairs = _option_pairs(args, {"-O", "--output-document", "-P", "--directory-prefix"})
    documents = [value or "" for key, value in pairs if key in ("-O", "--output-document")]
    prefixes = [value or "" for key, value in pairs if key in ("-P", "--directory-prefix")]
    if "-" in documents:
        return []  # written to stdout
    return documents + prefixes or ["."]


def _curl_targets(args: list[str]) -> list[str]:
    """What curl writes: each -o file, and with -O the working folder (or --output-dir)."""
    pairs = _option_pairs(args, {"-o", "--output", "--output-dir"})
    folder = next((value for key, value in reversed(pairs) if key == "--output-dir" and value), "")
    files = [os.path.join(folder, value) for key, value in pairs
             if key in ("-o", "--output") and value and value != "-"]
    if any(key in ("-O", "--remote-name", "--remote-name-all") for key, _ in pairs):
        files.append(folder or ".")
    return files


def _zip_targets(args: list[str]) -> list[tuple[str, str]]:
    """What zip -m (--move) deletes once it is packed: the operands after the archive, and with -r what is behind
    symlinks too, unless -y keeps them as symlinks. The value of an option (-b DIR, -x PATTERN) counts as an
    operand too, which can only add a target."""
    long = {arg for arg in args if arg.startswith("--")}
    letters = "".join(ZIP_VALUE.split(arg[1:], 1)[0] for arg in args if arg.startswith("-") and arg not in long)
    if "m" not in letters and "--move" not in long:
        return []
    recursive = "r" in letters or "--recurse-paths" in long
    how = THROUGH if recursive and "y" not in letters and "--symlinks" not in long else BY_NAME
    return [(operand, how) for operand in _operands(args)[1:]]


def _rename_targets(args: list[str]) -> list[str]:
    """The files that rename renames: the operands after the expression, which is the first one unless
    Perl's rename gets it with -e or -E. Nothing with -n, --no-act or --nono, which stand before it."""
    keys: set[str] = set()
    i = 0
    while i < len(args) and args[i].startswith("-") and args[i] != "--":
        pairs, i = _parse_option(args, i, {"-e", "-E"})
        keys.update(key for key, _ in pairs)
    if not keys.isdisjoint(("-n", "--no-act", "--nono")):
        return []
    operands = _operands(args[i:])
    return operands if not keys.isdisjoint(("-e", "-E")) else operands[1:]


def _repository(start: str, folder: str) -> str:
    """The top folder of the repository that start is in (the nearest one at or above it that holds
    .git), or start itself when there is none."""
    here = _real(os.path.join(folder, os.path.expandvars(os.path.expanduser(start))))
    while not os.path.lexists(os.path.join(here, ".git")):
        if os.path.dirname(here) == here:
            return start or "."
        here = os.path.dirname(here)
    return here


def _git_targets(args: list[str], folder: str) -> list[str]:
    """What git clean and git stash -u (-a) take away: the paths they are given, else the working folder
    for clean and the whole repository for stash. Files that git ignores count as well, although clean
    without -x and stash -u leave them. Nothing with clean -n, nor for any other command of git.

    -C moves the working folder, and --work-tree is taken as one more. In a path a * of git's own
    matches a / too, so the path is read as everything that starts like it (out/*.log as out/*); one that
    starts with : (:/ is the top folder) can mean any path of the repository."""
    top, tree, i = "", "", 0
    while i < len(args) and args[i].startswith("-"):
        key, equals, value = args[i].partition("=")
        i += 1
        if key in ("-h", "--help"):
            return []
        if key in GIT_OPTIONS and not equals:
            value, i = (args[i] if i < len(args) else ""), i + 1
        if key == "-C" and not _unknown_folder(value):
            top = _below(top, value)
        elif key == "--work-tree" and not _unknown_folder(value):
            tree = value
    command, rest = args[i:i + 1], args[i + 1:]
    if command == ["clean"]:
        paths, options = _split_arguments(rest, {"-e", "--exclude"})
        if not options.keys().isdisjoint(("-n", "--dry-run", "-h", "--help")):
            return []
    elif command == ["stash"]:
        action = rest[0] if rest and not rest[0].startswith("-") else ""
        paths, options = _split_arguments(rest[1:] if action else rest, STASH_OPTIONS)
        if action not in ("", "push", "save") or options.keys().isdisjoint(
                ("-u", "--include-untracked", "-a", "--all")):
            return []
        if action == "save":
            paths = []  # the words after its options are the message
    else:
        return []
    starts = [_below(top, tree), top] if tree else [top]
    if not paths:
        if command == ["stash"]:
            return [_repository(starts[0], folder)]
        return [os.path.join(starts[0], "") or "."]  # with a / at its end: git goes into a symlink to the folder
    targets = []
    for path in paths:
        if path.startswith(":"):
            targets.append(_repository(starts[0], folder))
            continue
        cut = min((path.index(char) for char in GLOB_CHARS if char in path), default=-1)
        targets += [_below(start, path if cut < 0 else path[:cut] + "*") for start in starts]
    return targets


def _targets(name: str, args: list[str], folder: str, reading: list | None = None, filled: bool = False) -> tuple:
    """The paths a command deletes, moves or writes, each with whether a protected place
    inside the path counts too (or None, BY_NAME or THROUGH, see _target_reason); for a copy,
    each (source, where it lands, whether the source is on another machine); and the names
    that patterns among a copy's sources were read as (see _copy_targets), when reading is the call's
    budget (see _pattern_names; for filled see _guessed)."""
    if name == "shred":  # the values of -n and -s are no files
        files = _split_arguments(args, SHRED_OPTIONS)[0]
        return [(arg, contains) for arg in files for contains in (True, False)], [], {}  # it writes through a symlink
    if name in DELETERS:
        return [(arg, BY_NAME) for arg in _operands(args)], [], {}
    if name == "find":
        return _find_targets(args), [], {}
    if name == "git":
        return [(arg, BY_NAME) for arg in _git_targets(args, folder)], [], {}
    if name == "zip":
        return _zip_targets(args), [], {}
    if name == "sed":
        return _sed_targets(args), [], {}
    if name in RENAMERS:
        return [(arg, BY_NAME) for arg in _rename_targets(args)], [], {}
    if name == "tar":
        return _tar_targets(args), [], {}
    if name in ("mv", "cp", "install", "ln"):
        return _copy_targets(name, args, folder, reading, filled)
    if name == "rsync":
        return _rsync_targets(args, folder, reading, filled)
    if name in COMPRESSORS:
        return _compressor_targets(name, args), [], {}
    paths: list[str] = []
    if name == "truncate":  # the values of -s and -r are no files to write
        paths = _split_arguments(args, TRUNCATE_OPTIONS)[0]
    elif name == "tee":
        paths = _operands(args)
    elif name == "dd":
        paths = [arg.split("=", 1)[1] for arg in args if arg.startswith("of=")]
    elif name == "unzip":
        paths = _unzip_targets(args)
    elif name == "wget":
        paths = _wget_targets(args)
    elif name == "curl":
        paths = _curl_targets(args)
    return [(path, False) for path in paths], [], {}


def _runs_snakemake(name: str, args: list[str]) -> bool:
    """Whether the command is snakemake, python -m snakemake, or launch.py (run directly or by python)."""
    if name in ("snakemake", "launch.py"):
        return True
    if not PYTHON.match(name):
        return False
    skip = False
    for n, arg in enumerate(args):
        if skip:
            skip = False
        elif arg in ("-W", "-X"):  # python options that take a value
            skip = True
        elif arg == "-m":
            return args[n + 1:n + 2] == ["snakemake"]
        elif arg.startswith("-m"):
            return arg[2:] == "snakemake"
        elif not arg:
            continue  # a substitution that prints nothing (args are read as in _command_reason)
        elif not arg.startswith("-"):
            return os.path.basename(arg) == "launch.py"
        elif arg.startswith("-c"):
            return False  # python -c runs inline code
    return False


def _deleting_flag(args: list[str]) -> str | None:
    """The Snakemake flag in args that deletes outputs, also when abbreviated."""
    for arg in args:
        key = arg.split("=", 1)[0]
        for flag, shortest in SNAKEMAKE_DELETES:
            if key.startswith(shortest) and flag.startswith(key):
                return flag
    return None


def _command_reason(words: list[str], folders: list[str] | None, forms: list[tuple[str, list[str]]],
                    scripts: list[str], budget: list, fresh: bool = True, nested: list | None = None) -> str | None:
    """Why the simple command words must be blocked, or None. folders are those bash may run it in,
    None when unknown (see _check); fresh as in _check, and nested the memo that _check takes as parent."""
    name, args = os.path.basename(words[0]), words[1:]
    if name in SHELLS or name in ("source", "."):
        has_c, given = _shell_operands(args)
        rest = list(itertools.dropwhile(_substituted, given))  # see _command_words
        if len(rest) < len(given) or not (has_c and name in SHELLS):
            budget[10].change(name)  # the guard does not read all that it runs
        if has_c and name in SHELLS:
            return _check(rest[0], _new_shell(folders), forms, scripts, budget, fresh, nested)[0] if rest else None
        for expanded in _expand_words(rest, budget):  # bash's words, then a single brace count's (see _expand_words)
            called = [_unsubstituted(word) for word in expanded]
            if called and os.path.basename(called[0]) in scripts and "--run" in called[1:]:
                return CLEANUP_MESSAGE.format(name=os.path.basename(called[0]))
        return None
    links, moved = budget[10], None
    reading = budget if folders is not None and (links.filled or (fresh and len(folders) == 1)) else None
    for expanded in _expand_words(args, budget):  # bash's words, then a single brace count's (see _expand_words)
        flags = [_unsubstituted(arg) for arg in expanded]  # read like the command name (see _command_words)
        if name in scripts and "--run" in flags:
            return CLEANUP_MESSAGE.format(name=name)
        flag = _deleting_flag(flags) if _runs_snakemake(name, flags) else None
        if flag:
            return SNAKEMAKE_MESSAGE.format(flag=flag)
        for folder in [None] if folders is None else folders:
            given = [_with_folder(arg, folder, budget) for arg in expanded]
            targets, landings, groups = _targets(name, given, folder or os.sep, reading, links.filled)
            for target, contains in dict.fromkeys(targets):  # each once: a repeated one reads the disk again
                reason = _checked_reason(target, folder, forms, contains, budget)
                if reason:
                    return _with_notes(reason, name, target, folder, len(folders or ()) > 1 or links.state[3])
            for source, landing, remote in dict.fromkeys(landings):
                if _guessed(source, links.filled):
                    continue
                reason = _landing_reason(source, landing, folder, forms, remote)
                if reason:
                    return reason
            for (head, destination, whole), names in groups.items():
                reason = _names_reason(head, names, destination, whole, folder or os.sep, forms, budget)
                if reason:
                    return reason
                for item in names:
                    landing = destination if whole else os.path.join(destination, item)
                    landings.append((os.path.join(head, item), landing, False))
            options = _split_arguments(given, COPY_OPTIONS)[1] if name in ("cp", "ln") else {}
            for source, landing, _ in dict.fromkeys(landings) if _follows_links(name, given) else ():
                reason = _linked_reason(source, landing, folder or os.sep, forms, budget, _copies_links(options))
                if reason:
                    return reason
            again = links.looped and name == "ln" and NAMES_LINK.isdisjoint(options)
            moved = _note_links(name, targets, folder or os.sep, forms, links, again) or moved
    if moved:
        links.move(moved)
    elif name not in QUIET and not (name == "mkdir" and links.ordered and not links.state[0]):
        links.change(name)
    return None


def _with_notes(reason: str, name: str, target: str, folder: str | None, unsure: bool) -> str:
    """reason with what can help before USER_RUNS, for a target of the command name in folder. unsure says that bash
    can be in another folder."""
    note, joined = GIT_NOTE if name == "git" else "", _joined(target, folder or os.sep)
    link, named = os.path.islink(_link_path(joined)), target.rstrip("/")
    if name in ("ln", "mv", "rm", "unlink") and named != target and os.path.islink(_link_path(joined.rstrip("/"))):
        note = SLASH_NOTE.format(link=named)
    elif name == "ln" and (link or any(map(os.path.isdir, _through_links(joined, True)))):
        note = LINK_NOTE.format(link=target)
    elif name == "cp" and link:
        note = COPY_NOTE
    if unsure and not _absolute(target):
        note += FOLDERS_NOTE
    return reason.replace(USER_RUNS, note + USER_RUNS)


def _checked_reason(target: str, folder: str | None, forms: list[tuple[str, list[str]]],
                    contains: bool | str | None, budget: list, guess: bool = False) -> str | None:
    """_target_reason, read once a hook call for each target, folder and kind: budget[3] holds
    those already allowed (the disk does not change while the guard checks). An absolute target
    reads the same from every folder; a relative one from an unknown folder (None) is blocked. What the guard only
    guesses (with guess, for a value of a variable, or behind a symlink that a pattern matches) does not count
    where the call has taken it away before; budget[10] keeps the change, for a call that also names a symlink into
    a protected place outright. It keeps the relative names that a loop or a function changes, too, where only the
    symlink changes: see _again_reason."""
    target, links = _with_folder(target, folder, budget), budget[10]
    absolute = _absolute(target)
    if folder is None and target and not absolute:
        return FOLDER_MESSAGE.format(target=target, limit=CANDIDATE_LIMIT)
    head = os.path.dirname(target)
    if (links.state[3] and not absolute) or (
            os.pardir in head.split("/") and any(char in os.path.expandvars(head) for char in "$`")):
        # what is a symlink here can be the place itself where bash is, or where $X/.. leads
        contains = {None: False, BY_NAME: True}.get(contains, contains)
    if (links.looped or budget[5]) and not absolute and contains in (None, BY_NAME):
        strict = (target, folder, contains == BY_NAME)
        if strict not in budget[3] and _target_reason(*strict[:2], forms, strict[2]):
            links.again[target, contains] = None
        else:
            budget[3].add(strict)
    key = (target, os.sep if absolute or folder is None else folder, contains)
    if key in budget[3]:
        return None
    reason = _target_reason(target, key[1], forms, contains)
    if reason is None:
        budget[3].add(key)
        return None
    path = _joined(target, key[1])
    spelled = _spelled(path)
    change = f"the change of {os.sep + os.sep.join(spelled[0])}"
    for above in (parts[:n] for parts in spelled for n in range(1, len(parts) + 1)):
        if above in links.named:
            return _renamed_message(links.named[above], change)
    if (guess or links.filled or _target_reason(target, key[1], forms, contains, linked=False) is None) and _is_gone(
            path, links):
        links.waived = links.waived or change
        return None
    return reason


def _with_folder(word: str, folder: str | None, budget: list) -> str:
    """word with $PWD replaced by folder, which bash is in when it reads the word (None, unknown: by ., so that
    the path is a relative one). It stays as written when the call is read with the hook's own $PWD (budget[11]).
    A command substitution that the plain reading keeps as text becomes SUBSTITUTED: that text is no path."""
    word = PWD.sub(lambda _: folder or os.curdir, word) if budget[11] else word
    return SUBSTITUTION.sub(lambda _: SUBSTITUTED, word) if "$(" in word or "`" in word else word


def _with_folders(words: list[str], moved: bool, places: list | None, budget: list) -> list:
    """The ways to read words that name $PWD and that run elsewhere than in places, the shell's: each (words, the
    places to start from). moved: env -C or the like runs them in another folder. bash fills in $PWD
    before that, and before eval or a new shell reads its text, unless it stands in single quotes, which
    the guard no longer sees: so such a text is read as written too. In all other words
    _command_reason fills in $PWD itself, and the only way is (words, places)."""
    nested = os.path.basename(words[0]) in SHELLS or words[0] == "eval"
    if not budget[11] or not places or not (moved or nested) or not any(map(PWD.search, words)):
        return [(words, places)]
    filled = [([_with_folder(word, place[0], budget) for word in words], [place]) for place in places]
    return [(words, places), *filled] if nested else filled


def _filled(words: list[str], values: dict, left: list):
    """words with the variables that the call has set replaced by their values: one list for each choice of
    values, at most CHOICES_LIMIT, and none when words name no such variable. First come choices that hold each
    value of each variable at least once, the newest of all of them first, then the others. values:
    name -> the values so far; left[0]: how many such lists the call may still make, besides the first for each
    words (see FILLED_COMMANDS)."""
    uses = [name for word in words for pair in VARIABLE.findall(word) for name in pair if name in values]
    names = list(dict.fromkeys(uses))
    if not names or len(uses) * max(len(value) for name in names for value in values[name]) > FILLED_LIMIT:
        return

    def fill(word: str, chosen: dict) -> str:
        return VARIABLE.sub(lambda match: chosen.get(match.group(1) or match.group(2), match.group()), word)

    known = [values[name][::-1] for name in names]
    each = [tuple(some[n % len(some)] for some in known) for n in range(max(map(len, known)))]
    others = itertools.islice(itertools.product(*known), CHOICES_LIMIT)
    for n, choice in enumerate(itertools.islice(dict.fromkeys(itertools.chain(each, others)), CHOICES_LIMIT)):
        if n and left[0] <= 0:  # the newest of all is always read
            return
        left[0] -= 1
        yield [fill(word, dict(zip(names, choice))) for word in words]


def _set_values(lead: list[str], words: list[str], values: dict, left: list, folders: list | None = None) -> None:
    """Add to values what a command sets: each NAME=value alone, before a command or after export and the
    like, and the words of a for loop. An empty value, and one that holds a substitution, are left out. The newest
    VALUES_LIMIT are kept, the newest last, also where they are made from the values of another variable.
    $PWD in a value is each of folders, those bash may be in now: it can be in another one when the value is used.
    Without folders it stays as written."""
    given = []  # (name, value)
    for word in lead + (words[1:] if words and words[0] in DECLARERS else []):
        if ASSIGNMENT.match(word):
            name, _, value = word.partition("=")
            if name.endswith("+"):  # NAME+=value goes on after each value so far, or after none
                given += [(name[:-1], old + value) for old in values.get(name[:-1], ("",))]
            else:
                given.append((name, value))
    loop = words[:1] in (["for"], ["select"]) and words[2:3] == ["in"]
    if loop:
        given = [(words[1], value) for value in words[3:]]
    if folders:
        given = [(name, text) for name, value in given
                 for text in dict.fromkeys(PWD.sub(lambda _, to=folder: to, value) for folder in folders)]
    for name, value in given:
        made = [words[0] for words in itertools.islice(_filled([value], values, left), VALUES_LIMIT)]
        for text in made[::-1] or [value]:
            for part in [text, *text.split()] if loop else [text]:  # for D in $LIST: each word of it
                if part and not _unknown_folder(part):
                    known = tuple(value for value in values.get(name, ()) if value != part)
                    values[name] = (*known, part)[-VALUES_LIMIT:]


def _again_reason(forms: list[tuple[str, list[str]]], budget: list) -> str | None:
    """Why a relative name that a loop or a function changes, a symlink into a protected place, must be blocked, or
    None: when it runs again, a cd there can have led to another folder, where that name is the place itself. So it
    is after a cd that can have failed (see FAILED_CD)."""
    links = budget[10]
    names, folders, state = links.again, links.folders, links.state
    links.again, links.folders, links.state = {}, {}, (*state[:3], False)
    for (target, contains), folder in itertools.product(names, folders):
        reason = _checked_reason(target, folder, forms, contains, budget)
        if reason:
            return _with_notes(reason, "", target, folder, True)
    links.state = state
    return None


def _filled_reason(raw: list[str], writes: list[str], places: list | None, forms: list[tuple[str, list[str]]],
                   scripts: list[str], budget: list, nested: list | None) -> str | None:
    """Why the command raw, or one of the files it writes, must be blocked when its variables have the values
    that the call gave them, or None. The words that brace expansion makes here are not counted. The value can be an
    old one, which the call has replaced since, so the message carries VARIABLE_NOTE, or PATTERN_NOTE for a pattern."""
    folders = None if places is None else list(dict.fromkeys(folder for folder, _ in places))
    spent = budget[0], budget[6]
    reason, before, budget[10].filled = None, budget[10].filled, True
    if not before:  # what it reads for patterns is not taken from what the plain reading may read
        budget[1], budget[4], budget[9][1:] = budget[9][1], budget[9][2], [budget[1], budget[4]]
    for made in _filled(writes, budget[7], budget[9]):
        for target in dict.fromkeys(word for expanded in _expand_words(made, budget) for word in expanded):
            for folder in [None] if folders is None else folders:
                found = None if reason else _checked_reason(target, folder, forms, False, budget)
                unsure = len(folders or ()) > 1 or budget[10].state[3]
                reason = reason or (found and _with_notes(found, "", target, folder, unsure))
    at = max(0, len(raw) - len(_command_words(raw)[0]))  # where the command stands: RM="rm -rf"; X=1 nice $RM x
    for made in _filled(raw, budget[7], budget[9]):
        if reason:
            break
        words, chdir, _, unknown = _command_words(
            [*made[:at], *(part for word in made[at:at + 1] for part in word.split()), *made[at + 1:]])
        for given, start in _with_folders(words, bool(chdir), places, budget) if words else ():
            if reason:
                break
            if given[0] == "eval":
                reason = _check(" ".join(given[1:]), start, forms, scripts, budget, False, nested)[0]
            else:
                reason = _command_reason(given, _started_in(chdir, unknown, start, budget), forms, scripts, budget,
                                         False, nested)
    budget[0], budget[6] = spent
    budget[10].filled = before
    if not before:
        budget[1], budget[4], budget[9][1:] = budget[9][1], budget[9][2], [budget[1], budget[4]]
    if reason and VARIABLE_NOTE not in reason and PATTERN_NOTE not in reason:
        used = {name for word in (*raw, *writes) for pair in VARIABLE.findall(word) for name in pair}
        note = PATTERN_NOTE if any(_is_pattern(value) for name in used for value in budget[7].get(name, ())) else (
            VARIABLE_NOTE)
        for way_out in (USER_RUNS, NEW_FOLDER):
            reason = reason.replace(way_out, note + way_out)
    return reason


def _filled_places(words: list[str], before: list | None, places: list | None, forms: list[tuple[str, list[str]]],
                   budget: list) -> list | None:
    """places, and those that cd, pushd or popd leads to from before when its variables have the values that the
    call gave them. Only a folder inside a protected place or holding one is added, and none past
    CANDIDATE_LIMIT: a loop over many harmless folders is checked as if the guard did not know them."""
    concerns, searches = budget[8]
    for made in _filled(words[1:], budget[7], budget[9]):
        for folder, stack in _moved(words[0], made, before, False, budget)[0] or ():
            if folder not in concerns:
                concerns[folder] = bool(_checked_reason(folder, None, forms, False, budget)
                                        or _places_under(folder, _real(folder), forms, searches))
            if concerns[folder]:
                places = _union(places, [(folder, stack)]) or places
    return places


def _started_in(chdir: str | None, unknown: bool, places: list | None, budget: list) -> list[str] | None:
    """The folders a command runs in: those of places, or where env -C, sudo -D or conda run --cwd (chdir) leads
    from them, with symlinks resolved: unlike cd, these go where the kernel goes. Where it leads can be unknown (see
    _command_words and _is_untold)."""
    folders = None if places is None else list(dict.fromkeys(folder for folder, _ in places))
    if unknown or (chdir and _is_untold([chdir], budget[7])):
        budget[10].state = (*budget[10].state[:3], True)
    if chdir and (folders is not None or _absolute(_with_folder(chdir, None, budget))):
        return list(dict.fromkeys(_real(_joined(_with_folder(chdir, folder, budget), folder))
                                  for folder in folders or [os.sep]))
    return folders


def _repeats(items: list) -> bool:
    """Whether the commands hold a loop or a function definition (REPEATS, or the empty ( ) of
    name() { ...; }): their commands can run again later, after other commands."""
    for n, item in enumerate(items):
        if item == "(" and items[n + 1:n + 2] == [")"]:
            return True
        if not isinstance(item, str) and not REPEATS.isdisjoint(item[0]):
            return True
    return False


def _readings(command: str):
    """Each reading of command (see _prepare) with its commands (see _simple_commands), the plain one first.

    Inside `...` the guard cannot always tell what bash reads. bash turns \\\\ into \\ before it
    reads the text, ends a quote with the nested \\`...\\` that holds it, and takes a comment on
    past an escaped backtick; and a << before a `...` may be no here-document at all (an arithmetic
    shift), or have a longer word than the guard reads. So where a quote is open at a closing
    backtick, a here-document waits at a newline inside a `...`, or a ( , $( , case or ) in a `...`
    reaches past its closing backtick, the command is read every way that _prepare and
    _simple_commands know, a reading that gives the same commands as an earlier one left out.
    _check blocks the command when any reading blocks it. A reading can only add a block, never
    take one away, so a harmless command of these kinds may be blocked.

    A $( ) or `...` inside double quotes runs commands as well. The plain reading keeps it as text, as
    before; the readings with substitute (see _prepare) read it as a substitution, each with the parts
    above that its own text asks for. Both are needed: read as a substitution, it can hide lines that bash
    runs (a << in $(( )) or a longer here-document word that the guard takes for a body, a case pattern's
    ) taken for its end), which the plain reading still checks.
    """
    seen: dict = {False: set(), True: set()}  # what the readings without and with substitute have seen
    done: list = []
    given: list = []
    todo = [PLAIN]
    while todo:
        done.append(todo[0])
        items = _simple_commands(command, todo[0], seen[todo[0][3]])
        if items not in given:
            given.append(items)
            yield todo[0], items
        todo = [(strict, inside, hard, substitute)
                for substitute in ((False, True) if "substitution" in seen[False] else (False,))
                for strict in ((False, True) if "quote" in seen[substitute] else (False,))
                for inside in ((0, 1, 2) if "heredoc" in seen[substitute] else (0,))
                for hard in ((False, True) if "open" in seen[substitute] else (False,))
                if (strict, inside, hard, substitute) not in done]


def _check(command: str, places: list | None, forms: list[tuple[str, list[str]]], scripts: list[str],
           budget: list, fresh: bool = True, parent: list | None = None) -> tuple[str | None, list | None]:
    """Why command must be blocked (or None), and the places bash may be in after it: the first reason
    found under any of its readings (see _readings), and the places after every one of them.

    Each reading starts with the brace budget (budget[0]) that the call had here, so that no reading is left
    the fallback of _brace_fallback by the readings before it; afterwards budget[0] holds what the plain
    reading left. budget[6] is the same count, spent as when one count served every reading: the readings
    without substitute spend it in turn and it is never restored, so a word is also checked as the globs of
    _brace_fallback wherever that one count had run out (see _expand_braces). A reading with substitute, which
    that count never served, starts with what budget[6] held before the readings, as the plain reading does,
    and hands nothing on.

    parent is given for a command nested in a reading (eval, sh -c, a body fed to a shell): the memo of the
    _check that made that reading, [the nested commands its readings have allowed so far, whether that reading
    has substitute]. Besides the disk, which does not change while the guard checks, the check of a nested
    command depends only on its text, fresh, the places it starts from and what the call has spent and read
    by then: budget[0], [1], [4] and [6], the listings of budget[2] and the functions of budget[5] (these two only
    grow, so their sizes tell them), the values of budget[7], and of budget[10] how the command is read, what the
    call changes and what it has deleted (its size tells that too); budget[3] and [8] only spare reading the disk
    again. What budget[10] holds besides is not told: a symlink that only the later reading sees named outright, or a
    folder that only it sees bash leave, is missed in the nested command. A reading with substitute takes the result of
    an earlier check of the same command when all of these were the same and that check allowed it, and the brace
    budgets, the values, the changes, the deletions and the names for _again_reason it left (it cannot have changed
    the others, or they would differ now): that is what checking it again gives. Where the readings read the same
    commands up to it, the work thus does not double at every level of nested shells; where they do not (a brace
    word in a $( ) inside double quotes, which only a reading with substitute expands), it doubles, until the
    deadline (see DEADLINE_SECONDS). A reading without substitute checks every nested command itself. A place's
    folder stack is told by its identity (see _bounded): the places are kept with the result, so that no other
    stack takes that identity. The
    memo is read here, not in a function between, so that a nested command costs two frames of Python's stack
    (_check_items, _check), three through sh -c.

    Each reading also starts with the values that the call had given its variables here (budget[7]) and with what it
    had changed and deleted (the state and gone of budget[10]): it reads the command from the top again. Afterwards
    values and state are those of every reading, and gone is that of the last."""
    links = budget[10]
    if parent is not None:
        key = (command, fresh, None if places is None else tuple((folder, id(stack)) for folder, stack in places),
               budget[0], budget[1], len(budget[2]), budget[4][0], len(budget[5]), budget[6],
               tuple(budget[7].items()), links.filled, links.ordered, links.looped, links.state[0], links.state[2:],
               len(links.gone))
        if parent[1] and key in parent[0]:
            _, after, budget[0], budget[6], kept, links.state, *notes = parent[0][key]
            budget[7] = dict(kept)
            for held, new in zip((links.gone, links.again, links.folders), notes):
                held.update(new)
            return None, after
    after = None
    start = plain = budget[0]
    shared = budget[6]
    values, reached_values = budget[7], {}
    changed, reached_state, deleted = links.state, (None, 0, None, False), len(links.gone)
    held = deleted, len(links.again), len(links.folders)
    nested: list = [{}, False]  # the memo of this command's readings (see parent above)
    for n, (reading, items) in enumerate(_readings(command)):
        budget[0], budget[7], links.state = start, dict(values), changed
        while len(links.gone) > deleted:
            links.gone.popitem()
        if reading[3]:
            spent, budget[6] = budget[6], shared
        nested[1] = reading[3]
        reason, reached = _check_items(items, places, forms, scripts, budget, fresh, nested)
        reason = reason or (parent is None and _again_reason(forms, budget)) or None
        if reason:
            return reason, reached
        if reading[3]:
            budget[6] = spent
        plain = plain if n else budget[0]
        after = _union(after, reached) if n else reached
        reached_values = {name: tuple(dict.fromkeys(reached_values.get(name, ()) + known))
                          for name, known in {**reached_values, **budget[7]}.items()}
        reached_state = tuple(known or new for known, new in zip(reached_state, links.state))
    budget[0], budget[7], links.state = plain, reached_values, reached_state
    if parent is not None:
        parent[0][key] = (places, after, budget[0], budget[6], dict(reached_values), reached_state, *(
            dict(itertools.islice(notes.items(), since, None))
            for notes, since in zip((links.gone, links.again, links.folders), held)))
    return None, after


def _check_items(items: list, places: list | None, forms: list[tuple[str, list[str]]], scripts: list[str],
                 budget: list, fresh: bool, nested: list | None = None) -> tuple[str | None, list | None]:
    """Why items, the commands of one reading of a command, must be blocked (or None), and the places
    bash may be in after them.

    places are the (folder, folder stack) pairs that bash may be in (see _change_folder), None when
    more than CANDIDATE_LIMIT are possible. Each command is checked from each of their folders; from
    unknown places, a relative path that it deletes or writes is blocked. cd, pushd and popd are
    followed in text order, wherever they are. Where bash may not run one in the shell itself (it
    is piped or run after &, or inside a compound command that is), may not run it at all (after
    ||, after a command before && that may fail, through a wrapper, in a branch, loop body, case body
    or function body, with a redirection that can fail, on its own or on the closer of a compound
    command around it, or where a function has its name) or may fail (see _change_folder), the place
    before it stays possible too. One
    inside ( ) or a substitution stays there; eval shares the places, a new shell starts from their
    folders with an empty stack.

    budget is what the whole hook call may still spend, and what it has read: budget[0] the words
    brace expansion may make (see BRACE_WORK_LIMIT), budget[1] the names pattern reading may
    compare (see NAMES_LIMIT), budget[2] the folders it has listed (and where each spelling of one
    leads), budget[3] the targets already checked and allowed (see _checked_reason), and budget[4]
    the folders that the symlink checks of _names_reason may still read, budget[5] the names
    that the call has defined as functions so far (name() or function name): a cd, pushd or popd
    after one of these may run the function, in a shell that bash -c starts too (and FAILED_CD), budget[6] the
    words brace expansion may make as one count for every reading without substitute (see _check),
    budget[7] the values that the call has given its variables so far (see _set_values), budget[8]
    whether the folders that these name concern a protected place (see _filled_places), with the folders
    that the searches for run outputs in them may still read, budget[9] how many commands may still be
    read with these values (see _filled), and what budget[1] and [4] are meanwhile, budget[10] what the
    call does with symlinks by their names (see _Links), and budget[11] whether $PWD is the folder that
    bash is in by then, or the hook's own (see check_bash). Each command is checked as written, and then
    with these values: that can add a block, never take one away.
    fresh says that the files on disk are still those the command will meet and that the guard is sure of bash's
    folder: before it in the call, nothing has run but plain cd, pushd and popd commands, each of
    them sure (bash runs the builtin in the shell itself, takes its options, cannot fail on a
    redirection, and the guard follows it exactly: see the module docstring), joined by ;, && or
    newlines, and after them bash is in one folder (a cd -P through a symlink leaves two spellings);
    and no loop or function holds it (see _pattern_names). nested is _check's memo for the commands nested in
    this reading (see parent in _check).
    """
    repeats = _repeats(items)
    fresh = fresh and not repeats
    links = budget[10]
    enclosing, looped = links.ordered, links.looped
    condition = False  # a while or until whose do is still to come
    saved: list = []  # the places at each "(" and "$(" still open: a cd inside stays there
    # the places at each GROUP or BACKGROUND still open: bash runs it in a subshell, or in the shell (lastpipe), or
    # skips it
    grouped: list = []
    last_ok = False  # the command before surely succeeded: a cd, pushd or popd that the guard follows exactly
    defined = budget[5]
    for n, item in enumerate(items):
        if isinstance(item, str):  # a parenthesis, or where a compound command or a list starts or ends
            fresh = fresh and item == BACKGROUND  # a list in the background starts in the folder that bash is in
            last_ok = False
            if item in ("(", "$("):
                saved.append((places, links.state[3]))
            elif item in (GROUP, BACKGROUND):
                grouped.append(places)
            elif item == ")" and saved:
                places, lost = saved.pop()
                links.state = (*links.state[:3], lost)
            elif item == GROUP_END and grouped:  # bash may have run it in a subshell, or skipped it
                places = _union(grouped.pop(), places)
            continue
        raw, writes, bodies, _, shell, sure, chained = item
        links.number += 1
        links.ordered = enclosing and shell and not (repeats or saved or grouped)
        words, chdir, wrapped, unknown = _command_words(raw)
        lead = raw[:len(raw) - len(words)]  # the reserved words, assignments and wrappers before it
        condition = "do" not in lead and (condition or not CONDITIONS.isdisjoint(lead))
        links.looped = looped or (repeats and (condition or not sure))
        if not (links.looped or defined):  # behind the end of a loop, if any
            reason = _again_reason(forms, budget)
            if reason:
                return reason, places
        folders = None if places is None else list(dict.fromkeys(folder for folder, _ in places))
        for target in dict.fromkeys(word for expanded in _expand_words(writes, budget) for word in expanded):
            for folder in [None] if folders is None else folders:
                reason = _checked_reason(target, folder, forms, False, budget)
                if reason:
                    return _with_notes(reason, "", target, folder, len(folders or ()) > 1 or links.state[3]), places
            if target != "/dev/null":
                links.change(f"the write to {target}")
        if bodies and _feeds_shell(items, n):  # bash <<EOF, or cat <<EOF | bash
            for (_, body), start in (way for text in bodies
                                     for way in _with_folders(["eval", text], False, places, budget)):
                started = _new_shell(None if start is None else list(dict.fromkeys(folder for folder, _ in start)))
                reason = _check(body, started, forms, scripts, budget, fresh, nested)[0]
                if reason:
                    return reason, places
        if any(SUBSTITUTED in word and not ASSIGNMENT.match(word) for word in raw[:len(lead) + 1]):
            links.change("a command that a substitution prints")
        moves = bool(words) and words[0] in ("cd", "pushd", "popd")
        if raw and items[n + 1:n + 3] == ["(", ")"]:
            defined.add(raw[-1])  # name(): it defines a function and runs nothing
        if lead:  # function name
            defined.update(raw[at + 1] for at, word in enumerate(lead[:len(raw) - 1]) if word == "function")
        # bash surely runs it, in the shell itself, as the builtin, and no redirection can make it fail
        certain = (shell and sure and not wrapped and (last_ok or not chained) and UNSURE_WORDS.isdisjoint(lead)
                   and all(target == "/dev/null" for target in writes)
                   and not (defined and words and (words[0] in defined or not defined.isdisjoint(lead))))
        reason, followed = None, False
        before = places
        _set_values(lead, words, budget[7], budget[9], folders if budget[11] else None)
        if moves:
            if not enclosing or (repeats and not sure):  # an mv in the same loop can run again, in another folder
                links.change(words[0])
            places, followed = _moved(words[0], words[1:], places, certain, budget)
            places = _filled_places(words, before, places, forms, budget)
            whole = any(map(_absolute, _folder_arguments(words[1:])[1][:1]))
            untold, back = _is_untold(words[1:], budget[7]), not BACK.isdisjoint(words[1:2])
            gone = any(_may_be_gone(folder, links) for folder, _ in places or ())
            surely = whole and followed and certain and not gone
            links.state = (*links.state[:3], untold or (links.state[3] and not surely))
            links.left.update(dict.fromkeys(folder for folder, _ in before or ()))
            if gone:
                defined.add(FAILED_CD)
            if links.looped or defined:
                leads: list = [None] if places is None or (untold and not back) else [
                    *(folder for folder, _ in places), *(links.left if back or gone else ())]
                if any(os.pardir in word.split("/") for word in words[1:]):  # a cd .. can run several times
                    leads += [str(above) for folder in leads if folder for above in Path(folder).parents]
                links.folders.update(dict.fromkeys(leads))
        elif words and words[0] == "eval":  # eval runs its words in this shell, so its cd carries on
            for given, start in _with_folders(words, False, before, budget):
                reason, after = _check(" ".join(given[1:]), start, forms, scripts, budget, fresh, nested)
                places = after if certain and start is before else _union(places, after)
                if reason:
                    break
        elif words:
            for given, start in _with_folders(words, bool(chdir), places, budget):
                reason = reason or _command_reason(given, _started_in(chdir, unknown, start, budget), forms, scripts,
                                                   budget, fresh, nested)
        if budget[7] and not reason:
            reason = _filled_reason(raw, writes, before, forms, scripts, budget, nested)
        last_ok = moves and followed and certain
        # names are read from one folder: not while a cd -P has left two spellings of it
        fresh = fresh and last_ok and not lead and not bodies and places is not None and len(places) == 1
        if reason:
            return reason, places
    links.ordered, links.looped = enclosing, looped
    return None, places


def check_bash(command: str, cwd: Path, roots: list[Path], cleanup_scripts: list[str]) -> str | None:
    """Why the Bash command must be blocked, or None to allow it: DEPTH_MESSAGE when it nests deeper
    than Python's stack allows (several hundred levels of eval or bash -c).

    A call that names PWD is checked twice, each time from the start: with $PWD as the folder that the guard takes bash
    to be in by then, and with $PWD as the hook has it, or as the call sets it. bash can come back to the folder where
    the call starts in ways that the guard does not follow (cd -, a function called later, CDPATH), so either blocks."""
    _real.cache_clear()
    _holds_run_record.cache_clear()
    _outputs_below.cache_clear()
    _first_output.cache_clear()
    _enters.cache_clear()
    _shortens.cache_clear()
    scripts = [os.path.basename(name) for name in cleanup_scripts]
    places, forms, reason = [(os.path.abspath(str(cwd)), None)], _root_forms(roots), None
    try:
        for follows in (True, False) if "PWD" in command else (True,):
            budget = [BRACE_WORK_LIMIT, NAMES_LIMIT, {}, set(), [SEARCH_BUDGET], set(), BRACE_WORK_LIMIT,
                      {}, ({}, [SEARCH_BUDGET]), [FILLED_COMMANDS, NAMES_LIMIT, [SEARCH_BUDGET]], _Links(), follows]
            reason = reason or _check(command, places, forms, scripts, budget)[0] or _renamed_reason(budget[10])
    except RecursionError:
        return DEPTH_MESSAGE
    return reason


# ------------------------------------------------------------------ the hook

def _allow(problem: str) -> tuple[int, str, str]:
    """Allow the call after a problem with the hook's own input: one line, never a traceback."""
    return 0, "", f"guard: {problem}; allowing the call"


def _parse_args(argv: list[str]) -> tuple[list[str], bool, str]:
    cleanup_scripts, reminder, check = [], False, CHECK_COMMAND
    args = iter(argv)
    for arg in args:
        if arg == "--config-reminder":
            reminder = True
        elif arg == "--cleanup-script":
            name = next(args, "")
            if name:
                cleanup_scripts.append(os.path.basename(name))
        elif arg == "--check-command":
            command = next(args, "")
            if "{file}" in command:  # else dropped, as --cleanup-script without a name is
                check = command
    return cleanup_scripts, reminder, check


def _remind(tool_input: dict, check: str) -> tuple[int, str, str]:
    file_path = tool_input.get("file_path")
    if not isinstance(file_path, str):
        return _allow("the tool input has no file_path")
    if file_path.endswith((".yaml", ".yml")):
        context = REMINDER.format(file=file_path, check=check.replace("{file}", file_path))
        return 0, json.dumps({"hookSpecificOutput": {"hookEventName": "PostToolUse",
                                                     "additionalContext": context}}), ""
    return 0, "", ""


def main(argv: list[str]) -> tuple[int, str, str]:
    """The hook's answer: its exit status, and what it writes to stdout and to stderr."""
    cleanup_scripts, reminder, check = _parse_args(argv)
    try:
        payload = json.loads(sys.stdin.buffer.read())
    except ValueError:
        return _allow("the hook input is not JSON")
    tool_input = payload.get("tool_input") if isinstance(payload, dict) else None
    if not isinstance(tool_input, dict):
        return _allow("the hook input has no tool_input")
    if reminder:
        return _remind(tool_input, check)
    tool = payload.get("tool_name")
    roots, problem = load_roots()
    if tool == "Bash":
        command = tool_input.get("command")
        if not isinstance(command, str):
            return _allow("the Bash call has no command")
        cwd = payload.get("cwd")
        folder = cwd if isinstance(cwd, str) and cwd else os.getcwd()
        reason = check_bash(command, Path(folder), roots, cleanup_scripts)
    elif tool in ("Edit", "Write"):
        file_path = tool_input.get("file_path")
        if not isinstance(file_path, str) or not file_path:
            return _allow("the tool input has no file_path")
        reason = check_path(Path(file_path), roots)
    else:
        return _allow(f"the guard does not check {tool!r} calls")
    if reason is not None:
        return 2, "", reason
    return 0, json.dumps({"systemMessage": problem}) if problem else "", ""  # Claude Code shows it to the user


def _expire(signum: int, frame: object) -> None:
    """The alarm of run: DEADLINE_MESSAGE on stderr, then exit 2, at once and wherever the check is. It
    raises nothing: a handler of the guard's own errors could take an exception, and Python prints and
    drops one raised inside a finalizer (a __del__, a generator's close)."""
    try:
        os.write(2, (DEADLINE_MESSAGE + "\n").encode())
    finally:
        os._exit(2)


def run(argv: list[str], seconds: float = DEADLINE_SECONDS) -> int:
    """The hook: main's answer, or DEADLINE_MESSAGE and exit 2 when main has not given one seconds after
    the start.

    The alarm is set before stdin is read and taken off before anything is written. At the deadline its
    handler (_expire) writes the message and ends the process itself, so that nothing in the check can
    take the deadline. Where Python has no signal.setitimer (Windows), the call is checked without a
    deadline. Any other error in main allows the call, with one "guard:" line on stderr."""
    timed = hasattr(signal, "setitimer")
    try:
        if timed:
            signal.signal(signal.SIGALRM, _expire)
            signal.setitimer(signal.ITIMER_REAL, seconds)
        try:
            status, out, err = main(argv)
        finally:
            if timed:
                signal.setitimer(signal.ITIMER_REAL, 0)
    except Exception as exc:  # noqa: BLE001 (a hook must never break the session: allow the call)
        status, out, err = _allow(f"internal error {exc!r}")
    if out:
        print(out)
    if err:
        print(err, file=sys.stderr)
    return status


if __name__ == "__main__":
    sys.exit(run(sys.argv[1:]))
