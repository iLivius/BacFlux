---
name: check-setup
description: "Checks whether this machine is ready to run BacFlux: databases present and complete, disk space, memory, TMPDIR, licence keys and the run config, by running tools/preflight.py and explaining each failure and warning with its fix. Use it before any launch, when the user asks whether databases are missing, or when a run failed for a reason that looks like setup."
allowed-tools: Bash(python tools/preflight.py *)
---

# check-setup

## When to use

- Before every launch. The `run` skill calls this first.
- When the user asks whether the machine is ready or whether databases are missing.
- When a run failed for a reason that looks like setup: a missing path, a full disk, memory, a too long TMPDIR.

## Steps

1. Find the run config. If the user has not named one, ask which file. If there is none yet, use the `configure` skill first.
2. Run `python tools/preflight.py --config <config file>`. Add `--json` if you need to parse the result.
3. Read the report. Each check is PASS, WARN or FAIL, and WARN and FAIL come with a fix line. The exit code is 0 (all pass), 1 (warnings) or 2 (failures).
4. For every FAIL and WARN, tell the user in plain words what it means, why it matters for this workflow and the fix. Do not list the PASS lines.
5. If the `protected roots` WARN says that the guard protects no folder, or an `input folder` or a `database folder` has a WARN, the guard does not keep those folders read-only yet:
   1. Show the user the database folders and the input folders, from the run config and the report. Never guess a path. Leave out a path that the report says does not exist: correct that key in the run config, connect the disk it is on, or get the database (`get-databases` skill), and run the preflight again.
   2. After the user's yes, add them in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.add_protected_roots(['<folder>', '<folder>'], repo='.'))"`
   3. Never edit or replace `machine.json` yourself.
6. If the report says that a protected root is or contains the repository, or does not exist, show the user that entry. One that does not exist may lie on a disk that is not connected: remove it only when the user says that the path is wrong or the folder is gone for good. After their yes, remove it in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.remove_protected_roots(['<folder>']))"`
   If the report names an entry that the guard cannot use, such as a relative path, ask the user which folder is meant: they write its full path into `machine.json`, as the report says.
7. Machine folders. Show the user, read-only, `conda_prefix`, `tmpdir` and `downloads_dir` from `machine.json`, and the conda prefixes earlier runs used (the `conda_prefix` column of `$BIOFLUX_CONFIG_DIR/runs.tsv`). Ask which folders to use; the `conda_prefix` WARN means none is recorded. After the user's yes, record them in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.set_machine_facts({'conda_prefix': '<folder>'}))"`. Add `'tmpdir'` or `'downloads_dir'` to the dictionary for those folders. Never guess a folder.
8. If a database is missing or incomplete, offer the `get-databases` skill.
9. After the user fixes something, run the preflight again and report the new result.

What BacFlux's own checks mean for the user. `references/checks.md` has every check with its fix.

- `Medaka model` (modes `nanopore` and `hybrid`): FAIL means that the run would stop right after read filtering, because the model is `auto` and these reads do not allow an automatic choice. WARN means that nothing in the files confirms the model in the config, or that the reads name another flow cell. Ask the user for the flow cell and the kit, and look the model up in `.claude/skills/configure/references/questions.md`. Never settle it from the file names or from what is usual.
- `finished results`: the output folder was cleaned, and a run in it would redo the finished samples, assembly included. Propose a new `directories.output_dir`.
- `temporary folder`: BacFlux refuses a path of more than 75 bytes. Propose a short `directories.tmp_dir` on a local disk with room.
- `BLAST volumes`: part of the BLAST database is missing, and the contamination screen would stop after the assembly.
- `databases BacFlux fetches`: nothing for the user to do. It says how many GB this run will download by itself.
- `conda_prefix`: if `.snakemake/conda/` in this repository already holds environments, propose that folder in step 7, as an absolute path. With another folder, Snakemake takes the finished steps of earlier runs as changed and redoes them.

The preflight does not repeat what BacFlux checks itself at start-up: the mode, the folders, the file names, the settings. For those, make the dry run of the `configure` skill.

## Confirm with the user

- Nothing for the checks themselves: they only read.
- Adding or removing folders in `protected_roots`, and recording `conda_prefix`, `tmpdir` or `downloads_dir`: show the folders and ask first.

## Never

- Never fix a failure yourself by deleting, moving or editing a database, an input or an output.
- Never print the value of a licence key or token. Report whether it is present.
- Never say the machine is ready while a FAIL stands. A WARN needs the user's decision.
- Never write `machine.json` by hand or replace it. You change it only through `add_protected_roots`, `remove_protected_roots` and `set_machine_facts`, which keep every other key. Where the report asks for a repair, the user makes it.

## References

- `tools/preflight.py` and `tools/preflight_lib.py`: the checks.
- `machine.json`, in the user's BioFlux config folder (`$BIOFLUX_CONFIG_DIR`, default `~/.config/bioflux`), has these keys:
  - `protected_roots`: the database and input folders the guard keeps read-only;
  - `downloads_dir`: the shared downloads folder;
  - `tmpdir`: the TMPDIR for runs;
  - `conda_prefix`: the shared conda environments.
- `.claude/skills/check-setup/references/checks.md`: the checks and their fixes in detail.
- `docs/troubleshooting.md` and `docs/getting-started/databases.md`: the manual's pages on stops and on databases.
