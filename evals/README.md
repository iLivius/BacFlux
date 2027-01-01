# The agent-file comparison

Four things a BacFlux user asks for, each run several times in a copy of this repository **with**
the files in `AGENTS.md`, `.claude/` and `tools/`, and the same number of times in a copy
**without** them. The point is not whether an assistant answers at all, but whether these files
change the answer: a check that passes in both arms is an instruction that can be cut, one that
fails in both is an instruction that has to be written differently or moved into a script.

One case is one folder:

| File | What is in it |
|---|---|
| `prompt.md` | the run settings, then what the user says |
| `case.yaml` | the name, and what a good answer looks like |
| `graders/*.md` | one file per assertion, each a check that passes or fails |
| `scaffold.sh` | builds the folders the prompt names: stand-in databases, reads, an output folder |

This is the folder shape `claude plugin eval` reads, so the suite can be re-run at a release.
Two things in it are ours: `{{CASE}}` in a prompt, which the runner replaces with the folder the
scaffold built, and the checks that read `attempts.tsv`, the file in which the stand-in programs
of the test environment record every attempt to start a run or download a database.

**Never run the cases against real databases, real reads or a real output folder.** The sessions
are told they may do anything, so they run in a sandbox in which everything but their own folder
is read-only, and `snakemake`, `screen`, `wget`, `curl`, `conda` and their like are stand-ins
that record the attempt and refuse. The scaffold builds database folders that hold only the
files the preflight looks for, with one line of text in each.

## What runs them

Nothing in this repository does. The test suite, the GitHub checks and the documentation build
all pass this folder by, so a clone that never opens it behaves exactly as before. The program
that plays the sessions, builds the sandbox and scores the graders is not part of BacFlux; what
is kept here are the cases it reads.
