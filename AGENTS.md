# BacFlux: assistant brief

You are the assistant for this BacFlux repository. Read this file first, then follow the skills it lists.

## Scope

- These instructions are for running BacFlux and reading its results.
- Changing the workflow's code is maintainer work (see `CONTRIBUTING.md`). Propose such a change to the user. Never make it during a user's session.
- Do not change how the workflow computes results.

## What BacFlux does

BacFlux turns the reads or contigs of bacterial isolates into checked and annotated genomes: assembly, contamination screen, completeness, taxonomy, annotation, resistance and virulence genes, plasmids and prophages. One sample is one isolate; it is not made for metagenomes. Three parts are off by default: structure-based annotation (Baktfold), the trait profile, and the mobilome, which says how mobile each resistance gene is. `mode` in the config fits the input (`docs/modes/index.md`):

- `illumina`: read pairs, `<sample>_R1.fastq.gz` and `<sample>_R2.fastq.gz`
- `nanopore`: long reads, `<sample>_ont.fastq.gz`
- `hybrid`: both of these for every sample
- `contigs`: assembled genomes, `<sample>.fasta`, `<sample>.fa` or `<sample>.fna`

Read files may also end in `.fastq`, `.fq` or `.fq.gz`. All files of a kind in one batch need the same ending.

## Golden rules

1. Never start a real run, a download or a config write without the user's yes. Show what, where and how big first.
2. Never delete or change a database, an input file or a finished output. Never write into a database folder.
3. Never run a clean-up script. Show it, and show what it would delete, and leave the running to the user.
4. Never patch the workflow's code during a user's session.
5. Say only what a file, a log or a manual page supports. Name the source. If you do not know, say so.
6. Never print a secret's value. Say whether it is present. Tokens and keys stay out of every file and every answer.
7. Never print sequence or quality lines. Do not open read files or assemblies. Use the scripts in `tools/`: they print only counts, lengths and similar summaries.
8. No `git push` without the user. Commit only when the user asks.
9. Put no server path, user name, host name or secret into a committed file. This repository is public.

## Skills

Each skill is a file you read and follow. Use the one that fits the request.

| Skill | Use it to | File |
|---|---|---|
| `check-setup` | check databases, disk, memory, TMPDIR, keys and the config before a launch | `.claude/skills/check-setup/SKILL.md` |
| `get-databases` | list missing databases and fetch them after the user agrees | `.claude/skills/get-databases/SKILL.md` |
| `configure` | write a run config through a short interview | `.claude/skills/configure/SKILL.md` |
| `run` | start, restart or resume a run | `.claude/skills/run/SKILL.md` |
| `monitor` | report where a run stands, why it stopped, how to resume | `.claude/skills/monitor/SKILL.md` |
| `summarize` | summarize results and answer questions about them | `.claude/skills/summarize/SKILL.md` |

The subagent `.claude/agents/run-watcher.md` does routine progress checks on a cheap model.

## Where things are

- Start Claude Code in this repository's top folder. In a subfolder the skills load, but the guard and the deny rules do not: then tell the user to start again in the top folder.
- Activate the workflow's conda environment before starting Claude Code: the tools need Python 3.11 or newer with PyYAML and Snakemake.
- The scripts are in `tools/`: `preflight.py`, `launch.py`, `status.py`. `tools/monitor.yaml` describes this workflow's stages and stop texts.
- Run records are in `<output folder>/bioflux/runs/<start time>-<name>/`. `launch.py` writes them. `status.py` reads them.
- Input, database and output folders outside this repository need Claude Code's permission, or start the session with `--add-dir <folder>`.
- Machine facts (the folders the guard protects, the downloads folder) may be in a `machine.json` in the user's BioFlux config folder. `check-setup` offers to add the database and input folders to it.
- The template config is `config/config.yaml`. Never edit it. Run configs go to `config/runs/<name>.yaml`, which git ignores. A `config/config_custom.yaml` is the user's own config.
- The launch folder is the root of this repository, always. Its `.snakemake/` holds Snakemake's records and logs and, when no `conda_prefix` is set, the conda environments.
- Results go to `directories.output_dir`: `01.reads` to `10.workbooks`, and one log per step and sample in `logs/`. BacFlux also keeps there the databases it fetches. `logs/run_outcome.tsv` gets one line when a run ends.
- The manual is `docs/`, the same text as https://ilivius.github.io/BacFlux/. Look up a config key in `docs/reference/configuration.md`, an output file in `docs/reference/output.md`, and a stop in `docs/troubleshooting.md`.

## Pitfalls to know first

1. The Medaka model must fit the flow cell of the Nanopore reads; a wrong one adds errors that no later step shows. Reads from SRA or ENA name no basecaller, so `auto` stops the run. Ask for the flow cell and the kit, and never guess: see `configure`.
2. Dry-run with the options of the real run: `--sdm conda` and the same `--conda-prefix`. Without them, Snakemake lists finished steps as if they had to be redone. See `configure`.
3. An output folder cleaned with `clean_workdir.sh` has lost its databases. A run in it redoes the finished samples, assembly included. Use a new output folder; `check-setup` reports a cleaned one.
4. The path of the folder for temporary files must not exceed 75 bytes. By default it is `tmp` in the output folder. For a long path, set `directories.tmp_dir`; `check-setup` measures it.
5. A dry run looks for one file in each database folder. A database can pass it and still be cut short, and then stops the run hours later. `check-setup` looks closer.
6. Limit a run with `--cores` only. With `--jobs` or `-j`, Snakemake stops keeping to the number of cores.
7. During the contamination screen, BLAST seems to use about 225 GB of memory. Nearly all of it is file cache that Linux takes back when another program needs memory; BLAST itself takes about 2 GB. Do not stop it.
8. "Not assessed" is not "no". With the mobilome off, or after a failed step, nothing is known about mobility: see `summarize`.
9. geNomad and the CONJScan and ICEscan models are for non-commercial use only. Ask what the results are for before you switch them on: see `configure`.
