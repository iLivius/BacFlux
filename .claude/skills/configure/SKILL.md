---
name: configure
description: "Writes a BacFlux run config through a short interview: infers what the input files reveal, asks only what it cannot infer, writes a new config from the template with its comments kept, and checks it with a dry run. Use it when the user wants to set up a new run or change settings."
allowed-tools: Bash(snakemake -n *), Bash(python tools/status.py *)
---

# configure

## When to use

- The user wants to set up a new run.
- The user wants to change settings of an existing config.

## Steps

1. The template config is `config/config.yaml`. The config of a new run is always made from it. Never write one from scratch.

   **For a resume (a stopped or failed run is to go on with a changed setting), never start from the template: the run's own settings would be lost without a word. These points then replace what the steps say:**
   - Start from the config that the run's last attempt ran with. Run `python tools/status.py --output-dir <output folder> --json`: `record` is the newest run record, and n is the number of entries in `attempts`. The config is `config-attempt-<n>.yaml` in that record, the copy of the last attempt, else `config.yaml`. A copy with a higher number is from a start that failed: do not use it. If `record` is null, or is another run's than the one that is to go on, ask the user for the config that run was started with.
   - Steps 2 and 3: skip the interview, ask only about the change.
   - Step 5: show the old and the new value of each changed key. `directories.output_dir`, `mode` and the `input` folders stay as they are. With another output folder the finished work is not found, and the run starts from zero. Another mode or other input files are another run, with an output folder of its own.
   - Step 6: the new file is a copy of the run's config.
   - Step 8: add `--rerun-incomplete`, or the dry run ends at the files that the stopped run left unfinished.
   - Step 9: say which finished steps would run again because of the change.
   - Step 10: the `run` skill then resumes the run (`--resume`) with the new file and the run's old name. If the user had to give you the config, it is not a resume: the `run` skill starts it with the new file under a new name, with the same output folder and `-- --rerun-incomplete` at the end of the command (step 8 of the `run` skill says when `launch.py` refuses that). Never use `--resume` there: it finds no run, or goes on with the other one. If a refusal over a stale lock offers it, the user clears the lock instead, once no run is going in this repository: `python -m snakemake --unlock -s workflow/Snakefile --configfile <config>`, typed in its top folder.

2. List the input folder (file names only). Infer what the names reveal: the mode, the samples, the read file extension and the pairing. Do not open read files.
3. Ask the user only what you cannot infer. Ask few questions at a time, and state your inference so the user can correct it.
4. Leave the settings alone that the references list as not to be touched.
5. Show the user the planned values for the config: each changed key and its value.
6. After the user agrees, write a new config file, `config/runs/<name>.yaml`: a copy of the template (`mkdir -p config/runs`, then `cp -n`) with every comment kept, and only the agreed keys changed. Never overwrite an existing config. Pick a new file name.
7. Check that no run is going in the launch folder, which is this repository: `python tools/status.py --launch-dir <repository> --json`. If a run is `running` there, stop and tell the user. Make no dry run.
8. Run the dry run: `snakemake -n --sdm conda --directory <repository> -s <repository>/workflow/Snakefile --configfile <new config>`, with absolute paths, so the command means the same from any folder. It needs no `cd`. If `machine.json` records a `conda_prefix`, add `--conda-prefix <that folder>`. Never leave `--sdm conda` or that folder out: Snakemake would then show the finished steps of an output folder as changed. Read the result. A dry run catches many errors before any real work starts.
9. Report the dry run: what would run, and every NOTE or error. Fix the config and run it again if the user agrees.
10. Next, suggest the `check-setup` skill, then `run`.

BacFlux's points. `references/questions.md` has the questions in order, the table of Medaka models and the settings to leave alone.

- The file names give the mode: `_R1` with `_R2` is `illumina`, `_ont` is `nanopore`, both kinds are `hybrid`, a FASTA file is `contigs`. BacFlux skips a file with any other name without a message. For such files, propose links with the right names in a new folder. Never rename the user's files.
- Nanopore reads: ask for the flow cell and the kit, whatever the files are called, and whether the DNA was amplified by PCR. Then take the model from the table. Reads of a kit older than Kit 14, such as SQK-RBK004 or SQK-LSK109, never get an R10.4.1 model. If nobody knows the flow cell, choose no model: say what is missing and where it stands (the run record at SRA or ENA, or the sequencing report).
- Ask what the results are for before you propose geNomad or the mobilome: geNomad and the mobilome's CONJScan models are for non-commercial use only.
- In the dry run, compare the lines `Sample ... will be processed.` with the list of files, and read the lines on the mode, the phage caller, the temporary files, the decontamination and the Medaka model. One default sample plans 44 jobs in `illumina`, 47 in `nanopore`, 64 in `hybrid` and 34 in `contigs`.
- A line that starts with `[BacFlux]` stops the run, unless `NOTE` or `WARNING` follows. It names the key and the way to correct it.

## Confirm with the user

- Writing the config file: show the keys and values first, then the file name.
- Any later change to the config: the same.

## Never

- Never overwrite an existing config. Never edit the template.
- Never write a secret into the config.
- Never open read files or print sequence or quality lines.
- Never start a real run from this skill.

## References

- The template config in this repository: its comments explain every key.
- `.claude/skills/configure/references/questions.md`: the interview questions and the settings to leave alone.
- `docs/reference/configuration.md`: every key in detail, and what is checked before anything starts.
