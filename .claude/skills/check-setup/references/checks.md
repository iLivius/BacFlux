# The checks of tools/preflight.py

Each check gives PASS, WARN or FAIL. The names below are those in the report. Fixes that change the config go through the `configure` skill, and downloads through `get-databases`.

## The computer

| Check | What it tests | WARN or FAIL when | Fix |
|---|---|---|---|
| `machine facts`, `protected roots`, `input folder ...`, `database folder ...` | the folders the guard keeps read-only | WARN: none recorded; an entry that does not exist or that the guard cannot use; an input or database folder of the config that is not under one of them, or does not exist | steps 5 and 6 of the skill |
| `conda_prefix` | whether a folder for the conda environments is recorded | WARN: none; they are then built in `.snakemake/conda/`, about 10 minutes for all of them | step 7 of the skill |
| `repository root` | the session runs in the repository's top folder | WARN: it runs elsewhere. Relative paths then point to the wrong place, and in a subfolder the guard is off | start Claude Code in the repository's top folder |
| `snakemake` | version 9.14.6 or newer | FAIL: older, or not found | activate the launcher environment (`docs/getting-started/installation.md`) |
| `screen` | the program that keeps a run going after the terminal closes | FAIL: not found | ask the administrator to install it |
| `memory` | total memory of the computer | FAIL below 55 GB, which GTDB-Tk takes in every mode; WARN below 60 GB | a computer with at least 64 GB |
| `output folder` | free space where the results go: 20 GB for working files, plus the databases BacFlux still has to fetch there | FAIL: too little; WARN: just enough | another disk, or the user makes room |
| `temporary folder` | the folder for the tools' temporary files: a path of at most 75 bytes, and 10 GB free | FAIL: too long or too full | set `directories.tmp_dir` |

The 20 GB and 10 GB are estimates: the manual says that the working space of a run was never measured. One finished genome keeps 0.2 to 0.3 GB.

**Which temporary folder counts.** BacFlux takes `directories.tmp_dir`; if that is empty, `TMPDIR`, unless it is `/tmp`; if that is empty too, `tmp` in the output folder. CheckM, GTDB-Tk and Flye make a socket file in it, whose path Linux limits to 107 bytes, so the folder may have 75 at most (71 for the output folder when the default is used). A letter with an accent counts as two bytes or more. A share mounted over SMB or CIFS usually cannot hold socket files: take a local disk. Changing this folder redoes nothing.

## The databases

| Check | FAIL when | Fix |
|---|---|---|
| `Bakta database`, `BLAST database`, `eggNOG database`, `GTDB-Tk database`, `Platon database` | the key is empty, the folder is missing, or a file that a complete copy holds is not there. WARN: such a file is empty, as a cut-off download or a full disk leaves it | another path, often one level deeper or higher; or get the database again |
| `BLAST volumes` | a volume that `core_nt.nal` lists has no `.nsq` file, or the folder holds no database with the name in `parameters.nt_version` | run `update_blastdb.pl` in that folder again; it fetches what is missing |
| `databases BacFlux fetches` | never; it lists what this run will download into the output folder, with sizes | none needed; the user's own copy can replace each (`get-databases`) |

These checks look for files. They do not read a database through, so a damaged file can still stop a run later.

## BacFlux's own rules

**`Medaka model`** (modes `nanopore` and `hybrid`). The model must be made for the flow cell the reads come from. The check reads the first 100 read headers of each file with BacFlux's own code and prints no sequence.

| Config | Reads | Result |
|---|---|---|
| `auto` | headers name an R10.4.1 basecaller in hac or sup mode | PASS |
| `auto` | headers name no basecaller (usual for SRA and ENA downloads), an R9.4.1 one, or fast mode | FAIL: BacFlux would stop at `check_medaka_model`, right after read filtering |
| a named model | headers name the same flow cell | PASS |
| a named model | headers name another flow cell | WARN: BacFlux goes on, and the genome gets the errors |
| a named model | headers name no basecaller | WARN: only the user can confirm it. They may accept it when flow cell and kit fit the model |

What a wrong model costs, on one R9.4.1 genome (`docs/methods_medaka_model.md`): 115 pseudogenes with the R10.4.1 model, 37 with the right one, 9 in the hybrid assembly of the same strain.

**`finished results`**. BacFlux keeps the databases it fetches in the output folder, and `clean_workdir.sh` deletes them from a finished one. A later run there fetches or builds them again, and Snakemake redoes every step that read them.

- FAIL: results are there and all of their databases are gone. The folder was cleaned. The results stay valid; new samples belong in a new output folder.
- WARN: some databases are gone. The next run that needs one makes it again and redoes the steps that read it.
