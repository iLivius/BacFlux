# Stops and failures

`tools/status.py` prints the reason and the next step of each case below, from `tools/monitor.yaml`. This page adds what to look at and what to ask. The rule log is in `logs/` of the output folder.

## BacFlux stopped on purpose

| Reported rule | What happened | What to look at and ask |
|---|---|---|
| `start-up` | BacFlux refused a setting, a path or a file name. No job ran, so nothing is lost | the `[BacFlux]` line in the console names the key. A `KeyError` for `mode` means a config from before version 2: write a new one |
| `check_medaka_model`, no model from the reads | the read headers name no basecaller, or one that the automatic choice does not cover | ask for flow cell and kit; the models are in `configure`, `references/questions.md` |
| `check_medaka_model`, model not available | a typing error, or a model this Medaka does not have | the log lists the models it has |
| `check_medaka_model`, weights missing | the computer could not reach GitHub | resume when it can |
| `select_contigs`, no contigs kept | the contamination screen dropped every contig | the log holds the table of contigs and the share of each genus. Is it the expected organism, a mixture, or one without relatives in the BLAST database (`no-hit`)? Never switch the screen off only to get past the stop |
| `select_contigs`, no genus to keep | `mode: include` without a genus for this sample | ask which genus belongs to the sample |
| `univec_illumina` | the link and its checksum in the config do not belong together | put both back to the values of the template |

## Known failures

| Sign in the log or console | Usual cause | Manual |
|---|---|---|
| `ERROR 403: Forbidden` | Zenodo blocks the institute's address | `docs/troubleshooting.md`, A download from Zenodo fails |
| checksum mismatch, `404`, connection errors | a download was cut off, or a link is wrong | `docs/troubleshooting.md` |
| `connections in a row to ... added nothing` | the ICEberg server drops connections | `docs/mobilome/optional-layers.md` |
| `No space left on device` | the disk of the output folder or of the temporary folder is full | `docs/reference/running.md`, Temporary files |
| `AF_UNIX path too long` | the temporary folder's path is longer than 75 bytes | the same |
| `Killed`, `MemoryError`, `std::bad_alloc` | too little memory for GTDB-Tk or CheckM | `docs/troubleshooting.md`, Out of memory |
| `markers.bin not found` | the GTDB database is incomplete | `docs/troubleshooting.md`, GTDB-Tk will not accept |
| an AMRFinderPlus database error | its database inside the Bakta folder does not fit | `docs/getting-started/databases.md`, Bakta |
| `cannot read an input file`, `unexpected end of file` | a read file is damaged or was copied only in part | none: compare its size or checksum with the source |
| `No disjointigs were assembled` | too few long reads are left after filtering | `docs/modes/nanopore.md` |
| `Directory cannot be locked` | another run is active, or one was killed | `docs/reference/running.md` |

## Looks like a problem and is none

- Lines that start with `[BacFlux] NOTE`: a remark, and the step went on. A line that starts with `NOTE:` in a rule log is different: a tool failed there, and its result is missing (see the skill).
- `Platon found no plasmid in sample ...`: a result.
- BLAST with about 225 GB of memory: file cache.
- Failed jobs after Ctrl-C or a kill: the stop cut them short, unless the end of a job's log shows an error of its own.

## What a resume repeats

- Only what did not finish. Finished steps stay.
- After a changed setting, also the steps that use it and everything after them. A new `medaka_model` repeats the assembly and what follows, a new decontamination policy the screen and what follows. New values for `threads` or the temporary folder repeat nothing.
- After an update of BacFlux: the release notes say under "Before you upgrade" what is redone. Make a dry run first and show the user the number of steps.
