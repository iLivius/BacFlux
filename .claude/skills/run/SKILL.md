---
name: run
description: "Launches a BacFlux run the safe way: checks first, shows the exact command, cores and expected duration, and after the user agrees starts it in a detached screen session with the console captured and a run record written, through tools/launch.py. Use it whenever the user asks to start, restart or resume a run."
---

# run

## When to use

- The user asks to start, restart or resume a run.

## Steps

1. Run the `check-setup` skill first, with the run config. Do not go on while a FAIL stands. For a WARN, tell the user and let them decide. Before a first launch on this machine, a `conda_prefix` WARN means the run would build every conda environment anew: go to the machine-folder step of `check-setup` first.
2. Pick a short run name with the user (letters, digits and dashes). Choose the number of cores with the user. If you do not know the machine's free cores, ask.
3. Show the plan without starting anything:
   `python tools/launch.py --config <config file> --name <name> --cores <N> --dry-run`
   Add `-- <extra Snakemake arguments>` at the end only when the user asked for them. Never put `--config` or `--configfile` there: `launch.py` refuses them. A changed setting goes into the run config, through the `configure` skill.
4. Read the exit code of the dry run. Exit 2 means refused: tell the user the reason from the output, and do not work around it. Where the reason gives a command that clears a lock or ends the record of a run that is over, do not run it yourself: the user runs it in a terminal, once they have made sure that the run is over. Exit 1 means the checks gave warnings and the warnings are not accepted yet: the plan is shown all the same, unless something else is in the way too, which the output then names after the warnings (a run that is going, a lock). Tell the user the warnings and let them decide. What else is in the way must be settled first: `--accept-warnings` does not get past it.
5. Show the user the exact command from the output, the cores, the memory the run needs and the expected duration. Say where the run record will be.
6. Wait for the user's yes. A yes to the dry run is not a yes to the launch.
7. Start the run: the same command without `--dry-run`. If the dry run exited 1 because of warnings and the user accepted them, add `--accept-warnings`.
8. A resume of a stopped or failed run uses the same command with `--resume`. It continues the newest run record and copies the failed rule logs first. With a changed setting, `--config` takes the new config file that `configure` wrote for this resume, and `--name` stays the run's old name. Show the plan with `--dry-run --resume` and ask first. A run that `launch.py` did not start cannot be resumed this way: it goes on as a new launch under a new name, with the config it was started with, the same output folder and `-- --rerun-incomplete` at the end. `launch.py` refuses a resume and a new start alike while the newest run record in the output folder is from another user or another machine and has no recorded end: its message says what to do.
9. A restart is either `--resume` (continue the newest run record) or a new launch under a new name. Ask the user which one, show the plan with `--dry-run`, and start it only after the user agrees. Never restart with `--forceall`, `--delete-all-output` or by deleting outputs.
10. Give the user what the command printed: the run record folder, the screen session and how to attach to it (`screen -r <session>`). In a later session, the name is `screen_session` in the record's `launch.json`; it changes with each resume. Detach with Ctrl-A then D. Never close it with Ctrl-C. Say that the session stays empty for the whole run: all output goes into the run record, so an empty screen does not mean that the run hangs. To follow the run, the user types `tail -f <record>/console.log` in a terminal (Ctrl-C there ends only `tail`), or asks you.
11. Check how it began: `python tools/status.py --record <record>`. Later checks belong to the `monitor` skill.

BacFlux's points.

- `launch.py` starts every run from the root of this repository, as BacFlux needs it. If the config changed after its last dry run, repeat the dry run of the `configure` skill first: `launch.py --dry-run` checks the computer and shows the command, but does not ask Snakemake for the plan.
- One run at a time in an output folder.
- Cores: 16 is a good start. No step takes more than `resources.threads`; a higher `--cores` lets several samples or steps run side by side.
- Memory: at least 60 GB. GTDB-Tk alone takes about 55 GB. BLAST will seem to take about 225 GB: that is file cache, not a problem.
- Duration, measured for one genome of 5.6 million base pairs on 16 cores, with the first build of the environments and all downloads: `illumina` 1 h, `nanopore` 1.5 h, `contigs` with geNomad and the mobilome 2.5 h, `hybrid` with every optional part 3.5 h. The trait profile adds almost 2 h per genome. Without a comparable run, say that it is an estimate.
- The first minutes of a first run: Snakemake builds up to 36 conda environments one after the other, about 10 minutes, and no step is counted yet. Then BacFlux downloads its databases, about 30 GB, when the steps that need them come up. Tell the user, so that the quiet console worries nobody.
- Look for lines with `[BacFlux] WARNING` in the console at the first check, such as a Medaka model for another flow cell. BacFlux goes on after a warning, so tell the user while stopping still saves time.

## Confirm with the user

- The launch: the exact command, the cores, the memory and the expected duration.
- A resume, after the user has seen the reason the run stopped.
- `--summarize-at-end`, only when the user asks for it.

## Never

- Never start a run without the user's yes to the exact command.
- Never run Snakemake directly. Always use `tools/launch.py`.
- Never start a second run on the same output folder.
- Never delete the run record, the `.snakemake` folder or any output to make a launch pass. Never run a clean-up script.
- Never run `snakemake --conda-cleanup-envs`: it removes BacFlux's conda environments, also while another run uses them.
- Never change the workflow's code to get past a refusal.

## References

- `tools/launch.py`: the options are in its header.
- `.claude/skills/monitor/SKILL.md`: what to do after the start.
