---
name: monitor
description: "Reports where a BacFlux run stands: stages done, steps, the last finished stage, a deliberate stop with its reason and the way on, or a failure with its rule log and likely cause, through tools/status.py. Use it whenever the user asks how a run is going, why it stopped, or how to resume."
allowed-tools: Bash(python tools/status.py *)
---

# monitor

## When to use

- The user asks how a run is going, whether it is finished, why it stopped or how to resume.
- After the `run` skill has started a run.

## Steps

1. Find the run record folder: the path `launch.py` printed, or the newest folder in `<output folder>/bioflux/runs/`. For a run not started with `launch.py`, use `--output-dir <output folder>` or `--launch-dir <folder>` instead of `--record`.
2. Run `python tools/status.py --record <record> --json`. For a routine check, hand the record to the `run-watcher` subagent instead and use its short report.
3. Read `state`: `running`, `finished`, `stopped`, `failed`, `interrupted` or `unknown`. Report it with the steps done and the stages finished, naming the last finished stage. For numbers, read the result files that `summarize` lists. Stages that do not apply to this run's config (monitor.yaml `when`) are not listed.
4. If there is a `problem`, read its `kind`:
   - `deliberate_stop`: the workflow stopped on purpose. Give the `reason` and the `next_step`.
   - `stopped_by_signal`: Snakemake was told to stop (Ctrl-C, or a kill signal). The jobs it cut short show as failed, but nothing is known to be wrong with them. Ask the user whether the stop was intended before suggesting anything.
   - `known_failure`: a known signature. Give the `rule`, the `reason`, the `next_step` and the log file to read.
   - `failure`: unknown cause. Give the `rule` and the log file. Read the end of that log, and say only what it shows.

   Tables written before a workflow adopted `stopped` record a stopped run as `failure`; Snakemake's stop lines decide.
5. Report `degraded` and `cannot_see` in one line each. A run not started with `launch.py` cannot be seen in full. Ask for the console file if the user kept one.
6. Offer a resume only when the cause is clear and fixed. A resume goes through the `run` skill: `launch.py --resume`, after the user agrees. A config change goes through `configure`, after the user agrees.
7. If the state is `finished`, say so, and offer the `summarize` skill.

BacFlux's points. `references/stops.md` has every deliberate stop and known failure with the way on.

- The end of a run: BacFlux prints `[BacFlux] RUN SUCCEEDED`, or `[BacFlux] ERROR run` with the failed jobs, and adds a row to `logs/run_outcome.tsv`. `status.py` reads both.
- A stage reads `done` as soon as one sample has finished it. With several samples, compare the number of files in its evidence with the number of samples before you say that a stage is finished.
- The stages do not finish in the order of the list: BacFlux works on several branches at once.
- `Medaka model checked` stays pending when the polishing is switched off (`medaka_model: false`).
- Five tools cannot stop a run: Platon, CheckV, QUAST, Qualimap and NanoPlot. When one of them fails, BacFlux goes on, and the run still ends as a success, but that result is "not analysed". Look for this before you call a run complete, in the output folder: `grep -l "^NOTE:" logs/*.log` and `grep -l "Platon exited" 06.plasmids/*/platon/verified_plasmids.txt`.
- A quiet console is normal during BLAST, GTDB-Tk, eggNOG and the trait profile, which can each take from minutes to 2 hours.
- With several samples, one failed job does not stop the others: `launch.py` uses `--keep-going`. A resume repeats only what is not finished.

## Confirm with the user

- Any resume it proposes, and any config change.

## Never

- Never start, stop, resume or kill a run from this skill.
- Never guess a cause the status output and the logs do not show. Say "the cause is not known yet".
- Never edit or delete a log, a record or an output.
- Never call a run finished because the console went quiet. Use `state`.

## References

- `tools/status.py`: the options are in its header. `tools/monitor.yaml`: the stages, stops and known failures.
- `.claude/skills/monitor/references/stops.md`: the deliberate stops and the known failures in detail.
- `docs/troubleshooting.md`: the manual's page on stops.
