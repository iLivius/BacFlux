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

1. Find the run record folder: the path `launch.py` printed, or the newest folder in `<output folder>/bioflux/runs/`. For a run not started with `launch.py`, use `--output-dir <output folder>` instead of `--record`:
   - It reads the newest run record in that folder, if there is one. Compare `record` in the answer with the run the user means. If it is another run's, the answer says nothing about the user's run, and files in the output folder may be from the other one: tell the user.
   - Without a record, it reads the newest Snakemake log in the current folder that can be about this output folder, unless a Snakemake process of the user is working there (step 5). A start that broke off before its first job does not say which output folder it was for: if `state` is `unknown`, read the end of the log that `console` names, and ask the user whether that start was theirs.
   - Use `--launch-dir <launch folder>` only when `record` is another run's, or when the run was started in another folder. It takes the newest log there, whichever run wrote it: ask the user whether the start time in the log's name (`console`) fits their run. If it does not, the whole answer is about another run: do not pass on its `state`. Look in `<launch folder>/.snakemake/log/` for the log whose name has the right start time, read its end, and say only what it shows.
2. Run `python tools/status.py --record <record> --json`. For a routine check, hand the record to the `run-watcher` subagent instead and use its short report.
3. Read `state`: `running`, `finished`, `stopped`, `failed`, `interrupted` or `unknown`. Report it with the steps done and the stages finished, naming the last finished stage. For numbers, read the result files that `summarize` lists. Stages that do not apply to this run's config (monitor.yaml `when`) are not listed.
4. If there is a `problem`, read its `kind`:
   - `deliberate_stop`: the workflow stopped on purpose. Give the `reason` and the `next_step`.
   - `stopped_by_signal`: Snakemake was told to stop (Ctrl-C, or a kill signal). The `reason` names the jobs that show as failed since then, with their logs. The stop cut them short, or they failed by themselves: after a plain `kill`, Snakemake lets the running jobs finish. Read the end of each of these logs first, and tell the user which job failed by itself. Ask the user whether the stop was intended before suggesting anything.
   - `not_started`: `launch.py` could not start the run, so nothing was computed and there is no log to read. Give the `reason` and the `next_step`.
   - `known_failure`: a known signature. Give the `rule`, the `reason`, the `next_step` and the log file to read.
   - `failure`: unknown cause. Give the `rule`, the `reason`, the `next_step` and the log file. Read the end of that log, and say only what it shows.

   The `reason` can name further failed jobs with their logs. Pass all of them on: each must be settled before the run goes on. If the list ends with "and <n> more", the console names the others.

   State `interrupted` with a `known_failure` or a `failure`: that job had failed before the run was stopped or broke off. Its cause must be settled before a resume, also when the stop was intended.

   State `interrupted` without a `problem`: the screen session is gone and no exit was recorded, as after a kill, a restart of the machine or too little memory. Say that the cause is not known, read the end of `console.log`, and ask the user whether they know of a kill or a restart.

   Tables written before a workflow adopted `stopped` record a stopped run as `failure`; Snakemake's stop lines decide.
5. Report `degraded` and `cannot_see` in one line each. A run not started with `launch.py` cannot be seen in full. Ask for the console file if the user kept one. If `cannot_see` says that another run may be going in the output folder, `state` is only the recorded run's: say both, and ask the user which run they mean before you call anything finished. How to read the entries of `cannot_see`:
   - "whether another run is going in this output folder" (begins with): a sign of another run, because a Snakemake process of the user is working in the launch folder. All runs of this clone share that folder, so the process may belong to a run on another output folder: ask the user. If they confirm that, the recorded state stands: go on.
   - "a run started on another host or by another user (only your own Snakemake processes on this machine are seen)": no sign of another run. Every answer without a run record has this entry.
   - "the screen session (the run was started" (begins with) names another host or another user. The screen session cannot be seen from here, so `state` is `unknown`. Name the host or the user, and ask the user to check there. Until that is settled, do not say that the run is over, and offer neither a resume nor a new start in that output folder: `launch.py` refuses both.
   - "screen sessions (screen -ls gave no answer; try again)": whether the run is going is not known at the moment. Ask again in a minute, and offer nothing until there is an answer.
   - "launch.json of the run record" (begins with): the file that names the run's screen session is missing or damaged, so `state` can be `unknown` while the run is going. Have the user look with `screen -ls` on the machine of that run.
   - "newer Snakemake logs of the launch folder, which were left out" (begins with): no sign of trouble. Those logs are about other output folders, do not say which, or come from a command that runs no job, such as an unlock or a report.
   - "a Snakemake log of this run" (begins with): no log it looked at is known to be about this output folder. `state` then rests on the outcome table alone.
   - "which run wrote the outcome table's last row" (begins with): another run probably ended in this output folder. If `outcome` is null, `state` leaves that row out. If not, `state` and perhaps the failed rule come from that row and may be the other run's: say so. Tell the user its outcome and time, and that the files there may be that run's. Ask which run they mean before you offer a resume or a summary. If the last of `attempts` has no `exit`, look also at `host` in the record's `launch.json`, and ask the user whether they started that run themselves: a run of another host or user gets no entry of its own here. For such a run the point on the screen session above holds, whatever the `state`.

   Two things no entry tells you. Without a run record, `state` is `running` for every output folder while `snakemake_pids` names a process, and no log is read: if that process is another run's, say that nothing can be said about the user's run yet, and look again when it has ended. And only the record's launch folder is searched: if the user has another clone of BacFlux, ask whether a run is going there.
6. Offer a resume only when the cause of every failed job is clear and fixed. After `stopped_by_signal`, or state `interrupted` without a failed job, you may offer it once the user has confirmed that nothing of that run is still going, and once each job that failed by itself after the stop is settled. A resume goes through the `run` skill: `launch.py --resume`, after the user agrees. A config change for a resume goes through `configure`, which then starts from the run's own config, after the user agrees.
7. If the state is `finished`, say so. Offer the `summarize` skill only when no other run may be going in the output folder (step 5).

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
