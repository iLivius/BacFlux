"""Record how a BacFlux run ended: one row in logs/run_outcome.tsv and one line on the console.

Why this is needed
------------------
Snakemake ends a run with lines of its own and an exit status (0 when every job worked, 1
otherwise). After a failure, the jobs that failed are named in "Error in rule ..." blocks
somewhere above, often hundreds of lines up, between the lines of the jobs that went on, and
nothing about the outcome is kept in the output folder. This module gives every run that ran
jobs:
  * one line near the end of the console output that says whether the run succeeded and,
    if not, which jobs did not finish and where their logs are, and whether the run was
    stopped (Ctrl-C, or a kill signal such as a batch system's time limit);
  * under that line, after a failure or a stop, the last [BacFlux] lines of the logs of the
    jobs that did not finish (failed_job_details()). Usually the last of them is the message
    in which a BacFlux script or rule says why it stopped, which would otherwise stay in the
    job's log;
  * one row in <output_dir>/logs/run_outcome.tsv with the same facts, so that the outcome
    of the latest run, and of the runs before it, can be read later without the console.

Who calls it
------------
The onsuccess: and onerror: handlers at the end of workflow/Snakefile, the code Snakemake
runs once when a run ends, in the main Snakemake process. They call report_run_end() with:
  * "success" or "failure";
  * `log`, which Snakemake hands every handler: the path of its own log of this start,
    <launch folder>/.snakemake/log/<date and time>.snakemake.log;
  * the path of the table (RUN_OUTCOME_TSV, set in workflow/rules/shared/00_common.smk).
The Snakefile loads this file as a module; no rule runs it.

The table
---------
Tab-separated, one header line, then one row per run that ran jobs, the latest last:
    finished       when the run ended: the local date and time, to the second
                   (2026-11-27T14:05:09)
    outcome        success, failure or stopped. stopped: Snakemake was told to stop
                   (Ctrl-C, or a kill signal such as a batch system's time limit;
                   was_stopped()). failure: any other run that did not complete,
                   a job that failed, for example. A run that a [BacFlux] check
                   stops on purpose before any job runs adds no row.
    failed_jobs    the failed jobs, each as "rule (wildcards)", separated by ";"
                   (annotation (sample=S1)); "-" when there are none
    job_logs       the log files of those jobs, separated by ";"; "-" when there are none
    snakemake_log  Snakemake's own log of this start; "-" when there is none
Rows are only ever added, never changed.

How the failed jobs are found
-----------------------------
By reading Snakemake's own log of the start; find_failed_jobs() describes the lines it
reads, and was_stopped() the lines Snakemake writes when it is told to stop. The job logs
Snakemake copies into its own log when it is started with --show-failed-logs are skipped
(lines_outside_copied_logs()). Snakemake 9.14.6, the oldest version BacFlux runs with, and
9.27.1 write these lines the same way (their code was compared). Should a later version write
them differently, the failed jobs would be missing from the row and the line, and a stopped run
would read failure; but whether the run succeeded, which comes from the handler Snakemake calls,
would still be right.

Uses only the Python standard library. Tests: test_run_outcome.py (same folder).
"""

import datetime
import os
import re
import sys

# The columns of the table, in their order.
TABLE_COLUMNS = ["finished", "outcome", "failed_jobs", "job_logs", "snakemake_log"]

# What a cell holds when there is nothing to put in it.
NOTHING = "-"


# ── The lines of Snakemake's log that tell which jobs failed ──
#
# When a job starts, Snakemake writes a block that describes it. The first line names the
# rule: "rule <name>:", or "localrule <name>:" for a job that runs on the computer that runs
# Snakemake itself (BacFlux's download steps, for example), or the same with "checkpoint"
# in place of "rule". The items under it are indented:
#     rule annotation:
#         input: ...
#         output: ...
#         log: /data/out/logs/annotation_S1.log
#         jobid: 44
#         benchmark: /data/out/logs/benchmarks/annotation_S1.tsv
#         reason: ...
#         wildcards: sample=S1
#         threads: 24
#         resources: ...
# The job id is unique within one start of Snakemake. A rule that runs once per run (a
# download, for example) has no wildcards line.
# The log item of this block lists only the log files the rule itself writes, its log:
# entry: Snakemake 9.14.6 and 9.27.1 build it from that entry alone (Job.log_info() in
# their jobs.py). That is how failed_job_details() tells them from an executor's log of the
# job, which only the error block below adds. (A rule with a message: entry gets a start
# block of another shape, "Job <id>: <message>", without these items; no BacFlux rule has
# one.)
# The header may stand after four spaces: Snakemake indents the blocks of the jobs of a
# group job (several jobs sent to a cluster as one) by four spaces. A deeper line that looks
# the same is not a header: the summary Snakemake writes when a group job fails lists its
# jobs as "rule <name>:" lines eight spaces deep, without their wildcards.
JOB_START = re.compile(r"^(?: {4})?(?:local)?(?:rule|checkpoint) (\S+):$")

# When a job fails, Snakemake writes a second block. It repeats the job id and the log, but
# not the wildcards, which are therefore taken from the start block with the same job id:
#     Error in rule annotation:
#         message: None
#         jobid: 44
#         input: ...
#         output: ...
#         log: /data/out/logs/annotation_S1.log (check log file(s) for error details)
#         conda-env: ...
#         shell:
#             <the job's command, over many lines>
#             (command exited with non-zero exit code)
# On a cluster, the log item can also name the cluster's own log of the job: Snakemake
# 9.14.6 and 9.27.1 list the rule's own logs first, then any log the executor (the plugin
# that sends jobs to the cluster) hands it (Job.get_log_error_info() in their jobs.py). As
# for the start block, the header may stand after four spaces (a job of a group job).
JOB_ERROR = re.compile(r"^(?: {4})?Error in rule (\S+):$")

# The indented items of either block that are needed here: the job id, the log or logs, the
# wildcards, and "shell:", after which the job's command follows. The command can hold any
# text, so nothing after "shell:" is read as an item.
BLOCK_ITEM = re.compile(r"^\s+(jobid|log|wildcards|shell):\s?(.*)$")

# What Snakemake writes after the log paths in an error block.
LOG_PATHS_SUFFIX = " (check log file(s) for error details)"

# A job whose command ended without an error but did not make every file it should have
# made. Snakemake writes no error block for it, only these two lines:
#     MissingOutputException in rule <name> in file "<rule file>", line <n>:
#     Job <job id>  completed successfully, but some output files are missing. ...
MISSING_OUTPUT_RULE = re.compile(r"^MissingOutputException in rule (\S+) in file ")
MISSING_OUTPUT_JOB = re.compile(r"^Job (\d+)\s+completed successfully, but some output files are missing")

# A failed job that Snakemake starts once more, because it was started with --retries (no
# BacFlux rule asks for a second attempt itself). Its first failure no longer counts: if the
# second attempt fails as well, Snakemake writes a new error block for it.
JOB_RESTART = re.compile(r"^Trying to restart job (\d+)\.$")

# The job logs that Snakemake copies into its own log when it is started with
# --show-failed-logs. Each copy starts with a line naming the log, then a row of "=" signs,
# then the log's own lines, and ends with the same row of "=" signs:
#     Logfile /data/out/logs/viral_identification_virsorter2_S1.log:
#     ===================================================================
#     <the lines of the job's log>
#     ===================================================================
# A tool's log can hold lines that look like Snakemake's (VirSorter2, for one, runs Snakemake
# inside), and they must not be read as BacFlux's jobs: a copied "Error in rule ...:" block
# would add a job that never ran, or, with the same job id, replace the real failed job.
COPIED_LOG_HEADER = re.compile(r"^Logfile .+:$")

# The lines Snakemake writes when it is told to stop before the end: on Ctrl-C (the signal
# SIGINT), "Terminating processes on user request, ...", and on a plain kill signal (SIGTERM,
# which is how a batch system stops a job at its time limit), "Will exit after finishing
# currently running jobs (scheduler).". A Ctrl-C typed in a terminal, and a batch system's
# signal, reach the running jobs too, so the jobs a stop cut short are then reported in
# "Error in rule" blocks, like jobs that failed.
STOP_LINES = (
    "Terminating processes on user request",
    "Will exit after finishing currently running jobs",
)

# ── The [BacFlux] lines repeated under the outcome line ──
#
# Every message that BacFlux's own scripts and rules write for a person to read begins with
# "[BacFlux]". When a BacFlux step stops on purpose, the message that says why goes into its
# job's log. Some rules copy their [BacFlux] lines to the console with a grep after the
# script, but Snakemake runs every shell command in strict mode (set -e), so a script that
# fails ends the job before that grep runs: after a failure the message is only in the log.
# So report_run_end() repeats those lines under the outcome line (failed_job_details()):
#   * at most JOB_LOG_LINES_SHOWN lines of each log, the LAST ones, because a script writes
#     the line that says why it stopped last. A job that ended with a tool's own error, and
#     not with a BacFlux message, shows only the [BacFlux] notes its log held before (some
#     scripts write such notes while they work), so the reason is then in the log itself;
#   * at most DETAIL_LINES_SHOWN lines in all. With --keep-going a whole batch of samples
#     can fail for the same reason; the outcome line already names every failed job and its
#     log, so after this many lines one closing line says how many of the lines picked from
#     the logs (at most JOB_LOG_LINES_SHOWN from each) were left out.
BACFLUX_PREFIX = "[BacFlux]"
JOB_LOG_LINES_SHOWN = 5
DETAIL_LINES_SHOWN = 20


def lines_outside_copied_logs(log_lines):
    """The lines of Snakemake's log, without the job logs it copied in (COPIED_LOG_HEADER).

    log_lines: the lines of Snakemake's own log of one start (read_log_lines()).
    Returns the other lines, unchanged and in their order. A copy is recognised by its
    "Logfile ...:" line followed by a row of "=" signs, and skipped up to the same row again.
    Should a job's log itself hold that exact row, the skipping ends there, early; the lines
    after it are then read as Snakemake's (no tool BacFlux runs writes such a row).
    Called by find_failed_jobs() and was_stopped().
    """
    kept = []
    previous_line = ""
    closing_row = None   # while inside a copied log: the row of "=" signs that closes it
    for raw_line in log_lines:
        line = raw_line.rstrip("\r\n")
        if closing_row is not None:
            if line == closing_row:
                closing_row = None
            continue
        if COPIED_LOG_HEADER.match(previous_line) and line != "" and set(line) == {"="}:
            closing_row = line
            continue
        kept.append(raw_line)
        previous_line = line
    return kept


def was_stopped(log_lines):
    """True when Snakemake's log says it was told to stop (STOP_LINES), False otherwise.

    log_lines: the lines of Snakemake's own log of one start (read_log_lines()).
    Called by report_run_end(), which then says in its line that the run was stopped.
    """
    for raw_line in lines_outside_copied_logs(log_lines):
        for stop_line in STOP_LINES:
            if raw_line.startswith(stop_line):
                return True
    return False


def find_failed_jobs(log_lines):
    """The jobs that Snakemake's log reports as failed, in the order in which they failed.

    log_lines: the lines of Snakemake's own log of one start (read_log_lines()).
    Returns a list with one dictionary per failed job:
        rule       the rule's name
        wildcards  the job's wildcards as Snakemake writes them ("sample=S1"), or "" for a
                   job without wildcards (or when the log does not say)
        logs       a list of the job's log files, as its error block names them; empty
                   when its rule has none. On a cluster it can also hold the executor's own
                   log of the job, after the rule's logs (see JOB_ERROR).
        rule_logs  only the log files the rule itself writes, as the block Snakemake wrote
                   when the job started names them (see JOB_START); never an executor's
                   log. Empty when that block is missing or names no log.
    A job that failed and was then started again counts only if it failed again. When
    Snakemake was started with --quiet, its log holds none of these blocks, and the list
    is empty. The job logs Snakemake copied into its log (--show-failed-logs) are not read.
    Called by report_run_end(), for the failed jobs of the row and the line.
    """
    log_lines = lines_outside_copied_logs(log_lines)
    started = {}   # job id -> the start block of that job: its rule, wildcards and logs
    failed = {}    # job id -> the error of that job: its rule and logs (dicts keep the order of failure)
    block = None   # the block being read, while its indented items follow
    missing_output_rule = ""   # the rule named by the last MissingOutputException line

    for raw_line in log_lines:
        line = raw_line.rstrip("\r\n")

        # A block header (a job starts, or a job failed) begins a new block; the block read
        # until now is complete.
        start_header = JOB_START.match(line)
        error_header = JOB_ERROR.match(line)
        if start_header or error_header:
            _file_block(block, started, failed)
            if start_header:
                block = {"kind": "start", "rule": start_header.group(1)}
            else:
                block = {"kind": "error", "rule": error_header.group(1)}
            block["jobid"] = ""
            block["wildcards"] = ""
            block["logs"] = []
            continue

        # An indented line (one that starts with a space or a tab) belongs to the block being
        # read. Only the items listed in BLOCK_ITEM matter; the others (input, output,
        # reason, ...) are passed over.
        if block is not None and line[:1] in (" ", "\t"):
            item = BLOCK_ITEM.match(line)
            if item is None:
                continue
            key = item.group(1)
            value = item.group(2).strip()
            if key == "shell":
                _file_block(block, started, failed)
                block = None
            elif key == "jobid":
                block["jobid"] = value
            elif key == "wildcards":
                block["wildcards"] = value
            elif key == "log":
                block["logs"] = split_log_paths(value)
            continue

        # Any other line ends the block being read, and may itself be one of the single
        # lines that matter: a restart, or a job that left a file missing.
        _file_block(block, started, failed)
        block = None

        restart = JOB_RESTART.match(line)
        if restart:
            failed.pop(restart.group(1), None)
            continue
        missing_rule = MISSING_OUTPUT_RULE.match(line)
        if missing_rule:
            missing_output_rule = missing_rule.group(1)
            continue
        missing_job = MISSING_OUTPUT_JOB.match(line)
        if missing_job:
            failed[missing_job.group(1)] = {"rule": missing_output_rule, "logs": []}

    # The log may end inside a block.
    _file_block(block, started, failed)

    # Each failure, completed from the start block of the same job: the wildcards always come
    # from there, and the rule and the logs when the failure did not name them (a missing
    # output names no log; a MissingOutputException line cut off from the log, no rule).
    # The rule's own logs (rule_logs) always come from the start block, which lists no
    # executor's log (see JOB_START); failed_job_details() reads only those.
    failed_jobs = []
    for jobid, failure in failed.items():
        start = started.get(jobid, {})
        rule = failure["rule"]
        if not rule:
            rule = start.get("rule", f"job {jobid}")
        logs = failure["logs"]
        if not logs:
            logs = start.get("logs", [])
        failed_jobs.append({
            "rule": rule,
            "wildcards": start.get("wildcards", ""),
            "logs": logs,
            "rule_logs": start.get("logs", []),
        })
    return failed_jobs


def _file_block(block, started, failed):
    # Store a block that has been read to its end: a start block in `started`, an error block
    # in `failed`, both under the job's id. A block without a job id is dropped; Snakemake
    # always writes one, so this happens only if the log was cut off. Called by
    # find_failed_jobs() only.
    if block is None or not block["jobid"]:
        return
    if block["kind"] == "start":
        started[block["jobid"]] = block
    else:
        failed[block["jobid"]] = block


def split_log_paths(text):
    """The log paths of one log item of a Snakemake block, as a list.

    Snakemake joins several paths with ", ", and an error block ends the item with
    LOG_PATHS_SUFFIX, which is removed first. Called by find_failed_jobs().
    """
    text = text.removesuffix(LOG_PATHS_SUFFIX)
    paths = []
    for path in text.split(", "):
        path = path.strip()
        if path:
            paths.append(path)
    return paths


def describe_job(job):
    """A failed job as one text: "rule (wildcards)", or the rule alone for a job without
    wildcards. For example "annotation (sample=S1)" or "cazyme_db_download".
    Called by append_outcome_row() (the table), outcome_message() (the line) and
    failed_job_details() (the lines under it)."""
    if job["wildcards"]:
        return f"{job['rule']} ({job['wildcards']})"
    return job["rule"]


def snakemake_own_log(log_paths):
    """Snakemake's own log of this start, from the value `log` of a handler, or "" if none.

    Snakemake 9 hands the handlers a list: its own log, plus the file of any logger plugin
    the user added. A single path given as text is accepted too. Snakemake's own log is the
    one whose name ends in ".snakemake.log" (it is named after the time the start began).
    Called by report_run_end(), which reads that log.
    """
    if not log_paths:
        return ""
    if isinstance(log_paths, str):
        log_paths = [log_paths]
    for path in log_paths:
        if str(path).endswith(".snakemake.log"):
            return str(path)
    return ""


def read_log_lines(path):
    """The lines of a log file. A byte that is not valid text (output of a tool that was
    copied into a message) becomes a placeholder character instead of stopping the reading.
    Called by report_run_end(), for Snakemake's own log."""
    with open(path, encoding="utf-8", errors="replace") as handle:
        return handle.readlines()


def bacflux_lines_of_log(path, limit=JOB_LOG_LINES_SHOWN):
    """The last lines of one job's log that begin with [BacFlux] (BACFLUX_PREFIX).

    path:   one log file that the rule of a failed job writes (one of its "rule_logs" in
            find_failed_jobs())
    limit:  how many lines to give back at most (JOB_LOG_LINES_SHOWN); the last ones are
            kept, because a script writes the line that says why it stopped last
    Returns those lines in their order, without the spaces and the line end around them.
    Returns an empty list when the log holds none, or is missing or cannot be read: a job
    can fail before it writes its log, and the outcome line names the log anyway.
    The log is read one line at a time, so a large tool log is never held in memory as a
    whole. A byte that is not valid text becomes a placeholder character instead of
    stopping the reading, as in read_log_lines().
    Called by failed_job_details().
    """
    found = []
    try:
        with open(path, encoding="utf-8", errors="replace") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line.startswith(BACFLUX_PREFIX):
                    continue
                found.append(line)
                # Keep only the last `limit` lines found so far: drop the oldest one.
                if len(found) > limit:
                    found.pop(0)
    except OSError:
        return []
    return found


def failed_job_details(failed_jobs, limit=DETAIL_LINES_SHOWN):
    """The lines printed under the outcome line: the [BacFlux] lines of the logs of the jobs
    that did not finish (bacflux_lines_of_log()), indented and led by the job, so that they
    read as details of the line above. For example:
        "  find_ont_adapter (sample=S1): [BacFlux] scan S1: cannot read an input file: ..."

    failed_jobs: the jobs find_failed_jobs() found. Only their "rule_logs" are read, the logs
                 the rule itself writes, and never an executor's log of the job. On a
                 cluster, the executor's log holds what the Snakemake process on the node
                 printed, and that process reads the workflow again, so the log also holds
                 its start-up [BacFlux] NOTE and WARNING lines (the ONT adapter notes, or a
                 Medaka model warning for another sample). Shown here, they would read as
                 the job's reason.
    limit:       how many of these lines to give at most (DETAIL_LINES_SHOWN); when there
                 are more, one closing line says how many of them were left out. It counts
                 only the lines picked from the logs, at most JOB_LOG_LINES_SHOWN from each,
                 not every [BacFlux] line the logs hold, so it says that the logs named in
                 the outcome line hold them all.
    Returns the lines in the order of the jobs; an empty list when no log holds one.
    Called by report_run_end().
    """
    details = []
    for job in failed_jobs:
        for log_path in job["rule_logs"]:
            for line in bacflux_lines_of_log(log_path):
                details.append(f"  {describe_job(job)}: {line}")
    if len(details) <= limit:
        return details
    not_shown = len(details) - limit
    closing_line = f"  ... and {not_shown} more such line(s) not shown; the logs named above hold them all."
    return details[:limit] + [closing_line]


def _one_line(text):
    # A cell of the table must hold no tab or line break, or the row would break apart.
    # File names never hold them in practice; this is a safeguard. Called by
    # append_outcome_row() only.
    return str(text).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def append_outcome_row(table_path, finished, outcome, failed_jobs, snakemake_log):
    """Add one row to the outcome table, with a header line first if the table is new.

    table_path:     the table (RUN_OUTCOME_TSV); its folder is created when it is missing
    finished:       the date and time the run ended, as text
    outcome:        "success", "failure" or "stopped" (report_run_end() decides which)
    failed_jobs:    the list find_failed_jobs() returned (empty after a success)
    snakemake_log:  the path of Snakemake's own log of this start, or ""
    Called by report_run_end().
    """
    job_descriptions = []
    log_paths = []
    for job in failed_jobs:
        job_descriptions.append(describe_job(job))
        log_paths.extend(job["logs"])

    # The five cells, in the order of TABLE_COLUMNS. An empty list joins to "", and `or` then
    # puts NOTHING ("-") in its place, as it does for a missing Snakemake log.
    row = [
        finished,
        outcome,
        ";".join(job_descriptions) or NOTHING,
        ";".join(log_paths) or NOTHING,
        snakemake_log or NOTHING,
    ]

    table_folder = os.path.dirname(table_path)
    if table_folder:
        os.makedirs(table_folder, exist_ok=True)
    table_is_new = not os.path.exists(table_path) or os.path.getsize(table_path) == 0
    with open(table_path, "a", encoding="utf-8") as table:
        if table_is_new:
            table.write("\t".join(TABLE_COLUMNS) + "\n")
        cells = []
        for value in row:
            cells.append(_one_line(value))
        table.write("\t".join(cells) + "\n")


def outcome_message(outcome, failed_jobs, snakemake_log, table_path, table_written=True,
                    stopped=False):
    """The one line printed when the run ends: what happened, and what to do after a failure.

    stopped: True when Snakemake's log says it was told to stop (was_stopped()). The jobs in
             failed_jobs are then the ones the stop cut short, or that failed before it, so
             the line says they did not finish rather than that they failed.
    The line ends by naming the table, unless the row could not be written (table_written
    False); report_run_end() then prints a NOTE after it."""
    if table_written:
        where_written = f" (outcome written to {table_path})"
    else:
        where_written = ""

    if outcome == "success":
        return f"[BacFlux] RUN SUCCEEDED: every requested file is complete{where_written}."

    if not snakemake_log:
        snakemake_log = "in .snakemake/log/ of the launch folder"

    # The jobs and their logs, as the line names them.
    job_descriptions = []
    log_paths = []
    for job in failed_jobs:
        job_descriptions.append(describe_job(job))
        log_paths.extend(job["logs"])
    if log_paths:
        logs_text = ", ".join(log_paths)
    else:
        logs_text = f"none named; see Snakemake's log, {snakemake_log}"
    start_again = f"Start the same command again; the jobs that finished are not repeated{where_written}."

    # Snakemake was told to stop: by Ctrl-C, or by a kill signal such as a batch system's
    # time limit. The jobs then named are not necessarily faulty, so the line does not ask
    # for a cause to fix; their logs are still named, for the case of a job that failed
    # before the stop.
    if stopped:
        if failed_jobs:
            return (
                f"[BacFlux] ERROR run: the run was stopped (Ctrl-C, or a kill signal such as a "
                f"batch system's time limit), and {len(failed_jobs)} job(s) did not finish: "
                f"{', '.join(job_descriptions)}. Their logs: {logs_text}. {start_again}"
            )
        return (
            f"[BacFlux] ERROR run: the run was stopped (Ctrl-C, or a kill signal such as a "
            f"batch system's time limit) before every requested file was made. {start_again}"
        )

    if failed_jobs:
        return (
            f"[BacFlux] ERROR run: {len(failed_jobs)} job(s) failed, so the run is incomplete: "
            f"{', '.join(job_descriptions)}. Their logs: {logs_text}. Fix the cause and start "
            f"the same command again; the jobs that finished are not repeated{where_written}."
        )

    # A failure without a failed job and without a stop line: most likely Snakemake was
    # started with --quiet, which leaves the job blocks out of its log, or it was stopped in
    # a way that left no line.
    return (
        f"[BacFlux] ERROR run: the run ended before every requested file was made, and "
        f"Snakemake's log names no failed job (the run may have been stopped with Ctrl-C or a "
        f"kill signal, or Snakemake started with --quiet). Read the end of Snakemake's log, "
        f"{snakemake_log}, then start the same command again{where_written}."
    )


def report_run_end(outcome, log_paths, table_path):
    """Record the outcome of the run that has just ended, and print it in one line.

    outcome:     "success" (from the onsuccess handler) or "failure" (from onerror)
    log_paths:   the value `log` that Snakemake hands the handler
    table_path:  the outcome table (RUN_OUTCOME_TSV)
    After a failure, the failed jobs, and whether Snakemake was told to stop, are read from
    Snakemake's own log; a failure in which Snakemake was told to stop goes into the table
    as "stopped". Then one row is added to the table and one line is printed to
    standard error, where Snakemake writes its own lines during a run. Under it come the
    [BacFlux] lines of the logs of the jobs that did not finish (failed_job_details()), if
    their logs hold any; when the table could not be written, they come after the NOTE
    described below, which speaks of "the line above". Snakemake runs its handlers before
    its last few lines (the path of its log, the time the run took and, after a failure,
    "WorkflowError: ..."), so those come after all of these.

    It never raises an error. An error inside a handler would make Snakemake report it and
    end with exit status 1, even after a run in which every job worked. So:
      * a table that cannot be written (a full disk, a folder without write permission)
        still gets the line, without "outcome written to", and a "[BacFlux] NOTE: ..." line
        after it;
      * anything else that goes wrong (it should not happen) is reported in one
        "[BacFlux] NOTE: ..." line.
    Either way, Snakemake ends the run as it would have without this module.
    """
    try:
        finished = datetime.datetime.now().isoformat(timespec="seconds")
        snakemake_log = snakemake_own_log(log_paths)
        failed_jobs = []
        stopped = False
        if outcome == "failure" and snakemake_log and os.path.isfile(snakemake_log):
            log_lines = read_log_lines(snakemake_log)
            failed_jobs = find_failed_jobs(log_lines)
            stopped = was_stopped(log_lines)

        # The outcome the table records. Snakemake calls the same handler (onerror) for a
        # run in which a job failed and for a run it was told to stop, so the table tells
        # the two apart here: a stopped run has not necessarily met a fault, and whoever
        # reads the table (a person or a monitoring tool) may want to treat it as
        # interrupted rather than failed. The jobs the stop cut short are still listed.
        if stopped:
            table_outcome = "stopped"
        else:
            table_outcome = outcome

        # The row first, so that the line can say where the outcome was written.
        table_error = None
        try:
            append_outcome_row(table_path, finished, table_outcome, failed_jobs, snakemake_log)
        except OSError as error:
            table_error = error

        table_written = table_error is None
        print(outcome_message(outcome, failed_jobs, snakemake_log, table_path, table_written, stopped),
              file=sys.stderr)
        if not table_written:
            print(
                f"[BacFlux] NOTE: BacFlux could not add this outcome to {table_path} ({table_error}). "
                f"The line above and Snakemake's exit status still say how the run ended; check that "
                f"this folder can be written before the next run.",
                file=sys.stderr,
            )

        # Then the [BacFlux] lines of the logs of the jobs that did not finish, each led by
        # its job (failed_job_details()). After a success the list of jobs is empty, so
        # nothing is printed. The table is not changed: it keeps the five columns of
        # TABLE_COLUMNS.
        for detail in failed_job_details(failed_jobs):
            print(detail, file=sys.stderr)
    except Exception as error:
        if outcome == "success":
            ended = "succeeded"
        else:
            ended = "failed"
        print(
            f"[BacFlux] NOTE: the run {ended}, but BacFlux could not report its outcome ({error}). "
            f"Snakemake's own last lines and its exit status say how the run ended.",
            file=sys.stderr,
        )
