"""Tests for run_outcome.py.

What the module does, in one sentence: when a run ends, it reads which jobs failed from
Snakemake's own log, adds one row to logs/run_outcome.tsv and prints one line that says how
the run ended.

The promises these tests pin down:
  * a failed job is found with its rule, its wildcards (taken from the block Snakemake wrote
    when the job started, because the error block does not repeat them) and its log;
  * a job that finished is not reported; a job that left an output missing is (Snakemake
    writes no error block for it); a job that failed once and then worked on its second
    attempt is not, but one that failed twice is, once;
  * the job of a failed group job (cluster only) keeps the wildcards of its start block;
  * a log without job blocks (Snakemake started with --quiet) gives no failed job;
  * a job log that Snakemake copied into its own log (--show-failed-logs) is not read, even
    when it holds lines that look like a Snakemake error block;
  * a run that Snakemake was told to stop (Ctrl-C, a kill signal) is recognised: its row
    says stopped, not failure, and its line says it was stopped and names the jobs the stop
    cut short, without asking for a cause to fix;
  * the table gets its header line once, then one row per call, with "-" in empty cells;
  * report_run_end() prints "[BacFlux] RUN SUCCEEDED: ..." or "[BacFlux] ERROR run: ..." and
    never raises: when the table cannot be written, the line still comes, without "outcome
    written to", followed by a "[BacFlux] NOTE: ..." line; any other error gives one NOTE;
  * under the line, the [BacFlux] lines of the logs of the jobs that did not finish are
    repeated, each led by its job: at most the last five of each log and twenty in all,
    read only from the logs the rule itself writes, never from a cluster executor's log of
    the job; the table keeps its five columns.

The log excerpts below are copied from real Snakemake 9.27.1 logs, trimmed to the lines that
matter, with long lines shortened and the folders replaced by short neutral ones (/data/...):
  * BACFLUX_FAILURE_LOG, from a contigs-mode run of BacFlux on two public genomes (SAMPLE1 and
    SAMPLE2), asked for the read mapping of each; SAMPLE2's input file had been made
    unreadable, so its filter_contigs job failed while SAMPLE1 went on to map_contigs;
  * MISSING_AND_RETRY_LOG, from a three-rule test workflow made to fail in three ways: a
    command that fails (rule make, wildcard s=B), a command that ends without error but makes
    no output (rule missing), and a command that fails on its first attempt only (rule
    retry_ok, which allows a second attempt);
  * COPIED_LOG_FAILURE_LOG, STOPPED_BY_CTRL_C_LOG and STOPPED_AFTER_RUNNING_JOBS_LOG, from
    small test workflows run with --show-failed-logs, or stopped by a signal (see each).
SECOND_ATTEMPT_FAILS, GROUP_FAILURE_LOG and CLUSTER_FAILURE_LOG are made by hand in the same
format (see each).
Every file the tests write goes into pytest's temporary folder (tmp_path).

Run: pytest workflow/scripts/run_outcome/test_run_outcome.py
"""

import os
import re
import sys

# The module sits in the same folder as this test file. Putting that folder first on the
# list of places where Python looks for modules makes "import run_outcome" work wherever
# pytest is started from.
TEST_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, TEST_DIR)

import run_outcome  # noqa: E402  (this import must come after the line above)


BACFLUX_FAILURE_LOG = """\
Job stats:
job               count
--------------  -------
filter_contigs        2
map_contigs           2
total                 4

Select jobs to execute...
Execute 2 jobs...
[Fri Nov 27 17:42:09 2026]
localrule filter_contigs:
    input: /data/in/SAMPLE1.fasta
    output: /data/out/02.assembly/SAMPLE1/contigs_filt.fasta
    log: /data/out/logs/filter_contigs_SAMPLE1.log
    jobid: 3
    reason: Missing output files: /data/out/02.assembly/SAMPLE1/contigs_filt.fasta
    wildcards: sample=SAMPLE1
    resources: tmpdir=/tmp
[Fri Nov 27 17:42:09 2026]
localrule filter_contigs:
    input: /data/in/SAMPLE2.fasta
    output: /data/out/02.assembly/SAMPLE2/contigs_filt.fasta
    log: /data/out/logs/filter_contigs_SAMPLE2.log
    jobid: 1
    reason: Missing output files: /data/out/02.assembly/SAMPLE2/contigs_filt.fasta
    wildcards: sample=SAMPLE2
    resources: tmpdir=/tmp
RuleException:
CalledProcessError in file "/data/BacFlux/workflow/rules/contigs/20_assembly.smk", line 81:
Command 'set -euo pipefail;
        header_format=$(head -n 1 /data/in/SAMPLE2.fasta | grep -E 'length_[0-9]+|cov_[0-9.]+' || true)
            awk 'BEGIN{FS=" "} /^>/{print $1; next} {print}' /data/in/SAMPLE2.fasta > /data/out/02.assembly/SAMPLE2/contigs_filt.fasta
        fi' returned non-zero exit status 2.
[Fri Nov 27 17:42:09 2026]
Error in rule filter_contigs:
    message: None
    jobid: 1
    input: /data/in/SAMPLE2.fasta
    output: /data/out/02.assembly/SAMPLE2/contigs_filt.fasta
    log: /data/out/logs/filter_contigs_SAMPLE2.log (check log file(s) for error details)
    shell:

        # Look at the first header only: SPAdes writes the same style for every
        # record, so one line is enough to decide.
        header_format=$(head -n 1 /data/in/SAMPLE2.fasta | grep -E 'length_[0-9]+|cov_[0-9.]+' || true)
            awk 'BEGIN{FS=" "} /^>/{print $1; next} {print}' /data/in/SAMPLE2.fasta > /data/out/02.assembly/SAMPLE2/contigs_filt.fasta
        fi

        (command exited with non-zero exit code)
Removing output files of failed job filter_contigs since they might be corrupted:
/data/out/02.assembly/SAMPLE2/contigs_filt.fasta
[Fri Nov 27 17:42:09 2026]
Finished jobid: 3 (Rule: filter_contigs)
1 of 4 steps (25%) done
Select jobs to execute...
Execute 1 jobs...
[Fri Nov 27 17:42:09 2026]
localrule map_contigs:
    input: /data/out/02.assembly/SAMPLE1/contigs_filt.fasta
    output: /data/out/02.assembly/SAMPLE1/contaminants/SAMPLE1_map.bam, /data/out/02.assembly/SAMPLE1/contaminants/SAMPLE1_map.bam.bai
    log: /data/out/logs/map_contigs_SAMPLE1.log
    jobid: 2
    benchmark: /data/out/logs/benchmarks/map_contigs_SAMPLE1.tsv
    reason: Missing output files: /data/out/02.assembly/SAMPLE1/contaminants/SAMPLE1_map.bam; Input files updated by another job: /data/out/02.assembly/SAMPLE1/contigs_filt.fasta
    wildcards: sample=SAMPLE1
    threads: 4
    resources: tmpdir=/tmp
Activating conda environment: /data/conda/268454b373112492a24dbd26aea1e5bf_
[Fri Nov 27 17:42:13 2026]
Finished jobid: 2 (Rule: map_contigs)
2 of 4 steps (50%) done
Exiting because a job execution failed. Look above for error messages
Complete log(s): /data/launch/.snakemake/log/2026-11-27T174201.062635.snakemake.log
Elapsed time: 0:00:12.266560
WorkflowError:
At least one job did not complete successfully.
"""

MISSING_AND_RETRY_LOG = """\
Select jobs to execute...
Execute 1 jobs...
[Fri Nov 27 17:40:27 2026]
localrule make:
    output: out/B.txt
    log: logs/make_B.log
    jobid: 2
    benchmark: logs/benchmarks/make_B.tsv
    reason: Missing output files: out/B.txt
    wildcards: s=B
    resources: tmpdir=/tmp
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 10:
Command 'set -euo pipefail;
        echo "making B" > logs/make_B.log
        if [ "B" = "B" ]; then echo "failing on purpose" >> logs/make_B.log; exit 1; fi
        echo ok > out/B.txt' returned non-zero exit status 1.
[Fri Nov 27 17:40:28 2026]
Error in rule make:
    message: None
    jobid: 2
    output: out/B.txt
    log: logs/make_B.log (check log file(s) for error details)
    shell:

        echo "making B" > logs/make_B.log
        if [ "B" = "B" ]; then echo "failing on purpose" >> logs/make_B.log; exit 1; fi
        echo ok > out/B.txt

        (command exited with non-zero exit code)
Select jobs to execute...
Execute 1 jobs...
[Fri Nov 27 17:40:28 2026]
localrule make:
    output: out/A.txt
    log: logs/make_A.log
    jobid: 1
    benchmark: logs/benchmarks/make_A.tsv
    reason: Missing output files: out/A.txt
    wildcards: s=A
    resources: tmpdir=/tmp
[Fri Nov 27 17:40:28 2026]
Finished jobid: 1 (Rule: make)
1 of 5 steps (20%) done
Select jobs to execute...
Execute 1 jobs...
[Fri Nov 27 17:40:28 2026]
localrule missing:
    output: out/missing.txt
    log: logs/missing.log
    jobid: 3
    reason: Missing output files: out/missing.txt
    resources: tmpdir=/tmp
Waiting at most 1 seconds for missing files:
out/missing.txt (missing locally)
MissingOutputException in rule missing in file "/data/test/Snakefile", line 16:
Job 3  completed successfully, but some output files are missing. Missing files after 1 seconds. This might be due to filesystem latency. If that is the case, consider to increase the wait time with --latency-wait:
out/missing.txt (missing locally, parent dir contents: A.txt)
Select jobs to execute...
Execute 1 jobs...
[Fri Nov 27 17:40:29 2026]
localrule retry_ok:
    output: out/retry_ok.txt
    log: logs/retry_ok.log
    jobid: 4
    reason: Missing output files: out/retry_ok.txt
    resources: tmpdir=/tmp
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 26:
Command 'set -euo pipefail;
        if [ ! -e first_attempt_done ]; then touch first_attempt_done; echo fail1 > logs/retry_ok.log; exit 1; fi
        echo ok > out/retry_ok.txt' returned non-zero exit status 1.
[Fri Nov 27 17:40:29 2026]
Error in rule retry_ok:
    message: None
    jobid: 4
    output: out/retry_ok.txt
    log: logs/retry_ok.log (check log file(s) for error details)
    shell:

        if [ ! -e first_attempt_done ]; then touch first_attempt_done; echo fail1 > logs/retry_ok.log; exit 1; fi
        echo ok > out/retry_ok.txt

        (command exited with non-zero exit code)
Trying to restart job 4.
Select jobs to execute...
Execute 1 jobs...
[Fri Nov 27 17:40:29 2026]
localrule retry_ok:
    output: out/retry_ok.txt
    log: logs/retry_ok.log
    jobid: 4
    reason: Missing output files: out/retry_ok.txt
    resources: tmpdir=/tmp
[Fri Nov 27 17:40:29 2026]
Finished jobid: 4 (Rule: retry_ok)
2 of 5 steps (40%) done
Exiting because a job execution failed. Look above for error messages
"""

# The lines Snakemake writes when the second attempt of job 4 fails too: a new error block.
# Appended to the end of MISSING_AND_RETRY_LOG in place of its successful second attempt.
SECOND_ATTEMPT_FAILS = """\
[Fri Nov 27 17:40:30 2026]
Error in rule retry_ok:
    message: None
    jobid: 4
    output: out/retry_ok.txt
    log: logs/retry_ok.log (check log file(s) for error details)
    shell:
        echo ok > out/retry_ok.txt
        (command exited with non-zero exit code)
Exiting because a job execution failed. Look above for error messages
"""

# A job of a group job (several jobs sent to a cluster as one) that failed. Group jobs run only
# on a cluster, so this excerpt follows the format of Snakemake 9.27.1's own log formatter for
# a made-up job, not a run. The blocks of the job are indented by four spaces, and the summary
# of the failed group lists the job as "rule completeness_and_contamination:" eight spaces
# deep, without its wildcards: that line must not be taken for the start of the job.
GROUP_FAILURE_LOG = """\
[Fri Nov 27 13:20:00 2026] Group job 5c1f (jobs in lexicogr. order):
    [Fri Nov 27 13:27:54 2026]
    rule completeness_and_contamination:
        input: /data/out/02.assembly/SAMPLE1/contigs_final.fasta
        output: /data/out/02.assembly/SAMPLE1/eval/checkm
        log: /data/out/logs/completeness_and_contamination_SAMPLE1.log
        jobid: 7
        reason: Missing output files: /data/out/02.assembly/SAMPLE1/eval/checkm
        wildcards: sample=SAMPLE1
        threads: 8
        resources: tmpdir=/tmp
[Fri Nov 27 13:27:54 2026]
    message: SLURM-job '123' failed.
    log: /data/launch/.snakemake/slurm_logs/group_qc/123.log (check log file(s) for error details)
    jobs:
        rule completeness_and_contamination:
            jobid: 7
            output: /data/out/02.assembly/SAMPLE1/eval/checkm
            log: /data/out/logs/completeness_and_contamination_SAMPLE1.log (check log file(s) for error details)
    [Fri Nov 27 13:27:54 2026]
    Error in rule completeness_and_contamination:
        message: None
        jobid: 7
        input: /data/out/02.assembly/SAMPLE1/contigs_final.fasta
        output: /data/out/02.assembly/SAMPLE1/eval/checkm
        log: /data/out/logs/completeness_and_contamination_SAMPLE1.log (check log file(s) for error details)
        conda-env: /data/conda/abc_
        shell:
            checkm lineage_wf -t 8 bins checkm
            (command exited with non-zero exit code)
"""

# A job that failed on a cluster. No cluster executor (the plugin that sends jobs to a batch
# system) is installed where these tests were written, so this excerpt follows the format of
# Snakemake 9.27.1's own log formatter for a made-up job. The block written when the job
# started lists the rule's log only; the error block lists the rule's log, then the
# executor's own log of the job, which is how Snakemake builds that item
# (Job.get_log_error_info() in its jobs.py adds the executor's logs after the rule's). The
# message line stands for the one an executor writes; its wording does not matter here.
# The input and output folders are placeholders (/path/to/...); RULE_LOG and CLUSTER_LOG
# are replaced by real paths in the tests.
CLUSTER_FAILURE_LOG = """\
Select jobs to execute...
Execute 1 jobs...
[Fri Nov 27 17:42:09 2026]
rule filter_contigs:
    input: /path/to/in/SAMPLE2.fasta
    output: /path/to/out/02.assembly/SAMPLE2/contigs_filt.fasta
    log: RULE_LOG
    jobid: 1
    reason: Missing output files: /path/to/out/02.assembly/SAMPLE2/contigs_filt.fasta
    wildcards: sample=SAMPLE2
    resources: tmpdir=/tmp
[Fri Nov 27 17:43:30 2026]
Error in rule filter_contigs:
    message: the cluster job failed.
    jobid: 1
    input: /path/to/in/SAMPLE2.fasta
    output: /path/to/out/02.assembly/SAMPLE2/contigs_filt.fasta
    log: RULE_LOG, CLUSTER_LOG (check log file(s) for error details)
    shell:
        head -n 1 /path/to/in/SAMPLE2.fasta > /path/to/out/02.assembly/SAMPLE2/contigs_filt.fasta
        (command exited with non-zero exit code)
Exiting because a job execution failed. Look above for error messages
"""

# A Snakemake log of a failed run started with --quiet: no job blocks at all.
QUIET_LOG = """\
Building DAG of jobs...
Exiting because a job execution failed. Look above for error messages
Complete log(s): /data/launch/.snakemake/log/2026-11-27T174027.923660.snakemake.log
"""

# From a one-rule test workflow run with --show-failed-logs: the failed job's log, copied
# into Snakemake's own log between two rows of "=", holds lines that look like a Snakemake
# error block (as a tool that runs Snakemake inside, such as VirSorter2, would write), with
# the same job id as the real failed job.
COPIED_LOG_FAILURE_LOG = """\
Select jobs to execute...
Execute 1 jobs...
[Fri Nov 27 18:23:39 2026]
localrule make:
    output: out/B.txt
    log: logs/make_B.log
    jobid: 1
    reason: Missing output files: out/B.txt
    wildcards: s=B
    resources: tmpdir=/tmp
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 7:
Command 'set -euo pipefail;
        echo "a tool that runs Snakemake inside, and failed:" > logs/make_B.log
        exit 1' returned non-zero exit status 1.
[Fri Nov 27 18:23:39 2026]
Error in rule make:
    message: None
    jobid: 1
    output: out/B.txt
    log: logs/make_B.log (check log file(s) for error details)
    shell:

        echo "a tool that runs Snakemake inside, and failed:" > logs/make_B.log
        exit 1

        (command exited with non-zero exit code)
Logfile logs/make_B.log:
=========================================================
a tool that runs Snakemake inside, and failed:
Error in rule decoy:
    jobid: 1
    log: /decoy.log (check log file(s) for error details)
=========================================================
Shutting down, this might take some time.
Exiting because a job execution failed. Look above for error messages
"""

# From a two-job test workflow (rule slow, wildcard s, a 40-second sleep each) stopped six
# seconds in by a SIGINT sent to the whole process group, which is what Ctrl-C in a terminal
# does: Snakemake writes its stop line, and the two jobs, killed by the same signal, get
# error blocks.
STOPPED_BY_CTRL_C_LOG = """\
Select jobs to execute...
Execute 2 jobs...
[Fri Nov 27 18:21:25 2026]
localrule slow:
    output: out/S1.txt
    log: logs/slow_S1.log
    jobid: 1
    reason: Missing output files: out/S1.txt
    wildcards: s=S1
    resources: tmpdir=/tmp
[Fri Nov 27 18:21:25 2026]
localrule slow:
    output: out/S2.txt
    log: logs/slow_S2.log
    jobid: 2
    reason: Missing output files: out/S2.txt
    wildcards: s=S2
    resources: tmpdir=/tmp
Terminating processes on user request, this might take some time.
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 6:
Command 'set -euo pipefail;  echo start > logs/slow_S1.log; sleep 40; echo ok > out/S1.txt' died with <Signals.SIGINT: 2>.
[Fri Nov 27 18:21:30 2026]
Error in rule slow:
    message: None
    jobid: 1
    output: out/S1.txt
    log: logs/slow_S1.log (check log file(s) for error details)
    shell:
        echo start > logs/slow_S1.log; sleep 40; echo ok > out/S1.txt
        (command exited with non-zero exit code)
RuleException:
CalledProcessError in file "/data/test/Snakefile", line 6:
Command 'set -euo pipefail;  echo start > logs/slow_S2.log; sleep 40; echo ok > out/S2.txt' died with <Signals.SIGINT: 2>.
[Fri Nov 27 18:21:30 2026]
Error in rule slow:
    message: None
    jobid: 2
    output: out/S2.txt
    log: logs/slow_S2.log (check log file(s) for error details)
    shell:
        echo start > logs/slow_S2.log; sleep 40; echo ok > out/S2.txt
        (command exited with non-zero exit code)
Complete log(s): /data/test/.snakemake/log/2026-11-27T182125.068670.snakemake.log
"""

# The same workflow stopped by a SIGTERM sent to Snakemake alone: Snakemake lets the running
# jobs finish, then ends without starting the rest. No job failed.
STOPPED_AFTER_RUNNING_JOBS_LOG = """\
Select jobs to execute...
Execute 2 jobs...
[Fri Nov 27 18:22:18 2026]
localrule slow:
    output: out/S1.txt
    log: logs/slow_S1.log
    jobid: 1
    reason: Missing output files: out/S1.txt
    wildcards: s=S1
    resources: tmpdir=/tmp
[Fri Nov 27 18:22:18 2026]
localrule slow:
    output: out/S2.txt
    log: logs/slow_S2.log
    jobid: 2
    reason: Missing output files: out/S2.txt
    wildcards: s=S2
    resources: tmpdir=/tmp
Will exit after finishing currently running jobs (scheduler).
[Fri Nov 27 18:22:58 2026]
Finished jobid: 1 (Rule: slow)
1 of 3 steps (33%) done
Will exit after finishing currently running jobs (scheduler).
[Fri Nov 27 18:22:58 2026]
Finished jobid: 2 (Rule: slow)
2 of 3 steps (67%) done
Will exit after finishing currently running jobs (scheduler).
Shutting down, this might take some time.
Complete log(s): /data/test/.snakemake/log/2026-11-27T182218.392960.snakemake.log
"""


def lines_of(text):
    # The text cut into lines that keep their line ends, as read_log_lines() returns them.
    return text.splitlines(keepends=True)


def read_table(table_path):
    # The outcome table as a list of rows, each a list of its tab-separated cells.
    with open(table_path, encoding="utf-8") as table:
        return [line.rstrip("\n").split("\t") for line in table]


# ── find_failed_jobs: which jobs failed, read from Snakemake's log ──

def test_a_failed_job_is_found_with_its_wildcards_and_log():
    failed = run_outcome.find_failed_jobs(lines_of(BACFLUX_FAILURE_LOG))
    assert failed == [{
        "rule": "filter_contigs",
        "wildcards": "sample=SAMPLE2",
        "logs": ["/data/out/logs/filter_contigs_SAMPLE2.log"],
        "rule_logs": ["/data/out/logs/filter_contigs_SAMPLE2.log"],
    }]


def test_a_finished_job_is_not_reported():
    # SAMPLE1's filter_contigs (job 3) and map_contigs (job 2) started and finished in the
    # same excerpt; only SAMPLE2's filter_contigs (job 1) failed.
    failed = run_outcome.find_failed_jobs(lines_of(BACFLUX_FAILURE_LOG))
    assert [run_outcome.describe_job(job) for job in failed] == ["filter_contigs (sample=SAMPLE2)"]


def test_missing_output_and_failed_command_are_found_in_order():
    # Job 2 (make, s=B) failed first; job 3 (rule missing) next, without an error block.
    # Job 1 finished, and job 4 worked on its second attempt.
    failed = run_outcome.find_failed_jobs(lines_of(MISSING_AND_RETRY_LOG))
    assert failed == [
        {"rule": "make", "wildcards": "s=B", "logs": ["logs/make_B.log"],
         "rule_logs": ["logs/make_B.log"]},
        {"rule": "missing", "wildcards": "", "logs": ["logs/missing.log"],
         "rule_logs": ["logs/missing.log"]},
    ]


def test_a_job_that_fails_its_second_attempt_too_is_reported_once():
    # The excerpt up to the restart of job 4, then a second failure of the same job.
    restart_at = MISSING_AND_RETRY_LOG.index("Trying to restart job 4.")
    restart_line_end = MISSING_AND_RETRY_LOG.index("\n", restart_at) + 1
    log_text = MISSING_AND_RETRY_LOG[:restart_line_end] + SECOND_ATTEMPT_FAILS
    failed = run_outcome.find_failed_jobs(lines_of(log_text))
    rules = [job["rule"] for job in failed]
    assert rules == ["make", "missing", "retry_ok"]
    assert failed[2]["logs"] == ["logs/retry_ok.log"]


def test_a_log_without_job_blocks_gives_no_failed_job():
    assert run_outcome.find_failed_jobs(lines_of(QUIET_LOG)) == []


def test_the_job_of_a_failed_group_job_keeps_its_wildcards():
    failed = run_outcome.find_failed_jobs(lines_of(GROUP_FAILURE_LOG))
    assert failed == [{
        "rule": "completeness_and_contamination",
        "wildcards": "sample=SAMPLE1",
        "logs": ["/data/out/logs/completeness_and_contamination_SAMPLE1.log"],
        "rule_logs": ["/data/out/logs/completeness_and_contamination_SAMPLE1.log"],
    }]


def test_a_job_log_copied_into_snakemakes_log_is_not_read():
    # The copied log's "Error in rule decoy:" block has the real job's id (1); read as
    # Snakemake's own, it would replace the real failed job with a rule that never ran.
    failed = run_outcome.find_failed_jobs(lines_of(COPIED_LOG_FAILURE_LOG))
    assert failed == [{"rule": "make", "wildcards": "s=B", "logs": ["logs/make_B.log"],
                       "rule_logs": ["logs/make_B.log"]}]


def test_only_the_copied_log_is_left_out():
    kept = "".join(run_outcome.lines_outside_copied_logs(lines_of(COPIED_LOG_FAILURE_LOG)))
    assert "decoy" not in kept
    assert "Error in rule make:" in kept
    assert "Logfile logs/make_B.log:" in kept   # the line that names the copy stays
    assert kept.endswith("Exiting because a job execution failed. Look above for error messages\n")
    # A log without copies comes back whole.
    assert run_outcome.lines_outside_copied_logs(lines_of(BACFLUX_FAILURE_LOG)) == lines_of(BACFLUX_FAILURE_LOG)


# ── was_stopped: whether Snakemake was told to stop ──

def test_a_stop_is_recognised_from_either_of_snakemakes_lines():
    assert run_outcome.was_stopped(lines_of(STOPPED_BY_CTRL_C_LOG))
    assert run_outcome.was_stopped(lines_of(STOPPED_AFTER_RUNNING_JOBS_LOG))


def test_a_failure_is_not_taken_for_a_stop():
    assert not run_outcome.was_stopped(lines_of(BACFLUX_FAILURE_LOG))
    assert not run_outcome.was_stopped(lines_of(MISSING_AND_RETRY_LOG))
    assert not run_outcome.was_stopped(lines_of(QUIET_LOG))


def test_the_jobs_a_ctrl_c_cut_short_are_found():
    failed = run_outcome.find_failed_jobs(lines_of(STOPPED_BY_CTRL_C_LOG))
    assert [run_outcome.describe_job(job) for job in failed] == ["slow (s=S1)", "slow (s=S2)"]


# ── the small helpers ──

def test_log_paths_lose_snakemakes_suffix_and_are_split():
    text = "/data/a.log, /data/b.log (check log file(s) for error details)"
    assert run_outcome.split_log_paths(text) == ["/data/a.log", "/data/b.log"]
    assert run_outcome.split_log_paths("/data/a.log") == ["/data/a.log"]


def test_a_job_is_described_with_or_without_wildcards():
    with_sample = {"rule": "annotation", "wildcards": "sample=SAMPLE1", "logs": []}
    once_per_run = {"rule": "cazyme_db_download", "wildcards": "", "logs": []}
    assert run_outcome.describe_job(with_sample) == "annotation (sample=SAMPLE1)"
    assert run_outcome.describe_job(once_per_run) == "cazyme_db_download"


def test_snakemakes_own_log_is_picked_from_what_the_handler_gets():
    own_log = "/data/launch/.snakemake/log/2026-11-27T174201.062635.snakemake.log"
    assert run_outcome.snakemake_own_log([own_log]) == own_log
    assert run_outcome.snakemake_own_log(["/data/plugin_log.txt", own_log]) == own_log
    assert run_outcome.snakemake_own_log(own_log) == own_log
    assert run_outcome.snakemake_own_log([]) == ""
    assert run_outcome.snakemake_own_log(None) == ""


# ── append_outcome_row: the table ──

def test_the_table_gets_its_header_once_and_one_row_per_run(tmp_path):
    table_path = str(tmp_path / "out" / "logs" / "run_outcome.tsv")   # logs/ does not exist yet
    failed = [
        {"rule": "annotation", "wildcards": "sample=SAMPLE1", "logs": ["/data/a.log"]},
        {"rule": "cazyme_db_download", "wildcards": "", "logs": ["/data/b.log", "/data/c.log"]},
    ]
    run_outcome.append_outcome_row(table_path, "2026-11-27T14:05:09", "failure", failed, "/data/s.snakemake.log")
    run_outcome.append_outcome_row(table_path, "2026-11-27T15:00:00", "success", [], "")
    rows = read_table(table_path)
    assert rows == [
        ["finished", "outcome", "failed_jobs", "job_logs", "snakemake_log"],
        ["2026-11-27T14:05:09", "failure", "annotation (sample=SAMPLE1);cazyme_db_download",
         "/data/a.log;/data/b.log;/data/c.log", "/data/s.snakemake.log"],
        ["2026-11-27T15:00:00", "success", "-", "-", "-"],
    ]


def test_a_tab_or_line_break_in_a_cell_cannot_break_the_row(tmp_path):
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    odd_job = {"rule": "annotation", "wildcards": "sample=S1", "logs": ["/data/a\tb.log", "/data/c\nd.log"]}
    run_outcome.append_outcome_row(table_path, "2026-11-27T14:05:09", "failure", [odd_job], "")
    rows = read_table(table_path)
    assert len(rows) == 2
    assert rows[1][3] == "/data/a b.log;/data/c d.log"


# ── report_run_end: what the handlers call ──

def test_a_success_adds_a_row_and_prints_run_succeeded(tmp_path, capsys):
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    own_log = str(tmp_path / "2026-11-27T174227.110311.snakemake.log")
    run_outcome.report_run_end("success", [own_log], table_path)
    rows = read_table(table_path)
    assert len(rows) == 2
    finished, outcome, failed_jobs, job_logs, snakemake_log = rows[1]
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}", finished)
    assert (outcome, failed_jobs, job_logs, snakemake_log) == ("success", "-", "-", own_log)
    printed = capsys.readouterr().err
    assert printed.startswith("[BacFlux] RUN SUCCEEDED: every requested file is complete")
    assert table_path in printed


def test_a_failure_reads_the_failed_jobs_from_snakemakes_log(tmp_path, capsys):
    own_log = tmp_path / "2026-11-27T174201.062635.snakemake.log"
    own_log.write_text(BACFLUX_FAILURE_LOG, encoding="utf-8")
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)
    row = read_table(table_path)[1]
    assert row[1:] == [
        "failure",
        "filter_contigs (sample=SAMPLE2)",
        "/data/out/logs/filter_contigs_SAMPLE2.log",
        str(own_log),
    ]
    printed = capsys.readouterr().err
    assert printed.startswith("[BacFlux] ERROR run: 1 job(s) failed, so the run is incomplete: "
                              "filter_contigs (sample=SAMPLE2).")
    assert "Their logs: /data/out/logs/filter_contigs_SAMPLE2.log." in printed
    assert "start the same command again" in printed


def test_a_failure_without_a_failed_job_says_so(tmp_path, capsys):
    own_log = tmp_path / "2026-11-27T174027.923660.snakemake.log"
    own_log.write_text(QUIET_LOG, encoding="utf-8")
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)
    assert read_table(table_path)[1][1:4] == ["failure", "-", "-"]
    printed = capsys.readouterr().err
    assert printed.startswith("[BacFlux] ERROR run: the run ended before every requested file was made")
    assert str(own_log) in printed


def test_a_run_stopped_with_ctrl_c_names_the_jobs_it_cut_short(tmp_path, capsys):
    own_log = tmp_path / "2026-11-27T182125.068670.snakemake.log"
    own_log.write_text(STOPPED_BY_CTRL_C_LOG, encoding="utf-8")
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)
    # Snakemake calls the failure handler, but the table records the run as stopped,
    # with the jobs the stop cut short.
    row = read_table(table_path)[1]
    assert row[1:4] == ["stopped", "slow (s=S1);slow (s=S2)", "logs/slow_S1.log;logs/slow_S2.log"]
    printed = capsys.readouterr().err
    assert printed.startswith("[BacFlux] ERROR run: the run was stopped (Ctrl-C, or a kill signal "
                              "such as a batch system's time limit), and 2 job(s) did not finish: "
                              "slow (s=S1), slow (s=S2).")
    assert "Their logs: logs/slow_S1.log, logs/slow_S2.log." in printed
    assert "Fix the cause" not in printed
    assert "Start the same command again" in printed


def test_a_run_stopped_after_its_running_jobs_finished_says_so(tmp_path, capsys):
    own_log = tmp_path / "2026-11-27T182218.392960.snakemake.log"
    own_log.write_text(STOPPED_AFTER_RUNNING_JOBS_LOG, encoding="utf-8")
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)
    assert read_table(table_path)[1][1:4] == ["stopped", "-", "-"]
    printed = capsys.readouterr().err
    assert printed.startswith("[BacFlux] ERROR run: the run was stopped (Ctrl-C, or a kill signal "
                              "such as a batch system's time limit) before every requested file "
                              "was made. Start the same command again")


def test_a_table_that_cannot_be_written_keeps_the_line_and_adds_a_note(tmp_path, capsys):
    # A plain file stands where the logs folder should be, so the folder cannot be made.
    blocker = tmp_path / "logs"
    blocker.write_text("not a folder", encoding="utf-8")
    table_path = str(blocker / "run_outcome.tsv")
    own_log = tmp_path / "2026-11-27T174201.062635.snakemake.log"
    own_log.write_text(BACFLUX_FAILURE_LOG, encoding="utf-8")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)   # must not raise
    printed_lines = capsys.readouterr().err.splitlines()
    assert len(printed_lines) == 2
    # The failed jobs are still named, but the line no longer claims the table was written.
    assert printed_lines[0].startswith("[BacFlux] ERROR run: 1 job(s) failed")
    assert "filter_contigs (sample=SAMPLE2)" in printed_lines[0]
    assert "outcome written to" not in printed_lines[0]
    assert printed_lines[1].startswith(f"[BacFlux] NOTE: BacFlux could not add this outcome to {table_path}")


def test_an_unexpected_error_gives_a_note_and_no_error(capsys):
    # A value no handler gets (a number instead of a list of paths) makes the work fail
    # somewhere inside; report_run_end() must still return quietly, with a NOTE.
    run_outcome.report_run_end("success", 12345, "/nonexistent/logs/run_outcome.tsv")
    printed = capsys.readouterr().err
    assert printed.startswith("[BacFlux] NOTE: the run succeeded, but BacFlux could not report its outcome")


# ── the [BacFlux] lines of a failed job's log, repeated under the outcome line ──

def _failure_log_pointing_at(tmp_path, job_log_text):
    # BACFLUX_FAILURE_LOG with the failed job's log moved into tmp_path and filled with
    # job_log_text. The path is replaced everywhere, in the start block and in the error
    # block. Returns (Snakemake's own log, the job's log), both as paths in tmp_path.
    job_log = tmp_path / "filter_contigs_SAMPLE2.log"
    job_log.write_text(job_log_text, encoding="utf-8")
    own_log = tmp_path / "2026-11-27T174201.062635.snakemake.log"
    own_log.write_text(
        BACFLUX_FAILURE_LOG.replace("/data/out/logs/filter_contigs_SAMPLE2.log", str(job_log)),
        encoding="utf-8",
    )
    return own_log, job_log


def _cluster_failure_log(tmp_path):
    # CLUSTER_FAILURE_LOG with its two job logs made in tmp_path: the rule's own log, which
    # holds the job's reason, and the executor's log of the job, which holds what the
    # Snakemake process on the node printed when it read the workflow again: start-up
    # [BacFlux] lines, one of them about another sample. Returns (Snakemake's own log, the
    # rule's log, the executor's log).
    rule_log = tmp_path / "filter_contigs_SAMPLE2.log"
    rule_log.write_text(
        "[BacFlux] filter_contigs SAMPLE2: cannot read an input file: Permission denied\n",
        encoding="utf-8",
    )
    cluster_log = tmp_path / "slurm_logs" / "rule_filter_contigs" / "SAMPLE2" / "123.log"
    cluster_log.parent.mkdir(parents=True)
    cluster_log.write_text(
        "[BacFlux] NOTE a start-up note of the workflow, read again on the node\n"
        "[BacFlux] WARNING sample SAMPLE1: a start-up warning about another sample\n"
        "Building DAG of jobs...\n",
        encoding="utf-8",
    )
    own_log = tmp_path / "2026-11-27T174209.000000.snakemake.log"
    own_log.write_text(
        CLUSTER_FAILURE_LOG.replace("RULE_LOG", str(rule_log)).replace("CLUSTER_LOG", str(cluster_log)),
        encoding="utf-8",
    )
    return own_log, rule_log, cluster_log


def test_a_failed_jobs_bacflux_lines_follow_the_outcome_line(tmp_path, capsys):
    own_log, job_log = _failure_log_pointing_at(
        tmp_path,
        "tool output that is not a BacFlux message\n"
        "[BacFlux] filter_contigs SAMPLE2: cannot read an input file: Permission denied\n",
    )
    run_outcome.report_run_end("failure", [str(own_log)], str(tmp_path / "logs" / "run_outcome.tsv"))
    printed = capsys.readouterr().err.splitlines()
    assert printed[0].startswith("[BacFlux] ERROR run: 1 job(s) failed")
    assert printed[1:] == [
        "  filter_contigs (sample=SAMPLE2): [BacFlux] filter_contigs SAMPLE2: "
        "cannot read an input file: Permission denied"
    ]


def test_only_the_last_bacflux_lines_of_a_long_log_are_repeated(tmp_path, capsys):
    many = "".join(f"[BacFlux] NOTE line {number}\n" for number in range(1, 9))
    own_log, job_log = _failure_log_pointing_at(tmp_path, many)
    run_outcome.report_run_end("failure", [str(own_log)], str(tmp_path / "logs" / "run_outcome.tsv"))
    printed = capsys.readouterr().err.splitlines()
    # The outcome line, then the last five of the eight: lines 4 to 8, in their order.
    assert len(printed) == 1 + run_outcome.JOB_LOG_LINES_SHOWN
    assert printed[1].endswith("[BacFlux] NOTE line 4")
    assert printed[-1].endswith("[BacFlux] NOTE line 8")


def test_a_missing_job_log_adds_no_line_and_no_error(tmp_path, capsys):
    # BACFLUX_FAILURE_LOG names /data/out/logs/..., which does not exist here.
    own_log = tmp_path / "2026-11-27T174201.062635.snakemake.log"
    own_log.write_text(BACFLUX_FAILURE_LOG, encoding="utf-8")
    run_outcome.report_run_end("failure", [str(own_log)], str(tmp_path / "logs" / "run_outcome.tsv"))
    printed = capsys.readouterr().err.splitlines()
    assert len(printed) == 1
    assert printed[0].startswith("[BacFlux] ERROR run: 1 job(s) failed")


def test_the_table_keeps_its_five_columns_after_a_failure_with_bacflux_lines(tmp_path, capsys):
    own_log, job_log = _failure_log_pointing_at(tmp_path, "[BacFlux] a reason\n")
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)
    rows = read_table(table_path)
    assert rows[0] == run_outcome.TABLE_COLUMNS
    assert len(rows[1]) == 5


def _failed_jobs_with_one_line_each(tmp_path, how_many):
    # A whole batch failing for the same reason (--keep-going): how_many filter_contigs
    # jobs, SAMPLE1, SAMPLE2, ..., each with a log in tmp_path that holds one [BacFlux]
    # line. Returns the jobs as find_failed_jobs() would give them, for failed_job_details().
    failed_jobs = []
    for number in range(1, how_many + 1):
        job_log = tmp_path / f"filter_contigs_SAMPLE{number}.log"
        job_log.write_text(f"[BacFlux] filter_contigs SAMPLE{number}: a reason\n", encoding="utf-8")
        failed_jobs.append({"rule": "filter_contigs", "wildcards": f"sample=SAMPLE{number}",
                            "logs": [str(job_log)], "rule_logs": [str(job_log)]})
    return failed_jobs


def test_the_lines_under_the_outcome_line_stop_at_the_limit(tmp_path):
    # 30 jobs, one line each: the first twenty lines, then one closing line for the ten
    # left out.
    details = run_outcome.failed_job_details(_failed_jobs_with_one_line_each(tmp_path, 30))
    assert len(details) == run_outcome.DETAIL_LINES_SHOWN + 1
    assert details[0] == "  filter_contigs (sample=SAMPLE1): [BacFlux] filter_contigs SAMPLE1: a reason"
    assert details[-1] == "  ... and 10 more such line(s) not shown; the logs named above hold them all."


def test_one_line_over_the_limit_gives_a_closing_line_for_one(tmp_path):
    # One job more than DETAIL_LINES_SHOWN (twenty), one line each: the last job's line
    # is left out, and the closing line counts that one line.
    limit = run_outcome.DETAIL_LINES_SHOWN
    details = run_outcome.failed_job_details(_failed_jobs_with_one_line_each(tmp_path, limit + 1))
    assert len(details) == limit + 1
    assert details[limit - 1] == (
        f"  filter_contigs (sample=SAMPLE{limit}): [BacFlux] filter_contigs SAMPLE{limit}: a reason"
    )
    assert details[limit] == "  ... and 1 more such line(s) not shown; the logs named above hold them all."


def test_exactly_the_limit_gives_every_line_and_no_closing_line(tmp_path):
    # Exactly DETAIL_LINES_SHOWN jobs, one line each: every line is shown, and nothing is
    # left out, so no closing line follows.
    limit = run_outcome.DETAIL_LINES_SHOWN
    details = run_outcome.failed_job_details(_failed_jobs_with_one_line_each(tmp_path, limit))
    assert len(details) == limit
    assert details[-1] == (
        f"  filter_contigs (sample=SAMPLE{limit}): [BacFlux] filter_contigs SAMPLE{limit}: a reason"
    )


def test_the_rule_logs_are_the_ones_the_start_block_names(tmp_path):
    # The error block names the rule's log and the executor's; the start block only the
    # rule's. "logs" keeps both, for the line and the table; "rule_logs" only the rule's.
    own_log, rule_log, cluster_log = _cluster_failure_log(tmp_path)
    failed = run_outcome.find_failed_jobs(run_outcome.read_log_lines(str(own_log)))
    assert failed == [{
        "rule": "filter_contigs",
        "wildcards": "sample=SAMPLE2",
        "logs": [str(rule_log), str(cluster_log)],
        "rule_logs": [str(rule_log)],
    }]


def test_an_executors_log_of_the_job_is_never_read_for_the_lines(tmp_path, capsys):
    # The executor's log holds [BacFlux] lines too, but they come from the workflow read
    # again on the node, not from the job: none of them may appear under the outcome line.
    # The line and the table still name both logs, as they did before.
    own_log, rule_log, cluster_log = _cluster_failure_log(tmp_path)
    table_path = str(tmp_path / "logs" / "run_outcome.tsv")
    run_outcome.report_run_end("failure", [str(own_log)], table_path)
    printed = capsys.readouterr().err.splitlines()
    assert printed[0].startswith("[BacFlux] ERROR run: 1 job(s) failed")
    assert f"Their logs: {rule_log}, {cluster_log}." in printed[0]
    assert printed[1:] == [
        "  filter_contigs (sample=SAMPLE2): [BacFlux] filter_contigs SAMPLE2: "
        "cannot read an input file: Permission denied"
    ]
    assert read_table(table_path)[1][3] == f"{rule_log};{cluster_log}"


def test_the_jobs_a_stop_cut_short_get_their_lines_too(tmp_path, capsys):
    # A job that failed before a stop wrote why in its log; the stopped line names it as a
    # job that did not finish, and its [BacFlux] line follows, as after a failure.
    slow_s1 = tmp_path / "slow_S1.log"
    slow_s1.write_text("start\n[BacFlux] slow S1: a reason written before the stop\n", encoding="utf-8")
    own_log = tmp_path / "2026-11-27T182125.068670.snakemake.log"
    own_log.write_text(STOPPED_BY_CTRL_C_LOG.replace("logs/slow_S1.log", str(slow_s1)), encoding="utf-8")
    run_outcome.report_run_end("failure", [str(own_log)], str(tmp_path / "logs" / "run_outcome.tsv"))
    printed = capsys.readouterr().err.splitlines()
    assert printed[0].startswith("[BacFlux] ERROR run: the run was stopped")
    # slow_S2.log does not exist here, so only S1's line follows.
    assert printed[1:] == ["  slow (s=S1): [BacFlux] slow S1: a reason written before the stop"]


def test_with_a_table_that_cannot_be_written_the_note_comes_before_the_lines(tmp_path, capsys):
    # The NOTE speaks of "the line above", so it stays right under the outcome line, and the
    # job's lines come after it.
    own_log, job_log = _failure_log_pointing_at(tmp_path, "[BacFlux] a reason\n")
    blocker = tmp_path / "logs"
    blocker.write_text("not a folder", encoding="utf-8")
    run_outcome.report_run_end("failure", [str(own_log)], str(blocker / "run_outcome.tsv"))
    printed = capsys.readouterr().err.splitlines()
    assert len(printed) == 3
    assert printed[0].startswith("[BacFlux] ERROR run: 1 job(s) failed")
    assert printed[1].startswith("[BacFlux] NOTE: BacFlux could not add this outcome to")
    assert printed[2] == "  filter_contigs (sample=SAMPLE2): [BacFlux] a reason"
