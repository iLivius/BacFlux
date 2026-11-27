"""Every tool step records its time and memory, in a file named after its rule.

What this test protects
-----------------------
Snakemake's `benchmark:` directive makes Snakemake measure a job while it runs (time,
peak memory, CPU time) and write the figures to a small table once the job has worked.
BacFlux gives one to every rule that runs a tool once per sample with several threads
(the rules with a `threads:` line whose log is per sample), and to filter_long_reads,
whose Filtlong runs on one thread but can hold several GB of read scores in memory
(BENCHMARKS in workflow/rules/shared/00_common.smk explains the choice). The files go to
<output_dir>/logs/benchmarks/<rule>_<sample>.tsv, and docs/reference/output.md lists
the rules.

So this test reads every rule of every .smk file under workflow/rules/ as plain text,
with the rule reader of test_python_environments.py (the same folder), and requires:
  * every rule of that kind has a `benchmark:` directive, and no other rule has one, so
    the list in the manual stays complete and true;
  * the directive's path is exactly BENCHMARKS + "/<rule>_{sample}.tsv": named after the
    rule (not after its log, whose name is sometimes shortened), so that a rule's file is
    easy to find, and with the same {sample} wildcard as the rule's outputs, which
    Snakemake requires;
  * docs/reference/output.md names every one of those rules in its benchmark section.
A rule that breaks this is reported with its name, its file and the reason.

Needs no Snakemake run. Run with:  python -m pytest miscellaneous -q
"""

import os
import re

from test_python_environments import REPO_ROOT, RULES_DIR, read_rules


# The one single-thread rule that also gets a benchmark file (see the docstring above).
SINGLE_THREAD_RULES_WITH_BENCHMARK = {"filter_long_reads"}

# The directive lines, as they are written in a rule.
THREADS_LINE = re.compile(r"^\s*threads:")
LOG_LINE = re.compile(r"^\s*log:\s*$")
BENCHMARK_LINE = re.compile(r"^\s*benchmark:\s*(.*)$")

# The manual page that lists the rules, and the heading of its benchmark section.
OUTPUT_PAGE = os.path.join(REPO_ROOT, "docs", "reference", "output.md")
BENCHMARK_SECTION_HEADING = "### `logs/benchmarks/`"


def all_rule_files():
    """Every .smk file under workflow/rules/, sorted."""
    paths = []
    for folder, _subfolders, files in os.walk(RULES_DIR):
        for name in files:
            if name.endswith(".smk"):
                paths.append(os.path.join(folder, name))
    return sorted(paths)


def directive_value(rule_lines, pattern):
    """The text of a directive: what follows it on its own line, or else the next line
    that is not blank or a comment. "" when the rule has no such directive."""
    for position, line in enumerate(rule_lines):
        match = pattern.match(line)
        if match is None:
            continue
        written_on_the_line = ""
        if match.groups():
            written_on_the_line = match.group(1).strip()
        if written_on_the_line:
            return written_on_the_line
        for following in rule_lines[position + 1:]:
            stripped = following.strip()
            if stripped and not stripped.startswith("#"):
                return stripped
    return ""


def has_line(rule_lines, pattern):
    """True when one of the rule's lines matches the pattern."""
    for line in rule_lines:
        if pattern.match(line):
            return True
    return False


def needs_benchmark(rule_name, rule_lines):
    """True for the rules that must record a benchmark file (see the docstring)."""
    if rule_name in SINGLE_THREAD_RULES_WITH_BENCHMARK:
        return True
    runs_per_sample = "{sample}" in directive_value(rule_lines, LOG_LINE)
    return has_line(rule_lines, THREADS_LINE) and runs_per_sample


def benchmark_problems():
    """Every rule that breaks the requirements of the docstring, as "file: rule: reason"."""
    problems = []
    for smk_path in all_rule_files():
        relative = os.path.relpath(smk_path, REPO_ROOT)
        for rule_name, rule_lines in read_rules(smk_path):
            wanted = needs_benchmark(rule_name, rule_lines)
            written = directive_value(rule_lines, BENCHMARK_LINE)
            expected = f'BENCHMARKS + "/{rule_name}_{{sample}}.tsv"'
            if wanted and not written:
                problems.append(f"{relative}: {rule_name}: no benchmark: directive")
            elif written and not wanted:
                problems.append(f"{relative}: {rule_name}: has a benchmark: directive, but it is "
                                f"not a multi-threaded per-sample rule (update this test, "
                                f"BENCHMARKS in 00_common.smk and docs/reference/output.md "
                                f"if it should have one)")
            elif written and written != expected:
                problems.append(f"{relative}: {rule_name}: benchmark is {written}, "
                                f"expected {expected}")
    return problems


def benchmarked_rule_names():
    """The names of the rules that have a benchmark: directive, sorted."""
    names = set()
    for smk_path in all_rule_files():
        for rule_name, rule_lines in read_rules(smk_path):
            if directive_value(rule_lines, BENCHMARK_LINE):
                names.add(rule_name)
    return sorted(names)


def benchmark_section_of_output_page():
    """The text of the benchmark section of docs/reference/output.md, up to the next
    heading of the same or a higher level."""
    with open(OUTPUT_PAGE, encoding="utf-8") as handle:
        text = handle.read()
    start = text.index(BENCHMARK_SECTION_HEADING)
    following_heading = re.search(r"^#{1,3} ", text[start + len(BENCHMARK_SECTION_HEADING):], re.M)
    if following_heading is None:
        return text[start:]
    return text[start:start + len(BENCHMARK_SECTION_HEADING) + following_heading.start()]


def test_every_tool_step_records_a_benchmark_named_after_its_rule():
    problems = benchmark_problems()
    assert problems == [], "rules that break the benchmark convention:\n" + "\n".join(problems)


def test_the_benchmarked_rules_are_found():
    # Guard on the guard: if the rule reader stopped finding rules, the test above would
    # pass by reading nothing. These are a few of the heaviest steps, one per stage.
    names = benchmarked_rule_names()
    for rule_name in ("illumina_assembly", "ont_assembly", "blast_contigs", "annotation",
                      "taxonomic_assignment", "plasmid_search", "filter_long_reads"):
        assert rule_name in names, f"{rule_name} has no benchmark: directive"
    assert len(names) > 30


def test_the_manual_lists_every_benchmarked_rule():
    section = benchmark_section_of_output_page()
    missing = []
    for rule_name in benchmarked_rule_names():
        if f"`{rule_name}`" not in section:
            missing.append(rule_name)
    assert missing == [], ("rules with a benchmark file that docs/reference/output.md does "
                           "not list: " + ", ".join(missing))
