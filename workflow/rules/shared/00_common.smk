# BacFlux — shared foundation module (rules/shared/00_common.smk)
#
# The first file the Snakefile includes, and the one place that knows about MODE.
# Everything else — the mode-specific front ends and the shared downstream rules
# — reads the names defined here and never re-derives them. No rule lives in this
# file: it is all parse-time setup, i.e. plain Python that runs once while
# Snakemake reads the workflow, before any job starts.
#
# Sections, in file order:
#
# 0.  Config shape       : stop on a block written as one value (a bare
#                          `decontamination: off`), and define the checks every
#                          one-word key and every number key use against YAML's
#                          on/off booleans (number keys also against blanks and
#                          text).
# 1.  Mode dispatch      : read and validate config.mode (illumina | nanopore |
#                          hybrid | contigs).
# 1b. Phage caller       : VirSorter2 (default) or geNomad (opt-in), and what
#                          that choice turns on downstream.
# 2.  Output root + DBs  : resolve OUT, choose the folder for the tools'
#                          temporary files (TMP_DIR) and check that its path is
#                          short enough, resolve every database / helper-script
#                          path, and check that the Bakta and GTDB-Tk databases
#                          are the releases the installed tools are made for.
#                          Deliberately does NOT use Snakemake's workdir: — the
#                          OUT block says why.
# 3a. Resources          : CPUS, RAM, capped_cpus(); parameters.nt_version, and
#                          the check that blast_db holds that BLAST database.
# 3b. Capability flags   : HAS_SHORT_READS / HAS_LONG_READS / HAS_READS /
#                          IS_HYBRID — what every downstream gate branches on.
# 4.  Stage layout       : the numbered output directories, plus the one
#                          canonical assembly hand-off FINAL_CONTIGS; both are
#                          the same in all four modes.
# 4b. Per-mode hand-offs : the decontamination, read and front-end paths each
#                          mode's rules must produce or consume.
# 5a. Shared constants   : ABRicate database list, banned sample-name
#                          characters, the shared awk one-liners.
# 5b. Helpers            : the functions that used to be copy-pasted into the
#                          four v1 Snakefiles, plus the config-driven module
#                          gates (mobilome, Baktfold, trait profile, eggNOG
#                          --dbmem).
# 6.  Decontam policy    : resolved once; the same in all four modes.
# 7.  Database links     : CheckV, geNomad, dbCAN, CARD, PhiX, EcoFoldDB, UniVec;
#                          also the local copy of CARD (directories.card_db).
# 8.  Long-read options  : Flye input mode, Medaka model, ONT adapter trimming,
#                          and the wiring constants that differ between nanopore
#                          and hybrid.
# 9.  Sample discovery   : globs the ACTIVE mode's input directory only — the
#                          other three modes' globs and exits never fire — then
#                          names the reads Filtlong starts from (FILTLONG_INPUT).
# 9b. Wildcard constraint: pins {sample} to the discovered sample names.
# 9c. Medaka flow cell   : warns when a named Medaka model is for another flow
#                          cell than the one the read headers name.
# 10. Rule-all targets   : the list `rule all` asks for.
#
# House rule for anyone editing this file: every parse-time side effect that
# depends on the input data (a print, a glob of the input directory, a sys.exit
# guard) MUST sit behind the MODE dispatch, so running one mode never fires
# another mode's discovery or error. Mode-INDEPENDENT setup (database links,
# decontamination policy) may run unconditionally.

import glob
import importlib.util
import json
import os
import re
import shutil
import sys
import tempfile
import unicodedata
from collections import namedtuple
from pathlib import Path
from urllib.parse import urlparse

# glob_wildcards is a Snakemake helper; import it explicitly so the reader can
# see where it comes from rather than relying on an injected global.
from snakemake.io import glob_wildcards


# ──────────── 0. Config shape: blocks, and YAML's on/off ────────────
# Snakemake reads the config file as YAML 1.1. In YAML 1.1 an UNQUOTED on, yes or
# true is not a word but the boolean True, and an unquoted off, no or false is the
# boolean False. So what reaches this file is Python's True or False, not the text
# the user typed. Three kinds of key can be misread that way, and BacFlux stops
# the run on all three rather than guess what was meant:
#
#   * a BLOCK, i.e. a key with its settings indented beneath it, such as
#     parameters.decontamination, written as a single value instead, e.g.
#     `decontamination: off`. Checked in this section, for every block in
#     config/config.yaml.
#   * a WORD key, which takes one word from a fixed list, such as phage.caller
#     (virsorter2 or genomad). Each one is checked where it is read, further down,
#     with _stop_on_yaml_bool(), defined just below.
#   * a NUMBER key, such as resources.ram_gb or mobilome.coverage_profile.
#     Python counts True as the number 1 and False as 0, so without a check a
#     bare on or off would become a threshold of 1 or 0 without a word, or reach
#     a tool as the text True or False. Each one is read with _config_number(),
#     also defined just below, which also gives a blank value its default and
#     stops on text that is not a number.
#
# Keys that really are on/off switches (mobilome.run, discard_no_hit, ...) are
# read with _config_bool(), defined in section 5b, and a bare true or false is
# exactly what they should get; any value that is not an on/off value stops the
# run with a message naming the key. medaka_model is the one word key that also
# takes a boolean (false skips Medaka); section 8 reads it without this check.
#
# These checks look only at the config, never at the input data, and they are
# the same in every mode, so under the house rule above they run unconditionally.
# They come first, before any other line reads the config, so no later line can
# meet a True or False where it expects a block of settings.


def _stop_on_yaml_bool(key, value, valid_words, note=""):
    # Stop the run when a WORD key arrived as a YAML boolean.
    #   Takes in: the key's full name for the message (e.g. "phage.caller"), its
    #             value as Snakemake loaded it from the config, the valid words
    #             written out for a person to read (e.g. "virsorter2 or genomad"),
    #             and an optional extra sentence about that key.
    #   Does:     nothing unless the value is True or False. A boolean means the
    #             config holds an unquoted on/yes/true or off/no/false where a word
    #             belongs, so none of the valid words can be what was meant.
    #   Produces: for a boolean, a [BacFlux] message and exit status 1, so a
    #             wrapper script or a cluster job sees the failure. Otherwise
    #             nothing, and the caller goes on to its own check of the word.
    if not isinstance(value, bool):
        return
    if value:
        typed = "an unquoted on, yes or true"
    else:
        typed = "an unquoted off, no or false"
    sys.exit(
        f"[BacFlux] {key} is {typed}, which YAML reads as the boolean "
        f"{str(value).lower()}, not as a word. It must be {valid_words}.{note}"
    )


def _stop_on_yaml_bool_number(key, value, valid_number, note=""):
    # Stop the run when a NUMBER key arrived as a YAML boolean.
    #   Takes in: the key's full name for the message (e.g.
    #             "mobilome.coverage_profile"), its value as Snakemake loaded it
    #             from the config, what number the key takes, written out for a
    #             person to read (e.g. "a fraction greater than 0 and at most 1,
    #             such as 0.5"), and an optional extra sentence about that key.
    #   Does:     nothing unless the value is True or False. Python counts True
    #             as 1 and False as 0, so int() and float() accept both without
    #             complaint: a bare `contig_boundary_bp: off` would quietly become
    #             a 0 bp window. A number key has no on or off, so a boolean can
    #             only be a mistake.
    #   Produces: for a boolean, a [BacFlux] message worded like the one
    #             _stop_on_yaml_bool gives a word key, and exit status 1.
    #             Otherwise nothing. Used by _config_number below and by
    #             _whole_number (section 3a).
    if not isinstance(value, bool):
        return
    if value:
        typed = "an unquoted on, yes or true"
    else:
        typed = "an unquoted off, no or false"
    sys.exit(
        f"[BacFlux] {key} is {typed}, which YAML reads as the boolean "
        f"{str(value).lower()}, not as a number. It must be {valid_number}.{note}"
    )


def _config_number(key, value, default, convert, valid_number, note=""):
    # Read one NUMBER key from the config.
    #   Takes in: the key's full name for messages (e.g. "mobilome.coverage_profile"),
    #             its value as Snakemake loaded it (None when the line is left
    #             blank), the default for a missing or blank value, the function
    #             that turns the value into a number (int or float), or None for a
    #             value handed to a tool exactly as written (keep_percent), what
    #             number the key takes, written out for a person to read, and an
    #             optional extra sentence about that key.
    #   Does:     a missing or blank value takes the default. A bare on/off stops
    #             the run (_stop_on_yaml_bool_number, above). Text that is not a
    #             number, such as "abc", stops it too, instead of ending in a bare
    #             Python error or reaching a tool as text.
    #   Produces: the number, converted with `convert`, or the value as written
    #             when `convert` is None. A valid value reaches the rules in exactly
    #             the form it always did, so no finished job re-runs.
    if value is None or str(value).strip() == "":
        value = default
    _stop_on_yaml_bool_number(key, value, valid_number, note)
    try:
        if convert is None:
            float(value)        # only checked: the value is passed on as written
            return value
        return convert(value)
    except (TypeError, ValueError):
        sys.exit(
            f"[BacFlux] {key} is {value!r}, which is not a number. "
            f"It must be {valid_number}.{note}"
        )


# Every block in config/config.yaml, by its full dotted name. A parent comes
# before its children in this list, so the loop below has already checked the
# parent by the time it reaches a child.
_CONFIG_BLOCKS = (
    "input", "directories", "links", "resources",
    "parameters",
    "parameters.eggnog", "parameters.long_read_qc", "parameters.decontamination",
    "parameters.nanopore", "parameters.hybrid",
    "phage",
    "baktfold",
    "traits",
    "mobilome",
    "mobilome.icescan", "mobilome.tncentral", "mobilome.iceberg", "mobilome.isosdb",
)

# What to write instead, for the blocks people try to switch on or off with one
# word. Added to the end of the stop message for that block.
_CONFIG_BLOCK_HINTS = {
    "parameters.decontamination":
        "To switch decontamination off, keep the block and write mode: off "
        "indented beneath it.",
    "phage":
        "Phage calling has no off switch: one caller always runs. Choose it inside "
        "the block, with caller: virsorter2 (the default) or caller: genomad.",
    "baktfold":
        "To switch Baktfold on or off, write run: true or run: false indented "
        "beneath it.",
    "traits":
        "To switch the trait profile on or off, write run: true or run: false "
        "indented beneath it.",
    "mobilome":
        "To switch the module on or off, write run: true or run: false indented "
        "beneath it.",
    "mobilome.icescan":
        "To switch this layer on or off, write run: true or run: false indented "
        "beneath it.",
    # The three naming/copy-number layers have no run switch: each is on when a
    # source is given and off while its url(s) and dir are empty.
    "mobilome.tncentral":
        "This layer is off while its url and dir are empty: delete this line, or "
        "keep the block with url: \"\" and dir: \"\" beneath it.",
    "mobilome.iceberg":
        "This layer is off while its urls and dir are empty: delete this line, or "
        "keep the block with urls: [] and dir: \"\" beneath it.",
    "mobilome.isosdb":
        "This layer is off while its fasta_url and dir are empty: delete this "
        "line, or keep the block with fasta_url: \"\" and dir: \"\" beneath it.",
}


def _config_value(dotted_name):
    # Look up a nested config key by its dotted name, e.g.
    # "parameters.decontamination" gives config["parameters"]["decontamination"].
    # Returns None when the key, or any level above it, is missing or empty.
    value = config
    for key in dotted_name.split("."):
        if not isinstance(value, dict):
            return None
        value = value.get(key)
    return value


for _block in _CONFIG_BLOCKS:
    _block_value = _config_value(_block)
    # A missing or empty block (None) is fine: every setting in it then takes its
    # default. A mapping of settings is what a block should be.
    if _block_value is None or isinstance(_block_value, dict):
        continue
    _block_message = (
        f"[BacFlux] {_block} is a block: its settings go indented beneath it, but "
        f"the config gives it the single value {_block_value!r}."
    )
    if isinstance(_block_value, bool):
        _block_message += (
            " YAML reads an unquoted on, yes or true as true, and an unquoted off, "
            "no or false as false."
        )
    if _block in _CONFIG_BLOCK_HINTS:
        _block_message += " " + _CONFIG_BLOCK_HINTS[_block]
    sys.exit(_block_message)


# ─────────────────────── 1. Mode dispatch ──────────────────────
# The config is REQUIRED on the command line (the Snakefile deliberately declares
# no default `configfile:` — see the note there). Fail with an actionable message
# rather than a bare KeyError if nothing was supplied.
if not config:
    sys.exit(
        "[BacFlux] No configuration supplied. Pass one explicitly, e.g.:\n"
        "  snakemake --sdm conda --cores N "
        "--configfile config/config.yaml"
    )

# The mode is REQUIRED. Bracket access means a config with no "mode" fails
# immediately with a clear KeyError rather than silently guessing a pipeline.
# A bare `mode: on` or `mode: off` arrives as True or False (section 0), which
# has no .lower() and would stop with a bare AttributeError, so it is caught first
# and named. .lower() normalises case so "Illumina" and "illumina" behave the same.
_stop_on_yaml_bool("mode", config["mode"], "illumina, nanopore, hybrid or contigs")
MODE = config["mode"].lower()
if MODE not in ("illumina", "nanopore", "hybrid", "contigs"):
    sys.exit(
        "[BacFlux] config.mode must be one of illumina | nanopore | hybrid | contigs "
        f"(got: {config['mode']!r})"
    )

# One friendly line per mode, printed once at parse time so the log header says
# which pipeline is running. Purely cosmetic.
MODE_TAGLINE = {
    "illumina": "Genomic analysis of bacterial Illumina reads",
    "nanopore": "Genomic analysis of bacterial ONT reads",
    "hybrid":   "Illumina-guided ONT assembly and analysis of bacterial genomes",
    "contigs":  "Downstream analysis of bacterial whole-genome assemblies",
}
print(f"Mode: {MODE} — {MODE_TAGLINE[MODE]}.")


# ───────────── 1b. Phage and virus caller selection ────────────
# Which tool calls viruses/prophages. VirSorter2 is the DEFAULT; geNomad is a
# SELECTABLE opt-in (config.phage.caller: genomad). Resolved here next to the MODE
# dispatch (it is mode-independent), following the same validate-or-exit pattern.
#
# LICENSING — why geNomad is opt-in, NOT the default (decided 2026-07-22):
# geNomad is under a Berkeley Lab ACADEMIC / NON-COMMERCIAL-USE-ONLY licence
# ("User must be an accredited academic institution"; commercial use reserved).
# BacFlux is MIT and must not force a non-commercial restriction on downstream
# users, so the DEFAULT pipeline uses only permissively-licensed tools
# (VirSorter2 GPLv2 + Platon GPLv3 + CheckV LBNL-BSD, all commercial-use-OK).
# Selecting geNomad is the user's own informed opt-in — the same treatment BacFlux
# gives licence-encumbered databases.
#
# What the choice controls: geNomad does viruses AND plasmids in one run, so
# opting in turns on BOTH (a) geNomad as the virus caller here, and (b) the
# Platon+geNomad plasmid concordance in 60_plasmid.smk. On the default the plasmid
# stage is Platon-only and geNomad never runs. CheckV runs downstream of whichever
# virus caller ran, either way. `config.get("phage", {}) or {}` guards a phage
# block that is present but null.
#
# There is no "off": one of the two callers always runs. A bare `caller: off`
# arrives as False (section 0), and the `or "virsorter2"` below would quietly
# turn it into the default, so a user who meant to switch phage calling off would
# get VirSorter2 without a word. It stops here instead, and so does a bare
# on/yes/true, which names no caller either.
#
# A QUOTED "off", or any other word such as none, is a real word, so it passes the
# boolean check and stops at the word check after it. Both stops end with the same
# reminder, _PHAGE_NO_OFF_SWITCH, because whichever way "off" was typed the user
# needs to hear that it does not exist, not just which words are valid.
_PHAGE_NO_OFF_SWITCH = " Phage calling has no off switch: one of the two callers always runs."
_phage_caller_raw = (config.get("phage", {}) or {}).get("caller")
_stop_on_yaml_bool(
    "phage.caller", _phage_caller_raw, "virsorter2 or genomad", _PHAGE_NO_OFF_SWITCH,
)
PHAGE_CALLER = str(_phage_caller_raw or "virsorter2").strip().lower()
if PHAGE_CALLER not in ("genomad", "virsorter2"):
    sys.exit(
        f"[BacFlux] phage.caller must be virsorter2 or genomad "
        f"(got: {_phage_caller_raw!r}).{_PHAGE_NO_OFF_SWITCH}"
    )
if PHAGE_CALLER == "genomad":
    print(
        "Phage caller: geNomad (opt-in). NOTE: geNomad is licensed for ACADEMIC / "
        "NON-COMMERCIAL use only (Berkeley Lab). Also enables the Platon+geNomad "
        "plasmid concordance."
    )
else:
    print("Phage caller: virsorter2 (default). Plasmid stage: Platon-only (geNomad off).")

# (The mobilome module's own settings are resolved further down, in section 5b,
# next to the other config-driven module gates — they need _config_bool, which is
# defined there.)


# ──────────── 2. Output root and reference databases ───────────
# Resolve the output directory to one absolute root (OUT) and build every stage
# path off it, the way MetaFlux does, instead of using Snakemake's `workdir:`
# directive.
#
# Why not workdir (v1 BacFlux's approach)? workdir: changes the process's
# working directory at PARSE time — before any rule runs, even for a dry run.
# So a placeholder output_dir that does not exist, or is not writable, crashes
# the parse before Snakemake can even build the DAG, and a dry run of a template
# config with placeholder paths fails outright. It also forces
# every input directory in the config to be absolute too, since a relative one
# would silently resolve under output_dir instead of wherever the user launched
# from. Resolving OUT once here avoids both: the working directory never
# changes, so input paths behave the way a user naturally expects (relative to
# the launch dir, or absolute if given), and only output_dir strictly needs to
# be a real, writable location — checked when a rule first writes there, not at
# parse time for every dry run.
#
# Kept as a plain STRING (not a pathlib.Path object), even though MetaFlux uses
# Path objects: every stage constant below and every rule this project writes
# builds paths with "+" / os.path.join on plain strings, and switching to Path
# objects would mean rewriting that "+" style to Path's "/" everywhere, in this
# file and in every rule module. An absolute string root gets the actual goal (no
# workdir side effect, no forced-absolute inputs) without that churn.


def _required_directory_setting(config_key):
    # Read one path the config MUST give, from directories.<config_key>.
    #   Takes in: the key's name under directories, e.g. "output_dir".
    #   Does:     stops the run when the key is missing, left blank or "". The
    #             shipped config/config.yaml leaves every path empty on purpose, so
    #             a copy in which one was forgotten would otherwise go on with
    #             the wrong place: an empty output_dir becomes the folder
    #             Snakemake was started in (so the results land there), and an
    #             empty database path reaches its tool, which fails only when its
    #             step runs, possibly hours later. An unquoted on/off, yes/no or
    #             true/false stops it too (_stop_on_yaml_bool, section 0): YAML
    #             turns it into a boolean, which names no folder, and str() would
    #             make it a folder called "False" or "True".
    #   Produces: the value as text, exactly as the config gives it. A path is text
    #             already, so a valid config hands the rules the same text as before
    #             and re-runs nothing; str() matters only for a folder name that YAML
    #             reads as a number (2024, say), which os.path would otherwise take
    #             for a file handle. Used for output_dir (just below) and by
    #             _required_database_dir.
    value = (config.get("directories") or {}).get(config_key)
    _stop_on_yaml_bool(f"directories.{config_key}", value, "the path of a folder")
    if value is None or str(value).strip() == "":
        sys.exit(
            f"[BacFlux] directories.{config_key} is missing or empty, but every run "
            f"needs it. Set it in your config (config/config.yaml lists every key)."
        )
    return str(value)


OUT = str(Path(_required_directory_setting("output_dir")).resolve())


# ── The folder for the tools' temporary files (TMP_DIR) ──
# What it is for: many tools write scratch files while they run and delete them when
# they finish: GTDB-Tk, CheckM, Bakta, Platon, antiSMASH, geNomad and MultiQC among
# them. They put them in the folder that the environment variable TMPDIR names (a
# setting a program inherits from the shell it is started from), or in /tmp when
# TMPDIR names none. /tmp usually sits on the small disk the operating system works
# from, so a run of several genomes can fill it, and with it the computer. By default
# BacFlux therefore gives every step a folder inside the output folder,
# <output_dir>/tmp: the output folder is where a run's disk space is.
#
# Which folder, in this order (_temporary_folder, below):
#   1. a folder named with Snakemake's own --default-resources tmpdir=<folder>:
#      Snakemake gives that one to every step, and BacFlux leaves it as it is;
#   2. directories.tmp_dir in the config, when it is set;
#   3. TMPDIR, when the shell Snakemake was started from sets it to a folder other
#      than /tmp: your own setting or, in a job that Snakemake sends to a cluster,
#      the folder the scheduler gives that job (often fast local disk, one folder
#      per job). Plain /tmp is passed over for two reasons: it is the folder the
#      default is meant to keep free, and Snakemake by default sets TMPDIR=/tmp for
#      every job it runs, so a BacFlux started from inside another workflow's job
#      would otherwise put everything back in /tmp. /tmp/ counts as /tmp, and an
#      empty TMPDIR as not set. Only TMPDIR is read, not TMP or TEMP;
#   4. <output_dir>/tmp.
# Snakemake's --set-resources <rule>:tmpdir=<folder> still gives that one rule a
# folder of its own: it is Snakemake's setting, and it wins over all four.
#
# How the folder reaches the steps without changing any rule. Snakemake gives every
# job a "tmpdir" resource, creates that folder just before the job starts, and hands
# it to the job's commands as TMPDIR (and as TMP, TEMP and TEMPDIR). Unless
# --default-resources names a tmpdir, the resource is Snakemake's own default,
# "system_tmpdir": the folder Python's tempfile module reports, asked again for each
# job. tempfile.tempdir, set at the end of this block, is Python's documented setting
# for that folder, so setting it moves every job. Setting the environment variable
# TMPDIR here would not: Snakemake asks Python for the folder once, before it reads
# this file, and Python keeps that first answer. Snakemake does not look at resources
# when it decides what to re-run, so this block changes no rule's commands,
# parameters, inputs or environment, and no finished step runs again.
#
# Nothing is created here. Snakemake makes the folder for the first job that runs, so
# a dry run, or a start that finds nothing to do, leaves no folder behind. Nothing
# that Snakemake or BacFlux does in Snakemake's own process needs the folder earlier:
# the parts of Snakemake that would (conda environment files that are not on local
# disk, and uploading the workflow to remote storage) are not used by BacFlux. At the
# end of a run that succeeded, the default folder, and only the default, is deleted
# with everything in it (remove_default_temporary_folder, below).
#
# The same code runs again in every process that reads this file: in a job that
# Snakemake sends to a cluster, it runs on the compute node and decides that job's
# folder there, with the TMPDIR the node gives the job. It does not depend on the
# input data and is the same in every mode, so under the house rule at the top of
# this file it runs unconditionally.

# Where the folder came from, in words: _temporary_folder returns one of these four
# texts together with the folder, and the start-up line and the stop message below
# print it, so the user can tell which setting to change.
TMP_DIR_FROM_SNAKEMAKE = "Snakemake's --default-resources tmpdir="
TMP_DIR_FROM_CONFIG = "directories.tmp_dir"
TMP_DIR_FROM_SHELL = "the TMPDIR environment variable"
TMP_DIR_FROM_DEFAULT = "the default: directories.tmp_dir is empty, and TMPDIR is not set or is /tmp"


def _temporary_folder():
    # Decide the folder for the tools' temporary files, in the order listed above.
    #   Takes in: the --default-resources Snakemake was started with,
    #             directories.tmp_dir, the TMPDIR environment variable, and OUT
    #             (just above).
    #   Does:     returns the first of them that is set.
    #             directories.tmp_dir is read like the other optional directories.*
    #             keys: missing, blank, "" or ~ (YAML's word for "no value") count
    #             as not set, and spaces at either end of the text are dropped. An
    #             unquoted on/off stops the run (_stop_on_yaml_bool, section 0), as
    #             it does for output_dir: YAML turns it into a boolean, which names
    #             no folder, and str() would turn it into a folder called "True" or
    #             "False" in the launch folder.
    #             A relative path, in directories.tmp_dir or in TMPDIR, is made
    #             absolute against the launch folder WITHOUT following links
    #             (os.path.abspath, which Python's own tempfile uses on TMPDIR too),
    #             so a short link to a folder with a long path keeps the path short.
    #             The default is built from OUT, whose links ARE followed
    #             (Path.resolve, just above), so its length is that of the real
    #             output folder plus "/tmp".
    #   Produces: (folder, where it came from: one of the four texts above). The
    #             folder is None when --default-resources names a tmpdir: Snakemake
    #             then decides alone, and BacFlux cannot work the folder out, as the
    #             value may be a Python expression rather than a path.
    #
    # Snakemake keeps the --default-resources it was given in
    # workflow.resource_settings.default_resources. Started from the command line,
    # it holds an object whose .args lists them as name=value texts; in Snakemake
    # 9.27.1 it is None when the option was not given, and in 9.14.6 it is then an
    # object listing only Snakemake's own default, tmpdir=system_tmpdir. A Python
    # program that drives Snakemake through its programming interface, instead of
    # the command line, may give a plain name -> value mapping (Snakemake 9.27.1
    # accepts one), which has no .args: its entries are turned into the same
    # name=value texts. Snakemake's own default is the text tmpdir=system_tmpdir,
    # also in the --default-resources it hands on to a job it sends to a cluster;
    # any other tmpdir= text is a folder the user named. (Such a mapping without a
    # tmpdir entry gives the jobs no tmpdir resource at all, so Snakemake hands
    # them no TMPDIR, and they keep the TMPDIR of the program that started
    # Snakemake: the folder chosen below does not reach them then.)
    snakemake_defaults = workflow.resource_settings.default_resources
    default_settings = []
    if snakemake_defaults is not None and hasattr(snakemake_defaults, "args"):
        default_settings = snakemake_defaults.args
    elif snakemake_defaults is not None:
        for name, value in snakemake_defaults.items():
            default_settings.append(f"{name}={value}")
    for setting in default_settings:
        name, _, value = setting.partition("=")
        if name == "tmpdir" and value != "system_tmpdir":
            return None, TMP_DIR_FROM_SNAKEMAKE

    configured = (config.get("directories") or {}).get("tmp_dir")
    _stop_on_yaml_bool("directories.tmp_dir", configured, "the path of a folder")
    configured_text = str(configured or "").strip()
    if configured_text != "":
        return os.path.abspath(configured_text), TMP_DIR_FROM_CONFIG

    exported = os.environ.get("TMPDIR", "")
    if exported != "" and os.path.normpath(exported) != "/tmp":
        return os.path.abspath(exported), TMP_DIR_FROM_SHELL

    return OUT + "/tmp", TMP_DIR_FROM_DEFAULT


TMP_DIR, TMP_DIR_SOURCE = _temporary_folder()

# Stop at start-up when the folder's path is too long. Python's multiprocessing, which
# CheckM, GTDB-Tk and Flye use, makes a socket file (a special file through which the
# processes of one program talk to each other) at
#   <folder>/pymp-XXXXXXXX/listener-XXXXXXXX     (Python 3.12 and older), or
#   <folder>/pymp-XXXXXXXX/sock-XXXXXXXXXXXX     (Python 3.13 and 3.14),
# 32 bytes longer than the folder either way. Linux keeps a socket path in 108 bytes,
# the last of which marks the end of the text, so the path may have at most 107 bytes
# and the folder at most 107 - 32 = 75. With a longer folder those tools stop with
# "OSError: AF_UNIX path too long", hours into a run (CheckM runs in every mode). The
# length is counted in bytes, as Linux counts it: os.fsencode turns the path into the
# bytes Linux sees, in which a plain letter, digit or slash is one byte and a letter
# with an accent two or more. The check reads no disk, so it also runs in a dry run,
# and on a cluster again on each compute node, where it checks the folder that job
# really gets. It is skipped when --default-resources names a tmpdir, whose value
# BacFlux cannot work out. The start-up line printed after it says which folder the
# steps get, and why.
TMP_DIR_MAX_BYTES = 107 - 32
if TMP_DIR is None:
    print(
        "Temporary files go to the folder named with Snakemake's --default-resources "
        "tmpdir= (directories.tmp_dir and TMPDIR are not used); its length is not checked."
    )
else:
    _tmp_dir_bytes = len(os.fsencode(TMP_DIR))
    if _tmp_dir_bytes > TMP_DIR_MAX_BYTES:
        sys.exit(
            f"[BacFlux] The folder for temporary files, '{TMP_DIR}' ({TMP_DIR_SOURCE}), "
            f"is {_tmp_dir_bytes} bytes long, but it may have at most {TMP_DIR_MAX_BYTES}. "
            f"CheckM, GTDB-Tk and Flye make a socket file in it (a file through which "
            f"their processes talk to each other) whose path is 32 bytes longer, Linux "
            f"accepts a socket path of at most 107 bytes, and they would stop with "
            f"'AF_UNIX path too long', hours into the run. Set directories.tmp_dir in "
            f"your config to a folder whose full path has at most {TMP_DIR_MAX_BYTES} "
            f"bytes, on a disk with room for temporary files; or leave directories.tmp_dir "
            f"empty and export TMPDIR as such a folder before starting Snakemake "
            f"(TMPDIR=/tmp is not used). A plain letter, digit or / is one byte; a letter "
            f"with an accent counts two or more."
        )
    print(f"Temporary files go to '{TMP_DIR}' ({TMP_DIR_SOURCE}).")
    tempfile.tempdir = TMP_DIR


def remove_default_temporary_folder(folder, source):
    # Delete BacFlux's own folder for temporary files, <output_dir>/tmp, with
    # everything in it, at the end of a run that succeeded.
    #   Takes in: the folder and where it came from: TMP_DIR and TMP_DIR_SOURCE,
    #             just above. Called once per run by the onsuccess: handler at the
    #             end of workflow/Snakefile, which runs only in the main Snakemake
    #             process and only after every job has finished. It is called
    #             after report_run_end() has written the run's row in
    #             logs/run_outcome.tsv and printed its line, so it cannot change
    #             what they say; and it never raises an error (Produces, below), so
    #             it cannot change Snakemake's exit status either.
    #   Does:     nothing unless the folder is the default (TMP_DIR_FROM_DEFAULT).
    #             A folder the user named, with directories.tmp_dir, TMPDIR or
    #             --default-resources, may hold files that are not BacFlux's, so it
    #             is never touched. The decision rests on where the folder came
    #             from, never on comparing paths: a directories.tmp_dir that
    #             happens to be <output_dir>/tmp is the user's folder, and stays.
    #             A folder that is not there is fine: nothing needed it, or it is
    #             gone already. A folder that is itself a link (to a scratch disk,
    #             say) stays, with what it points to, and a NOTE says so: BacFlux
    #             deletes nothing through a link. Otherwise shutil.rmtree deletes
    #             the folder and everything in it, without following links: a link
    #             inside the folder is removed, and the folder or file it points to
    #             is left alone. After a real run the folder is never empty:
    #             Bakta 1.12.1 checks its AMRFinderPlus database at start-up and
    #             leaves one amrfinder.XXXXXX folder per genome in it.
    #   Produces: nothing. When the folder cannot be deleted (a file in it that
    #             another user owns, say), it prints one "[BacFlux] NOTE" line
    #             naming the folder instead of raising an error: an error inside a
    #             Snakemake handler would end even a run that worked with exit
    #             status 1. After a run that failed or was stopped the handler is
    #             not called, and the folder stays for a look at what the jobs left,
    #             until a later run succeeds. The user deletes it by hand, or with
    #             workflow/scripts/clean_workdir.sh once the output folder is
    #             complete: that script accepts an output folder only when it holds
    #             02.assembly, 03.taxonomy, 04.annotation and 09.report.
    if source != TMP_DIR_FROM_DEFAULT:
        return
    # os.path.lexists is true for a link too, even one whose target is gone, so a
    # link in the folder's place reaches the link check below.
    if not os.path.lexists(folder):
        return
    # rmtree would refuse a link as well, but with an error text that reads badly
    # ("[Errno None] None: ..."), so the link is caught here and the NOTE says why.
    if os.path.islink(folder):
        print(
            f"[BacFlux] NOTE: the run succeeded, but its folder for temporary files, "
            f"'{folder}', is a link, and BacFlux deletes nothing through a link, so the "
            f"link and the folder it points to stay. Delete the run's temporary files "
            f"there yourself.",
            file=sys.stderr,
        )
        return
    try:
        shutil.rmtree(folder)
    except Exception as error:
        print(
            f"[BacFlux] NOTE: the run succeeded, but BacFlux could not delete its folder "
            f"for temporary files, '{folder}' ({error}). Nothing in it is needed any "
            f"more: delete it yourself, or with workflow/scripts/clean_workdir.sh.",
            file=sys.stderr,
        )


def _required_database_dir(config_key, probe_relpath, hint):
    # Read one of the five databases the user downloads, from
    # directories.<config_key>, and check it before any job starts.
    #   Takes in: the key's name under directories (e.g. "bakta_db"); a file that
    #             only a real copy of that database holds (probe_relpath, written
    #             relative to the database folder); and the last sentence of the
    #             stop message, which says what the folder should hold.
    #   Does:     stops the run when the key is missing or empty
    #             (_required_directory_setting), when the path is not an existing
    #             directory, or when the directory lacks the probe file. That
    #             catches the usual mistakes: a forgotten path, a typing error, and
    #             the folder one level above or below the right one (the parent
    #             of Bakta's db/, say). The optional databases further down are
    #             checked the same way (_resolve_optional_db_dir).
    #   Produces: the path exactly as the config gives it, so a valid config hands
    #             the rules the same text as before and re-runs nothing.
    path = _required_directory_setting(config_key)
    if not os.path.isdir(path):
        sys.exit(
            f"[BacFlux] directories.{config_key} is '{path}', which is not an "
            f"existing directory. {hint}"
        )
    if not os.path.exists(os.path.join(path, probe_relpath)):
        sys.exit(f"[BacFlux] directories.{config_key} is '{path}', but it has no '{probe_relpath}'. {hint}")
    return path


# The five databases every mode needs: each mode annotates (Bakta, eggNOG-mapper),
# screens for contaminants and checks plasmids against BLAST hits (blast_db),
# assigns taxonomy (GTDB-Tk) and screens for plasmids (Platon). BacFlux never
# downloads them (docs/getting-started/databases.md says how). The probe file for
# each is one its tool reads before anything else:
#   bakta_db  : version.json, which Bakta reads to check that the database fits
#               its release. BacFlux reads it too, just below this block.
#   blast_db  : nodes.dmp, the NCBI taxonomy that BlobTools reads beside the BLAST
#               volumes (blob_json takes it as an input, too). The BLAST database
#               itself is looked for in section 3a, once parameters.nt_version,
#               its name, has been read.
#   eggnog_db : eggnog.db, the annotation database eggNOG-mapper reads from its
#               --data_dir.
#   gtdbtk_db : metadata/metadata.txt, where GTDB-Tk reads the release's version.
#               BacFlux reads it too, just below this block.
#   platon_db : mps.dmnd, Platon's protein database. This check matters most for
#               Platon: rule plasmid_search keeps the run going when Platon fails,
#               so a wrong platon_db would not stop the run, and every plasmid
#               answer would quietly become not_assessed.
BAKTADB = _required_database_dir(
    "bakta_db", "version.json",
    "Point it at the Bakta database folder, the one holding bakta.db and version.json "
    "(db/ or db-light/ in Bakta's archive).",
)
BLASTDB = _required_database_dir(
    "blast_db", "nodes.dmp",
    "Point it at the folder holding the BLAST database volumes (core_nt or nt_prok) "
    "and, beside them, the NCBI taxonomy files nodes.dmp and names.dmp.",
)
DMNDDB = _required_database_dir(
    "eggnog_db", "eggnog.db",
    "Point it at the eggNOG-mapper data folder, the one holding eggnog.db and "
    "eggnog_proteins.dmnd.",
)
GTDBTKDB = _required_database_dir(
    "gtdbtk_db", os.path.join("metadata", "metadata.txt"),
    "Point it at the GTDB-Tk release folder itself (release232/ for R232), the one "
    "holding metadata/, markers/ and taxonomy/.",
)
PLATONDB = _required_database_dir(
    "platon_db", "mps.dmnd",
    "Point it at the Platon database folder (db/ in Platon's archive), the one "
    "holding mps.dmnd and refseq-plasmids.tsv.",
)

# ── Are the Bakta and GTDB-Tk databases the releases their tools are made for? ──
# Two of the probe files above also say which release the database is, so two
# small reads at start-up catch a database of another release before the first
# job starts, instead of when its step runs:
#   Bakta   : version.json gives the database version as "major" and "minor"
#             numbers. The Bakta that BacFlux installs (workflow/envs/bakta.yaml)
#             is made for database version 6.x and stops by itself on any other
#             major version, but only when the annotation step starts, which in
#             the modes with reads comes after the assembly. So another major
#             version STOPS the run here, and so does a version.json that Bakta
#             could not read either (not JSON, or no "major" entry): Bakta would
#             stop the run anyway, and this way it stops before the first job.
#   GTDB-Tk : metadata/metadata.txt names the GTDB release on its VERSION_DATA
#             line, e.g. VERSION_DATA=r232. The GTDB-Tk that BacFlux installs
#             (2.7.2, workflow/envs/gtdbtk.yaml) is made for r232, and the tables
#             the mobilome module uses to choose the AMRFinderPlus organism were
#             built from GTDB r232 too (docs/analysis/amr.md).
#             A release OLDER than r232 (r226, say) STOPS the run here, because
#             GTDB-Tk 2.7.2 fails on it at the taxonomy step, which in the modes
#             with reads comes after the assembly. GTDB-Tk's own check of the
#             release only logs a warning for an older release, and goes on. Its
#             first step, the ANI screen (it compares each genome with the GTDB
#             representative genomes; rule taxonomic_assignment does not skip
#             it), then runs skani on the ready-made sketch in the release
#             folder's skani/database/ (markers.bin and the files beside it). A
#             sketch is a compact summary of each reference genome, computed in
#             advance, that skani compares a new genome against instead of the
#             whole sequences. The R232 folder holds that sketch; older folders
#             do not (R226's skani/database/ holds the genomes themselves), so
#             skani stops with "markers.bin not found in the folder", and GTDB-Tk
#             stops with it.
#             A NEWER release only WARNS, and the run goes on: GTDB-Tk's own check
#             says nothing about it, and whether GTDB-Tk 2.7.2 can use it is not
#             known. A file that cannot be read, has no VERSION_DATA line, or
#             names a release whose number cannot be read also only warns: only a
#             release known to be older stops the run.
# An EMPTY probe file is not read. It is the stub that the header of
# config/config_v2_test_examples.yaml makes for a dry run on a computer that does
# not hold the databases; no real copy has an empty version.json or metadata.txt.
#
# The two expected values change together with the tool pins: BAKTA_DB_MAJOR with
# workflow/envs/bakta.yaml, GTDBTK_DB_RELEASE with workflow/envs/gtdbtk.yaml. A new
# GTDB release also means rebuilding the AMRFinderPlus organism tables from it, and
# updating the version table in docs/getting-started/databases.md. The stop for an
# older GTDB release names GTDB-Tk 2.7.2, the version seen to fail on R226: with
# another GTDB-Tk, check that it still cannot use an older release, and change
# that message to match.
# This is start-up code, part of no rule, so adding or changing it re-runs no step.
BAKTA_DB_MAJOR = 6
GTDBTK_DB_RELEASE = "r232"


def _bakta_db_release_problem(folder):
    # Read the database version from Bakta's version.json and compare it with
    # BAKTA_DB_MAJOR.
    #   Takes in: the Bakta database folder (BAKTADB, just above, already checked
    #             to hold version.json).
    #   Does:     leaves an empty version.json (the dry-run stub) unread. Otherwise
    #             reads it as JSON, as Bakta does (check() in Bakta's db.py), and
    #             takes its "major" entry. JSON that is not a set of named entries
    #             (a list, say) counts as having no "major" entry.
    #   Produces: the [BacFlux] message that stops the run (the caller just below
    #             passes it to sys.exit) when the file cannot be opened, cannot be
    #             read as JSON, has no "major" entry, or gives another major
    #             version; None when the version fits, or for the empty stub.
    version_file = os.path.join(folder, "version.json")
    if os.path.getsize(version_file) == 0:
        return None
    where = f"[BacFlux] directories.bakta_db is '{folder}'"
    what_to_do = (
        f"Point it at a complete Bakta {BAKTA_DB_MAJOR}.x database (db/ or db-light/ in "
        f"Bakta's archive): docs/getting-started/databases.md gives the download "
        f"commands, and https://doi.org/10.5281/zenodo.4247253 lists every release."
    )
    try:
        with open(version_file, encoding="utf-8") as handle:
            version_info = json.load(handle)
    except OSError as error:
        # The file cannot be opened: no permission to read it, or a folder of that
        # name. Another database would not help here, so the message asks for a
        # look at the file itself instead of giving what_to_do.
        return (
            f"{where}, but its version.json cannot be opened ({error}). Bakta reads "
            f"the database version from that file and stops when it cannot: check "
            f"that it is a file you can read."
        )
    except ValueError as error:
        # The file opens, but it is not JSON, or not text at all (json's own error
        # and UnicodeDecodeError are both kinds of ValueError).
        return (
            f"{where}, but its version.json cannot be read as JSON ({error}). Bakta "
            f"reads the database version from that file and stops when it cannot. "
            f"{what_to_do}"
        )
    major = None
    if isinstance(version_info, dict):
        major = version_info.get("major")
    if major is None:
        return (
            f"{where}, but its version.json gives no database version (no \"major\" "
            f"entry). Bakta reads the database version from that file and stops "
            f"when it cannot. {what_to_do}"
        )
    if major != BAKTA_DB_MAJOR:
        # The version is shown with repr, so a version written as text, as in
        # "major": "6", appears in quotes ('6'), and the message adds that it is
        # text. It does not match because this check compares the entry with the
        # number BAKTA_DB_MAJOR; a real Bakta version.json gives a number there.
        shown_major = repr(major)
        if isinstance(major, str):
            shown_major = f"{shown_major} (text, not a number)"
        return (
            f"{where}, whose version.json gives database version {shown_major}, but "
            f"the Bakta that BacFlux installs (workflow/envs/bakta.yaml) needs "
            f"database version {BAKTA_DB_MAJOR}.x, and stops on any other when the "
            f"annotation step starts. {what_to_do}"
        )
    return None


def _gtdb_release_number(release):
    # The number in a GTDB release name, so that two releases can be put in order:
    # "r226" gives 226 and "r232" gives 232, so r226 is the older one. Releases
    # are compared by this number, never as text, because as text "r95" would come
    # after "r232". An upper-case R ("R226") is read the same way. GTDB-Tk orders
    # releases by the same number: it drops the r and reads the rest as a number
    # (_check_package_compatibility() in its main.py), but it drops only a
    # lower-case r, so a name with an upper-case R stops GTDB-Tk with a Python
    # error (ValueError). Real metadata.txt files use a lower-case r. An
    # upper-case "R232" is not taken for r232 here either: it gets the warning
    # for a release other than r232 (_gtdbtk_db_release_problem, just below).
    #   Takes in: a release name, as metadata.txt gives it after VERSION_DATA=
    #             (read by _gtdbtk_db_release_problem, just below), or
    #             GTDBTK_DB_RELEASE.
    #   Produces: the number, or None when the name is not an r followed by digits
    #             only ("release226", say). _gtdbtk_db_release_problem then treats
    #             that release as not known to be older, so it only warns.
    match = re.fullmatch(r"[rR]([0-9]+)", release)
    if match is None:
        return None
    return int(match.group(1))


def _gtdbtk_db_release_problem(folder):
    # Read the GTDB release from GTDB-Tk's metadata/metadata.txt and compare it
    # with GTDBTK_DB_RELEASE.
    #   Takes in: the GTDB-Tk release folder (GTDBTKDB, just above, already
    #             checked to hold metadata/metadata.txt).
    #   Does:     leaves an empty metadata.txt (the dry-run stub) unread.
    #             Otherwise reads the release the way GTDB-Tk 2.7.2 does
    #             (_read_metadata_file() in its config package): each line is
    #             stripped and split at "=", the text after VERSION_DATA= is the
    #             release, and a later VERSION_DATA line replaces an earlier one.
    #             errors="replace" turns a byte that is not text into a stand-in
    #             character instead of an error, as the file only needs to be
    #             searched for that one line. A release other than
    #             GTDBTK_DB_RELEASE is then put in order by its number
    #             (_gtdb_release_number, just above).
    #   Produces: a pair (message, stops):
    #             - for a release OLDER than GTDBTK_DB_RELEASE, the [BacFlux]
    #               message that stops the run, and stops = True;
    #             - for a newer release, a release whose number cannot be read, a
    #               file that cannot be read, or one without a VERSION_DATA line, a
    #               [BacFlux] WARNING line, and stops = False;
    #             - for the expected release, or the empty stub, (None, False).
    #             The caller just below stops the run, or prints the warning.
    metadata_file = os.path.join(folder, "metadata", "metadata.txt")
    if os.path.getsize(metadata_file) == 0:
        return None, False
    where = f"[BacFlux] WARNING directories.gtdbtk_db is '{folder}'"
    release = None
    try:
        with open(metadata_file, encoding="utf-8", errors="replace") as handle:
            for line in handle:
                parts = line.strip().split("=")
                if parts[0] == "VERSION_DATA" and len(parts) > 1:
                    release = parts[1]
    except OSError as error:
        warning = (
            f"{where}, but its metadata/metadata.txt cannot be read ({error}), so its "
            f"GTDB release cannot be compared with {GTDBTK_DB_RELEASE}, the one the "
            f"GTDB-Tk that BacFlux installs (workflow/envs/gtdbtk.yaml) is made for. "
            f"GTDB-Tk reads that file too: check that you can read it. The run goes on."
        )
        return warning, False
    if release is None:
        warning = (
            f"{where}, but its metadata/metadata.txt has no VERSION_DATA line, where "
            f"GTDB-Tk reads which GTDB release the folder holds, so the release cannot "
            f"be compared with {GTDBTK_DB_RELEASE}, the one the GTDB-Tk that BacFlux "
            f"installs (workflow/envs/gtdbtk.yaml) is made for. Check that the folder "
            f"is a complete GTDB-Tk release folder. The run goes on."
        )
        return warning, False
    if release == GTDBTK_DB_RELEASE:
        return None, False

    # Another release. Only one known to be OLDER than GTDBTK_DB_RELEASE stops the
    # run, because GTDB-Tk 2.7.2 fails on it at the taxonomy step (the comment
    # above GTDBTK_DB_RELEASE says why). A newer release, or a name whose number
    # cannot be read, only warns.
    found_number = _gtdb_release_number(release)
    expected_number = _gtdb_release_number(GTDBTK_DB_RELEASE)
    expected_folder = f"GTDB {GTDBTK_DB_RELEASE.upper()} release folder"
    if found_number is not None and found_number < expected_number:
        stop_message = (
            f"[BacFlux] directories.gtdbtk_db is '{folder}', whose metadata/metadata.txt "
            f"names the GTDB release '{release}', older than {GTDBTK_DB_RELEASE}. "
            f"GTDB-Tk 2.7.2, the version BacFlux installs (workflow/envs/gtdbtk.yaml), "
            f"fails on an older release at the taxonomy step (rule "
            f"taxonomic_assignment), which in the modes with reads comes after the "
            f"assembly. GTDB-Tk's first step compares each genome with the GTDB "
            f"representative genomes using a ready-made skani sketch (a compact "
            f"summary of those genomes, computed in advance: "
            f"skani/database/markers.bin and the files beside it), which the "
            f"{expected_folder} holds and older ones lack. Point directories.gtdbtk_db "
            f"at the {expected_folder}, the one holding metadata/, markers/ and "
            f"taxonomy/; docs/getting-started/databases.md gives the download commands."
        )
        return stop_message, True
    warning = (
        f"{where}, whose metadata/metadata.txt names the release '{release}', but "
        f"the GTDB-Tk that BacFlux installs (workflow/envs/gtdbtk.yaml) is made for "
        f"release {GTDBTK_DB_RELEASE}, and the tables the mobilome module uses to "
        f"choose the AMRFinderPlus organism were built from {GTDBTK_DB_RELEASE} too. "
        f"Point directories.gtdbtk_db at the {expected_folder}, unless you chose this "
        f"release on purpose. The run goes on."
    )
    return warning, False


# Run both checks once, while the workflow is read. A Bakta problem stops the run
# here (exit status 1), and so does a GTDB release older than GTDBTK_DB_RELEASE;
# any other GTDB-Tk problem is printed as a warning, and the run goes on.
_bakta_release_problem = _bakta_db_release_problem(BAKTADB)
if _bakta_release_problem is not None:
    sys.exit(_bakta_release_problem)
_gtdbtk_release_message, _gtdbtk_release_stops = _gtdbtk_db_release_problem(GTDBTKDB)
if _gtdbtk_release_stops:
    sys.exit(_gtdbtk_release_message)
if _gtdbtk_release_message is not None:
    print(_gtdbtk_release_message)

# CheckV's path is OPTIONAL — hence .get() rather than bracket access. Unlike the
# five required databases above, BacFlux can fetch this one itself, so naming a
# local copy is a choice rather than a requirement. The VirSorter2, antiSMASH,
# dbCAN and geNomad databases work the same way, just below, and so does CARD,
# which is read in section 7.
#
# Why it exists: the official CheckV database lives on portal.nersc.gov, which goes
# down often enough to cost real time, sometimes for a whole day, and a run that
# has to download the database fails until the host is back. Pointing this key
# at a copy you already hold on disk removes that dependency completely.
#
# When set, it takes PRECEDENCE over links.checkv_link and over CheckV's own
# downloader: nothing is fetched.
#
# BacFlux does NOT hand this path straight to CheckV, for two reasons found the
# hard way on a real shared database:
#
#   1. CheckV needs a DIAMOND index (genome_db/checkv_reps.dmnd) that the official
#      archive does not ship — it is built locally after unpacking. So whatever
#      index sits in a shared database was built by whichever DIAMOND that site
#      happened to have. DIAMOND's database format is versioned, and 2.0.4 cannot
#      run blastp against a format-1 index built by an older build: CheckV dies at
#      "[3/8] Running DIAMOND blastp search... DIAMOND task failed", AFTER the
#      contamination stage has already succeeded, which makes it look like a
#      CheckV bug rather than an index mismatch.
#   2. A shared database is typically NOT writable by the person running the
#      workflow (and must not be rewritten anyway — other people rely on it), so
#      "just rebuild the index in place" is not available.
#
# So rule checkv_db_local (70_phage.smk) builds a local VIEW instead: symlinks to
# the big read-only files, plus a DIAMOND index built by THIS workflow's own
# DIAMOND. Costs ~950 MB and a couple of minutes once per output directory, and
# makes the feature independent of who built the shared index, or with what.
# Your database is only ever read.
#
# Point it at the PARENT directory holding the versioned DB folder, i.e. the same
# shape BacFlux would have created itself:
#     /path/to/checkv/                 <- put THIS in the config
#         checkv-db-v1.5/
#             genome_db/  hmm_db/  README.txt
# A relative path is made absolute after its start-up checks, further below.
CHECKVDB = str((config["directories"].get("checkv_db") or "")).strip()

# ── Shared read-only databases (VS2, antiSMASH, dbCAN, CARD) ──
# Same motivation as CHECKVDB above, generalised: every one of these tools would
# otherwise re-download its (multi-GB) database into EVERY run's own output_dir,
# with no way to point at a copy already on disk. Unlike CheckV, none of these
# four has a CONFIRMED cross-build binary-format incompatibility (CheckV's
# DIAMOND index problem is described above; none of these four has shown the
# same failure so far), but the corresponding *_db_local rules still
# build any DIAMOND/HMM index locally rather than trust one built elsewhere,
# out of the same caution rather than a proven need. geNomad uses the same helper
# and adds two checks of its own — see the GENOMADDB block below.
#
# All four are FLAT directories (no CheckV-style versioned subfolder to
# auto-detect) — point each key at the directory the tool itself would have
# produced:
#   directories.vs2_db       → what `virsorter setup` writes (hmm/, group/, rbs/, Done_all_setup)
#   directories.antismash_db → what `download-antismash-databases` writes (clusterblast/, pfam/, ...)
#   directories.dbcan_db     → what the dbCAN tarball extracts to (dbCAN.hmm, CAZy.dmnd, ...) —
#                              must match the version in links.dbcan_link
#   directories.card_db      → what the CARD tarball extracts to (aro_index.tsv, nucleotide_fasta_protein_homolog_model.fasta, ...)
def _resolve_optional_db_dir(config_key, probe_relpath, hint):
    # Read an optional directories.<config_key> override and validate it at
    # parse time (a bad path should stop the run before any job starts, not
    # fail deep into a multi-hour run). probe_relpath is a file/subdir that can
    # only exist inside a real copy of this specific database, so a directory
    # that merely exists but holds the wrong thing is still caught. Returns ""
    # when the key is unset, which every caller below treats as "download it".
    path = str((config["directories"].get(config_key) or "")).strip()
    if not path:
        return ""
    if not os.path.isdir(path):
        sys.exit(f"[BacFlux] directories.{config_key} points at '{path}', which is not a directory. {hint}")
    if not os.path.exists(os.path.join(path, probe_relpath)):
        sys.exit(f"[BacFlux] directories.{config_key} is '{path}', but it has no '{probe_relpath}'. {hint}")
    return path


def _absolute_if_relative(path):
    # Turn a database path given relative to the launch folder into an absolute
    # one, against that same folder (Snakemake's working directory, where every
    # relative path in the config is read). Used for the databases whose
    # *_db_local rule links the files of your copy into BacFlux's own directory
    # with `ln -s`: antiSMASH, dbCAN, CARD, CheckV and Baktfold. A relative link
    # target is read from the folder the link sits in, not from the launch
    # folder, so with a relative path every link would point nowhere, and the
    # database would fail at its first use: for CheckV in the link rule's own
    # DIAMOND step, for the others only when the tool runs. An
    # absolute path, and "" (no copy given), come back unchanged, so a run that
    # already gave absolute paths sees the same commands and re-runs nothing.
    # The VirSorter2, geNomad and EcoFoldDB link rules make the path absolute in
    # their own shell commands (`cd ... && pwd`), so they do not need this, and
    # leaving their input as written keeps a run that gave them a relative path
    # from re-running.
    if path and not os.path.isabs(path):
        return os.path.abspath(path)
    return path


# Each local copy is checked, and announced, only in a run that reads it. A path
# that no step of the run opens must not stop the run: it may be left over from
# another project, or point at a copy that has since moved. So:
#   vs2_db       is read only when phage.caller is virsorter2 (section 1b), the
#                one caller whose rules use it (shared/70_phage.smk);
#   genomad_db   is read only when phage.caller is genomad, for the same reason
#                (further below);
#   card_db      is read only in the modes with short reads (illumina, hybrid),
#                the only ones with the CARD read-mapping leg. It is read in
#                section 7, beside links.card_link, because HAS_SHORT_READS, the
#                flag that says whether the mode has short reads, is set only in
#                section 3b, after this block;
#   antismash_db and dbcan_db are read in every run, because every mode
#                annotates with antiSMASH and dbCAN.
# In a run that does not read a copy, its name (VS2DB, GENOMADDB, CARDDB) stays
# "". No rule sees that "": the rules that would use the copy are not defined in
# such a run, and download_targets() (section 10) asks for each database only
# under the same condition.
VS2DB = ""
if PHAGE_CALLER == "virsorter2":
    VS2DB = _resolve_optional_db_dir(
        "vs2_db", "Done_all_setup",
        "Point it at the directory 'virsorter setup' produced (containing hmm/, group/, rbs/, Done_all_setup)."
    )
    if VS2DB:
        print(f"Using the local VirSorter2 database at '{VS2DB}'. Nothing will be downloaded.")

ANTISMASHDB = _absolute_if_relative(_resolve_optional_db_dir(
    "antismash_db", "clusterblast",
    "Point it at an antiSMASH --databases directory (containing clusterblast/, pfam/, ...)."
))
if ANTISMASHDB:
    print(f"Using the local antiSMASH database at '{ANTISMASHDB}'. Nothing will be downloaded.")

DBCANDB = _absolute_if_relative(_resolve_optional_db_dir(
    "dbcan_db", "dbCAN.hmm",
    "Point it at a dbCAN database directory matching the version in links.dbcan_link (containing dbCAN.hmm, CAZy.dmnd, ...)."
))
if DBCANDB:
    print(f"Using the local dbCAN database at '{DBCANDB}'. Nothing will be downloaded.")

# directories.card_db is read in section 7, beside links.card_link (see the
# list above VS2DB for why it waits until then).

# geNomad's database is served from portal.nersc.gov — the SAME host as CheckV's,
# which is unreachable often enough that BacFlux already ships a Zenodo mirror for
# CheckV. geNomad's downloader has no mirror option (the URL is hard-coded in the
# package), so when that host is down the ONLY way to run geNomad is to point at a
# copy you already hold. Hence this override matters more here than elsewhere.
#
# Read only when phage.caller is genomad (the list above VS2DB says why). With
# VirSorter2, GENOMADDB stays "", so the readability and schema checks below are
# skipped as well.
GENOMADDB = ""
if PHAGE_CALLER == "genomad":
    GENOMADDB = _resolve_optional_db_dir(
        "genomad_db", "version.txt",
        "Point it at the genomad_db directory 'genomad download-database' produced "
        "(containing version.txt, genomad_db.dbtype, genomad_marker_metadata.tsv, ...)."
    )
if GENOMADDB:
    # EXISTING is not enough for this one, because a shared database can be
    # PARTLY readable: individual files — version.txt, the hallmark annotation
    # tables, the genomad_integrase_db set — can be mode 0640, closed to anyone
    # outside the owner's group, while the big data files beside them are
    # world-readable. os.path.exists() returns True for a file you may stat but
    # not read, so the probe above passes and the run then dies minutes later,
    # first on PermissionError for version.txt, and after that on a buried
    # "Could not open data file …genomad_integrase_db.dbtype" from mmseqs.
    #
    # So check every file for real READ access, and name the offenders. This is
    # cheap (a few dozen files) and turns a confusing mid-run crash into one
    # line at startup that says exactly which files to fix.
    _genomad_unreadable = sorted(
        entry.name
        for entry in os.scandir(GENOMADDB)
        if entry.is_file() and not os.access(entry.path, os.R_OK)
    )
    if _genomad_unreadable:
        _shown = ", ".join(_genomad_unreadable[:6])
        _more = f" (and {len(_genomad_unreadable) - 6} more)" if len(_genomad_unreadable) > 6 else ""
        sys.exit(
            f"[BacFlux] directories.genomad_db is '{GENOMADDB}', but "
            f"{len(_genomad_unreadable)} file(s) in it are not readable by you: "
            f"{_shown}{_more}. geNomad needs all of them and would fail partway "
            f"through the run. Ask whoever owns that directory to make it readable "
            f"(chmod -R a+r), or point at a copy you own."
        )

    # A geNomad DATABASE is coupled to the geNomad RELEASE, and geNomad itself does
    # not check this: it reads version.txt only to print it, then parses
    # genomad_marker_metadata.tsv positionally, unpacking the LAST columns of each
    # row. An older database has one fewer trailing column, so every field shifts by
    # one and geNomad dies minutes into the run on
    #   ValueError: invalid literal for int() with base 10: '1398618at2'
    # — a marker accession being read as a hallmark count. Verified on
    # 2026-07-24 with database v1.7 against geNomad 1.12.0.
    #
    # The check is deliberately on the SCHEMA rather than on a version number: the
    # trailing PREVIOUS_MARKER_ACCESSION column is the actual thing whose absence
    # causes the crash, so testing for it is exact and needs no guessing about which
    # database version pairs with which release. If a future geNomad adds yet
    # another column, this check will pass and the crash will return — at which
    # point update the expected column here.
    _genomad_metadata = os.path.join(GENOMADDB, "genomad_marker_metadata.tsv")
    if os.path.exists(_genomad_metadata):
        with open(_genomad_metadata) as _fh:
            _genomad_columns = _fh.readline().rstrip("\n").split("\t")
        if "PREVIOUS_MARKER_ACCESSION" not in _genomad_columns:
            sys.exit(
                f"[BacFlux] directories.genomad_db is '{GENOMADDB}', but that database "
                f"is too old for the geNomad this workflow installs: its "
                f"genomad_marker_metadata.tsv has {len(_genomad_columns)} columns and "
                f"lacks PREVIOUS_MARKER_ACCESSION. geNomad would not notice and would "
                f"fail partway through with a confusing 'invalid literal for int()'. "
                f"Point at a database downloaded for a current geNomad release."
            )

    print(f"Using the local geNomad database at '{GENOMADDB}'. Nothing will be downloaded.")

# workflow.basedir is the absolute path of the workflow/ directory (independent
# of workdir). It anchors every helper-script path below and the on-disk
# rule-module lookup in section 10.
WORKFLOW_DIR = workflow.basedir

# Shared post-BlobTools helper: reads contig taxonomy assignments and decides
# which contigs are kept, discarded, or left untouched. Consumed by the shared
# select_contigs rule in every mode.
SELECT_TAXONOMY_SCRIPT = os.path.join(WORKFLOW_DIR, "scripts", "10_decontam", "select_contigs_by_taxonomy.py")

# Plasmid-concordance helper: joins Platon's plasmid calls and geNomad's plasmid
# calls into one confidence-tiered TSV. Stdlib-only Python; consumed by the
# plasmid_concordance rule in shared/60_plasmid.smk (run in the platon env, which
# already ships a Python — so this adds no dependency). It runs only when geNomad
# is the phage caller, since only then are there geNomad calls to join.
PLASMID_CONCORDANCE_SCRIPT = os.path.join(WORKFLOW_DIR, "scripts", "60_plasmid", "plasmid_concordance.py")

# CARD read-mapping report helper: joins the strict and relaxed BBMap coverage
# tables with CARD's own aro_index.tsv, so the AMR leg reports what kind of CARD
# entry each hit is (acquired determinant / efflux component / regulator /
# "resistance by absence") instead of one flat list. Stdlib-only Python, run by
# rule card_mapping_report in shared/50_amr.smk — in the PLATON env, not bbmap's:
# the bbmap env is Java-only and ships no Python interpreter, which is why the
# report is its own rule instead of two more lines of shell inside map_amr_db.
CARD_REPORT_SCRIPT = os.path.join(WORKFLOW_DIR, "scripts", "50_amr", "card_mapping_report.py")

# The two numbers that decide what the CARD read-mapping leg calls present.
#
#   0.76 — minimum READ identity, handed to BBMap as `minid=`. This is not a
#          choice so much as a disclosure: from v1 until v2.0.0 the rule passed
#          `idfilter=0.99`, which does not filter the primary alignment of a
#          properly-paired read (see the long note above rule map_amr_db in
#          shared/50_amr.smk), so every result the leg ever produced was screened
#          at BBMap's default of 0.76. Writing 0.76 here changes no output; it
#          stops the code claiming a stringency it never had. It is deliberately
#          not raised: at a real 0.99 the reads keep almost none of their
#          alignments, which would gut the one AMR leg immune to assembly collapse.
#
#   70%  — minimum fraction of the reference gene's LENGTH covered by reads.
#          Length coverage, not read count: a short conserved domain pulling in
#          reads is not a gene being present. THIS is where the leg's specificity
#          comes from, which is why the loose identity floor is tolerable.
#
# Globals rather than per-rule params so map_amr_db and card_mapping_report cannot
# disagree about what produced the numbers.
# (The legend leg of map_amr_db still writes 70 into its awk and its header text
# by hand. That shell block is preserved verbatim from v1 and is left alone on
# purpose; if CARD_MIN_COVERED ever changes, change it there too.)
CARD_MIN_IDENTITY = 0.76
CARD_MIN_COVERED  = 70

# Mobilome helper scripts (workflow/scripts/80_mobilome/). Each is stdlib-only Python,
# is invoked by a rule in shared/80_mobilome.smk, and is unit-tested outside
# Snakemake (`pytest workflow/scripts`) — see workflow/scripts/README.md.
# The att-site search, att_search.py, deliberately has no constant here: it is
# imported by conjscan_to_ice.py rather than run on its own, so no rule names it.
MOBILOME_SCRIPTS_DIR   = os.path.join(WORKFLOW_DIR, "scripts", "80_mobilome")
ORGANISM_SCRIPT        = os.path.join(MOBILOME_SCRIPTS_DIR, "gtdb_amrfinder_organism.py")
ISESCAN_TABLE_SCRIPT   = os.path.join(MOBILOME_SCRIPTS_DIR, "isescan_to_table.py")
COLOCALISE_SCRIPT      = os.path.join(MOBILOME_SCRIPTS_DIR, "colocalise.py")
CONJSCAN_ICE_SCRIPT    = os.path.join(MOBILOME_SCRIPTS_DIR, "conjscan_to_ice.py")
# Named REPLICONS_MOBILOME_SCRIPT, not REPLICONS_SCRIPT: the latter already
# exists for the Bakta --replicons table in the long-read modes, and the two do
# entirely different jobs.
REPLICONS_MOBILOME_SCRIPT = os.path.join(MOBILOME_SCRIPTS_DIR, "platon_replicons.py")
NAME_TRANSPOSONS_SCRIPT   = os.path.join(MOBILOME_SCRIPTS_DIR, "name_transposons.py")
NAME_ICE_SCRIPT           = os.path.join(MOBILOME_SCRIPTS_DIR, "name_ice_elements.py")
ISOSDB_COPY_SCRIPT        = os.path.join(MOBILOME_SCRIPTS_DIR, "isosdb_copy_number.py")

# Trait-profile helpers (opt-in, traits.run; the layer itself is described in
# section 5b). trait_profile.py turns one sample's evidence (Bakta's names, the
# EcoFoldDB structure hits and, when baktfold.run is on, Baktfold's names) into
# trait calls, and reports antiSMASH's region types beside them; rule
# trait_profile in shared/40_annotation.smk runs it. The two tables beside it
# hold the trait logic as data: trait_rules_v1.tsv says which genes each trait
# needs, trait_genes_v1.tsv how each gene is recognised. The rule takes both
# tables as inputs, so editing one re-makes the calls.
# traits_summary.py, run by rule traits_summary in shared/90_report.smk, sets
# every sample's calls side by side. Both scripts are stdlib-only Python, tested
# outside Snakemake (`pytest workflow/scripts`).
TRAIT_PROFILE_SCRIPT  = os.path.join(WORKFLOW_DIR, "scripts", "40_annotation", "trait_profile.py")
TRAIT_RULES_TSV       = os.path.join(WORKFLOW_DIR, "scripts", "40_annotation", "trait_rules_v1.tsv")
TRAIT_GENES_TSV       = os.path.join(WORKFLOW_DIR, "scripts", "40_annotation", "trait_genes_v1.tsv")
TRAITS_SUMMARY_SCRIPT = os.path.join(WORKFLOW_DIR, "scripts", "90_report", "traits_summary.py")
# The per-strain Excel workbooks (rules amr_workbook and traits_workbook in
# shared/90_report.smk). final_reports.py reads results earlier stages wrote and
# makes no new gene call; it runs in envs/report.yaml, which brings XlsxWriter.
FINAL_REPORT_SCRIPT   = os.path.join(WORKFLOW_DIR, "scripts", "90_report", "final_reports.py")
# The two helpers rule multiqc runs before MultiQC itself: the tool versions of
# the Software Versions section, and the References section of the report.
MULTIQC_VERSIONS_SCRIPT  = os.path.join(WORKFLOW_DIR, "scripts", "90_report", "multiqc_versions.py")
MULTIQC_CITATIONS_SCRIPT = os.path.join(WORKFLOW_DIR, "scripts", "90_report", "multiqc_citations.py")

# ONT adapter trimming (shared/05_ont_adapters.smk, long-read modes) and the adapter
# screen of the finished genome (shared/20_qc.smk, every mode). find_ont_adapter.py
# works out, from the reads, what fastplong removes, and later counts what is left;
# section 8 also loads it to check a sequence written in parameters.<mode>.ont_adapter.
# adapter_screen.py writes the files the screen's BLAST search reads and turns its hits
# into adapter loci. Both are stdlib-only Python, tested outside Snakemake.
ONT_ADAPTER_SCRIPT    = os.path.join(WORKFLOW_DIR, "scripts", "05_ont_adapters", "find_ont_adapter.py")
ADAPTER_SCREEN_SCRIPT = os.path.join(WORKFLOW_DIR, "scripts", "20_qc", "adapter_screen.py")
# The adapter sequences shipped with BacFlux (workflow/data/adapters/README.md names the
# source of each): ONT's adapters and its 96 native and 96 rapid barcodes, from ONT's
# Chemistry Technical Document, and the PacBio and MGI adapters of NCBI UniVec.
# ONT_BARCODE_LIST, the first of them, also goes to rule find_ont_adapter, which names
# the barcodes it finds in the reads from it. Illumina's adapters are not shipped (their
# sequences are copyright Illumina, Inc.): rule univec_illumina downloads them.
ONT_BARCODE_LIST   = os.path.join(WORKFLOW_DIR, "data", "adapters", "ont_chtd.fasta")
ADAPTER_LIST_FILES = [
    ONT_BARCODE_LIST,
    os.path.join(WORKFLOW_DIR, "data", "adapters", "univec_pacbio_mgi.fasta"),
]

# The helper that records how a run ended. No rule runs it: the onsuccess and
# onerror handlers at the end of workflow/Snakefile load it as a module when the
# run ends, and it adds one row to RUN_OUTCOME_TSV (section 4) and prints one line.
# Stdlib-only Python, tested outside Snakemake (`pytest workflow/scripts`).
RUN_OUTCOME_SCRIPT = os.path.join(WORKFLOW_DIR, "scripts", "run_outcome", "run_outcome.py")


# ──────────────────── 3a. Resource accessors ───────────────────
# Single source of truth for compute limits. .get with a default means a config
# that omits a key still parses (nanopore/contigs configs legitimately omit
# ram_gb, since only SPAdes and the JVM tools actually consume large RAM).
_resources = config.get("resources", {}) or {}


def _whole_number(key, default):
    # Read resources.<key> as a whole number of 1 or more. A missing or blank key
    # takes the default. Anything else (2.5, "abc", true, 0) stops the run with a
    # [BacFlux] message instead of being silently truncated or misread. A bare
    # on/off is caught first, so its message says how YAML read it (section 0).
    value = _resources.get(key)
    if value is None:
        value = default
    _stop_on_yaml_bool_number(f"resources.{key}", value, "a whole number, 1 or more")
    text = str(value).strip()
    if isinstance(value, bool) or not text.isdigit() or int(text) < 1:
        sys.exit(f"[BacFlux] resources.{key} must be a whole number, 1 or more (got: {value!r}).")
    return int(text)


CPUS = _whole_number("threads", 16)
RAM = _whole_number("ram_gb", 64)
RUNTIME_HOURS = _whole_number("runtime_hours", 24)

# What a long or memory-hungry step asks a cluster scheduler for. Under a cluster
# executor, Snakemake passes mem_mb as the job's memory (Slurm --mem) and runtime
# as its time limit in minutes (Slurm -t). A rule that declares neither asks for
# nothing and gets the scheduler's defaults, often far too little for an
# assembler or GTDB-Tk, unless the user passes --default-resources. A single
# computer ignores runtime, and uses mem_mb only when the launch line passes
# --resources mem_mb=N. Snakemake does not compare resources when deciding what
# to re-run, so these two requests never cause a re-run by themselves.
# ram_gb also reaches the BBMap rules another way: they pass min(ram_gb, 32) as
# a parameter, and a changed parameter re-runs them -- in the short-read modes,
# with the read trimming and everything after it, because their reads are temp.
HEAVY_MEM_MB = RAM * 1024                  # MB, the unit of mem_mb
LONG_RUNTIME_MINUTES = RUNTIME_HOURS * 60  # minutes, the unit of runtime

# Qualimap's Java heap (the most memory Java may use), in GB, and the job that
# holds it, in MB. Java needs some memory beyond its heap, so the heap stays 4 GB
# below the job: a 60 GB heap in a 64 GB job at the default ram_gb, and at most a
# 64 GB heap in a 68 GB job.
QUALIMAP_HEAP_GB = max(1, min(RAM - 4, 64))
QUALIMAP_JOB_MB = min(QUALIMAP_HEAP_GB + 4, RAM) * 1024


def capped_cpus(n):
    # Cap a rule's thread request at n. Some tools stop scaling (or misbehave)
    # past a certain thread count; rules call capped_cpus(N) instead of spelling
    # out min(CPUS, N) in dozens of places.
    return min(CPUS, n)


# Which NCBI BLAST database in directories.blast_db the contamination screen
# searches: rules blast_contigs and blast_final_contigs (10_decontam.smk) run
# blastn -db <blast_db>/<nt_version>, so this is the name of a database whose
# files sit directly in blast_db, not the name of a subfolder. Centralised here
# (was read inline in blast_contigs) with a safe default so a config that omits
# it still parses. A bare off/no/false would otherwise become core_nt without a
# word, and on/yes/true a database named "True", so a boolean stops the run
# (section 0).
_nt_version_raw = (config.get("parameters", {}) or {}).get("nt_version")
_stop_on_yaml_bool(
    "parameters.nt_version", _nt_version_raw,
    "the name of a BLAST database in directories.blast_db, such as core_nt or nt_prok",
)
NT_VERSION = str(_nt_version_raw or "core_nt").strip()

# Does blast_db hold the database NT_VERSION names? BLAST opens
# <blast_db>/<nt_version> through one of two files: <nt_version>.nal, the list of
# volumes of a database split into volumes (NCBI's core_nt is, in about 80 of
# them), or <nt_version>.nin, the index of a database in one volume. With neither
# there, blastn stops with "No alias or index file found", but only when the
# contamination screen starts, which in the modes with reads is after the
# assembly. The usual cause is a database downloaded into a subfolder
# (blast_db/core_nt/core_nt.nal) instead of directly into blast_db. So the run
# stops here instead, before any job, with a message naming both files and the
# folder. The files are only looked for, not opened, so for a dry run on a
# computer without the database an empty <nt_version>.nal is enough (the header
# of config/config_v2_test_examples.yaml shows the stub commands).
# Takes in: BLASTDB (section 2, already checked to exist and hold nodes.dmp) and
#           NT_VERSION (just above).
# Produces: nothing; it stops the run or lets it go on. Start-up code, part of no
#           rule, so adding or changing it re-runs no step.
_blast_volume_list = os.path.join(BLASTDB, NT_VERSION + ".nal")
_blast_one_volume_index = os.path.join(BLASTDB, NT_VERSION + ".nin")
if not os.path.exists(_blast_volume_list) and not os.path.exists(_blast_one_volume_index):
    sys.exit(
        f"[BacFlux] directories.blast_db is '{BLASTDB}', but it holds no BLAST database "
        f"named '{NT_VERSION}' (parameters.nt_version): neither {NT_VERSION}.nal nor "
        f"{NT_VERSION}.nin is there. The contamination screen runs BLAST on "
        f"'{os.path.join(BLASTDB, NT_VERSION)}', so the database files must sit directly "
        f"in that folder, beside nodes.dmp and names.dmp, not in a subfolder. Move them "
        f"there, or set parameters.nt_version to the name of the database the folder "
        f"holds (core_nt or nt_prok)."
    )


# ────────────────── 3b. Mode-capability flags ──────────────────
# These booleans — not the mode name — drive every downstream gate, so the
# intent reads plainly ("this leg needs short reads") rather than enumerating
# modes at each call site.
IS_HYBRID       = MODE == "hybrid"
HAS_SHORT_READS = MODE in ("illumina", "hybrid")   # phix removal, fastp, SPAdes, CARD read-mapping leg
HAS_LONG_READS  = MODE in ("nanopore", "hybrid")   # filtlong, NanoPlot, Flye, Medaka, dnaapler
HAS_READS       = MODE != "contigs"                # anything populating 01.reads/ at all


# ────────── 4. Shared stage layout + assembly hand-off ─────────
# In v1 the shared downstream stages landed at different numbers per mode
# (taxonomy was 03/04/09 depending on how many front-end stages preceded it).
# v2 groups ALL tech-specific front-end work under two fixed parents (01.reads,
# 02.assembly) so every shared stage below has the same number in every mode.
# Every constant is now an ABSOLUTE path (built off OUT, section 2) rather than
# relative-under-workdir. Rules reference these constants and append their own
# "/{sample}/..." — no rule hard-codes a stage number or the output root.
DIR_READS      = OUT + "/01.reads"       # read QC + filtering; sub-dirs illumina/ , ont/  (empty in contigs mode)
DIR_ASSEMBLY   = OUT + "/02.assembly"    # assembly, polishing, reorientation, decontamination, assembly QC
DIR_TAXONOMY   = OUT + "/03.taxonomy"    # GTDB-Tk
DIR_ANNOTATION = OUT + "/04.annotation"  # bakta/ , eggnog/ , antismash/ , dbcan/ ; opt-in baktfold/ , traits/
DIR_AMR        = OUT + "/05.amr"         # abricate/ , mapping/  (mapping only in short-read modes)
DIR_PLASMIDS   = OUT + "/06.plasmids"    # platon + geNomad concordance
DIR_PHAGES     = OUT + "/07.phages"      # geNomad|virsorter2 caller + checkv
DIR_MOBILOME   = OUT + "/08.mobilome"    # mobilome module, only when config.mobilome.run

# ── Mobilome module paths (08.mobilome), used only when config.mobilome.run ──
# The module answers one question per sample: for each AMR gene, is it sitting in
# a mobile genetic element, and how transferable is that element? See
# docs/mobilome/index.md and rules/shared/80_mobilome.smk.
#
# The per-sample DELIVERABLE is a FILE (the mobility table), not a directory. That
# is deliberate and matches every other stage's terminal product: a directory()
# output is deleted before its rule re-runs, so making the stage's headline
# product a directory would put every other file anyone dropped in there at risk.
MOBILOME_DIR             = DIR_MOBILOME + "/{sample}"
AMRFINDER_TSV            = MOBILOME_DIR + "/{sample}_amrfinderplus.tsv"
AMRFINDER_MUTATIONS      = MOBILOME_DIR + "/{sample}_amrfinderplus_mutations.tsv"
AMRFINDER_ORGANISM       = MOBILOME_DIR + "/{sample}_amrfinder_organism.txt"
AMRFINDER_ORGANISM_AUDIT = MOBILOME_DIR + "/{sample}_amrfinder_organism_audit.tsv"
CONTIG_LENGTHS           = MOBILOME_DIR + "/{sample}_contig_lengths.tsv"
ISESCAN_DIR              = MOBILOME_DIR + "/isescan"          # a DIRECTORY (rule isescan)
IS_TABLE                 = MOBILOME_DIR + "/{sample}_is_elements.tsv"
IS_SUMMARY               = MOBILOME_DIR + "/{sample}_is_summary.tsv"
IS_AUDIT                 = MOBILOME_DIR + "/{sample}_is_discarded.tsv"
CONJSCAN_DIR             = MOBILOME_DIR + "/conjscan"         # a DIRECTORY (rule conjscan)
# The CONJscan model package is fetched ONCE and shared by every sample, so it
# lives beside the per-sample directories rather than inside one of them.
CONJSCAN_MODELS_DIR      = DIR_MOBILOME + "/conjscan_models"   # a DIRECTORY (rule conjscan_models)
# ICE / IME candidates derived from the CONJscan hits. This is the SECOND source
# of mobile elements (insertion sequences are the first); both are fed to the
# co-localisation step, which accepts --is-table more than once.
ICE_TABLE                = MOBILOME_DIR + "/{sample}_ice_candidates.tsv"
ICE_AUDIT                = MOBILOME_DIR + "/{sample}_ice_discarded.tsv"
# THIRD source of mobile elements: curated transposons and integrons named by
# BLAST against TnCentral. This is what makes ladder tier 4 ("inside a NAMED unit
# transposon or integron") reachable at all — colocalise.py has always known how
# to award it, but until this layer existed nothing produced an element of the
# right type. On the ATCC BAA-2146 positive control it puts blaCTX-M-15 at tier 4,
# inside TnEcp1.1 (docs/mobilome/validation.md). Fetched once and shared by every
# sample, like the CONJscan models.
TNCENTRAL_DB_DIR         = DIR_MOBILOME + "/tncentral_db"       # a DIRECTORY (rule tncentral_db)
TNCENTRAL_FASTA          = TNCENTRAL_DB_DIR + "/tncentral.fa"
TNCENTRAL_BLAST_DB       = TNCENTRAL_DB_DIR + "/tncentral_v5"   # a PREFIX, not a file
TNCENTRAL_BLAST_HITS     = MOBILOME_DIR + "/{sample}_tncentral_blast.tsv"
NAMED_ELEMENTS_TABLE     = MOBILOME_DIR + "/{sample}_named_elements.tsv"
NAMED_ELEMENTS_AUDIT     = MOBILOME_DIR + "/{sample}_named_elements_discarded.tsv"
# ICEberg names the ICE/IME candidates CONJscan found. It does NOT add elements:
# conjscan_to_ice.py decides what is an ICE, and this only says which one.
ICEBERG_DB_DIR           = DIR_MOBILOME + "/iceberg_db"          # a DIRECTORY (rule iceberg_db)
ICEBERG_BLAST_DB         = ICEBERG_DB_DIR + "/iceberg_v5"        # a PREFIX, not a file
ICEBERG_BLAST_HITS       = MOBILOME_DIR + "/{sample}_iceberg_blast.tsv"
ICE_TABLE_NAMED          = MOBILOME_DIR + "/{sample}_ice_candidates_named.tsv"
ICE_NAMING_AUDIT         = MOBILOME_DIR + "/{sample}_ice_naming.tsv"
# The read-based IS copy-number leg. Reads are immune to assembly
# collapse, so they can say how many IS copies the assembly LOST — which turns the
# module's standing "the located IS count is a floor" warning into a number.
# Short-read modes only: there is nothing to map otherwise.
ISOSDB_DB_DIR            = DIR_MOBILOME + "/isosdb_db"          # a DIRECTORY (rule isosdb_db)
ISOSDB_FASTA             = ISOSDB_DB_DIR + "/ISOSDB.V3.fna"
ISOSDB_FAMILY_MAP        = ISOSDB_DB_DIR + "/IS_fam_annot.txt"
ISOSDB_COVSTATS          = MOBILOME_DIR + "/{sample}_isosdb_covstats.tsv"
ASSEMBLY_COVSTATS        = MOBILOME_DIR + "/{sample}_assembly_covstats.tsv"
IS_COPY_NUMBER           = MOBILOME_DIR + "/{sample}_is_copy_number.tsv"
IS_COPY_NUMBER_AUDIT     = MOBILOME_DIR + "/{sample}_is_copy_number_audit.tsv"
MOBILOME_REPLICONS       = MOBILOME_DIR + "/{sample}_replicon_calls.tsv"
MOBILITY_TABLE           = MOBILOME_DIR + "/{sample}_amr_mobility.tsv"   # THE deliverable
MOBILITY_AUDIT           = MOBILOME_DIR + "/{sample}_amr_mobility_audit.tsv"

# The last two numbered stages, continuing the list started above; the mobilome
# paths sit in between because they are all built off DIR_MOBILOME.
DIR_REPORT     = OUT + "/09.report"      # multiqc

# 10.workbooks — the per-strain Excel workbooks: {sample}_amr.xlsx in every run,
# and {sample}_traits.xlsx with traits.run. They gather results of several
# stages, so they come last. Each workbook is declared as a FILE output, never
# the folder as a directory() output: Snakemake deletes a directory() output
# before its rule runs again, which would remove every other strain's workbook
# whenever one is made again.
DIR_WORKBOOKS   = OUT + "/10.workbooks"
AMR_WORKBOOK    = DIR_WORKBOOKS + "/{sample}_amr.xlsx"
TRAITS_WORKBOOK = DIR_WORKBOOKS + "/{sample}_traits.xlsx"

# Cross-cutting output locations, sitting alongside the numbered stages rather
# than inside any one of them. Needed as of this file (not before): v1's rules
# wrote their logs as bare relative strings (e.g. "logs/foo_{sample}.log"),
# which only landed under output_dir because workdir: put the process there.
# Now that workdir: is gone (see section 2), every rule must build these
# explicitly off an absolute root, or a log would silently land wherever the
# user happened to launch from instead of next to the run's actual output.
LOGS       = OUT + "/logs"        # one log per rule and sample (one per rule for the once-per-run rules)
BENCHMARKS = LOGS + "/benchmarks" # the time and memory each tool step used (see below)

# How each run ended: one row per start of Snakemake that ran jobs (when it
# ended, success, failure or stopped, the failed jobs and their logs). No rule
# makes it: the end-of-run handlers at the bottom of workflow/Snakefile add the
# row, so Snakemake never plans it as a job.
RUN_OUTCOME_TSV = LOGS + "/run_outcome.tsv"

# The benchmark files: how much time and memory each tool step needed.
# Every rule that runs a tool once per sample with several threads names one,
# and so does filter_long_reads: Filtlong runs on one thread, but it holds a
# score for every read in memory, and with short-read guidance (hybrid) also the
# k-mers of the Illumina reads, so it can need several GB. That covers the
# assemblers, the polishers, every read mapping, the BLAST searches, CheckM,
# QUAST and Qualimap, GTDB-Tk, Bakta, eggNOG-mapper, antiSMASH, dbCAN, Baktfold,
# the trait profile's structure steps, Platon, the phage callers and CheckV, and
# the mobilome tools. Left out: the once-per-run database downloads and set-ups,
# whose time is mostly the network's, and the other single-thread steps:
# BacFlux's own scripts, the BlobTools tables, the index builds, ABRicate, the
# adapter search and the Medaka model check. docs/reference/output.md lists the
# rules on both sides.
# Each of those rules names its file with Snakemake's `benchmark:` directive,
# right after its log: BENCHMARKS + "/<rule>_{sample}.tsv", named after the rule
# (not after its log, whose name is sometimes shortened), so that a rule's file
# is easy to find. miscellaneous/test_benchmark_files.py checks that every such
# rule has one, named this way.
# Snakemake watches the job while it runs and, once the job has worked, writes
# the file: a small tab-separated table with a header line and one line of
# measurements. Among them are the wall-clock time (columns s and h:m:s), the
# peak memory (max_rss, in MB of 1024 x 1024 bytes) and the CPU time (cpu_time,
# in seconds); docs/reference/output.md lists every column.
# What they are for: the memory and time each step really needed is what a
# computer, or the memory and time a cluster job asks for (section 3a), must be
# sized for, and few tools print it themselves. Nothing in the workflow reads
# the files. Points to know:
#   * Snakemake adds up the memory of every program the job starts, but it looks
#     only every 30 seconds (every half second during the first 15 seconds), so a
#     peak shorter than that can be missed.
#   * A job that fails writes no file. When a job that worked before fails on a
#     re-run, its older file stays.
#   * The BLAST rules show a peak about as large as the BLAST database (about
#     225 GiB for core_nt). BLAST maps the database files into its memory and
#     reads them through, and Linux counts every mapped page it has read as
#     BLAST's resident memory. Those pages are page cache: memory in which Linux
#     keeps files that programs have read, and which it can free at any moment
#     and read from disk again. BLAST's own memory is about 2 GB.
#     docs/reference/running.md ("Memory") says what this means on a cluster.
#   * Adding the directive to a rule re-runs nothing that has already finished:
#     Snakemake checks only the files that later steps read, and nothing reads
#     these (tested with Snakemake 9.27.1).

# The ONE canonical assembly hand-off. Every mode's front end ends by writing this
# exact file, and every rule in 03.* – 08.* consumes ONLY this file, so the
# downstream half never needs to know which front end (or assembler) produced
# it. Built from DIR_ASSEMBLY so the stage number lives in exactly one place.
FINAL_CONTIGS = DIR_ASSEMBLY + "/{sample}/contigs_final.fasta"

# Two files the decontamination selector (select_contigs, in shared/10_decontam.smk)
# writes next to its other outputs under 02.assembly/{sample}/contaminants/.
#
# COMPOSITION: each genus's share of the assembly, one line per genus, e.g.
#     Bacillus: bp 0.97  contigs 0.90
# the share of the base pairs and the share of the contigs BLAST assigned to that
# genus, over EVERY contig in the BlobTools table, kept or dropped. Written for
# people to read; no rule takes it as input.
#
# KEPT_GENUS: one line naming the genus that holds most of the KEPT contigs,
# counted the same way as the auto vote (parameters.decontamination.auto_vote), or
# an empty file when no kept contig has a genus. Read by rule annotation in
# shared/40_annotation.smk, which gives it to Bakta as the organism name. Defined
# here once so that the producer and the consumer can never use different paths.
COMPOSITION = DIR_ASSEMBLY + "/{sample}/contaminants/{sample}_composition.txt"
KEPT_GENUS = DIR_ASSEMBLY + "/{sample}/contaminants/{sample}_kept_genus.txt"

# Shared antiSMASH reference-database directory: downloaded once by
# secondary_metabolites_db and read by every per-sample secondary_metabolites_
# analysis run. Single-sourced here (like DBCAN_DB_DIR) so the download rule's
# output and the analysis rule's input reference the exact same path.
ANTISMASH_DB_DIR = DIR_ANNOTATION + "/antismash/databases"

# ── Plasmid (06) + phage (07) stage paths ──
# When the user OPTS IN to geNomad (PHAGE_CALLER == "genomad"), ONE end-to-end run
# per sample (defined in shared/70_phage.smk) produces BOTH the virus calls
# (→ CheckV) AND the plasmid calls (→ the Platon/geNomad concordance). On the
# default (virsorter2) geNomad does not run at all, and the geNomad constants below
# are simply never referenced by any active rule. 60_plasmid.smk and 70_phage.smk
# consume the files below ONLY through these constants — the same anti-drift,
# single-source rule as FINAL_CONTIGS/COMPOSITION: no rule re-derives a path.
#
# GENOMAD_PREFIX is the basename of FINAL_CONTIGS with the .fasta stripped, i.e.
# the fixed literal "contigs_final". BOTH geNomad and Platon name every output
# file after their input's basename, so this one constant names both tools'
# per-sample outputs (hence the deliberately generic reuse in 60_plasmid.smk).
# Derived rather than typed out so it cannot drift if FINAL_CONTIGS is ever
# renamed — safe because the {sample} token lives in the directory part of that
# path, not in the basename.
GENOMAD_PREFIX = os.path.splitext(os.path.basename(FINAL_CONTIGS))[0]   # "contigs_final"

# geNomad — shared virus+plasmid caller (rule genomad_end_to_end, 70_phage.smk).
GENOMAD_DB_DIR          = DIR_PHAGES + "/genomad_db"            # produced by rule genomad_db
GENOMAD_DIR             = DIR_PHAGES + "/genomad/{sample}"      # produced by rule genomad_end_to_end (a DIRECTORY)
GENOMAD_VIRUS_FASTA     = GENOMAD_DIR + "/" + GENOMAD_PREFIX + "_summary/" + GENOMAD_PREFIX + "_virus.fna"
GENOMAD_VIRUS_SUMMARY   = GENOMAD_DIR + "/" + GENOMAD_PREFIX + "_summary/" + GENOMAD_PREFIX + "_virus_summary.tsv"   # read by the workbooks
GENOMAD_PLASMID_SUMMARY = GENOMAD_DIR + "/" + GENOMAD_PREFIX + "_summary/" + GENOMAD_PREFIX + "_plasmid_summary.tsv"

# VirSorter2 — the default virus caller, and the only one that runs unless
# config.phage.caller is set to genomad.
VS2_DB_DIR = DIR_PHAGES + "/vs2_db"                             # produced by rule virsorter2_db
VS2_DIR    = DIR_PHAGES + "/virsorter/{sample}"                 # produced by rule viral_identification_virsorter2 (a DIRECTORY)
VS2_BOUNDARY = VS2_DIR + "/final-viral-boundary.tsv"            # each region's ends on its contig, read by the workbooks

# CheckV — completeness/contamination QC of whichever caller's virus calls.
# ALWAYS this path: "the CheckV database this run uses". Exactly one of two
# mutually exclusive rules in 70_phage.smk produces it —
#   * checkv_db       downloads a database into it (no directories.checkv_db), or
#   * checkv_db_local builds a symlink VIEW of the user's own database into it.
# viral_quality consumes this one name either way and resolves the versioned
# sub-folder at runtime, so nothing downstream knows or cares which it got.
CHECKV_DB_DIR = DIR_PHAGES + "/checkv_db"

# Platon — primary plasmid caller (rule plasmid_search, 60_plasmid.smk). v2 moves
# Platon's output into a platon/ sub-dir (v1 wrote it straight into {sample}/) so
# the concordance TSV can sit as a clean SIBLING — otherwise two rules would write
# inside one rule's directory() output, which Snakemake forbids.
PLATON_DIR          = DIR_PLASMIDS + "/{sample}/platon"                             # a DIRECTORY (rule plasmid_search)
PLATON_TABLE        = PLATON_DIR + "/" + GENOMAD_PREFIX + ".tsv"                    # Platon per-plasmid table (contigs_final.tsv)
PLATON_CHROMOSOME   = PLATON_DIR + "/" + GENOMAD_PREFIX + ".chromosome.fasta"       # Platon chromosome contigs
PLATON_VERIFIED     = PLATON_DIR + "/verified_plasmids.txt"                         # kept v1 BLAST-text check (supplementary)
PLASMID_CONCORDANCE = DIR_PLASMIDS + "/{sample}/{sample}_plasmid_concordance.tsv"   # built only with geNomad (rule plasmid_concordance)

# Cross-stage input contract (same single-source idea as COMPOSITION): the
# contamination-screen BLAST table. WRITTEN by blast_contigs in
# shared/10_decontam.smk, READ by plasmid_search's supplementary "does the nt hit
# say plasmid?" check. CONTRACT: this file must be BLAST outfmt 6 whose LAST
# column is the subject title (stitle), because the check greps that title for
# the word "plasmid" (v1's blast_contigs already emits exactly this outfmt — keep
# it). The screen runs on the DRAFT assembly (DRAFT_CONTIGS, below).
#
# HYBRID CAVEAT — read PLASMID_BLASTOUT below before touching this: in hybrid mode
# the decontamination screen runs on the ILLUMINA draft while Platon runs on the
# delivered ONT genome. The two assemblies have completely different contig names
# (SPAdes NODE_… vs Flye contig_…), so the plasmid check CANNOT use this file in
# hybrid — it uses PLASMID_BLASTOUT instead.
BLASTOUT = DIR_ASSEMBLY + "/{sample}/contaminants/{sample}_blastout"


# ────────── 4b. Decontamination, read and QC hand-offs ─────────
# Everything below is a PATH (or a tiny parse-time derivation of one). No rule
# logic lives here: the decontamination module (shared/10_decontam.smk), the QC
# module (shared/20_qc.smk), taxonomy (shared/30_taxonomy.smk), the CARD leg in
# shared/50_amr.smk and the report (shared/90_report.smk) all reference these
# names. Same anti-drift pattern as FINAL_CONTIGS and COMPOSITION: the file is
# named ONCE.
#
# "Front-end contract" below marks the paths a mode's FRONT END owes the rest of
# the workflow: it must declare that exact string as the `output:` of whichever
# rule it chooses. The front ends are the rule files in rules/illumina,
# rules/nanopore, rules/hybrid and rules/contigs; the shared rules read these
# paths without needing to know which mode wrote them.

# ── Where the contamination screen keeps its working files ──
# This is the same directory COMPOSITION and BLASTOUT already live in; naming it
# once keeps every file below from spelling out the stage path again.
DECONTAM_DIR = DIR_ASSEMBLY + "/{sample}/contaminants"

# Read alignment used ONLY to give BlobTools a coverage track (temp; deleted once
# BlobTools and Qualimap are done with it).
#
# LANDMINE: BlobTools names its coverage file after the BAM's BASENAME, so
# BLOB_COV is DERIVED from DECONTAM_BAM rather than typed out again. Renaming the
# BAM would otherwise silently break blob_json's declared `cov` output. Keeping
# the v1 basename ({sample}_map.bam) in every mode is deliberate for the same
# reason.
DECONTAM_BAM = DECONTAM_DIR + "/{sample}_map.bam"

# BlobTools writes <prefix>.blobDB.json (create) and <prefix>.blob.blobDB.table.txt
# (view), so both rules pass a PREFIX and we derive the real filenames from it.
BLOB_PREFIX       = DECONTAM_DIR + "/blob"
BLOB_JSON         = BLOB_PREFIX + ".blobDB.json"                                  # temp
BLOB_COV          = BLOB_PREFIX + "." + os.path.basename(DECONTAM_BAM) + ".cov"   # temp
BLOB_TABLE_PREFIX = DECONTAM_DIR + "/bestscore"
BLOB_TABLE        = BLOB_TABLE_PREFIX + ".blob.blobDB.table.txt"

# Selector outputs other than COMPOSITION. CONTIG_DECISIONS keeps its v1 name (no
# {sample} prefix): it is the per-contig audit trail that CONTRIBUTING.md asks of
# every filtering step, and other tooling looks for it by that exact name.
CONTIG_LIST      = DECONTAM_DIR + "/contigs.list"
CONTIG_DECISIONS = DECONTAM_DIR + "/contig_taxonomy_decisions.tsv"

# ── The two per-mode assembly hand-offs (front-end contract) ──
# DRAFT_CONTIGS    — what goes INTO the contamination screen (BLAST + BlobTools +
#                    selector). The mode's front end declares this exact string as
#                    an output.
# DECONTAM_CONTIGS — what the selector WRITES. In illumina/contigs decontamination
#                    is the last assembly step, so this IS the canonical
#                    FINAL_CONTIGS. In nanopore/hybrid it is an intermediate and
#                    the front end produces FINAL_CONTIGS later (Medaka in
#                    nanopore; the ONT+Polypolish genome in hybrid).
#
# This split is why select_contigs must not hard-code FINAL_CONTIGS on its output
# side: doing so would create a cycle in nanopore (select → final → Medaka →
# select). Verified acyclic in all four modes with the values below.
#
# NOTE on the short-read paths: contigs_filt.fasta sits directly under
# 02.assembly/{sample}/, NOT inside the spades/ sub-directory. The assembler
# declares directory(SPADES_DIR) as an output, and Snakemake wipes a directory()
# output before re-running its rule — so a filtered file placed inside spades/
# would be destroyed by any re-run of the assembler.
if MODE == "illumina":
    DRAFT_CONTIGS    = DIR_ASSEMBLY + "/{sample}/contigs_filt.fasta"
    DECONTAM_CONTIGS = FINAL_CONTIGS                       # decontam IS the last assembly step
elif MODE == "hybrid":
    DRAFT_CONTIGS    = DIR_ASSEMBLY + "/{sample}/contigs_filt.fasta"          # the ILLUMINA draft
    DECONTAM_CONTIGS = DECONTAM_DIR + "/contigs_sel.fasta"                    # Snippy reference + QC comparator
elif MODE == "nanopore":
    DRAFT_CONTIGS    = DIR_ASSEMBLY + "/{sample}/fix_start/{sample}_fixed.fasta"
    DECONTAM_CONTIGS = DECONTAM_DIR + "/assembly_decontam.fasta"              # → MEDAKA_INPUT (section 8)
else:  # contigs
    DRAFT_CONTIGS    = DIR_ASSEMBLY + "/{sample}/contigs_filt.fasta"
    DECONTAM_CONTIGS = FINAL_CONTIGS                       # decontam IS the last assembly step

# ── Which BLAST table the plasmid check greps ──
# plasmid_search looks each Platon-called contig up in a BLAST table BY CONTIG ID
# (`grep -m 1 -F "$contig"`). That only works if the table was computed over the
# SAME contig set Platon reported on. Whether it was depends on whether anything
# between the contamination screen and the delivered genome can change contig
# names — so we gate on that STRUCTURAL fact, not on a mode name:
#
#   illumina / contigs — the screen runs on the draft and the selector's output IS
#       FINAL_CONTIGS (a subset with identical names). Reuse BLASTOUT: no cost.
#   nanopore — the screen runs on the pre-Medaka fix_start assembly, but Platon
#       runs on the post-Medaka consensus. Nothing guarantees Medaka preserves
#       headers.
#   hybrid  — the screen runs on the ILLUMINA draft (SPAdes NODE_… names) while
#       Platon runs on the delivered ONT genome (Flye contig_… names). These can
#       NEVER match.
#
# In the latter two, reusing BLASTOUT would make `grep` match nothing and EVERY
# plasmid would come back "not verified by BLAST search" — silently, with no error.
# So both long-read modes get a second blastn over FINAL_CONTIGS (v1 BacFluxL+ did
# exactly this inside its own plasmid_search; v2 keeps it in 10_decontam, rule
# blast_final_contigs, so the blastn command text lives in one place).
# Consumed by plasmid_search in shared/60_plasmid.smk and, in hybrid mode, by
# blob_json_final (shared/10_decontam.smk), the screen of the delivered genome.
NEEDS_FINAL_BLAST = HAS_LONG_READS
PLASMID_BLASTOUT = (DECONTAM_DIR + "/{sample}_final_blastout") if NEEDS_FINAL_BLAST else BLASTOUT

# ── Contaminant screen of the DELIVERED long-read genome (hybrid) ──
# Hybrid screens the Illumina SPAdes draft; the genome it delivers comes from the
# ONT side (Flye -> dnaapler -> Medaka -> Polypolish) and was never screened. That
# was defensible while filtlong scored every long read against the decontaminated
# short reads, which removed contaminant reads before Flye ever saw them. With
# parameters.hybrid.short_read_guidance defaulting to false, nothing does that any
# more, so the delivered assembly is screened here instead.
#
# The expensive half is already paid: blast_final_contigs megablasts FINAL_CONTIGS
# against nt for plasmid_search, and PLASMID_BLASTOUT carries the same 15 columns
# BlobTools reads. Only a coverage track and the BlobTools join are added.
#
# The screen is a CHECK, not a filter: every contig gets an audited verdict and
# FINAL_CONTIGS is never changed, whatever long_read_mode says. The mode only
# decides the verdicts. Default is "off" (every contig "keep"): on a 2-5 contig
# long-read assembly a wrong verdict concerns a whole replicon rather than a
# fragment, and BlobTools finds outliers in a cloud of contigs -- with three, there
# is no cloud. auto/include/exclude show what that policy would remove.
LONGREAD_SCREEN = MODE == "hybrid"
_dec = (config.get("parameters", {}) or {}).get("decontamination", {}) or {}
_lrm = _dec.get("long_read_mode", "off")
# YAML 1.1 reads a bare off/no/false as a BOOLEAN (section 0), so
# `long_read_mode: off` arrives here as False. Read it as the "off" the user wrote,
# exactly as parameters.decontamination.mode does in _decontam_settings (section
# 5b). True names no mode: a bare on/yes/true could mean auto, include or exclude,
# so it stops the run, again exactly as mode does, rather than picking one.
if _lrm is False:
    _lrm = "off"
_stop_on_yaml_bool(
    "parameters.decontamination.long_read_mode", _lrm, "off, auto, include or exclude"
)
# A key left blank (`long_read_mode:` with nothing after it, which YAML reads as
# None, "no value") or set to "" names no policy, so it gets the default "off".
# That is what `or "off"` does here, and it is the same `or default_mode` that
# mode uses, so a blank value means "use the default" for both keys.
LONGREAD_SCREEN_MODE = str(_lrm or "off").strip().lower()
if LONGREAD_SCREEN_MODE not in {"auto", "include", "exclude", "off"}:
    raise WorkflowError(
        f"[BacFlux] parameters.decontamination.long_read_mode is "
        f"'{LONGREAD_SCREEN_MODE}', which is not one of: off, auto, include, exclude."
    )

FINAL_BAM        = DECONTAM_DIR + "/{sample}_final_map.bam"
FINAL_BLOB_PREFIX = DECONTAM_DIR + "/blob_final"
FINAL_BLOB_JSON  = FINAL_BLOB_PREFIX + ".blobDB.json"
FINAL_BLOB_COV   = FINAL_BLOB_PREFIX + "." + os.path.basename(FINAL_BAM) + ".cov"
# blobtools view writes "<--out>.<json name minus .json>.table.txt", so the table
# prefix is a plain name and the JSON's own stem is what gets appended. Mirrors
# BLOB_TABLE_PREFIX / BLOB_TABLE above; passing a prefix that already ends in the
# stem appends it twice.
FINAL_BLOB_TABLE_PREFIX = DECONTAM_DIR + "/bestscore_final"
FINAL_BLOB_TABLE = FINAL_BLOB_TABLE_PREFIX + ".blob_final.blobDB.table.txt"
FINAL_TAXO_DECISIONS = DECONTAM_DIR + "/{sample}_final_contig_taxonomy_decisions.tsv"

# ── Read hand-offs (front-end contract) ──
# Gated exactly like the Flye/Medaka block in section 8, so referencing TRIM_R1 in
# nanopore mode raises a clean NameError instead of silently building a path no
# rule will ever produce. Each mode's front end declares these strings as the
# `output:` of its fastp / filtlong / NanoPlot rules.
if HAS_SHORT_READS:
    # fastp-trimmed pairs. Consumed by the assembler, by map_contigs in
    # 10_decontam and by the CARD read-mapping leg in 50_amr. v1 wrote them to one
    # shared path in BOTH short-read modes, so one constant is faithful. The front
    # end declares them temp(); Snakemake keeps them until the last consumer is done.
    TRIM_R1 = DIR_READS + "/{sample}/illumina/{sample}_trim_R1.fastq"
    TRIM_R2 = DIR_READS + "/{sample}/illumina/{sample}_trim_R2.fastq"
    # fastp's JSON report — MultiQC input only.
    FASTP_JSON = DIR_READS + "/{sample}/illumina/{sample}_fastp.json"

if HAS_LONG_READS:
    # filtlong-filtered ONT reads: assembled by Flye and mapped back onto the
    # draft by map_contigs in 10_decontam.
    FILT_LONG = DIR_READS + "/{sample}/ont/{sample}_filt.fastq"
    # NanoPlot read-QC directories, before and after filtering — MultiQC inputs.
    NANOPLOT_RAW_DIR  = DIR_READS + "/{sample}/ont/raw_qc"
    NANOPLOT_FILT_DIR = DIR_READS + "/{sample}/ont/filt_qc"
    # ONT adapter and barcode trimming (shared/05_ont_adapters.smk), unless
    # parameters.<mode>.ont_adapter is off (section 8). Rule find_ont_adapter reads the
    # raw reads and writes the first four files; rule trim_ont_adapters writes the
    # trimmed reads (temporary; Filtlong reads them, see FILTLONG_INPUT after sample
    # discovery in section 9) and fastplong's two reports; rule check_ont_trimming
    # counts what is left in the
    # reads Filtlong kept. Everything but the trimmed reads sits in adapters/, a folder
    # MultiQC is never pointed at: its fastp module would read fastplong's JSON as a
    # fastp run.
    ONT_ADAPTER_DIR       = DIR_READS + "/{sample}/ont/adapters"
    ONT_ADAPTER_SCAN      = ONT_ADAPTER_DIR + "/{sample}_adapter_scan.tsv"        # reads with adapter or barcode, per 10,000 reads
    ONT_ADAPTER_CHOICE    = ONT_ADAPTER_DIR + "/{sample}_adapter_choice.tsv"      # the decision and the numbers behind it
    ONT_FASTPLONG_OPTIONS = ONT_ADAPTER_DIR + "/{sample}_fastplong_options.txt"   # one line: -s <sequence> ..., or -A
    ONT_ADAPTER_SEQUENCE  = ONT_ADAPTER_DIR + "/{sample}_adapter_sequence.fasta"  # what is trimmed, both orientations; may be empty
    FASTPLONG_JSON        = ONT_ADAPTER_DIR + "/{sample}_fastplong.json"          # fastplong's numbers
    FASTPLONG_HTML        = ONT_ADAPTER_DIR + "/{sample}_fastplong.html"          # the same, as a page for people
    ONT_ADAPTER_CHECK     = ONT_ADAPTER_DIR + "/{sample}_adapter_check.tsv"       # reads still carrying adapter or barcode
    TRIMMED_LONG          = DIR_READS + "/{sample}/ont/{sample}_trimmed.fastq.gz" # fastplong output (temporary)

# ── Front-end working paths (front-end contract) ──
# Every file each mode's front end creates on the way from raw input to
# DRAFT_CONTIGS / FINAL_CONTIGS. They are named HERE, not inside the front-end
# modules, for two reasons: (a) shared code consumes some of them —
# shared/15_replicons.smk reads FLYE_INFO and DNAAPLER_SUMMARY, and
# shared/40_annotation.smk reads BAKTA_REPLICONS; and (b) the illumina and hybrid
# front ends duplicate the same SPAdes rules, so a single definition means the
# two copies can drift on flags but never on paths.
#
# Gated exactly like the read hand-offs above: referencing FLYE_DIR in illumina
# mode raises a clean NameError instead of silently building a path no rule will
# ever produce.

if HAS_SHORT_READS:
    # fastp's HTML report — the human-readable twin of FASTP_JSON (which is the
    # one MultiQC reads). Written by trim_adapters; nothing downstream consumes it.
    FASTP_HTML = DIR_READS + "/{sample}/illumina/{sample}_fastp.html"

    # PhiX control genome + its Bowtie2 index. No {sample} in these paths: both
    # are made ONCE per output folder, shared by every sample, and KEPT (neither
    # is temp()), so a sample added to the folder later is screened against the
    # same index and the finished samples do not re-run.
    PHIX_DIR        = DIR_READS + "/phix"
    PHIX_FASTA      = PHIX_DIR + "/phix.fna.gz"
    PHIX_BT2_PREFIX = PHIX_DIR + "/phix"

    # SPAdes working directory and its raw output.
    #
    # DELIBERATELY NOT derived from DRAFT_CONTIGS (for example with
    # os.path.dirname(DRAFT_CONTIGS) as an anti-drift trick). That only works
    # if DRAFT_CONTIGS lives INSIDE this directory — and that nesting is
    # a data-loss bug: illumina_assembly declares directory(SPADES_DIR) as an
    # output, and Snakemake removes a directory() output before re-running its
    # rule, so any re-run of the assembler would silently delete DRAFT_CONTIGS,
    # the hand-off the whole contamination screen keys on.
    #
    # DRAFT_CONTIGS therefore sits one level up, beside the assembler directory
    # rather than within it (the same place contigs mode already puts it), and
    # these two are spelled out independently.
    SPADES_DIR     = DIR_ASSEMBLY + "/{sample}/spades"
    SPADES_CONTIGS = SPADES_DIR + "/contigs.fasta"

if HAS_LONG_READS:
    # Flye. assembly.fasta and assembly_info.txt are Flye's own names; the ignore
    # list is ours, built by an awk pass in the same rule (contigs Flye did NOT
    # call circular, which dnaapler must not rotate).
    FLYE_DIR         = DIR_ASSEMBLY + "/{sample}/flye"
    FLYE_CONTIGS     = FLYE_DIR + "/assembly.fasta"
    FLYE_INFO        = FLYE_DIR + "/assembly_info.txt"       # → shared/15_replicons.smk (topology)
    FLYE_IGNORE_LIST = FLYE_DIR + "/ignore_list.txt"

    # dnaapler (replicon reorientation). DNAAPLER_REORIENTED is dnaapler's own
    # output; DNAAPLER_FIXED is that file with headers trimmed to one token and
    # sequences linearised, and in NANOPORE mode it is also DRAFT_CONTIGS (see the
    # assert below). DNAAPLER_SUMMARY is new in v2 as a declared output: v1 wrote
    # it and never used it, but its Gene_Reoriented / Coverage /
    # Identity_Percentage columns are what shared/15_replicons.smk turns into the
    # Bakta replicon type.
    DNAAPLER_DIR        = DIR_ASSEMBLY + "/{sample}/fix_start"
    DNAAPLER_REORIENTED = DNAAPLER_DIR + "/{sample}_reoriented.fasta"
    DNAAPLER_FIXED      = DNAAPLER_DIR + "/{sample}_fixed.fasta"
    DNAAPLER_SUMMARY    = DNAAPLER_DIR + "/{sample}_all_reorientation_summary.tsv"

    # Medaka (ONT consensus polishing). consensus.fasta is Medaka's own name.
    MEDAKA_DIR       = DIR_ASSEMBLY + "/{sample}/medaka"
    MEDAKA_CONSENSUS = MEDAKA_DIR + "/consensus.fasta"

    # The Bakta --replicons table and its audit trail, both written by
    # build_replicons in shared/15_replicons.smk. They live next to the assembly
    # because they describe it.
    BAKTA_REPLICONS       = DIR_ASSEMBLY + "/{sample}/{sample}_replicons.tsv"
    BAKTA_REPLICONS_AUDIT = DIR_ASSEMBLY + "/{sample}/{sample}_replicons_audit.tsv"
    REPLICONS_SCRIPT      = os.path.join(WORKFLOW_DIR, "scripts", "15_replicons", "build_bakta_replicons.py")

    # The nanopore screen runs on the reoriented, header-trimmed assembly, so those
    # two names must be the SAME file. No setting can make them differ: both are
    # built from DIR_ASSEMBLY and fixed text, so only an edit to the code can.
    # Asserted rather than assumed. Without the assert, an edit to either line runs
    # silently whenever another rule makes the new path (rule fix_start also writes
    # {sample}_reoriented.fasta, before the headers are trimmed, and Flye writes
    # assembly.fasta), and the screen then reads an assembly that skipped a step;
    # otherwise the run stops with a missing-input error that does not say why.
    # The assert stops the run at start-up and names both paths.
    if MODE == "nanopore":
        assert DNAAPLER_FIXED == DRAFT_CONTIGS, (
            "nanopore: DNAAPLER_FIXED and DRAFT_CONTIGS must be the same path "
            f"({DNAAPLER_FIXED!r} vs {DRAFT_CONTIGS!r})"
        )

    # The remaining long-read wiring constants — MEDAKA_INPUT, FINALIZE_SOURCE and
    # POLISH_INPUT — are defined at the END of section 8, because two of them
    # depend on USE_MEDAKA, which is only resolved there.

if IS_HYBRID:
    # The decontaminated Illumina pairs: the reads that mapped as proper pairs to
    # the CLEAN Illumina assembly. Kept (not temp) exactly as in v1 — they have
    # standalone value, and deleting them would force SPAdes and the whole screen
    # to re-run just to re-polish with Polypolish.
    SEL_R1 = DIR_READS + "/{sample}/illumina/{sample}_sel_R1.fastq"
    SEL_R2 = DIR_READS + "/{sample}/illumina/{sample}_sel_R2.fastq"
    # Polypolish working directory (its files are declared individually as temp();
    # the directory itself is deliberately NOT a declared output — see the house
    # rule in rules/hybrid/50_polish.smk).
    POLYPOLISH_DIR = DIR_ASSEMBLY + "/{sample}/polypolish"
    # Snippy star comparison of every ONT stage against the Illumina assembly.
    SNPS_DIR     = DIR_ASSEMBLY + "/{sample}/snps"
    SNPS_SUMMARY = SNPS_DIR + "/SNPs_summary.txt"

# Bakta --replicons wiring. Mode-INDEPENDENT (rule annotation in
# shared/40_annotation.smk is one rule shared by all four modes), but it has to be
# defined AFTER BAKTA_REPLICONS above, not next to FINAL_CONTIGS, or the name
# would not exist yet in the long-read modes.
#
# In illumina/contigs mode this is an EMPTY LIST, which Snakemake renders as an
# empty string in the shell — so the annotation rule's `[ -s "{input.replicons}" ]`
# test is simply false and no --replicons flag is added. One static shell text,
# valid in all four modes, no duplicated rule body and no DAG edge where there is
# no producer.
BAKTA_REPLICON_INPUT = [BAKTA_REPLICONS] if HAS_LONG_READS else []

# ── Assembly QC + taxonomy paths (shared/20_qc.smk, shared/30_taxonomy.smk) ──
# Everything genome-QC-ish lives under one 02.assembly/{sample}/eval/ parent.
QC_GENOMES_DIR   = DIR_ASSEMBLY + "/{sample}/eval/genomes"                    # temp staging dir (see QC_GENOMES)
QC_GENOME_TABLE  = DIR_ASSEMBLY + "/{sample}/eval/{sample}_qc_genomes.tsv"    # kept: which genome is which
QUAST_DIR        = DIR_ASSEMBLY + "/{sample}/eval/quast"
CHECKM_DIR       = DIR_ASSEMBLY + "/{sample}/eval/checkm"
# The {sample}_ prefix is a deliberate rename from v1's bare checkm_stats.tsv. The
# MultiQC staging loop used to recover the sample with `basename $checkm_dir`;
# under the shared stage layout (…/{sample}/eval/checkm) that basename is now the
# literal "checkm", so the sample name has to be carried by the FILE name instead.
CHECKM_STATS     = CHECKM_DIR + "/{sample}_checkm_stats.tsv"
CHECKM_LINEAGE   = CHECKM_DIR + "/lineage.ms"                                 # name chosen by CheckM itself
QUALIMAP_DIR     = DIR_ASSEMBLY + "/{sample}/eval/qualimap"
GTDBTK_DIR       = DIR_TAXONOMY + "/{sample}"

# The adapter screen of the finished genome (shared/20_qc.smk), in every mode. Rule
# univec_illumina fetches the Illumina adapter records of NCBI's UniVec ONCE per output
# folder into 02.assembly/adapter_lists/ (kept, shared by every sample, like the PhiX
# genome in 01.reads/phix/). Per sample, rule adapter_search_input writes the adapters
# searched for (ADAPTER_QUERY, kept) and the genome with its circular contigs extended
# across their start (ADAPTER_SUBJECT, temporary); rule blast_adapters writes BLAST's
# hits; rule screen_adapters writes the adapter loci, with a reason for each, and the
# sample's row of the MultiQC Adapters table.
UNIVEC_ILLUMINA    = DIR_ASSEMBLY + "/adapter_lists/univec_illumina.fasta"   # UniVec's Illumina records
UNIVEC_PROVENANCE  = DIR_ASSEMBLY + "/adapter_lists/PROVENANCE.txt"          # address, date, checksum, record count
ADAPTER_SCREEN_DIR = DIR_ASSEMBLY + "/{sample}/eval/adapter_screen"
ADAPTER_QUERY      = ADAPTER_SCREEN_DIR + "/{sample}_adapter_query.fasta"     # every adapter searched for
ADAPTER_SUBJECT    = ADAPTER_SCREEN_DIR + "/{sample}_search_contigs.fasta"    # the genome as searched (temporary)
ADAPTER_BLAST      = ADAPTER_SCREEN_DIR + "/{sample}_adapter_blast.tsv"       # every BLAST hit
ADAPTER_SCREEN     = ADAPTER_SCREEN_DIR + "/{sample}_adapter_loci.tsv"        # the loci, counted or not, with reasons
ADAPTER_SCREEN_MQC = ADAPTER_SCREEN_DIR + "/{sample}_adapter_screen_mqc.tsv"  # one row for the MultiQC Adapters table

# ── Which genomes get QC'd and classified, and what each one is called ──
# Three of the four modes deliver ONE genome per sample. Hybrid delivers the
# ONT+Polypolish genome but ALSO keeps the decontaminated Illumina draft, and v1
# BacFluxL+ ran CheckM and GTDB-Tk over both so the two could be compared. This
# list is the single source for: the staged FASTA names, the QUAST assembly
# labels, the CheckM bin ids, the GTDB-Tk bin ids, the MultiQC relabel keys and
# the primary/comparator role column. In v1 the "_illumina"/"_ont" suffixes were
# spelled out by hand in three places hundreds of lines apart.
#
#   suffix — appended to the sample name to build the staged FASTA name, which is
#            what CheckM / GTDB-Tk / QUAST then use as the bin id
#   path   — the {sample}-templated assembly to stage
#   role   — "primary" (the delivered genome) or "comparator" (kept for contrast)
#   label  — technology tag used in the MultiQC report ("" = no tag needed)
QcGenome = namedtuple("QcGenome", "suffix path role label")

if IS_HYBRID:
    QC_GENOMES = [
        QcGenome("_illumina", DECONTAM_CONTIGS, "comparator", "Illumina"),
        QcGenome("_ont",      FINAL_CONTIGS,    "primary",    "ONT"),
    ]
else:
    QC_GENOMES = [QcGenome("", FINAL_CONTIGS, "primary", "")]


def qc_genome_fastas(wildcards):
    # Input function for stage_qc_genomes: this sample's 1 (or, in hybrid, 2)
    # assemblies. An input FUNCTION is needed because the number of files varies
    # by mode, which a plain templated string cannot express.
    return [genome.path.format(sample=wildcards.sample) for genome in QC_GENOMES]


def qc_stage_commands(wildcards):
    # One `cp` line per genome: source assembly → staged FASTA named after its
    # bin id. Generated at parse time so the literal commands show up in the dry
    # run and in the log, instead of a loop over two hidden bash arrays.
    dest = QC_GENOMES_DIR.format(sample=wildcards.sample)
    lines = []
    for genome in QC_GENOMES:
        src = genome.path.format(sample=wildcards.sample)
        lines.append(f"cp {src} {dest}/{wildcards.sample}{genome.suffix}.fasta")
    return "\n".join(lines)


def qc_genome_table_text(wildcards):
    # The complete text of QC_GENOME_TABLE (header + one row per genome), built
    # from the same QC_GENOMES list. The rule drops it into a quoted heredoc, so
    # the tabs and newlines below are the literal file content — no shell quoting
    # or printf format strings to get wrong. Answers, per sample and in writing,
    # "which of these two hybrid rows is the delivered genome?".
    rows = ["bin_id\trole\ttechnology\tsource_path"]
    for genome in QC_GENOMES:
        bin_id = f"{wildcards.sample}{genome.suffix}"
        technology = genome.label or "NA"
        source = genome.path.format(sample=wildcards.sample)
        rows.append(f"{bin_id}\t{genome.role}\t{technology}\t{source}")
    return "\n".join(rows)


def _relabel_awk(kind):
    # awk body that rewrites a CheckM / GTDB-Tk bin id into its MultiQC report
    # label. `kind` is "completeness" or "taxonomy". Simple modes emit one match
    # on the bare sample name; hybrid emits one per technology, using the SAME
    # suffixes stage_qc_genomes copied the FASTAs under — one source of truth for
    # both halves, which is what v1 lacked.
    #
    # The two match rules deliberately do NOT use `next`, and the report rule
    # appends a bare `{ print }` after them, so a row matching neither key still
    # passes through unchanged (v1 behaviour).
    #
    # BRACES: the text below is a params VALUE, and Snakemake formats only the
    # shell TEMPLATE — substituted values are never re-scanned for placeholders.
    # So these awk braces are SINGLE, the opposite of the {{ }} doubling required
    # for awk written directly in a shell: block. Getting this backwards produces
    # silently corrupted output rather than an error.
    lines = []
    for genome in QC_GENOMES:
        label = (kind + " " + genome.label).strip()
        key = f'sample "{genome.suffix}"' if genome.suffix else "sample"
        lines.append(f'$1 == {key} {{ $1 = "{label} | " sample }}')
    return "\n".join(lines)


CHECKM_RELABEL_AWK = _relabel_awk("completeness")
GTDBTK_RELABEL_AWK = _relabel_awk("taxonomy")

# ── CARD read-mapping leg (shared/50_amr.smk, short-read modes only) ──
# The tarball is a SIBLING of the extracted-database directory, not a file inside
# it: the house rule (see 40_annotation.smk) is never to nest one declared output
# inside another rule's directory() output. The tarball is temp(); the extracted
# database is KEPT, like the PhiX genome and index, so it is fetched once per output
# folder. Only the two PATHS are set here. The download URL, CARD_LINK, and the
# local copy, CARDDB, are resolved in section 7 below, because that is where the
# check "a short-read config must name links.card_link, or a copy of CARD in
# directories.card_db" belongs.
CARD_TARBALL = DIR_AMR + "/card.tar.bz2"
CARD_DB_DIR  = DIR_AMR + "/card_db"

# dbCAN reference database directory + sentinel are defined in section 7, once
# the download link has been resolved — the version folder name is derived from
# the link so the two can never disagree (see DBCAN_DB_ID there).


# ───────────────────── 5a. Shared constants ────────────────────
# ABRicate is run once per database in this list; AMR_summary reads the same
# list. Defined ONCE here (v1 hard-coded it in both rules, in all four repos)
# and both rules are driven by expand(..., db=DATABASES).
# Four of the databases ABRicate ships, each maintained and curated:
#   card, ncbi, resfinder : antimicrobial-resistance genes (CARD; NCBI's
#                           Reference Gene Catalog, the one AMRFinderPlus uses;
#                           ResFinder's acquired resistance genes);
#   vfdb                  : virulence factors (VFDB's core set of verified ones).
# Three resistance databases meet EFSA's guidance on whole-genome sequencing, which
# asks for at least two maintained, curated ones. ABRicate's other databases are
# left out: ARG-ANNOT and the E. coli sets have not been updated since 2016-2019,
# and MEGARes is compiled largely from CARD, ResFinder, NCBI and ARG-ANNOT and is
# built for sorting reads from metagenomes, so it repeats what the three run here find.
DATABASES = ["card", "ncbi", "resfinder", "vfdb"]
DATABASE_PATTERN = "|".join(DATABASES)
# ABRicate's version and its list of databases (abricate --list), written once per
# run by rule abricate_databases (shared/50_amr.smk) and shown in the AMR workbook,
# because a resistance-gene result is reported together with the database it was
# found in and the ABRicate release that carried that database. The list's DATE
# column is the day ABRicate's copy of each database was indexed for BLAST, the
# same for every database of one ABRicate package; it is not the database's own
# version or release date.
ABRICATE_DATABASES_TSV = DIR_AMR + "/abricate/abricate_databases.tsv"

# Sample names become filenames, locus tags, wildcards and report labels. These
# characters break paths or make wildcard matching ambiguous, so a sample whose
# name contains any of them is rejected. Underscore is intentionally ALLOWED — it
# is common in real sample names and inside the {sample} token of {sample}_R1 —
# matching the hybrid v1 behaviour (the other three v1 workflows used to reject
# it; that stricter rule is dropped in v2). Characters outside plain ASCII (ü, or
# a Greek letter) are refused as well, by _check_sample_names (section 9): Bakta
# refuses some of them in the locus-tag prefix the name becomes (a letter such as
# ü or α, a numeral such as ²), and the check refuses all of them, to keep the
# rule plain.
BAD_CHARS = set("*#@%^/! ?&:;|<>")

# Small awk programs shared by several front-end rules. Kept here as raw strings
# so the fragile one-liners are written once and referenced as `awk {NAME:q}`
# (the :q lets Snakemake quote them safely for the shell).
#   FASTA_LIN_CMD   — turn a wrapped multi-line FASTA into one line per record.
#   FASTA_SEL_CMD   — keep SPAdes contigs with coverage >=2.0 and length >=500
#                     (fields 6 and 4 of the "_"-split SPAdes header).
#   FASTA_HEAD_CMD  — trim a FASTA header down to its first whitespace token.
#   IGNORE_LIST_CMD — from a Flye assembly_info.txt, list contigs NOT flagged
#                     circular (column 4 != "Y"); dnaapler skips reorienting them.
FASTA_LIN_CMD   = r"""{if(NR==1) {printf "%s\n", $0} else {if(/^>/) {printf "\n%s\n", $0} else {printf $0}}}"""
FASTA_SEL_CMD   = r"""{if(/^>/ && $6>=2.0 && $4>=500) {printf "%s\n", $0; getline; print}}"""
FASTA_HEAD_CMD  = r"""BEGIN{FS=" "} /^>/{print $1; next} {print}"""
IGNORE_LIST_CMD = r"""BEGIN{FS="[[:space:]]+"} NR>1 && $4!="Y" {print $1}"""


# ───────────────────────── 5b. Helpers ─────────────────────────
# Two kinds of thing live here. First, the plain helper functions: each was
# byte-identical (or trivially different) across the four v1 Snakefiles and is
# deduplicated here, behaviour preserved exactly. Second, the config-driven module
# gates — mobilome, long-read QC, Baktfold, the trait profile, eggNOG --dbmem —
# which sit in this section rather than up in section 2 with the rest of the
# config parsing because they need _config_bool, defined a few functions below.

def bakta_locus_tag(sample):
    # Bakta needs a short, safe locus-tag prefix. Derive it from the sample name
    # by keeping alphanumerics plus _ . - and replacing anything else with "_"
    # (one for one), then truncating to 24 characters. Runs when rule annotation
    # builds params.locus_tag. The tag is never empty: sample discovery (section 9)
    # never yields an empty name. The name holds only ASCII characters, because
    # _check_sample_names (section 9) stops the run on any other, so the letters
    # and digits kept are ASCII ones, which Bakta accepts. The user's visible
    # sample name is unchanged.
    tag = "".join(char if char.isalnum() or char in "_.-" else "_" for char in str(sample))
    return tag[:24]


def _as_decontam_text(value):
    # The decontamination selector script expects plain text on the command line.
    # YAML may hand us None, a scalar, or a list — normalise all three:
    #   None            → ""            (nothing set)
    #   list/tuple/set  → "A;B;C"       (semicolon-joined, blanks dropped)
    #   anything else   → its stripped string form
    #
    # There is deliberately no dict branch. Three decontamination fields
    # (include_genera_by_sample, exclude_genera_file, sample_overrides) are FILE
    # PATHS that the selector opens on disk, so they must arrive as scalar paths.
    # A YAML mapping ({}) would stringify to "{}" and the selector would try to
    # open a file literally named "{}". The config schema keeps those three as
    # null/scalar paths precisely to avoid that.
    if value is None:
        return ""
    if isinstance(value, (list, tuple, set)):
        return ";".join(str(item).strip() for item in value if str(item).strip())
    return str(value).strip()


def _config_bool(key, value, default=False):
    # Read one ON/OFF key from the config.
    #   Takes in: the key's full name for the message (e.g. "mobilome.run"), its
    #             value as Snakemake loaded it from the config (None when the key
    #             is missing or left blank), and the value to use in that case.
    #   Does:     true, yes, on and 1 mean on; false, no, off and 0 mean off, in
    #             any mix of capitals. YAML already turns an unquoted true, yes or
    #             on into the boolean True (and false, no or off into False), so a
    #             boolean is taken as it is. Anything else, an empty quoted ""
    #             included, is a mistake in the config: guessing would switch a
    #             step on or off that the user did not mean to.
    #   Produces: True or False. For any other value, a [BacFlux] message that
    #             names the key, the value and the accepted values, and exit
    #             status 1, before any job starts. A valid value gives the same
    #             True or False as before, so no finished job re-runs.
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"true", "1", "yes", "on"}:
        return True
    if text in {"false", "0", "no", "off"}:
        return False
    sys.exit(
        f"[BacFlux] {key} is {value!r}, which is not an on/off value. It must be "
        f"true or false (yes/no, on/off and 1/0 are read the same way)."
    )


# ── Mobilome / AMR-mobility module (stage 08), opt-in and default OFF ──
# What it is for: for every AMR gene the pipeline found, say whether it sits in a
# mobile genetic element and how transferable that element is — the evidence
# behind the intrinsic-vs-acquired distinction. Documented in
# docs/mobilome/index.md; the rules live in rules/shared/80_mobilome.smk.
#
# Default OFF because it adds two new tools (ISEScan and CONJscan/MacSyFinder),
# plus a BLAST database fetch when either naming layer is switched on. Resolved
# once here so the rules never re-read the config. Placed in this section because
# it needs _config_bool, defined just above.
#
# READ ORDER: the long-read QC constants below sit INSIDE this block. The mobilome
# settings resume at MOBILOME_RUN, underneath them.
_mobilome_cfg = config.get("mobilome", {}) or {}


# ── Long-read QC: how aggressively to subset ONT reads ──
# Unrelated to the mobilome block around it. These decide which ONT reads reach
# the assembler, and they are the single biggest lever on SMALL PLASMID recovery.
# Read by filter_long_reads in nanopore/10_reads.smk and hybrid/30_ont_reads.smk,
# but only the hybrid rule passes --length_weight on to filtlong. The nanopore
# rule never does, so setting that key has no effect there, and illumina/contigs
# have no long reads at all: of the four modes, only hybrid uses it.
#
# HOW THE FILTER WORKS. Filtlong ranks reads by
#     (Length^lw x MeanQ^mqw)^(1/(lw+mqw)) x WindowQ
# and --keep_percent deletes the bottom of that ranking. Raising length_weight
# makes length dominate it. A plasmid cannot produce reads longer than itself, so
# a small plasmid's reads sit near the bottom by construction.
#
# WHICH KEY ACTUALLY COSTS A PLASMID. Measured on K. pneumoniae TUM24772
# (BioProject PRJNA1168299, closed genome GCA_043950115.1, chromosome
# CP171785.1) — a clinical test isolate, NOT one of the BAA-2146 / KPNIH1
# mobilome positive controls. Its 5,596 bp
# Col2 plasmid (pMTY24772_Col2, CP171790.1) is missing from our assembly and
# complete in the Illumina data. Of the 603 raw ONT reads mapping to it
# (minimap2 -x map-ont vs CP171790.1, alignment block >= 1 kb), the number that
# survive filtering:
#
#                                     length_weight 10   length_weight 1
#     keep_percent 90 (the old value)         93              413
#     keep_percent 95 (what ships)           500              502
#
# At the keep_percent we ship, changing length_weight is worth TWO reads; at the
# old 90 it is worth 320. The plasmid was destroyed by 90 and 10 acting together,
# and either change alone recovers most of it. Both keys matter; keep_percent is
# the one to reach for.
#
# SO WHY IS length_weight STILL 1? Because the two keys protect different size
# classes, and that only shows in the read-length distribution. Reads per band,
# same sample (the raw ONT set holds 2,954 reads of 1-3 kb and 3,418 of 3-6 kb):
#
#                             1-3 kb    3-6 kb
#     keep_percent 90, lw 10       0       318
#     keep_percent 95, lw 10       0     2,666
#     keep_percent 90, lw  1     123     2,331
#     keep_percent 95, lw  1     605     2,935
#
# length_weight 10 empties the 1-3 kb band at BOTH keep_percent values. Raising
# keep_percent rescues the 3-6 kb band, which is why it rescued this 5.6 kb
# plasmid, but only lowering length_weight rescues 1-3 kb. Put plainly:
# keep_percent protects plasmids of a few kb, length_weight protects plasmids
# under ~3 kb.
#
# HONEST LIMIT: no setting tried here assembled that plasmid, raw unfiltered
# reads included. Getting its reads back is necessary, not sufficient — ONT
# ligation prep under-represents small circular plasmids by roughly 4-fold, and
# that half is unfixable in silico. See docs/methods_att_and_small_plasmids.md.
#
# Ryan Wick's Feb 2026 read-QC benchmark hits the same failure, but read it
# before citing it: his arm ran filtlong at its OWN DEFAULTS (--target_bases,
# length_weight 1 — what we now ship) and still erased the sub-10 kb plasmids in
# 3 of 5 test genomes, with more structural errors as a result. So it is not
# confirmation of the length_weight 10 finding above; it is a warning that the
# default weighting is already enough when you cull hard to a target, which is
# what nanopore mode does. He recommends --length_weight 0. Discussion in
# docs/methods_att_and_small_plasmids.md.
# https://rrwick.github.io/2026/02/05/read_qc_testing.html
#
# All three are read with _config_number (section 0): a blank value takes the
# default, and a bare on/off or text that is not a number stops the run. Without
# it, int() and float() would read on as 1 and off as 0, and keep_percent, which
# is handed to Filtlong as written, would reach it as the text True, False or None.
# Checked in every mode, like long_read_mode, although only the long-read modes
# use them.
_lrqc = (config.get("parameters", {}) or {}).get("long_read_qc", {}) or {}

FILTLONG_MIN_LENGTH = _config_number(
    "parameters.long_read_qc.min_length", _lrqc.get("min_length"),
    default=1000, convert=int,
    valid_number="a whole number of bases, such as 1000",
)

FILTLONG_KEEP_PERCENT = _config_number(
    "parameters.long_read_qc.keep_percent", _lrqc.get("keep_percent"),
    default=95, convert=None,
    valid_number="the percentage of bases to keep, such as 95",
    note=" There is no off: 100 rejects no read by percentage.",
)

# Default 1 = filtlong's own default = do not let length dominate quality.
FILTLONG_LENGTH_WEIGHT = _config_number(
    "parameters.long_read_qc.length_weight", _lrqc.get("length_weight"),
    default=1, convert=float,
    valid_number="a number, such as 1",
)

# ── Short-read guidance for the hybrid ONT filter (default OFF) ──
# With -1/-2, filtlong scores every long read against the Illumina reads and, with
# --trim and --split, cuts it wherever short-read support fails. Short-read support
# is thinnest across repeats and IS elements, which is exactly where the reads that
# hold an assembly together lie: measured on five closed genomes, the guidance turned
# a 6-contig Shigella flexneri assembly into 40 and cost Enterobacter hormaechei a
# whole replicon, while raising mean read length and N50 in both cases. It helped on
# one genome of the five, the least repetitive with the deepest short reads.
# Full three-arm measurement: docs/methods_reference_genome_run.md
#
# --trim and --split do nothing without a reference, so they travel with the flag.
# When it is off, the hybrid filter passes nanopore's flags plus --length_weight,
# which at its default of 1 is filtlong's own default.
HYBRID_SHORT_READ_GUIDANCE = _config_bool(
    "parameters.hybrid.short_read_guidance",
    ((config.get("parameters", {}) or {}).get("hybrid", {}) or {}).get("short_read_guidance"),
    False,
)
# The coverage cap hybrid's filter_long_reads passes, with or without the guidance.
# Nanopore mode passes the same 500 Mbp, written into its own rule
# (nanopore/10_reads.smk). Hybrid once passed no cap with the guidance on, on the
# idea that the short reads would do the culling; they change how a read is scored
# but not how many are kept, and on 306x-1,070x ONT data Flye then assembled nothing
# (docs/methods_reference_genome_run.md).
FILTLONG_TARGET_BASES = 500000000


# ── Mobilome settings, resumed ──
MOBILOME_RUN = _config_bool("mobilome.run", _mobilome_cfg.get("run"), False)

# The composite-transposon span limit. A CONVENTION, not biology: two IS copies
# further apart than this are not treated as one composite element. The
# co-localisation script always reports the real measured distance next to the
# call, so a reader can disagree with the threshold without re-running anything.
# Read with _config_number (section 0): blank takes the default; a bare
# on/off or text stops the run.
MOBILOME_MAX_COMPOSITE_SPAN = _config_number(
    "mobilome.max_composite_span_bp", _mobilome_cfg.get("max_composite_span_bp"),
    default=20000, convert=int,
    valid_number="a distance in base pairs, such as 20000",
)

# How close to a contig end counts as "at the boundary". IS elements are the main
# reason short-read assemblies break, so an IS (or an AMR gene) sitting at a contig
# end is exactly where the evidence runs out — every such call carries this flag
# and is capped at low confidence.
# Read with _config_number (section 0): blank takes the default; a bare
# on/off or text stops the run.
MOBILOME_BOUNDARY_BP = _config_number(
    "mobilome.contig_boundary_bp", _mobilome_cfg.get("contig_boundary_bp"),
    default=100, convert=int,
    valid_number="a distance in base pairs, such as 100",
)

# Whether an ICE/IME candidate must have tRNA-anchored att boundaries before it may
# be called HIGH confidence (a stricter form of the confidence rule in
# conjscan_to_ice.py).
#
# Default FALSE, and the reasoning is worth keeping next to the switch: confidence
# and boundary resolution answer two different questions. "Is this an ICE?" rests
# on the anchor classes, the machinery being intact and everything sitting on one
# contig. "Where does it end?" rests on finding an att pair, which on a fragmented
# short-read assembly usually cannot be answered at all because the flanks are not
# in the contig. Folding the second into the first makes `high` unreachable and
# hides good classifications behind a limitation of the assembly.
#
# Cargo assignment does not depend on this switch: an unresolved boundary always
# leaves the interval at the machinery span, so nothing is ever invented either way.
MOBILOME_REQUIRE_TRNA_BOUNDARY = _config_bool(
    "mobilome.require_trna_boundary_for_high",
    _mobilome_cfg.get("require_trna_boundary_for_high"), False)

# ── The TnCentral naming layer (ladder tier 4) ──
# Optional, and OFF unless a URL is configured, because it is the only part of
# the mobilome module that fetches a third-party sequence database at run time.
# BacFlux never ships the data: the workflow distributes a URL, and the user
# downloads under their own agreement with the licensor — the same pattern as
# bakta_db, gtdbtk_db and the CARD link (see docs/about/licensing.md).
_tncentral_cfg = _mobilome_cfg.get("tncentral") or {}
TNCENTRAL_URL = str(_tncentral_cfg.get("url") or "").strip()
TNCENTRAL_SHA256 = str(_tncentral_cfg.get("sha256") or "").strip()
# A local copy the user already holds takes precedence over downloading, exactly
# as directories.* beats links.* everywhere else in this config.
TNCENTRAL_LOCAL = str(_tncentral_cfg.get("dir") or "").strip()
# The naming thresholds (see docs/mobilome/tuning.md). Exposed because they are
# conventions, not biology, and the measured values are reported alongside the call.
# Read with _config_number (section 0): blank takes the default; a bare
# on/off or text stops the run.
TNCENTRAL_MIN_IDENTITY = _config_number(
    "mobilome.tncentral.min_identity", _tncentral_cfg.get("min_identity"),
    default=90.0, convert=float,
    valid_number="a percent identity, such as 90.0",
)
TNCENTRAL_MIN_COVERAGE = _config_number(
    "mobilome.tncentral.min_reference_coverage", _tncentral_cfg.get("min_reference_coverage"),
    default=0.80, convert=float,
    valid_number="a fraction of the reference element, such as 0.8",
)

MOBILOME_NAME_ELEMENTS = MOBILOME_RUN and bool(TNCENTRAL_URL or TNCENTRAL_LOCAL)

# ── The ICEberg naming layer (names ICE/IME candidates) ──
# Independent of the TnCentral layer above: that one CREATES elements (and so
# makes tier 4 reachable), this one only labels elements CONJscan already found.
# Turning it on cannot change any gene's tier.
_iceberg_cfg = _mobilome_cfg.get("iceberg") or {}
# A single URL is naturally written without a leading dash, which YAML gives us
# as a plain string — and iterating a string yields its CHARACTERS, so the list
# would silently become one "URL" per letter. Accept both shapes.
_iceberg_urls = _iceberg_cfg.get("urls") or []
if isinstance(_iceberg_urls, str):
    _iceberg_urls = [_iceberg_urls]
ICEBERG_URLS = [str(u).strip() for u in _iceberg_urls if str(u).strip()]
ICEBERG_LOCAL = str(_iceberg_cfg.get("dir") or "").strip()
# Read with _config_number (section 0): blank takes the default; a bare
# on/off or text stops the run.
ICEBERG_MIN_IDENTITY = _config_number(
    "mobilome.iceberg.min_identity", _iceberg_cfg.get("min_identity"),
    default=80.0, convert=float,
    valid_number="a percent identity, such as 80.0",
)
ICEBERG_MIN_OVERLAP = _config_number(
    "mobilome.iceberg.min_overlap_fraction", _iceberg_cfg.get("min_overlap_fraction"),
    default=0.50, convert=float,
    valid_number="a fraction of the candidate element, such as 0.5",
)

MOBILOME_NAME_ICE = MOBILOME_RUN and bool(ICEBERG_URLS or ICEBERG_LOCAL)

# Which ICE table the co-localisation step should read: the named copy when the
# ICEberg layer is on, the raw one otherwise. Resolved here so the rule body does
# not have to branch.
ICE_TABLE_FOR_COLOCALISE = ICE_TABLE_NAMED if MOBILOME_NAME_ICE else ICE_TABLE

# ── The IS copy-number leg ──
# Needs READS, so it is confined to the modes that have them. Unlike the naming
# layers this changes no AMR gene's tier: it is a quality metric on the IS
# inventory, quantifying how many copies the assembler collapsed.
# ISOSDB comes from the pseudoR repository, which is MIT licensed — the one
# mobilome database that carries no redistribution question at all.
_isosdb_cfg = _mobilome_cfg.get("isosdb") or {}
ISOSDB_FASTA_URL = str(_isosdb_cfg.get("fasta_url") or "").strip()
ISOSDB_FAMILY_URL = str(_isosdb_cfg.get("family_map_url") or "").strip()
ISOSDB_LOCAL = str(_isosdb_cfg.get("dir") or "").strip()
# Read with _config_number (section 0): blank takes the default; a bare
# on/off or text stops the run.
ISOSDB_MIN_COVERED = _config_number(
    "mobilome.isosdb.min_covered_percent", _isosdb_cfg.get("min_covered_percent"),
    default=90.0, convert=float,
    valid_number="a percentage of the database entry, such as 90.0",
)
ISOSDB_MIN_COPIES = _config_number(
    "mobilome.isosdb.min_copy_number", _isosdb_cfg.get("min_copy_number"),
    default=0.5, convert=float,
    valid_number="a multiple of the genome's read depth, such as 0.5",
)

MOBILOME_COPY_NUMBER = (
    MOBILOME_RUN and HAS_SHORT_READS and bool(ISOSDB_FASTA_URL or ISOSDB_LOCAL)
)

if MOBILOME_RUN:
    print(
        "Mobilome module: ON (stage 08.mobilome). For each AMR gene it reports the "
        "mobile-element context and a mobility tier (1 intrinsic candidate .. 6 "
        "predicted self-transmissible). Composite span <= "
        f"{MOBILOME_MAX_COMPOSITE_SPAN} bp; contig-boundary window "
        f"{MOBILOME_BOUNDARY_BP} bp."
    )


# ── The trait-profile switch, read before the Baktfold block that needs it ──
# The trait profile (traits.run, off by default; the rest of its settings come
# after the Baktfold block) makes its structure strings with ProstT5, the protein
# language model kept in Baktfold's database. So that database is needed when
# EITHER layer is on, and the Baktfold block below must know this switch before
# it decides whether to look for the database.
_traits_cfg = config.get("traits") or {}
TRAITS_RUN = _config_bool("traits.run", _traits_cfg.get("run"), False)


# ── Structure-based names for hypothetical proteins (Baktfold), opt-in ──
# Off by default. When on, rule structure_annotation (shared/40_annotation.smk)
# runs Baktfold on each sample's Bakta annotation: the proteins Bakta could only
# call "hypothetical protein" are searched by predicted 3D structure, and a second,
# Bakta-format annotation is written to 04.annotation/baktfold/{sample}/. Bakta's
# annotation stays the one every other stage reads. Only the trait profile, when
# traits.run is on too, also reads Baktfold's names, as evidence for a gene. So
# switching the layer on adds jobs and changes no other result, except the trait
# calls when traits.run is on. Rule trait_profile then gains an input and an
# option, so in an output folder that already holds trait calls they are made
# again. Their hit table is a temp() file, which Snakemake deletes once the
# calls are made, so the EcoFoldDB search (about 2 minutes per genome) runs again
# before them, and the trait summary and MultiQC report are made again after
# them; the 3Di step is not repeated.
#   BAKTFOLD_RUN       : the master switch, baktfold.run. Rule
#                        structure_annotation and the banner below follow it.
#   BAKTFOLD_FAST      : baktfold.fast, which skips the search against AlphaFold
#                        clusters, the slowest of Baktfold's four searches.
#   BAKTFOLD_DB_NEEDED : baktfold.run or traits.run. It decides whether the
#                        database is looked for, downloaded (by download_all
#                        too) or linked. The trait profile uses only the ProstT5
#                        model from it, but `baktfold install` has no option to
#                        fetch the model alone, so the whole database (about
#                        22 GB) comes either way.
#   BAKTFOLDDB         : directories.baktfold_db, a database the user already
#                        holds. Checked (it must be a directory holding
#                        swissprot.dbtype) only when BAKTFOLD_DB_NEEDED, so a
#                        stale path does not stop a run that does not use it.
#                        "" means: download it.
#   BAKTFOLD_DB_DIR    : where the rules see the database, in BacFlux's own
#                        04.annotation/baktfold/databases, filled either by the
#                        download (rule structure_annotation_db) or by symlinks
#                        to the user's copy (rule structure_annotation_db_local),
#                        for the directory()-wipe reason given at
#                        secondary_metabolites_db in shared/40_annotation.smk.
_baktfold_cfg = config.get("baktfold") or {}
BAKTFOLD_RUN = _config_bool("baktfold.run", _baktfold_cfg.get("run"), False)
BAKTFOLD_FAST = _config_bool("baktfold.fast", _baktfold_cfg.get("fast"), False)
BAKTFOLD_DB_NEEDED = BAKTFOLD_RUN or TRAITS_RUN
BAKTFOLDDB = ""
if BAKTFOLD_DB_NEEDED:
    BAKTFOLDDB = _absolute_if_relative(_resolve_optional_db_dir(
        "baktfold_db", "swissprot.dbtype",
        "Point it at the directory 'baktfold install -d <dir>' filled "
        "(containing swissprot, AFDBClusters, pdb, cath, ...).",
    ))
    if BAKTFOLDDB:
        print(f"Using the local Baktfold database at '{BAKTFOLDDB}'. Nothing will be downloaded.")
if BAKTFOLD_RUN:
    print(
        "Baktfold: ON. Bakta's hypothetical proteins are searched by predicted "
        "structure; results in 04.annotation/baktfold/"
        + (" (fast: the AlphaFold-clusters search is skipped)." if BAKTFOLD_FAST else ".")
    )
BAKTFOLD_DB_DIR = DIR_ANNOTATION + "/baktfold/databases"


# ── Trait profile from predicted protein structure (EcoFoldDB), opt-in ──
# Off by default (TRAITS_RUN, read above). When on, every protein of up to 4000
# amino acids in each sample's Bakta annotation is turned into a 3Di string by
# ProstT5 and searched by Foldseek against EcoFoldDB, a curated database of
# protein structures with known ecological functions. 3Di is Foldseek's
# structural alphabet: one letter per residue, describing how that residue sits
# against the residue closest to it in space in the folded protein, so a
# structure can be searched like a sequence. Rule trait_profile
# (shared/40_annotation.smk) then combines those structure hits with Bakta's
# names and, when baktfold.run is on, Baktfold's names, calls each trait of
# trait_rules_v1.tsv from its set of genes, and reports antiSMASH's region types
# beside the calls. Rule traits_summary (shared/90_report.smk) sets every
# sample's calls side by side, for the user and for a section of the MultiQC
# report. Apart from that section, nothing else reads these files, so switching
# the layer on adds jobs and changes no other result. User documentation:
# docs/analysis/traits.md.
#   TRAITS_MAX_GENE_GAP         : traits.max_gene_gap. The genes a trait needs
#                                 side by side (as in an operon) count as
#                                 co-localised when each one is at most this
#                                 many genes from the previous one on the same
#                                 contig, counting protein-coding genes only:
#                                 Bakta's CDS calls and its sORFs, the small
#                                 proteins of under 30 amino acids it finds on
#                                 its own. Default 10, so up to nine other genes
#                                 may sit between two neighbours: a convention
#                                 of this layer, not a value from a published
#                                 method. Read even with the layer off, like
#                                 every number key, so a bare on/off in it
#                                 always stops the run (section 0); a value
#                                 below 1 stops it only when the layer is on
#                                 (below).
#   TRAITS_MAX_PROTEIN_LENGTH   : 4000. Proteins longer than this many amino
#                                 acids are not searched by structure;
#                                 trait_profile lists each one, with its length,
#                                 in the sample's _trait_genes.tsv.
#   TRAITS_FOLDSEEK_SENSITIVITY : 8, Foldseek's sensitivity (-s) for the
#                                 EcoFoldDB search. A higher value finds more
#                                 distant matches but runs longer; Foldseek's
#                                 own default is 9.5.
#                                 This value and TRAITS_MAX_PROTEIN_LENGTH are
#                                 not config keys: both are EcoFoldDB's
#                                 published method (Ghaly et al. 2025), whose
#                                 annotation script searches only proteins of at
#                                 most 4000 amino acids, with Foldseek at -s 8.
#                                 Holding them at these values keeps BacFlux's
#                                 search close to EcoFoldDB's own; the one step
#                                 that differs, where the 3Di strings come from,
#                                 is explained in shared/40_annotation.smk.
#   ECOFOLDDB                   : directories.ecofolddb_db, a database the user
#                                 already holds. Checked only when the layer is
#                                 on (the checks are listed below). "" means:
#                                 download it.
#   ECOFOLDDB_DB_DIR            : where the rules see EcoFoldDB, in BacFlux's own
#                                 04.annotation/traits/databases, filled either
#                                 by the download (rule trait_db) or by symlinks
#                                 to the user's copy (rule trait_db_local), for
#                                 the directory()-wipe reason given at
#                                 secondary_metabolites_db in
#                                 shared/40_annotation.smk.
#   DIR_TRAITS                  : 04.annotation/traits, which holds databases/
#                                 and one folder per sample.
#   TRAIT_STRUCTURE_DIR         : 04.annotation/traits/{sample}/structure, the
#                                 3Di strings and the Foldseek query database
#                                 made from them (rule trait_structure_query);
#                                 kept, because it takes the slow step to make.
#   TRAIT_HITS                  : the Foldseek hit table (rule
#                                 trait_structure_search), a temp() file that
#                                 Snakemake deletes once rule trait_profile has
#                                 read it.
#   TRAIT_GENES, TRAIT_PROFILE,
#   TRAIT_PROFILE_AUDIT         : the three tables of rule trait_profile, in
#                                 04.annotation/traits/{sample}/.
#   TRAIT_PROVENANCE            : the fingerprints of the catalogue files and
#                                 of those three tables, written with them by
#                                 rule trait_profile and checked by rules
#                                 traits_summary and traits_workbook.
#   TRAITS_SUMMARY(_MQC)        : the cross-sample table of rule traits_summary
#                                 in 09.report, and the folder of MultiQC plot
#                                 files it writes beside it.
TRAITS_MAX_GENE_GAP = _config_number(
    "traits.max_gene_gap", _traits_cfg.get("max_gene_gap"),
    default=10, convert=int,
    valid_number="a whole number of genes, such as 10",
)

# A gap below 1 passes the number check above, but trait_profile.py refuses it,
# and only when rule trait_profile runs, after the 3Di step (about 1 h 50 min per
# genome) and the search. Next-door genes are 1 apart, so with a gap of 0 no two
# different proteins could ever be co-localised. The same limit, 1 or more, is
# therefore checked here, at start-up, so the two accept the same values.
# Checked only with the layer on, so a value the run does not use never stops
# it; the bare on/off check above runs either way.
if TRAITS_RUN and TRAITS_MAX_GENE_GAP < 1:
    sys.exit(
        f"[BacFlux] traits.max_gene_gap must be a whole number of genes, 1 or more, "
        f"but it is {TRAITS_MAX_GENE_GAP}. It is how far apart, counted in "
        "protein-coding genes along a contig, the genes a trait needs side by side "
        "may lie: 1 accepts only next-door neighbours, 10 (the default) up to nine "
        "genes in between."
    )

# EcoFoldDB's published search settings, set here on purpose rather than read
# from the config (see the list at the top of this block). Rule
# trait_structure_query applies the length limit, rule trait_profile is told it,
# and rule trait_structure_search uses the sensitivity.
TRAITS_MAX_PROTEIN_LENGTH = 4000
TRAITS_FOLDSEEK_SENSITIVITY = 8


def _ecofolddb_names_missing(descriptions_path, genes_tsv):
    # Find the EcoFoldDB entries the gene dictionary (TRAIT_GENES_TSV,
    # trait_genes_v1.tsv) relies on that are absent from a copy of EcoFoldDB the
    # user holds.
    #   Takes in: the copy's EcoFoldDB_descriptions.txt (tab-separated, one row
    #             per catalogue entry, with a header naming its columns; the
    #             database's background structures are not listed) and
    #             TRAIT_GENES_TSV, whose ecofolddb column names the EcoFoldDB
    #             entries that stand for each gene, as Gene@Pathway/Activity,
    #             several separated by ";".
    #   Does:     builds each entry name of the copy from its Gene and
    #             Pathway/Activity columns, collects every name the gene
    #             dictionary uses, and compares the two. In the gene dictionary,
    #             lines starting with "#" (its one-line note on what the file is)
    #             and blank lines are skipped.
    #   Produces: the names the dictionary uses but the copy lacks, sorted; an
    #             empty list when the copy has them all. A copy whose header
    #             lacks the Gene or Pathway/Activity column, or a gene dictionary
    #             without its ecofolddb column, stops the run here instead.
    #   Why: the copy in the authors' GitHub repository has the same structures
    #   as the Zenodo release but names some entries differently. With such a
    #   copy the 3Di step and the search would run, about 1 h 50 min per genome,
    #   and only then would trait_profile.py stop on the missing names. This
    #   check gives the same answer at start-up. A downloaded copy is checked by
    #   trait_profile.py alone, which reads the same table, when the trait calls
    #   run.
    copy_names = set()
    with open(descriptions_path, encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if "Gene" not in header or "Pathway/Activity" not in header:
            sys.exit(
                f"[BacFlux] {descriptions_path} has no Gene and Pathway/Activity "
                f"columns (its header is: {', '.join(header)}), so it is not an "
                f"EcoFoldDB descriptions table BacFlux can read."
            )
        gene_column = header.index("Gene")
        pathway_column = header.index("Pathway/Activity")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) > max(gene_column, pathway_column):
                copy_names.add(fields[gene_column] + "@" + fields[pathway_column])

    table_names = set()
    table_header = None
    with open(genes_tsv, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if table_header is None:
                table_header = fields
                if "ecofolddb" not in table_header:
                    sys.exit(
                        f"[BacFlux] {genes_tsv} has no ecofolddb column, so it is not "
                        "the trait gene dictionary BacFlux ships: re-clone or restore "
                        "the file."
                    )
                name_column = table_header.index("ecofolddb")
                continue
            for name in fields[name_column].split(";"):
                name = name.strip()
                if name:
                    table_names.add(name)

    return sorted(table_names - copy_names)


# Resolve EcoFoldDB, only when the trait layer is on. ECOFOLDDB is the copy the
# user already holds (directories.ecofolddb_db, which must contain
# EcoFoldDB.dbtype), or "" when the archive in links.ecofolddb_link is to be
# downloaded by rule trait_db (that link is checked in section 7). A user's copy
# gets three more checks, in this order, each stopping with a [BacFlux] message
# instead of a traceback or a failure hours later:
#   1. EcoFoldDB_descriptions.txt must be there: the trait calls read the entry
#      names from it.
#   2. the gene dictionary (TRAIT_GENES_TSV) must be there. It ships with
#      BacFlux, so a missing dictionary means a damaged clone, not a config
#      mistake; check 3 reads it.
#   3. every EcoFoldDB entry the gene dictionary names must be in the copy
#      (_ecofolddb_names_missing above says why).
# A downloaded copy is checked by trait_profile.py when the trait calls run.
# The banner then says the layer is on. Its NOTE appears when Baktfold itself is
# off and directories.baktfold_db is empty: the whole Baktfold database (about
# 22 GB) is then downloaded just for the ProstT5 model.
ECOFOLDDB = ""
if TRAITS_RUN:
    ECOFOLDDB = _resolve_optional_db_dir(
        "ecofolddb_db", "EcoFoldDB.dbtype",
        "Point it at the EcoFoldDB_v2.0 folder of the Zenodo archive in "
        "links.ecofolddb_link (containing EcoFoldDB, EcoFoldDB.dbtype, "
        "EcoFoldDB_descriptions.txt, ...).",
    )
    if ECOFOLDDB:
        _ecofolddb_descriptions = os.path.join(ECOFOLDDB, "EcoFoldDB_descriptions.txt")
        if not os.path.isfile(_ecofolddb_descriptions):
            sys.exit(
                f"[BacFlux] directories.ecofolddb_db is '{ECOFOLDDB}', but it has no "
                "EcoFoldDB_descriptions.txt, the table the trait calls read EcoFoldDB's "
                "entry names from. Point it at the EcoFoldDB_v2.0 folder of the Zenodo "
                "archive in links.ecofolddb_link."
            )
        if not os.path.isfile(TRAIT_GENES_TSV):
            sys.exit(
                f"[BacFlux] traits.run is true, but the trait gene dictionary "
                f"({TRAIT_GENES_TSV}) is missing. It ships with BacFlux, so this is an "
                "incomplete copy of the repository rather than a config mistake: "
                "re-clone or restore the file."
            )
        _ecofolddb_missing = _ecofolddb_names_missing(_ecofolddb_descriptions, TRAIT_GENES_TSV)
        if _ecofolddb_missing:
            _shown = ", ".join(_ecofolddb_missing[:10])
            _more = (f" (and {len(_ecofolddb_missing) - 10} more)"
                     if len(_ecofolddb_missing) > 10 else "")
            sys.exit(
                f"[BacFlux] directories.ecofolddb_db is '{ECOFOLDDB}', but its "
                f"EcoFoldDB_descriptions.txt lacks {len(_ecofolddb_missing)} of the "
                f"EcoFoldDB entries the trait rules use: {_shown}{_more}. The copy in "
                "the authors' GitHub repository names some entries differently from the "
                "Zenodo release the rules were written against. Point "
                "directories.ecofolddb_db at the EcoFoldDB_v2.0 folder of the Zenodo "
                "archive (links.ecofolddb_link), or leave it empty to have that archive "
                "downloaded."
            )
        print(f"Using the local EcoFoldDB database at '{ECOFOLDDB}'. Nothing will be downloaded.")
    print(
        f"Trait profile: ON. Every protein of up to {TRAITS_MAX_PROTEIN_LENGTH} aa is "
        "searched by predicted structure against EcoFoldDB (the ProstT5 step takes "
        "about 1 h 50 min per genome on 16 cores), and traits are called from sets "
        "of genes; results in 04.annotation/traits/, summary in "
        "09.report/traits_summary.tsv."
    )
    if not BAKTFOLD_RUN and not BAKTFOLDDB:
        print(
            "  NOTE: the trait profile needs the ProstT5 model from Baktfold's database. "
            "directories.baktfold_db is empty, so the whole database (about 22 GB) is "
            "downloaded into output_dir; set directories.baktfold_db to use a copy you "
            "already hold."
        )

DIR_TRAITS          = DIR_ANNOTATION + "/traits"
ECOFOLDDB_DB_DIR    = DIR_TRAITS + "/databases"                            # a DIRECTORY (rule trait_db or trait_db_local)
TRAIT_STRUCTURE_DIR = DIR_TRAITS + "/{sample}/structure"                   # a DIRECTORY (rule trait_structure_query)
TRAIT_HITS          = DIR_TRAITS + "/{sample}/{sample}_ecofolddb_hits.tsv" # temp() (rule trait_structure_search)
TRAIT_GENES         = DIR_TRAITS + "/{sample}/{sample}_trait_genes.tsv"
TRAIT_PROFILE       = DIR_TRAITS + "/{sample}/{sample}_trait_profile.tsv"
TRAIT_PROFILE_AUDIT = DIR_TRAITS + "/{sample}/{sample}_trait_profile_audit.tsv"
TRAIT_PROVENANCE    = DIR_TRAITS + "/{sample}/{sample}_trait_provenance.json"
TRAITS_SUMMARY      = DIR_REPORT + "/traits_summary.tsv"
TRAITS_SUMMARY_MQC  = DIR_REPORT + "/traits_summary_mqc"


# ── eggNOG-mapper --dbmem (opt-in RAM acceleration) ──
# emapper's annotation phase does random-access lookups into the 39 GB eggnog.db
# SQLite once per seed ortholog. On a ~6000-protein genome that on-disk phase is
# the slow tail of a whole run (it is why functional_annotation is always the
# last rule finishing). --dbmem loads eggnog.db wholly into RAM so those lookups
# become in-memory; the DB is released when emapper exits.
#
# OPT-IN (default off, matching emapper's own default): it costs ~42 GB of RAM per
# CONCURRENT eggNOG job (eggnog.db is 39 GB + emapper's own working set). Every
# number here is derived from resources.ram_gb — the budget the user already
# declares — NOT from probing live free memory. Live probing is unreliable exactly
# when it matters: the value at parse time cannot predict how many eggNOG jobs run
# concurrently, `free` reports the HOST's RAM inside a container/cgroup, and on a
# cluster the submit node's RAM is not the compute node's. A declared budget
# travels correctly and keeps the run reproducible.
#
# This block sits with the resource accessors conceptually, but is placed here
# because it calls _config_bool (defined just above).
# CONJScan model-package version, pinned. See the long note on the params block of
# rule conjscan_models in shared/80_mobilome.smk for why this must not float: the
# package's relaxase profiles decide AMR mobility tiers 5 and 6, and 2.1.0 is the
# version behind every published number in docs/mobilome/validation.md.
CONJSCAN_VERSION = "2.1.0"

# SPAdes k-mer ladder. "auto" (the default) means: pass no -k at all, so SPAdes picks
# the ladder from the read length it measures itself — 21,33,55,77 for 150 bp reads,
# 21,33,55,77,99,127 only at 250 bp and above. Giving -k switches that selection OFF,
# which is why the value is empty rather than a list when auto is in force.
#
# Anything else is passed through verbatim as `-k <value>`, for pinning the ladder or
# overriding SPAdes on unusual data. Validated here rather than at job time so a typo
# stops the run in seconds: every k must be an odd integer below 128 (SPAdes' own
# limit), and they must ascend.
#
# A bare off/no/false would otherwise become auto without a word, so a boolean
# stops the run (section 0), whichever way round it is.
_spades_kmers_raw = (config.get("parameters", {}) or {}).get("spades_kmers", "auto")
_stop_on_yaml_bool(
    "parameters.spades_kmers", _spades_kmers_raw,
    'auto, or a comma-separated list of odd integers such as "21,33,55,77"',
)
_spades_kmers_cfg = str(_spades_kmers_raw or "auto").strip()
if _spades_kmers_cfg.lower() == "auto":
    SPADES_KMER_FLAG = ""
else:
    try:
        _ks = [int(v) for v in _spades_kmers_cfg.replace(" ", "").split(",") if v]
    except ValueError:
        sys.exit(f"[BacFlux] parameters.spades_kmers must be 'auto' or a comma-separated "
                 f"list of odd integers below 128 (got: '{_spades_kmers_cfg}').")
    _bad = [k for k in _ks if k % 2 == 0 or k < 1 or k > 127]
    if not _ks or _bad:
        sys.exit(f"[BacFlux] parameters.spades_kmers: every k must be an odd integer "
                 f"below 128; offending value(s): {_bad or 'none given'}.")
    if _ks != sorted(_ks):
        sys.exit("[BacFlux] parameters.spades_kmers must ascend, e.g. 21,33,55,77.")
    SPADES_KMER_FLAG = "-k " + ",".join(str(k) for k in _ks)

_eggnog_params = (config.get("parameters", {}) or {}).get("eggnog") or {}
EGGNOG_DBMEM = _config_bool("parameters.eggnog.dbmem", _eggnog_params.get("dbmem"), False)
EGGNOG_DBMEM_GB = 42   # eggnog.db is 39 GB on disk; 42 leaves headroom for emapper.
if EGGNOG_DBMEM:
    # Guard: at least ONE --dbmem job must fit in the declared budget, or the rule
    # would OOM the instant it starts. Fail at parse time with an actionable
    # message — never silently ignore a setting the user turned on.
    if RAM < EGGNOG_DBMEM_GB:
        sys.exit(
            f"[BacFlux] parameters.eggnog.dbmem is on, but resources.ram_gb={RAM} is below "
            f"the ~{EGGNOG_DBMEM_GB} GB one --dbmem eggNOG job needs (eggnog.db is 39 GB). "
            f"Raise ram_gb to at least {EGGNOG_DBMEM_GB}, or set parameters.eggnog.dbmem to false."
        )
    # Snakemake only ENFORCES a named resource (mem_gb, below) when the launch line
    # passes it — identical to Qualimap's java_mem. So rather than leave the user
    # to work out a number, print the exact flag with their own ram_gb filled in:
    # copy-paste, nothing to remember. Without the flag the run still works; eggNOG
    # concurrency then falls back to the --cores/thread bound instead of the RAM one.
    print(
        f"eggNOG --dbmem is ON: each functional_annotation job loads the 39 GB eggnog.db into "
        f"RAM (~{EGGNOG_DBMEM_GB} GB/job; {max(1, RAM // EGGNOG_DBMEM_GB)} fit in ram_gb={RAM}). "
        f"To have Snakemake cap concurrent eggNOG jobs to that many, add "
        f"'--resources mem_gb={RAM}' to your launch command."
    )


def _decontam_settings(default_mode):
    # Collect every decontamination choice into one dict passed verbatim to the
    # selector script, so all samples follow the same filtering policy.
    #
    # Takes in: config["parameters"]["decontamination"] (the v2 schema) OR, for
    #           backwards compatibility, an old top-level parameters["genus"].
    # Produces: a normalised dict with a validated mode and auto_vote, five text
    #           fields, and a lowercased "true"/"false" string for discard_no_hit
    #           (it is passed as a CLI argument, hence a string not a bool).
    #
    # This block is mode-INDEPENDENT (decontamination policy is the same for all
    # four modes), so it runs unconditionally.
    params = config.get("parameters", {}) or {}
    settings = dict(params.get("decontamination") or {})

    # Legacy back-compat: a pre-v2 config expressed the target as a single
    # "genus" key. Translate it so those configs keep working, even though
    # "genus" is undocumented in the v2 schema.
    if not settings:
        legacy_genus = params.get("genus", None)
        if legacy_genus is not None and str(legacy_genus).strip():
            settings = {"mode": "include", "include_genera": legacy_genus}
        elif "genus" in params:
            settings = {"mode": "auto"}
        else:
            settings = {"mode": default_mode}

    # YAML 1.1, which Snakemake reads the config with, turns a bare off, no or
    # false into the boolean False. So `mode: off` written without quotes arrives
    # here as False, and the `or default_mode` below would quietly make it auto.
    # Read False as the "off" the user wrote. True names no mode, so it stops the
    # run with a message that says why (section 0). A blank mode, or "", gets the
    # default through `or default_mode`. long_read_mode, read in section 4b, is
    # handled the same way on all three counts (False is off, True stops, blank
    # is the default), so the two keys behave alike.
    raw_mode = settings.get("mode", default_mode)
    if raw_mode is False:
        raw_mode = "off"
    _stop_on_yaml_bool(
        "parameters.decontamination.mode", raw_mode, "auto, include, exclude or off"
    )
    mode = str(raw_mode or default_mode).strip().lower()
    if mode not in {"auto", "include", "exclude", "off"}:
        sys.exit(
            "[BacFlux] parameters.decontamination.mode must be auto, include, exclude or off "
            f"(got: {settings.get('mode')!r})."
        )
    settings["mode"] = mode

    # What auto mode counts per genus before keeping the one with the largest
    # number: base pairs ("bp", the default) or contigs ("contigs"). Read in every
    # mode, because the hybrid final screen can be set to auto as well, and the
    # genus Bakta is given is counted the same way. A bare off/no/false would
    # otherwise become bp without a word, so a boolean stops the run (section 0).
    raw_auto_vote = settings.get("auto_vote", "bp")
    _stop_on_yaml_bool("parameters.decontamination.auto_vote", raw_auto_vote, "bp or contigs")
    auto_vote = str(raw_auto_vote or "bp").strip().lower()
    if auto_vote not in {"bp", "contigs"}:
        sys.exit(
            f"[BacFlux] parameters.decontamination.auto_vote must be bp or contigs "
            f"(got: {settings.get('auto_vote')!r})."
        )
    settings["auto_vote"] = auto_vote

    # include_genera / exclude_genera are inline genus lists; the *_by_sample,
    # *_file and sample_overrides fields are file paths — all normalised to text.
    settings["include_genera"] = _as_decontam_text(settings.get("include_genera", ""))
    settings["include_genera_by_sample"] = _as_decontam_text(settings.get("include_genera_by_sample", ""))
    settings["exclude_genera"] = _as_decontam_text(settings.get("exclude_genera", ""))
    settings["exclude_genera_file"] = _as_decontam_text(settings.get("exclude_genera_file", ""))
    settings["sample_overrides"] = _as_decontam_text(settings.get("sample_overrides", ""))

    # discard_no_hit: what happens to contigs BLAST could not place in nt. A
    # config that leaves the key out (or blank) gets true, the value the template
    # ships, so those contigs are removed unless the user writes false. The same
    # holds for a config with no decontamination block at all, and for a pre-v2
    # config translated above.
    settings["discard_no_hit"] = str(_config_bool(
        "parameters.decontamination.discard_no_hit", settings.get("discard_no_hit"), True
    )).lower()
    return settings


def validate_extensions(label, extensions, allowed_suffixes):
    # Validate one class of discovered input files. Every sample in a batch must
    # share ONE file extension, otherwise the {sample}.{extn} wildcard paths
    # become ambiguous. Lifted from the hybrid v1 validator (the cleanest of the
    # four) and generalised with an allowed_suffixes tuple so the same helper
    # checks FASTQ inputs (fastq/fq/fastq.gz/fq.gz) and the contigs-mode FASTA
    # inputs (fasta/fa/fna).
    #   Takes in: a label for messages, the list of extensions glob_wildcards
    #             found, and the tuple of acceptable suffixes.
    #   Produces: the single validated extension. On a problem it stops the run
    #             with a [BacFlux] message and exit status 1, so a wrapper script,
    #             a CI job or a cluster job sees the failure.
    if not extensions:
        sys.exit(f"[BacFlux] No suitable {label} input files found.")
    found = sorted(set(extensions))
    if len(found) != 1:
        sys.exit(
            f"[BacFlux] More than one {label} file extension detected: {', '.join(found)}. "
            "Every sample in one run must use the same extension: rename the odd ones out, "
            "or split the batch into separate runs."
        )
    extension = extensions[0]
    if not extension.endswith(allowed_suffixes):
        sys.exit(
            f"[BacFlux] {label.capitalize()} file format '{extension}' not recognized "
            f"(expected one of: {', '.join(allowed_suffixes)})."
        )
    return extension


def medaka_disabled(value):
    # True only when the user explicitly turned Medaka OFF. Crucially, None does
    # NOT count as disabled — a missing/empty medaka_model means "let Medaka
    # infer the model", not "skip Medaka". This is why USE_MEDAKA is defined as
    # `not medaka_disabled(...)` below. Only used in the long-read modes.
    if isinstance(value, bool):
        return value is False
    if value is None:
        return False
    return str(value).strip().lower() in {"false", "0", "no", "off", "none"}


def has_explicit_medaka_model(value):
    # True only when value is a concrete Medaka model name. The aliases for
    # "infer automatically" (auto/true/yes/on/empty) and the aliases for "skip"
    # (false/no/off/none) all return False. Only used in the long-read modes.
    if isinstance(value, bool) or value is None:
        return False
    return str(value).strip().lower() not in {
        "", "true", "1", "yes", "on", "auto", "false", "0", "no", "off", "none"
    }


# ───────── 6. Decontamination policy (mode-independent) ────────
# Resolve once and print, so the log shows the active filtering policy up front.
DECONTAMINATION = _decontam_settings("auto")
print(
    "Decontamination mode: "
    f"{DECONTAMINATION['mode']} (auto_vote={DECONTAMINATION['auto_vote']}, "
    f"discard_no_hit={DECONTAMINATION['discard_no_hit']})."
)

# An include policy with no genus anywhere is a config mistake, not a result: the
# selector would stop the run too, but only when a sample reaches it, after the
# whole assembly. Stop here instead. A sample_overrides or include_genera_by_sample
# file can give genera per sample, so the check only fires when none of the three
# places names any; a sample those files leave without a genus is left to the
# selector, whose message names the sample. It covers the first screen and,
# in hybrid, the second (long_read_mode), which is a check but needs a list too.
if not (DECONTAMINATION["include_genera"]
        or DECONTAMINATION["include_genera_by_sample"]
        or DECONTAMINATION["sample_overrides"]):
    for _key, _mode in (("mode", DECONTAMINATION["mode"]),
                        ("long_read_mode", LONGREAD_SCREEN_MODE if LONGREAD_SCREEN else "")):
        if _mode == "include":
            sys.exit(
                f"[BacFlux] parameters.decontamination.{_key} is include, but no genus "
                "is given to include: set include_genera, or include_genera_by_sample, "
                "or a sample_overrides file."
            )


# ───────────── 7. Reference-database download links ────────────
# CheckV and dbCAN run in every mode, so their links are read in every run:
# dbcan_link is checked in every run, checkv_link only when directories.checkv_db
# is empty, because a local copy of CheckV replaces the link (the CheckV block
# below says so with a NOTE when both are set).
# The others are checked only in a run that uses them, for the reason given above
# VS2DB in section 2: the geNomad link when geNomad is the phage caller; card_link,
# together with the local copy directories.card_db, and phix_link when the mode
# has short reads; the EcoFoldDB link when the trait profile is on. All of them
# are resolved at parse time and fail EARLY with a [BacFlux] message naming the
# config key, rather than as a bare KeyError deep inside a rule an hour into the
# run.
_links = config.get("links") or {}

# CheckV: the link is OPTIONAL. When absent/empty, CheckV downloads its own
# default database and we keep a sensible folder id. When present it must be a
# .tar.gz, and the id is derived from the archive name (strip .tar then .gz).
# (Unified from four divergent v1 forms: the nanopore workflow used to sys.exit
# on a missing link — that user-hostile hard-exit is dropped here.)
CHECKV_LINK = str(_links.get("checkv_link") or "").strip()
CHECKV_DB_ID = "checkv-db-v1.5"

# Three ways to get a CheckV database, in strict order of precedence:
#   1. directories.checkv_db  — a copy you already hold. Nothing is downloaded.
#   2. links.checkv_link      — fetch this .tar.gz, unpack it, build the diamond DB.
#   3. neither                — let CheckV fetch its own default database.
# Case 1 wins outright, and we say so out loud when a link was ALSO set, because a
# silently ignored config key is exactly the kind of thing that wastes an afternoon.
if CHECKVDB:
    # Fail here, at parse time, rather than an hour into a run when viral_quality
    # finally opens the directory. Checking for the actual reference FASTA (not
    # just that the directory exists) also catches the common mistake of pointing
    # at the versioned folder's PARENT's parent, or at a half-unpacked archive.
    _checkv_reps = glob.glob(os.path.join(CHECKVDB, "*", "genome_db", "checkv_reps.faa"))
    if not os.path.isdir(CHECKVDB):
        sys.exit(
            f"[BacFlux] directories.checkv_db points at '{CHECKVDB}', which is not a "
            "directory. Give the PARENT directory that holds the versioned database "
            "folder, e.g. /path/to/checkv/ containing checkv-db-v1.5/."
        )
    if len(_checkv_reps) != 1:
        sys.exit(
            f"[BacFlux] directories.checkv_db is '{CHECKVDB}', but that directory holds "
            f"{len(_checkv_reps)} CheckV database(s) (looking for */genome_db/checkv_reps.faa). "
            "Exactly one is required. Give the PARENT directory that holds a single "
            "versioned database folder, e.g. /path/to/checkv/ containing checkv-db-v1.5/."
        )
    CHECKV_DB_ID = os.path.basename(os.path.dirname(os.path.dirname(_checkv_reps[0])))
    # Made absolute only now, after the checks above, so that their messages
    # quote the path as you wrote it. Rule checkv_db_local links from it
    # (_absolute_if_relative explains why a relative path would break the links).
    CHECKVDB = _absolute_if_relative(CHECKVDB)
    print(f"Using the local CheckV database at '{CHECKVDB}' (db_id='{CHECKV_DB_ID}'). Nothing will be downloaded.")
    if CHECKV_LINK:
        print(
            "  NOTE: links.checkv_link is also set and is being IGNORED — "
            "directories.checkv_db takes precedence."
        )
elif not CHECKV_LINK:
    print(
        "The link to the CheckV database is not specified (or empty). "
        "CheckV will download the database automatically."
    )
else:
    # The folder id and the checksum address (CHECKV_SHA_URL, just below) both
    # come from the archive's name, so a link that does not end in .tar.gz stops
    # the run here, with a [BacFlux] message naming the key and saying what to
    # give instead.
    _checkv_name = os.path.basename(urlparse(CHECKV_LINK).path)
    if not _checkv_name.endswith(".tar.gz"):
        sys.exit(
            f"[BacFlux] Invalid links.checkv_link: expected a .tar.gz archive, got "
            f"'{_checkv_name}'. BacFlux names the database folder after the archive "
            f"and reads its checksum from the same address ending in .sha256, so give "
            f"the CheckV database archive itself (checkv-db-v*.tar.gz, as in "
            f"config/config.yaml), or leave the link empty to let CheckV download its "
            f"own database."
        )
    CHECKV_DB_ID = os.path.splitext(os.path.splitext(_checkv_name)[0])[0]
    print(f"Using CheckV database from link: '{CHECKV_LINK}' (db_id='{CHECKV_DB_ID}').")

# The .sha256 companion, derived the same way as DBCAN_SHA_URL below. The
# default checkv_link (the Zenodo mirror) publishes one; if a user points
# checkv_link elsewhere, that mirror must publish a matching .sha256 next to
# its .tar.gz or rule checkv_db's hard-fail verification will (correctly)
# refuse to trust an unverified download.
CHECKV_SHA_URL = CHECKV_LINK.replace(".tar.gz", ".sha256") if CHECKV_LINK else ""

# geNomad database mirror. geNomad's own downloader hard-codes portal.nersc.gov —
# the same host as CheckV's database, frequently unreachable, with no --url option
# to point elsewhere — so BacFlux fetches the archive itself when a link is given.
# geNomad's authors publish the same database on Zenodo (linked from their own
# README), which is what the shipped default points at.
#
# Resolution order for the geNomad database, highest first:
#   1. directories.genomad_db  → rule genomad_db_local, nothing downloaded
#   2. links.genomad_link      → rule genomad_db fetches + verifies + extracts
#   3. neither                 → rule genomad_db falls back to geNomad's own
#                                downloader, i.e. portal.nersc.gov
# The link is checked only when geNomad is the phage caller. With VirSorter2,
# rule genomad_db is not defined, so nothing downloads from the link, and a link
# left in the config cannot stop the run.
GENOMAD_LINK = str(_links.get("genomad_link") or "").strip()
if PHAGE_CALLER == "genomad" and GENOMAD_LINK and not GENOMAD_LINK.endswith(".tar.gz"):
    sys.exit(
        f"[BacFlux] Invalid links.genomad_link: expected a .tar.gz archive, got "
        f"'{os.path.basename(urlparse(GENOMAD_LINK).path)}'. It must be the geNomad "
        f"DATABASE archive (genomad_db_v*.tar.gz), not the HMM or MSA archive that "
        f"sits beside it on the same Zenodo record."
    )

# Zenodo publishes an MD5 per file, not the .sha256 sidecar the CheckV and dbCAN
# mirrors carry, and we cannot add files to someone else's record — so the
# expected hash is configured directly rather than derived from the URL. Leaving
# it empty downloads without verification (logged, not silent); setting a link
# without updating the hash is the one case rule genomad_db refuses outright,
# because a stale hash is worse than an absent one.
GENOMAD_MD5 = str(_links.get("genomad_md5") or "").strip().lower()

# EcoFoldDB, the structure database of the trait profile (traits.run). Its
# authors publish it on Zenodo, which gives an MD5 per file, as for geNomad's
# database, so the link and the hash are read the same way, and rule trait_db
# checks the hash as rule genomad_db does.
#
# Resolution order for EcoFoldDB, highest first:
#   1. directories.ecofolddb_db → rule trait_db_local, nothing downloaded
#   2. links.ecofolddb_link     → rule trait_db fetches, checks and unpacks it
#   3. neither                  → the run stops here, at start-up, rather than
#                                 in a job: unlike geNomad, EcoFoldDB has no
#                                 downloader of its own to fall back on, so
#                                 there would be nothing to search.
# Both checks below are made only when traits.run is true. A link that is set is
# checked even when directories.ecofolddb_db takes precedence, as geNomad's is.
ECOFOLDDB_LINK = str(_links.get("ecofolddb_link") or "").strip()
ECOFOLDDB_MD5 = str(_links.get("ecofolddb_md5") or "").strip().lower()
if TRAITS_RUN:
    if ECOFOLDDB_LINK and not ECOFOLDDB_LINK.endswith(".tar.gz"):
        sys.exit(
            f"[BacFlux] Invalid links.ecofolddb_link: expected a .tar.gz archive, got "
            f"'{os.path.basename(urlparse(ECOFOLDDB_LINK).path)}'. It must be the "
            f"address of the archive itself (EcoFoldDB_v2.0.tar.gz on Zenodo record "
            f"16908168), not of the record's page or of Zenodo's API."
        )
    if not (ECOFOLDDB_LINK or ECOFOLDDB):
        sys.exit(
            "[BacFlux] traits.run is true, but neither links.ecofolddb_link nor "
            "directories.ecofolddb_db is set, so there is no EcoFoldDB to search. "
            "Set one of them (config/config.yaml ships with the Zenodo link), or set "
            "traits.run: false."
        )

# dbCAN: the link is REQUIRED (every mode annotates CAZymes) and must be a
# .tar.gz. The matching checksum URL is derived by swapping the suffix. Resolved
# once here (v1 did this inline per rule) so a bad link fails fast at parse time.
#
# It stays required when directories.dbcan_db names a copy of your own. Nothing
# is downloaded then, but the database folder in the output folder is still named
# after the link's archive (DBCAN_DB_ID below), and rule cazyme_gene_cluster
# reads the database under that name: the name is the run's record of which
# dbCAN release the copy is meant to be. "Required" is surprising next to a local
# copy, so the message says why. Both stops below are [BacFlux] messages that
# name the key and say what to give.
DBCAN_LINK = str(_links.get("dbcan_link") or "").strip()
if not DBCAN_LINK:
    sys.exit(
        "[BacFlux] links.dbcan_link is missing or empty, but every run needs it. "
        "BacFlux downloads dbCAN from it, and names the database folder it makes in "
        "the output folder (04.annotation/dbcan/<archive name>) after the link's "
        "archive. With a copy of your own in directories.dbcan_db nothing is "
        "downloaded, but that folder, made of links to your copy, is still named "
        "after the archive, as the run's record of which dbCAN release it used. "
        "Copy the link from config/config.yaml, or, with a copy of your own, give "
        "the link of the release it holds."
    )
# This check reads the whole link, the part after a "?" included. A link copied
# from Zenodo's download button ends in ?download=1 and stops here, so the
# message says to remove anything after .tar.gz; the address without it fetches
# the same file.
if not DBCAN_LINK.endswith(".tar.gz"):
    sys.exit(
        f"[BacFlux] Invalid links.dbcan_link: expected a link that ends in .tar.gz, "
        f"got '{os.path.basename(DBCAN_LINK)}'. BacFlux names the database folder "
        f"after the archive and, when it downloads, reads the checksum from the same "
        f"address ending in .sha256, so give the address of the dbCAN database "
        f"archive itself (dbcan_db_v*.tar.gz, as in config/config.yaml), with "
        f"nothing after .tar.gz (remove ?download=1, for example)."
    )
DBCAN_SHA_URL = DBCAN_LINK.replace(".tar.gz", ".sha256")

# Name the extracted-DB directory after the archive itself (strip .tar then .gz),
# so the folder version always matches whatever dbcan_link points at. The same
# approach is used for CheckV above. (v1 hard-coded "dbcan_db_v5.1.2", which
# would silently mismatch a link pointing at any other dbCAN version.) The
# sentinel (DBCAN_SENTINEL) is a small marker file holding the verified
# checksum. It is written only after verification passes, so Snakemake does not
# repeat the slow download/verify step, and no rule can start against a database
# whose check failed.
DBCAN_DB_ID    = os.path.splitext(os.path.splitext(os.path.basename(urlparse(DBCAN_LINK).path))[0])[0]
DBCAN_DB_DIR   = DIR_ANNOTATION + "/dbcan/" + DBCAN_DB_ID
DBCAN_SENTINEL = DBCAN_DB_DIR + "/.verified.sha256"

# CARD: needed only by the read-based AMR leg (shared/50_amr.smk), which exists
# only where the mode produces short reads (illumina, hybrid). Both CARD settings
# are read here, and only in those modes, so that nanopore and contigs, which
# never open CARD, cannot be stopped by a card_db left over from another project
# (the list above VS2DB in section 2 gives the general rule):
#   directories.card_db : a copy of CARD you already hold, checked like the other
#                         local copies (_resolve_optional_db_dir, section 2). When
#                         it is set, rule download_amr_db_local links it into the
#                         output folder and nothing is downloaded.
#   links.card_link     : the archive rule download_amr_db downloads. Required in
#                         these two modes unless directories.card_db is set: with
#                         a copy of your own, rule download_amr_db is not defined
#                         (shared/50_amr.smk), so nothing would read the link.
#                         With neither set, the run stops here, at parse time,
#                         naming both keys, instead of handing wget an empty
#                         address inside the download rule.
# Both stay "" in nanopore and contigs, where the CARD rules are not defined.
CARDDB = ""
CARD_LINK = ""
if HAS_SHORT_READS:
    CARDDB = _absolute_if_relative(_resolve_optional_db_dir(
        "card_db", "aro_index.tsv",
        "Point it at an extracted CARD database directory (containing aro_index.tsv, nucleotide_fasta_protein_homolog_model.fasta)."
    ))
    CARD_LINK = str(_links.get("card_link") or "").strip()
    if CARDDB:
        print(f"Using the local CARD database at '{CARDDB}'. Nothing will be downloaded.")
    elif not CARD_LINK:
        sys.exit(
            f"[BacFlux] mode={MODE} runs the read-based CARD AMR leg, which requires "
            "'links.card_link' to be set in the config, or 'directories.card_db' to "
            "name a copy of CARD you already hold."
        )

# PhiX: the small bacteriophage genome Illumina spikes into essentially every
# lane as a sequencing control. Its reads are real sequence from a different
# organism, so the short-read front ends map them out before assembly. Resolved
# here — rather than inline in the download rule as v1 did — because BOTH the
# illumina and hybrid front ends need it and both need the same check, so there is
# one copy of the validation instead of two. Modes without short reads never look
# at it.
PHIX_LINK = str(_links.get("phix_link") or "").strip()
if HAS_SHORT_READS and not PHIX_LINK:
    sys.exit(
        f"[BacFlux] mode={MODE} removes PhiX spike-in reads before assembly, which "
        "requires 'links.phix_link' to be set in the config."
    )

# UniVec, for the adapter screen of the finished genome: rule univec_illumina
# (shared/20_qc.smk) downloads it and keeps its Illumina adapter records. Read in
# every mode, because the screen runs in all four. Both keys are optional: a config
# without them, such as one written for an earlier BacFlux, gets UniVec build 10.1
# from NCBI's archive and that file's checksum. The archive copy of a build does not
# change, which is why the default points at it rather than at the current UniVec,
# which NCBI replaces from time to time. NCBI publishes no checksum for UniVec, so the
# default below was computed from the file itself with sha256sum. Change both keys
# together: a file that does not match the checksum stops the run, and the message
# gives the checksum to put in.
UNIVEC_DEFAULT_LINK = "https://ftp.ncbi.nlm.nih.gov/pub/UniVec/archive/10.1/UniVec"
UNIVEC_DEFAULT_SHA256 = "687d8aa872d4ee215c9e0b3b004d0ee709fb243436d36d159a3f0ac5c25b5e36"
UNIVEC_LINK = str(_links.get("univec_link") or "").strip() or UNIVEC_DEFAULT_LINK
UNIVEC_SHA256 = str(_links.get("univec_sha256") or "").strip().lower() or UNIVEC_DEFAULT_SHA256
if not re.fullmatch(r"[0-9a-f]{64}", UNIVEC_SHA256):
    sys.exit(
        "[BacFlux] links.univec_sha256 must be the SHA-256 checksum of the file at "
        "links.univec_link: 64 hexadecimal characters (got: "
        f"{_links.get('univec_sha256')!r})."
    )


# ───────── 8. Long-read assembly and polishing options ─────────
# Flye and Medaka only exist in the long-read modes, so their parameter
# resolution — and its several prints — is gated on HAS_LONG_READS. The
# short-read and contigs modes leave the three exposed names (USE_MEDAKA,
# MEDAKA_MODEL, FLYE_INPUT_MODE) as None.
#
# v1→v2 change: these parameters used to be flat (parameters.flye_input_mode,
# parameters.medaka_model). In v2 they are namespaced per mode, so we read
# config["parameters"][MODE] (i.e. parameters.nanopore.* or parameters.hybrid.*).
if HAS_LONG_READS:
    _lr_params = (config.get("parameters", {}) or {}).get(MODE, {}) or {}
    # medaka_model is NOT checked with _stop_on_yaml_bool (section 0): for this
    # one word key a bare true or false is a real choice, true = infer the model
    # and false = skip Medaka (see medaka_disabled in section 5b).
    _medaka_model_raw = _lr_params.get("medaka_model")             # None => infer, NOT skip
    _flye_input_mode_raw = _lr_params.get("flye_input_mode", "auto")
    # flye_input_mode has no on/off meaning, so a bare on/off/yes/no/true/false
    # stops the run with a message that says how YAML read it (section 0).
    _stop_on_yaml_bool(
        f"parameters.{MODE}.flye_input_mode", _flye_input_mode_raw,
        "auto, nano-raw or nano-hq",
    )

    # Decide whether Medaka runs at all. Only an explicit false-like value skips
    # it; None/auto/empty mean "run Medaka and infer the model".
    USE_MEDAKA = not medaka_disabled(_medaka_model_raw)
    MEDAKA_MODEL = None
    FLYE_INPUT_MODE = "--nano-hq"

    # An empty Flye mode is treated as auto (safest default for ONT assemblies).
    if _flye_input_mode_raw is None or str(_flye_input_mode_raw).strip() == "":
        _flye_input_mode_raw = "auto"
    FLYE_MODE_KEY = str(_flye_input_mode_raw).strip().lower()
    FLYE_MODE_MAP = {"nano-raw": "--nano-raw", "nano-hq": "--nano-hq"}
    # Any other word (a typing error, or a Flye mode BacFlux does not offer, such
    # as nano-corr) stops the run with a [BacFlux] message that names the key, the
    # value as read (in lower case, as compared) and the three words it takes.
    if FLYE_MODE_KEY not in {"auto", *FLYE_MODE_MAP.keys()}:
        sys.exit(
            f"[BacFlux] parameters.{MODE}.flye_input_mode is '{FLYE_MODE_KEY}', which is "
            f"not one of: auto, nano-raw, nano-hq. Write one of these three, or leave "
            f"it blank for auto, which gives Flye --nano-hq, or --nano-raw when "
            f"parameters.{MODE}.medaka_model names a fast model."
        )

    # Announce the Medaka decision and capture an explicit model name if given.
    if not USE_MEDAKA:
        print("Medaka disabled via config. Skipping ONT consensus polishing.")
    elif has_explicit_medaka_model(_medaka_model_raw):
        # str() first: a bare number in YAML (medaka_model: 507) loads as int, and
        # calling .strip() on it directly would crash. has_explicit_medaka_model
        # already stringifies, so a numeric-looking model tag is a valid name here.
        MEDAKA_MODEL = str(_medaka_model_raw).strip()
        print(f"The 'medaka_model' parameter is specified with value: '{MEDAKA_MODEL}'.")
    else:
        print("Medaka model will be inferred automatically from FASTQ headers.")

    # ── Early Medaka-model validation (rule check_medaka_model) ──
    # Medaka polishing is one of the LAST steps of a long-read run, so a bad model
    # (a typo, or one dropped in a newer Medaka) used to fail only after the
    # assembler had already run for an hour+. check_medaka_model
    # (shared/12_medaka_check.smk) validates the model right after read filtering
    # and gates the assembler on it, and writes the confirmed/resolved name here
    # for long_read_consensus to reuse — so the model is resolved once and a bad
    # one fails in seconds. See scripts/12_medaka_check/medaka_model_check.py.
    MEDAKA_CHECK_SCRIPT   = os.path.join(WORKFLOW_DIR, "scripts", "12_medaka_check", "medaka_model_check.py")
    MEDAKA_MODEL_RESOLVED = DIR_ASSEMBLY + "/{sample}/{sample}_medaka_model.txt"
    # Opt-in middle option: when an EXPLICIT model is invalid, fall back to
    # auto-inference instead of failing. Default off — an explicit choice is
    # honoured or reported, never silently swapped for a guess.
    MEDAKA_MODEL_FALLBACK_AUTO = _config_bool(
        f"parameters.{MODE}.medaka_model_fallback_auto",
        _lr_params.get("medaka_model_fallback_auto"), False,
    )

    # In auto mode only an explicit *fast* Medaka model switches Flye to
    # --nano-raw (fast basecalling => noisier reads); otherwise assume
    # high-quality ONT reads and use --nano-hq.
    if FLYE_MODE_KEY == "auto":
        if MEDAKA_MODEL is not None and "fast" in MEDAKA_MODEL.lower():
            FLYE_INPUT_MODE = "--nano-raw"
            print("Flye input mode set automatically to '--nano-raw' based on the explicit Medaka fast model.")
        else:
            FLYE_INPUT_MODE = "--nano-hq"
            print("Flye input mode set automatically to '--nano-hq'.")
    else:
        FLYE_INPUT_MODE = FLYE_MODE_MAP[FLYE_MODE_KEY]
        print(f"Flye input mode overridden via config with value: '{FLYE_INPUT_MODE}'.")

    # ── ONT adapter and barcode trimming (shared/05_ont_adapters.smk) ──
    # parameters.<mode>.ont_adapter decides whether, and how, the sequencing adapter
    # and the barcode block that follows it are trimmed from the ONT reads before
    # Filtlong (docs/methods_ont_adapters.md):
    #   detect (the default; also a blank or missing key): rule find_ont_adapter works
    #             the sequence out from the reads, or decides there is nothing to
    #             trim, and the reads are then copied unchanged.
    #   off:      no trimming; Filtlong reads the raw reads. An unquoted off, no or
    #             false (YAML's boolean false) means off too.
    #   a DNA sequence of 20 to 200 bases of A, C, G and T: trimmed as written.
    # An unquoted on, yes or true names none of these and stops the run (section 0),
    # as it does for parameters.decontamination.mode. A sequence that is a short unit
    # repeated end to end (a homopolymer, a microsatellite) is refused: trimming it
    # would cut genome from the read ends. The two checks of a sequence come from
    # find_ont_adapter.py itself, loaded here as a module (importlib finds the file by
    # its path, makes an empty module from it and runs the file's code into it), so
    # that this start-up check and the rule apply the same rules. Python would cache the
    # loaded file as bytecode in a __pycache__ folder beside it, inside the repository;
    # sys.dont_write_bytecode switches that off for the load and is then put back.
    _ont_adapter_raw = _lr_params.get("ont_adapter")
    if _ont_adapter_raw is False:
        _ont_adapter_raw = "off"
    _stop_on_yaml_bool(
        f"parameters.{MODE}.ont_adapter", _ont_adapter_raw,
        "detect, off, or the DNA sequence to trim",
    )
    _ont_adapter_word = "" if _ont_adapter_raw is None else str(_ont_adapter_raw).strip()
    if _ont_adapter_word == "" or _ont_adapter_word.lower() == "detect":
        ONT_ADAPTER_SETTING = "detect"
    elif _ont_adapter_word.lower() == "off":
        ONT_ADAPTER_SETTING = "off"
    else:
        _ont_bytecode_setting = sys.dont_write_bytecode
        sys.dont_write_bytecode = True
        _ont_spec = importlib.util.spec_from_file_location("find_ont_adapter", ONT_ADAPTER_SCRIPT)
        _ont_module = importlib.util.module_from_spec(_ont_spec)
        _ont_spec.loader.exec_module(_ont_module)
        sys.dont_write_bytecode = _ont_bytecode_setting
        _ont_sequence = _ont_module.clean_sequence(_ont_adapter_word)
        if _ont_sequence is None or not 20 <= len(_ont_sequence) <= 200:
            sys.exit(
                f"[BacFlux] parameters.{MODE}.ont_adapter must be detect, off, or the DNA "
                "sequence to trim, 20 to 200 bases of A, C, G and T (got: "
                f"{_ont_adapter_raw!r})."
            )
        if _ont_module.is_tandem_repeat(_ont_sequence):
            sys.exit(
                f"[BacFlux] parameters.{MODE}.ont_adapter is {_ont_sequence}, a short unit "
                "repeated end to end, not an adapter. Trimming it would cut genome from "
                "the read ends."
            )
        if _ont_module.ADAPTER_CORE not in _ont_sequence:
            print(
                f"[BacFlux] NOTE parameters.{MODE}.ont_adapter does not contain the core of "
                f"the ONT adapter ({_ont_module.ADAPTER_CORE}); it is trimmed as written."
            )
        if len(_ont_sequence) < _ont_module.MIN_SPLIT_LENGTH:
            print(
                f"[BacFlux] NOTE parameters.{MODE}.ont_adapter is shorter than "
                f"{_ont_module.MIN_SPLIT_LENGTH} bp, so fastplong trims it at the read ends "
                "only and does not split reads where it occurs in the middle (a short "
                "sequence matches genome by chance)."
            )
        ONT_ADAPTER_SETTING = _ont_sequence
    # ONT_ADAPTER_TRIM is the switch the rest of the workflow reads: true puts the
    # three rules of shared/05_ont_adapters.smk in the DAG and makes Filtlong read the
    # trimmed reads (FILTLONG_INPUT, defined after sample discovery in section 9).
    ONT_ADAPTER_TRIM = ONT_ADAPTER_SETTING != "off"
    if ONT_ADAPTER_SETTING == "detect":
        print("ONT adapter trimming: the adapter and barcode are worked out from the reads (ont_adapter: detect).")
    elif ONT_ADAPTER_SETTING == "off":
        print("ONT adapter trimming: off; Filtlong reads the raw ONT reads.")
    else:
        print(f"ONT adapter trimming: the sequence written in parameters.{MODE}.ont_adapter ({len(ONT_ADAPTER_SETTING)} bp).")

    # ── The two long-read modes differ ONLY in these wiring constants ──
    # Expressing the difference here, once, is what lets the Flye / dnaapler /
    # Medaka rules be byte-identical in rules/nanopore/ and rules/hybrid/. They
    # live in THIS section, not with the other front-end paths in section 4b,
    # because two of them depend on USE_MEDAKA, which is resolved just above.
    #
    # All three are PARSE-TIME constants, so the DAG is fixed before the run
    # starts and `snakemake -n` shows the real chain. v1 used input FUNCTIONS
    # (final_contigs(wc), polishing_input_contigs(wc)) that re-read the config
    # while the DAG was being built.
    if MODE == "nanopore":
        # Medaka polishes AFTER the contamination screen (v1 behaviour).
        MEDAKA_INPUT = DECONTAM_CONTIGS
        # What finalize_contigs copies to FINAL_CONTIGS.
        FINALIZE_SOURCE = MEDAKA_CONSENSUS if USE_MEDAKA else DECONTAM_CONTIGS
    else:  # hybrid
        # No screen removes contigs from the ONT assembly: hybrid filters the
        # Illumina draft, and the screen of the delivered genome only writes a
        # keep or remove verdict for each contig (screen_final_contigs,
        # shared/10_decontam.smk).
        # So Medaka polishes the reoriented assembly directly; there is no
        # filtered version to wait for.
        MEDAKA_INPUT = DNAAPLER_FIXED
        # What Polypolish corrects, and therefore what becomes FINAL_CONTIGS.
        POLISH_INPUT = MEDAKA_CONSENSUS if USE_MEDAKA else DNAAPLER_FIXED
else:
    # Short-read-only and contigs modes never touch Flye/Medaka, and have no ONT
    # reads to trim.
    USE_MEDAKA = None
    MEDAKA_MODEL = None
    FLYE_INPUT_MODE = None
    ONT_ADAPTER_SETTING = "off"
    ONT_ADAPTER_TRIM = False

# The read-level files the adapter screen of the finished genome (rules
# adapter_search_input and screen_adapters, shared/20_qc.smk) takes in when BacFlux
# trimmed this run's ONT reads: the sequences that were trimmed (searched for in the
# genome too, which catches a barcode no published list holds), and the scan's and the
# check's numbers (for the MultiQC Adapters table). Lists, so that a run without
# trimming gets empty lists: an empty input adds no DAG edge, and Snakemake writes it
# as nothing at all in the command, which the screen script reads as "not given".
if ONT_ADAPTER_TRIM:
    ADAPTER_SCREEN_TRIMMED = [ONT_ADAPTER_SEQUENCE]
    ADAPTER_SCREEN_CHOICE  = [ONT_ADAPTER_CHOICE]
    ADAPTER_SCREEN_CHECK   = [ONT_ADAPTER_CHECK]
else:
    ADAPTER_SCREEN_TRIMMED = []
    ADAPTER_SCREEN_CHOICE  = []
    ADAPTER_SCREEN_CHECK   = []


# ───────────────── 9. Per-mode sample discovery ────────────────
# Only the ACTIVE mode's branch runs: only it touches the filesystem (globs its
# input directory) and only it can exit on "no input" / "bad sample name". The
# other three modes' discovery never fires — which is what lets one Snakefile
# serve four kinds of input without an illumina run tripping over an empty
# nanopore_dir.
FASTQ_SUFFIXES = ("fastq", "fq", "fastq.gz", "fq.gz")
FASTA_SUFFIXES = ("fasta", "fa", "fna")


def _require_input_dir(config_key):
    # Resolve one input directory from config["input"][config_key], and fail
    # clearly if it is unset or does not exist. Called once per required input
    # directory for the active mode (hybrid needs two).
    inputs = config.get("input", {}) or {}
    value = str(inputs.get(config_key) or "").strip()
    if not value:
        sys.exit(f"[BacFlux] mode={MODE} requires 'input.{config_key}' to be set in the config.")
    if not os.path.isdir(value):
        sys.exit(f"[BacFlux] input.{config_key} is not an existing directory: {value!r}")
    return value


def _check_sample_names(samples):
    # Reject sample names that would break wildcards or paths, or that Bakta would
    # refuse as a locus-tag prefix, and echo each accepted sample so the user can
    # confirm the batch before it runs. The stop message lists the characters that
    # are not allowed, each in quotes (repr), so a space shows as ' ' instead of
    # being invisible; a character outside ASCII is also named by its Unicode code
    # and name (just below).
    #   Takes in: the sample names that discovery (just below) found in the input
    #             folder of the mode.
    #   Produces: nothing; it stops the run on the first bad name, in sorted order,
    #             or prints one line per sample. Start-up code, part of no rule.
    for sample in sorted(samples):
        bad_chars = sorted(set(char for char in sample if char in BAD_CHARS))
        if bad_chars:
            shown = " ".join(repr(char) for char in bad_chars)
            sys.exit(
                f"[BacFlux] Sample name '{sample}' contains characters that are not "
                f"allowed ({shown}). Rename the input files."
            )
        # A character outside plain ASCII stops the run too, whatever it is. The
        # sample name becomes Bakta's locus-tag prefix (bakta_locus_tag, section
        # 5b), which keeps every character Python counts as a letter or a number
        # (str.isalnum: ü and α, but also ² and ½) and turns any other character
        # into "_". Bakta's pattern for that prefix is [A-Za-z\d_.-]: ASCII
        # letters, the ordinary (decimal) digits of any script, _ . and -. So a
        # letter outside ASCII (the ü of Stamm_ü1, an é, a Greek letter), or a
        # numeral that is not an ordinary digit (the superscript two of isolate²,
        # a fraction such as ½), would pass every other check and stop Bakta only
        # when the annotation step starts, after the assembly and the
        # contamination screen. Other characters outside ASCII would get through
        # Bakta: an ordinary digit of another script, such as the Arabic-Indic
        # three (written \u0663 in Python), because Bakta's \d matches those; and
        # a symbol, a space or an invisible character, which the locus tag turns
        # into "_" (an en dash, a no-break space, a zero-width space, a degree
        # sign, a curly apostrophe, a multiplication sign). This check refuses
        # them as well, to keep the rule plain: ASCII only, for every character.
        # repr shows an invisible character by its code, so a zero-width space
        # appears in the message as '\u200b'.
        non_ascii = sorted(set(char for char in sample if not char.isascii()))
        if non_ascii:
            # Each refused character is shown in quotes (repr), then by its Unicode
            # code and name, e.g. 'ü' U+00FC LATIN SMALL LETTER U WITH DIAERESIS.
            # The name tells apart characters that look alike, such as an en dash
            # (U+2013 EN DASH) and the hyphen that Bakta accepts, and it names a
            # combining accent (U+0301, the separate accent some Mac file systems
            # use to store é as e plus accent), which would otherwise show as a
            # lone mark. unicodedata, part of Python's standard library, gives the
            # name; a character without one (a control character, say) is shown
            # as "no name".
            shown_parts = []
            for char in non_ascii:
                unicode_name = unicodedata.name(char, "no name")
                shown_parts.append(f"{char!r} U+{ord(char):04X} {unicode_name}")
            shown = ", ".join(shown_parts)
            sys.exit(
                f"[BacFlux] Sample name '{sample}' contains characters outside plain "
                f"ASCII ({shown}). BacFlux accepts only plain ASCII characters in a "
                f"sample name: the name becomes Bakta's locus-tag prefix, and Bakta "
                f"refuses some characters outside ASCII there, such as a letter (ü, "
                f"α) or a numeral that is not an ordinary digit (², ½). Rename the "
                f"input files using ASCII characters only (ü as ue, say)."
            )
        print(f"Sample {sample} will be processed.")


def _require_r2_mates(samples, illumina_dir, short_extn):
    # Illumina input is paired; discovery keys off R1, so verify each sample also
    # has its R2 mate before the run rather than failing deep in a rule later.
    # (Deliberate v1→v2 change: BacFlux v1 illumina did NOT check this and would
    # fail later in map_phix; the hybrid v1 workflow did check it. v2 applies the
    # friendlier early check to both short-read modes.)
    for sample in samples:
        r2_path = os.path.join(illumina_dir, f"{sample}_R2.{short_extn}")
        if not os.path.exists(r2_path):
            sys.exit(f"[BacFlux] Missing Illumina mate pair for sample '{sample}': {r2_path}")


if MODE == "illumina":
    # Illumina PE: discover samples from R1 files; R2 path is rebuilt per sample.
    ILLUMINA_DIR = _require_input_dir("illumina_dir")
    _samples, _exts = glob_wildcards(os.path.join(ILLUMINA_DIR, "{sample}_R1.{extn}"))
    SHORT_EXTN = validate_extensions("illumina", _exts, FASTQ_SUFFIXES)
    SAMPLES = sorted(set(_samples))
    _check_sample_names(SAMPLES)
    _require_r2_mates(SAMPLES, ILLUMINA_DIR, SHORT_EXTN)
    R1 = "{sample}_R1." + SHORT_EXTN
    R2 = "{sample}_R2." + SHORT_EXTN

elif MODE == "nanopore":
    # ONT long reads: discover from files named {sample}_ont.{extn}.
    NANOPORE_DIR = _require_input_dir("nanopore_dir")
    _samples, _exts = glob_wildcards(os.path.join(NANOPORE_DIR, "{sample}_ont.{extn}"))
    LONG_EXTN = validate_extensions("nanopore", _exts, FASTQ_SUFFIXES)
    SAMPLES = sorted(set(_samples))
    _check_sample_names(SAMPLES)
    ONT = "{sample}_ont." + LONG_EXTN

elif MODE == "hybrid":
    # Hybrid: Illumina and ONT are discovered independently (from two separate
    # directories in v2) and then intersected — a sample must have BOTH.
    ILLUMINA_DIR = _require_input_dir("illumina_dir")
    NANOPORE_DIR = _require_input_dir("nanopore_dir")
    _short_samples, _short_exts = glob_wildcards(os.path.join(ILLUMINA_DIR, "{sample}_R1.{extn}"))
    _long_samples, _long_exts = glob_wildcards(os.path.join(NANOPORE_DIR, "{sample}_ont.{extn}"))
    if not _short_samples:
        sys.exit(f"[BacFlux] no Illumina R1 files found in {ILLUMINA_DIR}.")
    if not _long_samples:
        sys.exit(f"[BacFlux] no ONT files found in {NANOPORE_DIR}.")
    SHORT_EXTN = validate_extensions("illumina", _short_exts, FASTQ_SUFFIXES)
    LONG_EXTN = validate_extensions("nanopore", _long_exts, FASTQ_SUFFIXES)

    # Make a mismatched pairing explicit instead of letting a missing mate become
    # a confusing rule error later.
    _missing_long = sorted(set(_short_samples) - set(_long_samples))
    _missing_short = sorted(set(_long_samples) - set(_short_samples))
    if _missing_long or _missing_short:
        _message = ["[BacFlux] hybrid mode needs Illumina and ONT reads for every sample."]
        if _missing_long:
            _message.append("Missing ONT files for the following samples:")
            _message += [f"  - {s}" for s in _missing_long]
        if _missing_short:
            _message.append("Missing Illumina R1 files for the following samples:")
            _message += [f"  - {s}" for s in _missing_short]
        sys.exit("\n".join(_message))

    SAMPLES = sorted(set(_short_samples) & set(_long_samples))
    _check_sample_names(SAMPLES)
    _require_r2_mates(SAMPLES, ILLUMINA_DIR, SHORT_EXTN)
    R1 = "{sample}_R1." + SHORT_EXTN
    R2 = "{sample}_R2." + SHORT_EXTN
    ONT = "{sample}_ont." + LONG_EXTN

elif MODE == "contigs":
    # Pre-assembled genomes: discover from {sample}.{extn}. glob_wildcards is
    # GREEDY on {sample}, so the LAST dot splits off the extension: a dotted name
    # like "my.genome.fasta" is read as sample="my.genome", extn="fasta" and is
    # ACCEPTED (the dot stays in the sample name). This matches v1 FastaFlux,
    # which used the same pattern. Dotted sample names flow safely through paths
    # and locus tags; add an explicit check here if you ever need to forbid them.
    CONTIGS_DIR = _require_input_dir("contigs_dir")
    _samples, _exts = glob_wildcards(os.path.join(CONTIGS_DIR, "{sample}.{extn}"))
    CONTIGS_EXTN = validate_extensions("contigs", _exts, FASTA_SUFFIXES)
    SAMPLES = sorted(set(_samples))
    _check_sample_names(SAMPLES)
    CONTIGS = "{sample}." + CONTIGS_EXTN


# ── The reads Filtlong starts from (long-read modes) ──
# Rule filter_long_reads (nanopore/10_reads.smk and hybrid/30_ont_reads.smk) reads
# FILTLONG_INPUT: the reads fastplong trimmed (TRIMMED_LONG, rule trim_ont_adapters
# in shared/05_ont_adapters.smk) unless parameters.<mode>.ont_adapter is off, and then
# the sample's raw ONT FASTQ. A parse-time constant, like FINALIZE_SOURCE in section
# 8, so the DAG is fixed before the run starts and `snakemake -n` shows the real
# chain. Defined here, after sample discovery, because the raw file's name pattern
# (ONT, under NANOPORE_DIR) is only known now. The raw NanoPlot profile keeps reading
# the raw file: it describes the reads as delivered.
#
# Upgrading an output folder made before v2.2.0: with trimming on, Filtlong's input is
# a new file, so Filtlong, Flye and every later step run again for every long-read
# sample, even when the scan finds nothing to trim (the copy fastplong then makes is
# still a new file, and Snakemake compares file times, not contents). ont_adapter: off
# keeps the earlier input, and with it the earlier assembly.
if HAS_LONG_READS:
    FILTLONG_INPUT = TRIMMED_LONG if ONT_ADAPTER_TRIM else os.path.join(NANOPORE_DIR, ONT)


# ─────────── 9b. Global {sample} wildcard constraint ───────────
# Pin the {sample} wildcard to the exact set of discovered sample names. Without
# this, {sample} defaults to ".+" (matches anything, even "/"), which lets a
# fixed path component collide with a per-sample rule — e.g. the shared
# 04.annotation/antismash/databases directory could be "claimed" by the
# per-sample antismash rule with sample="databases", and likewise the dbCAN DB
# folder. Restricting {sample} to real sample names removes that whole class of
# accidental rule collisions across every module at once, in one place.
# Fallback to ".+" when no samples are discovered (e.g. the bare skeleton at
# parse time) so the directive is always valid; no {sample} job runs in that case.
if SAMPLES:
    _SAMPLE_CONSTRAINT = "|".join(re.escape(s) for s in SAMPLES)
else:
    _SAMPLE_CONSTRAINT = r".+"


wildcard_constraints:
    sample=_SAMPLE_CONSTRAINT


# ──────── 9c. Medaka model against the reads' flow cell ────────
# A Medaka model is trained on reads from one kind of flow cell (R9.4.1, R10.4.1,
# ...), and a model made for another flow cell adds errors instead of removing
# them: on public R9.4.1 reads the R10.4.1 bacterial model left 115 pseudogenes in
# the annotation, the R9.4.1 model 37 (docs/methods_medaka_model.md, "Reads from
# R9.4.1 flow cells"). In auto mode Medaka matches the model to the reads itself.
# When parameters.<mode>.medaka_model names a model, nothing else would notice a
# mismatch: rule check_medaka_model only checks that the name exists.
#
# So here, while Snakemake reads the workflow, the flow cell that model is for is
# compared with the flow cell the basecaller wrote into the headers of each
# sample's first 100 ONT reads. MinKNOW, Guppy and Dorado write it; reads
# downloaded from SRA or ENA carry none and are not checked. The comparison lives
# in medaka_model_check.py, header_flowcell_warning(), loaded here as
# find_ont_adapter.py is in section 8, with bytecode caching switched off for the
# same reason. A mismatch prints a [BacFlux] WARNING naming the sample, the model
# and the basecaller model, and the run goes on, because an explicit choice is
# honoured. Reading 100 reads per sample takes milliseconds. This is start-up code,
# part of no rule, so adding or changing it re-runs no step.
# Takes in: MEDAKA_MODEL and MEDAKA_CHECK_SCRIPT (section 8), and SAMPLES,
#           NANOPORE_DIR and ONT (section 9).
# Produces: console lines only.
if HAS_LONG_READS and USE_MEDAKA and MEDAKA_MODEL is not None:
    _medaka_bytecode_setting = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    _medaka_spec = importlib.util.spec_from_file_location("medaka_model_check", MEDAKA_CHECK_SCRIPT)
    _medaka_module = importlib.util.module_from_spec(_medaka_spec)
    _medaka_spec.loader.exec_module(_medaka_module)
    sys.dont_write_bytecode = _medaka_bytecode_setting
    for _sample in SAMPLES:
        _sample_reads = os.path.join(NANOPORE_DIR, ONT.format(sample=_sample))
        _flowcell_warning = _medaka_module.header_flowcell_warning(
            _sample, MEDAKA_MODEL, _sample_reads, f"parameters.{MODE}.medaka_model"
        )
        if _flowcell_warning is not None:
            print(_flowcell_warning)


# ───────────────────── 10. Rule-all targets ────────────────────
# all_targets() is what `rule all` requests. It is the one place 00_common has
# to know downstream output names (acceptable, and matches MetaFlux).
#
# The list is built as if the repository were complete, and it must never be
# empty: a rule all that asks for nothing still runs, as a job of its own, and
# the run would be reported as a success with nothing made. A copy without this
# mode's front-end rule files therefore never reaches rule all, so all_targets()
# is never called: the Snakefile includes this file in its step 1 (this section
# runs too, and only defines the functions below), then stops in its step 2,
# when workflow/rules/<MODE>/ holds no rule file.


def _frontend_targets_for(mode):
    # Front-end leaf targets. Every mode guarantees the canonical finished
    # assembly (FINAL_CONTIGS); on top of that, ANYTHING a front end produces
    # that no other rule consumes has to be asked for BY NAME here, or Snakemake
    # will simply never build it.
    #
    # We branch on the capability FLAGS rather than on the `mode` argument,
    # so the intent reads as "this mode has long reads" instead of enumerating
    # mode names. The parameter is kept only so the call site in all_targets()
    # does not change.
    targets = list(expand(FINAL_CONTIGS, sample=SAMPLES))

    if HAS_SHORT_READS:
        # Listed explicitly for clarity even though multiqc already depends on it.
        targets += expand(FASTP_JSON, sample=SAMPLES)

    if HAS_LONG_READS:
        # The two NanoPlot report directories (multiqc pulls these in too).
        targets += expand(NANOPLOT_RAW_DIR, sample=SAMPLES)
        targets += expand(NANOPLOT_FILT_DIR, sample=SAMPLES)
        # ORPHAN without this line: the replicon AUDIT table is terminal — nothing
        # reads it — so it would never be produced. (BAKTA_REPLICONS itself is not
        # an orphan: rule annotation consumes it. FLYE_INFO and DNAAPLER_SUMMARY
        # are not orphans either, now that build_replicons reads them.)
        targets += expand(BAKTA_REPLICONS_AUDIT, sample=SAMPLES)

    if ONT_ADAPTER_TRIM:
        # The count of adapters left in the reads Filtlong kept (rule
        # check_ont_trimming, shared/05_ont_adapters.smk). screen_adapters reads it
        # too; it is named here so that it is always made, and checked, on its own.
        # The scan's four files come from the job that the trimming needs anyway.
        targets += expand(ONT_ADAPTER_CHECK, sample=SAMPLES)

    if IS_HYBRID:
        # ORPHAN without this line: the Snippy comparison of the ONT stages
        # against the Illumina assembly is a terminal report.
        targets += expand(SNPS_SUMMARY, sample=SAMPLES)

    return targets


def _downstream_targets():
    # The shared deliverables — 02.assembly/eval and 03.* – 09.* — produced by the
    # rules in rules/shared/. Identical across modes (that is the whole point of
    # the shared stage layout), apart from the conditional legs at the bottom:
    # mapping QC, the CARD read-mapping leg, the opt-in Baktfold and trait layers,
    # and the mobilome module.
    targets = [
        # 02.assembly/eval — assembly + genome QC leaves. Listed explicitly
        # because v1's `rule all` listed them in all four workflows, and because
        # CheckM is NOT on the path to anything else: GTDB-Tk now reads the staged
        # genomes directly (not CheckM's output), so without this line CheckM
        # would only be reached indirectly, via MultiQC.
        *expand(QC_GENOME_TABLE, sample=SAMPLES),
        *expand(QUAST_DIR,       sample=SAMPLES),
        *expand(CHECKM_STATS,    sample=SAMPLES),
        # The adapter screen's locus table (rule screen_adapters, shared/20_qc.smk),
        # in every mode. ORPHAN without this line: MultiQC reads only the screen's
        # one-row table, which the same job writes, so a deleted locus table would
        # otherwise never be made again. The same holds for UniVec's PROVENANCE.txt,
        # which no rule reads: named, a deleted one is fetched again with UniVec (a
        # 1.7 MB download, and every sample's screen after it, seconds each).
        *expand(ADAPTER_SCREEN,  sample=SAMPLES),
        UNIVEC_PROVENANCE,
        # 03.taxonomy — GTDB-Tk (one output directory per sample)
        *expand(DIR_TAXONOMY + "/{sample}", sample=SAMPLES),
        # 04.annotation — Bakta, eggNOG, antiSMASH, dbCAN (shared DB + per sample)
        *expand(DIR_ANNOTATION + "/bakta/{sample}", sample=SAMPLES),
        *expand(DIR_ANNOTATION + "/eggnog/{sample}", sample=SAMPLES),
        *expand(DIR_ANNOTATION + "/antismash/{sample}", sample=SAMPLES),
        DBCAN_DB_DIR,
        *expand(DIR_ANNOTATION + "/dbcan/{sample}", sample=SAMPLES),
        # 05.amr — ABRicate: one TSV per database plus the per-sample summary
        *expand(DIR_AMR + "/abricate/{sample}/{db}.tsv", sample=SAMPLES, db=DATABASES),
        *expand(DIR_AMR + "/abricate/{sample}/AMR_summary.txt", sample=SAMPLES),
        # 06.plasmids — terminal plasmid deliverable depends on the phage caller:
        #   geNomad opt-in → the Platon+geNomad concordance TSV (pulls in both
        #                    Platon via PLATON_DIR and geNomad via GENOMAD_DIR).
        #   default        → Platon's verified_plasmids.txt (Platon-only; geNomad
        #                    never runs, so there is no concordance to build).
        # Whichever is the terminal target, plasmid_search always runs.
        *expand(PLASMID_CONCORDANCE if PHAGE_CALLER == "genomad" else PLATON_VERIFIED, sample=SAMPLES),
        # 07.phages — CheckV (unconditional; it pulls in whichever caller ran:
        # geNomad's virus FASTA when opted in, else VirSorter2's).
        *expand(DIR_PHAGES + "/checkv/{sample}", sample=SAMPLES),
        # 09.report — MultiQC
        DIR_REPORT + "/multiqc_report.html",
        # 10.workbooks — one AMR workbook per strain, in every run. Without the
        # opt-in mobilome module it still reports the database hits and their
        # plasmid and phage context; its ICE/IME columns then read not_assessed.
        *expand(AMR_WORKBOOK, sample=SAMPLES),
    ]
    # Mapping QC exists wherever real reads were mapped. Contigs mode maps the
    # contigs against themselves purely to give BlobTools a coverage track, and a
    # Qualimap report on a self-alignment says nothing — so it has none.
    if HAS_READS:
        targets += [*expand(QUALIMAP_DIR, sample=SAMPLES)]
    # CARD read-mapping AMR leg exists only where short reads are produced.
    if HAS_SHORT_READS:
        targets += [
            *expand(DIR_AMR + "/mapping/{sample}/{sample}_covstats.tsv", sample=SAMPLES),
            *expand(DIR_AMR + "/mapping/{sample}/{sample}_AMR_legend.tsv", sample=SAMPLES),
            # The annotated report: both identity settings joined, with CARD's own
            # classification attached. Unlike the two lines above, this one comes
            # from a SEPARATE rule (card_mapping_report), so asking for it here is
            # what puts it in the DAG at all — drop the line and the report is
            # never built.
            *expand(DIR_AMR + "/mapping/{sample}/{sample}_CARD_report.tsv", sample=SAMPLES),
        ]
    # Structure-based names (Baktfold) are opt-in and default OFF: baktfold.run is
    # what puts one 04.annotation/baktfold/{sample} directory per sample in this
    # list, and with it rule structure_annotation and its database rule.
    if BAKTFOLD_RUN:
        targets += expand(DIR_ANNOTATION + "/baktfold/{sample}", sample=SAMPLES)
    # The trait profile (EcoFoldDB) is opt-in and default OFF: traits.run is what
    # puts these files in this list, and with them every trait rule and, for its
    # ProstT5 model, the Baktfold database rule. The three per-sample tables come
    # from one job, so asking for one would build all three. Each is named
    # anyway, because each is read on its own: the profile holds the calls, the
    # genes table the evidence behind each one, and the audit why each trait was
    # or was not called (every filtering decision stays visible). Snakemake
    # checks only the files that are named here or that a later rule reads, so a
    # table left unnamed would not be made again if it alone were deleted. No
    # rule reads the cross-sample summary: MultiQC asks only for its _mqc twin,
    # which the same job writes, so it is named here for the same reason.
    if TRAITS_RUN:
        targets += [
            *expand(TRAIT_PROFILE, sample=SAMPLES),
            *expand(TRAIT_PROFILE_AUDIT, sample=SAMPLES),
            *expand(TRAIT_GENES, sample=SAMPLES),
            *expand(TRAIT_PROVENANCE, sample=SAMPLES),
            TRAITS_SUMMARY,
            # The same calls with their genes, caveats, assays and references,
            # one workbook per strain (10.workbooks/{sample}_traits.xlsx).
            *expand(TRAITS_WORKBOOK, sample=SAMPLES),
        ]
    # Mobilome module (08.mobilome) is opt-in and default OFF: config.mobilome.run
    # is what puts its targets in this list, and therefore what puts its 22 rules
    # in the DAG at all.
    #
    # The guard below checks 80_mobilome.smk is genuinely on disk before asking
    # for anything it builds. Without it, a checkout missing that file aborts with
    # a MissingInputException naming a directory, rather than naming the config key
    # that caused it. The module ships with BacFlux v2, so the guard only fires on
    # an incomplete copy of the repository, and its message says so.
    if MOBILOME_RUN:
        if not glob.glob(os.path.join(WORKFLOW_DIR, "rules", "shared", "80_mobilome.smk")):
            sys.exit(
                "[BacFlux] config.mobilome.run is true, but the module's rule file "
                "(workflow/rules/shared/80_mobilome.smk) is missing from this "
                "checkout. The module ships with BacFlux v2, so this is an "
                "incomplete copy of the repository rather than a config mistake — "
                "re-clone or restore the file. To carry on without the module in "
                "the meantime, set mobilome.run: false."
            )
        # Ask for the FILES, not the directory: the mobility table is the module's
        # headline product, and the IS summary carries the honest QC signal (what
        # fraction of IS calls sit at a contig end) that the table must be read
        # alongside. Requesting files rather than a directory() also keeps the
        # stage safe from the delete-before-rerun behaviour of directory outputs.
        targets += [
            *expand(MOBILITY_TABLE, sample=SAMPLES),
            *expand(IS_SUMMARY, sample=SAMPLES),
        ]
        # The read-based copy-number estimate is a leaf: nothing consumes it, so
        # without an explicit target its rules would never run. It is the
        # quantified form of the "located IS count is a floor" warning that the
        # IS summary above only states qualitatively.
        if MOBILOME_COPY_NUMBER:
            targets += [*expand(IS_COPY_NUMBER, sample=SAMPLES)]
        # Same for the naming audits — the named elements themselves are pulled in
        # transitively by the mobility table, but their discard trails are not, and
        # the project rule is that every filtering decision stays visible.
        if MOBILOME_NAME_ELEMENTS:
            targets += [*expand(NAMED_ELEMENTS_AUDIT, sample=SAMPLES)]
        if MOBILOME_NAME_ICE:
            targets += [*expand(ICE_NAMING_AUDIT, sample=SAMPLES)]

    # The delivered long-read genome's contaminant audit (hybrid only). Requested
    # even when the screen is in "off" mode: off means nothing is discarded, not
    # that nothing is checked, and the audit is the point of running it.
    if LONGREAD_SCREEN:
        targets += [*expand(FINAL_TAXO_DECISIONS, sample=SAMPLES)]
    return targets


def all_targets():
    # This mode's front-end leaves plus the shared downstream deliverables. Called
    # once, when Snakemake reads `rule all` — i.e. after this whole file has run,
    # so SAMPLES, the mode flags and the module gates are all resolved by then.
    return _frontend_targets_for(MODE) + _downstream_targets()

def download_targets():
    # Everything this run would download, as the input list of rule download_all
    # in the Snakefile. `snakemake download_all ...` fetches it all in one go, on
    # the computer that runs Snakemake, so that a run whose jobs have no internet
    # (for example the whole run inside one cluster batch job) finds every
    # database already in place. Each `if` below is the same switch that defines
    # the matching download rule, so nothing is asked for that this run would not
    # download anyway, and nothing a local copy (directories.*) replaces.
    #
    # Called when Snakemake reads rule download_all, after every rule file has
    # been included, so MOBILOME_ICESCAN and ICESCAN_MODELS_DIR, which
    # 80_mobilome.smk defines, exist by then.
    #
    # Not covered: the Medaka model weights. The model check that fetches them
    # reads the filtered long reads, so it cannot run ahead of the reads being
    # filtered. A long-read run whose jobs have no internet needs one model check
    # done with internet first, or parameters.<mode>.medaka_model: false.
    targets = []
    # The Illumina adapter records of UniVec, for the adapter screen (every mode).
    targets.append(UNIVEC_ILLUMINA)
    if HAS_SHORT_READS:
        targets.append(PHIX_FASTA)
        if not CARDDB:
            targets.append(CARD_DB_DIR)
    if not DBCANDB:
        targets.append(DBCAN_SENTINEL)
    if not ANTISMASHDB:
        targets.append(ANTISMASH_DB_DIR)
    if PHAGE_CALLER == "virsorter2" and not VS2DB:
        targets.append(VS2_DB_DIR)
    if PHAGE_CALLER == "genomad" and not GENOMADDB:
        targets.append(GENOMAD_DB_DIR)
    if not CHECKVDB:
        targets.append(CHECKV_DB_DIR)
    # The Baktfold database is fetched when either Baktfold or the trait profile
    # (which needs its ProstT5 model) is on; EcoFoldDB only for the trait
    # profile. Each only when no copy of your own is set in directories.*.
    if BAKTFOLD_DB_NEEDED and not BAKTFOLDDB:
        targets.append(BAKTFOLD_DB_DIR)
    if TRAITS_RUN and not ECOFOLDDB:
        targets.append(ECOFOLDDB_DB_DIR)
    if MOBILOME_RUN:
        targets.append(CONJSCAN_MODELS_DIR)
        if MOBILOME_ICESCAN:
            targets.append(ICESCAN_MODELS_DIR)
        if MOBILOME_NAME_ELEMENTS:
            targets.append(TNCENTRAL_DB_DIR)
        if MOBILOME_NAME_ICE:
            targets.append(ICEBERG_DB_DIR)
        if MOBILOME_COPY_NUMBER:
            targets.append(ISOSDB_DB_DIR)
    return targets
