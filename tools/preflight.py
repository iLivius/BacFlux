"""Pre-launch checks for BacFlux: the computer, the databases and BacFlux's own rules.

Usage: preflight.py --config PATH [--json] [--databases-only]
Exit 0: all pass. Exit 1: warnings. Exit 2: failures. It only reads; it never deletes or changes anything.
Standard library and PyYAML only. The shared checks live in preflight_lib.py next to this file.

BacFlux checks the mode, the folders, the file names and most settings itself while it reads the workflow, so a
dry run (snakemake -n) already stops on those, and they are not repeated here. This script looks at what a dry
run does not see: the computer, a database that is there but incomplete, Nanopore reads that need a Medaka model
chosen by hand, a temporary folder that will not work, and an output folder whose databases were deleted.

Used by tools/launch.py before every start, and by the check-setup and get-databases skills.
"""
import argparse
import importlib.util
import os
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from preflight_lib import (
    FAIL,
    PASS,
    WARN,
    Check,
    check_command,
    check_conda_prefix,
    check_free_space,
    check_inputs_protected,
    check_machine_facts,
    check_memory,
    check_paths_exist,
    check_protected_roots,
    check_repo_root,
    check_snakemake,
    dotted_get,
    report,
    yaml_problem,
)

WORKFLOW = "bacflux"
REPO_ROOT = HERE.parent
# The oldest Snakemake BacFlux accepts: min_version() in workflow/Snakefile.
MIN_SNAKEMAKE = "9.14.6"
# GTDB-Tk takes about 55 GB of memory, in every mode. The manual advises 60 GB or more.
NEED_MEMORY_GB = 55
WARN_MEMORY_GB = 60
# Free space for the working files of a run, on top of the databases BacFlux still has to fetch (listed below).
# An estimate: the finished results of one genome take 0.2 to 0.3 GB, but the working files were never measured.
WORKING_ROOM_GB = 20
# Free space for the tools' temporary files. An estimate too: the manual says that it was never measured.
NEED_TMPDIR_GB = 10
# The longest path, in bytes, of the folder for temporary files: TMP_DIR_MAX_BYTES in 00_common.smk.
TMP_DIR_MAX_BYTES = 75

# The five databases the user provides: config key, name in the report, and files that a complete copy holds. The
# first file is the one BacFlux itself looks for at start-up (_required_database_dir in 00_common.smk). The others
# are read later, by the tool the database belongs to: they show a download that was cut off, or an archive that
# was only half unpacked, before the run instead of hours into it.
DATABASES = [
    ("directories.bakta_db", "Bakta database",
     ["version.json", "bakta.db", "expert-protein-sequences.dmnd", "amrfinderplus-db/latest"]),
    ("directories.blast_db", "BLAST database", ["nodes.dmp", "names.dmp"]),
    ("directories.eggnog_db", "eggNOG database", ["eggnog.db", "eggnog_proteins.dmnd", "eggnog.taxa.db"]),
    ("directories.gtdbtk_db", "GTDB-Tk database",
     ["metadata/metadata.txt", "skani/database/markers.bin", "skani/database/sketches.db", "markers", "pplacer",
      "taxonomy"]),
    ("directories.platon_db", "Platon database", ["mps.dmnd", "mps.tsv", "refseq-plasmids.tsv"]),
]

# The databases BacFlux fetches into the output folder when a step first needs them: name, what marks it there, GB
# on disk (docs/getting-started/databases.md), and the config key that names the user's own copy instead.
FETCHED_DATABASES = [
    ("dbCAN", "04.annotation/dbcan/*/.verified.sha256", 4.6, "directories.dbcan_db"),
    ("antiSMASH", "04.annotation/antismash/databases", 9.4, "directories.antismash_db"),
    ("CheckV", "07.phages/checkv_db", 6.4, "directories.checkv_db"),
    ("VirSorter2", "07.phages/vs2_db", 9.8, "directories.vs2_db"),
    ("geNomad", "07.phages/genomad_db", 1.5, "directories.genomad_db"),
    ("Baktfold", "04.annotation/baktfold/databases", 22, "directories.baktfold_db"),
    ("EcoFoldDB", "04.annotation/traits/databases", 0.8, "directories.ecofolddb_db"),
]

# A result that every finished sample leaves in the output folder, the database it was made with, which BacFlux
# keeps in the same folder, and the name of that database (see cleaned_folder_check).
RESULTS_AND_DATABASES = [
    ("01.reads/*/illumina/*_fastp.json", "01.reads/phix/phix.*.bt2", "the PhiX index"),
    ("04.annotation/dbcan/*/substrate_prediction.tsv", "04.annotation/dbcan/*/.verified.sha256", "dbCAN"),
    ("07.phages/checkv/*/quality_summary.tsv", "07.phages/checkv_db", "CheckV"),
]


# ------------------------------------------------------------------ reading the config

def setting(config: dict, key: str) -> str:
    """A text setting of the run config without the spaces around it; "" when it is missing or empty."""
    return str(dotted_get(config, key) or "").strip()


def is_on(config: dict, key: str) -> bool:
    """Whether an on/off setting is on. YAML reads a bare on, yes or true as True; the quoted words count too."""
    value = dotted_get(config, key)
    return value is True or str(value).strip().lower() in ("true", "yes", "on", "1")


def in_launch_folder(path: str) -> Path:
    """A path of the config as BacFlux reads it: a relative one starts at the repository, the launch folder."""
    return REPO_ROOT / path


def names_in_short(names: list[str]) -> str:
    """The first five names, and how many more there are."""
    shown = ", ".join(names[:5])
    if len(names) > 5:
        shown += f" and {len(names) - 5} more"
    return shown


# ------------------------------------------------------------------ the databases

def database_checks(config: dict) -> list[Check]:
    """The five databases the user provides, one Check each, and one line on those BacFlux fetches itself.

    Also the whole report of --databases-only, from which the get-databases skill lists what is missing."""
    checks = []
    for key, name, files in DATABASES:
        folder = setting(config, key)
        if folder == "":
            checks.append(Check(name, FAIL, f"{key} is empty",
                                fix=f"set {key} to a copy on this computer, or get one with the get-databases skill"))
        else:
            checks += check_paths_exist([(name, in_launch_folder(folder), files)])

    blast_folder = setting(config, "directories.blast_db")
    if blast_folder != "" and in_launch_folder(blast_folder).is_dir():
        nt_version = setting(config, "parameters.nt_version") or "core_nt"
        checks.append(blast_volumes_check(in_launch_folder(blast_folder), nt_version))

    checks.append(fetched_databases_check(config))
    return checks


def blast_volumes_check(folder: Path, nt_version: str) -> Check:
    """Every volume of the BLAST database is there.

    NCBI splits core_nt into about 80 volumes and lists them on the DBLIST line of core_nt.nal. BacFlux checks at
    start-up only that this list exists; BLAST stops at the first volume it cannot open, after the assembly.
    A volume counts as there when its sequence file (.nsq) is."""
    name = "BLAST volumes"
    volume_list = folder / f"{nt_version}.nal"
    if not volume_list.is_file():
        if (folder / f"{nt_version}.nin").is_file():
            return Check(name, PASS, f"{nt_version} is in one volume")
        return Check(name, FAIL, f"{folder} holds no BLAST database named {nt_version} (parameters.nt_version)",
                     fix=f"put the files of {nt_version} directly into that folder, not into a subfolder")
    volumes = []
    for line in volume_list.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("DBLIST"):
            volumes = [volume.strip('"') for volume in line.split()[1:]]
    missing = [volume for volume in volumes if not (folder / f"{volume}.nsq").is_file()]
    if not volumes:
        return Check(name, FAIL, f"{volume_list} lists no volume", fix="download the BLAST database again")
    if missing:
        return Check(name, FAIL, f"{len(missing)} of the {len(volumes)} volumes of {nt_version} are missing: "
                                 f"{names_in_short(missing)}",
                     fix="run update_blastdb.pl in that folder again: it fetches the volumes that are not there")
    return Check(name, PASS, f"all {len(volumes)} volumes of {nt_version} are there")


def databases_to_fetch(config: dict) -> list[tuple[str, float]]:
    """Name and size in GB of each database this run would download: needed with these settings, not replaced by a
    copy of the user's own, and not in the output folder yet."""
    uses_genomad = setting(config, "phage.caller").lower() == "genomad"
    uses_traits = is_on(config, "traits.run")
    needed = {
        "dbCAN": True,
        "antiSMASH": True,
        "CheckV": True,
        "VirSorter2": not uses_genomad,
        "geNomad": uses_genomad,
        "Baktfold": is_on(config, "baktfold.run") or uses_traits,  # the trait profile uses a model in it
        "EcoFoldDB": uses_traits,
    }
    output = setting(config, "directories.output_dir")
    to_fetch = []
    for name, marker, size_gb, own_copy_key in FETCHED_DATABASES:
        if not needed[name] or setting(config, own_copy_key) != "":
            continue
        already_there = output != "" and any(in_launch_folder(output).glob(marker))
        if not already_there:
            to_fetch.append((name, size_gb))
    return to_fetch


def fetched_databases_check(config: dict) -> Check:
    """For information: what BacFlux will download by itself, and how big it is. It never fails."""
    to_fetch = databases_to_fetch(config)
    if not to_fetch:
        return Check("databases BacFlux fetches", PASS, "none of the big ones: they are there already")
    listed = ", ".join(f"{name} {size_gb:g} GB" for name, size_gb in to_fetch)
    total = sum(size_gb for _, size_gb in to_fetch)
    return Check("databases BacFlux fetches", PASS,
                 f"{listed}: {total:.0f} GB, downloaded into the output folder when a step first needs them")


# ------------------------------------------------------------------ BacFlux's own rules

def medaka_checks(config: dict) -> list[Check]:
    """In the two modes with Nanopore reads: does the Medaka model fit the flow cell the reads come from?

    A model made for another flow cell adds errors to the genome, and no later step shows it. The basecaller
    normally writes its own model into the read headers, which names the flow cell. Then
      - medaka_model: auto works for R10.4.1 reads basecalled in hac or sup mode, and stops the run on any other;
      - a model named in the config can be compared with the headers.
    Reads from SRA or ENA have lost that entry: only the run record, or whoever sequenced them, can tell.

    The headers are read by BacFlux's own code (medaka_model_check.py), so this check and the workflow agree. It
    looks at the first 100 reads of each file and prints no sequence."""
    mode = setting(config, "mode").lower()
    if mode not in ("nanopore", "hybrid"):
        return []
    name = "Medaka model"
    key = f"parameters.{mode}.medaka_model"
    value = dotted_get(config, key)
    model = "auto" if value is None else str(value).strip()  # BacFlux lets Medaka choose when the key is empty
    if model.lower() in ("false", "0", "no", "off", "none"):
        return [Check(name, PASS, f"{key} is off: the assembly is not polished with Medaka")]
    automatic = model.lower() in ("", "auto", "true", "1", "yes", "on")

    folder = setting(config, "input.nanopore_dir")
    read_files = sorted(in_launch_folder(folder).glob("*_ont.*")) if folder != "" else []
    if not read_files:
        return []  # BacFlux's dry run reports a missing folder and file names it cannot use

    medaka = load_medaka_model_check()
    no_basecaller = []  # samples whose headers name no basecaller model
    not_automatic = []  # samples whose basecaller model the automatic choice does not cover
    other_flow_cell = []  # BacFlux's own warning for each sample whose reads come from another flow cell
    for reads in read_files:
        sample = reads.name.rsplit("_ont.", 1)[0]
        flow_cells = medaka.flowcells_in_read_headers(str(reads))  # e.g. {"r941": "2021-05-17_dna_r9.4.1_..."}
        if not flow_cells:
            no_basecaller.append(sample)
        for token, basecaller in flow_cells.items():
            if token != "r1041" or "_fast" in basecaller:
                not_automatic.append(f"{sample} ({basecaller})")
        warning = medaka.header_flowcell_warning(sample, model, str(reads), key)
        if warning is not None:
            other_flow_cell.append(warning.removeprefix("[BacFlux] WARNING ").removesuffix(" The run goes on."))

    ask = "ask which flow cell and kit the reads come from"
    if automatic and (no_basecaller or not_automatic):
        reasons = []
        if no_basecaller:
            reasons.append(f"the reads of {names_in_short(no_basecaller)} name no basecaller model")
        if not_automatic:
            reasons.append(f"it covers only R10.4.1 reads in hac or sup mode, not {names_in_short(not_automatic)}")
        return [Check(name, FAIL, f"{key} is auto, but Medaka cannot choose by itself: {'; '.join(reasons)}",
                      fix=f"{ask}, and name the model for that flow cell in {key} (configure skill)")]
    if automatic:
        return [Check(name, PASS, f"{key} is auto, and the reads name an R10.4.1 basecaller model")]
    if other_flow_cell:
        return [Check(name, WARN, " ".join(other_flow_cell),
                      fix=f"set {key} to a model for the flow cell of the reads (configure skill)")]
    if no_basecaller:
        flow_cell = medaka.flowcell_name(medaka.tokenize(os.path.basename(model))["flowcell"])
        made_for = f"a model for {flow_cell} flow cells" if flow_cell else "a model whose name gives no flow cell"
        return [Check(name, WARN, f"{model} is {made_for}, but the reads of {names_in_short(no_basecaller)} name no "
                                  "basecaller model, so nothing in the files confirms it",
                      fix=f"{ask}; accept this warning only when they match the model")]
    return [Check(name, PASS, f"{model} fits the flow cell named in the read headers")]


def load_medaka_model_check():
    """BacFlux's own reader of the basecaller entry in read headers, loaded from its file."""
    path = REPO_ROOT / "workflow/scripts/12_medaka_check/medaka_model_check.py"
    spec = importlib.util.spec_from_file_location("medaka_model_check", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def temporary_folder(config: dict, facts: dict) -> tuple[str, str]:
    """The folder this run will use for the tools' temporary files, and the setting it comes from.

    The order is BacFlux's own (_temporary_folder in 00_common.smk): directories.tmp_dir; else the TMPDIR of the
    run, unless that is /tmp; else tmp in the output folder, as it is once links are followed. launch.py starts
    this script with the TMPDIR the run will get. By hand no TMPDIR may be set: then the tmpdir of machine.json
    counts, since launch.py would hand that one to the run."""
    configured = setting(config, "directories.tmp_dir")
    if configured != "":
        return os.path.abspath(in_launch_folder(configured)), "directories.tmp_dir"
    exported = os.environ.get("TMPDIR") or str(facts.get("tmpdir") or "")
    if exported != "" and os.path.normpath(exported) != "/tmp":
        return os.path.abspath(in_launch_folder(exported)), "TMPDIR"
    output = in_launch_folder(setting(config, "directories.output_dir"))
    return os.path.realpath(output) + "/tmp", "the default, tmp in the output folder"


def temporary_folder_checks(config: dict, facts: dict) -> list[Check]:
    """The temporary folder has a path short enough for CheckM, GTDB-Tk and Flye, and room on its disk.

    Those three make a socket file in it, a file through which their processes talk to each other. Linux takes at
    most 107 bytes for its path, and it is 32 bytes longer than the folder's."""
    folder, source = temporary_folder(config, facts)
    length = len(os.fsencode(folder))  # bytes, as Linux counts them: a letter with an accent has two or more
    if length > TMP_DIR_MAX_BYTES:
        return [Check("temporary folder", FAIL,
                      f"{folder} ({source}) is {length} bytes long; the limit is {TMP_DIR_MAX_BYTES}",
                      fix="set directories.tmp_dir to a folder with a shorter path, on a disk with room")]
    return [check_free_space(Path(folder), NEED_TMPDIR_GB, f"temporary folder ({source})")]


def cleaned_folder_check(output: Path) -> Check:
    """The output folder still holds the databases its results were made with.

    BacFlux keeps the databases it fetches in the output folder, and its clean-up script, clean_workdir.sh, deletes
    them from a finished one. A later run there fetches them again, and Snakemake then redoes every finished step
    that reads them; for Illumina reads that starts at the PhiX screen and takes the assembly with it
    (docs/reference/running.md, "What survives between runs")."""
    lost = []
    kept = []
    for result, database, name in RESULTS_AND_DATABASES:
        if any(output.glob(result)):
            if any(output.glob(database)):
                kept.append(name)
            else:
                lost.append(name)
    if lost and not kept:
        return Check("finished results", FAIL,
                     f"{output} holds results, but the databases they were made with are gone ({', '.join(lost)}): "
                     "it was cleaned, and a run in it would redo the finished samples",
                     fix="give this run a new directories.output_dir; the results in the cleaned folder stay valid")
    if lost:
        return Check("finished results", WARN,
                     f"{output} holds results made with {', '.join(lost)}, which is no longer there: the next run "
                     "that needs it makes or fetches it again, and redoes every finished step that read it",
                     fix="use a new directories.output_dir, unless redoing those steps is what the user wants")
    return Check("finished results", PASS, "none yet, or their databases are still in the output folder")


def workflow_checks(config: dict) -> list[Check]:
    """BacFlux's own rules, beyond the computer and the databases."""
    checks = medaka_checks(config)
    output = setting(config, "directories.output_dir")
    if output != "":
        checks.append(cleaned_folder_check(in_launch_folder(output)))
    return checks


# ------------------------------------------------------------------ the report

def load_monitor_values() -> tuple[str, list[str], str | None, list[Check]]:
    """The output folder key, the input folder keys and launch.sdm from monitor.yaml next to this file."""
    path = HERE / "monitor.yaml"
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        return "directories.output_dir", [], None, [
            Check("monitor.yaml", FAIL, f"cannot be read: {exc}", fix="restore tools/monitor.yaml from git")]
    launch = data.get("launch") if isinstance(data, dict) else None
    launch = launch if isinstance(launch, dict) else {}
    key = launch.get("output_dir_key") or "directories.output_dir"
    inputs = launch.get("input_dir_keys")
    inputs = [k for k in inputs if isinstance(k, str) and k.strip()] if isinstance(inputs, list) else []
    sdm = launch.get("sdm")
    return key, inputs, sdm if isinstance(sdm, str) else None, []


def load_config(path: Path) -> tuple[dict, list[Check]]:
    """The settings of the run config, or an empty dictionary and a FAIL that says why it cannot be read.

    yaml_problem names the line and the column of a YAML error without quoting the text there: a run config can
    hold a token, and this report is shown in the session."""
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, yaml.YAMLError) as exc:  # a ValueError: not UTF-8, or an impossible date
        return {}, [Check("run config", FAIL, f"{path} cannot be read: {yaml_problem(exc)}",
                          fix="give the path of a valid YAML run config")]
    if not isinstance(data, dict):
        return {}, [Check("run config", FAIL, f"{path} is not a YAML mapping", fix="give the path of a valid YAML run config")]
    return data, []


def output_space_check(config: dict, output_key: str) -> Check:
    """Room in the output folder for the working files and for the databases BacFlux will still fetch into it."""
    value = setting(config, output_key)
    if value == "":
        return Check("output folder", FAIL, f"the config has no value for {output_key}",
                     fix=f"set {output_key} in the run config")
    need_gb = WORKING_ROOM_GB + sum(size_gb for _, size_gb in databases_to_fetch(config))
    return check_free_space(in_launch_folder(value), round(need_gb), "output folder")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=f"Pre-launch checks for {WORKFLOW}.")
    parser.add_argument("--config", type=Path, required=True, help="the run config (YAML)")
    parser.add_argument("--json", action="store_true", help="print JSON instead of text")
    parser.add_argument("--databases-only", action="store_true", help="check only the databases")
    args = parser.parse_args(argv)

    config, checks = load_config(args.config)
    if args.databases_only:
        return report(checks + database_checks(config), WORKFLOW, args.json)

    output_key, input_keys, sdm, monitor_checks = load_monitor_values()
    facts, facts_check = check_machine_facts()
    checks += monitor_checks
    if facts_check is not None:
        checks.append(facts_check)
    else:
        checks.append(check_protected_roots(facts, repo=REPO_ROOT))
        if input_keys:
            checks += check_inputs_protected(config, input_keys, facts, REPO_ROOT)
        conda_check = check_conda_prefix(facts, sdm)
        if conda_check is not None:
            checks.append(conda_check)
    checks.append(check_repo_root(REPO_ROOT))
    checks.append(check_snakemake(MIN_SNAKEMAKE))
    checks.append(check_command("screen", "launch.py starts the run in a detached screen session"))
    checks.append(check_memory(NEED_MEMORY_GB, WARN_MEMORY_GB))
    checks.append(output_space_check(config, output_key))
    checks += temporary_folder_checks(config, facts)
    checks += database_checks(config)
    checks += workflow_checks(config)
    return report(checks, WORKFLOW, args.json)


if __name__ == "__main__":
    sys.exit(main())
