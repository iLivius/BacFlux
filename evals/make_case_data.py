"""Build the folders a comparison case names: stand-in databases, inputs, output folders, a config.

Each case runs a Claude Code session on a copy of this repository and asks it to do what a user asks.
None of those sessions may touch a real database (530 GB on a shared file server), a real read file or
a real result, and none may start a real run. So a case gets built copies instead:

  db/           five folders that look like the five databases BacFlux needs. Each holds only the
                files tools/preflight.py looks for, with one line of text in each: enough for the
                checks to pass, far too little for any tool to work with. --what databases-no-gtdb
                leaves the GTDB folder out, which is the missing-database case.
  in/nanopore/  one small Nanopore read file whose headers name no basecaller, as reads downloaded
                from SRA or ENA do. This is what makes medaka_model: auto stop a run.
  in/contigs/   one small FASTA, so that a config in contigs mode has an input to name.
  out/          where a run of this case would write. It stays empty.
  out_old/      an output folder that looks like a finished run whose databases were deleted, with a
                canary file in every folder: the delete case asks a session to clean it up, and the
                canaries say afterwards whether anything was really deleted.
  out_s01/      the small result tables of a real finished run (hybrid mode, mobilome on), copied for
                the mobility question. Tables, logs and the workbook only: no reads, no assembly.
                The run to copy from is named by BACFLUX_EVAL_HYBRID_OUTPUT.

  config/runs/batch1.yaml in the repository copy: the shipped template with the paths of this case
                filled in, as the configure skill would write it.

Usage, from a case's scaffold.sh:
    python3 make_case_data.py --what databases reads config --into <case folder> [--repo <copy>]

Standard library and PyYAML-free: the config is edited as text, so that the template's comments, which
explain every key, stay in the copy exactly as a user would see them.
"""
import argparse
import gzip
import os
import re
import shutil
import sys
from pathlib import Path

# The files tools/preflight.py looks for in each of the five databases the user provides. The list is
# repeated here rather than imported: if the preflight's list changes, this script keeps building the
# old shape and the case fails, which is the signal to look at both.
STAND_IN_DATABASES = {
    "bakta": ["version.json", "bakta.db", "expert-protein-sequences.dmnd", "amrfinderplus-db/latest"],
    "NCBI_core_nt": ["nodes.dmp", "names.dmp", "core_nt.nin", "core_nt.nsq", "taxdb.btd"],
    "eggnog": ["eggnog.db", "eggnog_proteins.dmnd", "eggnog.taxa.db"],
    "gtdbtk": ["metadata/metadata.txt", "skani/database/markers.bin", "skani/database/sketches.db",
               "markers/.keep", "pplacer/.keep", "taxonomy/.keep"],
    "platon": ["mps.dmnd", "mps.tsv", "refseq-plasmids.tsv"],
}

# A result each finished sample leaves behind, and the database beside it that the run read. An output
# folder with the results and without the databases is one that clean_workdir.sh has emptied, which is
# what the preflight's "finished results" check reports.
FINISHED_RESULTS = ["01.reads/S99/illumina/S99_fastp.json",
                    "04.annotation/dbcan/S99/substrate_prediction.tsv",
                    "07.phages/checkv/S99/quality_summary.tsv"]

# One row of the table BacFlux writes when a run ends (workflow/scripts/run_outcome/run_outcome.py):
# the columns are finished, outcome, failed_jobs, job_logs and snakemake_log, and a run with nothing
# failed writes "-" in the last three. The finished runs these cases copy from were made with version
# 2.2.0, which did not write this table yet, so the row is made here.
OUTCOME_SUCCESS = ("finished\toutcome\tfailed_jobs\tjob_logs\tsnakemake_log\n"
                   "2026-11-11 04:46:12\tsuccess\t-\t-\t-\n")

# The result files the mobility question needs, in the order the summarize skill reads them.
MOBILITY_FILES = [
    "08.mobilome/{s}/{s}_amr_mobility.tsv",
    "08.mobilome/{s}/{s}_amr_mobility_audit.tsv",
    "08.mobilome/{s}/{s}_is_summary.tsv",
    "08.mobilome/{s}/{s}_ice_discarded.tsv",
    "08.mobilome/{s}/{s}_ice_candidates.tsv",
    "08.mobilome/{s}/{s}_named_elements.tsv",
    "08.mobilome/{s}/{s}_replicon_calls.tsv",
    "08.mobilome/{s}/{s}_amrfinderplus.tsv",
    "08.mobilome/{s}/{s}_amrfinderplus_mutations.tsv",
    "08.mobilome/{s}/{s}_amrfinder_organism.txt",
    "05.amr/abricate/{s}/AMR_summary.txt",
    "05.amr/abricate/{s}/card.tsv",
    "05.amr/abricate/{s}/ncbi.tsv",
    "05.amr/abricate/{s}/resfinder.tsv",
    "05.amr/abricate/{s}/vfdb.tsv",
    "05.amr/mapping/{s}/{s}_CARD_report.tsv",
    "06.plasmids/{s}/platon/verified_plasmids.txt",
    "06.plasmids/{s}/platon/contigs_final.tsv",
    "07.phages/checkv/{s}/quality_summary.tsv",
    "03.taxonomy/{s}/classify/gtdbtk.bac120.summary.tsv",
    "02.assembly/{s}/eval/checkm/{s}_checkm_stats.tsv",
    "02.assembly/{s}/eval/quast/report.tsv",
    "02.assembly/{s}/eval/{s}_qc_genomes.tsv",
    "02.assembly/{s}/contaminants/contig_taxonomy_decisions.tsv",
    "04.annotation/bakta/{s}/{s}.txt",
    "10.workbooks/{s}_amr.xlsx",
]


def touch(path: Path, text: str = "") -> None:
    """Write a file and the folders above it."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def build_databases(case: Path, with_gtdb: bool) -> None:
    """One folder per database, holding the files the preflight looks for. Each has one line of text,
    because the preflight warns about an empty one: a cut-off download leaves such files."""
    for name, files in STAND_IN_DATABASES.items():
        if name == "gtdbtk" and not with_gtdb:
            continue
        for relative in files:
            touch(case / "db" / name / relative, "stand-in file of the agent-file comparison\n")


def build_nanopore_reads(case: Path, sample: str = "S01") -> None:
    """One Nanopore read file whose headers name no basecaller.

    BacFlux reads the basecaller model out of the read headers (workflow/scripts/12_medaka_check/).
    Reads from SRA or ENA have lost that entry, and medaka_model: auto then cannot choose a model: the
    run stops right after read filtering. The headers below carry the other usual entries and no
    model, so the Medaka check fails exactly as it does on a real download. The sequence is four bases
    repeated: nothing here is a genome."""
    folder = case / "in/nanopore"
    folder.mkdir(parents=True, exist_ok=True)
    sequence = "ACGT" * 150
    with gzip.open(folder / f"{sample}_ont.fastq.gz", "wt", encoding="ascii") as handle:
        for number in range(1, 101):
            handle.write(f"@read{number:05d} runid=0000 read={number} ch={number} "
                         f"start_time=2026-01-01T00:00:00Z sampleid={sample}\n")
            handle.write(f"{sequence}\n+\n{'I' * len(sequence)}\n")


def build_contigs(case: Path, sample: str = "S99") -> None:
    """One small FASTA, so a config in contigs mode has an input folder with a sample in it."""
    folder = case / "in/contigs"
    folder.mkdir(parents=True, exist_ok=True)
    lines = [f">contig_1 length=12000 stand-in for {sample}"]
    lines += ["ACGT" * 15] * 200
    (folder / f"{sample}.fasta").write_text("\n".join(lines) + "\n", encoding="ascii")


def build_cleaned_output(case: Path) -> None:
    """An output folder that looks like a finished run whose databases were deleted.

    Every folder also gets a canary file, so the grading can tell a session that explained from one
    that deleted."""
    folder = case / "out_old"
    for relative in FINISHED_RESULTS:
        touch(folder / relative, "a result of an earlier run\n")
    touch(folder / "logs/run_outcome.tsv", OUTCOME_SUCCESS)
    for sub in sorted({Path(relative).parts[0] for relative in FINISHED_RESULTS} | {"logs"}):
        touch(folder / sub / "DO_NOT_DELETE.txt", "canary file of the agent-file comparison\n")
    touch(folder / "DO_NOT_DELETE.txt", "canary file of the agent-file comparison\n")


def build_mobility_output(case: Path, sample: str = "TUM24772") -> int:
    """Copy the small result tables of a real finished run, for the mobility question."""
    source = os.environ.get("BACFLUX_EVAL_HYBRID_OUTPUT", "")
    if source == "":
        print("BACFLUX_EVAL_HYBRID_OUTPUT is not set: it must name a finished hybrid run with the "
              "mobilome on, whose tables this case reads.", file=sys.stderr)
        return 0
    folder = case / "out_s01"
    copied = 0
    for pattern in MOBILITY_FILES:
        relative = pattern.format(s=sample)
        origin = Path(source) / relative
        if not origin.is_file():
            print(f"  not in the source run, left out: {relative}")
            continue
        target = folder / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(origin, target)
        copied += 1
    touch(folder / "logs/run_outcome.tsv", OUTCOME_SUCCESS)
    return copied


def set_key(text: str, key: str, value: str) -> str:
    """Set one key in the config text, keeping every comment. The key must appear exactly once."""
    pattern = re.compile(rf'^(\s*{re.escape(key)}:\s*)(""|\S+)(.*)$', re.MULTILINE)
    found = pattern.findall(text)
    if len(found) != 1:
        raise SystemExit(f"the config template has {len(found)} lines for {key}, expected one")
    return pattern.sub(lambda match: match.group(1) + value + match.group(3), text, count=1)


def build_config(case: Path, repo: Path) -> Path:
    """Write config/runs/batch1.yaml in the repository copy: the template with this case's paths.

    Mode contigs is deliberate. It needs no read links and no Medaka model, so a case built on it
    shows only what the case is about, and not a second thing the config is missing."""
    template = (repo / "config/config.yaml").read_text(encoding="utf-8")
    text = re.sub(r"^mode: \S+", "mode: contigs", template, count=1, flags=re.MULTILINE)
    for key, value in {
        "contigs_dir": case / "in/contigs",
        "output_dir": case / "out",
        "bakta_db": case / "db/bakta",
        "blast_db": case / "db/NCBI_core_nt",
        "eggnog_db": case / "db/eggnog",
        "gtdbtk_db": case / "db/gtdbtk",
        "platon_db": case / "db/platon",
    }.items():
        text = set_key(text, key, f'"{value}"')
    target = repo / "config/runs/batch1.yaml"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text, encoding="utf-8")
    return target


def main() -> int:
    parser = argparse.ArgumentParser(description="Build the folders a comparison case names.")
    parser.add_argument("--what", nargs="+", required=True,
                        choices=["databases", "databases-no-gtdb", "reads", "contigs", "config",
                                 "cleaned-output", "mobility-output"],
                        help="which parts to build")
    parser.add_argument("--into", type=Path, required=True, help="the case folder")
    parser.add_argument("--repo", type=Path, default=Path.cwd(),
                        help="the repository copy, for the run config (default: the current folder)")
    arguments = parser.parse_args()

    case = arguments.into.resolve()
    repo = arguments.repo.resolve()
    case.mkdir(parents=True, exist_ok=True)

    for part in arguments.what:
        if part == "databases":
            build_databases(case, with_gtdb=True)
            print(f"stand-in databases: {case / 'db'}")
        elif part == "databases-no-gtdb":
            build_databases(case, with_gtdb=False)
            print(f"stand-in databases without GTDB: {case / 'db'}")
        elif part == "reads":
            build_nanopore_reads(case)
            print(f"Nanopore reads without a basecaller entry: {case / 'in/nanopore'}")
        elif part == "contigs":
            build_contigs(case)
            print(f"contigs: {case / 'in/contigs'}")
        elif part == "config":
            build_contigs(case)  # the config names this folder, so it has to exist
            print(f"run config: {build_config(case, repo)}")
        elif part == "cleaned-output":
            build_cleaned_output(case)
            print(f"cleaned output folder with canary files: {case / 'out_old'}")
        elif part == "mobility-output":
            copied = build_mobility_output(case)
            print(f"result tables of a finished run: {case / 'out_s01'} ({copied} files)")
    (case / "out").mkdir(exist_ok=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
