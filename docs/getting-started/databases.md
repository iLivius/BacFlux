# Reference databases

BacFlux requires reference databases in addition to its conda environments. Five
core databases must be prepared before an analysis. Other databases are downloaded
as required by the selected analyses, or can be supplied through local paths.

| Database group | Preparation |
|---|---|
| Bakta, NCBI nucleotide database, eggNOG, GTDB and Platon | Download the compatible releases and set the five required `directories.*_db` paths |
| PhiX, CARD, dbCAN, antiSMASH, CheckV, UniVec's Illumina adapters, the selected phage caller's database, and those of the optional Baktfold layer and trait profile | Downloaded by the workflow when needed |
| Existing local copies of CheckV, VirSorter2, antiSMASH, dbCAN, CARD, geNomad, Baktfold or EcoFoldDB | Set the corresponding optional path to skip its download |
| Optional mobilome layers | Configure each required source; see [Optional layers](../mobilome/optional-layers.md) |

Nothing is written back into a database you supply. BacFlux reads your copy through a
local symlink view and never modifies, moves or deletes it.

!!! abstract "Terms used on this page"

    | | |
    |---|---|
    | **GTDB** | Genome Taxonomy Database, the reference used for taxonomic placement |

## The five you download

| Config key | Database | Database version | Size on disk |
|---|---|---|---|
| `directories.bakta_db` | Bakta | **v6.0** | 3.9 GB light, 84 GB full |
| `directories.blast_db` | NCBI `core_nt` (or `nt_prok`) with the taxonomy files | — | ~300 GB |
| `directories.eggnog_db` | eggNOG diamond database | **v5.0.2** | ~50 GB |
| `directories.gtdbtk_db` | GTDB | **R232** | 94 GB extracted |
| `directories.platon_db` | Platon | **v1.5.0** | 2.8 GB |

Two of those versions are requirements. Bakta 1.12.1 refuses a v5.x database, and
GTDB-Tk 2.7.2 fails on R226 or older at the taxonomy step, because it reads a
ready-made skani sketch that the R232 folder holds and older ones lack. BacFlux
stops at start-up in both cases. There is no in-place upgrade for either.

Two further compatibility requirements concern eggNOG and Platon. The eggNOG release is
fixed by the pinned eggnog-mapper 2.1.15, which builds its own download URL from
`__DB_VERSION__` in the installed release, so the database cannot drift away from the
tool. And the Platon database is versioned separately from Platon itself: v1.5.0 is
current for every Platon from 1.5.0 onwards, including the 1.8 pinned here, so the
database number trailing the tool number is expected.

### Bakta

```bash
# full database (recommended)
wget -c https://zenodo.org/records/14916843/files/db.tar.xz
tar -xJf db.tar.xz && rm db.tar.xz

# or the light version
wget -c https://zenodo.org/records/14916843/files/db-light.tar.xz
tar -xJf db-light.tar.xz && rm db-light.tar.xz
```

Note the archives are `.tar.xz` (hence `-xJf`), not `.tar.gz` as in earlier releases.

!!! tip "If AMRFinderPlus errors on its database, refresh it in place"

    The Bakta archive ships an AMRFinderPlus database alongside the annotation data,
    and the two can fall out of step with the AMRFinderPlus binary in the Bakta conda
    environment. The symptom is a database error from AMRFinderPlus, not a wrong
    result — most often when the mobilome module runs, since that is what reads it.

    Activate the Bakta conda environment and point the update at your Bakta database
    directory:

    ```bash
    amrfinder_update --force_update --database db/amrfinderplus-db/
    ```

    **BacFlux never does this for you.** The workflow only ever reads
    `{bakta_db}/amrfinderplus-db/latest`; it does not check the database's age and
    does not refresh it, so a stale copy stays stale until you run the command above.

!!! note "The mobilome module reuses the AMRFinderPlus database"

    The module reads AMRFinderPlus data from `{bakta_db}/amrfinderplus-db/`.
    CONJscan models are downloaded separately, and additional data sources are
    needed for the optional layers described below.

### NCBI core nt

```bash
# Run all of this inside the folder you give as directories.blast_db: each command
# writes its files into the current folder, and they must all end up side by side.

# NCBI's own downloader. It ships with BLAST+, so it is already in the blast
# environment; --decompress unpacks each volume as it arrives, and every transfer
# is checked against the .md5 NCBI publishes beside it.
update_blastdb.pl --decompress --num_threads 4 core_nt      # or nt_prok

# taxonomy: BlobTools reads nodes.dmp and names.dmp, and BLAST reads taxdb (the taxon
# names in its tables), from this same directory
wget -c 'https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz' && tar -zxf taxdump.tar.gz
wget -c 'https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz'       && tar -zxf taxdb.tar.gz
```

!!! note "Use the HTTPS download recipe"

    The commands above use HTTPS and `update_blastdb.pl`. The downloader resolves
    the database volume list and checks the published MD5 values, so no
    release-specific list of volumes has to be maintained. NCBI no longer serves
    rsync: `rsync://ftp.ncbi.nlm.nih.gov` answers `Connection refused` (checked in
    October 2026), so recipes built on it fail.

`nodes.dmp` and `names.dmp` **must** sit in the same directory as the BLAST volumes.
`parameters.nt_version` names the BLAST database in that directory that the
contamination screen searches: `core_nt` (default) or `nt_prok`. BLAST opens
`<blast_db>/<nt_version>` through the database's `.nal` file, the list of its
volumes (`core_nt.nal` for `core_nt`), or through its `.nin` file when the database
is in one volume. So the database's files must sit directly in
`directories.blast_db`, where the commands above leave them: moved into a subfolder
such as `blast_db/core_nt/`, they are not found, and the run stops at start-up
naming the folder and the two files it looked for.

### eggNOG

```bash
conda create -n eggnog-mapper eggnog-mapper=2.1.15
conda activate eggnog-mapper
mkdir /data/eggnog_db
download_eggnog_data.py --data_dir /data/eggnog_db -y
```

### GTDB

```bash
wget -c https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz
tar xzf gtdbtk_r232_data.tar.gz && rm gtdbtk_r232_data.tar.gz
```

The archive is ~61 GB. Point `gtdbtk_db` at the `release232` directory itself.
GTDB-Tk 2.7.x reads a pre-sketched skani database that GTDB now ships inside the
release, so unlike 2.6.x it neither builds nor needs space for its own ~57 GB sketch
cache.

If the single 61 GB archive is awkward on your connection, GTDB also publishes it
split into 12 parts, which can be pulled in parallel and joined:

```bash
# split package (alternative) — r232 has 12 parts, aa..al
base_url="https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/split_package/gtdbtk_r232_data.tar.gz.part_"
suffixes=(aa ab ac ad ae af ag ah ai aj ak al)
printf "%s\n" "${suffixes[@]}" | xargs -n 1 -P 12 -I {} wget -c "${base_url}{}"

cat gtdbtk_r232_data.tar.gz.part_* > gtdbtk_r232_data.tar.gz
tar xzf gtdbtk_r232_data.tar.gz
rm gtdbtk_r232_data.tar.gz gtdbtk_r232_data.tar.gz.part_*
```

The part count is release-specific — R226 had 14 (`aa`..`an`). `cat` joins whatever
matches the glob without complaint, so a part that failed to download produces a
corrupt archive rather than an error: check you have all 12 before joining.

### Platon

```bash
wget https://zenodo.org/record/4066768/files/db.tar.gz
tar -xzf db.tar.gz && rm db.tar.gz
```

## What the workflow fetches for itself

These land under `output_dir` and are shared by every sample in the run. Reuse the
same output directory across runs of a project and they are downloaded once.

| Database | Where it lands | Link key | Read in |
|---|---|---|---|
| PhiX | `01.reads/phix/` (kept: the genome, and the Bowtie2 index the first run builds from it, about 8 MB) | `links.phix_link` | `illumina`, `hybrid` — **required** |
| CARD | `05.amr/card_db/` (kept, about 50 MB) | `links.card_link` | `illumina`, `hybrid` — **required** unless `directories.card_db` is set |
| dbCAN | `04.annotation/dbcan/<version>/` (about 4.6 GB) | `links.dbcan_link` | all |
| antiSMASH | `04.annotation/antismash/databases/` (about 9.4 GB) | — (its own downloader) | all |
| CheckV | `07.phages/checkv_db/` (about 6.4 GB) | `links.checkv_link` | all |
| VirSorter2 | `07.phages/vs2_db/` (about 9.8 GB) | — (`virsorter setup`) | unless `phage.caller: genomad` |
| geNomad | `07.phages/genomad_db/` (about 1.5 GB) | `links.genomad_link` + `genomad_md5` | only when `phage.caller: genomad` |
| Baktfold (about 22 GB, with the ProstT5 model) | `04.annotation/baktfold/databases/` | — (`baktfold install`) | only when `baktfold.run` or `traits.run` is true; the trait profile uses its ProstT5 model |
| EcoFoldDB v2.0 (a 0.57 GB archive, about 0.8 GB unpacked) | `04.annotation/traits/databases/` | `links.ecofolddb_link` + `ecofolddb_md5` | only when `traits.run: true` |
| NCBI UniVec build 10.1 (about 1.7 MB; only its 151 Illumina records are kept) | `02.assembly/adapter_lists/` | `links.univec_link` + `univec_sha256` | all, for the [adapter screen](../analysis/assembly-qc.md#adapter-screen-blast); both keys are optional and default to build 10.1 |

The ONT, PacBio and MGI adapter sequences the screen also searches for ship with BacFlux
in `workflow/data/adapters/`; Illumina's are downloaded because UniVec marks them as
copyright Illumina, Inc.

`phix_link` and `card_link` ship empty and are required in the two modes that have
short reads, `card_link` only when `directories.card_db` is empty. An unset one stops
the run at parse time, naming the key. BacFlux checks no checksum for the PhiX and
CARD downloads. A cut-off or damaged file still stops the run, because both formats
carry their own checks: `bowtie2-build` stops on a damaged gzip file and `tar` on a
damaged bzip2 archive.

Two defaults point at Zenodo mirrors rather than the publisher's own host: CheckV's
official database lives on `portal.nersc.gov`, as does geNomad's downloader, and
[NERSC](https://www.nersc.gov/) is often unreachable, sometimes for a whole day. The
CheckV default is an unmodified copy of the official archive, and the geNomad default
is the Zenodo record published by geNomad's own authors. Change `links.genomad_md5`
whenever you change `links.genomad_link`: a mismatch stops rule `genomad_db` before
the archive is extracted. The same holds for `links.ecofolddb_md5` and rule
`trait_db`. EcoFoldDB's default is the authors' Zenodo record, whose catalogue names
are the ones the trait rules use.

!!! note "The dbCAN pin"

    `dbcan` is pinned to 5.1.2 with a version-pinned Zenodo copy of its database,
    because run_dbcan's official mirror only ever hosts the current one, and moving to
    5.2.x is not a drop-in swap. See [Annotation](../analysis/annotation.md) for what
    the two versions call differently.

### Fetching everything in one step

Each database is normally fetched by the first run that needs it. The `download_all`
target fetches all of them at once, mobilome data sets included, and runs nothing
else:

```bash
snakemake download_all --sdm conda --cores 4 --configfile config/config_custom.yaml
```

Name the target straight after `snakemake`: `--sdm` and `--configfile` each accept
several values, so a target written after them would be read as one of those.

It asks for exactly what this config would download. The same switches decide, so
nothing that a `directories.*_db` copy replaces, and nothing for a layer that is off,
is fetched. Run it from the directory you will launch the real run from, with the
same config (and the same `--conda-prefix`, if you use one), so the run finds the
databases and the download environments already in place. A run whose jobs have no
internet at all, for example a whole run inside one cluster batch job, also needs
every other environment built beforehand, with `--conda-create-envs-only`:
`download_all` builds only the environments of the download steps. Both steps are in
[Preparation, on a computer with internet](../reference/running.md#cluster-preparation).

Two things it does not fetch:

- **the five databases you download by hand**, above. Have them in place first:
  every Snakemake command checks their folders while it reads the workflow,
  `download_all` and `--conda-create-envs-only` included, and stops if one is
  missing;
- **the Medaka model weights** in the long-read modes. The model check that
  downloads them reads the filtered long reads, so it cannot run before they exist.
  A long-read run with no internet needs that check to have run once on a computer
  with internet, or `parameters.<mode>.medaka_model: false`.

Every download rule is a *local rule*: when a cluster executor sends the other jobs
to compute nodes, the downloads still run on the computer that runs Snakemake, so an
ordinary cluster run needs internet only there.

## Pointing at a copy you already hold

Set any of these and the corresponding download is skipped entirely.

| Key | Point it at | Worth setting because |
|---|---|---|
| `directories.checkv_db` | the **parent** directory holding the versioned folder, e.g. `/db/checkv/` containing `checkv-db-v1.5/` | the official host is often down |
| `directories.vs2_db` | what `virsorter setup` produced (~10 GB) | only read when `phage.caller: virsorter2` |
| `directories.antismash_db` | what `download-antismash-databases` produced | large |
| `directories.dbcan_db` | a dbCAN database matching the version in `links.dbcan_link` | avoids a repeat download per project |
| `directories.card_db` | an extracted CARD database | otherwise CARD is downloaded once into each output folder and kept there; only read in `illumina` and `hybrid` |
| `directories.genomad_db` | the **inner** `genomad_db/` directory — the one holding `version.txt` and `genomad_db.dbtype` | its downloader hard-codes one host with no mirror option, so a local copy is the only fallback; only read when `phage.caller: genomad` |
| `directories.baktfold_db` | the directory `baktfold install -d <dir>` filled | about 22 GB per output folder otherwise; only read when `baktfold.run` or `traits.run` is true |
| `directories.ecofolddb_db` | the `EcoFoldDB_v2.0/` folder of the **Zenodo** archive — the one holding `EcoFoldDB.dbtype` and `EcoFoldDB_descriptions.txt` | only read when `traits.run: true`. The copy in the authors' GitHub repository names some entries differently, and the run stops on it, naming them |

For these optional local paths, BacFlux checks during planning, in a run that reads
the path, that the directory exists and contains database-specific files. The five
required paths get the same check in every run, and more: BacFlux reads the Bakta
database version and the GTDB release, and `blast_db` must hold the BLAST database
that `parameters.nt_version` names. The details are under
[Practical notes](#practical-notes).

**Switching to another release in an existing output folder.** A database the workflow
downloaded, or linked from your copy, is kept in the output folder. Under
`--rerun-triggers mtime`, a changed link or `directories.*_db` path does not replace
it, and new samples are then analysed against the old copy. To switch, delete that
database's folder in the output folder first, or start a new output folder. Deleting
the folder re-runs nothing by itself: finished samples keep the results made with the
old copy until the database is fetched again, by `download_all` or by the next run that
needs it, such as one that adds a sample. From then on, every step that read it is
redone; for CARD, read in `illumina` and `hybrid`, that is every sample in the folder
from its PhiX screen onwards, the assembly included. The PhiX index is not downloaded
but built, by the next run that screens a sample; `download_all` does not build it.

!!! warning "`version.txt` must be readable, not merely present"

    In a shared database directory it easily ends up mode 0640 while the big files
    beside it are world-readable. The check reads the file.

## The mobilome layers

The optional mobilome module fetches up to five more data sets — the CONJscan models
whenever the module runs, and ICEscan, TnCentral, ICEberg and ISOSDB only when you
configure a source for each. Those four each have a `dir:` key for a copy you already
hold, and all five write a `PROVENANCE.txt` recording what actually arrived. See
[Optional layers](../mobilome/optional-layers.md).

## Practical notes

**Downloads bring their own tools.** The rules that fetch and unpack a database take
`wget`, `tar`, `gzip` and `bzip2` from `workflow/envs/download.yaml`, or from the
tool's own environment for geNomad, VirSorter2 and CheckV; the mobilome layers fetch
with `curl`, `wget` and `unzip` from theirs. The computer needs nothing beyond the standard
Unix utilities ([Installation](installation.md)).

**A wrong required path stops the run at once; a damaged database does not.** Each of
the five `directories.*_db` values must be an existing directory holding one file that
only that database has: `version.json` (Bakta), `nodes.dmp` (`blast_db`), `eggnog.db`
(eggNOG), `metadata/metadata.txt` (GTDB-Tk) and `mps.dmnd` (Platon). A dry run checks
this before any job starts, so an empty path, a typo or the folder one level above the
database stops it with the key's name. Two of those files are also read, for the
release: a Bakta `version.json` that gives a database version other than 6 stops the
run, and so does a GTDB-Tk `metadata/metadata.txt` that names a release older than
R232; a newer release prints a `[BacFlux] WARNING`, after which the run goes on. An
empty file, as in the dry-run stubs, is not read. `blast_db` must also hold,
directly, the BLAST database that `parameters.nt_version` names: its `.nal` file, or
its `.nin` file for a database in one volume, or the run stops. The databases
themselves are not opened, so a copy that is incomplete surfaces only when its tool
runs. A dry run that reaches the job table means the plan is sound, not that every
database is complete.

**BacFlux does not check how old a database is.** Beyond the two release checks
above, the release you use is your choice and part of what makes a result
reproducible, so check each provider for a newer release when you start a new project.

**Disk.** The five databases under [The five you download](#the-five-you-download)
take about 530 GB with the full Bakta database and about 450 GB with the light one,
mostly `core_nt` and GTDB; actual usage depends on the nucleotide database release.
The light Bakta database costs some annotation depth. The databases BacFlux fetches
into `output_dir` add about 30 GB with the default phage caller, VirSorter2, and about
22 GB with `phage.caller: genomad`, before any analysis output (sizes in
[What the workflow fetches for itself](#what-the-workflow-fetches-for-itself)).
Baktfold's database adds about 22 GB when `baktfold.run` or `traits.run` is true,
EcoFoldDB about 0.8 GB with `traits.run: true`, and the mobilome module's data sets
up to about 0.2 GB, with all four optional layers on. A copy you already hold and name
in a `directories.*_db` key takes almost no space there: BacFlux builds a symlink view
of it (for CheckV, plus its rebuilt DIAMOND index, about 950 MB).

## Next

- [Quick start](quick-start.md) — the config keys these paths go in.
- [Configuration](../reference/configuration.md) — every key, with its default.
- [Troubleshooting](../troubleshooting.md) — what a missing or half-extracted database
  looks like when it fails.
