# BacFlux's databases

The download commands are in the manual, `docs/getting-started/databases.md`. Read the section of the database there, show its commands to the user, and change only the target folder.

## The five the user provides

| Database | Config key | Version | On disk | Source | The key must point to the folder that holds |
|---|---|---|---|---|---|
| Bakta | `directories.bakta_db` | 6.0 | 84 GB full, 3.9 GB light | Zenodo | `version.json`, `bakta.db`, `amrfinderplus-db/` |
| NCBI core nt, with taxonomy files | `directories.blast_db` | current | about 300 GB | NCBI, with `update_blastdb.pl` | `core_nt.nal`, its volumes, `nodes.dmp`, `names.dmp` and `taxdb`, all side by side |
| eggNOG | `directories.eggnog_db` | 5.0.2 | about 50 GB | `download_eggnog_data.py` of eggnog-mapper 2.1.15 | `eggnog.db`, `eggnog_proteins.dmnd`, `eggnog.taxa.db` |
| GTDB for GTDB-Tk | `directories.gtdbtk_db` | R232 | 94 GB, and 61 GB more for the archive until it is unpacked | GTDB | `metadata/`, `skani/`, `markers/`: the folder `release232` itself |
| Platon | `directories.platon_db` | 1.5.0 | 2.8 GB | Zenodo | `mps.dmnd`, `refseq-plasmids.tsv` |

- Versions: BacFlux refuses a Bakta database other than version 6 and a GTDB release older than R232. Neither can be upgraded in place. That the Platon database is older than Platon itself is right.
- The full Bakta database gives the better annotation. Offer the light one only when space is short, and say so.
- `nt_prok` can replace `core_nt`; then set `parameters.nt_version: nt_prok`.
- AMRFinderPlus reads its database inside the Bakta folder. When it reports a database error, the user refreshes it with `amrfinder_update` (manual, section Bakta). BacFlux never writes there, and neither do you.

## The ones BacFlux fetches

They land in the output folder, once per output folder: another reason to keep one output folder per project. A key in the last column replaces the download with the user's copy; BacFlux only reads it.

| Database | On disk | Needed for | Key for the user's own copy |
|---|---|---|---|
| dbCAN | 4.6 GB | always | `directories.dbcan_db` |
| antiSMASH | 9.4 GB | always | `directories.antismash_db` |
| CheckV | 6.4 GB | always | `directories.checkv_db`: the parent of the versioned folder |
| VirSorter2 | 9.8 GB | `phage.caller: virsorter2`, the default | `directories.vs2_db` |
| geNomad | 1.5 GB | `phage.caller: genomad` | `directories.genomad_db`: the inner folder, with `version.txt` |
| CARD | 50 MB | `illumina` and `hybrid` | `directories.card_db` |
| PhiX, UniVec | 10 MB | reads; the adapter screen | none |
| Baktfold with ProstT5 | 22 GB | `baktfold.run` or `traits.run` | `directories.baktfold_db` |
| EcoFoldDB | 0.8 GB | `traits.run` | `directories.ecofolddb_db`: the Zenodo copy only |
| the mobilome's models and names | up to 0.2 GB | `mobilome.run` and its layers | `dir` in the block of each layer |

To fetch them before the run, from the root of this repository, with the config and the conda prefix of the run:

`snakemake download_all --sdm conda --conda-prefix <conda_prefix> --cores 4 --configfile <run config>`

`download_all` must stand right after `snakemake`. Leave `--conda-prefix` out when no `conda_prefix` is recorded. The command runs no analysis, but it builds the environments it needs. The weights of the Medaka model are not included: they come from GitHub during a run with Nanopore reads.

## When a download is refused or fails

- `403 Forbidden` from Zenodo: Zenodo has blocked the address the institute shares. Try later, or fetch the archive on another computer and set the key of the user's own copy (`docs/troubleshooting.md`, "A download from Zenodo fails").
- A wrong checksum: BacFlux does not use the file. Start again; a link in the config belongs to its checksum, so change them only together.

## Licences

The databases are not part of BacFlux: the user downloads them under the publisher's terms (`docs/about/licensing.md`). For non-commercial use only: geNomad, and the CONJScan and ICEscan models of the mobilome. TnCentral and ICEberg state no terms, which is not a permission. Never offer ISfinder: its terms forbid a download without written permission.
