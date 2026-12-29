# The interview for a BacFlux config

Ask only what applies and what the files do not show, at most four questions at a time. Give your proposal with each question. Look first in earlier configs (`config/runs/`, `config/config_custom.yaml`): the database folders are usually the same.

## 1. For every run

| Ask | Key | Proposal |
|---|---|---|
| Is every sample one isolate? Which genus do you expect? | none; it tells you how to judge the contamination screen | |
| Where do the results go? | `directories.output_dir` | a new folder per project, outside the repository, with a path of at most 71 bytes. For a longer one, set `directories.tmp_dir` too |
| Where are the five databases? | `directories.bakta_db`, `blast_db`, `eggnog_db`, `gtdbtk_db`, `platon_db` | the paths of an earlier config; else the `get-databases` skill |
| How many cores may a run use? | `resources.threads` is the most one step takes; the total is `--cores` at the launch | 16 and 16 |
| How much memory has the computer? | `resources.ram_gb` | 64, and never below 60. Settle it before the first run |

`illumina` and `hybrid` need two links that the template leaves empty. Propose these two:

- `links.phix_link`: `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/819/615/GCF_000819615.1_ViralProj14015/GCF_000819615.1_ViralProj14015_genomic.fna.gz`
- `links.card_link`: `https://card.mcmaster.ca/download/0/broadstreet-v4.0.2.tar.bz2`

## 2. Nanopore reads: the Medaka model

Medaka's models are made for one kind of flow cell. The wrong one puts errors into the genome that no later step shows: 115 pseudogenes instead of 37 on an R9.4.1 test genome (`docs/methods_medaka_model.md`). Ask for the flow cell, the kit, the device, the basecalling mode (fast, hac or sup), and whether the DNA was amplified by PCR.

| Flow cell and kit | `parameters.<mode>.medaka_model` |
|---|---|
| R10.4.1 (Kit 14: SQK-LSK114, SQK-RBK114), native DNA, hac or sup | `auto`; if the read headers name no basecaller: `r1041_e82_400bps_bacterial_methylation` |
| R10.4.1, DNA amplified by PCR | the standard model of the basecaller, for example `r1041_e82_400bps_sup_v4.2.0` |
| R9.4.1 (older kits: SQK-LSK109, SQK-RBK004), MinION or GridION | `r941_min_hac_g507`, or `r941_min_sup_g507` or `r941_min_fast_g507` for that mode |
| R9.4.1, PromethION | `r941_prom_hac_g507`, or `r941_prom_sup_g507` or `r941_prom_fast_g507` |
| anything else | no guess: the log of `check_medaka_model` lists the models of the installed Medaka |

- `auto` reads the basecaller from the read headers. Reads from SRA or ENA have lost it, and `auto` never works for R9.4.1. `check-setup` reads the headers and says which case it is.
- If only the mode is unknown for R9.4.1 reads, propose the hac model and say that it is an assumption.
- A model with `fast` in its name also changes how Flye assembles.
- `false` skips the polishing. Propose it only when the user asks.

## 3. The contamination screen

`auto` keeps the genus that most of the assembly belongs to, and suits a pure isolate. Ask only when something speaks against it:

- The user knows of two organisms in the sample, or a plasmid is known to go missing: `mode: include` with both genera in `include_genera`.
- The organism is far from anything in the databases: BacFlux discards contigs without a BLAST hit (`discard_no_hit: true`, also when the key is missing). To keep them, use `mode: off`, or `exclude` with `discard_no_hit: false`.
- One sample needs something else than the others: a row in a `sample_overrides` file.

## 4. Optional parts

Ask once, together. All are off in the template.

| Part | Key | What it adds | What it costs |
|---|---|---|---|
| mobilome | `mobilome.run` | for each resistance gene, whether a mobile element or a plasmid carries it, as a tier from 1 to 6 | about 15 minutes per genome; its models are for non-commercial use only |
| trait profile | `traits.run` | genes for plant growth, biocontrol, stress and degradation | about 1 h 50 min per genome on 16 cores, and 23 GB of databases |
| Baktfold | `baktfold.run` | names for hypothetical proteins, from their predicted structure | a few minutes per genome, and 22 GB of databases, which the trait profile shares |
| geNomad | `phage.caller: genomad` | another phage caller and a second opinion on plasmids | academic, non-commercial use only |

The mobilome has four layers of its own, off as well: `icescan` (more element classes, same licence as the models), `tncentral` (names transposons; tier 4 needs it), `iceberg` (names ICEs) and `isosdb` (copy numbers, only with Illumina reads). Propose them only for a question that needs them; see `docs/mobilome/optional-layers.md`.

## 5. Settings to leave alone

Change these only when the user asks for it and knows why. The template's comments explain each.

- `parameters.spades_kmers: auto`, `parameters.eggnog.dbmem: false`
- `parameters.long_read_qc`: the defaults protect the reads of small plasmids
- in the block of the mode: `flye_input_mode: auto`, `ont_adapter: detect`, `medaka_model_fallback_auto: false`, `short_read_guidance: false`
- `parameters.decontamination.auto_vote: bp`, `discard_no_hit: true`, `long_read_mode: off`
- every link and checksum that the template fills in: they belong together
- `mobilome`: `max_composite_span_bp`, `coverage_profile`, `contig_boundary_bp`, `require_trna_boundary_for_high` and every `min_...` value: the published checks were made with these
- `traits.max_gene_gap`, `baktfold.fast`
- `resources.runtime_hours`: read only on a cluster
