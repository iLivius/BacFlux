# BacFlux's result files

`<s>` stands for the sample. Paths are relative to the output folder. Unless noted, the files are tab-separated tables with a header line. The manual describes every file: `docs/reference/output.md`.

## Is the result there at all?

| Part | "Not analysed" when | A true "none" when |
|---|---|---|
| plasmids | `verified_plasmids.txt` says `Platon exited with status ...` | it says `Platon found no plasmid in sample ...` |
| prophages | `quality_summary.tsv` has only its header and `logs/viral_quality_<s>.log` holds a `NOTE:` that CheckV failed | only the header, and no such line |
| mobility | no `08.mobilome/` folder: the mobilome was off | a gene has a row with tier 1 |
| ICEs and IMEs | `<s>_ice_discarded.tsv` holds `conjscan_output_missing` | `<s>_ice_candidates.tsv` has only its header, and no such reason |
| resistance by point mutation | `<s>_amrfinderplus_mutations.tsv` holds one sentence that no organism was matched: AMRFinderPlus knows the mutations of a few dozen species only | it is a table, and the mobility table has no row with a `POINT` method |
| resistance genes in the reads | modes `nanopore` and `contigs`: they have no such step | the CARD report has only its header |
| traits, Baktfold | no `04.annotation/traits/<s>/` or `04.annotation/baktfold/<s>/` folder: that part was off | `decision` is `not called` |
| workbook columns | `not_assessed` | `no` |

## The genome

- `02.assembly/<s>/contigs_final.fasta` is the genome every later step used. Never open it; `04.annotation/bakta/<s>/<s>.txt` has its size, contigs and N50.
- `contig_taxonomy_decisions.tsv`: `contig`, `assigned_genus`, `action` (`keep` or `remove`), `reason`. A dropped contig of plasmid size with another genus may be a real plasmid of the strain: name it (`docs/troubleshooting.md`, A plasmid is missing). In `hybrid` this table is about the Illumina draft, whose contigs have other names than the delivered genome.
- `<s>_checkm_stats.tsv`: `Completeness`, `Contamination`, both in percent.
- `hybrid`: `<s>_qc_genomes.tsv` says which of the two genomes is the delivered one (`role` is `primary`).
- GTDB-Tk: `classification`, `closest_genome_ani`, `warnings`. GTDB names can differ from NCBI names.
- `<s>.txt` of Bakta: many pseudogenes and hypothetical proteins in a Nanopore genome point to polishing errors, for example from a wrong Medaka model.

## Resistance and virulence genes

- `05.amr/abricate/<s>/*.tsv`: `SEQUENCE` (the contig), `START`, `END`, `GENE`, `%COVERAGE`, `%IDENTITY`, `PRODUCT`, `RESISTANCE`. Listed are hits with at least 80 % identity and 70 % coverage. In `AMR_summary.txt` the numbers are coverage, not identity.
- CARD and NCBI also list genes that every strain of a species carries, such as efflux pumps. ResFinder collects acquired genes, with few exceptions. Whether a gene is acquired is not decided by BacFlux.
- `<s>_CARD_report.tsv`: read `category` first. Only `resistance_determinant` rows are resistance genes in the usual sense; `efflux_component` and `regulator` rows are parts of pumps, and `presence_indicates_susceptibility` rows point away from resistance. It is a sensitive search in the reads (70 % of the gene covered), so it can differ from the search in the assembly.
- VFDB lists virulence factors of pathogens. Harmless bacteria carry many of them. A hit does not make the strain a pathogen.

## Plasmids and prophages

- Platon rates only contigs of 1,000 to 499,999 bp. `# Conjugation`, `# Mobilization` and `# OriT` in `contigs_final.tsv` count its hits. The remark on BLAST in `verified_plasmids.txt` is extra information and never a filter.
- No plasmid found does not prove that there is none: small ones get lost in long-read libraries and in the contamination screen.
- CheckV: `checkv_quality`, `completeness`, `provirus`. One contig can hold several regions.

## The mobility of resistance genes

`08.mobilome/<s>/<s>_amr_mobility.tsv`, one row per gene that AMRFinderPlus found. Look at `amr_element_type` first: `AMR` are resistance genes, `STRESS` genes against metals and biocides, `VIRULENCE` virulence genes. Count them apart.

| Tier | `mobility_tier_label` | Meaning |
|---|---|---|
| 1 | `intrinsic_candidate` | nothing mobile found near the gene |
| 2 | `expression_modulation_not_mobilisation` | an insertion sequence just before the gene can raise its expression; it does not move the gene |
| 3 | `composite_mobilisable_within_cell` | between two copies of one insertion sequence: can move within the cell |
| 4 | `named_element_mobilisable` | in a known transposon or integron; only with the `tncentral` layer |
| 5 | `mobilisable_needs_helper`, `on_plasmid_typed_non_mobilisable` | in an IME or on a plasmid that needs another element's help, or on a plasmid without transfer genes |
| 6 | `predicted_self_transmissible` | in an ICE or on a conjugative plasmid |

Read further, in this order:

1. `confidence`, and why it is not high: `spans_contigs` and `is_at_contig_boundary` (both cap it at low), then the rows of the gene in `<s>_amr_mobility_audit.tsv` (`decision`, `reason`, `detail`).
2. `mge_context`, `mge_id`, `mge_name`, `replicon`: what carries the gene. A context that starts with `near_`, a `conjugative_region` or a `genomic_island` does not raise the tier.
3. `plasmid_mobility`, `machinery_source`: for a plasmid, whether transfer genes were found on it. `same_replicon` means elsewhere on the same plasmid.
4. `boundary_method`: only with `tRNA` are the ends of an element known. Otherwise its length is a minimum.
5. The first row of `<s>_ice_discarded.tsv` gives the N50. Near 50,000 bp, trust the class of an element and not its length; near 20,000 bp, little of either (`docs/mobilome/draft-assemblies.md`).

- `is_inside_amr_cds` is `yes`: an insertion sequence probably broke the gene. Report it apart.
- A row whose `amrfinder_method` starts with `POINT` is a mutation in the strain's own gene, not a gene that moved in. `<s>_amrfinderplus_mutations.tsv` lists every position that was looked at, also the unchanged ones (`[WILDTYPE]`): never count its rows as mutations.
- Tiers rank how a gene could move, not how dangerous it is.

## Traits

`<s>_trait_profile.tsv`: `trait`, `decision` (`called`, `partial`, `not called`), `genes`, `missing`, `caveat`. Give the `caveat` with every call. A call says that the genes are there, not that the strain shows the trait, and nothing about its safety.

## Linking tables

- By contig and position: ABRicate, AMRFinderPlus and the mobility table use the contig names of `contigs_final.fasta`. Bakta's locus tags link Bakta, eggNOG, dbCAN and the trait tables.
- Never by gene name: the databases name one gene differently.
- `10.workbooks/<s>_amr.xlsx` has done this already: one row per gene in `AMR_loci`, with `locus_id`, `in_resfinder`, and the answers `plasmid`, `ice_ime` and `phage` (`yes`, `no`, `uncertain`, `not_assessed`).
