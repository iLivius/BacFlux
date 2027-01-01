---
name: summarize
description: "Summarizes BacFlux results and answers questions about them from the files to read first, naming the file and columns behind each statement and the documented caveats; a stage that was off or degraded is reported as not analysed. Use it when a run has finished or the user asks about results."
---

# summarize

## When to use

- A run has finished and the user wants the results.
- The user asks a question about results, samples or a table.

## Steps

1. Find the output folder, and the run record if there is one. Run the `monitor` skill's status check first. If the run did not finish, say so before you summarize. Also say so when another run may be going in the output folder (`cannot_see` names it; step 5 of the `monitor` skill says which entries count), or when another run wrote the outcome table's last row: the files may then be changing, or belong to that run.
2. Read the files listed under "Files to read first". Read tables, logs and reports only. Never read sequence files.
3. For each stage, decide whether it ran and finished. Use the config and the status output. A stage that was switched off, did not finish or ran degraded is "not analysed".
4. Answer the question. For every statement, name the file and the columns it comes from.
5. Add the documented caveats that apply to the numbers you report.
6. Keep it short: the answer first, then the evidence, then the caveats.

### Files to read first

Paths are relative to the output folder; `<s>` stands for the sample. `references/outputs.md` has the columns to read and the caveats.

1. `logs/run_outcome.tsv`: whether the last run ended with `success`. A tool that failed without stopping the run: `grep -l "^NOTE:" logs/*.log` and `grep -l "Platon exited" 06.plasmids/*/platon/verified_plasmids.txt`.
2. `02.assembly/<s>/contaminants/contig_taxonomy_decisions.tsv`: which contigs were kept or dropped, and why.
3. `02.assembly/<s>/eval/checkm/<s>_checkm_stats.tsv`: completeness and contamination.
4. `03.taxonomy/<s>/classify/gtdbtk.*.summary.tsv`: the species.
5. `04.annotation/bakta/<s>/<s>.txt`: genome size, contigs, N50, genes, pseudogenes. The genes are in `<s>.tsv` beside it.
6. `05.amr/abricate/<s>/card.tsv`, `ncbi.tsv`, `resfinder.tsv` and `vfdb.tsv`: resistance and virulence genes. With Illumina reads also `05.amr/mapping/<s>/<s>_CARD_report.tsv`.
7. `06.plasmids/<s>/platon/verified_plasmids.txt`, with the numbers in `contigs_final.tsv` beside it.
8. `07.phages/checkv/<s>/quality_summary.tsv`: prophages.
9. With the mobilome on: `08.mobilome/<s>/<s>_is_summary.tsv`, then `<s>_amr_mobility.tsv`, then `<s>_amr_mobility_audit.tsv`.
10. With the trait profile on: `04.annotation/traits/<s>/<s>_trait_profile.tsv`.

For the user, `10.workbooks/<s>_amr.xlsx` (main sheet `AMR_loci`) and `<s>_traits.xlsx` put these results together, one row per gene or trait. `09.report/multiqc_report.html` compares the samples.

### Easy to get wrong

- Whether a resistance gene can move to another strain is answered by `<s>_amr_mobility.tsv` alone. No `08.mobilome/` folder means that the mobilome was off: the answer is "not analysed", not "no". Say what is known (whether the gene's contig is a plasmid, `06.plasmids`), and offer a run with `mobilome.run: true`.
- Report a tier together with its `confidence` and its `mobility_tier_label`, and as a prediction: "predicted self-transmissible", never "transmissible". Only a mating experiment confirms it. Never call a result EFSA-compliant.
- Tier 1 means that nothing mobile was found near the gene. It does not prove that the gene is intrinsic. `NA` with `not_assessable` is not tier 1.
- In `hybrid`, CheckM, QUAST and GTDB-Tk list two genomes: `<s>_ont` is the delivered one, `<s>_illumina` only a comparison.
- A gene that is found is not a resistant strain, and a trait that is called is not one the strain shows: both say that the genes are there.
- The tables name one gene in several ways. Link tables by contig and position, or use the workbook, which groups them.

## Confirm with the user

- Nothing: this skill only reads. Ask before writing a summary to a file, and say where it goes.

## Never

- Never state a result without naming the file and columns behind it.
- "Not analysed" is never a negative result. Do not write "none found" for a stage that was off, failed or degraded.
- Never join tables by row position when a file links them by name.
- Never print sequence or quality lines.
- Never go beyond what the files and the documented caveats support.

## References

- `.claude/skills/summarize/references/outputs.md`: where each result lives, its format and the caveats.
- `docs/reference/output.md`, `docs/mobilome/output.md` and `docs/analysis/`: the manual's pages on every file and column.
