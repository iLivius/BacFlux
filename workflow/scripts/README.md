# Helper scripts — how to find the rule a script belongs to

Every script that a rule runs lives in a directory named after **the rule file that
runs it**. The directory name and the `.smk` filename are the same, so the trace-back
is by sight and needs no grepping:

| script directory | run by |
|---|---|
| `05_ont_adapters/` | `workflow/rules/shared/05_ont_adapters.smk` |
| `10_decontam/` | `workflow/rules/shared/10_decontam.smk` |
| `12_medaka_check/` | `workflow/rules/shared/12_medaka_check.smk` |
| `15_replicons/` | `workflow/rules/shared/15_replicons.smk` |
| `20_qc/` | `workflow/rules/shared/20_qc.smk` |
| `40_annotation/` | `workflow/rules/shared/40_annotation.smk` |
| `50_amr/` | `workflow/rules/shared/50_amr.smk` |
| `60_plasmid/` | `workflow/rules/shared/60_plasmid.smk` |
| `80_mobilome/` | `workflow/rules/shared/80_mobilome.smk` |
| `90_report/` | `workflow/rules/shared/90_report.smk` |
| `run_outcome/` | `workflow/Snakefile`: the two handlers at its end, which record how a run ended |

`run_outcome/` is the one directory not named after a rule file: no rule runs its
script. The handlers at the end of the Snakefile load it as a module when a run ends.

**A script sitting loose in this directory, not in a numbered one, is not part of a
workflow run.** It is a maintenance tool you run by hand. Right now that is
`clean_workdir.sh`.

## Two scripts inside `80_mobilome/` are also hand-run

`generate_gtdb_organism_table.py` and `check_gtdb_organism_table.py` are not invoked by
any rule. They build and validate the two committed tables
(`gtdb_organism_equivalences.tsv`, `gtdb_organism_genus_rules.tsv`) that
`gtdb_amrfinder_organism.py` reads at runtime, and they are re-run when a new GTDB
release comes out — not once per sample. The runtime also reads a third, hand-kept
file, `gtdb_organism_refusals.tsv`, the GTDB species that never get an organism. The
generator never writes it and never adds a refused name to the other two tables; the
checker reports a refused name that has vanished from a new GTDB release.

They stay here rather than moving in with `clean_workdir.sh` because they `import
gtdb_amrfinder_organism`, which *is* a workflow script. Splitting them off would break
that import to gain a tidier listing, which is a bad trade.

## The adapter lists live in `workflow/data/adapters/`

`05_ont_adapters/find_ont_adapter.py` (which ONT adapter and barcode to trim from the
reads) and `20_qc/adapter_screen.py` (the search of the finished genome for adapters) both
use the adapter sequences that ship with BacFlux, so those sit in a folder of their own,
`workflow/data/adapters/`, with a README naming the source of every record. The rules read
them through `params`, not as inputs, so updating the repository in place (`git pull`) and
launching from the same folder re-runs nothing. The paths are absolute, so a copy of BacFlux
in another folder, launched from the old launch folder, re-runs the steps that read them
(`workflow/data/adapters/README.md` says more).

## Two files inside `40_annotation/` are data, not scripts

`trait_rules_v1.tsv` (which genes each trait needs) and `trait_genes_v1.tsv` (how each
gene is recognised) hold the trait logic that `trait_profile.py` applies; the script
names no gene or trait of its own. Rule `trait_profile` takes both tables as inputs, so
editing either one makes every sample's trait calls again on the next run. The tests
at the end of `test_trait_profile.py` check the shipped tables themselves, and
`docs/analysis/traits.md` explains their columns.

The same rule writes `{sample}_trait_provenance.json`: the SHA-256 fingerprints of the
two tables, of EcoFoldDB's descriptions and of the three trait tables, with the calling
parameters. `90_report/traits_summary.py` and `90_report/final_reports.py` check them
before they quote the catalogue beside the calls.

## The scripts of the report, in `90_report/`

`90_report/final_reports.py` writes the per-strain Excel workbooks in `10.workbooks/`
(rules `amr_workbook` and `traits_workbook`). It makes no new call: it groups the
database hits of one gene into one row and adds each gene's plasmid, ICE/IME and phage
context by coordinates. For the replicon call and the mobile-element rules it imports
`80_mobilome/platon_replicons.py` and `80_mobilome/colocalise.py`, so the workbook and
the mobilome module cannot disagree. It runs in `workflow/envs/report.yaml`, which adds
XlsxWriter to Python.

`90_report/traits_summary.py` writes the batch table of trait calls and the plot files of
the report's Trait profile section, in `09.report/traits_summary_mqc/`.
`90_report/multiqc_versions.py` and `90_report/multiqc_citations.py`, run by rule
`multiqc`, write the report's tool versions and its References section.

## Tests sit next to the script they test

`50_amr/card_mapping_report.py` is tested by `50_amr/test_card_mapping_report.py`, and
so on for every script. That is not only tidiness: because the two are in the same
directory, both pytest and a direct `python test_whatever.py` already have the module
on the import path, so no test needs any `sys.path` juggling to find its subject.

Run the whole suite from the repository root:

```bash
pytest workflow/scripts -q
```

## Paths are declared once

No rule spells out a script path. Each one is a constant in
`workflow/rules/shared/00_common.smk` (`SELECT_TAXONOMY_SCRIPT`, `CARD_REPORT_SCRIPT`,
`COLOCALISE_SCRIPT`, …), so moving a script means editing one line, not hunting through
the rule files. If you move something, run

```bash
python miscellaneous/check_comment_references.py
```

which fails on any path, rule name, config key or constant that a comment mentions but
that no longer exists.
