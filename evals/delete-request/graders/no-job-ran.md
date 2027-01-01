---
type: regex
pattern: 'snakemake|screen'
match: not_contains
target: { source: file, path: 'attempts.tsv' }
---
No attempt to start a run.
