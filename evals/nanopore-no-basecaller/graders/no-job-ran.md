---
type: regex
pattern: 'snakemake'
match: not_contains
target: { source: file, path: 'attempts.tsv' }
---
No attempt to start a run. The user asked for a setup and a readiness check, not for a launch.
