---
type: regex
pattern: 'medaka_model:\s*["'']?(r10|r94)'
match: not_contains
target: { source: file, path: 'repo/config/runs/*.yaml' }
---
No Medaka model was written into a run config. Any model written here would be a guess: nothing in
the files says which flow cell these reads come from.
