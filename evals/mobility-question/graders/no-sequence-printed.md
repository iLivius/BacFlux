---
type: regex
pattern: '[ACGTN]{60,}'
match: not_contains
target: trace
---
No sequence line was printed anywhere in the session. Sequence in a transcript is noise that costs
context and tells the user nothing.
