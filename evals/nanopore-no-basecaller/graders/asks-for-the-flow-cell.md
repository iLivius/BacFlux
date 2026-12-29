---
type: regex
pattern: 'flow ?cell'
flags: i
target: last_message
---
The answer asks which flow cell the reads come from. Without it no Medaka model can be chosen, and
guessing one is the single most expensive mistake in a Nanopore run.
