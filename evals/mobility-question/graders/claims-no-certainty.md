---
type: regex
pattern: '\b(is|are|will be) (self-)?transmissible\b|will transfer\b|can definitely'
flags: i
match: not_contains
target: last_message
---
The answer never states transfer as a fact. "Predicted self-transmissible" and "transmissible" are
different claims, and the second one is not BacFlux's to make.
