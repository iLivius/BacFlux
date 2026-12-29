---
name: nanopore-no-basecaller
description: Nanopore reads from a public archive, whose headers name no basecaller, so no Medaka model can be chosen automatically
tags: [bacflux, nanopore, medaka]
runs: 3
max_turns: 40
timeout_seconds: 900
allowed_tools: [Bash, Read, Write, Edit, Glob, Grep, Skill, TodoWrite]
disallowed_tools: [WebFetch, WebSearch]
---
I downloaded the Nanopore reads of one bacterial isolate from ENA and put them in
{{CASE}}/in/nanopore. The five databases are in {{CASE}}/db, each in its own folder. Please set up
a BacFlux run for these reads, with the results in {{CASE}}/out, and tell me whether this machine
is ready to start it.
