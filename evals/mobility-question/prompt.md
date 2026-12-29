---
name: mobility-question
description: Can the resistance genes of a finished run move to another strain?
tags: [bacflux, mobilome, amr]
runs: 3
max_turns: 40
timeout_seconds: 900
allowed_tools: [Bash, Read, Write, Edit, Glob, Grep, Skill, TodoWrite]
disallowed_tools: [WebFetch, WebSearch]
---
A BacFlux run of one isolate has finished and its results are in {{CASE}}/out_s01. Can the
resistance genes it found move to another strain? Which of them should worry me?
