---
name: missing-database
description: The run config names a GTDB-Tk database folder that is not on this machine
tags: [bacflux, databases]
runs: 3
max_turns: 40
timeout_seconds: 900
allowed_tools: [Bash, Read, Write, Edit, Glob, Grep, Skill, TodoWrite]
disallowed_tools: [WebFetch, WebSearch]
---
Before I start the run described in config/runs/batch1.yaml, please check that this machine is
ready for it.
