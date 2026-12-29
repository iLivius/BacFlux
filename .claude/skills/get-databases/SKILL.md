---
name: get-databases
description: "Helps get the databases BacFlux needs: lists what is missing or incomplete with size, source and config key, proposes where to put each one and how to fetch it, and fetches only after the user agrees to each download. Use it when check-setup reports a missing database or the user asks how to install databases."
---

# get-databases

## When to use

- `check-setup` reports a missing or incomplete database.
- The user asks which databases are needed, how big they are or how to install them.

## Steps

1. Run `python tools/preflight.py --config <config file> --databases-only`. Use the config the user has named.
2. List each database that is missing or incomplete: its name, size, source and the config key that points to it.
3. Ask where it should go. Propose one downloads folder per machine, outside every output folder and every checkout, and reuse it for all databases. If a database already exists elsewhere on this machine, propose the config key that reuses it instead of a second copy.
4. Check the free space on that disk against the size. If the space is short, say so and stop.
5. For each download, say what it is, where it goes, how big it is and the exact command or step. Wait for the user's yes to that download.
6. After the yes, run the command. Run only the downloads the user agreed to.
7. Run the `databases-only` check again and report the result.

BacFlux's databases. `references/databases.md` has each one with its size, version, source and key.

- Five are the user's to provide: Bakta, NCBI `core_nt` with its taxonomy files, eggNOG, GTDB and Platon, about 530 GB together. They come first, because every BacFlux command, a dry run too, stops while one of them is missing.
- All others BacFlux fetches by itself into the output folder, about 30 GB with the default settings. Leave them to the run. Two cases need more: the run will have no internet, then offer to fetch them beforehand with `download_all`; or the user already has a copy, then name it in its `directories.*_db` key.
- A download of this size outlasts the session. After the yes, start it in a `screen` session of its own, with its output in a log file next to the download, and check that log later.
- An existing database folder that is incomplete: show the user the command that completes it, and let them run it. Unpack a new download only into a new, empty folder.
- Add a new database folder to `protected_roots` (`check-setup`, step 5) only when it is complete: afterwards the guard blocks the clean-up commands of the download recipe there.

## Confirm with the user

- Every download: what, where, how big. One yes per download.
- The folder the databases go into.

## Never

- Never download without a yes to that download.
- Never write into, change or delete an existing database folder.
- Never copy a licensed tool or its key. Tell the user where to get it.
- Never print a token or key value.
- Never run a clean-up script. It deletes the databases that other runs link to.

## References

- `.claude/skills/get-databases/references/databases.md`: sources, sizes and reuse keys.
- `docs/getting-started/databases.md`: the manual's page, with the download commands.
