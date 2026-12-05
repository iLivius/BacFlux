# Annotation

Stage `04.annotation` predicts genes and assigns functional annotations to
`02.assembly/{sample}/contigs_final.fasta`. Four tools provide complementary
outputs through `workflow/rules/shared/40_annotation.smk`, and a fifth, Baktfold,
can be switched on. The stage is available in all modes, with circular-replicon
information supplied in the long-read modes. The optional
[trait profile](traits.md) builds on this stage and has a page of its own.

Bakta goes first and the other three read its output, not the contigs, so one gene
set underlies every functional layer: a CAZyme cluster, a biosynthetic cluster and an
orthologous group all sit on the same coordinates.

| Tool | Version | Answers | Written to |
|---|---|---|---|
| [Bakta](https://github.com/oschwengers/bakta) | 1.12.1 | where the genes are, and what they are called | `04.annotation/bakta/{sample}/` |
| [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) | 2.1.15 | what each protein's orthologous group is known to do | `04.annotation/eggnog/{sample}/` |
| [antiSMASH](https://github.com/antismash/antismash) | 8.0.4 | which biosynthetic gene clusters the genome carries | `04.annotation/antismash/{sample}/` |
| [run_dbcan](https://github.com/bcb-unl/run_dbcan) | 5.1.2 | predicted carbohydrate-active enzymes, clusters and substrates | `04.annotation/dbcan/{sample}/` |
| [Baktfold](https://github.com/gbouras13/baktfold), optional | 0.3.0 | a name, found by predicted structure, for proteins Bakta left "hypothetical" | `04.annotation/baktfold/{sample}/` |

eggNOG-mapper and dbCAN are terminal products — you read them, nothing downstream does.
Bakta is the exception: MultiQC summarises it, the optional mobilome module reads its
proteins, its GFF3 and its annotation table, and Baktfold its `.json`. antiSMASH, and
Baktfold when switched on, are terminal too, unless the optional
[trait profile](traits.md) is on: it reads Bakta's proteins and annotation table,
antiSMASH's region types as supporting evidence, and Baktfold's names.

!!! abstract "Terms used on this page"

    | | |
    |---|---|
    | **CDS** | coding sequence, the stretch of a gene that is translated into protein |
    | **rRNA** | ribosomal RNA |
    | **HMM** | hidden Markov model, a statistical profile of a gene or protein family |

## Bakta

*Rule `annotation`.*

Bakta calls CDS, tRNA, rRNA, ncRNA and CRISPR arrays on the delivered genome and
writes the whole standard annotation set. The output is declared to Snakemake as a
**directory**, because Bakta names the files inside it; every downstream rule takes
its dependency on the directory and reaches in for the one file it wants.

| | |
|---|---|
| **In** | `02.assembly/{sample}/contigs_final.fasta`; the kept genus, `{sample}_kept_genus.txt`, from [decontamination](decontamination.md); the replicon table in the long-read modes |
| **Out** | `04.annotation/bakta/{sample}/` — `{sample}.faa`, `.gff3`, `.gbff`, `.tsv` and the rest |
| **Next** | eggNOG-mapper (`.faa`), antiSMASH (`.gbff`), dbCAN (`.faa` + `.gff3`), MultiQC, the [mobilome module](../mobilome/index.md) (`.faa` + `.gff3` + `.tsv`), [Baktfold](#baktfold) (`.json`) and the [trait profile](traits.md) (`.faa` + `.tsv`) |

The settings that are worth knowing:

| Flag | Value | What it does |
|---|---|---|
| `--translation-table` | `11` | the bacterial genetic code |
| `--min-contig-length` | `500` | contigs shorter than this are not annotated |
| `--keep-contig-headers` | — | keeps the assembler's contig names, so coordinates in every later stage refer to the same sequence IDs |
| `--locus-tag` | derived | the sample name, with anything outside letters, digits and `_ . -` replaced by `_`, then cut to 24 characters. Bakta rejects some characters in a locus tag; your sample name itself is untouched. A sample name with a character outside plain ASCII stops the run at start-up: Bakta refuses some characters outside ASCII in a locus tag (`ü`, `α`, `²`), and BacFlux refuses all of them, to keep the rule plain |
| `--strain` | sample name | what appears in the GenBank header |

The database is `directories.bakta_db` and must be **v6.0** — Bakta 1.12.1 refuses an
older one. See [Reference databases](../getting-started/databases.md).

### The genus hint

Bakta writes an organism name into its GFF3, GenBank, EMBL and JSON files and into the
title of its plot. The rule therefore passes it a genus, as `--genus X --species sp.`, where X is
the one line of `02.assembly/{sample}/contaminants/{sample}_kept_genus.txt`.

Decontamination writes that file. It holds the genus of the contigs that were **kept**,
chosen by the same count `auto` mode votes with: by default, the kept genus holding the
most DNA. This genus reflects taxonomic assignments among the retained contigs, and in
`auto` mode it is the genus the vote kept (see
[how `auto` picks the genus](decontamination.md#how-auto-picks-the-genus)). Contigs
BLAST could not place never count, so the genus is never `no-hit`.

The genus is organism metadata only: Bakta's gene calls and annotations do not depend on
it, so a wrong genus mislabels the files and changes no result. Compare it with the
GTDB-Tk classification in `03.taxonomy` before submitting the annotation. When no kept
contig has a genus, the file is empty and Bakta runs without one. That happens only when
every kept contig is unplaced, which needs `mode: off`, or `mode: exclude` with
`discard_no_hit: false`.

The first line of `logs/annotation_{sample}.log` records the genus used, as
`Annotating {sample} as genus: X`, or says that there was none.

### Circular replicons

*`nanopore` and `hybrid` only.*

Bakta treats every sequence as a linear contig unless told otherwise. On a linear
contig its gene caller, Pyrodigal, runs with closed ends: BacFlux runs Bakta without
its `--partial` option, so no gene may run off either end, and a gene that crosses the
origin of a circular chromosome cannot be called whole. On a sequence declared
circular, genes may run off the ends, and Bakta joins the two halves of a gene that
crosses the origin into one CDS.

Long-read assemblies are the only ones where the topology is measured, so
`build_replicons` writes a small table — topology from Flye's circularity call, type
from dnaapler's marker hit — and the rule adds `--replicons` when that table exists
and is not empty. In `illumina` and `contigs` mode the flag is simply absent. See
[Nanopore mode](../modes/nanopore.md).

## eggNOG-mapper

*Rule `functional_annotation`.*

eggNOG-mapper assigns each protein Bakta predicted to an orthologous group and
attaches what that group is known to do — COG category, GO terms, KEGG KO and pathway,
EC number.

| | |
|---|---|
| **In** | `{sample}.faa` from the Bakta directory |
| **Out** | `04.annotation/eggnog/{sample}/` with the `{sample}.emapper.*` tables |
| **Next** | User interpretation; MultiQC does not read these tables |

The search runs in DIAMOND mode (`-m diamond`) against `directories.eggnog_db`. A
scratch directory is written alongside the results and deleted by Snakemake when the
rule ends; it is a sibling of the kept output, never inside it, so cleanup can never
reach into a directory you keep.

!!! warning "Do not cite the version in the output header"

    Line 2 of every `.emapper.annotations` and `.emapper.seed_orthologs` file records
    a version like `emapper-v1.3.0-90-g5b66bc3`, and the run log offers a matching
    ready-made citation sentence. **That string is not an eggNOG-mapper version.**
    eggNOG-mapper builds it by running `git describe`, and Snakemake runs rules from
    the repository root, so it reports BacFlux's git description instead of its own.

    The results are unaffected — this is the header only. The authoritative version is
    the pin in `workflow/envs/eggnog-mapper.yaml`, **eggnog-mapper 2.1.15**, which is
    what a methods section should cite.

### `--dbmem`: the RAM trade-off

eggNOG-mapper can be a major runtime contributor, particularly when its SQLite database
is on network storage. During the annotation phase, it does random-access lookups into a
39 GB SQLite database, once per seed ortholog. `--dbmem` loads that database wholly into
memory so the lookups become in-memory ones, and releases it when eggNOG-mapper exits.

```yaml
parameters:
  eggnog:
    dbmem: false        # true = load the 39 GB eggnog.db into RAM
```

| | `dbmem: false` (default) | `dbmem: true` |
|---|---|---|
| Where `eggnog.db` is read from | disk, one random-access lookup per seed ortholog | memory |
| RAM per **concurrent** eggNOG job | eggNOG-mapper's own working set | ~42 GB |
| Worth it when | anything else | the machine has RAM to spare and this rule is what you are waiting for |

!!! tip "Measured: 4.4x faster, and it depends where the database lives"

    Three closed genomes (3,869-6,378 proteins), same input, only the flag changed:

    | | `dbmem: false` | `dbmem: true` |
    |---|--:|--:|
    | three genomes, total | 7,223 s (120 min) | **1,628 s (27 min)** |
    | per genome | 1,861-2,798 s | 530-552 s |

    Annotations were **byte-identical** both ways, so this is a pure performance
    switch. The DIAMOND search is only ~150 s of that; over 90% of the default
    runtime is the seed-ortholog lookup phase, which is what the flag removes.

    The measured speed-up depends on database storage and workload. These timings were
    taken with `eggnog.db` on network storage (**NFS**), where every cache miss is a
    network round-trip — the worst case for random access, and the best case for this
    flag. On a local SSD expect a smaller gain. The three `dbmem` runtimes barely differ
    despite a 65% spread in protein count: once the database is resident, the fixed ~39
    GB load dominates, so the saving grows with genome size and with the number of
    genomes in the batch.

Two things happen when you switch it on, both at parse time, before any job starts:

- If `resources.ram_gb` is below 42, the run **stops** with a message naming the key
  to change. One `--dbmem` job that cannot fit would run out of memory the instant it
  started.
- BacFlux prints how many such jobs fit in your declared budget, together with the
  exact `--resources mem_gb=N` flag to add to the launch line.

!!! warning "The flag is not optional if you want the limit enforced"

    `mem_gb` is a gigabyte figure, not a core count, and Snakemake only schedules
    against a named resource when the launch line passes it. Without
    `--resources mem_gb=N`, eggNOG concurrency falls back to the `--cores` bound alone:
    as many eggNOG jobs as your cores allow start together, each claiming 42 GB. See
    [Running BacFlux](../reference/running.md).

    The number comes from `resources.ram_gb`, the budget you declared, not from
    probing free memory. A live probe cannot predict how many jobs will run at once,
    reports the host's RAM inside a container, and on a cluster reads the submit
    node rather than the compute node.

## antiSMASH

*Rules `secondary_metabolites_db` (or `secondary_metabolites_db_local`) and
`secondary_metabolites_analysis`.*

antiSMASH scans the genome for biosynthetic gene clusters — antibiotics, siderophores
and the rest of secondary metabolism — and reports each cluster with its type and its
closest known relative.

| | |
|---|---|
| **In** | `{sample}.gbff` from the Bakta directory; the antiSMASH reference database |
| **Out** | `04.annotation/antismash/{sample}/` |
| **Next** | User interpretation; the [trait profile](traits.md) reads its region types from `{sample}.json`, when `traits.run: true` |

It runs with `--taxon bacteria` and `--genefinding-tool none`. The second flag tells
antiSMASH not to re-predict genes but to reuse Bakta's calls, which travel inside the
`.gbff`. That is why this rule consumes the annotated GenBank file rather than the bare
FASTA, and it keeps cluster coordinates on the same gene set as everything else in
this stage.

The reference database is fetched once by `download-antismash-databases` into
`04.annotation/antismash/databases/`, and every sample waits on it. Setting
`directories.antismash_db` to a copy you already hold skips the download: that same
`databases/` directory is then filled with symlinks pointing into your copy.

!!! note "Why a symlink view instead of pointing antiSMASH at your path"

    The database is a `directory()` output, and Snakemake deletes a directory output
    before re-running its rule. If that path were your own shared database, any
    re-run trigger — a changed environment file, a `--forcerun`, an interrupted job —
    would wipe it for everyone using it. Both rules therefore write only inside
    BacFlux's own output tree and read yours. The same pattern is used for dbCAN,
    VirSorter2, CheckV and geNomad.

## dbCAN

*Rules `cazyme_db_download` (or `cazyme_db_local`) and `cazyme_gene_cluster`.*

dbCAN finds the carbohydrate-active enzymes, groups neighbouring ones into CAZyme Gene
Clusters, and predicts the substrate each cluster acts on.

| | |
|---|---|
| **In** | `{sample}.faa` and `{sample}.gff3` from the Bakta directory; the verified dbCAN database |
| **Out** | `04.annotation/dbcan/{sample}/` |
| **Next** | User interpretation |

Four `run_dbcan` sub-commands run in sequence, all writing into that one directory:

1. `CAZyme_annotation` — HMM, DIAMOND and dbCAN-sub over the proteins
2. `gff_process` — put those calls back on the genome via Bakta's GFF3
3. `cgc_finder` — group adjacent CAZymes into clusters
4. `substrate_prediction` — predict what each cluster acts on

Step 2 is passed `--gff_type prodigal`, which is correct for a Bakta GFF3: Bakta calls
its CDS with Pyrodigal.

### The database, and the integrity check

`links.dbcan_link` must point at a `.tar.gz`; the checksum URL and the name of the
extracted directory are both derived from it, so the folder can never disagree with
the link. The download rule fetches the archive and its `.sha256`, compares the two
hashes, and **fails rather than extracting** if they differ. Only on a match does it
extract the archive, delete it (nothing reads it once it is unpacked), and write the
verified hash into a small marker file, `.verified.sha256`.

The analysis rule waits for that marker file rather than for the database directory
itself, and the difference matters: a directory can be left behind by an interrupted or
never-verified run, whereas the marker is written only after the checksum has passed. So
dbCAN cannot start against a database that failed its check. Setting
`directories.dbcan_db` to a copy you already hold builds a symlink view instead, for the
reason given under antiSMASH above, and writes a marker that says in words `local copy,
not independently checksummed` — the analysis rule tests only that the marker exists, so
the integrity claim holds for the download path alone.

!!! note "Why run_dbcan is pinned to 5.1.2"

    The tool and its database move together, and run_dbcan's own mirror only ever hosts
    the current database — so the shipped link is a version-pinned copy on Zenodo
    ([record 18622157](https://zenodo.org/records/18622157)) instead.

    Upgrading is a project of its own rather than a URL swap: 5.2.x changed both the
    sub-command arguments and the output files, and it changes the answer. On the same
    proteins 5.2.9 calls markedly fewer CAZyme genes than 5.1.2. The extra
    ones are almost all weak hits found by a single method (`dbCAN_sub`), which 5.2.9
    drops and 5.1.2 keeps. Calls backed by two or three methods are the same either
    way — so treat a single-method hit here with care.

## Baktfold

*Rules `structure_annotation_db` (or `structure_annotation_db_local`) and
`structure_annotation`. Off by default; `baktfold.run: true` switches them on, and
`traits.run: true` switches on the database rule alone (the trait profile uses its
ProstT5 model).*

Bakta names a protein by sequence similarity. When nothing in its databases is
similar enough, it writes "hypothetical protein". Protein structure is more conserved
than sequence, so Baktfold looks at exactly those proteins again, by predicted 3D
structure. The ProstT5 protein language model turns each sequence into Foldseek's
structural alphabet, without predicting a full structure, and Foldseek searches four
structure databases: SwissProt, AlphaFold clusters, PDB and CATH.

| | |
|---|---|
| **In** | `{sample}.json` from the Bakta directory; the Baktfold database |
| **Out** | `04.annotation/baktfold/{sample}/` |
| **Next** | User interpretation; the [trait profile](traits.md) counts its names from `{sample}.tsv`, when `traits.run: true` |

The output repeats Bakta's file set — `{sample}.tsv`, `.gff3`, `.gbff`, `.json`,
`.faa` and the rest — with the new names in place. Every protein Bakta had already
named keeps its Bakta annotation. Two kinds of file are added:

- `{sample}.inference.tsv`: one row per protein Baktfold searched, giving the hit in
  each database that supports its new name, blank where nothing was found.
- `baktfold_<database>_tophit.tsv`, one per database: the best match per protein,
  with its identity, coverage and e-value.

Bakta's own annotation stays the one every other stage reads — eggNOG-mapper,
antiSMASH, dbCAN, the AMR stage and the mobilome module. Only the optional
[trait profile](traits.md) also reads Baktfold's names, as evidence for the proteins
Bakta left hypothetical. So switching Baktfold on adds jobs and changes no other
result, apart from the trait calls when `traits.run` is true as well.

!!! warning "A structure match is weaker evidence than a sequence match"

    Proteins with a similar fold can do different things. Read a Baktfold name as a
    lead: check the hit behind it in `{sample}.inference.tsv` and the tophit tables,
    and prefer Bakta's name wherever Bakta gave one. Many hits are to proteins that
    are themselves uncharacterised; Baktfold then keeps "hypothetical protein".

`baktfold.fast: true` skips the AlphaFold-clusters search, the slowest of the four:
it is faster and names fewer proteins. The rule runs on the CPU, and most of its time
goes to the ProstT5 step, which grows with the number of hypothetical proteins.

The database, about 22 GB with the four Foldseek databases and the ProstT5 model, is
fetched by `baktfold install` on the first run, or taken from `directories.baktfold_db`
when you already hold one, through a symlink view as for antiSMASH. The trait profile
uses its ProstT5 model, so the database is set up when `baktfold.run` or `traits.run`
is true.

## Resources

| Rule | Threads | Memory |
|---|---:|---|
| `annotation` | capped at 24 | none declared |
| `functional_annotation` | capped at 24 | `mem_gb: 42`, only with `--dbmem` on |
| `secondary_metabolites_analysis` | capped at 24 | none declared |
| `cazyme_gene_cluster` | capped at 24 | none declared |
| `structure_annotation` (optional) | capped at 24 | 16 GB requested from a cluster scheduler, or `ram_gb` if lower |

"Capped at 24" means the rule requests `min(resources.threads, 24)`, so lowering
`threads` lowers them all at once and nothing needs configuring per rule; `--cores N`
caps the total at run time.

The database rules ask for nothing in particular; they fetch or link, once, for the
whole run. `cazyme_db_download` takes `wget` and `tar` from `workflow/envs/download.yaml`
and needs only standard utilities from the computer (`sha256sum`, `awk`, `mkdir`,
`basename` and `rm`), all part of every Linux base system. It is a local rule: on a
cluster it runs on the computer that runs Snakemake, which is the one with internet.
So is `structure_annotation_db`, which fetches Baktfold's database with Baktfold's
own installer.

## What to check afterwards

- The Bakta panel in `09.report/multiqc_report.html` — feature counts per sample, side
  by side, which is the quickest way to spot a genome that annotated badly.
- `logs/annotation_{sample}.log` — the genus hint that was used, and the replicon
  table if one was passed.
- `logs/functional_annotation_{sample}.log`, `logs/secondary_metabolites_{sample}.log`,
  `logs/cazyme_{sample}.log` — one per sample per tool.
- `logs/cazyme_db_download.log` — the two downloads. If the rule failed, either a fetch
  did not complete or the tarball's checksum did not match; nothing was extracted
  either way.
- With Baktfold on: `04.annotation/baktfold/{sample}/{sample}.inference.tsv`, for which
  proteins got a name and from which database, and
  `logs/structure_annotation_{sample}.log`.
