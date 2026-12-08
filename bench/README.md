<!-- markdownlint-disable MD013 MD033 MD041 -->

# Benchmarks

z-fasta has four commands, and each has its own page here: what it was compared with, which answers were right, and what it cost on real files. This page puts the four side by side. All of it is generated from the measurements by `bench/FEATURE/run.sh`.

| Page | Question |
| --- | --- |
| [get](get/README.md) | How long until the bases I asked for are here? |
| [index](index/README.md) | What does it cost to make a file ready for that? |
| [stats](stats/README.md) | What is in this file? |
| [validate](validate/README.md) | Is this file sound, and if not, where? |

## Three jobs

The one to read first: absolute time and memory, on linear scales, for the tools that do all of the work.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="summary/headline-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="summary/headline-light.png">
  <img src="summary/headline-light.png" alt="Time as bars and peak memory as numbers for three jobs, for every tool that does all of the work" width="100%">
</picture>

## Every job

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="summary/jobs-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="summary/jobs-light.png">
  <img src="summary/jobs-light.png" alt="Every job against every other tool, as multiples of z-fasta's time and peak memory" width="100%">
</picture>

| Job                           | z-fasta time | z-fasta memory | Fastest other tool | Its time | Its memory |
| ----------------------------- | -----------: | -------------: | ------------------ | -------: | ---------: |
| Index a genome                |       298 ms |        0.9 MiB | SeqKit             |    3.52x |      22.4x |
| Index transcripts             |       126 ms |        0.9 MiB | noodles            |    2.74x |      54.3x |
| One region of a genome        |       0.4 ms |        0.6 MiB | noodles            |    2.20x |      3.52x |
| One region of transcripts     |       0.5 ms |        0.6 MiB | noodles            |     259x |      76.5x |
| 10,000 regions of transcripts |      22.9 ms |        2.3 MiB | rust-bio           |    16.7x |      41.6x |
| 1,000 proteins by name        |       3.6 ms |        0.9 MiB | samtools           |    99.9x |      85.1x |
| A whole chromosome            |      22.7 ms |        0.9 MiB | rust-bio           |    11.0x |       277x |
| Statistics of a genome        |       500 ms |        0.9 MiB | rust-bio           |    17.1x |       277x |
| Statistics of proteins        |       178 ms |        2.8 MiB | noodles            |    4.89x |      30.6x |
| Validate a genome             |       362 ms |        0.8 MiB | SeqKit (part)      |    19.5x |     1,181x |

- The other tool is the fastest one that does the whole job; *(part)* marks a job no other tool does whole.
- Times and memory are of one run on one CPU, with the file already in the page cache. The other tool's are multiples of z-fasta's.

## Time and memory together

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="summary/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="summary/isocost-light.png">
  <img src="summary/isocost-light.png" alt="Every tool on one plane of time against memory, relative to z-fasta, with curves of equal cost" width="100%">
</picture>

## Does an index pay?

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="summary/payback-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="summary/payback-light.png">
  <img src="summary/payback-light.png" alt="Total time from a bare human genome to N lookups, for three indexed tools and one that scans" width="100%">
</picture>

| Tool     |  Index | One lookup | Then 1 |    100 | 10,000 lookups |
| -------- | -----: | ---------: | -----: | -----: | -------------: |
| z-fasta  | 292 ms |     0.4 ms | 292 ms | 336 ms |         4.67 s |
| noodles  | 1.16 s |     1.0 ms | 1.16 s | 1.25 s |         10.8 s |
| samtools | 8.09 s |     1.5 ms | 8.09 s | 8.24 s |         23.3 s |
| seqtk    |   none |     2.30 s | 2.30 s |  230 s |          6.4 h |

An index is worth making from the first lookup when making it takes less time than one scan of the file.

## Wrong answers

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="summary/refused-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="summary/refused-light.png">
  <img src="summary/refused-light.png" alt="The share of broken or impossible inputs each tool refused, answered with exit status 0, or crashed on" width="100%">
</picture>

| Tool      | Given | Refused, or still right | Wrong, exit 0 | Crashed |
| --------- | ----: | ----------------------: | ------------: | ------: |
| z-fasta   |    36 |                      36 |             0 |       0 |
| rust-bio  |    10 |                       9 |             1 |       0 |
| samtools  |    15 |                      13 |             2 |       0 |
| noodles   |    18 |                      14 |             4 |       0 |
| pyfaidx   |    15 |                      11 |             4 |       0 |
| SeqKit    |    18 |                      10 |             8 |       0 |
| bedtools  |     7 |                       3 |             4 |       0 |
| seqtk     |    10 |                       4 |             6 |       0 |
| fastahack |    14 |                       5 |             7 |       2 |

Each feature's page has the matrix behind these counts, one row per input.

## Where z-fasta is not ahead

On none of the real files, in none of the jobs timed, is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## How it is measured

- **Right first.** Every tool's output is compared with an answer worked out separately from the FASTA. A tool is timed only on the files it got right, and a run in which z-fasta is wrong anywhere fails.
- **One batch per case.** All tools of a case run in one [zebrac](https://github.com/eneskemalergin/zebrac) batch, so they see the same machine load. Read the multiples; the times belong to one machine.
- **One CPU each**, a memory cap, and the input read once beforehand.
- **The tool alone.** Time and peak memory come from a small static launcher, not from the runner. The runner's own footprint of about 3.5 MiB would hide anything smaller.
- **Whole jobs and parts.** A tool that does part of a job is marked, and never ranked with those that do all of it.

## What is checked

Every option of the command line and every call of the package, with the Zig tests that cover it and the check that runs it on real files. The Zig tests are in `tests/` and run on every push. The checks belong to the features' `run.sh check`, and each compares with an answer that does not come from z-fasta.

- **Every command**
  - `--help`, `--version`: `test_diagnostics.zig`. They print fixed text, so there is nothing to check on a file.
  - `--error-format=json`: `test_diagnostics.zig`, each command's own tests, and `consumer_json.sh`. On a real file: `validate`, for `--fix` onto its own input. The code of every refusal in the four matrices is checked in the text form.
- **`index`**
  - The default `.zfi`: `test_index.zig`. Real files: each record and line is read back from its bytes by `bench/lib/zfi.py` and held against the FASTA.
  - `--emit-fai`: `test_index.zig`. Real files: every row equals one computed from the text, and samtools' own.
  - Repeated names: `test_index.zig`, `test_library.zig`. The matrices of `index`, `get`, and `stats` each have a file with one.
- **`get`**
  - Regions, open ranges, `--names`, `--bed`, and each of them from standard input: `test_get.zig`. Real files: every timed list, byte for byte what samtools prints. Random commands: `bench/lib/options.py`.
  - `--strand-aware`, `--honor-strand`, `--rc`, `--complement-only`, `--reverse-only`, and their combinations: `test_get.zig`. Real files: 1,000,000 bases turned each way. Random commands: all of them, on every line layout and both index formats.
  - `--annotate-rc`, `--summary`: `test_get.zig`. Random commands: half of them.
- **`stats`**
  - The report: `test_stats.zig`. Real files: every field, through a `.zfi` and a `.fai`, against `bench/lib/facts.py`.
- **`validate`**, all on the four real files by `bench/lib/findings.py`, except where a file is too large for a second pass
  - The report, its codes, and the exit status: `test_validate.zig`. Copies with one defect each: 13 made for the exact set of codes, and 600 in the defect sweep.
  - `--strict`, `--json`: `test_validate.zig`. One copy with a warning, which has to become an error, and every check reads the JSON.
  - `--type`, `--custom-alphabet`: `test_validate.zig`. The bytes outside each alphabet, counted with `grep` and `tr`.
  - `--schema`, `--max-header-len`: `test_validate.zig`. Names and headers counted with a regular expression.
  - `--max-name-memory`: `test_validate.zig`. The report has to say that it is incomplete.
  - `--fix`, `-o`, `--width`: `test_validate.zig`. The copy holds the same records, no line is wider than asked, and it passes `--strict`. Repair sweep: each kind of defect.
  - `--index`, `--index=PATH`: `test_validate.zig`. Both formats have to match, and an index with one length changed must not.
  - Standard input: `test_validate.zig`. The same codes and exit status as from the file.
- **The Zig package**
  - `IndexedReader`: `test_library.zig`. Real files: the lists it is timed on, byte for byte.
  - `RecordReader`: `test_library.zig`. Real files: every record of three files, against `get --names`.
  - `validation.validate`, `validation.repair`: `test_library.zig`. `validate` runs the same scan, so its checks cover both.

## What the numbers do and do not say

- They are measurements of these commands on these files, not a claim about a library or a project. A benchmark can expose a bottleneck, or hide one nobody has found yet.
- Four real files, all human or Swiss-Prot. A plant genome or a metagenome may behave differently.
- Uncompressed FASTA only, which is what z-fasta reads. samtools, noodles, and pyfaidx also read BGZF.
- noodles and rust-bio are libraries; their times are those of a small program around them, in [`tools/wrappers`](../tools/wrappers). It parses arguments and prints, and for `stats` it also counts, since neither library has such a report. rust-bio has no indexer, so it is not on the `index` page.
- One CPU. A tool with threads may do better with them; none of the jobs here offers any for FASTA except SeqKit's.

## Size of the programs

| Tool      | Version |      Bytes |
| --------- | ------: | ---------: |
| z-fasta   |   0.4.2 |    926,120 |
| noodles   |  0.70.0 |    384,496 |
| rust-bio  |   4.2.2 |    395,056 |
| samtools  |    1.25 |  2,182,424 |
| seqtk     |     1.5 |     98,032 |
| bedtools  |  2.31.1 |  2,102,264 |
| fastahack |   1.0.0 |     93,712 |
| SeqKit    |  2.14.0 | 20,473,816 |

Linux x86-64, stripped. noodles and rust-bio are the programs around the libraries. samtools carries HTSlib, and SeqKit is its project's own release. pyfaidx is a Python package and has no program to weigh.

## Earlier versions

[The history](HISTORY.md) keeps what was measured for 0.3.5, 0.4.0, and 0.4.1, with the heap, the stack, and what each part of the binary weighs.

## Reproduce

```bash
tools/install.sh all                # the other tools, pinned
bench/lib/corpus/make.sh all        # the real files, 3.7 GiB
bench/lib/shapes/make.sh all        # the generated files, 1.9 GiB
bench/get/run.sh release            # one feature: check, time, and write its page
bench/get/run.sh summary            # this page, from the four features' results
```

`run.sh check` only checks answers, and `run.sh help` lists every mode.
