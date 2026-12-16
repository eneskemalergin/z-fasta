<!-- markdownlint-disable MD013 MD033 MD041 -->

# Benchmarks

z-fasta has four commands, and each has its own page here: what it was compared with, which answers were right, and what it cost on real files. This page puts the four side by side. All of it is generated from the measurements, by the `run.sh` of each command.

| Page                           | Question                                         |
| ------------------------------ | ------------------------------------------------ |
| [get](get/README.md)           | How long until the bases I asked for are here?   |
| [index](index/README.md)       | What does it cost to make a file ready for that? |
| [stats](stats/README.md)       | What is in this file?                            |
| [validate](validate/README.md) | Is this file sound, and if not, where?           |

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
| Index a genome (.fai)         |       302 ms |        0.8 MiB | SeqKit             |    3.45x |      23.0x |
| Index transcripts (.fai)      |       127 ms |        0.8 MiB | noodles            |    2.60x |      56.7x |
| One region of a genome        |       0.5 ms |        0.6 MiB | noodles            |    2.43x |      3.76x |
| One region of transcripts     |       0.4 ms |        0.6 MiB | noodles            |     188x |      81.2x |
| 10,000 regions of transcripts |      24.8 ms |        2.3 MiB | rust-bio           |    14.3x |      41.1x |
| 1,000 proteins by name        |       3.6 ms |        0.8 MiB | samtools           |     114x |      88.7x |
| A whole chromosome            |      25.8 ms |        0.8 MiB | samtools           |    10.3x |       290x |
| Statistics of a genome        |       451 ms |        0.8 MiB | rust-bio           |    13.2x |       289x |
| Statistics of proteins        |       174 ms |        3.1 MiB | rust-bio           |    4.88x |      14.7x |
| Validate a genome             |       362 ms |        0.8 MiB | SeqKit (part)      |    19.2x |     1,158x |

- The other tool is the fastest one that does the whole job; _(part)_ marks a job no other tool does whole.
- Times and memory are medians of 3 to 5 runs on one CPU, with the file already in the page cache. The other tool's are multiples of z-fasta's.
- z-fasta writes a `.fai` in the index jobs, since that is what the others write, and reads its own `.zfi` in the rest.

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
| z-fasta  | 296 ms |     0.5 ms | 296 ms | 349 ms |         5.62 s |
| noodles  | 1.14 s |     1.3 ms | 1.14 s | 1.27 s |         14.1 s |
| samtools | 8.08 s |     1.6 ms | 8.08 s | 8.24 s |         24.4 s |
| seqtk    |   none |     1.75 s | 1.75 s |  175 s |          4.8 h |

An index is worth making from the first lookup when making it takes less time than one scan of the file.

## Wrong answers

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="summary/refused-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="summary/refused-light.png">
  <img src="summary/refused-light.png" alt="The share of broken or impossible inputs each tool refused, answered with exit status 0, or crashed on" width="100%">
</picture>

| Tool      | Inputs to refuse | Refused, or still right | Wrong, exit 0 | Crashed |
| --------- | ---------------: | ----------------------: | ------------: | ------: |
| z-fasta   |               18 |                      18 |             0 |       0 |
| rust-bio  |               10 |                       9 |             1 |       0 |
| samtools  |               15 |                      13 |             2 |       0 |
| noodles   |               18 |                      14 |             4 |       0 |
| pyfaidx   |               15 |                      11 |             4 |       0 |
| SeqKit    |               18 |                      10 |             8 |       0 |
| bedtools  |                7 |                       3 |             4 |       0 |
| seqtk     |               10 |                       4 |             6 |       0 |
| fastahack |               14 |                       5 |             7 |       2 |

Each feature's page has the matrix behind these counts, one row per input.

## Where z-fasta is not ahead

On none of the real files, in none of the jobs timed, is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

On the generated files:

- `stats: full, 1,000,000 records`: *seqtk peaks at 2.9 MiB against 4.8 MiB*
- `validate: fix, 100,000 records, uneven lines`: *SeqKit takes 0.97x z-fasta's time, 165 ms against 171 ms*

## How it is measured

- **Right first.** Every tool's output is compared with an answer worked out separately from the FASTA. A tool is timed only on the files it got right, and a run in which z-fasta is wrong anywhere fails.
- **Exact text from z-fasta.** The other tools may write other headers or line widths, as long as the bases are right. z-fasta has to print what samtools prints, byte for byte.
- **One batch per case.** All tools of a case run in one [zebrac](https://github.com/eneskemalergin/zebrac) batch, in changing order, so they see the same machine load. Read the multiples; the times belong to one machine.
- **One CPU each** and 4G of memory, after one read of the input, so files come from the page cache. Standard output is discarded unless the job is to write a file, so a long sequence costs its making, not its delivery.
- **The tool alone.** zebrac starts each tool through zexec, a small static program that notes the time and peak memory of the tool. Measured from the runner, no process could look smaller than the runner, about 3.5 MiB, or faster than its start. The hardware counters are zebrac's. The kernel's peak can lag by up to 0.5 MiB.
- **Medians.** A number is the median of a case's runs. A multiple over several files is their geometric mean. A bar in the figures of time against memory is the 95% confidence interval of a median over cases: it says how much a tool varies from job to job, not from run to run.
- **As documented.** Each tool is called the way its own documentation shows for the job, with the options the job needs and its defaults for the rest. The one exception is SeqKit's `stats` and `seq`, which are told to use one thread, since every tool has one CPU. What makes a tool slow or large is left as it is, and nothing here works around it.
- **Whole jobs and parts.** A tool that does part of a job is marked. It is named as the fastest only where no other tool does the whole job.
- **Builds.** z-fasta is the released kind, for any CPU with AVX2. samtools, seqtk, fastahack, and the programs around noodles and rust-bio are compiled for this machine; SeqKit is its project's own release.

## What is checked

Every option of the command line and every call of the package, with the Zig tests that cover it and the check that runs it on real files. The Zig tests are in `tests/` and run on every push. The checks belong to the features' `run.sh check`, and each compares with an answer that does not come from z-fasta.

- **Every command**
  - `--help`, `--version`: `test_diagnostics.zig`. They print fixed text, so there is nothing to check on a file.
  - `--error-format=json`: `test_diagnostics.zig`, each command's own tests, and `consumer_json.sh`. On a real file: `validate`, for `--fix` onto its own input. The code of every refusal in the four matrices is checked in the text form.
- **Memory of `index`, `stats`, and `validate`:** the peak on 1,000,000 records may be at most 2 MiB above that on 1,000, in files of the same size, for both formats of `index` and all three routes of `stats`. `validate` may add 8.3 MiB, most of it for a hash of every name, and 8.6 with `--index`.
- **`index`**
  - The default `.zfi`: `test_index.zig`. Real files: each record and line is read back from its bytes by `bench/lib/zfi.py` and held against the FASTA.
  - `--emit-fai`: `test_index.zig`. Real files: every row equals one computed from the text, and samtools' own.
  - Repeated names: `test_index.zig`, `test_library.zig`. The matrices of `index`, `get`, and `stats` each have a file with one.
- **`get`**
  - Regions, open ranges, `--names`, `--bed`, and each of them from standard input: `test_get.zig`. Real files: every timed list, byte for byte what samtools prints. Random commands: `bench/lib/options.py`.
  - `--strand-aware`, `--honor-strand`, `--rc`, `--complement-only`, `--reverse-only`, and their combinations: `test_get.zig`. Real files: 1,000,000 bases turned each way. Random commands: all of them, on every line layout and both index formats.
  - `--annotate-rc`, `--summary`: `test_get.zig`. Random commands: half of them.
- **`stats`**
  - The report: `test_stats.zig`. Real files: every field, without an index, through a `.zfi`, and through a `.fai`, against `bench/lib/facts.py`.
  - `--genome-size`, `--assembly`: `test_stats.zig`. Real files: every value, from the file, its index, and a pipe, against `bench/lib/assembly.py`.
  - `--table`, `--json`, several files: `test_stats.zig`. Real files: the table and the JSON hold the values of the text.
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
- noodles and rust-bio are libraries; their times are those of a small program around them, in [`tools/wrappers`](../tools/wrappers). It makes the calls the library's documentation shows, parses arguments, and prints. For `stats` it also counts, since neither library has such a report. A program that uses a library's lower-level calls may be faster or need less memory. rust-bio has no indexer, so it is not on the `index` page.
- pyfaidx is a Python package. Every call starts Python and loads it, which is most of the time of a short lookup; a script that keeps it open pays that once.
- One CPU. A tool with threads may do better with them; none of the jobs here offers any for FASTA except SeqKit's.

## Size of the programs

| Tool      | Version |      Bytes |
| --------- | ------: | ---------: |
| z-fasta   |   0.4.2 |    927,880 |
| noodles   |  0.70.0 |    383,320 |
| rust-bio  |   4.2.2 |    394,664 |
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
