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
  <img src="summary/headline-light.png" alt="Bars of time to the right and of peak memory to the left for three jobs, for every tool that does all of the work" width="100%">
</picture>

## Every job

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="summary/jobs-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="summary/jobs-light.png">
  <img src="summary/jobs-light.png" alt="For every job, how far the closest other tool and the costliest one are from z-fasta, in time and in peak memory" width="100%">
</picture>

| Job                           | z-fasta time | z-fasta memory | Fastest other tool | Its time | Its memory |
| ----------------------------- | -----------: | -------------: | ------------------ | -------: | ---------: |
| Index a genome (.fai)         |       261 ms |        1.0 MiB | SeqKit             |    3.79x |      18.2x |
| Index transcripts (.fai)      |      93.5 ms |        1.3 MiB | noodles            |    3.18x |      37.1x |
| One region of a genome        |       0.4 ms |        0.8 MiB | rust-bio           |    2.20x |      2.79x |
| One region of transcripts     |       0.5 ms |        0.8 MiB | noodles            |     160x |      61.3x |
| 10,000 regions of transcripts |      16.8 ms |        2.3 MiB | rust-bio           |    18.7x |      42.3x |
| 1,000 proteins by name        |       2.7 ms |        1.0 MiB | samtools           |     140x |      72.3x |
| A whole chromosome            |      18.0 ms |        1.0 MiB | rust-bio           |    11.7x |       236x |
| Statistics of a genome        |       304 ms |        1.1 MiB | rust-bio           |    18.7x |       225x |
| Statistics of proteins        |      78.9 ms |        1.1 MiB | noodles            |    8.51x |      43.0x |
| Validate a genome             |       276 ms |        0.8 MiB | SeqKit (part)      |    22.1x |     1,234x |

- The other tool is the fastest one that does the whole job; _(part)_ marks a job no other tool does whole.
- Times and memory are medians of 3 to 21 runs on one CPU, with the file already in the page cache. The other tool's are multiples of z-fasta's.
- z-fasta writes a `.fai` in the index jobs, since that is what the others write, and reads its own `.zfi` in the rest.

<details><summary>Every tool at every job</summary>

Time as a multiple of z-fasta's:

| Job                           | noodles | rust-bio |     samtools |         seqtk | bedtools |     fastahack |       SeqKit |      pyfaidx |
| ----------------------------- | ------: | -------: | -----------: | ------------: | -------: | ------------: | -----------: | -----------: |
| Index a genome (.fai)         |   4.27x |        - |        27.9x |             - |        - |  78.2x (part) |        3.79x |  101x (part) |
| Index transcripts (.fai)      |   3.18x |        - |        16.2x |             - |        - |  55.5x (part) |        15.6x | 61.5x (part) |
| One region of a genome        |   2.26x |    2.20x |        2.80x | 3,082x (part) |    5.37x |  4.14x (part) |        39.3x |         148x |
| One region of transcripts     |    160x |     656x |         607x |   424x (part) |   1,392x | 1,393x (part) |         939x |       2,637x |
| 10,000 regions of transcripts |    221x |    18.7x |        20.5x |  13.2x (part) |    39.9x |             - |        30.3x |         101x |
| 1,000 proteins by name        |    537x |     157x |         140x |  47.0x (part) |        - |             - |         285x |            - |
| A whole chromosome            |   14.1x |    11.7x |        12.5x |   102x (part) |        - |  25.9x (part) |        39.0x |         205x |
| Statistics of a genome        |   26.7x |    18.7x |            - |  41.0x (part) |        - |             - | 22.9x (part) |            - |
| Statistics of proteins        |   8.51x |    8.56x |            - |  18.0x (part) |        - |             - | 4.77x (part) |            - |
| Validate a genome             |       - |        - | 25.5x (part) |             - |        - |             - | 22.1x (part) |            - |

Peak memory as a multiple of z-fasta's:

| Job                           | noodles | rust-bio |     samtools |        seqtk | bedtools |    fastahack |        SeqKit |     pyfaidx |
| ----------------------------- | ------: | -------: | -----------: | -----------: | -------: | -----------: | ------------: | ----------: |
| Index a genome (.fai)         |   1.92x |        - |        3.17x |            - |        - | 4.14x (part) |         18.2x | 494x (part) |
| Index transcripts (.fai)      |   37.1x |        - |        47.8x |            - |        - |  214x (part) |         76.4x | 139x (part) |
| One region of a genome        |   2.56x |    2.79x |        4.52x |  314x (part) |    7.69x | 5.56x (part) |         23.8x |       24.7x |
| One region of transcripts     |   61.3x |     125x |        79.3x | 4.44x (part) |     247x |  179x (part) |          169x |        230x |
| 10,000 regions of transcripts |   20.7x |    42.3x |        26.8x | 2.61x (part) |    83.3x |            - |         60.9x |       77.7x |
| 1,000 proteins by name        |   49.7x |     103x |        72.3x | 2.84x (part) |        - |            - |          193x |           - |
| A whole chromosome            |    236x |     236x |         237x |  237x (part) |        - |  479x (part) |          727x |        494x |
| Statistics of a genome        |    225x |     225x |            - |  225x (part) |        - |            - |   608x (part) |           - |
| Statistics of proteins        |   43.0x |    42.5x |            - | 2.72x (part) |        - |            - |  18.0x (part) |           - |
| Validate a genome             |       - |        - | 4.11x (part) |            - |        - |            - | 1,234x (part) |           - |

</details>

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
| z-fasta  | 294 ms |     0.4 ms | 295 ms | 335 ms |         4.34 s |
| noodles  | 1.11 s |     0.9 ms | 1.11 s | 1.20 s |         10.3 s |
| samtools | 7.27 s |     1.1 ms | 7.27 s | 7.38 s |         18.6 s |
| seqtk    |   none |     1.25 s | 1.25 s |  125 s |          3.5 h |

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

- `get: lists, Swiss-Prot, list=all-shuffled`: *SeqKit takes 0.75x z-fasta's time, 504 ms against 668 ms*

## How it is measured

- **Right first.** Every tool's output is compared with an answer worked out separately from the FASTA. A tool is timed only on the files it got right, and a run in which z-fasta is wrong anywhere fails.
- **Exact text from z-fasta.** The other tools may write other headers or line widths, as long as the bases are right. z-fasta has to print what samtools prints, byte for byte.
- **One batch per case.** All tools of a case run in one [zebrac](https://github.com/eneskemalergin/zebrac) batch, in changing order, so they see the same machine load. Read the multiples; the times belong to one machine.
- **One CPU each,** where the tool goes before other programs, and 8G of memory. The input is read once before, so files come from the page cache. Standard output is discarded unless the job is to write a file, so a long sequence costs its making, not its delivery.
- **The tool alone.** zebrac starts each tool through zexec, a small static program that notes the time and peak memory of the tool. Measured from the runner, no process could look smaller than the runner, about 3.5 MiB, or faster than its start. The hardware counters are zebrac's. The kernel's peak can lag by up to 0.5 MiB.
- **Medians.** A number is the median of a case's runs. A multiple over several files is their geometric mean. On the planes of time against memory, the thin bars are the 95% confidence interval of a median over cases: they say how much a tool varies from job to job, not from run to run.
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
  - The report: `test_stats.zig`. Real files: every field, without an index and through a `.zfi`, against `bench/lib/facts.py`.
  - `--genome-size`, `--assembly`: `test_stats.zig`. Real files: every value, from the file, its index, and a pipe, against `bench/lib/assembly.py`.
  - `--table`, `--json`, several files: `test_stats.zig`. Real files: the table and the JSON hold the values of the text.
- **`validate`**, all on the four real files by `bench/lib/findings.py`, except where a file is too large for a second pass
  - The report, its codes, and the exit status: `test_validate.zig`. Copies with one defect each: 14 made for the exact set of codes, and 600 in the defect sweep.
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
| z-fasta   |   0.5.0 |  1,013,496 |
| noodles   |  0.70.0 |    383,320 |
| rust-bio  |   4.2.2 |    394,664 |
| samtools  |    1.25 |  2,182,424 |
| seqtk     |     1.5 |     98,032 |
| bedtools  |  2.31.1 |  2,102,264 |
| fastahack |   1.0.0 |     93,712 |
| SeqKit    |  2.14.0 | 20,473,816 |

Linux x86-64, stripped. noodles and rust-bio are the programs around the libraries. samtools carries HTSlib, and SeqKit is its project's own release. pyfaidx is a Python package and has no program to weigh.

## Earlier versions

[The history](HISTORY.md) keeps what was measured for 0.3.5, 0.4.0, 0.4.1, and 0.4.3, with the heap, the stack, and what each part of the binary weighs.

## Reproduce

```bash
tools/install.sh all                # the other tools, pinned
bench/lib/corpus/make.sh all        # the real files, 3.7 GiB
bench/lib/shapes/make.sh all        # the generated files, 1.9 GiB
bench/get/run.sh release            # one feature: check, time, and write its page
bench/get/run.sh summary            # this page, from the four features' results
```

`run.sh check` only checks answers, and `run.sh help` lists every mode.
