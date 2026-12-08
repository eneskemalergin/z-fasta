<!-- markdownlint-disable MD013 MD033 MD041 -->

# Statistics

> <sub>`z-fasta stats` against 4 other tools that summarize a FASTA. This page is written by `bench/stats/run.sh report` from its last measurements.</sub>

- `z-fasta`: *0.4.2, at d699cd6*
- `build`: *Zig 0.16.0, ReleaseFast, x86-64-v3, 926,120 bytes*
- `machine`: *Ryzen 9 3950X, Linux; one CPU per run, files in the page cache*
- `runner`: *zebrac 0.6.3 with zexec*
- `files`: *real, whole:*
  - `Human genome`: *GRCh38 primary assembly, Ensembl 113, 194 records, 2.9 GiB*
  - `Human transcripts`: *GENCODE 46, 254,070 records, 459 MiB*
  - `Human proteome`: *UniProt UP000005640, 20,652 records, 13 MiB*
  - `Swiss-Prot`: *UniProt 2026_03, 575,748 records, 275 MiB*
- `sweeps`: *generated from real sequence; each moves one thing, the size of the file or the number of records in it*
- `(part)`: *the tool does only part of the job; its notes say which*

A report on a FASTA has two halves. The lengths, and everything made from them such as N50, are already in the index. The composition is not: every base has to be read and counted once. So the time follows the size of the file, and the memory follows the number of records, since a median needs every length.

## Findings

- **A genome:** the full report on 3.1 billion bases takes 500 ms. The fastest other tool with the same fields is rust-bio at 17.1x, and SeqKit, with fewer, takes 9.02 s.
- **Many records:** Swiss-Prot, 575,748 proteins, takes 178 ms; the fastest full report by another tool is noodles at 4.89x.
- **Memory:** 0.9 MiB to 4.6 MiB over all files, growing with the number of records and not with the bases.
- **The index format hardly matters here:** with a `.fai` the genome takes 422 ms.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each tool relative to z-fasta" width="100%">
</picture>

## What each tool reports

A field counts only when it was in the report and right.

| Reports              | z-fasta | z-fasta (.fai) | noodles | rust-bio | seqtk | SeqKit |
| -------------------- | ------- | -------------- | ------- | -------- | ----- | ------ |
| records and bases    | yes     | yes            | yes     | yes      | yes   | yes    |
| shortest and longest | yes     | yes            | yes     | yes      | -     | yes    |
| their names          | yes     | yes            | yes     | yes      | -     | -      |
| mean                 | yes     | yes            | yes     | yes      | -     | yes    |
| quartiles            | yes     | yes            | yes     | yes      | -     | yes    |
| N50 and L50          | yes     | yes            | yes     | yes      | -     | yes    |
| N90 and L90          | yes     | yes            | yes     | yes      | -     | -      |
| auN                  | yes     | yes            | yes     | yes      | -     | -      |
| GC                   | yes     | yes            | yes     | yes      | -     | yes    |
| GC skew              | yes     | yes            | yes     | yes      | -     | -      |
| A, C, G, T           | yes     | yes            | yes     | yes      | yes   | -      |
| N, U, IUPAC codes    | yes     | yes            | yes     | yes      | -     | -      |
| lowercase            | yes     | yes            | yes     | yes      | -     | -      |
| amino acids          | yes     | yes            | yes     | yes      | -     | -      |

- `z-fasta (.fai) 0.4.2`: *z-fasta with only a `.fai` beside the FASTA*
- `noodles 0.70.0`: *noodles-fasta reads the records; the counting is this repository's, since the library has no such report*
- `rust-bio 4.2.2`: *rust-bio reads the records; the counting is this repository's, since the library has no such report*
- `SeqKit 2.14.0`: *`stats -a`: lengths and GC, no base counts; its GC is a share of all symbols, N included, where the others leave out what is not a known base*
- `seqtk 1.5`: *`comp`: a row of base counts for each record, no totals*

## Right answers

Every field is compared with a separate count over the file's text that uses no index and none of these tools. A number a tool rounds may differ by half its last digit.

z-fasta was right on all 25 of its checks. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="89%">
</picture>

| Tool           | Given | Refused | Answered, exit 0 | Crashed |
| -------------- | ----: | ------: | ---------------: | ------: |
| z-fasta        |     3 |       3 |                0 |       0 |
| z-fasta (.fai) |     3 |       3 |                0 |       0 |
| noodles        |     3 |       3 |                0 |       0 |
| rust-bio       |     3 |       3 |                0 |       0 |
| seqtk          |     3 |       1 |                2 |       0 |
| SeqKit         |     3 |       1 |                2 |       0 |

## The real files

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/files-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/files-light.png">
  <img src="results/figures/files-light.png" alt="Time and memory of the statistics of each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  500 ms |         422 ms | 10.00 s |   8.53 s |       14.7 s |        9.02 s |
| Human transcripts | 254,070 | 459 MiB | 93.5 ms |         129 ms |  1.22 s |   1.54 s |       2.79 s |        1.25 s |
| Human proteome    |  20,652 |  13 MiB | 10.3 ms |        13.3 ms | 44.5 ms |  40.9 ms |       102 ms |       65.6 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  178 ms |         191 ms |  871 ms |   879 ms |       1.62 s |        439 ms |

<details><summary>Peak memory</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) |  noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -------------: | -------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB | 0.9 MiB |        0.9 MiB |  239 MiB |  239 MiB |      240 MiB |       651 MiB |
| Human transcripts | 254,070 | 459 MiB | 1.6 MiB |        1.6 MiB | 88.0 MiB | 88.5 MiB |      3.1 MiB |      20.2 MiB |
| Human proteome    |  20,652 |  13 MiB | 1.1 MiB |        0.9 MiB |  5.0 MiB |  5.1 MiB |      2.9 MiB |      28.6 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 2.8 MiB |        2.8 MiB | 86.0 MiB | 85.7 MiB |      2.9 MiB |      29.8 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |          0.84x |   20.0x |    17.1x |        29.5x |         18.0x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          1.38x |   13.0x |    16.4x |        29.8x |         13.4x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          1.30x |   4.34x |    3.99x |        9.93x |         6.39x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          1.07x |   4.89x |    4.93x |        9.10x |         2.46x |

Peak memory:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |          1.00x |    277x |     277x |         278x |          754x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          1.00x |   56.4x |    56.8x |        2.02x |         12.9x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          0.78x |   4.52x |    4.55x |        2.62x |         25.7x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          1.00x |   30.6x |    30.5x |        1.03x |         10.6x |

</details>

<details><summary>MiB of the file read per second</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   6,014 |          7,127 |     301 |      352 |          204 |           333 |
| Human transcripts | 254,070 | 459 MiB |   4,908 |          3,552 |     376 |      298 |          165 |           368 |
| Human proteome    |  20,652 |  13 MiB |   1,277 |            981 |     294 |      320 |          129 |           200 |
| Swiss-Prot        | 575,748 | 275 MiB |   1,542 |          1,441 |     316 |      313 |          169 |           627 |

</details>

<details><summary>Page faults</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |     101 |             99 | 754,699 |  754,705 |       60,986 |       163,532 |
| Human transcripts | 254,070 | 459 MiB |     378 |            362 |  25,252 |   25,400 |          291 |         2,420 |
| Human proteome    |  20,652 |  13 MiB |     150 |            134 |   1,002 |    1,004 |          199 |         4,667 |
| Swiss-Prot        | 575,748 | 275 MiB |     692 |            676 |  27,957 |   27,855 |          201 |         4,575 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   10.2% |           8.5% |    4.0% |    11.7% |         4.0% |          6.3% |
| Human transcripts | 254,070 | 459 MiB |   23.1% |          12.1% |    0.6% |     9.6% |         9.2% |         12.8% |
| Human proteome    |  20,652 |  13 MiB |   12.8% |           0.4% |   14.9% |    13.8% |        12.1% |          6.4% |
| Swiss-Prot        | 575,748 | 275 MiB |    4.3% |           4.1% |    1.6% |     1.0% |         1.3% |          0.6% |

</details>

## What a tool pays for

First the size of the file, always with 100 records in it:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/size-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/size-light.png">
  <img src="results/figures/size-light.png" alt="Time and peak memory as the file grows from 1 MiB to 1 GiB" width="100%">
</picture>

Then the number of records, always in 100 MiB:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/records-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/records-light.png">
  <img src="results/figures/records-light.png" alt="Time and peak memory as the number of records grows from 100 to 1,000,000" width="100%">
</picture>

## With a `.fai` instead

| File              |   Records | `.zfi` time | `.fai` time | `.zfi` memory | `.fai` memory |
| ----------------- | --------: | ----------: | ----------: | ------------: | ------------: |
| Human genome      |       194 |      500 ms |      422 ms |       0.9 MiB |       0.9 MiB |
| Human transcripts |   254,070 |     93.5 ms |      129 ms |       1.6 MiB |       1.6 MiB |
| Human proteome    |    20,652 |     10.3 ms |     13.3 ms |       1.1 MiB |       0.9 MiB |
| Swiss-Prot        |   575,748 |      178 ms |      191 ms |       2.8 MiB |       2.8 MiB |
| 1 MiB             |       100 |      0.8 ms |      0.8 ms |       0.9 MiB |       0.9 MiB |
| 10 MiB            |       100 |      2.2 ms |      2.1 ms |       0.9 MiB |       0.9 MiB |
| 100 MiB           |       100 |     18.1 ms |     17.6 ms |       0.9 MiB |       0.9 MiB |
| 1 GiB             |       100 |      186 ms |      184 ms |       0.9 MiB |       0.9 MiB |
| 1,000 records     |     1,000 |     18.2 ms |     17.9 ms |       0.9 MiB |       0.9 MiB |
| 10,000 records    |    10,000 |     19.0 ms |     19.5 ms |       0.9 MiB |       0.9 MiB |
| 100,000 records   |   100,000 |     24.9 ms |     28.8 ms |       1.1 MiB |       1.1 MiB |
| 1,000,000 records | 1,000,000 |      105 ms |      140 ms |       4.6 MiB |       4.3 MiB |

## Where z-fasta is not ahead

- `full, 1,000,000 records`: *seqtk peaks at 2.9 MiB against 4.6 MiB*

## Reproduce

```bash
tools/install.sh all                 # the other tools
bench/lib/corpus/make.sh all         # the real files, pinned by size and SHA-256
bench/lib/shapes/make.sh all         # the generated files
bench/stats/run.sh release           # check, time, and write this page
```

<details><summary>How it was measured</summary>

Every tool's output is checked before anything is timed, and a tool is timed only where it was right. Each case is one zebrac batch, so all its tools see the same machine load. Every run is held to one CPU and 4G of memory, after one read of the input, so files come from the page cache; standard output is discarded unless the job is to write a file. The runner starts each tool through zexec, a small static program that records the time and peak memory of the tool alone: measured from the runner itself, no process can look smaller than the runner, or faster than its start. The runner gives the hardware counters. The kernel's peak counter can lag by up to 0.5 MiB. A figure or table shows the median of a case's runs. A multiple over several files is the geometric mean.

- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `load when batches started`: *6.08 to 12.08*
- `runs per case`: *3*

</details>

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `full`, the statistics of one file:
  - `z-fasta`: *z-fasta stats FASTA.zfi*
  - `z-fasta (.fai)`: *z-fasta stats FASTA*
  - `noodles`: *noodles-adapter stats FASTA*
  - `rust-bio`: *rust-bio-adapter stats FASTA*
  - `SeqKit`: *seqkit stats -a -T -j 1 FASTA*
  - `seqtk`: *seqtk comp FASTA*
- `uneven`, a file with uneven lines:
  - `z-fasta`: *z-fasta stats FASTA.zfi*
  - `noodles`: *noodles-adapter stats FASTA*
  - `rust-bio`: *rust-bio-adapter stats FASTA*
  - `SeqKit`: *seqkit stats -a -T -j 1 FASTA*
  - `seqtk`: *seqtk comp FASTA*

</details>

<details><summary>Hardware counters (the statistics of one file, geometric means over the real files)</summary>

| Tool           | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| -------------- | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta        |            565.9 |      2.49 |            265.4 |             371.7 |         251 |
| z-fasta (.fai) |            655.8 |      2.43 |            311.3 |             413.6 |         239 |
| noodles        |          4,822.6 |      1.88 |          2,455.2 |           5,379.8 |      27,031 |
| rust-bio       |          4,916.3 |      1.97 |          2,538.8 |           4,755.2 |      27,059 |
| seqtk          |          9,596.2 |      1.74 |          1,610.6 |          99,390.6 |         918 |
| SeqKit         |          7,117.0 |      2.95 |          1,797.0 |           1,159.6 |       9,588 |

</details>
