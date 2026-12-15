<!-- markdownlint-disable MD013 MD033 MD041 -->

# Statistics

> <sub>`z-fasta stats` against 4 other tools that summarize a FASTA. This page is written by `bench/stats/run.sh report` from its last measurements.</sub>

- `z-fasta`: *0.4.2, at 2178033*
- `build`: *Zig 0.16.0, ReleaseFast, x86-64-v3, 980,504 bytes*
- `machine`: *Ryzen 9 3950X, Linux; one CPU per run, files in the page cache*
- `runner`: *zebrac 0.6.3, starting each tool through zexec ([why](../README.md#how-it-is-measured))*
- `files`: *real, whole:*
  - `Human genome`: *GRCh38 primary assembly, Ensembl 113, 194 records, 2.9 GiB*
  - `Human transcripts`: *GENCODE 46, 254,070 records, 459 MiB*
  - `Human proteome`: *UniProt UP000005640, 20,652 records, 13 MiB*
  - `Swiss-Prot`: *UniProt 2026_03, 575,748 records, 275 MiB*
- `sweeps`: *generated from real sequence; each moves one thing, the size of the file or the number of records in it, with lengths spread and names formed as in Swiss-Prot*
- `(part)`: *the tool does only part of the job; its notes say which*

A report on a FASTA has two halves: the lengths, with everything made from them such as N50, and the composition, for which every base has to be read and counted once. So the time follows the size of the file. A median needs every length, which costs most tools memory for each record; z-fasta counts equal lengths instead of keeping them. The comparison is on files without an index, which every tool here reads from start to end. A `.zfi` holds both halves already, and z-fasta answers from it without reading a base.

## Findings

- **A genome:** the full report on 3.1 billion bases takes 290 ms. The fastest other tool with the same fields is rust-bio at 19.1x, and SeqKit, with fewer, takes 7.30 s.
- **Many records:** Swiss-Prot, 575,748 proteins, takes 88.0 ms; the fastest full report by another tool is noodles at 8.87x.
- **Memory:** 1.0 MiB to 1.3 MiB on the real files and 1.0 MiB with 1,000,000 records. Neither the bases nor the records make it grow.
- **With an index:** a `.zfi` answers for the genome in 0.5 ms and for Swiss-Prot in 3.4 ms. A `.fai` holds no letters, so the genome still takes 327 ms.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each tool relative to z-fasta" width="100%">
</picture>

## What each tool reports

A field counts only when it was in the report and right.

| Reports              | z-fasta | z-fasta .fai | z-fasta .zfi | noodles | rust-bio | seqtk | SeqKit |
| -------------------- | ------- | ------------ | ------------ | ------- | -------- | ----- | ------ |
| records and bases    | yes     | yes          | yes          | yes     | yes      | yes   | yes    |
| shortest and longest | yes     | yes          | yes          | yes     | yes      | -     | yes    |
| their names          | yes     | yes          | yes          | yes     | yes      | -     | -      |
| mean                 | yes     | yes          | yes          | yes     | yes      | -     | yes    |
| quartiles            | yes     | yes          | yes          | yes     | yes      | -     | yes    |
| N50 and L50          | yes     | yes          | yes          | yes     | yes      | -     | yes    |
| N90 and L90          | yes     | yes          | yes          | yes     | yes      | -     | -      |
| auN                  | yes     | yes          | yes          | yes     | yes      | -     | -      |
| GC                   | yes     | yes          | yes          | yes     | yes      | -     | yes    |
| GC skew              | yes     | yes          | yes          | yes     | yes      | -     | -      |
| A, C, G, T           | yes     | yes          | yes          | yes     | yes      | yes   | -      |
| N, U, IUPAC codes    | yes     | yes          | yes          | yes     | yes      | -     | -      |
| lowercase            | yes     | yes          | yes          | yes     | yes      | -     | -      |
| amino acids          | yes     | yes          | yes          | yes     | yes      | -     | -      |

- `z-fasta .zfi 0.4.2`: *z-fasta with its own index beside the FASTA, which it answers from*
- `z-fasta .fai 0.4.2`: *z-fasta with only a `.fai` beside the FASTA, which holds the lengths and not the letters*
- `noodles 0.70.0`: *noodles-fasta reads the records, each one whole; the counting is this repository's, since the library has no such report*
- `rust-bio 4.2.2`: *rust-bio reads the records, each one whole; the counting is this repository's, since the library has no such report*
- `SeqKit 2.14.0`: *`stats -a`: lengths and GC, no base counts; its GC is a share of all symbols, N included, where the others leave out what is not a known base*
- `seqtk 1.5`: *`comp`: a row of base counts for each record; the totals checked here are the sums of its rows*

## Right answers

Every field is compared with a separate count over the file's text that uses no index and none of these tools. A number a tool rounds may differ by half its last digit.

z-fasta was right on all 38 jobs timed here. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="100%">
</picture>

The second block of the matrix, counted. Those inputs have no right answer, so a tool has to refuse; a tool that reads around the damage and is still right counts as well:

| Tool         | Inputs to refuse | Refused, or still right | Wrong, exit 0 | Crashed |
| ------------ | ---------------: | ----------------------: | ------------: | ------: |
| z-fasta      |                3 |                       3 |             0 |       0 |
| z-fasta .fai |                3 |                       3 |             0 |       0 |
| z-fasta .zfi |                3 |                       3 |             0 |       0 |
| noodles      |                3 |                       3 |             0 |       0 |
| rust-bio     |                3 |                       3 |             0 |       0 |
| seqtk        |                3 |                       1 |             2 |       0 |
| SeqKit       |                3 |                       1 |             2 |       0 |

## The real files

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/files-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/files-light.png">
  <img src="results/figures/files-light.png" alt="Time and memory of the statistics of each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta | z-fasta .fai | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  290 ms |       327 ms |       0.5 ms |  8.40 s |   5.54 s |       13.3 s |        7.30 s |
| Human transcripts | 254,070 | 459 MiB | 71.2 ms |      80.6 ms |       2.5 ms |  979 ms |   954 ms |       2.01 s |        1.05 s |
| Human proteome    |  20,652 |  13 MiB |  5.3 ms |       5.6 ms |       0.7 ms | 27.6 ms |  28.8 ms |      81.2 ms |       42.0 ms |
| Swiss-Prot        | 575,748 | 275 MiB | 88.0 ms |      97.7 ms |       3.4 ms |  781 ms |   847 ms |       1.66 s |        423 ms |

<details><summary>Memory, multiples of z-fasta's, speed, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta | z-fasta .fai | z-fasta .zfi |  noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | -----------: | -------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB | 1.0 MiB |      1.0 MiB |      0.8 MiB |  239 MiB |  239 MiB |      240 MiB |       648 MiB |
| Human transcripts | 254,070 | 459 MiB | 1.3 MiB |      1.3 MiB |      1.0 MiB | 45.5 MiB | 45.8 MiB |      3.2 MiB |      19.2 MiB |
| Human proteome    |  20,652 |  13 MiB | 1.0 MiB |      1.0 MiB |      1.0 MiB |  3.4 MiB |  3.4 MiB |      2.9 MiB |      26.8 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 1.0 MiB |      1.0 MiB |      1.0 MiB | 45.9 MiB | 45.4 MiB |      2.9 MiB |      26.8 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta | z-fasta .fai | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |        1.13x |       0.002x |   28.9x |    19.1x |        45.9x |         25.2x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |        1.13x |        0.04x |   13.7x |    13.4x |        28.2x |         14.7x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |        1.06x |        0.14x |   5.23x |    5.46x |        15.4x |         7.96x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |        1.11x |        0.04x |   8.87x |    9.62x |        18.8x |         4.80x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta | z-fasta .fai | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |        1.00x |        0.76x |    230x |     230x |         231x |          624x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |        1.00x |        0.81x |   35.3x |    35.6x |        2.45x |         14.9x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |        1.00x |        1.00x |   3.31x |    3.31x |        2.80x |         25.7x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |        1.00x |        1.00x |   44.2x |    43.6x |        2.79x |         25.8x |

MiB of the file read per second:

| File              | Records |    Size | z-fasta | z-fasta .fai | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  10,361 |        9,196 |    5,790,817 |     358 |      542 |          226 |           412 |
| Human transcripts | 254,070 | 459 MiB |   6,440 |        5,690 |      183,334 |     469 |      481 |          228 |           438 |
| Human proteome    |  20,652 |  13 MiB |   2,482 |        2,351 |       18,290 |     475 |      455 |          161 |           312 |
| Swiss-Prot        | 575,748 | 275 MiB |   3,123 |        2,813 |       80,201 |     352 |      325 |          166 |           650 |

Page faults:

| File              | Records |    Size | z-fasta | z-fasta .fai | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |     105 |          106 |           46 | 754,702 |  754,707 |       60,986 |       163,637 |
| Human transcripts | 254,070 | 459 MiB |     199 |          216 |          162 |  13,119 |   13,222 |          292 |         2,368 |
| Human proteome    |  20,652 |  13 MiB |     123 |          139 |           84 |     563 |      563 |          199 |         4,594 |
| Swiss-Prot        | 575,748 | 275 MiB |     128 |          145 |           90 |  15,240 |   15,139 |          201 |         4,651 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta | z-fasta .fai | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |    3.7% |        11.2% |        12.2% |    1.4% |     1.6% |         2.8% |          5.7% |
| Human transcripts | 254,070 | 459 MiB |    9.3% |         8.4% |         2.9% |    1.7% |     3.8% |         5.3% |          6.3% |
| Human proteome    |  20,652 |  13 MiB |    6.0% |         6.8% |         7.6% |   12.2% |     8.3% |         4.0% |          4.0% |
| Swiss-Prot        | 575,748 | 275 MiB |    4.1% |        10.1% |        15.4% |   10.9% |     6.3% |         6.1% |          4.4% |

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

## With an index

| File              |   Records | `.zfi` time | `.fai` time | `.zfi` memory | `.fai` memory |
| ----------------- | --------: | ----------: | ----------: | ------------: | ------------: |
| Human genome      |       194 |      0.5 ms |      327 ms |       0.8 MiB |       1.0 MiB |
| Human transcripts |   254,070 |      2.5 ms |     80.6 ms |       1.0 MiB |       1.3 MiB |
| Human proteome    |    20,652 |      0.7 ms |      5.6 ms |       1.0 MiB |       1.0 MiB |
| Swiss-Prot        |   575,748 |      3.4 ms |     97.7 ms |       1.0 MiB |       1.0 MiB |
| 1 MiB             |       100 |      0.4 ms |      0.7 ms |       0.8 MiB |       1.0 MiB |
| 10 MiB            |       100 |      0.5 ms |      2.5 ms |       0.8 MiB |       1.0 MiB |
| 100 MiB           |       100 |      0.5 ms |     18.4 ms |       0.8 MiB |       1.0 MiB |
| 1 GiB             |       100 |      0.5 ms |      192 ms |       0.8 MiB |       1.0 MiB |
| 1,000 records     |     1,000 |      0.5 ms |     24.4 ms |       0.8 MiB |       1.0 MiB |
| 10,000 records    |    10,000 |      1.0 ms |     26.1 ms |       1.0 MiB |       1.3 MiB |
| 100,000 records   |   100,000 |      1.2 ms |     28.7 ms |       1.0 MiB |       1.3 MiB |
| 1,000,000 records | 1,000,000 |      4.9 ms |     72.3 ms |       0.8 MiB |       1.0 MiB |

## Where z-fasta is not ahead

On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## Reproduce

```bash
bench/stats/run.sh release           # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *3, 7, 21*
- `spread of z-fasta between runs`: *9.3% in the middle case, 24% at most (full, 1 GiB)*
- `load when batches started`: *16.29 to 42.08*

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `full`, the statistics of one file:
  - `z-fasta`: *z-fasta stats FASTA > FASTA.txt*
  - `z-fasta .zfi`: *z-fasta stats FASTA.zfi*
  - `z-fasta .fai`: *z-fasta stats FASTA*
  - `noodles`: *noodles-adapter stats FASTA*
  - `rust-bio`: *rust-bio-adapter stats FASTA*
  - `SeqKit`: *seqkit stats -a -T -j 1 FASTA*
  - `seqtk`: *seqtk comp FASTA*
- `uneven`, a file with uneven lines:
  - `z-fasta`: *z-fasta stats FASTA > FASTA.txt*
  - `z-fasta .zfi`: *z-fasta stats FASTA.zfi*
  - `noodles`: *noodles-adapter stats FASTA*
  - `rust-bio`: *rust-bio-adapter stats FASTA*
  - `SeqKit`: *seqkit stats -a -T -j 1 FASTA*
  - `seqtk`: *seqtk comp FASTA*

</details>

<details><summary>Hardware counters (the statistics of one file, geometric means over the real files)</summary>

| Tool         | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| ------------ | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta      |            379.0 |      3.14 |            625.1 |             473.8 |         135 |
| z-fasta .fai |            425.2 |      3.31 |            534.9 |             411.8 |         147 |
| z-fasta .zfi |              2.3 |      1.80 |              5.8 |               5.4 |          87 |
| noodles      |          3,681.5 |      1.65 |          2,095.3 |           5,501.7 |      17,072 |
| rust-bio     |          3,528.8 |      1.80 |          2,014.0 |           4,683.3 |      17,077 |
| seqtk        |          9,596.2 |      1.87 |          1,637.6 |          99,166.1 |         919 |
| SeqKit       |          7,116.2 |      3.39 |          1,807.3 |           1,150.3 |       9,539 |

</details>
