<!-- markdownlint-disable MD013 MD033 MD041 -->

# Statistics

> <sub>`z-fasta stats` against 4 other tools that summarize a FASTA. This page is written by `bench/stats/run.sh report` from its last measurements.</sub>

- `z-fasta`: *0.4.2, at 63749a8*
- `build`: *Zig 0.16.0, ReleaseFast, x86-64-v3, 927,880 bytes*
- `machine`: *Ryzen 9 3950X, Linux; one CPU per run, files in the page cache*
- `runner`: *zebrac 0.6.3, starting each tool through zexec ([why](../README.md#how-it-is-measured))*
- `files`: *real, whole:*
  - `Human genome`: *GRCh38 primary assembly, Ensembl 113, 194 records, 2.9 GiB*
  - `Human transcripts`: *GENCODE 46, 254,070 records, 459 MiB*
  - `Human proteome`: *UniProt UP000005640, 20,652 records, 13 MiB*
  - `Swiss-Prot`: *UniProt 2026_03, 575,748 records, 275 MiB*
- `sweeps`: *generated from real sequence; each moves one thing, the size of the file or the number of records in it, with lengths spread and names formed as in Swiss-Prot*
- `(part)`: *the tool does only part of the job; its notes say which*

A report on a FASTA has two halves. The lengths, and everything made from them such as N50, are already in the index. The composition is not: every base has to be read and counted once. So the time follows the size of the file, and the memory follows the number of records, since a median needs every length.

## Findings

- **A genome:** the full report on 3.1 billion bases takes 451 ms. The fastest other tool with the same fields is rust-bio at 13.2x, and SeqKit, with fewer, takes 8.18 s.
- **Many records:** Swiss-Prot, 575,748 proteins, takes 174 ms; the fastest full report by another tool is rust-bio at 4.88x.
- **Memory:** 0.8 MiB to 3.1 MiB on the real files and 4.8 MiB with 1,000,000 records. It grows with the records and not with the bases.
- **The index format hardly matters here:** with a `.fai` the genome takes 423 ms, with a `.zfi` 451 ms.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each tool relative to z-fasta" width="100%">
</picture>

## What each tool reports

A field counts only when it was in the report and right.

| Reports              | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | seqtk | SeqKit |
| -------------------- | ------------ | ------------ | ------- | -------- | ----- | ------ |
| records and bases    | yes          | yes          | yes     | yes      | yes   | yes    |
| shortest and longest | yes          | yes          | yes     | yes      | -     | yes    |
| their names          | yes          | yes          | yes     | yes      | -     | -      |
| mean                 | yes          | yes          | yes     | yes      | -     | yes    |
| quartiles            | yes          | yes          | yes     | yes      | -     | yes    |
| N50 and L50          | yes          | yes          | yes     | yes      | -     | yes    |
| N90 and L90          | yes          | yes          | yes     | yes      | -     | -      |
| auN                  | yes          | yes          | yes     | yes      | -     | -      |
| GC                   | yes          | yes          | yes     | yes      | -     | yes    |
| GC skew              | yes          | yes          | yes     | yes      | -     | -      |
| A, C, G, T           | yes          | yes          | yes     | yes      | yes   | -      |
| N, U, IUPAC codes    | yes          | yes          | yes     | yes      | -     | -      |
| lowercase            | yes          | yes          | yes     | yes      | -     | -      |
| amino acids          | yes          | yes          | yes     | yes      | -     | -      |

- `z-fasta .fai 0.4.2`: *z-fasta with only a `.fai` beside the FASTA*
- `noodles 0.70.0`: *noodles-fasta reads the records, each one whole; the counting is this repository's, since the library has no such report*
- `rust-bio 4.2.2`: *rust-bio reads the records, each one whole; the counting is this repository's, since the library has no such report*
- `SeqKit 2.14.0`: *`stats -a`: lengths and GC, no base counts; its GC is a share of all symbols, N included, where the others leave out what is not a known base*
- `seqtk 1.5`: *`comp`: a row of base counts for each record; the totals checked here are the sums of its rows*

## Right answers

Every field is compared with a separate count over the file's text that uses no index and none of these tools. A number a tool rounds may differ by half its last digit.

z-fasta was right on all 25 jobs timed here. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="89%">
</picture>

The second block of the matrix, counted. Those inputs have no right answer, so a tool has to refuse; a tool that reads around the damage and is still right counts as well:

| Tool         | Inputs to refuse | Refused, or still right | Wrong, exit 0 | Crashed |
| ------------ | ---------------: | ----------------------: | ------------: | ------: |
| z-fasta .zfi |                3 |                       3 |             0 |       0 |
| z-fasta .fai |                3 |                       3 |             0 |       0 |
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

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |       451 ms |       423 ms |  9.02 s |   5.96 s |       14.3 s |        8.18 s |
| Human transcripts | 254,070 | 459 MiB |       103 ms |       116 ms |  1.03 s |   1.02 s |       2.16 s |        1.11 s |
| Human proteome    |  20,652 |  13 MiB |       9.2 ms |      10.1 ms | 30.3 ms |  33.0 ms |      89.9 ms |       42.9 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       174 ms |       207 ms |  899 ms |   851 ms |       1.68 s |        481 ms |

<details><summary>Memory, multiples of z-fasta's, speed, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB |  239 MiB |  239 MiB |      240 MiB |       649 MiB |
| Human transcripts | 254,070 | 459 MiB |      1.8 MiB |      1.8 MiB | 45.5 MiB | 45.8 MiB |      3.2 MiB |      29.6 MiB |
| Human proteome    |  20,652 |  13 MiB |      1.1 MiB |      0.8 MiB |  3.5 MiB |  3.4 MiB |      2.9 MiB |      19.8 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      3.1 MiB |      3.1 MiB | 45.8 MiB | 45.4 MiB |      2.9 MiB |      28.7 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        0.94x |   20.0x |    13.2x |        31.7x |         18.1x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.13x |   10.0x |    9.94x |        21.0x |         10.7x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.10x |   3.30x |    3.59x |        9.78x |         4.67x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.19x |   5.15x |    4.88x |        9.62x |         2.76x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.00x |    289x |     289x |         290x |          784x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.00x |   24.9x |    25.1x |        1.73x |         16.2x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        0.77x |   3.20x |    3.20x |        2.67x |         18.4x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.00x |   14.9x |    14.7x |        0.94x |         9.32x |

MiB of the file read per second:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |        6,667 |        7,112 |     333 |      504 |          210 |           367 |
| Human transcripts | 254,070 | 459 MiB |        4,459 |        3,946 |     446 |      449 |          212 |           415 |
| Human proteome    |  20,652 |  13 MiB |        1,424 |        1,290 |     432 |      397 |          146 |           305 |
| Swiss-Prot        | 575,748 | 275 MiB |        1,576 |        1,328 |     306 |      323 |          164 |           572 |

Page faults:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |          100 |           99 | 754,702 |  754,707 |       60,985 |       163,615 |
| Human transcripts | 254,070 | 459 MiB |          377 |          362 |  13,118 |   13,221 |          290 |         4,578 |
| Human proteome    |  20,652 |  13 MiB |          150 |          134 |     563 |      563 |          200 |         2,204 |
| Swiss-Prot        | 575,748 | 275 MiB |          692 |          676 |  15,241 |   15,139 |          200 |         4,654 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |         9.0% |         3.3% |    2.8% |     0.8% |         1.8% |          1.2% |
| Human transcripts | 254,070 | 459 MiB |        12.6% |         3.2% |    7.3% |     1.9% |         4.2% |          1.4% |
| Human proteome    |  20,652 |  13 MiB |         1.8% |         2.4% |    2.6% |     7.2% |         1.1% |         11.3% |
| Swiss-Prot        | 575,748 | 275 MiB |         2.5% |         0.3% |    5.1% |     3.4% |         1.1% |          5.0% |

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
| Human genome      |       194 |      451 ms |      423 ms |       0.8 MiB |       0.8 MiB |
| Human transcripts |   254,070 |      103 ms |      116 ms |       1.8 MiB |       1.8 MiB |
| Human proteome    |    20,652 |      9.2 ms |     10.1 ms |       1.1 MiB |       0.8 MiB |
| Swiss-Prot        |   575,748 |      174 ms |      207 ms |       3.1 MiB |       3.1 MiB |
| 1 MiB             |       100 |      1.0 ms |      1.0 ms |       0.8 MiB |       0.8 MiB |
| 10 MiB            |       100 |      3.1 ms |      2.7 ms |       0.8 MiB |       0.8 MiB |
| 100 MiB           |       100 |     20.6 ms |     19.7 ms |       0.8 MiB |       0.8 MiB |
| 1 GiB             |       100 |      186 ms |      187 ms |       0.8 MiB |       0.8 MiB |
| 1,000 records     |     1,000 |     19.5 ms |     19.8 ms |       0.8 MiB |       0.8 MiB |
| 10,000 records    |    10,000 |     21.1 ms |     22.0 ms |       0.8 MiB |       0.8 MiB |
| 100,000 records   |   100,000 |     28.8 ms |     34.5 ms |       1.3 MiB |       1.3 MiB |
| 1,000,000 records | 1,000,000 |      112 ms |      155 ms |       4.8 MiB |       4.6 MiB |

## Where z-fasta is not ahead

- `full, 1,000,000 records`: *seqtk peaks at 2.9 MiB against 4.8 MiB*

## Reproduce

```bash
bench/stats/run.sh release           # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *3*
- `spread of z-fasta between runs`: *2.9% in the middle case, 18% at most (full, 1 MiB)*
- `load when batches started`: *6.47 to 8.57*

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `full`, the statistics of one file:
  - `z-fasta .zfi`: *z-fasta stats FASTA.zfi*
  - `z-fasta .fai`: *z-fasta stats FASTA*
  - `noodles`: *noodles-adapter stats FASTA*
  - `rust-bio`: *rust-bio-adapter stats FASTA*
  - `SeqKit`: *seqkit stats -a -T -j 1 FASTA*
  - `seqtk`: *seqtk comp FASTA*
- `uneven`, a file with uneven lines:
  - `z-fasta .zfi`: *z-fasta stats FASTA.zfi*
  - `noodles`: *noodles-adapter stats FASTA*
  - `rust-bio`: *rust-bio-adapter stats FASTA*
  - `SeqKit`: *seqkit stats -a -T -j 1 FASTA*
  - `seqtk`: *seqtk comp FASTA*

</details>

<details><summary>Hardware counters (the statistics of one file, geometric means over the real files)</summary>

| Tool         | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| ------------ | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta .zfi |            565.9 |      2.68 |            241.8 |             370.5 |         250 |
| z-fasta .fai |            655.8 |      2.78 |            283.0 |             410.8 |         239 |
| noodles      |          3,681.5 |      1.68 |          1,891.8 |           5,428.7 |      17,072 |
| rust-bio     |          3,528.8 |      1.85 |          1,791.9 |           4,607.7 |      17,077 |
| seqtk        |          9,596.2 |      1.91 |          1,291.9 |          99,067.5 |         917 |
| SeqKit       |          7,112.9 |      3.37 |          1,743.5 |           1,134.8 |       9,362 |

</details>
