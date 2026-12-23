<!-- markdownlint-disable MD013 MD033 MD041 -->

# Statistics

> <sub>`z-fasta stats` against 4 other tools that summarize a FASTA. This page is written by `bench/stats/run.sh report` from its last measurements.</sub>

- `z-fasta`: *0.5.0*
- `build`: *Zig 0.16.0, ReleaseFast, x86-64-v3, 1,013,496 bytes*
- `machine`: *Ryzen 9 3950X, Linux; one CPU per run, files in the page cache*
- `runner`: *zebrac 0.6.3, starting each tool through zexec ([why](../README.md#how-it-is-measured))*
- `files`: *real, whole:*
  - `Human genome`: *GRCh38 primary assembly, Ensembl 113, 194 records, 2.9 GiB*
  - `Human transcripts`: *GENCODE 46, 254,070 records, 459 MiB*
  - `Human proteome`: *UniProt UP000005640, 20,652 records, 13 MiB*
  - `Swiss-Prot`: *UniProt 2026_03, 575,748 records, 275 MiB*
- `sweeps`: *generated from real sequence; each moves one thing, the size of the file or the number of records in it, with lengths spread and names formed as in Swiss-Prot*
- `(part)`: *the tool does only part of the job; its notes say which*

A report on a FASTA has two halves: the lengths, with everything made from them such as N50, and the composition, for which every base has to be read and counted once. So the time follows the size of the file. A median needs every length, which costs most tools memory for each record; z-fasta counts equal lengths instead of keeping them. The comparison is on files without a `.zfi`, which every tool here reads from start to end. A `.zfi` holds both halves already, and z-fasta answers from it without reading a base.

## Findings

- **A genome:** the full report on 3.1 billion bases takes 304 ms. The fastest other tool with the same fields is rust-bio at 18.7x, and SeqKit, with fewer, takes 6.97 s.
- **Many records:** Swiss-Prot, 575,748 proteins, takes 78.9 ms; the fastest full report by another tool is noodles at 8.51x.
- **Memory:** 1.0 MiB to 1.1 MiB on the real files and 1.1 MiB with 1,000,000 records. Neither the bases nor the records make it grow.
- **With an index:** a `.zfi` answers for the genome in 0.5 ms and for Swiss-Prot in 2.7 ms.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each tool relative to z-fasta" width="100%">
</picture>

## What each tool reports

A field counts only when it was in the report and right.

| Reports              | z-fasta | z-fasta .zfi | noodles | rust-bio | seqtk | SeqKit |
| -------------------- | ------- | ------------ | ------- | -------- | ----- | ------ |
| records and bases    | yes     | yes          | yes     | yes      | yes   | yes    |
| shortest and longest | yes     | yes          | yes     | yes      | -     | yes    |
| their names          | yes     | yes          | yes     | yes      | -     | -      |
| mean                 | yes     | yes          | yes     | yes      | -     | yes    |
| quartiles            | yes     | yes          | yes     | yes      | -     | yes    |
| N50 and L50          | yes     | yes          | yes     | yes      | -     | yes    |
| N90 and L90          | yes     | yes          | yes     | yes      | -     | -      |
| auN                  | yes     | yes          | yes     | yes      | -     | -      |
| GC                   | yes     | yes          | yes     | yes      | -     | yes    |
| GC skew              | yes     | yes          | yes     | yes      | -     | -      |
| A, C, G, T           | yes     | yes          | yes     | yes      | yes   | -      |
| N, U, IUPAC codes    | yes     | yes          | yes     | yes      | -     | -      |
| lowercase            | yes     | yes          | yes     | yes      | -     | -      |
| amino acids          | yes     | yes          | yes     | yes      | -     | -      |

- `z-fasta .zfi 0.5.0`: *z-fasta with its own index beside the FASTA, which it answers from*
- `noodles 0.70.0`: *noodles-fasta reads the records, each one whole; the counting is this repository's, since the library has no such report*
- `rust-bio 4.2.2`: *rust-bio reads the records, each one whole; the counting is this repository's, since the library has no such report*
- `SeqKit 2.14.0`: *`stats -a`: lengths and GC, no base counts; its GC is a share of all symbols, N included, where the others leave out what is not a known base*
- `seqtk 1.5`: *`comp`: a row of base counts for each record; the totals checked here are the sums of its rows*

## Right answers

Every field is compared with a separate count over the file's text that uses no index and none of these tools. A number a tool rounds may differ by half its last digit.

z-fasta was right on all 26 jobs timed here. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="89%">
</picture>

The second block of the matrix, counted. Those inputs have no right answer, so a tool has to refuse; a tool that reads around the damage and is still right counts as well:

| Tool         | Inputs to refuse | Refused, or still right | Wrong, exit 0 | Crashed |
| ------------ | ---------------: | ----------------------: | ------------: | ------: |
| z-fasta      |                3 |                       3 |             0 |       0 |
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

| File              | Records |    Size | z-fasta | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  304 ms |       0.5 ms |  8.13 s |   5.69 s |       12.5 s |        6.97 s |
| Human transcripts | 254,070 | 459 MiB | 70.0 ms |       2.2 ms |  883 ms |   935 ms |       1.97 s |        970 ms |
| Human proteome    |  20,652 |  13 MiB |  4.8 ms |       0.7 ms | 25.4 ms |  26.7 ms |      76.7 ms |       40.5 ms |
| Swiss-Prot        | 575,748 | 275 MiB | 78.9 ms |       2.7 ms |  671 ms |   675 ms |       1.42 s |        377 ms |

<details><summary>Memory, multiples of z-fasta's, speed, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta | z-fasta .zfi |  noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | -------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB | 1.1 MiB |      0.8 MiB |  239 MiB |  239 MiB |      240 MiB |       648 MiB |
| Human transcripts | 254,070 | 459 MiB | 1.0 MiB |      1.0 MiB | 45.5 MiB | 45.9 MiB |      3.2 MiB |      19.2 MiB |
| Human proteome    |  20,652 |  13 MiB | 1.1 MiB |      1.1 MiB |  3.4 MiB |  3.4 MiB |      2.9 MiB |      26.7 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 1.1 MiB |      1.1 MiB | 45.9 MiB | 45.4 MiB |      2.9 MiB |      19.2 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |       0.002x |   26.7x |    18.7x |        41.0x |         22.9x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |        0.03x |   12.6x |    13.4x |        28.1x |         13.9x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |        0.13x |   5.24x |    5.53x |        15.9x |         8.38x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |        0.03x |   8.51x |    8.56x |        18.0x |         4.77x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |        0.77x |    225x |     225x |         225x |          608x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |        1.00x |   44.8x |    45.2x |        3.10x |         18.9x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |        1.00x |   3.22x |    3.22x |        2.72x |         25.0x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |        1.00x |   43.0x |    42.5x |        2.72x |         18.0x |

MiB of the file read per second:

| File              | Records |    Size | z-fasta | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   9,873 |    6,261,321 |     369 |      528 |          241 |           431 |
| Human transcripts | 254,070 | 459 MiB |   6,553 |      208,217 |     520 |      491 |          233 |           473 |
| Human proteome    |  20,652 |  13 MiB |   2,709 |       20,085 |     517 |      490 |          171 |           323 |
| Swiss-Prot        | 575,748 | 275 MiB |   3,482 |      101,048 |     409 |      407 |          194 |           730 |

Page faults:

| File              | Records |    Size | z-fasta | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |     106 |           47 | 754,702 |  754,708 |       60,986 |       163,632 |
| Human transcripts | 254,070 | 459 MiB |     199 |          162 |  13,118 |   13,221 |          293 |         2,206 |
| Human proteome    |  20,652 |  13 MiB |     121 |           84 |     563 |      563 |          199 |         4,592 |
| Swiss-Prot        | 575,748 | 275 MiB |     128 |           90 |  15,241 |   15,140 |          200 |         2,198 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta | z-fasta .zfi | noodles | rust-bio | seqtk (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | -----------: | ------: | -------: | -----------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   14.3% |         5.4% |    1.3% |     8.4% |         4.3% |          3.5% |
| Human transcripts | 254,070 | 459 MiB |   11.6% |         2.5% |    7.0% |     6.4% |         9.8% |          2.6% |
| Human proteome    |  20,652 |  13 MiB |    1.6% |         4.0% |    0.9% |     1.0% |         0.4% |          6.1% |
| Swiss-Prot        | 575,748 | 275 MiB |    4.4% |         1.1% |    5.9% |     3.6% |         1.7% |          5.4% |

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

## Where z-fasta is not ahead

On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## Reproduce

```bash
bench/stats/run.sh release           # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *3, 7, 21*
- `spread of z-fasta between runs`: *6.3% in the middle case, 16% at most (full, 10,000 records)*
- `load when batches started`: *5.69 to 9.77*

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `full`, the statistics of one file:
  - `z-fasta`: *z-fasta stats FASTA*
  - `z-fasta .zfi`: *z-fasta stats FASTA.zfi*
  - `noodles`: *noodles-adapter stats FASTA*
  - `rust-bio`: *rust-bio-adapter stats FASTA*
  - `SeqKit`: *seqkit stats -a -T -j 1 FASTA*
  - `seqtk`: *seqtk comp FASTA*
- `uneven`, a file with uneven lines:
  - `z-fasta`: *z-fasta stats FASTA*
  - `z-fasta .zfi`: *z-fasta stats FASTA.zfi*
  - `noodles`: *noodles-adapter stats FASTA*
  - `rust-bio`: *rust-bio-adapter stats FASTA*
  - `SeqKit`: *seqkit stats -a -T -j 1 FASTA*
  - `seqtk`: *seqtk comp FASTA*

</details>

<details><summary>Hardware counters (the statistics of one file, geometric means over the real files)</summary>

| Tool         | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| ------------ | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta      |            382.4 |      3.17 |            621.4 |             467.2 |         134 |
| z-fasta .zfi |              2.3 |      1.93 |              5.2 |               5.4 |          87 |
| noodles      |          3,681.5 |      1.76 |          2,144.4 |           5,465.2 |      17,072 |
| rust-bio     |          3,528.8 |      1.91 |          2,018.4 |           4,642.2 |      17,077 |
| seqtk        |          9,596.2 |      1.92 |          1,372.4 |          99,044.0 |         918 |
| SeqKit       |          7,115.6 |      3.53 |          1,752.8 |           1,133.7 |       7,769 |

</details>
