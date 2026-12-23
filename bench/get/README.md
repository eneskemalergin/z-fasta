<!-- markdownlint-disable MD013 MD033 MD041 -->

# Extracting sequence

> <sub>`z-fasta get` against 8 other tools that pull regions and records out of a FASTA by name. This page is written by `bench/get/run.sh report` from its last measurements.</sub>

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

An index is built once and then used for every lookup, so what a lookup costs is what decides how a pipeline feels. The other indexed tools read the whole `.fai` each time they start. A `.zfi` is laid out so that z-fasta can go straight to the record it was asked for.

## Findings

- **One region:** with a `.zfi`, z-fasta takes 0.4 ms to 0.5 ms on every file here, from 100 records to 1,000,000. The fastest other tool is rust-bio at 2.20x its time on the human genome, with 194 records, and noodles at 402x in the generated file with 1,000,000.
- **With a `.fai`:** z-fasta reads it only as far as the name it needs, so its time depends on the file: 0.4 ms to 5.2 ms.
- **Many regions:** 10,000 regions of the human transcripts take 16.8 ms in one call; the fastest other tool is rust-bio at 18.7x. After the start, a region costs the same with either index.
- **A whole chromosome:** chromosome 1, 249 million bases, takes 18.0 ms and 1.0 MiB of memory. samtools takes 224 ms and 240 MiB.
- **Long lists:** all 575,748 records of Swiss-Prot by name take 177 ms in the order of the file and 668 ms shuffled. SeqKit takes 504 ms for the shuffled list, because it writes in the order of the file.
- **Memory:** 0.8 MiB for one region, on every file and with either index.
- **Bad requests:** z-fasta refuses every request it cannot answer. Several tools print something and exit 0; the [matrix below](#right-answers) shows which.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each tool relative to z-fasta, for one region and for many" width="100%">
</picture>

## Compared tools

| Tool         | Version | Region | Many regions | Records by name | Reverse complement | Uneven lines |
| ------------ | ------- | ------ | ------------ | --------------- | ------------------ | ------------ |
| z-fasta .zfi | 0.5.0   | yes    | yes          | yes             | yes                | yes          |
| z-fasta .fai | 0.5.0   | yes    | yes          | yes             | yes                | -            |
| noodles      | 0.70.0  | yes    | yes          | yes             | yes                | -            |
| rust-bio     | 4.2.2   | yes    | yes          | yes             | yes                | -            |
| samtools     | 1.25    | yes    | yes          | yes             | yes                | -            |
| bedtools     | 2.31.1  | yes    | yes          | -               | yes                | -            |
| SeqKit       | 2.14.0  | yes    | yes          | yes             | yes                | -            |
| pyfaidx      | 0.9.4   | yes    | yes          | -               | yes                | -            |
| fastahack    | 1.0.0   | yes    | untimed      | -               | -                  | -            |
| seqtk        | 1.5     | yes    | yes          | yes             | yes                | -            |

- `z-fasta .fai`: *z-fasta with only a `.fai` beside the FASTA*
- `z-fasta package`: *a small program around `IndexedReader` of the Zig package (bench/get/library.zig)*
- `noodles`: *noodles-fasta's indexed reader; reads the whole `.fai` first, and returns a region whole*
- `rust-bio`: *rust-bio's indexed reader; reads the whole `.fai` first, and returns a region whole*
- `samtools`: *reads the whole `.fai` first*
- `bedtools`: *takes BED rows only*
- `pyfaidx`: *a Python package; every call starts Python and loads it*
- `fastahack`: *prints the bases without a header; takes a list of regions only from standard input, which is not timed here*
- `seqtk`: *no index: reads the whole FASTA, and writes records in file order*

## Right answers

The expected bases are cut from each FASTA by a separate program that uses none of these tools, and compared with what each tool prints, headers and line widths aside; from z-fasta they have to be exactly what samtools prints. Another 4840 random commands cover every source of regions, every transform, open ranges, annotation, seven line layouts, and both index formats, and the package's `RecordReader` gave every record of three files as `get` does. The matrix holds small requests where tools part ways: names and ranges that do not exist, indexes that are damaged or out of date.

z-fasta was right on all 110 jobs timed here. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="100%">
</picture>

The second block of the matrix, counted. Those inputs have no right answer, so a tool has to refuse; a tool that reads around the damage and is still right counts as well:

| Tool         | Inputs to refuse | Refused, or still right | Wrong, exit 0 | Crashed |
| ------------ | ---------------: | ----------------------: | ------------: | ------: |
| z-fasta .zfi |                7 |                       7 |             0 |       0 |
| z-fasta .fai |                7 |                       7 |             0 |       0 |
| noodles      |                7 |                       3 |             4 |       0 |
| rust-bio     |                7 |                       6 |             1 |       0 |
| samtools     |                7 |                       5 |             2 |       0 |
| seqtk        |                7 |                       3 |             4 |       0 |
| bedtools     |                7 |                       3 |             4 |       0 |
| fastahack    |                6 |                       2 |             4 |       0 |
| SeqKit       |                7 |                       1 |             6 |       0 |
| pyfaidx      |                7 |                       4 |             3 |       0 |

## One region

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/lookup-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/lookup-light.png">
  <img src="results/figures/lookup-light.png" alt="Time and peak memory of one lookup as the number of records grows from 100 to 1,000,000" width="100%">
</picture>

The files behind this figure hold the same 100 MiB, cut into more and more records. A line climbs when a tool has to read a `.fai` before it answers. The other indexed tools read all of it; z-fasta reads it up to the name it needs, so its own `.fai` line climbs later and lower. Only the `.zfi` line stays level. On real files:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/files-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/files-light.png">
  <img src="results/figures/files-light.png" alt="Time and memory of one region from each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) |  SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB |       0.4 ms |       0.4 ms |  0.9 ms |   0.9 ms |   1.1 ms |       1.25 s |   2.2 ms |           1.7 ms | 15.9 ms | 59.8 ms |
| Human transcripts | 254,070 | 459 MiB |       0.5 ms |       3.3 ms | 72.0 ms |   295 ms |   273 ms |       191 ms |   627 ms |           627 ms |  422 ms |  1.19 s |
| Human proteome    |  20,652 |  13 MiB |       0.5 ms |       0.6 ms |  4.7 ms |   8.9 ms |   9.6 ms |       7.4 ms |  22.3 ms |          27.5 ms | 28.5 ms |  118 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       0.4 ms |       3.1 ms |  103 ms |   434 ms |   375 ms |       116 ms |   1.04 s |           1.14 s |  749 ms |  2.57 s |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -------: | -----------: | -------: | ---------------: | -------: | -------: |
| Human genome      |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB |  2.0 MiB |  2.1 MiB |  3.5 MiB |      240 MiB |  5.9 MiB |          4.3 MiB | 18.2 MiB | 18.9 MiB |
| Human transcripts | 254,070 | 459 MiB |      0.8 MiB |      0.8 MiB | 46.9 MiB | 95.8 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |          137 MiB |  130 MiB |  176 MiB |
| Human proteome    |  20,652 |  13 MiB |      0.8 MiB |      0.8 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB |          9.0 MiB | 22.7 MiB | 28.7 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      0.8 MiB |      0.8 MiB | 50.4 MiB |  104 MiB | 73.5 MiB |      2.9 MiB |  204 MiB |          148 MiB |  187 MiB |  309 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.10x |   2.26x |    2.20x |    2.80x |       3,082x |    5.37x |            4.14x |  39.3x |    148x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        7.28x |    160x |     656x |     607x |         424x |   1,392x |           1,393x |   939x |  2,637x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.35x |   10.0x |    19.1x |    20.7x |        16.0x |    48.1x |            59.3x |  61.5x |    255x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        6.88x |    231x |     971x |     839x |         259x |   2,324x |           2,557x | 1,676x |  5,749x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.00x |   2.56x |    2.79x |    4.52x |         314x |    7.69x |            5.56x |  23.8x |   24.7x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.00x |   61.3x |     125x |    79.3x |        4.44x |     247x |             179x |   169x |    230x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.00x |   4.82x |    6.91x |    7.13x |        3.80x |    16.7x |            11.8x |  29.7x |   37.4x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.00x |   65.9x |     136x |    95.9x |        3.81x |     266x |             193x |   244x |    404x |

Page faults:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |           43 |           43 |      92 |      102 |      148 |       61,044 |      229 |              154 |  2,064 |   3,212 |
| Human transcripts | 254,070 | 459 MiB |           42 |           58 |  11,591 |   28,050 |   14,875 |          348 |   49,023 |           36,273 | 31,232 |  46,043 |
| Human proteome    |  20,652 |  13 MiB |           43 |           58 |     535 |    1,200 |      736 |          210 |    2,153 |            1,640 |  3,213 |   5,744 |
| Swiss-Prot        | 575,748 | 275 MiB |           43 |           58 |  12,467 |   33,854 |   18,139 |          210 |   58,097 |           44,364 | 46,752 |  83,147 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |         4.0% |         2.3% |   13.5% |     9.7% |     6.7% |         5.9% |     4.5% |             5.7% |   4.0% |    8.1% |
| Human transcripts | 254,070 | 459 MiB |         7.0% |         1.5% |    1.8% |     2.1% |     4.6% |         3.4% |     3.4% |             3.9% |   2.8% |    2.3% |
| Human proteome    |  20,652 |  13 MiB |         7.8% |         6.4% |    3.5% |    19.2% |     6.6% |         7.5% |    19.3% |             9.7% |   8.8% |    3.4% |
| Swiss-Prot        | 575,748 | 275 MiB |         3.7% |         1.3% |    3.1% |     4.6% |     7.6% |         2.5% |     3.0% |             4.4% |   2.5% |    0.6% |

</details>

## Many regions in one call

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/requests-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/requests-light.png">
  <img src="results/figures/requests-light.png" alt="Time against the number of regions in one call, on the human genome and the human transcripts" width="100%">
</picture>

Starting costs the same for one region or ten thousand, so regions are cheapest asked for together. The table splits each tool's time into the first region, which pays for starting and reading the index, and each region after it.

| Tool         | Human genome: first region | each more | Human transcripts: first region | each more | Human proteome: first region | each more |
| ------------ | -------------------------: | --------: | ------------------------------: | --------: | ---------------------------: | --------: |
| z-fasta .zfi |                     0.5 ms |   1.27 us |                          0.5 ms |   1.63 us |                       0.5 ms |   1.27 us |
| z-fasta .fai |                     0.5 ms |   1.22 us |                          5.5 ms |   1.74 us |                       0.6 ms |   1.37 us |
| noodles      |                     0.9 ms |   2.57 us |                         71.8 ms | 363.35 us |                       4.8 ms |  39.14 us |
| rust-bio     |                     0.8 ms |   1.80 us |                          292 ms |   2.16 us |                       9.0 ms |   1.93 us |
| samtools     |                     1.0 ms |   4.93 us |                          269 ms |   7.46 us |                       9.9 ms |   6.25 us |
| seqtk        |                     1.16 s |   6.22 us |                          188 ms |   3.45 us |                       7.1 ms |   1.09 us |
| bedtools     |                     2.1 ms |   8.28 us |                          608 ms |   6.20 us |                      23.7 ms |   9.28 us |
| SeqKit       |                    15.0 ms |   3.59 us |                          405 ms |  10.29 us |                      30.3 ms |   3.70 us |
| pyfaidx      |                    58.0 ms |  49.46 us |                          1.18 s |  52.12 us |                       123 ms |  51.40 us |

<details><summary>The time of every point</summary>

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools |  SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ------: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |       0.5 ms |       0.5 ms |  0.9 ms |   0.8 ms |   1.0 ms |       1.16 s |   2.1 ms | 15.0 ms | 58.0 ms |
| Human genome, n = 10         |     194 | 2.9 GiB |       0.5 ms |       0.5 ms |  0.9 ms |   0.9 ms |   1.1 ms |       1.25 s |   2.1 ms | 16.3 ms | 57.1 ms |
| Human genome, n = 100        |     194 | 2.9 GiB |       0.7 ms |       0.7 ms |  1.2 ms |   1.0 ms |   1.5 ms |       1.16 s |   2.7 ms | 16.0 ms | 60.5 ms |
| Human genome, n = 1000       |     194 | 2.9 GiB |       1.8 ms |       1.9 ms |  3.0 ms |   2.6 ms |   6.0 ms |       1.17 s |   8.9 ms | 17.9 ms |  102 ms |
| Human genome, n = 10000      |     194 | 2.9 GiB |      13.2 ms |      12.7 ms | 26.6 ms |  18.9 ms |  50.3 ms |       1.23 s |  84.9 ms | 50.9 ms |  552 ms |
| Human transcripts, n = 1     | 254,070 | 459 MiB |       0.5 ms |       5.5 ms | 71.8 ms |   292 ms |   269 ms |       188 ms |   608 ms |  405 ms |  1.18 s |
| Human transcripts, n = 10    | 254,070 | 459 MiB |       0.5 ms |       5.7 ms | 82.2 ms |   282 ms |   291 ms |       195 ms |   617 ms |  435 ms |  1.25 s |
| Human transcripts, n = 100   | 254,070 | 459 MiB |       0.8 ms |       6.2 ms |  103 ms |   301 ms |   271 ms |       192 ms |   626 ms |  417 ms |  1.17 s |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |       2.6 ms |       7.8 ms |  418 ms |   278 ms |   269 ms |       190 ms |   600 ms |  414 ms |  1.19 s |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |      16.8 ms |      22.9 ms |  3.70 s |   313 ms |   343 ms |       222 ms |   669 ms |  508 ms |  1.70 s |
| Human proteome, n = 1        |  20,652 |  13 MiB |       0.5 ms |       0.6 ms |  4.8 ms |   9.0 ms |   9.9 ms |       7.1 ms |  23.7 ms | 30.3 ms |  123 ms |
| Human proteome, n = 10       |  20,652 |  13 MiB |       0.5 ms |       0.8 ms |  4.8 ms |   8.5 ms |   9.6 ms |       7.2 ms |  21.6 ms | 28.5 ms |  114 ms |
| Human proteome, n = 100      |  20,652 |  13 MiB |       0.8 ms |       1.0 ms |  7.9 ms |   9.3 ms |  10.9 ms |       9.6 ms |  24.7 ms | 30.1 ms |  129 ms |
| Human proteome, n = 1000     |  20,652 |  13 MiB |       2.0 ms |       2.3 ms | 42.2 ms |  10.9 ms |  17.0 ms |       8.5 ms |  32.4 ms | 33.1 ms |  173 ms |
| Human proteome, n = 10000    |  20,652 |  13 MiB |      13.2 ms |      14.3 ms |  396 ms |  28.3 ms |  72.4 ms |      17.9 ms |   117 ms | 67.3 ms |  637 ms |

</details>

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | samtools | seqtk (part) | bedtools |   SeqKit |  pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -------: | -----------: | -------: | -------: | -------: |
| Human genome, n = 1          |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB |  2.0 MiB |  2.2 MiB |  3.5 MiB |      240 MiB |  5.9 MiB | 18.2 MiB | 18.9 MiB |
| Human genome, n = 10         |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB |  2.0 MiB |  2.2 MiB |  3.6 MiB |      240 MiB |  5.9 MiB | 18.2 MiB | 18.9 MiB |
| Human genome, n = 100        |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB |  2.0 MiB |  2.1 MiB |  3.5 MiB |      240 MiB |  5.9 MiB | 18.5 MiB | 18.9 MiB |
| Human genome, n = 1000       |     194 | 2.9 GiB |      1.0 MiB |      1.0 MiB |  2.4 MiB |  2.2 MiB |  3.4 MiB |      241 MiB |  5.9 MiB | 18.5 MiB | 19.2 MiB |
| Human genome, n = 10000      |     194 | 2.9 GiB |      1.5 MiB |      1.5 MiB |  2.2 MiB |  2.2 MiB |  3.5 MiB |      241 MiB |  5.9 MiB | 20.5 MiB | 19.2 MiB |
| Human transcripts, n = 1     | 254,070 | 459 MiB |      0.8 MiB |      0.8 MiB | 47.0 MiB | 95.8 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |  133 MiB |  176 MiB |
| Human transcripts, n = 10    | 254,070 | 459 MiB |      0.8 MiB |      0.8 MiB | 47.0 MiB | 95.7 MiB | 60.6 MiB |      3.4 MiB |  189 MiB |  130 MiB |  176 MiB |
| Human transcripts, n = 100   | 254,070 | 459 MiB |      0.8 MiB |      0.8 MiB | 47.0 MiB | 95.8 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |  133 MiB |  176 MiB |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |      1.3 MiB |      1.3 MiB | 47.0 MiB | 95.7 MiB | 60.7 MiB |      3.7 MiB |  189 MiB |  133 MiB |  176 MiB |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |      2.3 MiB |      3.3 MiB | 47.0 MiB | 95.8 MiB | 60.7 MiB |      5.9 MiB |  189 MiB |  138 MiB |  176 MiB |
| Human proteome, n = 1        |  20,652 |  13 MiB |      0.8 MiB |      0.8 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 23.0 MiB | 28.9 MiB |
| Human proteome, n = 10       |  20,652 |  13 MiB |      0.8 MiB |      0.8 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 23.0 MiB | 28.9 MiB |
| Human proteome, n = 100      |  20,652 |  13 MiB |      0.8 MiB |      0.8 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 23.0 MiB | 28.9 MiB |
| Human proteome, n = 1000     |  20,652 |  13 MiB |      1.3 MiB |      1.0 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 23.5 MiB | 28.9 MiB |
| Human proteome, n = 10000    |  20,652 |  13 MiB |      1.8 MiB |      2.0 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      4.2 MiB | 12.8 MiB | 26.5 MiB | 28.9 MiB |

Time as a multiple of z-fasta's:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |        1.00x |        1.10x |   2.00x |    1.83x |    2.15x |       2,530x |    4.60x |  32.7x |    126x |
| Human genome, n = 10         |     194 | 2.9 GiB |        1.00x |        1.12x |   1.97x |    1.80x |    2.23x |       2,610x |    4.39x |  34.1x |    119x |
| Human genome, n = 100        |     194 | 2.9 GiB |        1.00x |        1.05x |   1.81x |    1.56x |    2.34x |       1,772x |    4.10x |  24.3x |   92.0x |
| Human genome, n = 1000       |     194 | 2.9 GiB |        1.00x |        1.04x |   1.67x |    1.46x |    3.34x |         656x |    4.98x |  10.0x |   57.2x |
| Human genome, n = 10000      |     194 | 2.9 GiB |        1.00x |        0.96x |   2.02x |    1.43x |    3.81x |        92.9x |    6.44x |  3.86x |   41.9x |
| Human transcripts, n = 1     | 254,070 | 459 MiB |        1.00x |        11.4x |    148x |     603x |     556x |         388x |   1,255x |   837x |  2,439x |
| Human transcripts, n = 10    | 254,070 | 459 MiB |        1.00x |        11.2x |    160x |     551x |     569x |         381x |   1,205x |   850x |  2,435x |
| Human transcripts, n = 100   | 254,070 | 459 MiB |        1.00x |        7.48x |    124x |     361x |     325x |         230x |     751x |   501x |  1,406x |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |        1.00x |        2.96x |    159x |     106x |     102x |        72.1x |     228x |   157x |    454x |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |        1.00x |        1.37x |    221x |    18.7x |    20.5x |        13.2x |    39.9x |  30.3x |    101x |
| Human proteome, n = 1        |  20,652 |  13 MiB |        1.00x |        1.28x |   9.87x |    18.6x |    20.4x |        14.6x |    49.1x |  62.5x |    253x |
| Human proteome, n = 10       |  20,652 |  13 MiB |        1.00x |        1.56x |   9.96x |    17.4x |    19.7x |        14.8x |    44.4x |  58.5x |    233x |
| Human proteome, n = 100      |  20,652 |  13 MiB |        1.00x |        1.27x |   10.6x |    12.3x |    14.5x |        12.8x |    32.8x |  40.0x |    171x |
| Human proteome, n = 1000     |  20,652 |  13 MiB |        1.00x |        1.16x |   21.0x |    5.39x |    8.44x |        4.24x |    16.1x |  16.4x |   85.9x |
| Human proteome, n = 10000    |  20,652 |  13 MiB |        1.00x |        1.09x |   30.0x |    2.15x |    5.49x |        1.36x |    8.83x |  5.10x |   48.3x |

Peak memory as a multiple of z-fasta's:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |        1.00x |        1.00x |   2.57x |    2.90x |    4.52x |         314x |    7.69x |  23.8x |   24.7x |
| Human genome, n = 10         |     194 | 2.9 GiB |        1.00x |        1.00x |   2.59x |    2.90x |    4.64x |         314x |    7.68x |  23.8x |   24.7x |
| Human genome, n = 100        |     194 | 2.9 GiB |        1.00x |        1.00x |   2.59x |    2.78x |    4.52x |         314x |    7.69x |  24.1x |   24.7x |
| Human genome, n = 1000       |     194 | 2.9 GiB |        1.00x |        1.00x |   2.38x |    2.16x |    3.34x |         237x |    5.80x |  18.2x |   18.9x |
| Human genome, n = 10000      |     194 | 2.9 GiB |        1.00x |        1.00x |   1.47x |    1.45x |    2.28x |         159x |    3.87x |  13.5x |   12.6x |
| Human transcripts, n = 1     | 254,070 | 459 MiB |        1.00x |        1.00x |   61.3x |     125x |    79.3x |        4.45x |     247x |   173x |    230x |
| Human transcripts, n = 10    | 254,070 | 459 MiB |        1.00x |        1.00x |   61.3x |     125x |    79.2x |        4.44x |     247x |   170x |    230x |
| Human transcripts, n = 100   | 254,070 | 459 MiB |        1.00x |        1.00x |   61.4x |     125x |    79.3x |        4.43x |     247x |   173x |    230x |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |        1.00x |        1.00x |   37.1x |    75.6x |    48.0x |        2.89x |     149x |   105x |    139x |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |        1.00x |        1.44x |   20.7x |    42.3x |    26.8x |        2.61x |    83.3x |  60.9x |   77.7x |
| Human proteome, n = 1        |  20,652 |  13 MiB |        1.00x |        1.00x |   4.82x |    6.95x |    7.13x |        3.79x |    16.7x |  30.0x |   37.8x |
| Human proteome, n = 10       |  20,652 |  13 MiB |        1.00x |        1.00x |   4.78x |    6.90x |    7.13x |        3.79x |    16.7x |  30.0x |   37.8x |
| Human proteome, n = 100      |  20,652 |  13 MiB |        1.00x |        1.00x |   4.83x |    6.92x |    7.13x |        3.78x |    16.7x |  30.0x |   37.8x |
| Human proteome, n = 1000     |  20,652 |  13 MiB |        1.00x |        0.80x |   2.91x |    4.15x |    4.31x |        2.29x |    10.1x |  18.6x |   22.9x |
| Human proteome, n = 10000    |  20,652 |  13 MiB |        1.00x |        1.14x |   2.12x |    3.00x |    3.09x |        2.36x |    7.23x |  15.0x |   16.4x |

Page faults:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |           45 |           50 |      94 |      102 |      149 |       61,044 |      229 |  2,010 |   3,169 |
| Human genome, n = 10         |     194 | 2.9 GiB |           44 |           49 |      94 |      103 |      148 |       61,046 |      228 |  2,073 |   3,171 |
| Human genome, n = 100        |     194 | 2.9 GiB |           55 |           59 |     100 |      104 |      147 |       61,044 |      228 |  2,074 |   3,246 |
| Human genome, n = 1000       |     194 | 2.9 GiB |          110 |          109 |     112 |      104 |      147 |       61,118 |      228 |  2,113 |   3,271 |
| Human genome, n = 10000      |     194 | 2.9 GiB |          304 |          261 |     112 |      105 |      148 |       61,224 |      229 |  2,534 |   3,270 |
| Human transcripts, n = 1     | 254,070 | 459 MiB |           45 |           65 |  11,592 |   28,052 |   14,873 |          348 |   49,022 | 32,445 |  46,066 |
| Human transcripts, n = 10    | 254,070 | 459 MiB |           45 |           65 |  11,593 |   28,054 |   14,874 |          349 |   49,024 | 31,390 |  46,069 |
| Human transcripts, n = 100   | 254,070 | 459 MiB |           65 |           86 |  11,604 |   28,056 |   14,875 |          359 |   49,024 | 32,171 |  46,078 |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |          169 |          201 |  11,611 |   28,059 |   14,876 |          476 |   49,024 | 32,318 |  46,101 |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |          519 |          811 |  11,614 |   28,060 |   14,875 |        1,061 |   49,024 | 33,496 |  46,101 |
| Human proteome, n = 1        |  20,652 |  13 MiB |           46 |           66 |     536 |    1,202 |      735 |          210 |    2,154 |  3,238 |   5,771 |
| Human proteome, n = 10       |  20,652 |  13 MiB |           47 |           64 |     537 |    1,205 |      736 |          210 |    2,154 |  3,260 |   5,770 |
| Human proteome, n = 100      |  20,652 |  13 MiB |           68 |           76 |     542 |    1,206 |      737 |          208 |    2,154 |  3,304 |   5,778 |
| Human proteome, n = 1000     |  20,652 |  13 MiB |          180 |          147 |     555 |    1,206 |      736 |          260 |    2,155 |  3,315 |   5,802 |
| Human proteome, n = 10000    |  20,652 |  13 MiB |          402 |          442 |     554 |    1,206 |      737 |          590 |    2,154 |  4,135 |   5,802 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |         1.2% |        13.9% |    3.0% |     4.6% |    14.9% |         4.5% |     6.4% |  22.7% |    7.4% |
| Human genome, n = 10         |     194 | 2.9 GiB |         1.1% |         1.4% |   10.9% |     2.0% |     4.5% |         3.3% |     2.7% |   2.6% |    4.7% |
| Human genome, n = 100        |     194 | 2.9 GiB |         0.7% |         1.7% |    5.9% |     3.3% |     8.2% |         2.4% |     3.7% |   2.7% |    1.5% |
| Human genome, n = 1000       |     194 | 2.9 GiB |         1.5% |         1.5% |    2.3% |     3.6% |     3.3% |         0.9% |     2.8% |   0.7% |    1.4% |
| Human genome, n = 10000      |     194 | 2.9 GiB |         5.0% |        16.8% |   12.3% |     6.9% |     7.5% |         7.1% |    12.6% |  17.4% |   10.9% |
| Human transcripts, n = 1     | 254,070 | 459 MiB |         5.3% |         8.8% |    9.2% |     2.0% |     2.4% |         3.9% |     3.8% |   8.0% |    3.0% |
| Human transcripts, n = 10    | 254,070 | 459 MiB |         8.1% |         8.6% |    7.8% |     5.0% |     5.0% |         7.5% |     7.8% |  10.1% |    8.2% |
| Human transcripts, n = 100   | 254,070 | 459 MiB |         4.6% |         2.9% |    7.4% |     4.6% |     2.5% |         4.7% |     1.9% |   4.1% |    3.4% |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |         4.1% |         1.3% |    2.7% |     1.4% |     3.3% |         6.2% |     3.6% |   7.6% |    5.3% |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |         1.1% |        13.9% |    5.7% |     2.4% |     2.7% |         3.0% |     4.7% |   2.4% |    3.7% |
| Human proteome, n = 1        |  20,652 |  13 MiB |         8.1% |         2.7% |   11.2% |     5.1% |     4.9% |         4.5% |     3.4% |   2.8% |    2.2% |
| Human proteome, n = 10       |  20,652 |  13 MiB |         1.3% |         0.3% |    1.1% |     2.3% |     2.0% |         1.3% |     3.5% |   6.5% |    3.9% |
| Human proteome, n = 100      |  20,652 |  13 MiB |        12.9% |        16.4% |    2.5% |     9.3% |    14.5% |        17.2% |     5.7% |  20.8% |   10.9% |
| Human proteome, n = 1000     |  20,652 |  13 MiB |         7.2% |         3.4% |    2.1% |     4.7% |     6.7% |         1.9% |     9.4% |   2.3% |    2.2% |
| Human proteome, n = 10000    |  20,652 |  13 MiB |         3.8% |         1.0% |    1.5% |     6.6% |     5.8% |        20.5% |     5.2% |   3.8% |    3.2% |

</details>

## Longer regions

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/length-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/length-light.png">
  <img src="results/figures/length-light.png" alt="Time and peak memory of one region of a chromosome as it grows from 100 to 1,000,000 bases" width="100%">
</picture>

A short region is all start-up. A long one shows how a tool moves bases: through a buffer, or by building the whole region in memory first.

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) |  SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | ------: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |       0.4 ms |       0.5 ms |  0.9 ms |   0.9 ms |   1.0 ms |   2.2 ms |           1.5 ms | 16.6 ms | 59.1 ms |
| Human genome, bases = 1000    |     194 | 2.9 GiB |       0.4 ms |       0.4 ms |  0.9 ms |   0.8 ms |   1.0 ms |   2.0 ms |           1.4 ms | 15.3 ms | 57.2 ms |
| Human genome, bases = 10000   |     194 | 2.9 GiB |       0.4 ms |       0.5 ms |  0.9 ms |   0.8 ms |   1.0 ms |   2.1 ms |           1.4 ms | 15.3 ms | 57.5 ms |
| Human genome, bases = 100000  |     194 | 2.9 GiB |       0.5 ms |       0.6 ms |  1.1 ms |   0.9 ms |   1.1 ms |   2.5 ms |           1.5 ms | 15.4 ms | 56.9 ms |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |       0.8 ms |       0.8 ms |  2.1 ms |   2.0 ms |   1.9 ms |   6.8 ms |           3.3 ms | 19.0 ms | 75.3 ms |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -------: | -------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB | 2.0 MiB |  2.0 MiB |  3.5 MiB |  5.9 MiB |          4.2 MiB | 18.0 MiB | 18.9 MiB |
| Human genome, bases = 1000    |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB | 2.0 MiB |  2.1 MiB |  3.5 MiB |  5.9 MiB |          4.2 MiB | 18.2 MiB | 18.9 MiB |
| Human genome, bases = 10000   |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB | 2.2 MiB |  2.1 MiB |  3.5 MiB |  5.9 MiB |          4.2 MiB | 18.2 MiB | 18.9 MiB |
| Human genome, bases = 100000  |     194 | 2.9 GiB |      1.0 MiB |      1.0 MiB | 2.4 MiB |  2.4 MiB |  3.5 MiB |  6.1 MiB |          4.2 MiB | 18.2 MiB | 18.9 MiB |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |      1.0 MiB |      1.0 MiB | 3.0 MiB |  3.2 MiB |  4.2 MiB |  7.6 MiB |          5.7 MiB | 20.7 MiB | 20.7 MiB |

Time as a multiple of z-fasta's:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |        1.00x |        1.14x |   2.23x |    2.06x |    2.45x |    5.15x |            3.53x |  39.7x |    141x |
| Human genome, bases = 1000    |     194 | 2.9 GiB |        1.00x |        1.10x |   2.20x |    2.04x |    2.40x |    4.98x |            3.46x |  37.3x |    140x |
| Human genome, bases = 10000   |     194 | 2.9 GiB |        1.00x |        1.13x |   2.11x |    1.95x |    2.29x |    4.88x |            3.22x |  35.3x |    133x |
| Human genome, bases = 100000  |     194 | 2.9 GiB |        1.00x |        1.10x |   2.04x |    1.78x |    2.04x |    4.63x |            2.82x |  28.9x |    107x |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |        1.00x |        1.05x |   2.76x |    2.63x |    2.55x |    8.97x |            4.42x |  25.2x |   99.9x |

Peak memory as a multiple of z-fasta's:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |        1.00x |        1.00x |   2.57x |    2.59x |    4.55x |    7.67x |            5.49x |  23.5x |   24.7x |
| Human genome, bases = 1000    |     194 | 2.9 GiB |        1.00x |        1.00x |   2.57x |    2.79x |    4.52x |    7.67x |            5.49x |  23.8x |   24.7x |
| Human genome, bases = 10000   |     194 | 2.9 GiB |        1.00x |        1.00x |   2.83x |    2.79x |    4.52x |    7.68x |            5.49x |  23.8x |   24.7x |
| Human genome, bases = 100000  |     194 | 2.9 GiB |        1.00x |        1.00x |   2.39x |    2.40x |    3.40x |    6.04x |            4.14x |  18.0x |   18.6x |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |        1.00x |        1.00x |   2.92x |    3.13x |    4.13x |    7.49x |            5.62x |  20.4x |   20.3x |

Page faults:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |           41 |           43 |      91 |      101 |      148 |      229 |              154 |  2,044 |   3,211 |
| Human genome, bases = 1000    |     194 | 2.9 GiB |           42 |           43 |      93 |      102 |      149 |      230 |              154 |  2,065 |   3,211 |
| Human genome, bases = 10000   |     194 | 2.9 GiB |           48 |           49 |      96 |      105 |      147 |      228 |              158 |  2,052 |   3,217 |
| Human genome, bases = 100000  |     194 | 2.9 GiB |           96 |           97 |     140 |      129 |      172 |      278 |              203 |  2,067 |   3,266 |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |          134 |          136 |     360 |      393 |      393 |      719 |              652 |  2,631 |   3,987 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |        12.4% |         7.3% |    6.0% |     2.3% |     3.3% |     2.2% |            13.0% |   3.6% |    4.2% |
| Human genome, bases = 1000    |     194 | 2.9 GiB |         2.9% |         3.3% |    2.8% |     6.9% |     3.1% |    20.8% |            10.1% |  15.3% |    2.2% |
| Human genome, bases = 10000   |     194 | 2.9 GiB |         1.5% |         8.4% |    3.5% |     6.0% |     2.7% |     3.0% |             4.5% |   2.2% |    4.0% |
| Human genome, bases = 100000  |     194 | 2.9 GiB |         1.4% |         2.0% |    2.5% |     2.9% |     1.8% |     2.5% |             1.5% |   1.0% |    7.0% |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |         1.5% |         2.7% |    1.5% |     3.7% |     2.9% |     1.7% |             0.9% |   4.0% |    2.5% |

</details>

## Whole records

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/record-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/record-light.png">
  <img src="results/figures/record-light.png" alt="Time and memory of the longest record of each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |  SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB |      18.0 ms |      18.5 ms |  253 ms |   211 ms |   224 ms |       1.83 s |           465 ms |  700 ms |  3.68 s |
| Human transcripts | 254,070 | 459 MiB |       0.6 ms |       5.7 ms | 71.0 ms |   279 ms |   271 ms |       181 ms |           563 ms |  419 ms |  1.12 s |
| Human proteome    |  20,652 |  13 MiB |       0.5 ms |       0.6 ms |  4.5 ms |   8.4 ms |   9.4 ms |       7.1 ms |          26.3 ms | 27.6 ms |  111 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       0.5 ms |       5.0 ms |  102 ms |   398 ms |   330 ms |       113 ms |           1.06 s |  701 ms |  2.42 s |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -------: | -----------: | ---------------: | -------: | -------: |
| Human genome      |     194 | 2.9 GiB |      1.0 MiB |      1.0 MiB |  239 MiB |  240 MiB |  240 MiB |      240 MiB |          487 MiB |  738 MiB |  501 MiB |
| Human transcripts | 254,070 | 459 MiB |      1.0 MiB |      1.0 MiB | 47.5 MiB | 95.7 MiB | 61.0 MiB |      3.4 MiB |          138 MiB |  133 MiB |  176 MiB |
| Human proteome    |  20,652 |  13 MiB |      0.8 MiB |      0.8 MiB |  3.7 MiB |  5.5 MiB |  5.5 MiB |      2.9 MiB |          9.0 MiB | 22.7 MiB | 28.7 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      0.8 MiB |      0.8 MiB | 50.5 MiB |  104 MiB | 73.5 MiB |      2.9 MiB |          148 MiB |  186 MiB |  309 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.03x |   14.1x |    11.7x |    12.5x |         102x |            25.9x |  39.0x |    205x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        9.91x |    123x |     481x |     468x |         313x |             972x |   724x |  1,928x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.39x |   9.89x |    18.3x |    20.4x |        15.5x |            57.2x |  59.9x |    241x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        10.8x |    221x |     865x |     717x |         246x |           2,305x | 1,525x |  5,260x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.00x |    236x |     236x |     237x |         237x |             479x |   727x |    494x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.00x |   46.7x |    94.3x |    60.0x |        3.32x |             136x |   131x |    173x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.00x |   4.84x |    7.23x |    7.13x |        3.77x |            11.7x |  29.7x |   37.4x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.00x |   65.9x |     136x |    95.9x |        3.77x |             193x |   244x |    404x |

Page faults:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |  SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB |          105 |          106 |  60,935 |   60,943 |   60,929 |       61,043 |          123,742 | 186,654 | 187,614 |
| Human transcripts | 254,070 | 459 MiB |          105 |          121 |  11,738 |   28,137 |   14,960 |          345 |           36,444 |  32,226 |  46,077 |
| Human proteome    |  20,652 |  13 MiB |           58 |           74 |     544 |    1,213 |      736 |          208 |            1,655 |   3,186 |   5,755 |
| Swiss-Prot        | 575,748 | 275 MiB |           58 |           74 |  12,477 |   33,863 |   18,140 |          208 |           44,381 |  46,663 |  83,155 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |         7.8% |         5.6% |   11.8% |     9.6% |     5.9% |         4.4% |            10.3% |   1.6% |    8.6% |
| Human transcripts | 254,070 | 459 MiB |         1.6% |         2.8% |    0.5% |     1.8% |     3.6% |         0.7% |             2.5% |   3.7% |    1.8% |
| Human proteome    |  20,652 |  13 MiB |         1.3% |         1.9% |    1.7% |     0.5% |     2.0% |         1.6% |             1.1% |   1.4% |    0.9% |
| Swiss-Prot        | 575,748 | 275 MiB |         0.9% |         2.0% |    0.6% |     1.9% |     5.9% |         1.2% |             1.9% |   3.0% |    1.8% |

</details>

The longest record is chromosome 1 in the genome and titin in the proteome. z-fasta copies a record through a fixed buffer. Tools that build the whole sequence in memory first pay for its length. A list of 1,000 records by name:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) |  SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ------: |
| Human transcripts | 254,070 | 459 MiB |       2.5 ms |       7.7 ms |  389 ms |   285 ms |   261 ms |       190 ms |  395 ms |
| Human proteome    |  20,652 |  13 MiB |       1.9 ms |       2.1 ms | 40.5 ms |  10.3 ms |  15.5 ms |       8.8 ms | 34.0 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       2.7 ms |       7.7 ms |  1.43 s |   420 ms |   373 ms |       125 ms |  761 ms |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | samtools | seqtk (part) |   SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -------: | -----------: | -------: |
| Human transcripts | 254,070 | 459 MiB |      1.3 MiB |      1.3 MiB | 46.9 MiB | 95.8 MiB | 60.6 MiB |      3.6 MiB |  137 MiB |
| Human proteome    |  20,652 |  13 MiB |      1.3 MiB |      1.0 MiB |  3.7 MiB |  5.5 MiB |  5.5 MiB |      2.9 MiB | 24.2 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      1.0 MiB |      1.0 MiB | 50.4 MiB |  104 MiB | 73.4 MiB |      2.9 MiB |  196 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        3.13x |    158x |     116x |     106x |        77.0x |   160x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.13x |   21.4x |    5.43x |    8.20x |        4.63x |  18.0x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        2.89x |    537x |     157x |     140x |        47.0x |   285x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.00x |   37.1x |    75.7x |    47.9x |        2.87x |   108x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        0.80x |   2.90x |    4.37x |    4.31x |        2.28x |  19.2x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.00x |   49.7x |     103x |    72.3x |        2.84x |   193x |

Page faults:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |          182 |          205 |  11,608 |   28,059 |   14,874 |          471 | 33,302 |
| Human proteome    |  20,652 |  13 MiB |          178 |          145 |     547 |    1,208 |      736 |          255 |  3,502 |
| Swiss-Prot        | 575,748 | 275 MiB |          123 |          142 |  12,478 |   33,854 |   18,139 |          255 | 49,803 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |         1.6% |         1.6% |    3.4% |     5.4% |     0.6% |         2.2% |   2.1% |
| Human proteome    |  20,652 |  13 MiB |         3.1% |         1.8% |    1.0% |     2.5% |     1.3% |         1.2% |   2.9% |
| Swiss-Prot        | 575,748 | 275 MiB |         0.8% |         2.8% |    1.4% |     1.8% |     2.6% |         3.1% |   2.0% |

</details>

SeqKit is asked with `faidx -l`, which keeps the order of the list.

## Long lists of names

Swiss-Prot has 575,748 records. Here 1,000 of them are asked for by name, then 100,000, then all, each time in the order of the file and shuffled:

| File                               | Records |    Size | z-fasta .zfi | z-fasta .fai | rust-bio | samtools | seqtk (part) | SeqKit |
| ---------------------------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -----------: | -----: |
| Swiss-Prot, list = 1000            | 575,748 | 275 MiB |       2.7 ms |      10.6 ms |   472 ms |   409 ms |       133 ms | 242 ms |
| Swiss-Prot, list = 1000-shuffled   | 575,748 | 275 MiB |       2.9 ms |       8.2 ms |   478 ms |   413 ms |       148 ms | 242 ms |
| Swiss-Prot, list = 100000          | 575,748 | 275 MiB |      56.5 ms |      79.2 ms |   560 ms |   445 ms |       344 ms | 278 ms |
| Swiss-Prot, list = 100000-shuffled | 575,748 | 275 MiB |       118 ms |       147 ms |   598 ms |   896 ms |       358 ms | 280 ms |
| Swiss-Prot, list = all             | 575,748 | 275 MiB |       177 ms |       216 ms |   1.13 s |   763 ms |       1.27 s | 492 ms |
| Swiss-Prot, list = all-shuffled    | 575,748 | 275 MiB |       668 ms |       839 ms |   1.57 s |   3.50 s |       1.42 s | 504 ms |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File                               | Records |    Size | z-fasta .zfi | z-fasta .fai | rust-bio | samtools | seqtk (part) |   SeqKit |
| ---------------------------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -----------: | -------: |
| Swiss-Prot, list = 1000            | 575,748 | 275 MiB |      1.0 MiB |      1.0 MiB |  104 MiB | 73.5 MiB |      2.9 MiB | 53.2 MiB |
| Swiss-Prot, list = 1000-shuffled   | 575,748 | 275 MiB |      1.0 MiB |      1.0 MiB |  104 MiB | 73.5 MiB |      2.9 MiB | 53.5 MiB |
| Swiss-Prot, list = 100000          | 575,748 | 275 MiB |      7.5 MiB |     12.0 MiB |  104 MiB | 73.5 MiB |     17.4 MiB | 62.7 MiB |
| Swiss-Prot, list = 100000-shuffled | 575,748 | 275 MiB |      7.5 MiB |     12.0 MiB |  104 MiB | 73.5 MiB |     17.5 MiB | 62.7 MiB |
| Swiss-Prot, list = all             | 575,748 | 275 MiB |      7.6 MiB |     38.9 MiB |  104 MiB | 73.5 MiB |     96.4 MiB | 80.5 MiB |
| Swiss-Prot, list = all-shuffled    | 575,748 | 275 MiB |      7.6 MiB |     38.7 MiB |  104 MiB | 73.5 MiB |     96.6 MiB | 82.0 MiB |

Time as a multiple of z-fasta's:

| File                               | Records |    Size | z-fasta .zfi | z-fasta .fai | rust-bio | samtools | seqtk (part) | SeqKit |
| ---------------------------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -----------: | -----: |
| Swiss-Prot, list = 1000            | 575,748 | 275 MiB |        1.00x |        3.85x |     172x |     149x |        48.4x |  88.1x |
| Swiss-Prot, list = 1000-shuffled   | 575,748 | 275 MiB |        1.00x |        2.81x |     163x |     141x |        50.3x |  82.4x |
| Swiss-Prot, list = 100000          | 575,748 | 275 MiB |        1.00x |        1.40x |    9.91x |    7.87x |        6.09x |  4.93x |
| Swiss-Prot, list = 100000-shuffled | 575,748 | 275 MiB |        1.00x |        1.24x |    5.05x |    7.58x |        3.02x |  2.37x |
| Swiss-Prot, list = all             | 575,748 | 275 MiB |        1.00x |        1.22x |    6.38x |    4.31x |        7.19x |  2.78x |
| Swiss-Prot, list = all-shuffled    | 575,748 | 275 MiB |        1.00x |        1.26x |    2.34x |    5.23x |        2.12x |  0.75x |

Peak memory as a multiple of z-fasta's:

| File                               | Records |    Size | z-fasta .zfi | z-fasta .fai | rust-bio | samtools | seqtk (part) | SeqKit |
| ---------------------------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -----------: | -----: |
| Swiss-Prot, list = 1000            | 575,748 | 275 MiB |        1.00x |        1.00x |     103x |    72.3x |        2.83x |  52.4x |
| Swiss-Prot, list = 1000-shuffled   | 575,748 | 275 MiB |        1.00x |        1.00x |     103x |    72.3x |        2.84x |  52.7x |
| Swiss-Prot, list = 100000          | 575,748 | 275 MiB |        1.00x |        1.60x |    13.9x |    9.80x |        2.32x |  8.37x |
| Swiss-Prot, list = 100000-shuffled | 575,748 | 275 MiB |        1.00x |        1.61x |    13.9x |    9.81x |        2.34x |  8.38x |
| Swiss-Prot, list = all             | 575,748 | 275 MiB |        1.00x |        5.15x |    13.8x |    9.71x |        12.7x |  10.6x |
| Swiss-Prot, list = all-shuffled    | 575,748 | 275 MiB |        1.00x |        5.11x |    13.8x |    9.71x |        12.8x |  10.8x |

Page faults:

| File                               | Records |    Size | z-fasta .zfi | z-fasta .fai | rust-bio | samtools | seqtk (part) | SeqKit |
| ---------------------------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -----------: | -----: |
| Swiss-Prot, list = 1000            | 575,748 | 275 MiB |          124 |          143 |   33,856 |   18,140 |          254 | 10,892 |
| Swiss-Prot, list = 1000-shuffled   | 575,748 | 275 MiB |          124 |          142 |   33,855 |   18,140 |          256 | 10,923 |
| Swiss-Prot, list = 100000          | 575,748 | 275 MiB |        2,436 |        3,482 |   33,867 |   18,151 |        4,077 | 13,294 |
| Swiss-Prot, list = 100000-shuffled | 575,748 | 275 MiB |        2,435 |        3,455 |   33,866 |   18,150 |        4,078 | 13,281 |
| Swiss-Prot, list = all             | 575,748 | 275 MiB |        3,301 |       11,310 |   33,866 |   18,149 |       24,359 | 17,926 |
| Swiss-Prot, list = all-shuffled    | 575,748 | 275 MiB |        3,299 |       11,253 |   33,866 |   18,149 |       24,359 | 18,269 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File                               | Records |    Size | z-fasta .zfi | z-fasta .fai | rust-bio | samtools | seqtk (part) | SeqKit |
| ---------------------------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -----------: | -----: |
| Swiss-Prot, list = 1000            | 575,748 | 275 MiB |         1.0% |         6.4% |     2.6% |     1.6% |         0.6% |   1.2% |
| Swiss-Prot, list = 1000-shuffled   | 575,748 | 275 MiB |         8.8% |         6.2% |     3.2% |     4.5% |         3.1% |   1.1% |
| Swiss-Prot, list = 100000          | 575,748 | 275 MiB |         1.5% |         2.2% |     2.2% |     5.9% |         4.0% |   1.1% |
| Swiss-Prot, list = 100000-shuffled | 575,748 | 275 MiB |         1.3% |         3.1% |     0.8% |     0.8% |         1.5% |   2.4% |
| Swiss-Prot, list = all             | 575,748 | 275 MiB |         0.7% |         1.1% |     1.6% |     1.8% |         1.7% |   0.2% |
| Swiss-Prot, list = all-shuffled    | 575,748 | 275 MiB |         2.2% |         3.2% |     1.8% |     2.4% |         1.9% |   1.0% |

</details>

z-fasta, rust-bio, and samtools write the records in the order of the list, so a shuffled one sends them back and forth through the file. SeqKit, here with `grep -f`, and seqtk read the whole file and write in its order, whatever the list says. Where that order will do, a shuffled list costs them nothing. noodles is not timed: it searches its index from the start for every name, and 100,000 names take it more than a minute.

## Reverse complement

1,000,000 bases from the middle of chromosome 1:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools |  SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ------: | ------: |
| Human genome |     194 | 2.9 GiB |       0.8 ms |       0.9 ms |  2.9 ms |   2.8 ms |   2.5 ms |       1.26 s |  12.6 ms | 23.2 ms | 81.4 ms |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools |   SeqKit |  pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -------: | -------: |
| Human genome |     194 | 2.9 GiB |      1.0 MiB |      1.0 MiB | 4.0 MiB |  3.9 MiB |  4.2 MiB |      241 MiB |  7.6 MiB | 20.7 MiB | 20.7 MiB |

Time as a multiple of z-fasta's:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome |     194 | 2.9 GiB |        1.00x |        1.03x |   3.48x |    3.33x |    3.06x |       1,516x |    15.2x |  28.0x |   98.1x |

Peak memory as a multiple of z-fasta's:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome |     194 | 2.9 GiB |        1.00x |        1.00x |   3.89x |    3.89x |    4.14x |         238x |    7.49x |  20.4x |   20.4x |

Page faults:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome |     194 | 2.9 GiB |          102 |          104 |     605 |      638 |      393 |       61,289 |      718 |  2,743 |   4,201 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome |     194 | 2.9 GiB |        11.3% |         4.3% |    3.2% |     6.0% |    11.8% |         2.8% |     2.2% |   2.4% |    7.8% |

</details>

What turning costs z-fasta, on the same bases: as they are, with `--complement-only`, with `--reverse-only`, and with both, `--rc`:

| File                           | Records |    Size | z-fasta .zfi | z-fasta .fai |
| ------------------------------ | ------: | ------: | -----------: | -----------: |
| Human genome, how = plain      |     194 | 2.9 GiB |       0.9 ms |       0.9 ms |
| Human genome, how = complement |     194 | 2.9 GiB |       1.8 ms |       1.8 ms |
| Human genome, how = reverse    |     194 | 2.9 GiB |       0.9 ms |       0.9 ms |
| Human genome, how = rc         |     194 | 2.9 GiB |       0.7 ms |       0.7 ms |

## With a `.fai` instead

The same region through each index. The bigger the index, the more a `.zfi` saves:

| File              |   Records | `.zfi` time | `.fai` time | `.zfi` memory | `.fai` memory |
| ----------------- | --------: | ----------: | ----------: | ------------: | ------------: |
| Human genome      |       194 |      0.4 ms |      0.4 ms |       0.8 MiB |       0.8 MiB |
| Human transcripts |   254,070 |      0.5 ms |      3.3 ms |       0.8 MiB |       0.8 MiB |
| Human proteome    |    20,652 |      0.5 ms |      0.6 ms |       0.8 MiB |       0.8 MiB |
| Swiss-Prot        |   575,748 |      0.4 ms |      3.1 ms |       0.8 MiB |       0.8 MiB |
| 100 MiB           |       100 |      0.4 ms |      0.4 ms |       0.8 MiB |       0.8 MiB |
| 1,000 records     |     1,000 |      0.4 ms |      0.5 ms |       0.8 MiB |       0.8 MiB |
| 10,000 records    |    10,000 |      0.4 ms |      0.5 ms |       0.8 MiB |       0.8 MiB |
| 100,000 records   |   100,000 |      0.5 ms |      1.0 ms |       0.8 MiB |       0.8 MiB |
| 1,000,000 records | 1,000,000 |      0.4 ms |      5.2 ms |       0.8 MiB |       0.8 MiB |

## Uneven lines

A file whose lines differ in width has no `.fai` at all. A `.zfi` keeps the place of each line, so `get` works on it as on any other. 100,000 records in 100 MiB, once in even lines and once in uneven ones, as one region and as 1,000:

| File                                    | Records |    Size | z-fasta .zfi |
| --------------------------------------- | ------: | ------: | -----------: |
| 100,000 records, n = 1                  | 100,000 | 100 MiB |       0.4 ms |
| 100,000 records, n = 1000               | 100,000 | 100 MiB |       3.0 ms |
| 100,000 records, uneven lines, n = 1    | 100,000 | 100 MiB |       0.6 ms |
| 100,000 records, uneven lines, n = 1000 | 100,000 | 100 MiB |       6.9 ms |

## From Zig

The [Zig package](https://github.com/eneskemalergin/z-fasta/wiki/Library) reads the same index with the same code. A program that keeps a reader open pays for starting only once; this one starts afresh for each list of regions, as the command does:

| File                         | Records |    Size | z-fasta .zfi | z-fasta package |
| ---------------------------- | ------: | ------: | -----------: | --------------: |
| Human genome, n = 1          |     194 | 2.9 GiB |       0.4 ms |          0.6 ms |
| Human genome, n = 1000       |     194 | 2.9 GiB |       2.3 ms |          2.3 ms |
| Human genome, n = 10000      |     194 | 2.9 GiB |      13.7 ms |         13.4 ms |
| Human transcripts, n = 1     | 254,070 | 459 MiB |       0.5 ms |          0.7 ms |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |       2.8 ms |          3.1 ms |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |      19.4 ms |         22.0 ms |

## Where z-fasta is not ahead

- `lists, Swiss-Prot, list=all-shuffled`: *SeqKit takes 0.75x z-fasta's time, 504 ms against 668 ms*

## Reproduce

```bash
bench/get/run.sh release             # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *5, 7, 11*
- `spread of z-fasta between runs`: *3.8% in the middle case, 15% at most (package, Human genome)*
- `load when batches started`: *5.65 to 14.81*

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `lookup`, one region of 50 bases:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi REGION*
  - `z-fasta .fai`: *z-fasta get FASTA REGION*
  - `noodles`: *noodles-adapter get FASTA REGION*
  - `rust-bio`: *rust-bio-adapter get FASTA REGION*
  - `samtools`: *samtools faidx FASTA REGION*
  - `bedtools`: *bedtools getfasta -fi FASTA -bed BED*
  - `SeqKit`: *seqkit faidx FASTA REGION*
  - `pyfaidx`: *faidx FASTA REGION*
  - `fastahack`: *fastahack -r DOTTED FASTA*
  - `seqtk`: *seqtk subseq FASTA BED*
- `requests`, many regions of 200 bases in one call:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi --bed BED*
  - `z-fasta .fai`: *z-fasta get FASTA --bed BED*
  - `noodles`: *noodles-adapter get FASTA --bed BED*
  - `rust-bio`: *rust-bio-adapter get FASTA --bed BED*
  - `samtools`: *samtools faidx -r REGIONS FASTA*
  - `bedtools`: *bedtools getfasta -fi FASTA -bed BED*
  - `SeqKit`: *seqkit faidx -l REGIONS FASTA*
  - `pyfaidx`: *faidx --bed BED FASTA*
  - `seqtk`: *seqtk subseq FASTA BED*
- `length`, one region of 100 to 1,000,000 bases:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi REGION*
  - `z-fasta .fai`: *z-fasta get FASTA REGION*
  - `noodles`: *noodles-adapter get FASTA REGION*
  - `rust-bio`: *rust-bio-adapter get FASTA REGION*
  - `samtools`: *samtools faidx FASTA REGION*
  - `bedtools`: *bedtools getfasta -fi FASTA -bed BED*
  - `SeqKit`: *seqkit faidx FASTA REGION*
  - `pyfaidx`: *faidx FASTA REGION*
  - `fastahack`: *fastahack -r DOTTED FASTA*
- `record`, the longest record, whole:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi REGION*
  - `z-fasta .fai`: *z-fasta get FASTA REGION*
  - `noodles`: *noodles-adapter get FASTA REGION*
  - `rust-bio`: *rust-bio-adapter get FASTA REGION*
  - `samtools`: *samtools faidx FASTA REGION*
  - `SeqKit`: *seqkit faidx FASTA REGION*
  - `pyfaidx`: *faidx FASTA REGION*
  - `fastahack`: *fastahack -r REGION FASTA*
  - `seqtk`: *seqtk subseq FASTA REGIONS*
- `names`, 1,000 whole records from a list of names:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi --names REGIONS*
  - `z-fasta .fai`: *z-fasta get FASTA --names REGIONS*
  - `noodles`: *noodles-adapter get FASTA --names REGIONS*
  - `rust-bio`: *rust-bio-adapter get FASTA --names REGIONS*
  - `samtools`: *samtools faidx -r REGIONS FASTA*
  - `SeqKit`: *seqkit faidx -l REGIONS FASTA*
  - `seqtk`: *seqtk subseq FASTA REGIONS*
- `lists`, 1,000 whole records by name, 100,000, or all, in the order of the file or shuffled:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi --names REGIONS*
  - `z-fasta .fai`: *z-fasta get FASTA --names REGIONS*
  - `rust-bio`: *rust-bio-adapter get FASTA --names REGIONS*
  - `samtools`: *samtools faidx -r REGIONS FASTA*
  - `SeqKit`: *seqkit grep -f REGIONS FASTA*
  - `seqtk`: *seqtk subseq FASTA REGIONS*
- `rc`, the reverse complement of 1,000,000 bases:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi REGION --rc*
  - `z-fasta .fai`: *z-fasta get FASTA REGION --rc*
  - `noodles`: *noodles-adapter get FASTA REGION --rc*
  - `rust-bio`: *rust-bio-adapter get FASTA REGION --rc*
  - `samtools`: *samtools faidx -i FASTA REGION*
  - `bedtools`: *bedtools getfasta -s -fi FASTA -bed BED*
  - `SeqKit`: *seqkit faidx FASTA BACKWARD*
  - `pyfaidx`: *faidx --complement --reverse FASTA REGION*
  - `seqtk`: *seqtk subseq -s FASTA BED*
- `turn`, 1,000,000 bases as they are, complemented, reversed, or both:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi REGION FLAG*
  - `z-fasta .fai`: *z-fasta get FASTA REGION FLAG*
- `uneven`, regions from the same sequence in even and in uneven lines:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi --bed BED*
- `package`, many regions through the Zig package:
  - `z-fasta .zfi`: *z-fasta get FASTA.zfi --bed BED*
  - `z-fasta package`: *z-fasta-library FASTA.zfi REGIONS*

</details>

<details><summary>Hardware counters (one region of 50 bases, geometric means over the real files)</summary>

| Tool         | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| ------------ | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta .zfi |              0.0 |      0.28 |              2.2 |               0.6 |          43 |
| z-fasta .fai |              2.5 |      1.92 |              4.2 |               2.9 |          54 |
| noodles      |             56.7 |      2.23 |             35.1 |             109.1 |       1,633 |
| rust-bio     |            109.4 |      1.60 |            591.2 |             163.6 |       3,283 |
| samtools     |            126.5 |      1.63 |            464.0 |             265.6 |       2,328 |
| seqtk        |            944.4 |      2.55 |            970.3 |           1,415.1 |         984 |
| bedtools     |            265.8 |      1.29 |          2,011.9 |             843.0 |       6,122 |
| fastahack    |            291.7 |      1.28 |          1,954.5 |             673.5 |       4,490 |
| SeqKit       |            462.8 |      1.46 |          2,597.9 |             598.6 |       9,920 |
| pyfaidx      |          2,069.8 |      1.52 |         14,425.8 |           3,608.9 |      16,302 |

</details>
