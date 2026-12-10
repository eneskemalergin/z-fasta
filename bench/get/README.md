<!-- markdownlint-disable MD013 MD033 MD041 -->

# Extracting sequence

> <sub>`z-fasta get` against 8 other tools that pull regions and records out of a FASTA by name. This page is written by `bench/get/run.sh report` from its last measurements.</sub>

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

An index is built once and then used for every lookup, so what a lookup costs is what decides how a pipeline feels. The other indexed tools read the whole `.fai` each time they start. A `.zfi` is laid out so that z-fasta can go straight to the record it was asked for.

## Findings

- **One region:** with a `.zfi`, z-fasta takes 0.4 ms to 0.5 ms on every file here, from 100 records to 1,000,000. The fastest other tool is noodles at 2.43x its time on the human genome, with 194 records, and noodles at 434x in the generated file with 1,000,000.
- **With a `.fai`:** z-fasta reads it only as far as the name it needs, so its time depends on the file: 0.4 ms to 9.0 ms.
- **Many regions:** 10,000 regions of the human transcripts take 24.8 ms in one call; the fastest other tool is rust-bio at 14.3x. After the start, a region costs the same with either index.
- **A whole chromosome:** chromosome 1, 249 million bases, takes 25.8 ms and 0.8 MiB of memory. samtools takes 265 ms and 240 MiB.
- **Memory:** 0.6 MiB for one region, on every file and with either index.
- **Bad requests:** z-fasta refuses every request it cannot answer. Several tools print something and exit 0; the [matrix below](#right-answers) shows which.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each tool relative to z-fasta, for one region and for many" width="100%">
</picture>

## Compared tools

| Tool         | Version | Region | Many regions | Records by name | Reverse complement | Uneven lines |
| ------------ | ------- | ------ | ------------ | --------------- | ------------------ | ------------ |
| z-fasta .zfi | 0.4.2   | yes    | yes          | yes             | yes                | yes          |
| z-fasta .fai | 0.4.2   | yes    | yes          | yes             | yes                | -            |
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

The expected bases are cut from each FASTA by a separate program that uses none of these tools, and compared with what each tool prints, headers and line widths aside; from z-fasta they have to be exactly what samtools prints. Another 3960 random commands cover every source of regions, every transform, open ranges, annotation, seven line layouts, and both index formats, and the package's `RecordReader` gave every record of three files as `get` does. The matrix holds small requests where tools part ways: names and ranges that do not exist, indexes that are damaged or out of date.

z-fasta was right on all 98 jobs timed here. So was every other tool on every file it was timed on.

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
| Human genome      |     194 | 2.9 GiB |       0.5 ms |       0.5 ms |  1.3 ms |   1.3 ms |   1.6 ms |       1.75 s |   2.8 ms |           2.3 ms | 21.6 ms | 92.1 ms |
| Human transcripts | 254,070 | 459 MiB |       0.4 ms |       5.3 ms | 83.2 ms |   389 ms |   334 ms |       234 ms |   682 ms |           815 ms |  475 ms |  1.50 s |
| Human proteome    |  20,652 |  13 MiB |       0.5 ms |       0.7 ms |  5.3 ms |  10.3 ms |  11.1 ms |       7.7 ms |  25.2 ms |          32.7 ms | 32.2 ms |  135 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       0.5 ms |       5.2 ms |  115 ms |   489 ms |   413 ms |       140 ms |   1.20 s |           1.30 s |  874 ms |  2.79 s |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -------: | -----------: | -------: | ---------------: | -------: | -------: |
| Human genome      |     194 | 2.9 GiB |      0.6 MiB |      0.6 MiB |  2.2 MiB |  2.2 MiB |  3.5 MiB |      240 MiB |  5.8 MiB |          4.2 MiB | 19.3 MiB | 18.9 MiB |
| Human transcripts | 254,070 | 459 MiB |      0.6 MiB |      0.6 MiB | 47.0 MiB | 95.8 MiB | 60.6 MiB |      3.4 MiB |  189 MiB |          137 MiB |  132 MiB |  176 MiB |
| Human proteome    |  20,652 |  13 MiB |      0.6 MiB |      0.6 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB |          9.0 MiB | 23.6 MiB | 28.6 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      0.6 MiB |      0.6 MiB | 50.5 MiB |  104 MiB | 73.5 MiB |      2.9 MiB |  204 MiB |          148 MiB |  193 MiB |  309 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        0.92x |   2.43x |    2.48x |    3.06x |       3,281x |    5.33x |            4.29x |  40.5x |    173x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        11.9x |    188x |     879x |     755x |         529x |   1,539x |           1,841x | 1,072x |  3,391x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.49x |   11.7x |    22.7x |    24.6x |        17.0x |    55.7x |            72.3x |  71.2x |    299x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        11.3x |    249x |   1,064x |     897x |         304x |   2,612x |           2,815x | 1,900x |  6,057x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.00x |   3.76x |    3.79x |    6.05x |         416x |    10.0x |            7.28x |  33.4x |   32.7x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.00x |   81.2x |     166x |     105x |        5.89x |     327x |             237x |   228x |    304x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.00x |   6.41x |    9.15x |    9.44x |        5.04x |    22.1x |            15.6x |  40.7x |   49.5x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.00x |   87.3x |     180x |     127x |        5.04x |     352x |             256x |   334x |    535x |

Page faults:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |           35 |           37 |      92 |      101 |      146 |       61,043 |      228 |              152 |  2,052 |   3,210 |
| Human transcripts | 254,070 | 459 MiB |           35 |           53 |  11,591 |   28,050 |   14,874 |          347 |   49,022 |           36,272 | 31,501 |  46,042 |
| Human proteome    |  20,652 |  13 MiB |           35 |           52 |     533 |    1,201 |      736 |          209 |    2,153 |            1,639 |  3,201 |   5,744 |
| Swiss-Prot        | 575,748 | 275 MiB |           34 |           53 |  12,466 |   33,852 |   18,140 |          208 |   58,097 |           44,363 | 47,884 |  83,147 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |         3.8% |        11.7% |    1.3% |    14.2% |     7.1% |         2.8% |     7.8% |            10.4% |   9.2% |    9.7% |
| Human transcripts | 254,070 | 459 MiB |        15.0% |         3.9% |    1.8% |     7.8% |    13.3% |        17.6% |     3.2% |             3.1% |  22.2% |   10.4% |
| Human proteome    |  20,652 |  13 MiB |         2.9% |         1.0% |    0.2% |     2.1% |     0.6% |         1.9% |     2.8% |             3.0% |   1.0% |    0.9% |
| Swiss-Prot        | 575,748 | 275 MiB |         3.6% |         0.6% |    2.7% |     4.8% |    10.5% |         1.8% |     2.9% |            11.1% |   7.0% |    2.3% |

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
| z-fasta .zfi |                     0.5 ms |   1.31 us |                          0.5 ms |   2.44 us |                       0.6 ms |   1.71 us |
| z-fasta .fai |                     0.5 ms |   1.30 us |                          8.0 ms |   2.44 us |                       0.8 ms |   1.74 us |
| noodles      |                     1.0 ms |   2.43 us |                         80.3 ms | 486.64 us |                       7.6 ms |  47.63 us |
| rust-bio     |                     0.9 ms |   2.03 us |                          309 ms |   4.54 us |                      14.7 ms |   2.16 us |
| samtools     |                     1.1 ms |   6.35 us |                          301 ms |   9.30 us |                      16.1 ms |   6.87 us |
| seqtk        |                     1.36 s |     ~0 us |                          221 ms |   4.60 us |                      10.6 ms |   1.71 us |
| bedtools     |                     2.2 ms |   8.36 us |                          648 ms |  17.22 us |                      37.1 ms |  10.15 us |
| SeqKit       |                    16.6 ms |   3.73 us |                          429 ms |  24.82 us |                      47.4 ms |   3.71 us |
| pyfaidx      |                    61.5 ms |  54.14 us |                          1.21 s |  85.81 us |                       190 ms |  57.48 us |

<details><summary>The time of every point</summary>

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools |  SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ------: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |       0.5 ms |       0.5 ms |  1.0 ms |   0.9 ms |   1.1 ms |       1.36 s |   2.2 ms | 16.6 ms | 61.5 ms |
| Human genome, n = 10         |     194 | 2.9 GiB |       0.6 ms |       0.6 ms |  1.2 ms |   1.2 ms |   1.7 ms |       1.77 s |   2.4 ms | 22.0 ms | 79.7 ms |
| Human genome, n = 100        |     194 | 2.9 GiB |       0.7 ms |       0.7 ms |  1.3 ms |   1.2 ms |   1.7 ms |       1.37 s |   3.1 ms | 17.0 ms | 68.5 ms |
| Human genome, n = 1000       |     194 | 2.9 GiB |       2.0 ms |       2.0 ms |  3.6 ms |   3.2 ms |   7.5 ms |       1.40 s |  11.0 ms | 20.2 ms |  118 ms |
| Human genome, n = 10000      |     194 | 2.9 GiB |      13.5 ms |      13.5 ms | 25.3 ms |  21.3 ms |  64.5 ms |       1.35 s |  85.8 ms | 53.9 ms |  603 ms |
| Human transcripts, n = 1     | 254,070 | 459 MiB |       0.5 ms |       8.0 ms | 80.3 ms |   309 ms |   301 ms |       221 ms |   648 ms |  429 ms |  1.21 s |
| Human transcripts, n = 10    | 254,070 | 459 MiB |       0.5 ms |       8.6 ms | 90.5 ms |   349 ms |   308 ms |       241 ms |   686 ms |  484 ms |  1.35 s |
| Human transcripts, n = 100   | 254,070 | 459 MiB |       1.0 ms |       9.0 ms |  130 ms |   339 ms |   311 ms |       229 ms |   670 ms |  502 ms |  1.39 s |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |       3.5 ms |      10.7 ms |  423 ms |   306 ms |   302 ms |       224 ms |   645 ms |  440 ms |  1.35 s |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |      24.8 ms |      32.3 ms |  4.95 s |   354 ms |   394 ms |       267 ms |   820 ms |  677 ms |  2.07 s |
| Human proteome, n = 1        |  20,652 |  13 MiB |       0.6 ms |       0.8 ms |  7.6 ms |  14.7 ms |  16.1 ms |      10.6 ms |  37.1 ms | 47.4 ms |  190 ms |
| Human proteome, n = 10       |  20,652 |  13 MiB |       0.7 ms |       1.2 ms |  8.3 ms |  15.6 ms |  16.3 ms |      11.0 ms |  38.5 ms | 48.8 ms |  196 ms |
| Human proteome, n = 100      |  20,652 |  13 MiB |       1.1 ms |       1.4 ms | 13.1 ms |  15.8 ms |  17.5 ms |      11.1 ms |  38.9 ms | 49.2 ms |  206 ms |
| Human proteome, n = 1000     |  20,652 |  13 MiB |       2.4 ms |       2.6 ms | 48.7 ms |  15.1 ms |  18.7 ms |      10.2 ms |  41.8 ms | 39.6 ms |  208 ms |
| Human proteome, n = 10000    |  20,652 |  13 MiB |      17.7 ms |      18.2 ms |  484 ms |  36.3 ms |  84.7 ms |      27.7 ms |   139 ms | 84.5 ms |  765 ms |

</details>

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | samtools | seqtk (part) | bedtools |   SeqKit |  pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -------: | -----------: | -------: | -------: | -------: |
| Human genome, n = 1          |     194 | 2.9 GiB |      0.6 MiB |      0.6 MiB |  2.2 MiB |  2.2 MiB |  3.4 MiB |      240 MiB |  5.9 MiB | 19.3 MiB | 18.9 MiB |
| Human genome, n = 10         |     194 | 2.9 GiB |      0.6 MiB |      0.6 MiB |  2.2 MiB |  2.2 MiB |  3.5 MiB |      240 MiB |  5.9 MiB | 19.4 MiB | 18.9 MiB |
| Human genome, n = 100        |     194 | 2.9 GiB |      0.6 MiB |      0.6 MiB |  2.2 MiB |  2.0 MiB |  3.4 MiB |      240 MiB |  5.9 MiB | 19.6 MiB | 18.9 MiB |
| Human genome, n = 1000       |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB |  2.2 MiB |  2.1 MiB |  3.5 MiB |      241 MiB |  5.9 MiB | 19.6 MiB | 19.2 MiB |
| Human genome, n = 10000      |     194 | 2.9 GiB |      1.3 MiB |      1.1 MiB |  2.2 MiB |  2.0 MiB |  3.5 MiB |      241 MiB |  5.9 MiB | 21.5 MiB | 19.2 MiB |
| Human transcripts, n = 1     | 254,070 | 459 MiB |      0.6 MiB |      0.6 MiB | 46.9 MiB | 95.8 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |  130 MiB |  176 MiB |
| Human transcripts, n = 10    | 254,070 | 459 MiB |      0.6 MiB |      0.6 MiB | 46.9 MiB | 95.8 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |  132 MiB |  176 MiB |
| Human transcripts, n = 100   | 254,070 | 459 MiB |      0.6 MiB |      0.6 MiB | 47.0 MiB | 95.7 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |  132 MiB |  176 MiB |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |      1.1 MiB |      1.1 MiB | 46.9 MiB | 95.7 MiB | 60.7 MiB |      3.6 MiB |  189 MiB |  133 MiB |  176 MiB |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |      2.3 MiB |      3.8 MiB | 46.9 MiB | 95.8 MiB | 60.7 MiB |      5.9 MiB |  189 MiB |  140 MiB |  176 MiB |
| Human proteome, n = 1        |  20,652 |  13 MiB |      0.6 MiB |      0.6 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 23.8 MiB | 28.9 MiB |
| Human proteome, n = 10       |  20,652 |  13 MiB |      0.6 MiB |      0.6 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.7 MiB | 24.0 MiB | 28.9 MiB |
| Human proteome, n = 100      |  20,652 |  13 MiB |      0.6 MiB |      0.6 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 24.2 MiB | 28.9 MiB |
| Human proteome, n = 1000     |  20,652 |  13 MiB |      1.1 MiB |      0.8 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 24.5 MiB | 28.9 MiB |
| Human proteome, n = 10000    |  20,652 |  13 MiB |      1.8 MiB |      2.6 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      4.2 MiB | 12.8 MiB | 27.2 MiB | 28.9 MiB |

Time as a multiple of z-fasta's:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |        1.00x |        1.02x |   2.09x |    1.96x |    2.27x |       2,853x |    4.57x |  34.8x |    129x |
| Human genome, n = 10         |     194 | 2.9 GiB |        1.00x |        1.02x |   2.02x |    2.01x |    2.82x |       2,982x |    4.09x |  37.0x |    134x |
| Human genome, n = 100        |     194 | 2.9 GiB |        1.00x |        1.04x |   1.91x |    1.77x |    2.60x |       2,071x |    4.75x |  25.8x |    104x |
| Human genome, n = 1000       |     194 | 2.9 GiB |        1.00x |        1.02x |   1.81x |    1.61x |    3.76x |         701x |    5.49x |  10.1x |   59.3x |
| Human genome, n = 10000      |     194 | 2.9 GiB |        1.00x |        1.00x |   1.87x |    1.57x |    4.77x |         100x |    6.34x |  3.99x |   44.5x |
| Human transcripts, n = 1     | 254,070 | 459 MiB |        1.00x |        16.6x |    168x |     646x |     629x |         462x |   1,355x |   897x |  2,537x |
| Human transcripts, n = 10    | 254,070 | 459 MiB |        1.00x |        16.7x |    176x |     677x |     598x |         467x |   1,332x |   941x |  2,614x |
| Human transcripts, n = 100   | 254,070 | 459 MiB |        1.00x |        9.36x |    135x |     352x |     323x |         238x |     696x |   521x |  1,445x |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |        1.00x |        3.04x |    120x |    86.6x |    85.4x |        63.5x |     183x |   124x |    382x |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |        1.00x |        1.30x |    199x |    14.3x |    15.9x |        10.7x |    33.0x |  27.3x |   83.4x |
| Human proteome, n = 1        |  20,652 |  13 MiB |        1.00x |        1.36x |   12.5x |    24.2x |    26.4x |        17.4x |    60.8x |  77.8x |    312x |
| Human proteome, n = 10       |  20,652 |  13 MiB |        1.00x |        1.74x |   12.0x |    22.5x |    23.5x |        15.9x |    55.5x |  70.2x |    282x |
| Human proteome, n = 100      |  20,652 |  13 MiB |        1.00x |        1.33x |   12.1x |    14.6x |    16.1x |        10.3x |    36.0x |  45.5x |    190x |
| Human proteome, n = 1000     |  20,652 |  13 MiB |        1.00x |        1.09x |   20.6x |    6.38x |    7.89x |        4.31x |    17.7x |  16.7x |   87.9x |
| Human proteome, n = 10000    |  20,652 |  13 MiB |        1.00x |        1.03x |   27.3x |    2.05x |    4.79x |        1.57x |    7.83x |  4.77x |   43.2x |

Peak memory as a multiple of z-fasta's:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |        1.00x |        1.03x |   3.78x |    3.78x |    5.87x |         416x |    10.2x |  33.4x |   32.7x |
| Human genome, n = 10         |     194 | 2.9 GiB |        1.00x |        1.03x |   3.75x |    3.82x |    6.05x |         416x |    10.1x |  33.6x |   32.7x |
| Human genome, n = 100        |     194 | 2.9 GiB |        1.00x |        1.03x |   3.75x |    3.41x |    5.87x |         416x |    10.1x |  33.8x |   32.7x |
| Human genome, n = 1000       |     194 | 2.9 GiB |        1.00x |        1.02x |   2.70x |    2.58x |    4.17x |         291x |    7.11x |  23.6x |   23.1x |
| Human genome, n = 10000      |     194 | 2.9 GiB |        1.00x |        0.81x |   1.66x |    1.49x |    2.60x |         181x |    4.43x |  16.2x |   14.4x |
| Human transcripts, n = 1     | 254,070 | 459 MiB |        1.00x |        1.03x |   81.2x |     166x |     105x |        5.87x |     327x |   225x |    304x |
| Human transcripts, n = 10    | 254,070 | 459 MiB |        1.00x |        1.03x |   81.2x |     166x |     105x |        5.91x |     327x |   229x |    304x |
| Human transcripts, n = 100   | 254,070 | 459 MiB |        1.00x |        1.03x |   81.2x |     166x |     105x |        5.88x |     327x |   229x |    304x |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |        1.00x |        1.00x |   43.5x |    88.8x |    56.3x |        3.38x |     175x |   123x |    163x |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |        1.00x |        1.64x |   20.2x |    41.1x |    26.1x |        2.54x |    81.1x |  60.0x |   75.6x |
| Human proteome, n = 1        |  20,652 |  13 MiB |        1.00x |        1.03x |   6.43x |    9.09x |    9.44x |        5.04x |    22.1x |  41.2x |   50.0x |
| Human proteome, n = 10       |  20,652 |  13 MiB |        1.00x |        1.03x |   6.35x |    9.18x |    9.44x |        5.03x |    22.0x |  41.5x |   50.0x |
| Human proteome, n = 100      |  20,652 |  13 MiB |        1.00x |        1.03x |   6.43x |    9.18x |    9.44x |        5.04x |    22.1x |  41.9x |   50.1x |
| Human proteome, n = 1000     |  20,652 |  13 MiB |        1.00x |        0.78x |   3.43x |    4.95x |    5.06x |        2.70x |    11.8x |  22.7x |   26.8x |
| Human proteome, n = 10000    |  20,652 |  13 MiB |        1.00x |        1.41x |   2.02x |    2.90x |    3.00x |        2.28x |    6.99x |  14.9x |   15.8x |

Page faults:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |           38 |           43 |      93 |      102 |      147 |       61,044 |      228 |  2,054 |   3,169 |
| Human genome, n = 10         |     194 | 2.9 GiB |           38 |           45 |      93 |      102 |      147 |       61,045 |      228 |  1,991 |   3,171 |
| Human genome, n = 100        |     194 | 2.9 GiB |           48 |           53 |     101 |      103 |      147 |       61,043 |      229 |  2,064 |   3,245 |
| Human genome, n = 1000       |     194 | 2.9 GiB |          104 |          104 |     112 |      103 |      148 |       61,117 |      229 |  2,090 |   3,270 |
| Human genome, n = 10000      |     194 | 2.9 GiB |          298 |          209 |     111 |      102 |      147 |       61,227 |      229 |  2,532 |   3,270 |
| Human transcripts, n = 1     | 254,070 | 459 MiB |           38 |           58 |  11,592 |   28,051 |   14,874 |          348 |   49,022 | 31,063 |  46,066 |
| Human transcripts, n = 10    | 254,070 | 459 MiB |           39 |           61 |  11,594 |   28,053 |   14,874 |          347 |   49,023 | 31,934 |  46,069 |
| Human transcripts, n = 100   | 254,070 | 459 MiB |           58 |           77 |  11,604 |   28,056 |   14,874 |          359 |   49,023 | 31,938 |  46,077 |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |          176 |          228 |  11,613 |   28,058 |   14,874 |          475 |   49,023 | 31,701 |  46,100 |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |          559 |          996 |  11,612 |   28,059 |   14,875 |        1,061 |   49,023 | 34,004 |  46,100 |
| Human proteome, n = 1        |  20,652 |  13 MiB |           38 |           58 |     534 |    1,202 |      735 |          209 |    2,153 |  3,239 |   5,770 |
| Human proteome, n = 10       |  20,652 |  13 MiB |           38 |           60 |     536 |    1,203 |      735 |          209 |    2,154 |  3,229 |   5,770 |
| Human proteome, n = 100      |  20,652 |  13 MiB |           60 |           69 |     543 |    1,205 |      735 |          206 |    2,154 |  3,284 |   5,778 |
| Human proteome, n = 1000     |  20,652 |  13 MiB |          186 |          151 |     553 |    1,205 |      735 |          259 |    2,154 |  3,404 |   5,801 |
| Human proteome, n = 10000    |  20,652 |  13 MiB |          454 |          623 |     553 |    1,204 |      735 |          590 |    2,154 |  4,009 |   5,801 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File                         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |         1.5% |         2.6% |    0.4% |     0.4% |     0.9% |         0.3% |     2.0% |   0.6% |    0.1% |
| Human genome, n = 10         |     194 | 2.9 GiB |        11.6% |        14.5% |   19.0% |    12.6% |     2.0% |         9.7% |    21.0% |  17.8% |   21.3% |
| Human genome, n = 100        |     194 | 2.9 GiB |         0.6% |         1.6% |    2.3% |     3.6% |     1.3% |         0.5% |     2.7% |   0.9% |    0.1% |
| Human genome, n = 1000       |     194 | 2.9 GiB |         0.5% |         5.6% |    0.6% |     1.3% |     6.5% |         0.5% |     3.7% |   1.7% |    2.1% |
| Human genome, n = 10000      |     194 | 2.9 GiB |         0.4% |         0.4% |    0.6% |     1.6% |     1.2% |         0.5% |     2.1% |   1.5% |    0.5% |
| Human transcripts, n = 1     | 254,070 | 459 MiB |         1.4% |         0.8% |    0.9% |     0.1% |     1.0% |         1.4% |     0.9% |   3.2% |    2.4% |
| Human transcripts, n = 10    | 254,070 | 459 MiB |         1.8% |         0.7% |    1.2% |     4.3% |     2.7% |         5.1% |     0.4% |   4.1% |    2.4% |
| Human transcripts, n = 100   | 254,070 | 459 MiB |         1.2% |         1.5% |   11.1% |     3.4% |     3.8% |         2.6% |     2.1% |   3.8% |    4.6% |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |         4.8% |        11.4% |   13.7% |     2.1% |     2.9% |         1.7% |     3.6% |  10.2% |    8.0% |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |         1.6% |         4.9% |    4.7% |     0.9% |     1.3% |         6.2% |     1.6% |   6.8% |    1.0% |
| Human proteome, n = 1        |  20,652 |  13 MiB |         2.5% |         1.6% |    0.8% |     0.2% |     1.2% |         0.7% |     1.4% |   3.9% |    1.8% |
| Human proteome, n = 10       |  20,652 |  13 MiB |         1.0% |         1.0% |    1.8% |     1.3% |     0.8% |         0.8% |     3.5% |   1.3% |    0.8% |
| Human proteome, n = 100      |  20,652 |  13 MiB |         1.9% |         1.9% |    0.7% |     0.3% |     2.2% |         0.6% |     2.8% |   1.2% |    1.6% |
| Human proteome, n = 1000     |  20,652 |  13 MiB |         1.4% |         1.9% |    4.6% |    13.5% |     5.7% |         4.5% |     5.7% |  11.9% |    1.8% |
| Human proteome, n = 10000    |  20,652 |  13 MiB |         9.6% |         7.8% |    9.0% |     5.7% |     4.0% |        14.0% |     3.5% |   7.2% |    4.4% |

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
| Human genome, bases = 100     |     194 | 2.9 GiB |       0.5 ms |       0.5 ms |  1.3 ms |   1.2 ms |   1.4 ms |   2.8 ms |           2.2 ms | 23.0 ms | 83.3 ms |
| Human genome, bases = 1000    |     194 | 2.9 GiB |       0.5 ms |       0.6 ms |  1.3 ms |   1.2 ms |   1.5 ms |   2.9 ms |           2.3 ms | 23.1 ms | 83.8 ms |
| Human genome, bases = 10000   |     194 | 2.9 GiB |       0.5 ms |       0.6 ms |  1.3 ms |   1.2 ms |   1.4 ms |   2.8 ms |           2.0 ms | 22.6 ms | 81.6 ms |
| Human genome, bases = 100000  |     194 | 2.9 GiB |       0.7 ms |       0.7 ms |  1.5 ms |   1.3 ms |   1.5 ms |   3.3 ms |           2.2 ms | 22.5 ms | 82.0 ms |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |       1.0 ms |       1.0 ms |  2.9 ms |   2.6 ms |   2.6 ms |   9.3 ms |           4.2 ms | 26.5 ms |  103 ms |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -------: | -------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |      0.6 MiB |      0.6 MiB | 2.0 MiB |  2.2 MiB |  3.5 MiB |  5.8 MiB |          4.2 MiB | 19.3 MiB | 18.9 MiB |
| Human genome, bases = 1000    |     194 | 2.9 GiB |      0.6 MiB |      0.6 MiB | 1.9 MiB |  2.2 MiB |  3.5 MiB |  5.9 MiB |          4.2 MiB | 19.1 MiB | 18.9 MiB |
| Human genome, bases = 10000   |     194 | 2.9 GiB |      0.6 MiB |      0.6 MiB | 2.0 MiB |  2.2 MiB |  3.5 MiB |  5.9 MiB |          4.2 MiB | 19.3 MiB | 18.9 MiB |
| Human genome, bases = 100000  |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB | 2.2 MiB |  2.4 MiB |  3.5 MiB |  6.1 MiB |          4.3 MiB | 19.3 MiB | 18.9 MiB |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB | 2.9 MiB |  3.2 MiB |  4.2 MiB |  7.5 MiB |          5.7 MiB | 21.6 MiB | 20.6 MiB |

Time as a multiple of z-fasta's:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |        1.00x |        1.03x |   2.39x |    2.33x |    2.70x |    5.32x |            4.14x |  44.1x |    159x |
| Human genome, bases = 1000    |     194 | 2.9 GiB |        1.00x |        1.08x |   2.38x |    2.31x |    2.76x |    5.44x |            4.45x |  43.7x |    159x |
| Human genome, bases = 10000   |     194 | 2.9 GiB |        1.00x |        1.10x |   2.41x |    2.29x |    2.61x |    5.32x |            3.84x |  42.8x |    155x |
| Human genome, bases = 100000  |     194 | 2.9 GiB |        1.00x |        1.07x |   2.19x |    1.96x |    2.18x |    4.96x |            3.34x |  33.5x |    122x |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |        1.00x |        1.03x |   2.97x |    2.72x |    2.69x |    9.60x |            4.37x |  27.4x |    107x |

Peak memory as a multiple of z-fasta's:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |        1.00x |        1.00x |   3.43x |    3.85x |    5.98x |    10.1x |            7.28x |  33.4x |   32.7x |
| Human genome, bases = 1000    |     194 | 2.9 GiB |        1.00x |        1.00x |   3.36x |    3.73x |    5.98x |    10.1x |            7.28x |  33.0x |   32.7x |
| Human genome, bases = 10000   |     194 | 2.9 GiB |        1.00x |        1.00x |   3.38x |    3.84x |    5.98x |    10.2x |            7.28x |  33.4x |   32.7x |
| Human genome, bases = 100000  |     194 | 2.9 GiB |        1.00x |        1.00x |   2.68x |    2.94x |    4.25x |    7.40x |            5.14x |  23.3x |   22.8x |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |        1.00x |        1.00x |   3.55x |    3.84x |    5.08x |    9.00x |            6.89x |  26.0x |   24.9x |

Page faults:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |           34 |           37 |      92 |      100 |      147 |      228 |              154 |  2,042 |   3,211 |
| Human genome, bases = 1000    |     194 | 2.9 GiB |           35 |           37 |      92 |      100 |      147 |      228 |              154 |  1,989 |   3,212 |
| Human genome, bases = 10000   |     194 | 2.9 GiB |           40 |           44 |      95 |      105 |      148 |      229 |              158 |  2,049 |   3,216 |
| Human genome, bases = 100000  |     194 | 2.9 GiB |           88 |           91 |     141 |      128 |      170 |      277 |              202 |  2,049 |   3,265 |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |          127 |          130 |     360 |      391 |      392 |      719 |              651 |  2,556 |   3,986 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File                          | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |         0.3% |         0.6% |    0.7% |     0.9% |     0.9% |     0.7% |             1.3% |   0.9% |    0.3% |
| Human genome, bases = 1000    |     194 | 2.9 GiB |         1.5% |         1.1% |    0.9% |     0.6% |     1.1% |     1.3% |             4.0% |   0.6% |    0.6% |
| Human genome, bases = 10000   |     194 | 2.9 GiB |         2.8% |         2.2% |    0.3% |     0.8% |     0.7% |     0.5% |             4.2% |   0.1% |    1.0% |
| Human genome, bases = 100000  |     194 | 2.9 GiB |         1.1% |         0.8% |    4.2% |     1.7% |     1.0% |     0.5% |             3.3% |   0.6% |    0.4% |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |         0.8% |         0.5% |    0.2% |     2.1% |     0.6% |     0.0% |             2.7% |   0.9% |    0.2% |

</details>

## Whole records

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/record-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/record-light.png">
  <img src="results/figures/record-light.png" alt="Time and memory of the longest record of each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |  SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB |      25.8 ms |      24.4 ms |  327 ms |   274 ms |   265 ms |       2.25 s |           540 ms |  874 ms |  4.17 s |
| Human transcripts | 254,070 | 459 MiB |       0.6 ms |       9.2 ms | 81.7 ms |   340 ms |   332 ms |       228 ms |           674 ms |  458 ms |  1.32 s |
| Human proteome    |  20,652 |  13 MiB |       0.5 ms |       0.8 ms |  5.2 ms |   9.9 ms |  10.6 ms |       7.7 ms |          30.8 ms | 32.0 ms |  132 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       0.5 ms |       8.1 ms |  122 ms |   450 ms |   429 ms |       142 ms |           1.37 s |  808 ms |  2.85 s |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -------: | -----------: | ---------------: | -------: | -------: |
| Human genome      |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB |  239 MiB |  240 MiB |  240 MiB |      240 MiB |          487 MiB |  741 MiB |  501 MiB |
| Human transcripts | 254,070 | 459 MiB |      0.8 MiB |      0.8 MiB | 47.5 MiB | 95.8 MiB | 61.0 MiB |      3.4 MiB |          138 MiB |  134 MiB |  176 MiB |
| Human proteome    |  20,652 |  13 MiB |      0.6 MiB |      0.6 MiB |  3.7 MiB |  5.5 MiB |  5.5 MiB |      2.9 MiB |          9.0 MiB | 23.8 MiB | 28.7 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      0.6 MiB |      0.6 MiB | 50.5 MiB |  104 MiB | 73.5 MiB |      2.9 MiB |          148 MiB |  193 MiB |  309 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        0.94x |   12.7x |    10.6x |    10.3x |        87.1x |            20.9x |  33.8x |    162x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        14.8x |    131x |     547x |     534x |         367x |           1,083x |   736x |  2,119x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.64x |   10.8x |    20.6x |    21.9x |        15.9x |            63.8x |  66.3x |    273x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        15.9x |    241x |     886x |     844x |         280x |           2,691x | 1,591x |  5,603x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.00x |    289x |     289x |     290x |         290x |             588x |   894x |    605x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.00x |   57.3x |     116x |    73.7x |        4.07x |             166x |   161x |    212x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.00x |   6.45x |    9.56x |    9.44x |        4.99x |            15.5x |  41.2x |   49.6x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.00x |   87.3x |     180x |     127x |        4.98x |             256x |   334x |    535x |

Page faults:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |  SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB |           98 |          100 |  60,934 |   60,943 |   60,927 |       61,042 |          123,740 | 186,716 | 187,615 |
| Human transcripts | 254,070 | 459 MiB |           98 |          115 |  11,736 |   28,138 |   14,958 |          345 |           36,444 |  32,065 |  46,075 |
| Human proteome    |  20,652 |  13 MiB |           51 |           68 |     543 |    1,212 |      735 |          208 |            1,655 |   3,217 |   5,755 |
| Swiss-Prot        | 575,748 | 275 MiB |           51 |           68 |  12,477 |   33,863 |   18,140 |          208 |           44,382 |  48,069 |  83,155 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |         5.5% |         4.2% |   14.0% |     0.3% |     5.0% |         1.0% |             5.0% |   1.4% |    2.3% |
| Human transcripts | 254,070 | 459 MiB |         0.8% |         3.8% |    1.4% |     2.4% |     3.7% |         1.8% |             3.5% |   2.0% |    2.4% |
| Human proteome    |  20,652 |  13 MiB |         1.6% |         0.8% |    0.1% |     1.1% |     1.4% |         1.3% |             1.7% |   2.1% |    2.3% |
| Swiss-Prot        | 575,748 | 275 MiB |         2.4% |        21.3% |    7.6% |     2.9% |    13.6% |         8.5% |             5.3% |   0.8% |    2.6% |

</details>

The longest record is chromosome 1 in the genome and titin in the proteome. z-fasta copies a record through a fixed buffer. Tools that build the whole sequence in memory first pay for its length. A list of 1,000 records by name:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) |  SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | ------: |
| Human transcripts | 254,070 | 459 MiB |       3.6 ms |      12.5 ms |  515 ms |   321 ms |   317 ms |       239 ms |  489 ms |
| Human proteome    |  20,652 |  13 MiB |       2.2 ms |       2.4 ms | 50.6 ms |  12.5 ms |  17.6 ms |      10.0 ms | 39.8 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       3.6 ms |      10.2 ms |  1.61 s |   460 ms |   414 ms |       159 ms |  834 ms |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai |  noodles | rust-bio | samtools | seqtk (part) |   SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | -------: | -----------: | -------: |
| Human transcripts | 254,070 | 459 MiB |      1.1 MiB |      1.1 MiB | 46.9 MiB | 95.8 MiB | 60.7 MiB |      3.6 MiB |  135 MiB |
| Human proteome    |  20,652 |  13 MiB |      1.1 MiB |      0.8 MiB |  3.7 MiB |  5.5 MiB |  5.5 MiB |      2.9 MiB | 24.1 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      0.8 MiB |      0.8 MiB | 50.5 MiB |  104 MiB | 73.5 MiB |      2.9 MiB |  194 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        3.45x |    142x |    88.3x |    87.1x |        65.8x |   134x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.05x |   22.6x |    5.58x |    7.89x |        4.49x |  17.8x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        2.83x |    446x |     127x |     114x |        44.0x |   231x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.00x |   43.5x |    88.8x |    56.3x |        3.37x |   125x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        0.78x |   3.45x |    5.13x |    5.06x |        2.67x |  22.3x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.02x |   60.9x |     126x |    88.7x |        3.48x |   234x |

Page faults:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |          188 |          233 |  11,606 |   28,059 |   14,874 |          471 | 32,154 |
| Human proteome    |  20,652 |  13 MiB |          184 |          151 |     545 |    1,206 |      734 |          253 |  3,244 |
| Swiss-Prot        | 575,748 | 275 MiB |          130 |          149 |  12,477 |   33,854 |   18,140 |          255 | 48,171 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |         0.7% |         4.3% |    5.0% |     0.4% |     2.4% |         2.7% |   3.0% |
| Human proteome    |  20,652 |  13 MiB |         4.3% |         3.3% |    1.1% |     8.0% |     3.7% |         6.5% |   4.7% |
| Swiss-Prot        | 575,748 | 275 MiB |         1.1% |         2.7% |    1.3% |     0.9% |     1.3% |         0.6% |   1.8% |

</details>

## Reverse complement

1,000,000 bases from the middle of chromosome 1:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools |  SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | ------: | ------: |
| Human genome |     194 | 2.9 GiB |       0.9 ms |       0.9 ms |  3.4 ms |   3.1 ms |   2.9 ms |       1.43 s |  14.2 ms | 26.5 ms | 95.2 ms |

<details><summary>Memory, multiples of z-fasta's, page faults, and spread</summary>

Peak memory:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools |   SeqKit |  pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -------: | -------: |
| Human genome |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB | 4.0 MiB |  3.9 MiB |  4.3 MiB |      241 MiB |  7.6 MiB | 21.3 MiB | 20.7 MiB |

Time as a multiple of z-fasta's:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome |     194 | 2.9 GiB |        1.00x |        0.98x |   3.75x |    3.48x |    3.19x |       1,588x |    15.8x |  29.5x |    106x |

Peak memory as a multiple of z-fasta's:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome |     194 | 2.9 GiB |        1.00x |        1.00x |   4.77x |    4.77x |    5.16x |         292x |    9.18x |  25.7x |   25.0x |

Page faults:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome |     194 | 2.9 GiB |           96 |           98 |     605 |      636 |      391 |       61,289 |      718 |  2,501 |   4,200 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File         | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ------------ | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome |     194 | 2.9 GiB |         3.0% |         6.2% |    1.5% |     2.1% |     2.6% |         0.2% |     1.0% |   2.6% |    7.3% |

</details>

What turning costs z-fasta, on the same bases: as they are, with `--complement-only`, with `--reverse-only`, and with both, `--rc`:

| File                           | Records |    Size | z-fasta .zfi | z-fasta .fai |
| ------------------------------ | ------: | ------: | -----------: | -----------: |
| Human genome, how = plain      |     194 | 2.9 GiB |       0.9 ms |       0.9 ms |
| Human genome, how = complement |     194 | 2.9 GiB |       1.4 ms |       1.4 ms |
| Human genome, how = reverse    |     194 | 2.9 GiB |       0.7 ms |       0.8 ms |
| Human genome, how = rc         |     194 | 2.9 GiB |       1.0 ms |       0.9 ms |

## With a `.fai` instead

The same region through each index. The bigger the index, the more a `.zfi` saves:

| File              |   Records | `.zfi` time | `.fai` time | `.zfi` memory | `.fai` memory |
| ----------------- | --------: | ----------: | ----------: | ------------: | ------------: |
| Human genome      |       194 |      0.5 ms |      0.5 ms |       0.6 MiB |       0.6 MiB |
| Human transcripts |   254,070 |      0.4 ms |      5.3 ms |       0.6 MiB |       0.6 MiB |
| Human proteome    |    20,652 |      0.5 ms |      0.7 ms |       0.6 MiB |       0.6 MiB |
| Swiss-Prot        |   575,748 |      0.5 ms |      5.2 ms |       0.6 MiB |       0.6 MiB |
| 100 MiB           |       100 |      0.4 ms |      0.4 ms |       0.6 MiB |       0.6 MiB |
| 1,000 records     |     1,000 |      0.4 ms |      0.5 ms |       0.6 MiB |       0.6 MiB |
| 10,000 records    |    10,000 |      0.5 ms |      0.6 ms |       0.6 MiB |       0.6 MiB |
| 100,000 records   |   100,000 |      0.5 ms |      1.4 ms |       0.6 MiB |       0.6 MiB |
| 1,000,000 records | 1,000,000 |      0.5 ms |      9.0 ms |       0.6 MiB |       0.6 MiB |

## Uneven lines

A file whose lines differ in width has no `.fai` at all. A `.zfi` keeps the place of each line, so `get` works on it as on any other. 100,000 records in 100 MiB, once in even lines and once in uneven ones, as one region and as 1,000:

| File                                    | Records |    Size | z-fasta .zfi |
| --------------------------------------- | ------: | ------: | -----------: |
| 100,000 records, n = 1                  | 100,000 | 100 MiB |       0.4 ms |
| 100,000 records, n = 1000               | 100,000 | 100 MiB |       3.1 ms |
| 100,000 records, uneven lines, n = 1    | 100,000 | 100 MiB |       0.4 ms |
| 100,000 records, uneven lines, n = 1000 | 100,000 | 100 MiB |       6.7 ms |

## From Zig

The [Zig package](https://github.com/eneskemalergin/z-fasta/wiki/Library) reads the same index with the same code. A program that keeps a reader open pays for starting only once; this one starts afresh for each list of regions, as the command does:

| File                         | Records |    Size | z-fasta .zfi | z-fasta package |
| ---------------------------- | ------: | ------: | -----------: | --------------: |
| Human genome, n = 1          |     194 | 2.9 GiB |       0.5 ms |          0.6 ms |
| Human genome, n = 1000       |     194 | 2.9 GiB |       2.0 ms |          2.0 ms |
| Human genome, n = 10000      |     194 | 2.9 GiB |      14.5 ms |         13.2 ms |
| Human transcripts, n = 1     | 254,070 | 459 MiB |       0.6 ms |          0.9 ms |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |       3.8 ms |          4.7 ms |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |      24.1 ms |         22.6 ms |

## Where z-fasta is not ahead

On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## Reproduce

```bash
bench/get/run.sh release             # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *5*
- `spread of z-fasta between runs`: *1.9% in the middle case, 23% at most (lookup, 10,000 records)*
- `load when batches started`: *7.24 to 24.21*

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
| z-fasta .zfi |              0.0 |      0.28 |              2.0 |               0.5 |          35 |
| z-fasta .fai |              3.0 |      1.78 |              3.7 |               7.4 |          48 |
| noodles      |             56.7 |      2.08 |             35.7 |             109.3 |       1,632 |
| rust-bio     |            109.4 |      1.40 |            596.5 |             164.9 |       3,276 |
| samtools     |            126.5 |      1.52 |            475.3 |             265.9 |       2,320 |
| seqtk        |            944.4 |      2.38 |            842.5 |           1,415.4 |         980 |
| bedtools     |            265.8 |      1.21 |          2,108.9 |             845.2 |       6,115 |
| fastahack    |            291.7 |      1.12 |          2,008.6 |             677.0 |       4,475 |
| SeqKit       |            460.7 |      1.36 |          2,765.4 |             600.7 |       9,977 |
| pyfaidx      |          2,070.6 |      1.38 |         14,425.6 |           3,727.7 |      16,300 |

</details>
