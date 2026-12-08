<!-- markdownlint-disable MD013 MD033 MD041 -->

# Extracting sequence

> <sub>`z-fasta get` against 8 other tools that pull regions and records out of a FASTA by name. This page is written by `bench/get/run.sh report` from its last measurements.</sub>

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

An index is built once and then used for every lookup, so what a lookup costs is what decides how a pipeline feels. The other indexed tools read the whole `.fai` each time they start. A `.zfi` is laid out so that z-fasta can go straight to the record it was asked for.

## Findings

- **One region:** z-fasta takes 0.4 ms to 0.5 ms on every file here, from 100 records to 1,000,000. The fastest other tool is noodles at 2.20x its time on the human genome, with 194 records, and noodles at 439x with 1,000,000.
- **Many regions:** 10,000 regions of the human transcripts take 22.9 ms in one call; the fastest other tool is rust-bio at 16.7x.
- **A whole chromosome:** chromosome 1, 249 million bases, takes 22.7 ms and 0.9 MiB of memory. samtools takes 258 ms and 240 MiB.
- **Memory:** 0.6 MiB for one region, on every file.
- **Bad requests:** z-fasta refuses every request it cannot answer. Several tools print something and exit 0; the [table below](#right-answers) counts them.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each tool relative to z-fasta, for one region and for many" width="100%">
</picture>

## Compared tools

| Tool           | Version | Region | Many regions | Records by name | Reverse complement | Uneven lines |
| -------------- | ------- | ------ | ------------ | --------------- | ------------------ | ------------ |
| z-fasta        | 0.4.2   | yes    | yes          | yes             | yes                | yes          |
| z-fasta (.fai) | 0.4.2   | yes    | yes          | yes             | yes                | -            |
| noodles        | 0.70.0  | yes    | yes          | yes             | yes                | -            |
| rust-bio       | 4.2.2   | yes    | yes          | yes             | yes                | -            |
| samtools       | 1.25    | yes    | yes          | yes             | yes                | -            |
| bedtools       | 2.31.1  | yes    | yes          | -               | -                  | -            |
| SeqKit         | 2.14.0  | yes    | yes          | yes             | -                  | -            |
| pyfaidx        | 0.9.4   | yes    | yes          | -               | yes                | -            |
| fastahack      | 1.0.0   | yes    | -            | -               | -                  | -            |
| seqtk          | 1.5     | yes    | yes          | yes             | -                  | -            |

- `z-fasta (.fai)`: *z-fasta with only a `.fai` beside the FASTA*
- `z-fasta package`: *a small program around `IndexedReader` of the Zig package (bench/get/library.zig)*
- `noodles`: *noodles-fasta's indexed reader; reads the whole `.fai` first*
- `rust-bio`: *rust-bio's indexed reader; reads the whole `.fai` first*
- `samtools`: *reads the whole `.fai` first*
- `bedtools`: *takes BED rows only*
- `fastahack`: *one region per call, and prints the bases without a header*
- `seqtk`: *no index: reads the whole FASTA, and writes records in file order*

## Right answers

The expected bases are cut from each FASTA by a separate program that uses none of these tools, and compared with what each tool prints, headers and line widths aside; from z-fasta they have to be exactly what samtools prints. Another 3960 random commands cover every source of regions, every transform, open ranges, annotation, seven line layouts, and both index formats, and the package's `RecordReader` gave every record of three files as `get` does. The matrix holds small requests where tools part ways: names and ranges that do not exist, indexes that are damaged or out of date.

z-fasta was right on all 98 of its checks. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="100%">
</picture>

| Tool           | Given | Refused | Answered, exit 0 | Crashed |
| -------------- | ----: | ------: | ---------------: | ------: |
| z-fasta        |     7 |       7 |                0 |       0 |
| z-fasta (.fai) |     7 |       7 |                0 |       0 |
| noodles        |     7 |       3 |                4 |       0 |
| rust-bio       |     7 |       6 |                1 |       0 |
| samtools       |     7 |       5 |                2 |       0 |
| seqtk          |     7 |       3 |                4 |       0 |
| bedtools       |     7 |       3 |                4 |       0 |
| fastahack      |     6 |       2 |                4 |       0 |
| SeqKit         |     7 |       1 |                6 |       0 |
| pyfaidx        |     7 |       4 |                3 |       0 |

## One region

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/lookup-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/lookup-light.png">
  <img src="results/figures/lookup-light.png" alt="Time and peak memory of one lookup as the number of records grows from 100 to 1,000,000" width="100%">
</picture>

The files behind this figure hold the same 100 MiB, cut into more and more records. A line that climbs belongs to a tool that reads the index from start to end before it answers. On real files:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/files-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/files-light.png">
  <img src="results/figures/files-light.png" alt="Time and memory of one region from each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) |  SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB |  0.4 ms |         0.5 ms |  1.0 ms |   1.3 ms |   1.5 ms |       2.30 s |   4.1 ms |           3.1 ms | 33.6 ms |  114 ms |
| Human transcripts | 254,070 | 459 MiB |  0.5 ms |        10.5 ms |  120 ms |   309 ms |   478 ms |       368 ms |   1.06 s |           680 ms |  661 ms |  1.94 s |
| Human proteome    |  20,652 |  13 MiB |  0.5 ms |         0.7 ms |  8.3 ms |  15.8 ms |  19.2 ms |      13.2 ms |  42.9 ms |          52.1 ms | 47.4 ms |  228 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  0.5 ms |         7.7 ms |  212 ms |   694 ms |   426 ms |       156 ms |   1.81 s |           1.91 s |  1.26 s |  3.62 s |

<details><summary>Peak memory</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) |  noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | -------: | -------: | -------: | -----------: | -------: | ---------------: | -------: | -------: |
| Human genome      |     194 | 2.9 GiB | 0.6 MiB |        0.6 MiB |  2.2 MiB |  2.0 MiB |  3.5 MiB |      240 MiB |  5.9 MiB |          4.2 MiB | 19.9 MiB | 18.9 MiB |
| Human transcripts | 254,070 | 459 MiB | 0.6 MiB |        0.6 MiB | 46.9 MiB | 95.8 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |          137 MiB |  133 MiB |  176 MiB |
| Human proteome    |  20,652 |  13 MiB | 0.6 MiB |        0.6 MiB |  3.6 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB |          9.0 MiB | 24.2 MiB | 28.7 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 0.6 MiB |        0.6 MiB | 50.2 MiB |  104 MiB | 73.5 MiB |      2.9 MiB |  204 MiB |          148 MiB |  189 MiB |  309 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |          1.06x |   2.20x |    2.89x |    3.47x |       5,254x |    9.26x |            7.04x |  76.8x |    261x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          22.7x |    259x |     666x |   1,033x |         795x |   2,287x |           1,468x | 1,428x |  4,193x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          1.52x |   17.2x |    32.8x |    40.1x |        27.6x |    89.3x |             108x |  98.7x |    475x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          17.0x |    470x |   1,536x |     941x |         345x |   3,997x |           4,230x | 2,779x |  8,008x |

Peak memory:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |          1.00x |   3.52x |    3.20x |    5.64x |         392x |    9.58x |            6.86x |  32.4x |   30.8x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          1.00x |   76.5x |     156x |    99.1x |        5.56x |     308x |             224x |   216x |    287x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          1.00x |   5.94x |    8.57x |    8.90x |        4.75x |    20.8x |            14.6x |  39.4x |   46.7x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          1.00x |   81.8x |     170x |     120x |        4.72x |     332x |             241x |   309x |    505x |

</details>

<details><summary>Page faults</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |      35 |             37 |      87 |       97 |      147 |       61,043 |      228 |              153 |  2,003 |   3,211 |
| Human transcripts | 254,070 | 459 MiB |      35 |             52 |  11,585 |   28,046 |   14,874 |          346 |   49,022 |           36,272 | 31,505 |  46,043 |
| Human proteome    |  20,652 |  13 MiB |      35 |             53 |     529 |    1,197 |      734 |          208 |    2,152 |            1,640 |  3,234 |   5,743 |
| Swiss-Prot        | 575,748 | 275 MiB |      35 |             52 |  12,460 |   33,848 |   18,139 |          210 |   58,098 |           44,364 | 47,005 |  83,147 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |    4.5% |         303.3% |    4.4% |    32.2% |    77.1% |         1.6% |    20.2% |            36.6% |   2.4% |   20.9% |
| Human transcripts | 254,070 | 459 MiB |  223.0% |           2.8% |   18.4% |    35.1% |    15.9% |        19.1% |     0.5% |            28.7% |  25.8% |   23.4% |
| Human proteome    |  20,652 |  13 MiB |    5.4% |           2.7% |   10.1% |    22.6% |    24.8% |        19.1% |    17.2% |            22.5% |  13.7% |   19.8% |
| Swiss-Prot        | 575,748 | 275 MiB |    2.3% |          35.7% |    2.4% |    11.1% |    22.7% |        13.6% |     3.4% |            10.7% |   3.0% |   14.9% |

</details>

## Many regions in one call

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/requests-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/requests-light.png">
  <img src="results/figures/requests-light.png" alt="Time against the number of regions in one call, on the human genome and the human transcripts" width="100%">
</picture>

Starting costs the same for one region or ten thousand, so regions are cheapest asked for together. The table splits each tool's time into the first region, which pays for starting and reading the index, and each region after it.

| Tool           | Human genome: first region | each more | Human transcripts: first region | each more | Human proteome: first region | each more |
| -------------- | -------------------------: | --------: | ------------------------------: | --------: | ---------------------------: | --------: |
| z-fasta        |                     0.5 ms |   1.32 us |                          0.5 ms |   2.24 us |                       0.5 ms |   1.40 us |
| z-fasta (.fai) |                     0.5 ms |   1.28 us |                          8.0 ms |   2.25 us |                       0.7 ms |   1.50 us |
| noodles        |                     1.0 ms |   2.41 us |                         83.3 ms | 461.76 us |                       5.5 ms |  47.68 us |
| rust-bio       |                     0.9 ms |   1.99 us |                          303 ms |   7.91 us |                       9.7 ms |   2.27 us |
| samtools       |                     1.1 ms |   6.11 us |                          297 ms |   9.88 us |                      10.6 ms |   6.23 us |
| seqtk          |                     1.36 s |   2.03 us |                          218 ms |   7.61 us |                       7.7 ms |   1.31 us |
| bedtools       |                     2.1 ms |   8.30 us |                          628 ms |  14.89 us |                      24.6 ms |  10.00 us |
| SeqKit         |                    16.4 ms |   3.53 us |                          419 ms |  18.41 us |                      31.2 ms |   4.31 us |
| pyfaidx        |                    60.6 ms |  55.59 us |                          1.28 s |  59.96 us |                       130 ms |  59.38 us |

<details><summary>The time of every point</summary>

| File                         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools |  SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | ------: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |  0.5 ms |         0.5 ms |  1.0 ms |   0.9 ms |   1.1 ms |       1.36 s |   2.1 ms | 16.4 ms | 60.6 ms |
| Human genome, n = 10         |     194 | 2.9 GiB |  0.5 ms |         0.6 ms |  1.1 ms |   1.0 ms |   1.1 ms |       1.53 s |   2.3 ms | 16.9 ms | 63.1 ms |
| Human genome, n = 100        |     194 | 2.9 GiB |  0.7 ms |         0.7 ms |  1.3 ms |   1.2 ms |   1.8 ms |       1.45 s |   3.1 ms | 17.4 ms | 71.0 ms |
| Human genome, n = 1000       |     194 | 2.9 GiB |  2.0 ms |         2.0 ms |  3.4 ms |   3.0 ms |   7.2 ms |       1.36 s |  10.6 ms | 19.8 ms |  118 ms |
| Human genome, n = 10000      |     194 | 2.9 GiB | 13.7 ms |        13.4 ms | 25.1 ms |  20.8 ms |  62.1 ms |       1.38 s |  85.1 ms | 51.7 ms |  617 ms |
| Human transcripts, n = 1     | 254,070 | 459 MiB |  0.5 ms |         8.0 ms | 83.3 ms |   303 ms |   297 ms |       218 ms |   628 ms |  419 ms |  1.28 s |
| Human transcripts, n = 10    | 254,070 | 459 MiB |  0.5 ms |         8.4 ms | 93.4 ms |   310 ms |   294 ms |       225 ms |   641 ms |  438 ms |  1.26 s |
| Human transcripts, n = 100   | 254,070 | 459 MiB |  1.0 ms |         9.0 ms |  118 ms |   345 ms |   337 ms |       224 ms |   722 ms |  462 ms |  1.29 s |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |  4.7 ms |        14.2 ms |  592 ms |   394 ms |   399 ms |       301 ms |   841 ms |  560 ms |  1.80 s |
| Human transcripts, n = 10000 | 254,070 | 459 MiB | 22.9 ms |        30.5 ms |  4.70 s |   382 ms |   395 ms |       294 ms |   777 ms |  603 ms |  1.88 s |
| Human proteome, n = 1        |  20,652 |  13 MiB |  0.5 ms |         0.7 ms |  5.5 ms |   9.7 ms |  10.6 ms |       7.7 ms |  24.6 ms | 31.2 ms |  130 ms |
| Human proteome, n = 10       |  20,652 |  13 MiB |  0.5 ms |         0.9 ms |  5.8 ms |  10.1 ms |  10.6 ms |       8.2 ms |  25.0 ms | 31.2 ms |  144 ms |
| Human proteome, n = 100      |  20,652 |  13 MiB |  0.8 ms |         1.0 ms |  9.2 ms |   9.6 ms |  10.8 ms |       7.7 ms |  34.5 ms | 31.9 ms |  135 ms |
| Human proteome, n = 1000     |  20,652 |  13 MiB |  2.2 ms |         2.4 ms | 46.7 ms |  11.5 ms |  19.3 ms |       9.7 ms |  37.6 ms | 35.4 ms |  191 ms |
| Human proteome, n = 10000    |  20,652 |  13 MiB | 14.5 ms |        15.6 ms |  482 ms |  32.4 ms |  72.9 ms |      20.8 ms |   125 ms | 74.3 ms |  724 ms |

</details>

<details><summary>Peak memory</summary>

| File                         | Records |    Size | z-fasta | z-fasta (.fai) |  noodles | rust-bio | samtools | seqtk (part) | bedtools |   SeqKit |  pyfaidx |
| ---------------------------- | ------: | ------: | ------: | -------------: | -------: | -------: | -------: | -----------: | -------: | -------: | -------: |
| Human genome, n = 1          |     194 | 2.9 GiB | 0.8 MiB |        0.8 MiB |  2.2 MiB |  2.2 MiB |  3.4 MiB |      240 MiB |  5.7 MiB | 19.9 MiB | 18.9 MiB |
| Human genome, n = 10         |     194 | 2.9 GiB | 0.8 MiB |        0.8 MiB |  2.2 MiB |  2.2 MiB |  3.5 MiB |      240 MiB |  5.9 MiB | 19.9 MiB | 18.9 MiB |
| Human genome, n = 100        |     194 | 2.9 GiB | 0.8 MiB |        0.8 MiB |  2.2 MiB |  2.0 MiB |  3.5 MiB |      240 MiB |  5.9 MiB | 19.9 MiB | 18.9 MiB |
| Human genome, n = 1000       |     194 | 2.9 GiB | 1.1 MiB |        1.1 MiB |  2.0 MiB |  2.2 MiB |  3.5 MiB |      241 MiB |  5.9 MiB | 20.2 MiB | 19.1 MiB |
| Human genome, n = 10000      |     194 | 2.9 GiB | 1.3 MiB |        1.1 MiB |  2.2 MiB |  2.1 MiB |  3.5 MiB |      241 MiB |  5.9 MiB | 22.1 MiB | 19.1 MiB |
| Human transcripts, n = 1     | 254,070 | 459 MiB | 0.8 MiB |        0.8 MiB | 46.9 MiB | 95.7 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |  133 MiB |  176 MiB |
| Human transcripts, n = 10    | 254,070 | 459 MiB | 0.8 MiB |        0.8 MiB | 46.9 MiB | 95.7 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |  132 MiB |  176 MiB |
| Human transcripts, n = 100   | 254,070 | 459 MiB | 0.8 MiB |        0.8 MiB | 46.9 MiB | 95.8 MiB | 60.7 MiB |      3.4 MiB |  189 MiB |  132 MiB |  176 MiB |
| Human transcripts, n = 1000  | 254,070 | 459 MiB | 1.1 MiB |        1.1 MiB | 46.9 MiB | 95.7 MiB | 60.7 MiB |      3.7 MiB |  189 MiB |  136 MiB |  176 MiB |
| Human transcripts, n = 10000 | 254,070 | 459 MiB | 2.3 MiB |        3.8 MiB | 46.9 MiB | 95.7 MiB | 60.7 MiB |      5.9 MiB |  189 MiB |  139 MiB |  176 MiB |
| Human proteome, n = 1        |  20,652 |  13 MiB | 0.8 MiB |        0.8 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 24.7 MiB | 28.9 MiB |
| Human proteome, n = 10       |  20,652 |  13 MiB | 0.8 MiB |        0.8 MiB |  3.6 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.7 MiB | 24.4 MiB | 28.9 MiB |
| Human proteome, n = 100      |  20,652 |  13 MiB | 0.8 MiB |        0.8 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.8 MiB | 24.7 MiB | 28.9 MiB |
| Human proteome, n = 1000     |  20,652 |  13 MiB | 1.1 MiB |        1.1 MiB |  3.7 MiB |  5.3 MiB |  5.5 MiB |      2.9 MiB | 12.7 MiB | 24.9 MiB | 28.9 MiB |
| Human proteome, n = 10000    |  20,652 |  13 MiB | 1.8 MiB |        2.6 MiB |  3.7 MiB |  5.2 MiB |  5.4 MiB |      4.2 MiB | 12.7 MiB | 27.7 MiB | 28.9 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File                         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |   1.00x |          1.06x |   1.99x |    1.88x |    2.17x |       2,759x |    4.35x |  33.3x |    123x |
| Human genome, n = 10         |     194 | 2.9 GiB |   1.00x |          1.03x |   1.93x |    1.77x |    2.11x |       2,808x |    4.17x |  31.1x |    116x |
| Human genome, n = 100        |     194 | 2.9 GiB |   1.00x |          1.01x |   1.82x |    1.65x |    2.52x |       2,081x |    4.50x |  24.8x |    102x |
| Human genome, n = 1000       |     194 | 2.9 GiB |   1.00x |          1.01x |   1.74x |    1.51x |    3.62x |         685x |    5.36x |  9.98x |   59.4x |
| Human genome, n = 10000      |     194 | 2.9 GiB |   1.00x |          0.98x |   1.83x |    1.52x |    4.54x |         101x |    6.22x |  3.78x |   45.0x |
| Human transcripts, n = 1     | 254,070 | 459 MiB |   1.00x |          16.1x |    168x |     611x |     598x |         439x |   1,267x |   846x |  2,573x |
| Human transcripts, n = 10    | 254,070 | 459 MiB |   1.00x |          15.3x |    171x |     567x |     538x |         411x |   1,171x |   800x |  2,305x |
| Human transcripts, n = 100   | 254,070 | 459 MiB |   1.00x |          9.08x |    119x |     347x |     339x |         226x |     726x |   464x |  1,301x |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |   1.00x |          3.00x |    125x |    83.1x |    84.1x |        63.4x |     177x |   118x |    380x |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |   1.00x |          1.33x |    206x |    16.7x |    17.3x |        12.8x |    34.0x |  26.4x |   82.0x |
| Human proteome, n = 1        |  20,652 |  13 MiB |   1.00x |          1.34x |   11.0x |    19.5x |    21.3x |        15.6x |    49.6x |  62.8x |    263x |
| Human proteome, n = 10       |  20,652 |  13 MiB |   1.00x |          1.69x |   11.0x |    19.1x |    19.9x |        15.4x |    47.1x |  58.8x |    271x |
| Human proteome, n = 100      |  20,652 |  13 MiB |   1.00x |          1.36x |   12.0x |    12.5x |    14.0x |        9.96x |    44.9x |  41.5x |    176x |
| Human proteome, n = 1000     |  20,652 |  13 MiB |   1.00x |          1.09x |   20.9x |    5.16x |    8.67x |        4.35x |    16.9x |  15.9x |   85.8x |
| Human proteome, n = 10000    |  20,652 |  13 MiB |   1.00x |          1.08x |   33.3x |    2.24x |    5.04x |        1.44x |    8.61x |  5.13x |   50.0x |

Peak memory:

| File                         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |   1.00x |          1.00x |   2.73x |    2.78x |    4.24x |         300x |    7.13x |  24.9x |   23.6x |
| Human genome, n = 10         |     194 | 2.9 GiB |   1.00x |          1.00x |   2.69x |    2.70x |    4.32x |         300x |    7.35x |  24.9x |   23.6x |
| Human genome, n = 100        |     194 | 2.9 GiB |   1.00x |          1.00x |   2.73x |    2.48x |    4.34x |         300x |    7.35x |  24.9x |   23.6x |
| Human genome, n = 1000       |     194 | 2.9 GiB |   1.00x |          1.00x |   1.88x |    2.10x |    3.29x |         229x |    5.58x |  19.2x |   18.2x |
| Human genome, n = 10000      |     194 | 2.9 GiB |   1.00x |          0.81x |   1.68x |    1.63x |    2.66x |         185x |    4.51x |  17.0x |   14.7x |
| Human transcripts, n = 1     | 254,070 | 459 MiB |   1.00x |          1.00x |   58.6x |     120x |    75.8x |        4.24x |     236x |   166x |    220x |
| Human transcripts, n = 10    | 254,070 | 459 MiB |   1.00x |          1.00x |   58.6x |     120x |    75.8x |        4.23x |     236x |   165x |    220x |
| Human transcripts, n = 100   | 254,070 | 459 MiB |   1.00x |          1.00x |   58.5x |     120x |    75.8x |        4.26x |     236x |   165x |    220x |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |   1.00x |          1.00x |   44.6x |    91.1x |    57.8x |        3.49x |     180x |   130x |    167x |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |   1.00x |          1.65x |   20.4x |    41.6x |    26.4x |        2.57x |    82.1x |  60.4x |   76.5x |
| Human proteome, n = 1        |  20,652 |  13 MiB |   1.00x |          1.00x |   4.57x |    6.62x |    6.81x |        3.62x |    15.9x |  30.8x |   36.1x |
| Human proteome, n = 10       |  20,652 |  13 MiB |   1.00x |          1.00x |   4.55x |    6.59x |    6.81x |        3.63x |    15.8x |  30.5x |   36.1x |
| Human proteome, n = 100      |  20,652 |  13 MiB |   1.00x |          1.00x |   4.57x |    6.59x |    6.81x |        3.63x |    16.0x |  30.8x |   36.1x |
| Human proteome, n = 1000     |  20,652 |  13 MiB |   1.00x |          1.00x |   3.49x |    5.03x |    5.19x |        2.77x |    12.1x |  23.7x |   27.5x |
| Human proteome, n = 10000    |  20,652 |  13 MiB |   1.00x |          1.42x |   2.04x |    2.91x |    3.00x |        2.31x |    7.08x |  15.4x |   16.1x |

</details>

<details><summary>Page faults</summary>

| File                         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |      38 |             43 |      88 |       97 |      147 |       61,042 |      228 |  2,037 |   3,168 |
| Human genome, n = 10         |     194 | 2.9 GiB |      38 |             46 |      88 |       98 |      148 |       61,043 |      229 |  2,039 |   3,171 |
| Human genome, n = 100        |     194 | 2.9 GiB |      48 |             53 |      96 |       99 |      146 |       61,044 |      229 |  1,974 |   3,245 |
| Human genome, n = 1000       |     194 | 2.9 GiB |     104 |            103 |     107 |      100 |      147 |       61,118 |      229 |  2,078 |   3,270 |
| Human genome, n = 10000      |     194 | 2.9 GiB |     299 |            209 |     106 |       99 |      148 |       61,225 |      229 |  2,538 |   3,269 |
| Human transcripts, n = 1     | 254,070 | 459 MiB |      38 |             58 |  11,587 |   28,047 |   14,875 |          348 |   49,023 | 31,544 |  46,066 |
| Human transcripts, n = 10    | 254,070 | 459 MiB |      39 |             61 |  11,588 |   28,049 |   14,874 |          349 |   49,023 | 31,422 |  46,069 |
| Human transcripts, n = 100   | 254,070 | 459 MiB |      58 |             77 |  11,599 |   28,051 |   14,874 |          357 |   49,023 | 31,459 |  46,077 |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |     175 |            228 |  11,606 |   28,055 |   14,874 |          475 |   49,023 | 32,813 |  46,101 |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |     559 |            995 |  11,608 |   28,056 |   14,876 |        1,061 |   49,024 | 33,818 |  46,102 |
| Human proteome, n = 1        |  20,652 |  13 MiB |      38 |             58 |     530 |    1,198 |      734 |          209 |    2,154 |  3,198 |   5,770 |
| Human proteome, n = 10       |  20,652 |  13 MiB |      38 |             61 |     530 |    1,200 |      735 |          210 |    2,153 |  3,240 |   5,771 |
| Human proteome, n = 100      |  20,652 |  13 MiB |      60 |             69 |     537 |    1,201 |      735 |          206 |    2,153 |  3,215 |   5,778 |
| Human proteome, n = 1000     |  20,652 |  13 MiB |     186 |            151 |     548 |    1,201 |      735 |          260 |    2,154 |  3,267 |   5,802 |
| Human proteome, n = 10000    |  20,652 |  13 MiB |     455 |            623 |     549 |    1,201 |      735 |          592 |    2,154 |  4,075 |   5,800 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File                         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | bedtools | SeqKit | pyfaidx |
| ---------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -------: | -----: | ------: |
| Human genome, n = 1          |     194 | 2.9 GiB |    2.4% |           0.3% |    1.0% |     0.6% |     0.1% |         0.3% |     0.6% |   0.5% |    1.0% |
| Human genome, n = 10         |     194 | 2.9 GiB |    2.6% |          11.9% |    1.6% |     0.6% |     1.3% |         1.7% |     1.0% |   3.9% |    5.5% |
| Human genome, n = 100        |     194 | 2.9 GiB |    2.7% |           2.5% |    1.2% |     0.9% |     3.2% |         4.2% |     3.9% |   0.8% |    1.1% |
| Human genome, n = 1000       |     194 | 2.9 GiB |    0.2% |           0.1% |    0.4% |     1.2% |     1.6% |         0.1% |     0.6% |   0.4% |    0.4% |
| Human genome, n = 10000      |     194 | 2.9 GiB |    0.1% |           1.3% |    0.5% |     0.2% |     0.8% |         0.8% |     0.8% |   1.2% |    0.8% |
| Human transcripts, n = 1     | 254,070 | 459 MiB |    0.1% |           2.0% |    0.2% |     1.4% |     0.9% |         0.1% |     2.0% |   3.6% |    2.1% |
| Human transcripts, n = 10    | 254,070 | 459 MiB |    0.8% |           1.4% |    7.7% |     1.2% |     0.8% |         0.6% |     2.7% |   0.6% |    0.2% |
| Human transcripts, n = 100   | 254,070 | 459 MiB |    2.6% |           4.4% |    5.9% |     4.1% |     3.0% |         3.0% |     6.3% |   9.4% |    3.9% |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |    0.7% |           1.1% |    2.9% |     0.8% |     1.1% |         0.3% |     1.4% |   2.4% |    0.5% |
| Human transcripts, n = 10000 | 254,070 | 459 MiB |   15.2% |          12.8% |    6.1% |     2.1% |     4.1% |         9.2% |     4.5% |   7.0% |   15.1% |
| Human proteome, n = 1        |  20,652 |  13 MiB |    1.2% |           3.8% |    0.1% |     0.5% |     3.3% |         0.2% |     0.9% |   0.7% |    0.2% |
| Human proteome, n = 10       |  20,652 |  13 MiB |    0.4% |           1.2% |    9.9% |     2.1% |     1.8% |         2.8% |     2.9% |   8.6% |    9.2% |
| Human proteome, n = 100      |  20,652 |  13 MiB |    1.2% |           0.4% |   24.1% |    24.9% |     5.4% |         0.7% |    14.9% |   6.2% |    2.6% |
| Human proteome, n = 1000     |  20,652 |  13 MiB |   11.2% |           0.2% |    0.4% |     4.0% |    12.0% |         4.6% |     6.4% |   1.5% |    2.3% |
| Human proteome, n = 10000    |  20,652 |  13 MiB |   15.7% |           3.8% |    1.7% |     4.0% |    13.5% |         5.6% |     2.9% |   3.0% |    3.6% |

</details>

## Longer regions

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/length-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/length-light.png">
  <img src="results/figures/length-light.png" alt="Time and peak memory of one region of a chromosome as it grows from 100 to 1,000,000 bases" width="100%">
</picture>

A short region is all start-up. A long one shows how a tool moves bases: through a buffer, or by building the whole region in memory first.

| File                          | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | bedtools | fastahack (part) |  SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -------: | ---------------: | ------: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |  0.4 ms |         0.5 ms |  1.1 ms |   0.9 ms |   1.1 ms |   2.3 ms |           1.7 ms | 17.7 ms | 68.1 ms |
| Human genome, bases = 1000    |     194 | 2.9 GiB |  0.5 ms |         0.5 ms |  1.1 ms |   0.9 ms |   1.2 ms |   2.4 ms |           1.8 ms | 18.0 ms | 70.4 ms |
| Human genome, bases = 10000   |     194 | 2.9 GiB |  0.5 ms |         0.5 ms |  1.3 ms |   1.3 ms |   1.2 ms |   2.2 ms |           2.1 ms | 18.0 ms | 72.5 ms |
| Human genome, bases = 100000  |     194 | 2.9 GiB |  0.7 ms |         0.7 ms |  1.3 ms |   1.1 ms |   1.2 ms |   2.8 ms |           1.9 ms | 21.5 ms | 77.6 ms |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |  0.9 ms |         0.9 ms |  2.3 ms |   2.3 ms |   2.3 ms |   7.9 ms |           3.7 ms | 20.8 ms | 85.5 ms |

<details><summary>Peak memory</summary>

| File                          | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | bedtools | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -------: | ---------------: | -------: | -------: |
| Human genome, bases = 100     |     194 | 2.9 GiB | 0.6 MiB |        0.6 MiB | 2.2 MiB |  2.2 MiB |  3.5 MiB |  5.8 MiB |          4.2 MiB | 19.9 MiB | 18.9 MiB |
| Human genome, bases = 1000    |     194 | 2.9 GiB | 0.6 MiB |        0.6 MiB | 2.2 MiB |  2.1 MiB |  3.4 MiB |  5.9 MiB |          4.2 MiB | 19.9 MiB | 18.9 MiB |
| Human genome, bases = 10000   |     194 | 2.9 GiB | 0.6 MiB |        0.6 MiB | 2.2 MiB |  2.2 MiB |  3.5 MiB |  5.9 MiB |          4.2 MiB | 19.9 MiB | 18.9 MiB |
| Human genome, bases = 100000  |     194 | 2.9 GiB | 0.9 MiB |        0.9 MiB | 2.4 MiB |  2.5 MiB |  3.5 MiB |  6.0 MiB |          4.2 MiB | 19.9 MiB | 18.9 MiB |
| Human genome, bases = 1000000 |     194 | 2.9 GiB | 0.9 MiB |        0.9 MiB | 2.9 MiB |  3.2 MiB |  4.2 MiB |  7.6 MiB |          5.7 MiB | 22.2 MiB | 20.7 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File                          | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |   1.00x |          1.08x |   2.46x |    2.14x |    2.59x |    5.10x |            3.83x |  40.0x |    153x |
| Human genome, bases = 1000    |     194 | 2.9 GiB |   1.00x |          1.05x |   2.35x |    2.00x |    2.53x |    5.14x |            3.69x |  38.1x |    149x |
| Human genome, bases = 10000   |     194 | 2.9 GiB |   1.00x |          1.00x |   2.58x |    2.49x |    2.21x |    4.31x |            3.99x |  34.5x |    139x |
| Human genome, bases = 100000  |     194 | 2.9 GiB |   1.00x |          1.04x |   1.91x |    1.59x |    1.82x |    4.18x |            2.89x |  32.4x |    117x |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |   1.00x |          0.96x |   2.48x |    2.49x |    2.52x |    8.53x |            3.93x |  22.4x |   91.8x |

Peak memory:

| File                          | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |   1.00x |          1.00x |   3.57x |    3.58x |    5.64x |    9.41x |            6.86x |  32.5x |   30.8x |
| Human genome, bases = 1000    |     194 | 2.9 GiB |   1.00x |          1.00x |   3.54x |    3.47x |    5.53x |    9.59x |            6.86x |  32.5x |   30.8x |
| Human genome, bases = 10000   |     194 | 2.9 GiB |   1.00x |          1.00x |   3.56x |    3.64x |    5.64x |    9.60x |            6.86x |  32.5x |   30.8x |
| Human genome, bases = 100000  |     194 | 2.9 GiB |   1.00x |          1.00x |   2.81x |    2.86x |    4.00x |    6.92x |            4.87x |  23.1x |   21.9x |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |   1.00x |          1.00x |   3.38x |    3.71x |    4.87x |    8.81x |            6.61x |  25.7x |   23.9x |

</details>

<details><summary>Page faults</summary>

| File                          | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |      35 |             38 |      86 |       98 |      147 |      228 |              153 |  2,031 |   3,210 |
| Human genome, bases = 1000    |     194 | 2.9 GiB |      35 |             38 |      87 |       97 |      147 |      228 |              153 |  2,035 |   3,210 |
| Human genome, bases = 10000   |     194 | 2.9 GiB |      41 |             43 |      89 |      100 |      148 |      228 |              157 |  2,027 |   3,216 |
| Human genome, bases = 100000  |     194 | 2.9 GiB |      89 |             91 |     135 |      124 |      171 |      277 |              202 |  2,027 |   3,265 |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |     128 |            130 |     354 |      387 |      392 |      718 |              652 |  2,580 |   3,987 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File                          | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | bedtools | fastahack (part) | SeqKit | pyfaidx |
| ----------------------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -------: | ---------------: | -----: | ------: |
| Human genome, bases = 100     |     194 | 2.9 GiB |    4.3% |           1.4% |   10.0% |     4.0% |     1.4% |     1.1% |             1.6% |  12.7% |    3.4% |
| Human genome, bases = 1000    |     194 | 2.9 GiB |    1.2% |           5.3% |    4.9% |     7.9% |     0.7% |    10.5% |             3.9% |   2.9% |    5.1% |
| Human genome, bases = 10000   |     194 | 2.9 GiB |    6.8% |          10.5% |   14.1% |    10.3% |    18.4% |    17.5% |             6.0% |  14.4% |    7.2% |
| Human genome, bases = 100000  |     194 | 2.9 GiB |    8.4% |           7.4% |   13.7% |     1.0% |     5.4% |    13.4% |             7.8% |  10.2% |    7.8% |
| Human genome, bases = 1000000 |     194 | 2.9 GiB |    6.1% |           3.9% |    1.5% |     8.6% |     7.3% |     1.2% |             3.8% |   0.9% |    1.8% |

</details>

## Whole records

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/record-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/record-light.png">
  <img src="results/figures/record-light.png" alt="Time and memory of the longest record of each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |  SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | ---------------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB | 22.7 ms |        22.5 ms |  302 ms |   250 ms |   258 ms |       2.19 s |           518 ms |  825 ms |  4.07 s |
| Human transcripts | 254,070 | 459 MiB |  0.7 ms |         8.7 ms | 86.3 ms |   341 ms |   318 ms |       224 ms |           648 ms |  455 ms |  1.36 s |
| Human proteome    |  20,652 |  13 MiB |  0.5 ms |         0.8 ms |  5.6 ms |  10.3 ms |  10.6 ms |       9.6 ms |          31.0 ms | 34.3 ms |  133 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  0.5 ms |         7.8 ms |  127 ms |   429 ms |   353 ms |       134 ms |           1.17 s |  751 ms |  2.76 s |

<details><summary>Peak memory</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) |  noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |   SeqKit |  pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | -------: | -------: | -------: | -----------: | ---------------: | -------: | -------: |
| Human genome      |     194 | 2.9 GiB | 0.9 MiB |        0.9 MiB |  239 MiB |  239 MiB |  240 MiB |      240 MiB |          487 MiB |  741 MiB |  501 MiB |
| Human transcripts | 254,070 | 459 MiB | 0.9 MiB |        0.9 MiB | 47.4 MiB | 95.8 MiB | 61.0 MiB |      3.4 MiB |          138 MiB |  135 MiB |  176 MiB |
| Human proteome    |  20,652 |  13 MiB | 0.6 MiB |        0.6 MiB |  3.7 MiB |  5.5 MiB |  5.5 MiB |      2.9 MiB |          9.0 MiB | 24.4 MiB | 28.7 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 0.6 MiB |        0.6 MiB | 50.4 MiB |  104 MiB | 73.5 MiB |      2.9 MiB |          148 MiB |  187 MiB |  309 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |          0.99x |   13.3x |    11.0x |    11.4x |        96.5x |            22.8x |  36.3x |    179x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          13.3x |    132x |     523x |     488x |         342x |             992x |   696x |  2,088x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          1.54x |   10.6x |    19.6x |    20.3x |        18.2x |            59.1x |  65.5x |    254x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          15.5x |    251x |     846x |     697x |         264x |           2,313x | 1,482x |  5,442x |

Peak memory:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |          1.00x |    277x |     277x |     279x |         278x |             564x |   858x |    581x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          1.00x |   54.9x |     111x |    70.6x |        3.92x |             160x |   157x |    204x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          1.00x |   5.97x |    9.03x |    8.90x |        4.69x |            14.7x |  39.8x |   46.8x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          1.00x |   82.2x |     170x |     120x |        4.69x |             241x |   305x |    505x |

</details>

<details><summary>Page faults</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) |  SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | ---------------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB |      98 |            100 |  60,928 |   60,939 |   60,929 |       61,042 |          123,741 | 186,610 | 187,614 |
| Human transcripts | 254,070 | 459 MiB |      98 |            115 |  11,732 |   28,134 |   14,960 |          345 |           36,443 |  32,459 |  46,077 |
| Human proteome    |  20,652 |  13 MiB |      51 |             69 |     539 |    1,208 |      735 |          207 |            1,656 |   3,186 |   5,754 |
| Swiss-Prot        | 575,748 | 275 MiB |      51 |             68 |  12,472 |   33,858 |   18,139 |          206 |           44,380 |  46,527 |  83,155 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | fastahack (part) | SeqKit | pyfaidx |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | ---------------: | -----: | ------: |
| Human genome      |     194 | 2.9 GiB |    1.1% |           0.8% |    4.2% |     1.3% |     2.0% |         1.6% |             1.0% |   0.5% |    1.7% |
| Human transcripts | 254,070 | 459 MiB |    3.5% |           3.2% |    3.6% |     7.1% |     5.4% |         1.9% |             2.8% |  12.5% |    4.3% |
| Human proteome    |  20,652 |  13 MiB |    2.7% |           0.9% |    8.2% |     7.2% |     9.7% |        10.2% |             8.5% |   3.5% |    1.3% |
| Swiss-Prot        | 575,748 | 275 MiB |    1.8% |           1.1% |    2.4% |     4.6% |     0.5% |         2.4% |             5.4% |   6.4% |    3.4% |

</details>

The longest record is chromosome 1 in the genome and titin in the proteome. z-fasta copies a record through a fixed buffer. Tools that build the whole sequence in memory first pay for its length. A list of 1,000 records by name:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) |  SeqKit |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | ------: |
| Human transcripts | 254,070 | 459 MiB |  3.6 ms |        10.7 ms |  421 ms |   303 ms |   293 ms |       235 ms |  417 ms |
| Human proteome    |  20,652 |  13 MiB |  2.1 ms |         2.3 ms | 47.4 ms |  11.2 ms |  16.4 ms |       9.7 ms | 35.6 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  3.6 ms |        10.1 ms |  1.41 s |   412 ms |   358 ms |       147 ms |  735 ms |

<details><summary>Peak memory</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) |  noodles | rust-bio | samtools | seqtk (part) |   SeqKit |
| ----------------- | ------: | ------: | ------: | -------------: | -------: | -------: | -------: | -----------: | -------: |
| Human transcripts | 254,070 | 459 MiB | 1.1 MiB |        1.1 MiB | 46.9 MiB | 95.8 MiB | 60.7 MiB |      3.6 MiB |  133 MiB |
| Human proteome    |  20,652 |  13 MiB | 1.1 MiB |        0.9 MiB |  3.7 MiB |  5.5 MiB |  5.5 MiB |      2.9 MiB | 25.4 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 0.9 MiB |        0.9 MiB | 50.4 MiB |  104 MiB | 73.5 MiB |      2.9 MiB |  191 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          2.96x |    116x |    83.6x |    80.7x |        64.9x |   115x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          1.09x |   22.6x |    5.34x |    7.81x |        4.60x |  16.9x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          2.82x |    393x |     115x |    99.9x |        41.0x |   205x |

Peak memory:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          1.00x |   42.1x |    86.0x |    54.5x |        3.26x |   119x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          0.78x |   3.29x |    4.98x |    4.90x |        2.59x |  22.8x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          1.00x |   58.4x |     121x |    85.1x |        3.33x |   222x |

</details>

<details><summary>Page faults</summary>

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |     188 |            233 |  11,602 |   28,055 |   14,875 |          470 | 31,540 |
| Human proteome    |  20,652 |  13 MiB |     185 |            151 |     542 |    1,203 |      735 |          255 |  3,453 |
| Swiss-Prot        | 575,748 | 275 MiB |     130 |            149 |  12,472 |   33,850 |   18,139 |          254 | 47,379 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File              | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | seqtk (part) | SeqKit |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -----------: | -----: |
| Human transcripts | 254,070 | 459 MiB |    0.4% |           0.4% |   10.2% |     3.0% |     1.7% |         0.7% |   3.8% |
| Human proteome    |  20,652 |  13 MiB |    2.6% |           0.5% |    0.7% |     2.2% |    10.8% |         0.5% |   0.6% |
| Swiss-Prot        | 575,748 | 275 MiB |    9.7% |           0.4% |    3.2% |     4.4% |     1.8% |         1.4% |   3.8% |

</details>

## Reverse complement

1,000,000 bases from the middle of chromosome 1:

| File         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | pyfaidx |
| ------------ | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | ------: |
| Human genome |     194 | 2.9 GiB |  0.8 ms |         0.9 ms |  3.7 ms |   3.3 ms |   2.6 ms | 79.8 ms |

<details><summary>Peak memory</summary>

| File         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools |  pyfaidx |
| ------------ | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | -------: |
| Human genome |     194 | 2.9 GiB | 0.9 MiB |        0.9 MiB | 3.9 MiB |  3.9 MiB |  4.2 MiB | 20.8 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | pyfaidx |
| ------------ | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | ------: |
| Human genome |     194 | 2.9 GiB |   1.00x |          1.05x |   4.50x |    4.06x |    3.21x |   98.3x |

Peak memory:

| File         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | pyfaidx |
| ------------ | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | ------: |
| Human genome |     194 | 2.9 GiB |   1.00x |          1.00x |   4.55x |    4.56x |    4.87x |   24.1x |

</details>

<details><summary>Page faults</summary>

| File         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | pyfaidx |
| ------------ | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | ------: |
| Human genome |     194 | 2.9 GiB |      96 |             98 |     601 |      632 |      392 |   4,200 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File         | Records |    Size | z-fasta | z-fasta (.fai) | noodles | rust-bio | samtools | pyfaidx |
| ------------ | ------: | ------: | ------: | -------------: | ------: | -------: | -------: | ------: |
| Human genome |     194 | 2.9 GiB |    3.7% |           1.1% |    1.2% |     0.8% |     1.1% |    0.2% |

</details>

What turning costs z-fasta, on the same bases:

| File                           | Records |    Size | z-fasta | z-fasta (.fai) |
| ------------------------------ | ------: | ------: | ------: | -------------: |
| Human genome, how = plain      |     194 | 2.9 GiB |  0.8 ms |         0.8 ms |
| Human genome, how = complement |     194 | 2.9 GiB |  1.4 ms |         1.4 ms |
| Human genome, how = reverse    |     194 | 2.9 GiB |  0.7 ms |         0.8 ms |
| Human genome, how = rc         |     194 | 2.9 GiB |  0.9 ms |         0.8 ms |

## With a `.fai` instead

z-fasta reads a `.fai` too, only as far as the names it was asked for. The bigger the index, the more a `.zfi` saves:

| File              |   Records | `.zfi` time | `.fai` time | `.zfi` memory | `.fai` memory |
| ----------------- | --------: | ----------: | ----------: | ------------: | ------------: |
| Human genome      |       194 |      0.4 ms |      0.5 ms |       0.6 MiB |       0.6 MiB |
| Human transcripts |   254,070 |      0.5 ms |     10.5 ms |       0.6 MiB |       0.6 MiB |
| Human proteome    |    20,652 |      0.5 ms |      0.7 ms |       0.6 MiB |       0.6 MiB |
| Swiss-Prot        |   575,748 |      0.5 ms |      7.7 ms |       0.6 MiB |       0.6 MiB |
| 100 MiB           |       100 |      0.4 ms |      0.5 ms |       0.6 MiB |       0.6 MiB |
| 1,000 records     |     1,000 |      0.4 ms |      0.5 ms |       0.6 MiB |       0.6 MiB |
| 10,000 records    |    10,000 |      0.5 ms |      0.6 ms |       0.6 MiB |       0.6 MiB |
| 100,000 records   |   100,000 |      0.5 ms |      1.2 ms |       0.6 MiB |       0.6 MiB |
| 1,000,000 records | 1,000,000 |      0.5 ms |      8.2 ms |       0.6 MiB |       0.6 MiB |

## Uneven lines

A file whose lines differ in width has no `.fai` at all. A `.zfi` keeps the place of each line, so `get` works on it as on any other. The same 100,000 records, once in even lines and once in uneven ones:

| File                                    | Records |    Size | z-fasta |
| --------------------------------------- | ------: | ------: | ------: |
| 100,000 records, n = 1                  | 100,000 | 100 MiB |  0.4 ms |
| 100,000 records, n = 1000               | 100,000 | 100 MiB |  2.2 ms |
| 100,000 records, uneven lines, n = 1    | 100,000 | 100 MiB |  0.4 ms |
| 100,000 records, uneven lines, n = 1000 | 100,000 | 100 MiB |  4.7 ms |

<details><summary>Peak memory</summary>

| File                                    | Records |    Size | z-fasta |
| --------------------------------------- | ------: | ------: | ------: |
| 100,000 records, n = 1                  | 100,000 | 100 MiB | 0.8 MiB |
| 100,000 records, n = 1000               | 100,000 | 100 MiB | 1.1 MiB |
| 100,000 records, uneven lines, n = 1    | 100,000 | 100 MiB | 0.8 MiB |
| 100,000 records, uneven lines, n = 1000 | 100,000 | 100 MiB | 1.8 MiB |

</details>

## From Zig

The [Zig package](https://github.com/eneskemalergin/z-fasta/wiki/Library) reads the same index with the same code. A program that keeps a reader open pays for starting only once; this one starts afresh for each list of regions, as the command does:

| File                         | Records |    Size | z-fasta | z-fasta package |
| ---------------------------- | ------: | ------: | ------: | --------------: |
| Human genome, n = 1          |     194 | 2.9 GiB |  0.4 ms |          0.6 ms |
| Human genome, n = 1000       |     194 | 2.9 GiB |  1.8 ms |          1.8 ms |
| Human genome, n = 10000      |     194 | 2.9 GiB | 13.5 ms |         12.6 ms |
| Human transcripts, n = 1     | 254,070 | 459 MiB |  0.4 ms |          0.6 ms |
| Human transcripts, n = 1000  | 254,070 | 459 MiB |  3.2 ms |          3.5 ms |
| Human transcripts, n = 10000 | 254,070 | 459 MiB | 22.2 ms |         18.9 ms |

## Where z-fasta is not ahead

On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## Reproduce

```bash
tools/install.sh all                 # the other tools
bench/lib/corpus/make.sh all         # the real files, pinned by size and SHA-256
bench/lib/shapes/make.sh all         # the generated files
bench/get/run.sh release             # check, time, and write this page
```

<details><summary>How it was measured</summary>

Every tool's output is checked before anything is timed, and a tool is timed only where it was right. Each case is one zebrac batch, so all its tools see the same machine load. Every run is held to one CPU and 4G of memory, after one read of the input, so files come from the page cache; standard output is discarded unless the job is to write a file. The runner starts each tool through zexec, a small static program that records the time and peak memory of the tool alone: measured from the runner itself, no process can look smaller than the runner, or faster than its start. The runner gives the hardware counters. The kernel's peak counter can lag by up to 0.5 MiB. A figure or table shows the median of a case's runs. A multiple over several files is the geometric mean.

- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `load when batches started`: *6.23 to 10.95*
- `runs per case`: *5*

</details>

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `lookup`, one region of 50 bases:
  - `z-fasta`: *z-fasta get FASTA.zfi REGION*
  - `z-fasta (.fai)`: *z-fasta get FASTA REGION*
  - `noodles`: *noodles-adapter get FASTA REGION*
  - `rust-bio`: *rust-bio-adapter get FASTA REGION*
  - `samtools`: *samtools faidx FASTA REGION*
  - `bedtools`: *bedtools getfasta -fi FASTA -bed BED*
  - `SeqKit`: *seqkit faidx FASTA REGION*
  - `pyfaidx`: *faidx FASTA REGION*
  - `fastahack`: *fastahack -r DOTTED FASTA*
  - `seqtk`: *seqtk subseq FASTA BED*
- `requests`, many regions of 200 bases in one call:
  - `z-fasta`: *z-fasta get FASTA.zfi --bed BED*
  - `z-fasta (.fai)`: *z-fasta get FASTA --bed BED*
  - `noodles`: *noodles-adapter get FASTA --bed BED*
  - `rust-bio`: *rust-bio-adapter get FASTA --bed BED*
  - `samtools`: *samtools faidx -r REGIONS FASTA*
  - `bedtools`: *bedtools getfasta -fi FASTA -bed BED*
  - `SeqKit`: *seqkit faidx -l REGIONS FASTA*
  - `pyfaidx`: *faidx --bed BED FASTA*
  - `seqtk`: *seqtk subseq FASTA BED*
- `length`, one region of 100 to 1,000,000 bases:
  - `z-fasta`: *z-fasta get FASTA.zfi REGION*
  - `z-fasta (.fai)`: *z-fasta get FASTA REGION*
  - `noodles`: *noodles-adapter get FASTA REGION*
  - `rust-bio`: *rust-bio-adapter get FASTA REGION*
  - `samtools`: *samtools faidx FASTA REGION*
  - `bedtools`: *bedtools getfasta -fi FASTA -bed BED*
  - `SeqKit`: *seqkit faidx FASTA REGION*
  - `pyfaidx`: *faidx FASTA REGION*
  - `fastahack`: *fastahack -r DOTTED FASTA*
- `record`, the longest record, whole:
  - `z-fasta`: *z-fasta get FASTA.zfi REGION*
  - `z-fasta (.fai)`: *z-fasta get FASTA REGION*
  - `noodles`: *noodles-adapter get FASTA REGION*
  - `rust-bio`: *rust-bio-adapter get FASTA REGION*
  - `samtools`: *samtools faidx FASTA REGION*
  - `SeqKit`: *seqkit faidx FASTA REGION*
  - `pyfaidx`: *faidx FASTA REGION*
  - `fastahack`: *fastahack -r REGION FASTA*
  - `seqtk`: *seqtk subseq FASTA REGIONS*
- `names`, 1,000 whole records from a list of names:
  - `z-fasta`: *z-fasta get FASTA.zfi --names REGIONS*
  - `z-fasta (.fai)`: *z-fasta get FASTA --names REGIONS*
  - `noodles`: *noodles-adapter get FASTA --names REGIONS*
  - `rust-bio`: *rust-bio-adapter get FASTA --names REGIONS*
  - `samtools`: *samtools faidx -r REGIONS FASTA*
  - `SeqKit`: *seqkit faidx -l REGIONS FASTA*
  - `seqtk`: *seqtk subseq FASTA REGIONS*
- `rc`, the reverse complement of 1,000,000 bases:
  - `z-fasta`: *z-fasta get FASTA.zfi REGION --rc*
  - `z-fasta (.fai)`: *z-fasta get FASTA REGION --rc*
  - `noodles`: *noodles-adapter get FASTA REGION --rc*
  - `rust-bio`: *rust-bio-adapter get FASTA REGION --rc*
  - `samtools`: *samtools faidx -i FASTA REGION*
  - `pyfaidx`: *faidx --complement --reverse FASTA REGION*
- `turn`, 1,000,000 bases as they are, complemented, reversed, or both:
  - `z-fasta`: *z-fasta get FASTA.zfi REGION FLAG*
  - `z-fasta (.fai)`: *z-fasta get FASTA REGION FLAG*
- `uneven`, regions from the same sequence in even and in uneven lines:
  - `z-fasta`: *z-fasta get FASTA.zfi --bed BED*
- `package`, many regions through the Zig package:
  - `z-fasta`: *z-fasta get FASTA.zfi --bed BED*
  - `z-fasta package`: *z-fasta-library FASTA.zfi REGIONS*

</details>

<details><summary>Hardware counters (one region of 50 bases, geometric means over the real files)</summary>

| Tool           | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| -------------- | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta        |              0.0 |      0.29 |              2.0 |               0.5 |          35 |
| z-fasta (.fai) |              3.0 |      1.94 |              3.7 |               7.4 |          48 |
| noodles        |             56.5 |      2.12 |             34.5 |             111.1 |       1,605 |
| rust-bio       |            109.3 |      1.71 |            599.3 |             166.0 |       3,240 |
| samtools       |            126.5 |      1.70 |            461.5 |             265.9 |       2,323 |
| seqtk          |            944.4 |      2.50 |            765.5 |           1,419.4 |         980 |
| bedtools       |            265.8 |      1.40 |          2,107.1 |             849.7 |       6,114 |
| fastahack      |            291.7 |      1.32 |          2,014.2 |             682.1 |       4,483 |
| SeqKit         |            460.4 |      1.56 |          2,662.3 |             606.4 |       9,897 |
| pyfaidx        |          2,070.8 |      1.61 |         14,366.0 |           3,650.6 |      16,300 |

</details>
