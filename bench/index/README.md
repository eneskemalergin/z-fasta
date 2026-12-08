<!-- markdownlint-disable MD013 MD033 MD041 -->

# Indexing

> <sub>`z-fasta index` against 5 other tools that index a FASTA. This page is written by `bench/index/run.sh report` from its last measurements.</sub>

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

Indexing happens once per file, before any region can be read from it. There are two things to pay for: every byte has to be read to find the line ends, and every record needs a row. Most files are heavy in one of them: a genome is all bytes, a set of transcripts or proteins is all records.

## Findings

- **A genome:** 3.1 billion bases take 298 ms. The fastest other tool is SeqKit at 3.52x that, and samtools takes 8.09 s.
- **Many records:** Swiss-Prot, 575,748 proteins, takes 132 ms; the fastest other tool is noodles at 2.30x.
- **Memory:** 0.9 MiB for a `.fai`, whatever the file, and 0.9 MiB to 10.6 MiB for a `.zfi`, whose table of names is built in memory.
- **A `.zfi` costs about the same:** 292 ms for the genome and 139 ms for Swiss-Prot.
- **Files a `.fai` cannot describe:** z-fasta refuses them and points to the `.zfi`. Some of them still get a `.fai` from fastahack and pyfaidx, and it leads to the wrong bases.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each indexer relative to z-fasta" width="100%">
</picture>

## Compared tools

| Tool           | Version | Writes | Checks that lines are even |
| -------------- | ------- | ------ | -------------------------- |
| z-fasta        | 0.4.2   | `.fai` | yes                        |
| z-fasta (.zfi) | 0.4.2   | `.zfi` | not needed                 |
| noodles        | 0.70.0  | `.fai` | yes                        |
| samtools       | 1.25    | `.fai` | yes                        |
| SeqKit         | 2.14.0  | `.fai` | yes                        |
| fastahack      | 1.0.0   | `.fai` | no                         |
| pyfaidx        | 0.9.4   | `.fai` | no                         |

rust-bio reads a `.fai` but has no command or function that makes one, so it is not here.

## Right answers

The expected `.fai` is written from each file's text by a separate program, and equals samtools' on the four real files. A `.zfi` is decoded from its bytes by another, and each record and line in it compared with the FASTA. The matrix holds small files where tools part ways. Those between the two rules have no right `.fai`; a `.zfi` can describe the ones whose lines are merely uneven.

z-fasta was right on all 25 of its checks. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="100%">
</picture>

| Tool           | Given | Refused | Answered, exit 0 | Crashed |
| -------------- | ----: | ------: | ---------------: | ------: |
| z-fasta        |     8 |       8 |                0 |       0 |
| z-fasta (.zfi) |     8 |       8 |                0 |       0 |
| noodles        |     8 |       8 |                0 |       0 |
| samtools       |     8 |       8 |                0 |       0 |
| fastahack      |     8 |       3 |                3 |       2 |
| SeqKit         |     8 |       8 |                0 |       0 |
| pyfaidx        |     8 |       7 |                1 |       0 |

## The real files

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/files-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/files-light.png">
  <img src="results/figures/files-light.png" alt="Time and memory of indexing each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta | z-fasta (.zfi) | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |  298 ms |         292 ms |  1.16 s |   8.09 s |           19.7 s | 1.05 s |         26.6 s |
| Human transcripts | 254,070 | 459 MiB |  126 ms |         165 ms |  345 ms |   1.66 s |           5.58 s | 1.56 s |         6.60 s |
| Human proteome    |  20,652 |  13 MiB |  5.9 ms |         7.0 ms | 13.2 ms |  57.0 ms |           255 ms | 114 ms |         375 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  132 ms |         139 ms |  304 ms |   1.28 s |           8.02 s | 2.93 s |         8.79 s |

<details><summary>Peak memory</summary>

| File              | Records |    Size | z-fasta | z-fasta (.zfi) |  noodles | samtools | fastahack (part) |   SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | ------: | -------------: | -------: | -------: | ---------------: | -------: | -------------: |
| Human genome      |     194 | 2.9 GiB | 0.9 MiB |        0.9 MiB |  2.2 MiB |  3.2 MiB |          4.2 MiB | 19.3 MiB |        501 MiB |
| Human transcripts | 254,070 | 459 MiB | 0.9 MiB |        3.8 MiB | 46.9 MiB | 60.6 MiB |          270 MiB | 98.5 MiB |        176 MiB |
| Human proteome    |  20,652 |  13 MiB | 0.9 MiB |        2.1 MiB |  3.6 MiB |  5.5 MiB |         16.0 MiB | 22.1 MiB |       28.8 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 0.9 MiB |        6.6 MiB | 50.4 MiB | 73.4 MiB |          408 MiB |  127 MiB |        309 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File              | Records |    Size | z-fasta | z-fasta (.zfi) | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |          0.98x |   3.88x |    27.1x |            66.1x |  3.52x |          89.2x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          1.31x |   2.74x |    13.2x |            44.3x |  12.3x |          52.3x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          1.17x |   2.22x |    9.60x |            43.0x |  19.2x |          63.2x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          1.05x |   2.30x |    9.69x |            60.8x |  22.2x |          66.6x |

Peak memory:

| File              | Records |    Size | z-fasta | z-fasta (.zfi) | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |          1.00x |   2.49x |    3.69x |            4.87x |  22.4x |           581x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |          4.38x |   54.3x |    70.2x |             313x |   114x |           204x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |          2.45x |   4.20x |    6.32x |            18.5x |  25.5x |          33.4x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |          7.62x |   58.4x |    85.0x |             473x |   147x |           358x |

</details>

<details><summary>MiB of the file read per second</summary>

| File              | Records |    Size | z-fasta | z-fasta (.zfi) | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |  10,079 |         10,298 |   2,598 |      371 |              152 |  2,863 |            113 |
| Human transcripts | 254,070 | 459 MiB |   3,638 |          2,783 |   1,330 |      276 |               82 |    295 |             69 |
| Human proteome    |  20,652 |  13 MiB |   2,207 |          1,879 |     993 |      230 |               51 |    115 |             35 |
| Swiss-Prot        | 575,748 | 275 MiB |   2,084 |          1,982 |     904 |      215 |               34 |     94 |             31 |

</details>

<details><summary>Page faults</summary>

| File              | Records |    Size | z-fasta | z-fasta (.zfi) | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |     102 |            108 |      85 |      130 |              165 |  2,063 |      2,291,657 |
| Human transcripts | 254,070 | 459 MiB |     159 |          1,136 |  11,592 |   14,856 |           75,651 | 22,734 |         52,610 |
| Human proteome    |  20,652 |  13 MiB |     158 |            471 |     534 |      717 |            3,906 |  2,688 |          6,199 |
| Swiss-Prot        | 575,748 | 275 MiB |     159 |          2,066 |  12,494 |   18,154 |          117,011 | 30,783 |         87,702 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File              | Records |    Size | z-fasta | z-fasta (.zfi) | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | ------: | -------------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |    3.5% |           3.2% |    1.1% |     0.4% |             1.1% |   1.3% |           1.8% |
| Human transcripts | 254,070 | 459 MiB |    8.3% |          11.3% |    3.3% |     0.1% |             4.6% |   2.2% |           4.0% |
| Human proteome    |  20,652 |  13 MiB |    0.7% |           1.0% |    1.1% |     5.4% |             1.4% |   1.1% |           1.5% |
| Swiss-Prot        | 575,748 | 275 MiB |    3.3% |          10.9% |    0.4% |     0.4% |             2.4% |   6.1% |           4.0% |

</details>

## What a tool pays for

Each figure moves one thing. First the size of the file, always with 100 records in it:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/size-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/size-light.png">
  <img src="results/figures/size-light.png" alt="Time and peak memory of indexing as the file grows from 1 MiB to 1 GiB" width="100%">
</picture>

Then the number of records, always in 100 MiB:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/records-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/records-light.png">
  <img src="results/figures/records-light.png" alt="Time and peak memory of indexing as the number of records grows from 100 to 1,000,000" width="100%">
</picture>

A line that is flat on the left of the second figure and climbs on the right belongs to a tool that pays for records. Its memory climbs too when it keeps every row until the end.

## `.fai` or `.zfi`

| File              | Records |    `.fai` |     `.zfi` |
| ----------------- | ------: | --------: | ---------: |
| Human genome      |     194 |   6.3 KiB |    7.2 KiB |
| Human transcripts | 254,070 |  32.9 MiB |   34.8 MiB |
| Human proteome    |  20,652 | 810.3 KiB | 1006.7 KiB |
| Swiss-Prot        | 575,748 |  22.3 MiB |   27.0 MiB |

A `.zfi` also holds a table that leads from a name to its record, which is what makes [a lookup](../get/README.md) cost the same on any file. A file with uneven lines can only have a `.zfi`; indexing 100 MiB of sequence in uneven lines takes 145 ms and 2.8 MiB.

## Where z-fasta is not ahead

On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## Reproduce

```bash
tools/install.sh all                 # the other tools
bench/lib/corpus/make.sh all         # the real files, pinned by size and SHA-256
bench/lib/shapes/make.sh all         # the generated files
bench/index/run.sh release           # check, time, and write this page
```

<details><summary>How it was measured</summary>

Every tool's output is checked before anything is timed, and a tool is timed only where it was right. Each case is one zebrac batch, so all its tools see the same machine load. Every run is held to one CPU and 4G of memory, after one read of the input, so files come from the page cache; standard output is discarded unless the job is to write a file. The runner starts each tool through zexec, a small static program that records the time and peak memory of the tool alone: measured from the runner itself, no process can look smaller than the runner, or faster than its start. The runner gives the hardware counters. The kernel's peak counter can lag by up to 0.5 MiB. A figure or table shows the median of a case's runs. A multiple over several files is the geometric mean.

- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `load when batches started`: *5.92 to 9.94*
- `runs per case`: *3*

</details>

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `fai`, one index, a `.fai` from every tool:
  - `z-fasta`: *z-fasta index --emit-fai FASTA > FASTA.fai*
  - `z-fasta (.zfi)`: *z-fasta index FASTA*
  - `noodles`: *noodles-adapter index FASTA*
  - `samtools`: *samtools faidx FASTA*
  - `SeqKit`: *seqkit faidx FASTA*
  - `fastahack`: *fastahack -i FASTA*
  - `pyfaidx`: *faidx FASTA --no-output*
- `uneven`, a file with uneven lines, which only a `.zfi` can describe:
  - `z-fasta (.zfi)`: *z-fasta index FASTA*

</details>

<details><summary>Hardware counters (one index, a `.fai` from every tool, geometric means over the real files)</summary>

| Tool           | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| -------------- | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta        |            360.8 |      2.97 |            501.3 |             372.0 |         142 |
| z-fasta (.zfi) |            345.9 |      2.71 |            761.8 |             373.0 |         588 |
| noodles        |          1,346.6 |      2.99 |            143.8 |           1,849.2 |       1,601 |
| samtools       |          4,852.4 |      1.52 |          2,168.7 |           1,008.9 |       2,239 |
| fastahack      |         30,288.5 |      2.69 |         12,680.4 |          19,474.3 |       8,691 |
| SeqKit         |          2,283.2 |      2.03 |          3,429.5 |           1,858.9 |       7,893 |
| pyfaidx        |         36,839.2 |      2.24 |         43,301.8 |          19,160.7 |      89,978 |

</details>
