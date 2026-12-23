<!-- markdownlint-disable MD013 MD033 MD041 -->

# Indexing

> <sub>`z-fasta index` against 5 other tools that index a FASTA. This page is written by `bench/index/run.sh report` from its last measurements.</sub>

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

Indexing happens once per file, before any region can be read from it. There are two things to pay for: every byte has to be read to find the line ends, and every record needs a row. Most files are heavy in one of them: a genome is all bytes, a set of transcripts or proteins is all records.

## Findings

- **A genome:** a `.fai` for 3.1 billion bases takes 261 ms. The fastest other tool is SeqKit at 3.79x that, and samtools takes 7.27 s.
- **Many records:** a `.fai` for Swiss-Prot, 575,748 proteins, takes 87.2 ms; the fastest other tool is noodles at 3.03x.
- **Memory:** writing a `.fai` takes 1.0 MiB to 1.3 MiB, whatever the file. Writing a `.zfi` takes 1.0 MiB to 2.5 MiB on the real files and 2.5 MiB with 1,000,000 records, since its table of names is built one part at a time.
- **A `.zfi`,** with every letter counted for `stats` on the way, takes 294 ms for the genome and 113 ms for Swiss-Prot.
- **Files a `.fai` cannot describe:** z-fasta refuses them and points to the `.zfi`. No `.fai` for them can be right, but some still get one from fastahack and pyfaidx, with exit status 0.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each indexer relative to z-fasta" width="100%">
</picture>

## Compared tools

| Tool         | Version | Writes | Checks that lines are even |
| ------------ | ------- | ------ | -------------------------- |
| z-fasta .fai | 0.5.0   | `.fai` | yes                        |
| z-fasta .zfi | 0.5.0   | `.zfi` | not needed                 |
| noodles      | 0.70.0  | `.fai` | yes                        |
| samtools     | 1.25    | `.fai` | yes                        |
| SeqKit       | 2.14.0  | `.fai` | yes                        |
| fastahack    | 1.0.0   | `.fai` | no                         |
| pyfaidx      | 0.9.4   | `.fai` | no                         |

rust-bio reads a `.fai` but has no command or function that makes one, so it is not here.

## Right answers

The expected `.fai` is written from each file's text by a separate program, and equals samtools' on the four real files. A `.zfi` is decoded from its bytes by another, and each record and line in it compared with the FASTA. The matrix holds small files where tools part ways. Those between the two rules have no right `.fai`; a `.zfi` can describe the ones whose lines are merely uneven.

z-fasta was right on all 25 jobs timed here. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="100%">
</picture>

The second block of the matrix, counted. Those inputs have no right answer, so a tool has to refuse; a tool that reads around the damage and is still right counts as well:

| Tool         | Inputs to refuse | Refused, or still right | Wrong, exit 0 | Crashed |
| ------------ | ---------------: | ----------------------: | ------------: | ------: |
| z-fasta .fai |                8 |                       8 |             0 |       0 |
| z-fasta .zfi |                8 |                       8 |             0 |       0 |
| noodles      |                8 |                       8 |             0 |       0 |
| samtools     |                8 |                       8 |             0 |       0 |
| fastahack    |                8 |                       3 |             3 |       2 |
| SeqKit       |                8 |                       8 |             0 |       0 |
| pyfaidx      |                8 |                       7 |             1 |       0 |

## The real files

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/files-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/files-light.png">
  <img src="results/figures/files-light.png" alt="Time and memory of indexing each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |       261 ms |       294 ms |  1.11 s |   7.27 s |           20.4 s | 988 ms |         26.5 s |
| Human transcripts | 254,070 | 459 MiB |      93.5 ms |      79.0 ms |  297 ms |   1.51 s |           5.18 s | 1.46 s |         5.75 s |
| Human proteome    |  20,652 |  13 MiB |       5.3 ms |       6.6 ms | 13.3 ms |  53.0 ms |           255 ms | 115 ms |         371 ms |
| Swiss-Prot        | 575,748 | 275 MiB |      87.2 ms |       113 ms |  264 ms |   1.19 s |           7.65 s | 2.68 s |         8.12 s |

<details><summary>Memory, multiples of z-fasta's, speed, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi |  noodles | samtools | fastahack (part) |   SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | ---------------: | -------: | -------------: |
| Human genome      |     194 | 2.9 GiB |      1.0 MiB |      1.0 MiB |  2.0 MiB |  3.2 MiB |          4.2 MiB | 18.5 MiB |        501 MiB |
| Human transcripts | 254,070 | 459 MiB |      1.3 MiB |      2.5 MiB | 47.0 MiB | 60.5 MiB |          271 MiB | 96.7 MiB |        176 MiB |
| Human proteome    |  20,652 |  13 MiB |      1.3 MiB |      1.3 MiB |  3.7 MiB |  5.4 MiB |         16.0 MiB | 21.0 MiB |       28.8 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      1.3 MiB |      2.5 MiB | 50.5 MiB | 73.5 MiB |          408 MiB |  128 MiB |        309 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.13x |   4.27x |    27.9x |            78.2x |  3.79x |           101x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        0.85x |   3.18x |    16.2x |            55.5x |  15.6x |          61.5x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.26x |   2.52x |    10.1x |            48.6x |  21.9x |          70.6x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.29x |   3.03x |    13.7x |            87.8x |  30.8x |          93.1x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.00x |   1.92x |    3.17x |            4.14x |  18.2x |           494x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.99x |   37.1x |    47.8x |             214x |  76.4x |           139x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.00x |   2.93x |    4.30x |            12.6x |  16.6x |          22.8x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        1.99x |   39.9x |    58.0x |             322x |   101x |           244x |

MiB of the file read per second:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |       11,523 |       10,205 |   2,699 |      414 |              147 |  3,043 |            114 |
| Human transcripts | 254,070 | 459 MiB |        4,908 |        5,808 |   1,545 |      304 |               89 |    315 |             80 |
| Human proteome    |  20,652 |  13 MiB |        2,490 |        1,973 |     986 |      247 |               51 |    114 |             35 |
| Swiss-Prot        | 575,748 | 275 MiB |        3,153 |        2,442 |   1,039 |      230 |               36 |    102 |             34 |

Page faults:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |          107 |          113 |      92 |      131 |              166 |  2,028 |      2,291,658 |
| Human transcripts | 254,070 | 459 MiB |          163 |          539 |  11,597 |   14,857 |           75,652 | 22,498 |         52,610 |
| Human proteome    |  20,652 |  13 MiB |          163 |          185 |     538 |      717 |            3,906 |  2,710 |          6,201 |
| Swiss-Prot        | 575,748 | 275 MiB |          163 |          543 |  12,500 |   18,155 |          117,011 | 30,964 |         87,702 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |         6.1% |        10.6% |    9.1% |     1.2% |             7.0% |  18.3% |           3.6% |
| Human transcripts | 254,070 | 459 MiB |         3.8% |         4.7% |    3.3% |     2.2% |             4.4% |   5.9% |           2.7% |
| Human proteome    |  20,652 |  13 MiB |         4.6% |         6.1% |    4.3% |     6.1% |             5.1% |   5.2% |           4.9% |
| Swiss-Prot        | 575,748 | 275 MiB |         7.7% |         4.8% |    0.7% |     2.4% |             1.0% |   1.3% |           7.5% |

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

A line that is flat on the left of the second figure and climbs on the right belongs to a tool that pays for records. Its memory climbs too when it keeps something for each until the end: every row in most tools, the table of names in z-fasta's `.zfi`. z-fasta's `.fai` keeps nothing.

## `.fai` or `.zfi`

| File              | Records |    `.fai` |    `.zfi` |
| ----------------- | ------: | --------: | --------: |
| Human genome      |     194 |   6.3 KiB |  21.3 KiB |
| Human transcripts | 254,070 |  32.9 MiB |   5.1 MiB |
| Human proteome    |  20,652 | 810.3 KiB | 425.4 KiB |
| Swiss-Prot        | 575,748 |  22.3 MiB |  11.6 MiB |

A `.zfi` also holds a table that leads from a name to its record, which is what makes [a lookup](../get/README.md) cost the same on any file. A file with uneven lines can only have a `.zfi`, which keeps the place of every line:

| File                          | Records |    Size | z-fasta .zfi |
| ----------------------------- | ------: | ------: | -----------: |
| 100,000 records, uneven lines | 100,000 | 100 MiB |       167 ms |

It peaks at 2.7 MiB.

## Where z-fasta is not ahead

On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## Reproduce

```bash
bench/index/run.sh release           # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *3, 7, 21*
- `spread of z-fasta between runs`: *6.1% in the middle case, 21% at most (fai, 1,000,000 records)*
- `load when batches started`: *5.68 to 16.29*

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `fai`, one index, a `.fai` from every tool:
  - `z-fasta .fai`: *z-fasta index --emit-fai FASTA > FASTA.fai*
  - `z-fasta .zfi`: *z-fasta index FASTA*
  - `noodles`: *noodles-adapter index FASTA*
  - `samtools`: *samtools faidx FASTA*
  - `SeqKit`: *seqkit faidx FASTA*
  - `fastahack`: *fastahack -i FASTA*
  - `pyfaidx`: *faidx FASTA --no-output*
- `uneven`, a file with uneven lines, which only a `.zfi` can describe:
  - `z-fasta .zfi`: *z-fasta index FASTA*

</details>

<details><summary>Hardware counters (one index, a `.fai` from every tool, geometric means over the real files)</summary>

| Tool         | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| ------------ | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta .fai |            276.6 |      2.97 |            616.0 |             288.0 |         147 |
| z-fasta .zfi |            429.6 |      3.11 |            824.0 |             542.0 |         280 |
| noodles      |          1,342.7 |      3.01 |            189.2 |           1,852.8 |       1,637 |
| samtools     |          4,852.4 |      1.47 |          2,837.8 |           1,041.7 |       2,244 |
| fastahack    |         30,288.4 |      2.48 |         19,949.6 |          19,740.5 |       8,704 |
| SeqKit       |          2,288.3 |      1.86 |          4,204.4 |           1,915.1 |       7,866 |
| pyfaidx      |         36,806.2 |      2.17 |         56,554.9 |          20,508.0 |      89,985 |

</details>
