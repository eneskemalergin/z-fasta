<!-- markdownlint-disable MD013 MD033 MD041 -->

# Indexing

> <sub>`z-fasta index` against 5 other tools that index a FASTA. This page is written by `bench/index/run.sh report` from its last measurements.</sub>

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

Indexing happens once per file, before any region can be read from it. There are two things to pay for: every byte has to be read to find the line ends, and every record needs a row. Most files are heavy in one of them: a genome is all bytes, a set of transcripts or proteins is all records.

## Findings

- **A genome:** a `.fai` for 3.1 billion bases takes 302 ms. The fastest other tool is SeqKit at 3.45x that, and samtools takes 8.08 s.
- **Many records:** a `.fai` for Swiss-Prot, 575,748 proteins, takes 137 ms; the fastest other tool is noodles at 2.12x.
- **Memory:** writing a `.fai` takes 0.8 MiB, whatever the file. Writing a `.zfi` takes 0.8 MiB to 3.8 MiB on the real files and 5.8 MiB with 1,000,000 records, since its table of names is built in memory.
- **A `.zfi` costs about the same:** 296 ms for the genome and 136 ms for Swiss-Prot.
- **Files a `.fai` cannot describe:** z-fasta refuses them and points to the `.zfi`. No `.fai` for them can be right, but some still get one from fastahack and pyfaidx, with exit status 0.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each indexer relative to z-fasta" width="100%">
</picture>

## Compared tools

| Tool         | Version | Writes | Checks that lines are even |
| ------------ | ------- | ------ | -------------------------- |
| z-fasta .fai | 0.4.2   | `.fai` | yes                        |
| z-fasta .zfi | 0.4.2   | `.zfi` | not needed                 |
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
| Human genome      |     194 | 2.9 GiB |       302 ms |       296 ms |  1.14 s |   8.08 s |           19.7 s | 1.04 s |         27.3 s |
| Human transcripts | 254,070 | 459 MiB |       127 ms |       178 ms |  330 ms |   1.62 s |           5.34 s | 1.53 s |         6.30 s |
| Human proteome    |  20,652 |  13 MiB |       6.2 ms |       6.7 ms | 12.9 ms |  57.1 ms |           254 ms | 116 ms |         365 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       137 ms |       136 ms |  292 ms |   1.25 s |           7.78 s | 2.82 s |         8.58 s |

<details><summary>Memory, multiples of z-fasta's, speed, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi |  noodles | samtools | fastahack (part) |   SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | -------: | -------: | ---------------: | -------: | -------------: |
| Human genome      |     194 | 2.9 GiB |      0.8 MiB |      0.8 MiB |  2.0 MiB |  3.2 MiB |          4.2 MiB | 19.1 MiB |        501 MiB |
| Human transcripts | 254,070 | 459 MiB |      0.8 MiB |      2.5 MiB | 47.0 MiB | 60.7 MiB |          271 MiB | 99.8 MiB |        176 MiB |
| Human proteome    |  20,652 |  13 MiB |      0.8 MiB |      2.1 MiB |  3.7 MiB |  5.4 MiB |         16.0 MiB | 22.1 MiB |       28.8 MiB |
| Swiss-Prot        | 575,748 | 275 MiB |      0.8 MiB |      3.8 MiB | 50.5 MiB | 73.4 MiB |          408 MiB |  128 MiB |        309 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        0.98x |   3.77x |    26.8x |            65.4x |  3.45x |          90.5x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        1.40x |   2.60x |    12.8x |            42.2x |  12.1x |          49.8x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        1.09x |   2.09x |    9.24x |            41.0x |  18.7x |          59.1x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        0.99x |   2.12x |    9.07x |            56.6x |  20.6x |          62.5x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |        1.00x |        1.00x |   2.38x |    3.87x |            5.08x |  23.0x |           605x |
| Human transcripts | 254,070 | 459 MiB |        1.00x |        3.02x |   56.7x |    73.3x |             327x |   121x |           212x |
| Human proteome    |  20,652 |  13 MiB |        1.00x |        2.53x |   4.49x |    6.51x |            19.3x |  26.6x |          34.8x |
| Swiss-Prot        | 575,748 | 275 MiB |        1.00x |        4.58x |   61.0x |    88.7x |             493x |   155x |           374x |

MiB of the file read per second:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |        9,957 |       10,167 |   2,644 |      372 |              152 |  2,889 |            110 |
| Human transcripts | 254,070 | 459 MiB |        3,622 |        2,579 |   1,391 |      282 |               86 |    299 |             73 |
| Human proteome    |  20,652 |  13 MiB |        2,118 |        1,948 |   1,013 |      229 |               52 |    113 |             36 |
| Swiss-Prot        | 575,748 | 275 MiB |        2,001 |        2,018 |     942 |      221 |               35 |     97 |             32 |

Page faults:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |          102 |          108 |      91 |      129 |              166 |  1,992 |      2,291,658 |
| Human transcripts | 254,070 | 459 MiB |          159 |          826 |  11,596 |   14,857 |           75,651 | 22,930 |         52,609 |
| Human proteome    |  20,652 |  13 MiB |          158 |          446 |     537 |      715 |            3,906 |  2,749 |          6,201 |
| Swiss-Prot        | 575,748 | 275 MiB |          159 |        1,363 |  12,498 |   18,155 |          117,009 | 30,907 |         87,702 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | fastahack (part) | SeqKit | pyfaidx (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ---------------: | -----: | -------------: |
| Human genome      |     194 | 2.9 GiB |         1.2% |         1.7% |    0.2% |     2.5% |             0.4% |   0.7% |           1.8% |
| Human transcripts | 254,070 | 459 MiB |         1.1% |        21.2% |    3.3% |     0.2% |             0.6% |   0.4% |           0.4% |
| Human proteome    |  20,652 |  13 MiB |         0.7% |         0.5% |    5.6% |     7.5% |             1.1% |   0.9% |           0.2% |
| Swiss-Prot        | 575,748 | 275 MiB |         2.7% |         0.6% |    0.8% |     0.6% |             1.3% |   1.2% |           0.4% |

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

| File              | Records |    `.fai` |     `.zfi` |
| ----------------- | ------: | --------: | ---------: |
| Human genome      |     194 |   6.3 KiB |    7.2 KiB |
| Human transcripts | 254,070 |  32.9 MiB |   34.8 MiB |
| Human proteome    |  20,652 | 810.3 KiB | 1006.7 KiB |
| Swiss-Prot        | 575,748 |  22.3 MiB |   27.0 MiB |

A `.zfi` also holds a table that leads from a name to its record, which is what makes [a lookup](../get/README.md) cost the same on any file. A file with uneven lines can only have a `.zfi`, which keeps the place of every line:

| File                          | Records |    Size | z-fasta .zfi |
| ----------------------------- | ------: | ------: | -----------: |
| 100,000 records, uneven lines | 100,000 | 100 MiB |       145 ms |

It peaks at 2.0 MiB.

## Where z-fasta is not ahead

On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## Reproduce

```bash
bench/index/run.sh release           # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *3*
- `spread of z-fasta between runs`: *1.6% in the middle case, 5% at most (fai, 1 GiB)*
- `load when batches started`: *3.06 to 6.87*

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
| z-fasta .fai |            362.5 |      2.81 |            462.1 |             366.6 |         142 |
| z-fasta .zfi |            351.7 |      2.74 |            741.0 |             373.6 |         483 |
| noodles      |          1,342.7 |      3.08 |            123.9 |           1,844.0 |       1,631 |
| samtools     |          4,852.4 |      1.54 |          1,920.2 |             981.5 |       2,233 |
| fastahack    |         30,288.5 |      2.74 |         11,724.2 |          19,440.3 |       8,704 |
| SeqKit       |          2,300.2 |      2.09 |          3,257.3 |           1,851.9 |       7,893 |
| pyfaidx      |         36,808.1 |      2.28 |         41,576.7 |          18,963.3 |      89,985 |

</details>
