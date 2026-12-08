<!-- markdownlint-disable MD013 MD033 MD041 -->

# Validating

> <sub>`z-fasta validate` beside the two tools people use to check a FASTA. Neither does the same job: one checks letters, the other line widths. This page is written by `bench/validate/run.sh report` from its last measurements.</sub>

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

A broken FASTA rarely fails where it broke. It fails three tools later, or gives a wrong answer and no error at all. So the first question here is not speed but what a check would have caught.

## Findings

- **Defects noticed:** with one defect put into real records, in 15 ways, z-fasta noticed 600 of 600, samtools 360 of 600, and SeqKit 280 of 600.
- **Defects located:** z-fasta named the line of 560 of 600.
- **A genome:** a full check of 3.1 billion bases takes 362 ms. SeqKit takes 7.05 s and samtools 8.13 s for their part of it.
- **Memory:** 0.8 MiB to 18.8 MiB. It grows with the number of names, which all have to be remembered to find one used twice.

## What each tool notices

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/defects-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/defects-light.png">
  <img src="results/figures/defects-light.png" alt="For each kind of defect, the share of files in which each tool noticed it and found its line" width="89%">
</picture>

Each bar is 40 files: the start of the human transcripts or the human proteome with one defect in a random place. The dark part is where the tool named the right line. Noticed means an exit status other than 0, or a warning.

- `SeqKit 2.14.0`: *`seq -v` checks letters against the alphabet it is told, and writes every record out again*
- `samtools 1.25`: *`faidx` checks that lines are even, since an index depends on it*

## Right answers

The corpus files are valid, so the right answer to each is to accept it. The matrix holds small files that look unusual and are fine: a validator that stops on them cries wolf. Every option was also run on the real files, 90 checks in all, with the expected counts from `grep`, `tr`, and a regular expression: each alphabet, both schemas, the header and name limits, both index formats, `--strict`, `--fix --width`, and standard input.

z-fasta was right on all 17 of its checks. So was every other tool on every file it was timed on.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small awkward inputs" width="61%">
</picture>

## The real files

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/files-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/files-light.png">
  <img src="results/figures/files-light.png" alt="Time and memory of validating each real file" width="100%">
</picture>

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  362 ms |          8.13 s |        7.05 s |
| Human transcripts | 254,070 | 459 MiB |  157 ms |          1.65 s |        744 ms |
| Human proteome    |  20,652 |  13 MiB | 13.7 ms |         59.8 ms |        110 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  214 ms |          1.26 s |        472 ms |

<details><summary>Peak memory</summary>

| File              | Records |    Size |  z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  0.8 MiB |         3.2 MiB |       945 MiB |
| Human transcripts | 254,070 | 459 MiB |  5.8 MiB |        60.6 MiB |      72.9 MiB |
| Human proteome    |  20,652 |  13 MiB |  1.3 MiB |         5.5 MiB |      71.9 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 10.6 MiB |        73.5 MiB |      72.1 MiB |

</details>

<details><summary>Time and memory as multiples of z-fasta's</summary>

Time:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |           22.5x |         19.5x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |           10.5x |         4.74x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |           4.36x |         8.01x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |           5.89x |         2.20x |

Peak memory:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |           3.94x |        1,181x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |           10.5x |         12.7x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |           4.20x |         55.2x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |           6.92x |         6.80x |

</details>

<details><summary>MiB of the file read per second</summary>

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   8,311 |             370 |           426 |
| Human transcripts | 254,070 | 459 MiB |   2,921 |             278 |           617 |
| Human proteome    |  20,652 |  13 MiB |     955 |             219 |           119 |
| Swiss-Prot        | 575,748 | 275 MiB |   1,282 |             217 |           582 |

</details>

<details><summary>Page faults</summary>

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |     107 |             128 |       239,466 |
| Human transcripts | 254,070 | 459 MiB |   2,011 |          14,856 |        16,395 |
| Human proteome    |  20,652 |  13 MiB |     303 |             716 |        16,171 |
| Swiss-Prot        | 575,748 | 275 MiB |   3,919 |          18,154 |        15,980 |

</details>

<details><summary>Spread between runs</summary>

Half the distance between the quartiles of the time, as a share of the median:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |    5.1% |            0.5% |          0.4% |
| Human transcripts | 254,070 | 459 MiB |   15.7% |            0.4% |          4.1% |
| Human proteome    |  20,652 |  13 MiB |    0.1% |            5.8% |          5.8% |
| Swiss-Prot        | 575,748 | 275 MiB |   26.9% |            6.5% |         24.8% |

</details>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/isocost-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/isocost-light.png">
  <img src="results/figures/isocost-light.png" alt="Time and peak memory of each tool relative to z-fasta" width="100%">
</picture>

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

## With the index, and with repair

`--index` compares the file with its index in the same pass. The other tools have nothing like it:

| File              | Records |    Size | z-fasta |
| ----------------- | ------: | ------: | ------: |
| Human genome      |     194 | 2.9 GiB |  425 ms |
| Human transcripts | 254,070 | 459 MiB |  234 ms |
| Human proteome    |  20,652 |  13 MiB | 14.9 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  364 ms |

`--fix` writes a repaired copy in the same pass. It repairs layout and never touches bases, so a defect that needs a decision is reported again:

| Defect                                | Code                           | After `--fix`   |
| ------------------------------------- | ------------------------------ | --------------- |
| a line longer than the first          | `format.inconsistent_wrapping` | repaired        |
| a short line before the last          | `format.inconsistent_wrapping` | repaired        |
| a blank line inside a record          | `format.blank_sequence_line`   | repaired        |
| CRLF on one line only                 | `format.mixed_line_endings`    | repaired        |
| spaces at the end of a line           | `format.sequence_whitespace`   | repaired        |
| a space inside a line                 | `format.sequence_whitespace`   | repaired        |
| a letter outside the alphabet         | `sequence.invalid_symbol`      | reported again  |
| a digit in the sequence               | `sequence.invalid_symbol`      | reported again  |
| a control byte in the sequence        | `fasta.sequence_control_byte`  | no copy written |
| a header that lost its >              | `sequence.invalid_symbol`      | reported again  |
| a header joined to the line before it | `fasta.sequence_header_marker` | no copy written |
| a header with no name                 | `fasta.empty_identifier`       | reported again  |
| a name used twice                     | `fasta.duplicate_identifier`   | reported again  |
| a record with no sequence             | `fasta.empty_record`           | reported again  |
| text before the first header          | `fasta.content_before_header`  | no copy written |

Rewrapping the uneven file, against SeqKit's `seq -w 60`:

| File                          | Records |    Size | z-fasta | SeqKit (part) |
| ----------------------------- | ------: | ------: | ------: | ------------: |
| 100,000 records, uneven lines | 100,000 | 100 MiB |  180 ms |        170 ms |

## Where z-fasta is not ahead

- `fix, 100,000 records, uneven lines`: *SeqKit takes 0.94x z-fasta's time, 170 ms against 180 ms*

## Reproduce

```bash
tools/install.sh all                 # the other tools
bench/lib/corpus/make.sh all         # the real files, pinned by size and SHA-256
bench/lib/shapes/make.sh all         # the generated files
bench/validate/run.sh release        # check, time, and write this page
```

<details><summary>How it was measured</summary>

Every tool's output is checked before anything is timed, and a tool is timed only where it was right. Each case is one zebrac batch, so all its tools see the same machine load. Every run is held to one CPU and 4G of memory, after one read of the input, so files come from the page cache; standard output is discarded unless the job is to write a file. The runner starts each tool through zexec, a small static program that records the time and peak memory of the tool alone: measured from the runner itself, no process can look smaller than the runner, or faster than its start. The runner gives the hardware counters. The kernel's peak counter can lag by up to 0.5 MiB. A figure or table shows the median of a case's runs. A multiple over several files is the geometric mean.

- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `load when batches started`: *6.70 to 10.12*
- `runs per case`: *3*

</details>

<details><summary>Commands</summary>

`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.

- `valid`, a valid file:
  - `z-fasta`: *z-fasta validate FASTA*
  - `SeqKit`: *seqkit seq -v -t TYPE -j 1 FASTA*
  - `samtools`: *samtools faidx FASTA*
- `index`, a valid file together with its index:
  - `z-fasta`: *z-fasta validate --index=FASTA.fai FASTA*
- `fix`, a file with uneven lines, rewrapped at 60:
  - `z-fasta`: *z-fasta validate --fix -o FASTA.fixed FASTA*
  - `SeqKit`: *seqkit seq -w 60 -j 1 FASTA > FASTA.fixed*

</details>

<details><summary>Hardware counters (a valid file, geometric means over the real files)</summary>

| Tool     | Instructions (M) | Per cycle | Cache misses (k) | Branch misses (k) | Page faults |
| -------- | ---------------: | --------: | ---------------: | ----------------: | ----------: |
| z-fasta  |            676.1 |      2.49 |          1,455.7 |             699.1 |         711 |
| samtools |          4,852.4 |      1.47 |          2,669.4 |           1,011.8 |       2,230 |
| SeqKit   |          5,467.0 |      2.65 |          2,446.0 |           1,330.2 |      31,737 |

</details>
