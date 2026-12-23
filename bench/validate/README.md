<!-- markdownlint-disable MD013 MD033 MD041 -->

# Validating

> <sub>`z-fasta validate` beside the two tools people use to check a FASTA. Neither does the same job: one checks letters, the other line widths. This page is written by `bench/validate/run.sh report` from its last measurements.</sub>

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

A broken FASTA rarely fails where it broke. It fails three tools later, or gives a wrong answer and no error at all. So the first question here is not speed but what a check would have caught.

## Findings

- **Defects noticed:** with one defect put into real records, in 15 ways, z-fasta noticed 600 of 600, samtools 360 of 600, and SeqKit 280 of 600.
- **Defects located:** z-fasta named the line of 560 of 600.
- **A genome:** a full check of 3.1 billion bases takes 276 ms. SeqKit takes 6.08 s and samtools 7.03 s for their part of it.
- **Memory:** 0.8 MiB to 5.1 MiB on the real files and 8.4 MiB with 1,000,000 records. Finding a name used twice takes 8 bytes for each name, up to 8 MiB, and more names go to a temporary file; the other two do not look for that.

## What each tool notices

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/defects-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/defects-light.png">
  <img src="results/figures/defects-light.png" alt="For each kind of defect, the share of files in which each tool noticed it and found its line" width="89%">
</picture>

Each bar is 40 files: the start of the human transcripts or the human proteome with one defect in a random place. The dark part is where the tool named the right line. Noticed means an exit status other than 0, or a warning. The kinds are what z-fasta checks for, so the figure says how much of that the other two cover. It is not a verdict on them: neither was made to validate.

- `SeqKit 2.14.0`: *`seq -v` checks letters against the alphabet it is told, and writes every record out again*
- `samtools 1.25`: *`faidx` checks that lines are even, since an index depends on it*

## Right answers

The corpus files are valid, so the right answer to each is to accept it. The matrix holds small files that look unusual and are fine: a validator that stops on them cries wolf. Every option was also run on the real files, 93 checks in all, with the expected counts from `grep`, `tr`, and a regular expression: each alphabet, both schemas, the header and name limits, both index formats, `--strict`, `--fix --width`, and standard input.

z-fasta was right on all 17 jobs timed here. So was every other tool on every file it was timed on.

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
| Human genome      |     194 | 2.9 GiB |  276 ms |          7.03 s |        6.08 s |
| Human transcripts | 254,070 | 459 MiB | 95.1 ms |          1.46 s |        645 ms |
| Human proteome    |  20,652 |  13 MiB |  6.7 ms |         46.3 ms |       72.5 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  112 ms |          1.13 s |        411 ms |

<details><summary>Memory, multiples of z-fasta's, speed, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB | 0.8 MiB |         3.1 MiB |       945 MiB |
| Human transcripts | 254,070 | 459 MiB | 2.8 MiB |        60.7 MiB |      71.2 MiB |
| Human proteome    |  20,652 |  13 MiB | 1.5 MiB |         5.4 MiB |      70.2 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 5.1 MiB |        73.5 MiB |      70.0 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |           25.5x |         22.1x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |           15.4x |         6.78x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |           6.89x |         10.8x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |           10.1x |         3.68x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |           4.11x |        1,234x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |           22.0x |         25.8x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |           3.59x |         46.3x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |           14.4x |         13.7x |

MiB of the file read per second:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  10,907 |             427 |           494 |
| Human transcripts | 254,070 | 459 MiB |   4,826 |             313 |           712 |
| Human proteome    |  20,652 |  13 MiB |   1,946 |             283 |           181 |
| Swiss-Prot        | 575,748 | 275 MiB |   2,460 |             243 |           669 |

Page faults:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |     108 |             129 |       239,542 |
| Human transcripts | 254,070 | 459 MiB |   1,181 |          14,859 |        16,379 |
| Human proteome    |  20,652 |  13 MiB |     345 |             716 |        16,132 |
| Swiss-Prot        | 575,748 | 275 MiB |   1,809 |          18,156 |        16,140 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |    0.9% |            0.4% |          1.0% |
| Human transcripts | 254,070 | 459 MiB |    2.0% |            0.6% |          3.4% |
| Human proteome    |  20,652 |  13 MiB |    1.0% |            6.4% |          0.8% |
| Swiss-Prot        | 575,748 | 275 MiB |    1.1% |            4.1% |          4.5% |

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
| Human genome      |     194 | 2.9 GiB |  426 ms |
| Human transcripts | 254,070 | 459 MiB |  197 ms |
| Human proteome    |  20,652 |  13 MiB | 12.2 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  278 ms |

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

Rewrapping the uneven file, against SeqKit's `seq -w 60`, which checks nothing on the way:

| File                          | Records |    Size | z-fasta | SeqKit (part) |
| ----------------------------- | ------: | ------: | ------: | ------------: |
| 100,000 records, uneven lines | 100,000 | 100 MiB | 91.6 ms |        143 ms |

Peak memory:

| File                          | Records |    Size | z-fasta | SeqKit (part) |
| ----------------------------- | ------: | ------: | ------: | ------------: |
| 100,000 records, uneven lines | 100,000 | 100 MiB | 3.0 MiB |      70.2 MiB |

## Where z-fasta is not ahead

On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.

## Reproduce

```bash
bench/validate/run.sh release        # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *3, 7, 21*
- `spread of z-fasta between runs`: *2.1% in the middle case, 14% at most (valid, 1 GiB)*
- `load when batches started`: *4.89 to 6.03*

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
| z-fasta  |            468.5 |      2.64 |            774.6 |             437.5 |         531 |
| samtools |          4,852.4 |      1.51 |          2,352.3 |           1,007.4 |       2,234 |
| SeqKit   |          5,516.8 |      2.93 |          1,823.0 |           1,267.8 |      31,792 |

</details>
