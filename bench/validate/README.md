<!-- markdownlint-disable MD013 MD033 MD041 -->

# Validating

> <sub>`z-fasta validate` beside the two tools people use to check a FASTA. Neither does the same job: one checks letters, the other line widths. This page is written by `bench/validate/run.sh report` from its last measurements.</sub>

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

A broken FASTA rarely fails where it broke. It fails three tools later, or gives a wrong answer and no error at all. So the first question here is not speed but what a check would have caught.

## Findings

- **Defects noticed:** with one defect put into real records, in 15 ways, z-fasta noticed 600 of 600, samtools 360 of 600, and SeqKit 280 of 600.
- **Defects located:** z-fasta named the line of 560 of 600.
- **A genome:** a full check of 3.1 billion bases takes 362 ms. SeqKit takes 6.94 s and samtools 8.09 s for their part of it.
- **Memory:** 0.8 MiB to 10.6 MiB on the real files and 18.8 MiB with 1,000,000 records. It grows with the names, which all have to be remembered to find one used twice; the other two do not look for that.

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

The corpus files are valid, so the right answer to each is to accept it. The matrix holds small files that look unusual and are fine: a validator that stops on them cries wolf. Every option was also run on the real files, 90 checks in all, with the expected counts from `grep`, `tr`, and a regular expression: each alphabet, both schemas, the header and name limits, both index formats, `--strict`, `--fix --width`, and standard input.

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
| Human genome      |     194 | 2.9 GiB |  362 ms |          8.09 s |        6.94 s |
| Human transcripts | 254,070 | 459 MiB |  140 ms |          1.63 s |        724 ms |
| Human proteome    |  20,652 |  13 MiB |  9.5 ms |         51.9 ms |       83.1 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  211 ms |          1.25 s |        472 ms |

<details><summary>Memory, multiples of z-fasta's, speed, page faults, and spread</summary>

Peak memory:

| File              | Records |    Size |  z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | -------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  0.8 MiB |         3.1 MiB |       945 MiB |
| Human transcripts | 254,070 | 459 MiB |  5.8 MiB |        60.5 MiB |      72.0 MiB |
| Human proteome    |  20,652 |  13 MiB |  1.3 MiB |         5.4 MiB |      70.8 MiB |
| Swiss-Prot        | 575,748 | 275 MiB | 10.6 MiB |        73.5 MiB |      71.6 MiB |

Time as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |           22.4x |         19.2x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |           11.6x |         5.16x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |           5.48x |         8.76x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |           5.93x |         2.24x |

Peak memory as a multiple of z-fasta's:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   1.00x |           3.86x |        1,158x |
| Human transcripts | 254,070 | 459 MiB |   1.00x |           10.5x |         12.5x |
| Human proteome    |  20,652 |  13 MiB |   1.00x |           4.10x |         53.8x |
| Swiss-Prot        | 575,748 | 275 MiB |   1.00x |           6.91x |         6.73x |

MiB of the file read per second:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |   8,301 |             371 |           433 |
| Human transcripts | 254,070 | 459 MiB |   3,272 |             282 |           634 |
| Human proteome    |  20,652 |  13 MiB |   1,382 |             252 |           158 |
| Swiss-Prot        | 575,748 | 275 MiB |   1,303 |             220 |           582 |

Page faults:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |     106 |             128 |       239,419 |
| Human transcripts | 254,070 | 459 MiB |   2,011 |          14,857 |        16,533 |
| Human proteome    |  20,652 |  13 MiB |     304 |             715 |        16,201 |
| Swiss-Prot        | 575,748 | 275 MiB |   3,919 |          18,154 |        16,130 |

Spread between runs, half the distance between the quartiles of the time as a share of the median:

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |    1.6% |            0.3% |          1.2% |
| Human transcripts | 254,070 | 459 MiB |    0.9% |            0.5% |          0.5% |
| Human proteome    |  20,652 |  13 MiB |    1.1% |            5.9% |          0.9% |
| Swiss-Prot        | 575,748 | 275 MiB |    1.0% |            1.3% |          0.4% |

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
| Human genome      |     194 | 2.9 GiB |  436 ms |
| Human transcripts | 254,070 | 459 MiB |  226 ms |
| Human proteome    |  20,652 |  13 MiB | 14.6 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  351 ms |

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
| 100,000 records, uneven lines | 100,000 | 100 MiB |  171 ms |        165 ms |

Peak memory:

| File                          | Records |    Size | z-fasta | SeqKit (part) |
| ----------------------------- | ------: | ------: | ------: | ------------: |
| 100,000 records, uneven lines | 100,000 | 100 MiB | 2.8 MiB |      71.6 MiB |

## Where z-fasta is not ahead

- `fix, 100,000 records, uneven lines`: *SeqKit takes 0.97x z-fasta's time, 165 ms against 171 ms*

## Reproduce

```bash
bench/validate/run.sh release        # check, time, and write this page
```

It needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:

- `runs per case`: *3*
- `spread of z-fasta between runs`: *1.1% in the middle case, 9% at most (valid, 1 GiB)*
- `load when batches started`: *7.38 to 12.41*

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
| z-fasta  |            663.7 |      2.82 |          1,201.7 |             544.7 |         710 |
| samtools |          4,852.4 |      1.53 |          2,171.8 |           1,003.9 |       2,229 |
| SeqKit   |          5,588.4 |      2.96 |          1,729.8 |           1,278.4 |      31,891 |

</details>
