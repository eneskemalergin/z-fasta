# Getting Started

This is the whole of z-fasta on one tiny file: check it, index it, take sequence out of it, and describe it. Every command below was run to make this page, and the output is what it printed. [Install z-fasta](Installation) first if you have not.

## 1. A FASTA to work on

Save this as `example.fa`:

<!-- file: example.fa -->
```text
>chr1 chromosome one
ACGTACGTAC
GGCCTTAAGG
TTGCA
>chr2
GATTACAGAT
TACA
```

Two records, each with a header line and its sequence on lines of ten bases. z-fasta knows them by the first word of the header, `chr1` and `chr2`.

## 2. Check it

```console
$ z-fasta validate example.fa
OK example.fa: no findings
complete: examined 71 bytes, 7 lines, 2 records, 39 symbols; nucleotide alphabet chosen from 39 symbols
```

Nothing was found, and the second line says what was read. For a look at a file with problems, see [Validation and repair](Validation-and-Repair).

## 3. Index it

```console
$ z-fasta index example.fa
wrote example.fa.zfi (2 sequences)
$ ls
example.fa
example.fa.zfi
```

The index, `example.fa.zfi`, sits beside the FASTA. The other commands find it there by its name, so keep the two together, and rebuild it whenever the FASTA changes.

## 4. Take out a record

```console
$ z-fasta get example.fa chr2
>chr2
GATTACAGATTACA
```

The two lines of ten and four bases came out as one, because output is wrapped at 60.

## 5. Take out a region

```console
$ z-fasta get example.fa chr1:14-20
>chr1:14-20
CTTAAGG
```

Positions count from 1, and both ends are included, so `14-20` is seven bases. The [coordinates page](Coordinates-and-Sequence-Names) shows how that differs from BED.

## 6. Read the other strand

```console
$ z-fasta get example.fa chr1:14-20 --rc --annotate-rc
>chr1:14-20 (reverse complement)
CCTTAAG
```

`--rc` gives the reverse complement. The note in the header comes from `--annotate-rc`; without it, nothing in the output says that the sequence was turned around.

## 7. Describe it

```console
$ z-fasta stats example.fa
File:
  path: example.fa
  index: example.fa.zfi
  size_bytes: 71

Lengths:
  records: 2
  total_symbols: 39
  shortest_length: 14
  shortest_name: chr2
  longest_length: 25
  longest_name: chr1
  mean: 19
  q1: 14
  median: 19
  q3: 25
  range: 11

Nx:
  n50: 25
  l50: 1
  n90: 14
  l90: 2
  aun: 21.05

Composition:
  type: nucleotide_t
  percent_denominator: total_symbols
  a: 12 30.77%
  c: 8 20.51%
  g: 9 23.08%
  t: 10 25.64%
  u: 0 0.00%
  n: 0 0.00%
  iupac_ambiguous: 0 0.00%
  gap: 0 0.00%
  stop: 0 0.00%
  invalid: 0 0.00%
  gc: 43.59%
  gc_skew: 0.059
  lowercase: 0 0.00%
```

On an assembly, the lines to look at first are `n50`, `gc`, and `n`. [Statistics](Statistics) defines every one.

## When something is wrong

Ask for a record that does not exist:

```console
$ z-fasta get example.fa chr3
error [request.sequence_not_found] get: "positional requests" request=1: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source=zfi identifier="chr3"
hint: Names are compared exactly, up to the first space. See some with: grep -m 3 '^>' example.fa
$ echo $?
1
```

Failures go to standard error with a code in square brackets, and the exit status is not zero. [Troubleshooting](Troubleshooting) goes from the common codes to their fixes, and [Error diagnostics](Error-Diagnostics#every-code) lists them all.

## Where to go from here

- Many intervals from a BED file: [BED and strand workflows](BED-and-Strand-Workflows).
- A FASTA that other tools must read too: [Indexing](Indexing#an-index-for-other-tools).
- A file you did not make yourself: [Validation and repair](Validation-and-Repair).
- Commands to copy into a pipeline: [Recipes](Recipes).
