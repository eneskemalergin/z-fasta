# BED and Strand Workflows

Genes, peaks, and primers usually arrive as a BED table, not as a list of regions. `get --bed` takes the table as it is, reads it row by row, and writes one FASTA record per row, for ten rows or ten million.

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

<!-- file: genes.bed -->
```text
#chrom	start	end	name	score	strand
chr1	13	20	geneA	0	+
chr1	13	20	geneB	0	-
chr2	0	7	geneC	0	.
```

```console
$ z-fasta index example.fa
wrote example.fa.zfi (2 sequences)
$ z-fasta get example.fa --bed genes.bed
>chr1:14-20
CTTAAGG
>chr1:14-20
CTTAAGG
>chr2:1-7
GATTACA
```

BED counts from 0 and leaves the end out, so the row `13 20` comes out under the header `14-20` ([Coordinates and sequence names](Coordinates-and-Sequence-Names)). The header holds the place, not the name in column 4.

[Strand](#strand) | [Strand and a transform](#strand-and-a-transform) | [What a row needs](#what-a-row-needs) | [From a pipe](#from-a-pipe)

## Strand

geneA and geneB above cover the same bases on opposite strands, yet printed the same sequence, because `get` ignores column 6 unless you ask. A gene on the minus strand reads the other way, along the partner bases:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/strand-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/strand-light.png">
    <img alt="Bases 11 to 25 of chr1 as stored, with their partners below. An arrow to the right marks geneA over bases 14 to 20, which read CTTAAGG. An arrow to the left marks geneB under the same bases, whose partners read from right to left are CCTTAAG." src="assets/strand-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> One interval, two genes. geneB is read along the lower row, from right to left.</sub></p>

`--strand-aware` reads column 6 and reverse-complements the minus rows:

```console
$ z-fasta get example.fa --bed genes.bed --strand-aware --annotate-rc
>chr1:14-20
CTTAAGG
>chr1:14-20 (reverse complement)
CCTTAAG
>chr2:1-7
GATTACA
```

- `+`, `.`, an empty column, and a missing column all mean the sequence as stored.
- `-` means its reverse complement.
- Anything else is an error under `--strand-aware`, and ignored without it.

`--honor-strand` is the same option under another name. A minus row on a protein record is refused, as [`--rc`](Extracting-Sequences#the-other-strand) would be.

## Strand and a transform

`--strand-aware` can be combined with `--rc`, `--reverse-only`, or `--complement-only`. The row is turned to its own strand first, and the option is applied to the result. Reversing twice, or complementing twice, puts things back:

| Option              | A `+` row          | A `-` row          |
| ------------------- | ------------------ | ------------------ |
| none                | as stored          | reverse complement |
| `--rc`              | reverse complement | as stored          |
| `--reverse-only`    | reversed           | complemented       |
| `--complement-only` | complemented       | reversed           |

So `--strand-aware --rc` gives the strand opposite each feature:

```console
$ z-fasta get example.fa --bed genes.bed --strand-aware --rc --annotate-rc
>chr1:14-20 (reverse complement)
CCTTAAG
>chr1:14-20
CTTAAGG
>chr2:1-7 (reverse complement)
TGTAATC
```

## What a row needs

Columns are separated by tabs. The first three are a name, a start, and an end greater than the start; columns 4 and 5 are ignored. Empty lines, lines that start with `#`, and `track` and `browser` lines are skipped.

Spaces instead of tabs are the usual mistake, because they look the same. The error gives the row, and calls the start missing, since the whole line was read as the name:

```console
$ printf 'chr1 13 20\n' | z-fasta get example.fa --bed -
error [request.bed.field_missing] get: "stdin":1 column=11 offset=10 request=1: A required BED field is missing or empty. field=start column_number=2
hint: Correct the reported request or select the intended index.
```

An end past the record is cut to the record's length, and a start past it is an error, the same as [on the command line](Coordinates-and-Sequence-Names#open-and-overlong-ends).

z-fasta reads the interval only. A BED12 row therefore gives its whole span, introns included, without a warning. z-fasta does not read GFF or VCF. `bedtools getfasta` reads both, and joins BED12 blocks with `-split`.

## From a pipe

`--bed -` reads rows from another command, so a filter needs no temporary file:

```console
$ awk '$6 == "-"' genes.bed | z-fasta get example.fa --bed - --strand-aware
>chr1:14-20
CCTTAAG
```

Rows are answered in batches of 4,096. A bad row late in the table stops the run when output from earlier batches is already written, possibly cut in the middle of a record, so check the exit status before you use it ([Recipes](Recipes#publish-only-a-complete-result)):

<!-- file: late.bed -->
```text
chr1	0	4
chr9	0	4
```

```console
$ z-fasta get example.fa --bed late.bed > out.fa
error [request.sequence_not_found] get: "late.bed":2 request=2: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source=zfi identifier="chr9"
hint: Correct the reported request or select the intended index.
$ echo $?
1
```

## Related pages

- [Coordinates and sequence names](Coordinates-and-Sequence-Names): turning BED numbers into regions and back.
- [Extracting sequences](Extracting-Sequences): line width, headers, and the other ways to ask.
- [Limits and supported formats](Limits-and-Supported-Formats): the longest row and the largest batch.
