# Coordinates and Sequence Names

A coordinate mistake rarely looks like one. The command succeeds, the output is a plausible stretch of sequence, and it is one base off. Two numbering systems meet in z-fasta, one from the command line and one from BED files, and a name can look like a coordinate too.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/coordinates-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/coordinates-light.png">
    <img alt="The first ten bases of chr1. Above them, each base is numbered from 1, and chr1:3-6 spans bases 3 to 6. Below them, the gaps between bases are numbered from 0, and the BED row chr1 2 6 spans gap 2 to gap 6. Both cover the same four bases, G, T, A, and C." src="assets/coordinates-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> The same four bases in both systems. The end number is 6 in each, for different reasons: base 6 is the last one included, and gap 6 is where the interval stops.</sub></p>

[Two ways to count](#two-ways-to-count) | [Open and overlong ends](#open-and-overlong-ends) | [Names with colons](#names-with-colons) | [Names that end like a region](#names-that-end-like-a-region)

## Two ways to count

A region on the command line numbers the bases from 1 and includes both ends, as samtools and genome browsers do. A BED file numbers the gaps from 0 and leaves the end out. The output header always uses the first system, whichever one you asked in.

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

<!-- file: same.bed -->
```text
chr1	2	6
```

```console
$ z-fasta index example.fa
wrote example.fa.zfi (2 sequences)
$ z-fasta get example.fa chr1:3-6
>chr1:3-6
GTAC
$ z-fasta get example.fa --bed same.bed
>chr1:3-6
GTAC
```

To turn a BED row into a region, add one to the start and leave the end alone. To go back, subtract one from the start. The length is `end - start + 1` for a region and `end - start` for a BED row.

> [!IMPORTANT]
> Pasting BED numbers into a region gives one base too many, at the left end. Only a BED start of 0 is caught, because no region starts at 0.

## Open and overlong ends

A region without an end runs to the end of the record, with or without the dash, and one without a start begins at base 1. The header shows where that is:

```console
$ z-fasta get example.fa chr1:20- chr1:20 chr1:-6
>chr1:20-25
GTTGCA
>chr1:20-25
GTTGCA
>chr1:1-6
ACGTAC
```

An end past the record is cut to the record's length, but the header keeps the number you wrote, as samtools does. Compare the header with the bases when an exact length matters:

```console
$ z-fasta get example.fa chr1:20-40
>chr1:20-40
GTTGCA
```

A start past the record is an error, not an empty answer:

```console
$ z-fasta get example.fa chr1:30-40
error [request.start_after_sequence] get: "positional requests" request=1: Request start exceeds the indexed sequence length. start=30 sequence_length=25
hint: Choose a start inside the record.
$ echo $?
1
```

samtools prints an empty record for the last one and exits 0. A script moved from samtools to z-fasta will therefore stop where it used to carry on with nothing.

## Names with colons

Ensembl names are full of colons and numbers, so `get` looks only at what follows the last colon. If that is a number, a dash, and optionally another number, it is a region. A number alone, or a dash and a number, is a region unless a record has the whole word as its name. Anything else is part of the name.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/region-parse-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/region-parse-light.png">
    <img alt="The word chromosome:GRCh38:1:1:12:1:3-6 has 3-6 highlighted after its last colon, because a number and a dash make a region. In chromosome:GRCh38:1:1:12:1:6, the 6 is highlighted, because no record has the whole word as its name. In chromosome:GRCh38:1:1:12:1, nothing is highlighted: a record has this name, so all of it is the name." src="assets/region-parse-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> Only the part after the last colon can be a region, and a number alone is one only when no record has the whole word as its name. The colons and numbers inside an Ensembl name are safe.</sub></p>

<!-- file: ensembl.fa -->
```text
>chromosome:GRCh38:1:1:12:1 dna
ACGTACGTACGT
```

```console
$ z-fasta index ensembl.fa
wrote ensembl.fa.zfi (1 sequence)
$ z-fasta get ensembl.fa chromosome:GRCh38:1:1:12:1
>chromosome:GRCh38:1:1:12:1
ACGTACGTACGT
$ z-fasta get ensembl.fa chromosome:GRCh38:1:1:12:1:3-6 chromosome:GRCh38:1:1:12:1:6
>chromosome:GRCh38:1:1:12:1:3-6
GTAC
>chromosome:GRCh38:1:1:12:1:6-12
CGTACGT
```

The numbers must be plain digits. samtools accepts commas in them, and z-fasta says to leave them out:

```console
$ z-fasta get example.fa chr1:1,0-2,0
error [request.commas_in_region] get: "positional requests" request=1: Region has commas in its numbers. region="chr1:1,0-2,0"
hint: Write the numbers without commas, as in chr1:1000-2000.
```

Anything else after the colon, as in `chr1:+5-9`, makes the whole word a name, and `get` says that it found no such record.

## Names that end like a region

A name can itself end in something like `:3-6`, often because the file came out of an earlier extraction. On the command line it is read as a region, even when a record has exactly that name:

<!-- file: pieces.fa -->
```text
>chr1:3-6
GTAC
```

```console
$ z-fasta index pieces.fa
wrote pieces.fa.zfi (1 sequence)
$ z-fasta get pieces.fa chr1:3-6
error [request.sequence_not_found] get: "positional requests" request=1: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source=zfi identifier="chr1"
hint: Names are compared exactly, up to the first space. See some with: grep -m 3 '^>' pieces.fa
$ echo chr1:3-6 | z-fasta get pieces.fa --names -
>chr1:3-6
GTAC
```

`--names` never looks for coordinates. Every line is a name, so it is the way to ask for such a record.

A record with an empty name can only be asked for with an empty argument, `z-fasta get file.fa ''`, since a blank line in a names file is skipped and a BED row needs a name.

## Related pages

- [Extracting sequences](Extracting-Sequences): everything else `get` does with a request.
- [BED and strand workflows](BED-and-Strand-Workflows): the other columns of a BED row.
- [FASTA records](FASTA-Records#the-identifier): where a name ends in the FASTA itself.
