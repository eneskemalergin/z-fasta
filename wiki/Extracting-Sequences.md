# Extracting Sequences

`get` copies named pieces out of an indexed FASTA: whole records, regions of them, or a list of either, in the order you ask. It reads only those pieces, so taking a gene out of a human genome takes about as long as taking one out of a virus.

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

```console
$ z-fasta index example.fa
wrote example.fa.zfi (2 sequences)
$ z-fasta get example.fa chr2 chr1:3-6
>chr2
GATTACAGATTACA
>chr1:3-6
GTAC
```

A bare name is a whole record. `chr1:3-6` is bases 3 to 6, counted from 1 with both ends included. Requests come out in the order given, and asking twice prints twice. `get` does not build a missing index; run [`z-fasta index`](Indexing) first.

[Ways to ask](#ways-to-ask) | [A list of names](#a-list-of-names) | [The other strand](#the-other-strand) | [What comes out](#what-comes-out) | [When a request fails](#when-a-request-fails) | [A summary](#a-summary)

## Ways to ask

One run takes its requests from one place:

- **The command line**, for a handful: up to 1,024 names or regions.
- **`--names FILE`**, for whole records from a list.
- **`--bed FILE`**, for intervals from a table, with any number of rows. It has [its own page](BED-and-Strand-Workflows).

`-` in place of a file name reads standard input. [Coordinates and sequence names](Coordinates-and-Sequence-Names) covers open-ended regions, regions past the end, and names that contain colons.

## A list of names

One name per line. Empty lines and lines that start with `#` are skipped, and either kind of line ending works:

<!-- file: wanted.txt -->
```text
# the short one first
chr2
chr1
```

```console
$ z-fasta get example.fa --names wanted.txt
>chr2
GATTACAGATTACA
>chr1
ACGTACGTACGGCCTTAAGGTTGCA
$ grep '>' example.fa | cut -d ' ' -f 1 | tr -d '>' | z-fasta get example.fa --names -
>chr1
ACGTACGTACGGCCTTAAGGTTGCA
>chr2
GATTACAGATTACA
```

Every other byte of the line belongs to the name, trailing spaces included, and `chr1:3-6` in a list means a record called `chr1:3-6`, not a region.

## The other strand

Three options turn the output around. They are for nucleotide sequence and exclude each other:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/orientations-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/orientations-light.png">
    <img alt="Bases 14 to 20 of chr1, CTTAAGG, and what each option makes of them. Reverse-only gives GGAATTC. Complement-only gives GAATTCC. Rc gives CCTTAAG. The base that was first is highlighted in each row." src="assets/orientations-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> <code>chr1:14-20</code> under each option. The highlighted cell is the same base in every row: it moves when the order turns, and changes letter when the bases are complemented.</sub></p>

```console
$ z-fasta get example.fa chr1:14-20 --rc
>chr1:14-20
CCTTAAG
$ z-fasta get example.fa chr1:14-20 --rc --annotate-rc
>chr1:14-20 (reverse complement)
CCTTAAG
```

`--rc` gives the reverse complement, which is what "the other strand" usually means. The header does not say so unless you add `--annotate-rc`. Ambiguity codes are complemented too, case is kept, and `U` becomes `A`.

Complementing a protein would print nonsense, so `get` refuses. It decides from the record's first 256 symbols, by the [90 percent rule](FASTA-Records#nucleotide-or-protein):

<!-- file: protein.fa -->
```text
>insulin
MALWMRLLPLLALLALWGPDPAAAFVNQHL
```

```console
$ z-fasta index protein.fa
wrote protein.fa.zfi (1 sequence)
$ z-fasta get protein.fa insulin:1-10 --rc
error [transform.complement_on_protein] get: "positional requests" request=1: Cannot complement the sampled protein sequence. transform=reverse=true complement=true classification=protein sample=symbols=30 rule=nucleotide_above_90_percent interval=start=1 end=30 request=1 identifier="insulin"
hint: Select a transform appropriate for the sampled sequence type.
$ z-fasta get protein.fa insulin:1-10 --reverse-only
>insulin:1-10
LPLLRMWLAM
```

`--reverse-only` works on anything.

## What comes out

Sequence lines are 60 symbols long, whatever the width of the input. The header is `>name` for a whole record and `>name:start-end` for a region, without the description.

The bases are the ones `samtools faidx` prints. The text around them differs in three ways:

- samtools keeps the record's own line width; z-fasta always uses 60.
- samtools repeats the region as you typed it; z-fasta writes it out in full, so `chr1:20-` is headed `>chr1:20-25`.
- For a region that starts past the end of the record, samtools prints an empty record and exits 0; z-fasta stops with an error.

`get` copies symbols without judging them. If a sequence line holds a `>` in the middle, the new wrapping can put it at the start of a line, where the next program takes it for a header. [`validate`](Validation-and-Repair) reports such files.

## When a request fails

A request that cannot be answered stops the run with exit status 1. `get` looks for one before it writes anything:

```console
$ z-fasta get example.fa chr2 chr9 > out.fa
error [request.sequence_not_found] get: "positional requests" request=2: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source=zfi identifier="chr9"
hint: Names are compared exactly, up to the first space. See some with: grep -m 3 '^>' example.fa
$ echo $?
1
$ cat out.fa
```

So `out.fa` is empty. A names file or a BED table is read to its end first, however long it is: every name has to be in the index, and every region has to start inside its record.

A run can still stop later, and then `out.fa` holds part of the answer and may end in the middle of a record:

- A list from a pipe cannot be read twice. `get` checks and answers it in parts of up to 65,536 names or 7,168 rows, so a wrong line far down comes after the output of the parts before it.
- A full disk, a read error, or a protein record under `--rc` shows only on the way.
- A `.zfi` tells names apart by a few bits of a hash, and the header line in the FASTA settles it. In a file with a million records, about 3 of 1,000 missing names look present until `get` reaches that line.

Look at the exit status, or write to a temporary file and rename it on success ([Recipes](Recipes#publish-only-a-complete-result)).

## A summary

`--summary` adds one line on standard error, after a run that succeeded:

```console
$ z-fasta get example.fa chr2 chr1:3-6 --summary > out.fa
summary: regions=2 total_bases=18 elapsed_s=[..] regions_per_s=[..]
```

The clock starts before the index is opened. A failed run prints no summary.

## Related pages

- [BED and strand workflows](BED-and-Strand-Workflows): thousands of intervals, and features on the minus strand.
- [Recipes](Recipes): these commands inside pipelines.
- [Troubleshooting](Troubleshooting#sequence-not-found): when a name you can see in the file is not found.
