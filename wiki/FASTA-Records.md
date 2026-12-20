# FASTA Records

FASTA has no formal standard, so every tool decides for itself what a name is and what counts as a base, and two tools can disagree about the same file. z-fasta decides once: `index`, `get`, `stats`, and `validate` all read a file by the rules on this page.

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

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/fasta-record-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/fasta-record-light.png">
    <img alt="The first record of example.fa. The header line starts with a greater-than sign, then the identifier chr1, highlighted, then a space and the description. Three sequence lines follow, of 10, 10, and 5 symbols, each ending in a line break." src="assets/fasta-record-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> The first record of <code>example.fa</code>. The highlighted bytes are the whole name, the one <code>get</code> looks up. The description is never part of it. Each dashed box is one byte that is not part of the sequence.</sub></p>

[The identifier](#the-identifier) | [Symbols](#symbols) | [Comments](#comments) | [Lines](#lines) | [Empty and repeated records](#empty-and-repeated-records) | [Nucleotide or protein](#nucleotide-or-protein)

## The identifier

The identifier starts right after `>` and ends at the first space, tab, carriage return, or line feed. What follows is the description, which `get` does not print:

```console
$ z-fasta index example.fa
wrote example.fa.zfi (2 sequences)
$ z-fasta get example.fa chr1:1-4
>chr1:1-4
ACGT
```

Identifiers are compared as bytes. Case counts, nothing is trimmed or normalized, and the bytes need not be valid UTF-8. The longest one an index can hold is 65,535 bytes. A space after the `>` leaves the identifier empty, which is easy to do by accident:

```console
$ printf '> chr1\nACGT\n' | z-fasta validate -
INVALID stdin: 1 error in 1 code, 0 warnings in 0 codes; 1 of 1 record with errors, 0 with warnings
error [fasta.empty_identifier] 1 record; first at line 1 column 2, record 1 "": Header has an empty identifier.
complete: examined 12 bytes, 2 lines, 1 record, 4 symbols; nucleotide alphabet chosen from 4 symbols
```

## Symbols

A symbol is any byte above the space character in a sequence line. Spaces, tabs, line breaks, and stray control bytes are not symbols, so they are skipped wherever they appear. Only a zero byte makes `index` stop, since it means that part of the file is missing. Everything else is copied as it is, in its own case.

<!-- file: odd.fa -->
```text
>s1
AC gt
A?-N
```

```console
$ z-fasta index odd.fa
wrote odd.fa.zfi (1 sequence)
warning: 1 symbol is not a protein code. See where with: z-fasta validate odd.fa
$ z-fasta get odd.fa s1
>s1
ACgtA?-N
```

`index` says that one symbol does not fit, and `get` returns the `?` all the same, because it is in the file. Where it is, and whether it is wrong, is for [`validate`](Validation-and-Repair) and you. The one exception is a `>` in the middle of a sequence line. Only a `>` at the start of a line begins a header, so `index` refuses such a file instead of taking a header for sequence ([Damaged files](Indexing#damaged-files)).

## Comments

Some files begin with lines that start with `;` and say where the sequences come from:

<!-- file: commented.fa -->
```text
;~ title: two pieces
>a
ACGTAC
GT
```

```console
$ z-fasta index --emit-fai commented.fa
a	8	24	6	7
$ z-fasta validate commented.fa
WARNINGS commented.fa: 0 errors in 0 codes, 1 warning in 1 code; 0 of 1 record with errors, 0 with warnings
warning [fasta.leading_comment] 1 line; first at line 1 column 1: Line above the first header is a ';' comment, which some tools refuse.
complete: examined 34 bytes, 4 lines, 1 record, 8 symbols; nucleotide alphabet chosen from 8 symbols
```

Above the first header, `;` lines are skipped, as blank lines are. seqtk and pyfaidx do the same. samtools, bedtools, and SeqKit 2.14 refuse the file, though samtools and bedtools read it right once a `.fai` stands beside it, and the one that z-fasta prints will do.

Inside a record there is no such agreement. `index`, `get`, and `stats` read a `;` line there as sequence, letters and all, as seqtk and SeqKit do, while samtools refuses the file unless the line is as long as its neighbors. `validate` reports each one as an error, so take them out first. This keeps the lines above the first header:

```console
$ printf ';~ from the lab\n>a\nACGT\n;checked twice\nGT\n' > old.fa
$ awk '/^>/ { r = 1 } !r || !/^;/' old.fa
;~ from the lab
>a
ACGT
GT
```

## Lines

A record is **uniform** when all its sequence lines have the same number of symbols and the same number of bytes, except the last, which may be shorter. The record in Figure 1 is uniform, and so is a sequence written on one long line. The position of any base in a uniform record follows from [one sum](Index-Formats#how-an-index-finds-a-base).

These make a record uneven:

- a line in the middle that is shorter or longer than the first
- a last line longer than the others
- spaces or tabs at the end of a sequence line
- a blank line between sequence lines
- line feeds on some lines and carriage return plus line feed on others

A missing newline at the end of the file does not make its last record uneven. An uneven record can still be indexed and read, as long as the index is a `.zfi`; a `.fai` has no way to describe one ([Index formats](Index-Formats#when-the-lines-are-uneven)).

## Empty and repeated records

<!-- file: repeats.fa -->
```text
>a
ACGT
>a
GGGG
>nothing
>b
TT
```

```console
$ z-fasta index repeats.fa
wrote repeats.fa.zfi (3 sequences)
$ z-fasta get repeats.fa a
>a
ACGT
$ z-fasta get repeats.fa nothing
error [request.sequence_not_found] get: "positional requests" request=1: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source=zfi identifier="nothing"
hint: Names are compared exactly, up to the first space. See some with: grep -m 3 '^>' repeats.fa
```

- **A record without symbols** is left out of the index, so `get` cannot find it and `stats` does not count it. `validate` warns about it.
- **A repeated identifier** is kept: the index above holds both records named `a`. `get` returns the first, `stats` counts both, and `validate` reports the second as an error. To fetch the second by name, rename it in the FASTA. The [Zig package](Library) can reach it by its position.

## Nucleotide or protein

FASTA does not say which kind of sequence a file holds, so z-fasta counts. A sample is nucleotide when more than 90 percent of its symbols are nucleotide codes, in either case, and protein otherwise. The codes are the IUPAC set: `A C G T U R Y S W K M B D H V N`. Each command looks at its own sample:

| Command             | What it looks at                   | Gaps `-` and stops `*` |
| ------------------- | ---------------------------------- | ---------------------- |
| `stats`             | every indexed symbol               | left out               |
| `get`, complementing | the record's first 256 symbols    | left out               |
| `validate`          | the first 100,000 symbols          | counted                |

`stats` and `get` leave gaps out, so a gapped alignment of DNA still reads as DNA. `validate` counts them because it is choosing the alphabet to check against, and only the protein alphabet holds `-` and `*`.

Fourteen of the twenty standard amino acids are written with a letter that is also a nucleotide code, so a short peptide can pass for DNA:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/letters-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/letters-light.png">
    <img alt="The alphabet with the 16 nucleotide codes highlighted: A, B, C, D, G, H, K, M, N, R, S, T, U, V, W, and Y. Below, the peptide MSGKRTDACW is highlighted in all 10 letters and is read as nucleotide. The peptide MALWMRLLPL is highlighted in 5 of 10 and is read as protein." src="assets/letters-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> The highlighted letters count toward nucleotide. The first peptide holds nothing else. In the second, L and P give it away; in a whole protein, such letters are too common to miss.</sub></p>

```console
$ printf '>peptide\nMSGKRTDACW\n' | z-fasta validate -
OK stdin: no findings
complete: examined 20 bytes, 2 lines, 1 record, 10 symbols; nucleotide alphabet chosen from 10 symbols
$ printf '>peptide\nMSGKRTDACW\n' | z-fasta validate --type protein -
OK stdin: no findings
complete: examined 20 bytes, 2 lines, 1 record, 10 symbols; protein alphabet
```

When you know what the file holds, say so with [`--type`](Validation-and-Repair#alphabets).

## Related pages

- [Index formats](Index-Formats): how z-fasta jumps to a base without reading the ones before it.
- [Validation and repair](Validation-and-Repair): which of these cases are errors, which are warnings, and which `--fix` can clean up.
