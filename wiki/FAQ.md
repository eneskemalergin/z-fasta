# FAQ

## Does `get` make an index when there is none?

No. Run `z-fasta index genome.fa` once first.

## Should I use `.zfi` or `.fai`?

`.zfi` for z-fasta. Add a `.fai` when another tool needs one; they can sit side by side. [Index formats](Index-Formats#which-to-make)

## samtools reads my file and z-fasta does not. Why?

Most often there is an old or damaged `.zfi` beside it. z-fasta uses a `.zfi` whenever there is one, and stops if it does not fit the FASTA instead of falling back to the `.fai`. Run `z-fasta index genome.fa` again. [Index formats](Index-Formats#which-index-is-used)

If the file is compressed, that is the reason: samtools reads BGZF and z-fasta does not.

## Do positions count from 0 or 1?

From 1 on the command line and in output headers, with both ends included. From 0 in BED files, with the end left out. [Coordinates and sequence names](Coordinates-and-Sequence-Names)

## Why does the header say 1-500 when the sequence is shorter?

You asked past the end of the record. The bases stop at the end, and the header repeats the request, as samtools does.

## Where did the description go?

`get` prints the identifier only, the part of the header before the first space or tab.

## Can I get the second of two records with the same name?

Not by name: `get` always returns the first. Rename one in the FASTA, or use the [Zig package](Library), which can ask for a record by position. [FASTA records](FASTA-Records#empty-and-repeated-records)

## Does `--fix` change my sequence?

No. It moves line breaks and drops spaces, tabs, and blank lines. Every symbol stays, in order, invalid ones included. [Validation and repair](Validation-and-Repair#repair)

## Why is my DNA called protein, or my protein DNA?

z-fasta counts letters, and it can be fooled by short or unusual sequences. Name the type with `validate --type`. [FASTA records](FASTA-Records#nucleotide-or-protein)

## Why can I not reverse-complement this record?

Its first 256 symbols look like protein. `--reverse-only` still works.

## Is partial output possible?

Rarely from a list in a file, because `get` checks all of it before it writes. A long list from a pipe is checked in parts, and a full disk can stop any run in the middle of a record. Check the exit status before you use the output. [Recipes](Recipes#publish-only-a-complete-result)

## Can it read gzip?

No. `validate` and `stats` can read a decompressed stream, as in `zcat genome.fa.gz | z-fasta validate -`; `index` and `get` need the decompressed file. [Zipir](https://github.com/eneskemalergin/zipir), the gzip implementation z-fastq reads through, is where support would start.

## Can it read FASTQ?

No. FASTQ has its own project, [z-fastq](https://github.com/eneskemalergin/z-fastq), built around the same priorities.

## Is there a Windows version?

No. I would like to support Windows properly, but keeping native builds reliable currently takes more time than I can justify. The Linux release runs under the Windows Subsystem for Linux. [Installation](Installation#windows-through-wsl)

## How do I cite z-fasta?

Use the "Cite this repository" button on the repository page, which gives APA and BibTeX. Cite the version you ran, from `z-fasta --version`.
