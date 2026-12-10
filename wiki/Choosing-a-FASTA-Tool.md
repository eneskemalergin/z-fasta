# Choosing a FASTA Tool

No FASTA tool is the right choice for every job, and z-fasta covers a small part of the ground: uncompressed FASTA, on the command line or from Zig. Start with the format you have and the output you need, then take the smallest tool that fits both.

| You have or need                                     | Start with                                                             |
| ---------------------------------------------------- | ---------------------------------------------------------------------- |
| a bgzipped reference                                 | samtools                                                               |
| GFF, VCF, or the blocks of a BED12 row               | bedtools                                                               |
| FASTQ                                                | SeqKit, seqtk, or [z-fastq](https://github.com/eneskemalergin/z-fastq) |
| to filter, rename, sort, sample, or convert          | SeqKit                                                                 |
| sequences inside a Python program                    | pyfaidx                                                                |
| a file with uneven lines, read as it is              | z-fasta                                                                |
| to know what is wrong with a FASTA                   | z-fasta                                                                |
| thousands of regions from a large uncompressed FASTA | z-fasta                                                                |
| N50, GC, and composition in one report               | z-fasta                                                                |

## samtools faidx

The closest relative. Both index a FASTA and cut regions out of it by the same coordinates, and z-fasta reads and writes the same `.fai`. For me, samtools is the better choice when I need BGZF, FASTQ indexing, or the rest of HTSlib. I reach for z-fasta when lines are uneven, when I want the file checked, or when I want statistics.

Moving a script from one to the other, mind these: z-fasta wraps output at 60, writes open-ended regions out in full, and stops with an error for a region that starts past the end of the record, where samtools prints an empty one ([Extracting sequences](Extracting-Sequences#what-comes-out)). Their indexes differ on repeated names and a few layouts ([Indexing](Indexing#differences-from-samtools)).

[samtools faidx manual](https://www.htslib.org/doc/samtools-faidx.html)

## bedtools getfasta

Wins as soon as the intervals are GFF, VCF, or spliced transcripts, or when the output should carry the feature's name. z-fasta reads the interval and the strand, and names each record by its position.

[bedtools getfasta documentation](https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html)

## SeqKit

A toolbox, with dozens of commands for FASTA and FASTQ, compressed or not. For general work on sequences, I start there. Its own index, `.seqkit.fai`, can use the whole header as the name, so do not hand it to other tools without checking.

[SeqKit usage guide](https://bioinf.shenwei.me/seqkit/usage/)

## pyfaidx

If the work lives in Python, it is the natural fit: records behave like Python objects. Its slices count from 0, unlike regions on the z-fasta command line.

[pyfaidx documentation](https://github.com/mdshw5/pyfaidx)

## seqtk

Small and quick for one pass over a file, with no index to make. I choose it for simple stream transformations.

[seqtk documentation](https://github.com/lh3/seqtk)

## Speed is not the first question

My practical rule is simple: do not choose by benchmark rank alone. Two milliseconds or eight for a region will not decide anything; reading the wrong coordinates will. When speed does matter, [Performance and correctness](Performance-and-Correctness) has the measurements and links to how they were made.
