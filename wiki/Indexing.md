# Indexing

`index` reads a FASTA from start to finish and writes down where every record is and how often each letter occurs, so `get` never has to go looking and `stats` never has to count. It runs once per file, and again whenever the file changes.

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
$ ls example.fa*
example.fa
example.fa.zfi
```

The new file sits beside the FASTA and carries its whole name, `example.fa.zfi`. The message goes to standard error, so standard output stays empty. A record with no bases is skipped and a repeated name is kept ([FASTA records](FASTA-Records#empty-and-repeated-records)).

[An index for other tools](#an-index-for-other-tools) | [Differences from samtools](#differences-from-samtools) | [Damaged files](#damaged-files) | [Safe to run again](#safe-to-run-again) | [Check an index](#check-an-index-against-its-fasta)

## An index for other tools

samtools, bedtools, pyfaidx, and IGV read the `.fai` format. `--emit-fai` prints one to standard output, so you choose where it goes. Name it after the FASTA and every tool, z-fasta included, will find it:

```console
$ z-fasta index --emit-fai example.fa > example.fa.fai
$ cat example.fa.fai
chr1	25	21	10	11
chr2	14	55	10	11
```

[Index formats](Index-Formats#how-an-index-finds-a-base) explains the columns.

A `.fai` can only describe a record whose lines all have the same width, apart from a shorter last one. When one does not, `index` says which record and why, and prints nothing:

<!-- file: uneven.fa -->
```text
>chr1 uneven lines
ACGTAC
GTACGTACGT
ACG
```

```console
$ z-fasta index --emit-fai uneven.fa
error [index.nonuniform_fai] index: "uneven.fa" offset=0 record=1: Record has a nonuniform layout that FAI cannot represent. reason=wider_line expected=line_bases=6 line_bytes=7 observed=line_bases=10 line_bytes=11
hint: Use ZFI for sequence layout that FAI cannot represent.
$ echo $?
1
```

There are two ways on. If only z-fasta will read the file, a plain `z-fasta index` takes any layout. If another tool needs the `.fai`, make a copy with even lines and index that:

```console
$ z-fasta validate --fix -o even.fa uneven.fa
WARNINGS uneven.fa: 0 errors in 0 codes, 1 warning in 1 code; 0 of 1 record with errors, 1 with warnings
warning [format.inconsistent_wrapping] 1 record; first at line 3 column 1, record 1 "chr1": Sequence line width differs from the record's wrap width. expected_width=6 actual_width=10
complete: examined 41 bytes, 4 lines, 1 record, 19 symbols; nucleotide alphabet chosen from 19 symbols
copy wrapped at 60: 1 record rewrapped
$ z-fasta index --emit-fai even.fa
chr1	19	19	19	20
```

> [!NOTE]
> The shell creates `example.fa.fai` before z-fasta starts, so a refused run leaves an empty file behind. Check the exit status before using it.

## Differences from samtools

On an ordinary FASTA the rows are the ones `samtools faidx` writes. The two tools part ways on a few edges:

- **Repeated names.** z-fasta writes a row for every record. samtools keeps the first and warns.
- **Names after a space.** For `> chr1`, z-fasta reads an empty identifier. samtools skips the space and reads `chr1`.
- **Spaces at the end of lines.** samtools indexes a record when every full line ends in the same number of them. z-fasta refuses to write a `.fai` for any.
- **Layouts.** z-fasta accepts a file whose last record is empty, a blank line before a record's first bases, and [comments](FASTA-Records#comments) above the first header; samtools refuses all three. When CRLF lines are followed by a last line that ends in a plain LF and holds one base more, samtools takes that base for the place of the carriage return and accepts the record; z-fasta refuses it.

## Damaged files

A `.zfi` can describe any layout, so uneven lines do not stop `index`. Two kinds of damage do, because `get` would return wrong bases without a word:

- **A `>` inside a sequence line.** Two files were probably joined, and the first had no line break at its end.
- **Zero bytes.** An interrupted download or copy leaves them where the rest should be.

```console
$ printf '>chr1\nACGTAC\nACG' > one.fa
$ printf '>chr2\nGGCC\n' > two.fa
$ cat one.fa two.fa > both.fa
$ z-fasta index both.fa
error [fasta.sequence_header_marker] index: "both.fa": Sequence line contains '>', which starts a header at a line start.
hint: A header may be joined to the line before it. See where with: z-fasta validate both.fa
```

`validate` names the line and the column. Give the header a line of its own, and the file is whole again:

```console
$ awk '!/^>/ { gsub(/>/, "\n>") } 1' both.fa > fixed.fa
$ z-fasta index fixed.fa
wrote fixed.fa.zfi (2 sequences)
```

`--emit-fai` checks the same, with one gap: inside a long sequence, a joined line that is exactly as long as its neighbors gets through. samtools refuses a joined file only when its lines come out uneven, which they often do not when each sequence stands on one line.

Other damage is a warning, since `index` cannot tell what was meant. Text that is no sequence, such as a header that lost its `>`, nearly always holds a symbol that fits neither the nucleotide nor the protein codes:

```console
$ printf '>chr1\nACGTACGTACACGTACGTAC\nchr2\nGGCCGGCCGGCC\n' > lost.fa
$ z-fasta index lost.fa
wrote lost.fa.zfi (1 sequence)
warning: 1 symbol is not a nucleotide code. See where with: z-fasta validate lost.fa
```

A line that is missing altogether leaves no trace, here or for [`validate`](Validation-and-Repair). Only a checksum from the source can show it.

## Safe to run again

A `.zfi` is written to a temporary file in the same folder and renamed into place only when it is complete, so a run that fails or is interrupted leaves the old index as it was. If it is killed, the unfinished file can stay behind beside the FASTA. Its name is 16 letters and digits, and it is safe to delete. A replaced index keeps its permissions. If the FASTA changes size or modification time during the run, `index` stops with `input.changed` and publishes nothing.

`--emit-fai` has the same care: the rows go to a temporary file first and reach standard output only after the whole FASTA has been read.

That file is as large as the `.fai`. A `.zfi` run needs temporary space only above about 100,000 records, or 1 MiB of side tables, and then less than the size of the index. Both take the first writable folder of `TMPDIR`, `TEMP`, `TMP`, `/var/tmp`, `/tmp`, and the current folder. `/var/tmp` stands before `/tmp` because many Linux systems keep `/tmp` in memory, where a large temporary file takes memory away from everything else. The file has no name while it is in use, so a run that is stopped leaves none behind.

## Check an index against its FASTA

An index can have the right date and size and still be wrong, for example after a copy that mixed two versions of a genome. `validate --index` reads the whole FASTA and compares every record with its entry:

```console
$ z-fasta validate --index example.fa
OK example.fa: no findings
complete: examined 71 bytes, 7 lines, 2 records, 39 symbols; nucleotide alphabet chosen from 39 symbols; zfi index: 2 of 2 entries matched
$ echo $?
0
```

By default it checks the index `get` would use. `--index=PATH` names another one. Here is a `.fai` whose first row has the wrong length:

```console
$ sed 's/25/24/' example.fa.fai > wrong.fai
$ z-fasta validate --index=wrong.fai example.fa
INVALID example.fa: 1 error in 1 code, 0 warnings in 0 codes; 1 of 2 records with errors, 0 with warnings
error [pair.sequence_length_mismatch] 1 record; first at line 1 column 1, record 1 "chr1": Indexed sequence length differs from the FASTA. indexed_length=24 observed_length=25
complete: examined 71 bytes, 7 lines, 2 records, 39 symbols; nucleotide alphabet chosen from 39 symbols; fai index: 2 of 2 entries matched
$ echo $?
1
```

| Code                             | The index and the FASTA disagree on              |
| -------------------------------- | ------------------------------------------------ |
| `pair.record_missing_from_index` | a record the index lacks                         |
| `pair.record_missing_from_fasta` | an entry the FASTA has no record for             |
| `pair.header_mismatch`           | the byte where the record's header starts        |
| `pair.sequence_length_mismatch`  | the number of bases                              |
| `pair.sequence_offset_mismatch`  | the byte of the first base                       |
| `pair.line_geometry_mismatch`    | the line width, or whether the lines are even    |
| `pair.side_table_mismatch`       | a row of the side table                          |
| `pair.section_mismatch`          | the names, the letters, or the runs of `N`       |

Each is an error, and each means `get` could fail or return the wrong bases. Rebuild the index. The rows of a `.fai` are paired with the records by name. A `.zfi` holds no names, so its entries are compared in file order, and the parts that cover the whole file, as wholes: `section` says which one differs.

Two differences are not reported, because they are not faults: a record without bases, which no index holds, and later records with a repeated name, which samtools leaves out.

A missing or [stale](Index-Formats#stale-indexes) index stops the check before it starts. A damaged row or entry stops it at that record: the report then begins with `INTERRUPTED`, and the reason is on standard error. `--index` needs a file and cannot check standard input.

## Related pages

- [Index formats](Index-Formats): what the two formats hold, which one is used when both exist, and why.
- [Extracting sequences](Extracting-Sequences): what the index is for.
- [Troubleshooting](Troubleshooting): the index errors, by symptom.
