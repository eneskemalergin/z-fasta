# Validation and Repair

A FASTA picks up damage on its way to you: two files joined without a newline between them, a table export that left spaces behind, the same contig added twice. Often nothing complains until much later. `validate` goes through the file in one pass and tells you what is there.

```console
$ printf '>chr1 first copy\nACGTAC  \nGTACGTACGT\n\nACG?\n>chr1 second copy\nGGTTAA\n>empty' > messy.fa
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/messy-file-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/messy-file-light.png">
    <img alt="The eight lines of messy.fa with seven problems marked. In blue, layout: two spaces at the end of line 2, a wider line 3, a blank line 4, and no newline after line 8. In orange, errors: a question mark on line 5 and the identifier chr1 again on line 6. In violet, line 8, a record with no symbols." src="assets/messy-file-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Everything wrong with <code>messy.fa</code>. Orange marks errors, which make the file invalid. Blue marks layout and violet an empty record, which are warnings.</sub></p>

```console
$ z-fasta validate messy.fa
INVALID messy.fa: 2 errors in 2 codes, 5 warnings in 5 codes; 2 of 3 records with errors, 2 with warnings
warning [fasta.empty_record] 1 record; first at line 8 column 1, record 3 "empty": FASTA record contains no sequence symbols.
error [fasta.duplicate_identifier] 1 record; first at line 6 column 2, record 2 "chr1": Identifier duplicates an earlier record. First defined at line 1 column 2.
error [sequence.invalid_symbol] 1 byte in 1 record; first at line 5 column 4, record 1 "chr1": Sequence byte is outside the selected alphabet. byte=0x3f
warning [format.sequence_whitespace] 1 line in 1 record; first at line 2 column 7, record 1 "chr1": Sequence line contains whitespace. whitespace_bytes=2
warning [format.blank_sequence_line] 1 line in 1 record; first at line 4 column 1, record 1 "chr1": Blank line occurs inside a FASTA record.
warning [format.inconsistent_wrapping] 1 record; first at line 3 column 1, record 1 "chr1": Sequence line width differs from the record's wrap width. expected_width=6 actual_width=10
warning [format.missing_terminal_newline] at line 8 column 7: Nonempty file has no terminal newline.
complete: examined 74 bytes, 8 lines, 3 records, 26 symbols; nucleotide alphabet chosen from 26 symbols
$ echo $?
1
```

Each kind of problem gets one line: a code, how often it occurs, how many records it touches, and where to find the first. The counts are exact, however many there are. The last line says how much was read, and which alphabet the symbols were checked against.

`validate` needs no index, never changes the file, and reads standard input when the name is `-`. It is a useful gate, though not a proof that a file is right: a sequence can be perfectly formed and still be the wrong one.

[Exit status](#exit-status) | [What is an error](#what-is-an-error) | [Alphabets](#alphabets) | [Headers](#headers) | [Repair](#repair) | [For scripts](#for-scripts) | [Memory](#memory)

## Exit status

- **0**: nothing was found.
- **2**: only warnings.
- **1**: an error, or a check that could not finish.

`--strict` turns 2 into 1, for a pipeline that should stop at any finding. The report itself stays the same.

<!-- file: uneven.fa -->
```text
>chr1 uneven lines
ACGTAC
GTACGTACGT
ACG
```

```console
$ z-fasta validate uneven.fa
WARNINGS uneven.fa: 0 errors in 0 codes, 1 warning in 1 code; 0 of 1 record with errors, 1 with warnings
warning [format.inconsistent_wrapping] 1 record; first at line 3 column 1, record 1 "chr1": Sequence line width differs from the record's wrap width. expected_width=6 actual_width=10
complete: examined 41 bytes, 4 lines, 1 record, 19 symbols; nucleotide alphabet chosen from 19 symbols
$ echo $?
2
$ z-fasta validate --strict uneven.fa > report.txt
$ echo $?
1
```

## What is an error

An error means that a command, or another tool, will refuse the file or read it wrongly. A warning marks something unusual that z-fasta can still read.

| Errors                         | What it means                                           |
| ------------------------------ | ------------------------------------------------------- |
| `fasta.no_records`             | the file holds no header                                |
| `fasta.content_before_header`  | text before the first `>`                               |
| `fasta.comment_line`           | a line in a record that starts with `;`                 |
| `fasta.empty_identifier`       | nothing between `>` and the first space                 |
| `fasta.duplicate_identifier`   | a name already used by an earlier record                |
| `fasta.identifier_too_long`    | a name over 65,535 bytes, which no index can hold       |
| `fasta.header_control_byte`    | a control byte in a header                              |
| `fasta.sequence_control_byte`  | a control byte in a sequence line                       |
| `sequence.invalid_symbol`      | a symbol outside the alphabet                           |

| Warnings                          | What it means                                        |
| --------------------------------- | ---------------------------------------------------- |
| `fasta.leading_comment`           | a `;` comment line above the first header            |
| `fasta.empty_record`              | a header with no symbols after it                    |
| `fasta.long_header`               | more than 1,024 bytes after the `>`                  |
| `fasta.sequence_header_marker`    | a `>` in the middle of a sequence line               |
| `fasta.sequence_comment_marker`   | a `;` in the middle of a sequence line               |
| `header.convention_mismatch`      | a header that does not fit `--schema`                |
| `format.inconsistent_wrapping`    | sequence lines of different widths in one record     |
| `format.sequence_whitespace`      | spaces or tabs in a sequence line                    |
| `format.blank_sequence_line`      | a blank line inside a record                         |
| `format.mixed_line_endings`       | some lines end in LF and others in CRLF              |
| `format.leading_bom`              | a byte-order mark at the start of the file           |
| `format.missing_terminal_newline` | no newline at the end of the file                    |

[FASTA records](FASTA-Records) gives the rules behind these. With `--index`, `validate` also compares the file with its index and can report eight more codes ([Indexing](Indexing#check-an-index-against-its-fasta)).

## Alphabets

To decide what counts as a wrong symbol, `validate` first has to know what the file holds. It looks at the first 100,000 symbols and picks nucleotide or protein by the [90 percent rule](FASTA-Records#nucleotide-or-protein). The sample can mislead when a file opens with something unusual, so name the type when you know it:

```console
$ printf '>r1\nACGU\n' | z-fasta validate --type dna -
INVALID stdin: 1 error in 1 code, 0 warnings in 0 codes; 1 of 1 record with errors, 0 with warnings
error [sequence.invalid_symbol] 1 byte in 1 record; first at line 2 column 4, record 1 "r1": Sequence byte is outside the selected alphabet. byte=0x55
complete: examined 9 bytes, 2 lines, 1 record, 4 symbols; dna alphabet
```

- `--type dna` accepts the IUPAC codes without `U`, and `--type rna` the same codes with `U` in place of `T`. The automatic nucleotide alphabet accepts both letters.
- `--type protein` accepts the 26 letters, `*` for a stop, and `-` for a gap.
- `--type any` accepts every symbol and still checks everything else.
- `--custom-alphabet` takes the exact bytes to accept, and here case matters. With `;` among them, it is a symbol in every record. An aligned DNA file is the usual reason. A gap is not a nucleotide code, so a few of them are reported as errors, and many of them make the file pass for protein:

```console
$ printf '>a\nACG--T\n>b\nACGTTT\n' | z-fasta validate --custom-alphabet ACGTN- -
OK stdin: no findings
complete: examined 20 bytes, 4 lines, 2 records, 12 symbols; custom alphabet
```

The other types accept both cases.

## Headers

`--max-header-len N` moves the 1,024-byte limit for a long header. `--schema uniprot` and `--schema refseq` check that each identifier looks like one from that database:

```console
$ printf '>NC_000001.11 human\nACGT\n>chr1\nACGT\n' | z-fasta validate --schema refseq -
WARNINGS stdin: 0 errors in 0 codes, 1 warning in 1 code; 0 of 2 records with errors, 1 with warnings
warning [header.convention_mismatch] 1 record; first at line 3 column 1, record 2 "chr1": Header does not match the selected convention. convention=refseq
complete: examined 36 bytes, 4 lines, 2 records, 8 symbols; nucleotide alphabet chosen from 8 symbols
```

A RefSeq name must start with an accession prefix: `AC_`, `NC_`, `NG_`, `NT_`, `NW_`, `NZ_`, `NM_`, `XM_`, `NR_`, `XR_`, `AP_`, `NP_`, `WP_`, `XP_`, or `YP_`. For UniProt, the expected form is `sp|ACCESSION|NAME` or `tr|ACCESSION|NAME`. Neither option checks that the accession exists.

## Repair

`--fix` writes a copy with an even layout, in the same pass as the check. It changes how the sequence is laid out and never what it says:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/repair-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/repair-light.png">
    <img alt="The lines of messy.fa beside the copy that fix writes. The trailing spaces, the uneven line, the blank line, and the missing final newline are gone: the first record is one line of 20 symbols. The question mark, the second chr1, and the empty record are still there." src="assets/repair-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> <code>messy.fa</code> and its copy. The blue marks of Figure 1 are gone. The orange and violet ones are not, because fixing them would mean inventing or dropping data.</sub></p>

```console
$ z-fasta validate --fix -o clean.fa messy.fa > report.txt
$ echo $?
1
$ cat clean.fa
>chr1 first copy
ACGTACGTACGTACGTACG?
>chr1 second copy
GGTTAA
>empty
$ z-fasta validate clean.fa
INVALID clean.fa: 2 errors in 2 codes, 1 warning in 1 code; 2 of 3 records with errors, 1 with warnings
warning [fasta.empty_record] 1 record; first at line 5 column 1, record 3 "empty": FASTA record contains no sequence symbols.
error [fasta.duplicate_identifier] 1 record; first at line 3 column 2, record 2 "chr1": Identifier duplicates an earlier record. First defined at line 1 column 2.
error [sequence.invalid_symbol] 1 byte in 1 record; first at line 2 column 20, record 1 "chr1": Sequence byte is outside the selected alphabet. byte=0x3f
complete: examined 70 bytes, 5 lines, 3 records, 26 symbols; nucleotide alphabet chosen from 26 symbols
```

The report describes the input. The exit status leaves out the layout warnings, since the copy no longer has them; here it is 1 because of the two errors, which the copy still holds. Check the copy before you use it. Headers and the [comments](FASTA-Records#comments) above the first one are copied byte for byte, and sequence lines are wrapped at 60 symbols, or at the number `--width` gives.

The last line of the report says what the copy changed, and that can be more than the warnings name. CRLF line endings, blank lines before the first header, and even lines of another width are nothing to warn about, but the copy does not keep them:

```console
$ tail -1 report.txt
copy wrapped at 60: 1 record rewrapped, 1 blank line removed, 1 line stripped of whitespace, final newline added
$ printf '\r\n>chr1\r\nACGTAC\r\nGTAC\r\n' > windows.fa
$ z-fasta validate --fix -o unix.fa windows.fa
OK windows.fa: no findings
complete: examined 23 bytes, 4 lines, 1 record, 10 symbols; nucleotide alphabet chosen from 10 symbols
copy wrapped at 60: 1 record rewrapped, 3 lines changed from CRLF to LF, 1 blank line removed
$ z-fasta validate --fix -o same.fa unix.fa | tail -1
copy wrapped at 60: no changes
```

`no changes` means that the copy holds the same bytes as the input.

The copy goes to the file named by `-o`, which cannot be the input, whether by another path or through a symbolic link. It appears only when it is complete; until then, a file already there stays as it was.

**Some files are refused**, with `repair.blocked`, because a copy could not keep what they hold:

- text before the first header, which belongs to no record
- a `;` comment line in a record, whose text is no sequence and has no place in the copy
- a control byte in a header or a sequence line
- a `>` or a `;` in the middle of a sequence line, which new wrapping could turn into a header or a comment
- no records at all

```console
$ printf 'stray text\n>a\nACGT\n' > stray.fa
$ z-fasta validate --fix -o copy.fa stray.fa
INVALID stray.fa: 1 error in 1 code, 0 warnings in 0 codes; 0 of 1 record with errors, 0 with warnings
error [fasta.content_before_header] 1 line; first at line 1 column 1: Content appears before the first FASTA header. content_bytes=10
complete: examined 19 bytes, 3 lines, 1 record, 4 symbols; nucleotide alphabet chosen from 4 symbols
error [repair.blocked] validate: "stray.fa":1 column=1 offset=0: Rewrite is blocked by the reported data condition. reason_code=fasta.content_before_header content_bytes=10 repair_policy=preserve_symbols
hint: Correct the file at the place named above first.
$ ls copy.fa
ls: cannot access 'copy.fa': No such file or directory
```

## For scripts

`--json` prints the report as one JSON object, with the same facts in named fields:

```console
$ z-fasta validate --json messy.fa | jq '.validation | {outcome, completion}'
{
  "outcome": "invalid",
  "completion": "complete"
}
$ z-fasta validate --json messy.fa | jq -c '.validation.codes[] | [.code, .severity, .occurrences]'
["fasta.empty_record","warning","1"]
["fasta.duplicate_identifier","error","1"]
["sequence.invalid_symbol","error","1"]
["format.sequence_whitespace","warning","1"]
["format.blank_sequence_line","warning","1"]
["format.inconsistent_wrapping","warning","1"]
["format.missing_terminal_newline","warning","1"]
```

- `outcome` is `clean`, `warnings`, `invalid`, or `incomplete`.
- `completion` is `complete`, or says that the scan stopped early. It is `interrupted` after a read error or when memory runs out: the report then covers what was read, and the failure is on standard error too.
- `copy` holds what `--fix` changed, one field for each kind of change, and is `null` when no copy was written.
- Counts and positions are strings, so that no JSON reader rounds a large one.

[Error diagnostics](Error-Diagnostics) describes the object around `validation`, which every command shares.

## Memory

One part of the check has to remember something about every record: the search for repeated names. On a file, `validate` compares the first 65,536 names as they come. Of a larger file it keeps only a hash of each name, 8 bytes, so a million names take 8 MiB. The hashes of further names go to a temporary file, and the peak stays near 9 MiB however many records there are. Where no [temporary file](Indexing#safe-to-run-again) can be made, or the disk is full, they stay in memory.

A hash that comes up twice is only a suspicion. `validate` then reads the file a second time and compares the names behind it letter by letter, so the report is exact, and a file with more than 65,536 records and a repeated name takes up to twice as long as one without.

A pipe cannot be read twice. From there `validate` keeps the names themselves, and its memory grows with their number. With `--index`, checking the table of names of a `.zfi` adds a third of a byte for each record.

`--max-name-memory BYTES` caps that part. When the cap is reached, the search for repeated names stops, and with it the check of a `.zfi`'s table of names, which has to know the repeats. Every other check still finishes, and the report says it is incomplete. A file needs a cap of at least 1 MiB, and with 10 MiB or more it is reached only when hundreds of thousands of names are repeated. A cap as small as this one stops the search at once:

```console
$ z-fasta validate --max-name-memory 100 messy.fa > report.txt
$ echo $?
1
$ head -1 report.txt
INVALID messy.fa: 1 error in 1 code, 5 warnings in 5 codes; 1 of 3 records with errors, 2 with warnings
$ tail -2 report.txt
warning [format.missing_terminal_newline] at line 8 column 7: Nonempty file has no terminal newline.
incomplete: examined 74 bytes, 8 lines, 3 records, 26 symbols; nucleotide alphabet chosen from 26 symbols; duplicate check stopped at record 1 at its 100-byte name budget
```

## Related pages

- [Indexing](Indexing): the next step for a file that passed.
- [Recipes](Recipes#check-files-in-ci): a gate for a pipeline or CI job.
- [Troubleshooting](Troubleshooting): what to do about a refusal.
