# Troubleshooting

Every failure prints a code in square brackets, the file it is about, and the facts behind it. Find the code or the symptom below. Leave the FASTA and its index as they are until you know the cause: they are the evidence.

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
$ z-fasta get example.fa chr1
error [index.not_found] get: "example.fa.fai": No index was found for the FASTA input. zfi_source=zfi fai_source=fai
hint: Make one with: z-fasta index example.fa
```

[Indexes](#indexes) | [Requests](#requests) | [Input files](#input-files) | [Output](#output) | [Validation](#validation) | [Reporting a problem](#reporting-a-problem)

## Indexes

### No index was found

`index.not_found`, as above. The hint is the command that makes one. `get` never makes one itself, and looks only beside the FASTA, for its full name plus `.zfi` or `.fai`.

### The index no longer fits

`index.source_size_mismatch` and `index.source_mtime_mismatch` come from a `.zfi`, and `index.older_than_source` from a `.fai`. The FASTA changed after it was indexed. `pair.header_mismatch` means the same: its size and time still match, but a record's header is not where the index has it. Run `z-fasta index` again.

`index.source_mtime_in_future` means that the FASTA itself is dated in the future, so that even a new `.fai` counts as too old. Set its date to now with `touch example.fa` and make the `.fai` again, or use a `.zfi`, which does not mind.

### The index is damaged

Any other `index.` code while reading, such as `index.checksum_mismatch` or `index.truncated`. `index.unsupported_version` means that another version of z-fasta wrote it. Either way, index the FASTA again. A `.zfi` that is present is always the one used, so a good `.fai` beside a damaged `.zfi` does not help until the `.zfi` is replaced or removed ([Index formats](Index-Formats#which-index-is-used)).

`index` replaces its file only when the new one is complete, so an interrupted run is not the cause. A copy that was cut short, or a failing disk, is more likely.

### `--emit-fai` refuses the file

`index.nonuniform_fai`: a record has lines of different widths, and the message says where. Use a plain `z-fasta index`, or make an even copy first ([Indexing](Indexing#an-index-for-other-tools)).

## Requests

### Sequence not found

`request.sequence_not_found` prints the name it looked for. Compare that with the header, byte for byte:

- Upper and lower case differ: `Chr1` is not `chr1`.
- Only the part before the first space or tab is the name. With `>chr1 chromosome one`, ask for `chr1`.
- A region that could not be read as one becomes part of the name, as in `chr1:+5-9`.
- A line in a names file may end in a space, which counts.
- A record without any bases is not in the index.

`z-fasta index --emit-fai example.fa | cut -f 1` lists every name.

### A region is refused

- `request.start_before_one`: positions count from 1. A start of 0 usually means BED numbers.
- `request.start_after_sequence`: the record is shorter than the start.
- `request.end_before_start`: the two numbers are swapped.
- `request.commas_in_region`: the numbers must be plain digits, so `chr1:1,000-2,000` is `chr1:1000-2000`.

### A BED row is refused

The message gives the row and the column.

- `request.bed.not_tab_separated`: the row has spaces where BED needs tabs.
- `request.bed.field_missing`: the row ends before its third column, or a column is empty.
- `request.bed.invalid_interval`: the end must be greater than the start.
- `request.bed.invalid_coordinate` and `request.bed.coordinate_out_of_range`: a position is not a plain number, or is too large.
- `request.bed.invalid_strand`: under `--strand-aware`, column 6 must be `+`, `-`, `.`, or empty.

### No regions

`request.no_regions`: the names file or BED table held only blank lines and comments. If it came from a filter, look at what the filter printed.

### Complementing is refused

`transform.complement_on_protein`: the record's first 256 symbols look like protein. If the record is a protein, there is nothing to complement. If it is a nucleotide sequence full of unusual codes, `z-fasta validate --type dna` shows which ones.

## Input files

### The file is compressed

`input.unsupported_format`. Decompress it first. A `.fai` that samtools made for the compressed file does not help, because its offsets are for the uncompressed text.

### The file does not start with a header

`index.initial_header_required` prints the first byte that is neither blank nor in a `;` comment. `0xef` is the start of a byte-order mark, which some editors add. `z-fasta validate --fix -o clean.fa input.fa` writes a copy without it.

### The file is damaged

- `fasta.sequence_header_marker` from `index`: a `>` inside a sequence line, usually because two files were joined without a line break between them. [Damaged files](Indexing#damaged-files) shows the way out.
- `fasta.sequence_control_byte` or `fasta.header_control_byte` from `index`: the file has zero bytes in it, which an interrupted download or copy leaves behind. Get the file again.

### The file has nothing to index

`fasta.no_records`: the file is empty or blank. `index.no_indexable_records`: it has headers and no sequence.

### The path is not a file

`io.invalid_path`: the path is a folder, or a pipe where z-fasta needs a file. `index` and `get` jump around in the FASTA, which a pipe cannot do. `validate` and `stats` can read one.

### The file changed while it was read

`input.changed`. Something else is still writing it. Wait for that to finish, and run the command again.

## Output

### The output is empty or cut short

Look at the exit status. A `--names` or `--bed` run that fails partway can leave a part of its output behind, and [Recipes](Recipes#publish-only-a-complete-result) shows how to avoid publishing it.

### Exit status 141

The program reading the output stopped before the end, as `head` does. What it received is correct. Under `set -o pipefail`, the whole pipeline then counts as failed.

### The disk is full

`io.write_failed` or `io.flush_failed`, with the system's reason, `NoSpaceLeft`, in `cause`.

## Validation

### Exit status 2

Only warnings were found. Use `--strict` if they should fail the job.

### `INTERRUPTED` or `incomplete`

The report covers part of the file, so it is not a pass, even with no findings. `INTERRUPTED` means the check had to stop: a read error, a lack of memory, a compressed file, or a damaged index. Standard error says which. `incomplete` means the repeated-name check reached `--max-name-memory`.

### `--fix` refuses the file

`repair.blocked` names what a copy could not keep: text before the first header, a `;` comment line in a record, a control byte, or a `>` or `;` inside a sequence line. It also refuses a file without records. Such comment lines can go if you do not need them: `awk '/^>/ { r = 1 } !r || !/^;/' input.fa > clean.fa`. A `>` inside a line often comes from two files joined without a newline between them. Correct it in the source, since only you can know what was meant ([Validation and repair](Validation-and-Repair#repair)).

### `--fix` refuses the output

`repair.output_is_input`: the output is the input, perhaps by another path or through a symbolic link. Choose another.

### `--index` reports `pair.` errors

The index and the FASTA disagree. Index the FASTA again.

## Reporting a problem

[Open an issue](https://github.com/eneskemalergin/z-fasta/issues) with the version (`z-fasta --version`), the exact command, the exit status, and what it printed. A small FASTA that shows the problem helps most. Never attach private biological data to a public report.
