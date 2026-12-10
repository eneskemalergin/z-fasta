# Error Diagnostics

A message is for a person and a code is for a program. Every z-fasta failure carries both, along with the facts it was based on, as a line of text with a hint below it, or as one JSON object. The wording may improve at any time. Codes change rarely, and the changelog names each change.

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

<!-- file: rows.bed -->
```text
chr1	0	4
chr1	9	5
```

```console
$ z-fasta index example.fa
wrote example.fa.zfi (2 sequences)
$ z-fasta get example.fa --bed rows.bed
error [request.bed.invalid_interval] get: "rows.bed":2 column=6 offset=14 request=2: BED end must be greater than start. start=9 end=5 coordinate_system=zero_based_half_open
hint: Correct the reported request or select the intended index.
$ echo $?
1
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/error-line-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/error-line-light.png">
    <img alt="The error line in four rows. The code, request.bed.invalid_interval in square brackets, is highlighted as what a script should test. The other parts are the command, the file with its line and column, the byte offset from 0, the request number, the message, and the facts behind it." src="assets/error-line-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> The first line above, broken into rows to name its parts. Parts that do not apply to a failure are left out.</sub></p>

The second line, `hint:`, says what to do next. [Troubleshooting](Troubleshooting) goes from a code to its fix.

[Where things go](#where-things-go) | [As JSON](#as-json) | [Reading the object](#reading-the-object) | [In a script](#in-a-script) | [Every code](#every-code)

## Where things go

- **Standard output** holds what you asked for: FASTA, a `.fai`, statistics, or a validation report.
- **Standard error** holds failures, and the notes from `index` and `--summary`.

The findings of `validate` are its result, so they go to standard output, and only a check that could not run goes to standard error. [The cheat sheet](Command-Cheat-Sheet#exit-status) lists the exit statuses.

## As JSON

`--error-format=json` writes a failure as one JSON object on one line. It works with every command, before or after its name:

```console
$ z-fasta get example.fa chr1:30-40 --error-format=json 2> failure.json
$ echo $?
1
$ jq '.failure.primary | {code, request, data}' failure.json
{
  "code": "request.start_after_sequence",
  "request": "1",
  "data": {
    "start": "30",
    "sequence_length": "25"
  }
}
```

A run that succeeds writes nothing there, except `get --summary`, whose summary becomes an object too:

```console
$ z-fasta get example.fa chr1 --summary --error-format=json 2>&1 >/dev/null | jq '{kind, region_count: .metrics.region_count}'
{
  "kind": "summary",
  "region_count": "1"
}
```

`validate --json` prints the same kind of object to standard output, with the report under `validation` ([Validation and repair](Validation-and-Repair#for-scripts)).

If the option itself is misspelled, z-fasta cannot know which form you wanted, and answers in text. A full disk or a closed pipe can also stop a report from arriving, so treat a missing object together with a nonzero status as a failure, not as success.

## Reading the object

| Field                               | What it tells you                                                                          |
| ----------------------------------- | ------------------------------------------------------------------------------------------ |
| `kind`                              | `failure`, or `summary` when the run succeeded                                             |
| `accepted`                          | `true` when the work is complete and nothing blocks its use; under `--strict`, warnings do |
| `operation`                         | the command; `work_complete` and `complete` say whether it finished                        |
| `failure.primary`                   | the failure itself                                                                         |
| `failure.primary.code`              | what to branch on; the message is not in the object                                        |
| `failure.primary.source`            | which input, by its role; `sources` gives the file names                                   |
| `failure.primary.location`          | byte offset from 0, line and column from 1                                                 |
| `failure.primary.record`, `request` | which record or request, from 1                                                            |
| `failure.primary.data`              | the facts, in fields the list below names                                                  |
| `failure.secondary`                 | up to two later problems, such as a temporary file that stayed                             |
| `outputs`                           | how far each output got; `may_be_partial` marks one not to trust                           |
| `catalog_revision`                  | the version of the list of codes, separate from the program's                              |

- **A field that is `null`** was not known. z-fasta does not guess.
- **Counts, lengths, and positions are strings**, even small ones, because many JSON readers round integers past 2^53. A byte value or a version is a number.
- **Names and paths** are objects with `encoding`, `value`, and `truncated`, since either can hold bytes that are not text. `encoding` is `utf8` or `base64`. A truncated value is only the beginning.
- **A field can end in `_min`**, as `observed_bytes_min` does when a line is longer than its buffer. It is then a lower bound: z-fasta stopped before it knew the exact number.

A future version may add codes and fields. Pass on the ones you do not know, and do not read them as success.

## In a script

Keep the output and the report apart, look at the exit status first, and only then use either:

```console
$ z-fasta get example.fa chr9 --error-format=json > out.fa 2> failure.json || jq -r .failure.primary.code failure.json
request.sequence_not_found
```

## Every code

There are 112. Each entry gives the kind (a failure stops the command; a finding is something `validate` or a loader saw in the data), what one occurrence of a finding is counted per, and the fields under `data`. Ten findings are warnings: `fasta.empty_record`, `fasta.long_header`, `fasta.sequence_header_marker`, `header.convention_mismatch`, and the six `format.` codes. Everything else is an error.

- `usage`
  - `usage.command_required`: failure; no fields.
  - `usage.unknown_command`: failure; fields `command`.
  - `usage.unknown_option`: failure; fields `option`.
  - `usage.missing_argument`: failure; fields `argument`.
  - `usage.extra_argument`: failure; fields `argument`, `allowed_count`.
  - `usage.missing_option_value`: failure; fields `option`, `expected`.
  - `usage.repeated_option`: failure; fields `option`.
  - `usage.conflicting_options`: failure; fields `arguments`.
  - `usage.option_requires`: failure; fields `option`, `required`.
  - `usage.invalid_option_value`: failure; fields `option`, `expected`, `value`.
- `io`
  - `io.file_not_found`: failure; no fields.
  - `io.access_denied`: failure; no fields.
  - `io.invalid_path`: failure; fields `reason`, `limit_bytes`.
  - `io.open_failed`: failure; no fields.
  - `io.stat_failed`: failure; no fields.
  - `io.read_failed`: failure; fields `requested_bytes`.
  - `io.unexpected_eof`: failure; fields `read_kind`, then `requested_bytes` and `received_bytes`, or `delimiter` and `observed_bytes`.
  - `io.map_failed`: failure; fields `map_bytes`.
  - `io.create_failed`: failure; no fields.
  - `io.write_failed`: failure; no fields.
  - `io.flush_failed`: failure; no fields.
  - `io.publish_failed`: failure; no fields.
  - `io.temp_unavailable`: failure; fields `purpose`, `attempts`.
  - `io.cleanup_failed`: failure; fields `resource_role`.
- `resource`
  - `resource.out_of_memory`: failure; fields `allocation_role`, `requested_bytes`.
  - `resource.capacity_limit_exceeded`: failure; fields `capacity_role`, `limit`, `required`.
  - `resource.count_overflow`: failure; fields `counter`, `max_value`, `current`, `increment`.
  - `resource.line_buffer_exceeded`: failure; fields `buffer_bytes`, `observed_bytes`.
- `input`
  - `input.changed`: failure; fields `changed_fields`, `before`, `after`, `disappeared`.
  - `input.unsupported_format`: failure; fields `detected`.
- `fasta`
  - `fasta.no_records`: finding per file; no fields.
  - `fasta.content_before_header`: finding per line; fields `content_bytes`.
  - `fasta.header_control_byte`: finding per byte; fields `byte`, `grammar`.
  - `fasta.sequence_control_byte`: finding per byte; fields `byte`, `grammar`.
  - `fasta.sequence_header_marker`: finding per byte; no fields.
  - `fasta.empty_record`: finding per record; no fields.
  - `fasta.empty_identifier`: finding per record; no fields.
  - `fasta.duplicate_identifier`: finding per record; fields `identifier`.
  - `fasta.identifier_too_long`: finding per record; fields `observed_bytes`, `limit_bytes`.
  - `fasta.long_header`: finding per record; fields `observed_bytes`, `limit_bytes`.
- `header`
  - `header.convention_mismatch`: finding per record; fields `convention`.
- `sequence`
  - `sequence.invalid_symbol`: finding per byte; fields `byte`, `policy`.
- `format`
  - `format.sequence_whitespace`: finding per line; fields `whitespace_bytes`.
  - `format.blank_sequence_line`: finding per line; no fields.
  - `format.inconsistent_wrapping`: finding per record; fields `expected_width`, `actual_width`.
  - `format.leading_bom`: finding per file; no fields.
  - `format.missing_terminal_newline`: finding per file; no fields.
  - `format.mixed_line_endings`: finding per file; no fields.
- `index`
  - `index.initial_header_required`: finding per file; fields `byte`, `required_offset`.
  - `index.no_indexable_records`: finding per file; no fields.
  - `index.identifier_too_long`: finding per record; fields `observed_bytes`, `limit_bytes`, `format`.
  - `index.sequence_line_too_long`: finding per line; fields `field`, `observed`, `limit`, `width_role`, `format`.
  - `index.record_count_limit_exceeded`: finding per file; fields `record_count`, `max_records`, `format`, `limit_role`.
  - `index.side_table_offset_limit_exceeded`: finding per record; fields `offset`, `max_offset`, `offset_role`.
  - `index.source_timestamp_out_of_range`: finding per file; fields `timestamp_ns`, `min_ns`, `max_ns`.
  - `index.nonuniform_fai`: finding per record; fields `reason`, `expected`, `observed`.
  - `index.not_found`: failure; fields `attempted_formats`, `attempted_sources`.
  - `index.no_records`: finding per file; fields `format`.
  - `index.invalid_magic`: finding per file; fields `expected_magic`, `actual`.
  - `index.unsupported_version`: finding per file; fields `found_version`, `supported_versions`.
  - `index.truncated`: finding per file; fields `section`, `required_end`, `available_end`.
  - `index.name_footer_missing`: finding per file; no fields.
  - `index.name_table_invalid`: finding per file; fields `slot`.
  - `index.name_blob_out_of_bounds`: finding per file; fields `name_blob_bytes`, `payload_end`, `records_end`.
  - `index.name_out_of_bounds`: finding per record; fields `name_offset`, `name_bytes`, `blob_bytes`.
  - `index.zero_sequence_length`: finding per record; fields `sequence_length`.
  - `index.invalid_line_geometry`: finding per record; fields `geometry`, `constraint`.
  - `index.sequence_offset_out_of_bounds`: finding per record; fields `sequence_offset`, `source_bytes`.
  - `index.sequence_span_out_of_bounds`: finding per record; fields `required_end`, `source_bytes`, `entry`.
  - `index.arithmetic_overflow`: finding per field; fields `field`, `arithmetic`, `lhs`, `rhs`, `max_value`.
  - `index.fai.field_missing`: finding per field; fields `field`, `column_number`.
  - `index.fai.invalid_integer`: finding per field; fields `field`, `value`.
  - `index.fai.integer_out_of_range`: finding per field; fields `field`, `max_value`, `value`.
  - `index.side_table_offset_out_of_bounds`: finding per record; fields `offset`, `region_start`, `region_end`.
  - `index.side_table_misaligned`: finding per record; fields `offset`, `alignment_bytes`, `section`.
  - `index.side_table_empty`: finding per record; fields `line_count`.
  - `index.side_table_order_invalid`: finding per record; fields `table_start`, `minimum_start`.
  - `index.side_base_start_mismatch`: finding per record; fields `entry`, `base_start`, `expected_base_start`.
  - `index.side_line_geometry_invalid`: finding per record; fields `entry`, `geometry`, `constraint`.
  - `index.side_first_offset_mismatch`: finding per record; fields `first_byte_offset`, `sequence_offset`.
  - `index.side_line_order_invalid`: finding per record; fields `entry`, `byte_offset`, `minimum_offset`.
  - `index.side_sequence_length_mismatch`: finding per record; fields `indexed_length`, `side_table_bases`.
  - `index.older_than_source`: finding per file; fields `index_mtime_ns`, `source_mtime_ns`.
  - `index.source_size_mismatch`: finding per file; fields `stored_bytes`, `actual_bytes`.
  - `index.source_mtime_mismatch`: finding per file; fields `stored_mtime_ns`, `actual_mtime_ns`.
- `pair`
  - `pair.region_length_mismatch`: finding per record; fields `requested_symbols`, `observed_symbols`, `interval`, `examined_span`.
  - `pair.total_length_mismatch`: finding per file; fields `indexed_total`, `observed_total`.
  - `pair.record_missing_from_index`: finding per record; no fields.
  - `pair.record_missing_from_fasta`: finding per record; no fields.
  - `pair.sequence_length_mismatch`: finding per record; fields `indexed_length`, `observed_length`.
  - `pair.sequence_offset_mismatch`: finding per record; fields `indexed_offset`, `observed_offset`.
  - `pair.line_geometry_mismatch`: finding per record; fields `indexed_line_bases`, `indexed_line_bytes`, `indexed_layout`, `observed_line_bases`, `observed_line_bytes`, `observed_layout`.
  - `pair.side_table_mismatch`: finding per record; fields `indexed_lines`, `observed_lines`, `line`.
- `request`
  - `request.no_regions`: failure; fields `request_source`.
  - `request.sequence_not_found`: failure; fields `lookup_scope`, `index_source`, `identifier`.
  - `request.start_before_one`: failure; fields `start`, `coordinate_system`.
  - `request.start_after_sequence`: failure; fields `start`, `sequence_length`.
  - `request.end_before_start`: failure; fields `start`, `end`.
  - `request.end_after_sequence`: failure; fields `end`, `sequence_length`.
  - `request.ordinal_out_of_range`: failure; fields `ordinal`, `record_count`.
  - `request.output_buffer_too_small`: failure; fields `required_bytes`, `available_bytes`.
  - `request.identifier_too_long`: failure; fields `identifier_bytes`, `limit_bytes`.
  - `request.bed.field_missing`: failure; fields `field`, `column_number`.
  - `request.bed.invalid_coordinate`: failure; fields `field`, `coordinate_system`, `value`.
  - `request.bed.coordinate_out_of_range`: failure; fields `field`, `max_value`, `coordinate_system`, `value`.
  - `request.bed.invalid_interval`: failure; fields `start`, `end`, `coordinate_system`.
  - `request.bed.invalid_strand`: failure; fields `strand`, `accepted`.
- `transform`
  - `transform.complement_on_protein`: failure; fields `transform`, `classification`, `sample`, `identifier`.
- `repair`
  - `repair.output_is_input`: failure; fields `input`, `output`, `comparison`.
  - `repair.output_identity_unknown`: failure; fields `input`, `output`.
  - `repair.blocked`: failure; fields `reason_code`, `blocker`, `repair_policy`.
- `internal`
  - `internal.consistency_failed`: failure; fields `component`, `check`.
