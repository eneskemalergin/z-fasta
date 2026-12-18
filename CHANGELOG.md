<!-- markdownlint-disable MD024 -->

# Changelog

All notable changes to z-fasta are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project follows [Semantic Versioning](https://semver.org/). Until 1.0, any version may change the commands, their output, the index format, or the Zig package.

## [Unreleased]

Three changes need action:

- **Index every FASTA again.** A `.zfi` has a new format: an older file stops this version with `index.unsupported_version`, and a new one stops older versions and programs built with the older package. A `.fai` works as before.
- **Repair these files again, from the original.** Versions 0.4.0 to 0.4.3 could write a wrong copy of them.
  - A file with `;` comment lines: their text went into the sequence. Earlier versions did this with `--fix-format-only`.
  - A file with a `;` inside a sequence line: it could land at the start of a line, which makes that line a comment.
  - A file with a `>` inside a sequence line, repaired with `--type any`: it could land at the start of a line and split the record.
- **Run `stats` again on files with repeated names that had only a `.fai` from samtools.** Up to 0.4.3 the report left out every record that repeats a name, because that `.fai` does.

### Added

- **Open-ended regions** (`get`): `chr1:1000` reads from base 1000 to the end, and `chr1:-2000` reads the first 2000 bases. A record whose whole name has one of these forms is found first, so Ensembl names work as before.
- **Statistics without an index** (`stats`): a FASTA that has no `.zfi` is read once, and `-` reads standard input. So `zcat genome.fa.gz | z-fasta stats -` works, and `z-fasta get ref.fa --names ids.txt | z-fasta stats -` describes chosen records. Before, `stats` stopped with `index.not_found`.
- **Several files** (`stats`): one command reports on any number of files. `--table` prints one tab-separated row for each, and `--json` one JSON object on a line of its own. A pipe can take the place of a file, as in `z-fasta stats --table <(zcat a.fa.gz) <(zcat b.fa.gz)`.
- **Genome size** (`stats --genome-size N`): the report adds NG50, LG50, NG90, LG90, and auNG, which measure an assembly against the size of the genome instead of its own. A mark the assembly does not reach is `n/a`.
- **Gaps and contigs** (`stats --assembly`): the report counts runs of 10 or more N as gaps, and adds the number, N50, L50, N90, L90, and auN of the contigs between them. It also says how many records and contigs reach 1, 5, 10, 25, and 50 kb.
- **Records named like a region** (`get`): `chr1:3-6` finds the record of that name when the file has no `chr1`, so the output of `get` can be asked for its own records. Before, they needed `--names`.
- **Help for one command** (`--help`): `z-fasta get --help` prints the help of `get` alone, and the other commands do the same. `z-fasta --help` still prints everything.

### Changed

- **Damaged files** (`index`):
  - A `>` inside a sequence line and zero bytes stop the command, and it writes no index. Before, two files joined without a line break between them were indexed, and `get` returned the second header as bases.
  - Symbols that fit neither the nucleotide nor the protein codes get a warning, since they often come from a header that lost its `>`.
- **Error messages**: some mistakes get a message that names the cause, and a hint with the next step.
  - Without an index, or with one that is outdated, damaged, or from another version, the hint gives the command that makes one.
  - A wrong file name, a compressed file, a FASTQ, a name that is not in the file, and a wrong value for `--type` or `--schema` each have a hint that says what to do.
  - A region with commas, such as `chr1:1,000-2,000`, stops with `request.commas_in_region`. Before, the code was `request.sequence_not_found`.
  - A BED row with spaces instead of tabs stops with `request.bed.not_tab_separated`. Before, the code was `request.bed.field_missing`.
  - A FASTA dated in the future stops with `index.source_mtime_in_future` when it has only a `.fai`. Before, the code was `index.older_than_source`.
  - A long path keeps its end, so the message shows the file name.
- **`.zfi` version 3.**
  - **Smaller.** A record takes 16 bytes instead of 24, the names stay in the FASTA, and a side table has one row for each run of equal lines, not one for each line. The index of the human transcripts is 5.4 MB instead of 36.5, of Swiss-Prot 12.1 instead of 28.3, and of human chromosome 1 with one odd line in it 3 KB instead of 99.6 MB.
  - **It holds the letters of the FASTA:** how often each one occurs, how many are lower case, and, for nucleotides, where each run of N is.
  - **Faster to write where a file has many records.** `index` takes about 40% less time on the transcripts and on 1 million records, 20% less on Swiss-Prot, and a twelfth of the time on that chromosome. Counting the letters costs about 10% more time on the human genome, up to 20% on a soft-masked chromosome, and up to 90% on a protein alignment. Memory stays below 3 MiB, however many records or bases there are; a list of many runs of N adds up to 4 MiB.
  - **`get` compares a name with the header line in the FASTA.** An index of another file with the same size and time stops with `pair.header_mismatch`; it could give one record's bases under another's name.
  - **Every part has a check.** A damaged index stops with `index.checksum_mismatch`; one changed byte could give wrong bases.
  - **`validate --index`** compares a `.zfi` in file order, since it holds no names, and its table of names, its letters, and its runs of N as wholes. It takes 8% to 20% less time on files with many records, and about 10% more on a genome.
  - **Limits.** A FASTA up to 16 TiB, instead of 256, with sequences up to 1 TiB.
- **Gaps and stops** (`stats`): `-` and `*` have lines of their own, `gap` and `stop`. Before, a gap counted as `invalid`, and so did a stop in a nucleotide file.
- **Record count** (`stats`): the report calls it `records`, which was `indexed_records` before.
- **`stats` reads no sequence with a `.zfi`.** The human genome takes 0.3 ms instead of 403, Swiss-Prot 3 ms instead of 166, and the transcripts 2 ms instead of 84. The report is the same. Without a `.zfi` it reads the FASTA itself, which takes 20% to 60% less time than by way of a `.fai`.
- **Memory** (`stats`): it no longer grows with the number of records, and stays near 1 MiB. Before, 16 million records took 61 MiB, and a `.fai` out of file order 111 MiB for each million.
- **`get` with thousands of regions** takes 8% to 21% less time on files with many records, and up to 7% more on the human genome and proteome. With `--rc` it takes 38% to 47% less, because the index already says that a file holds only nucleotides.
- **Zig package.** `RecordInfo.name` lasts until the next call on the reader, instead of until `deinit`. With a `.zfi`, `record` and `lookup` read the name in the FASTA, and a short record's bases with it. 1,000 lookups take a third to half less time on files with many records, and up to 13% more on the human genome and proteome. Fetching every record in file order takes 43% to 83% less time, but asking only for all the names takes longer.
- **Diagnostics catalog `0.5.0-1`.** `index.checksum_mismatch`, `index.side_table_invalid`, `pair.header_mismatch`, and `pair.section_mismatch` are new, and `pair.side_table_mismatch` counts rows instead of lines (`indexed_entries`, `observed_entries`, `entry`).
- **Files with many records** (`validate`): the check is faster, by 20% on the human transcripts and proteome, 40% on Swiss-Prot, 55% on a million short records, and 65% on 16 million.
- **Uneven lines** (`validate`, `validate --fix`): a file whose lines differ in width is checked in 40% less time and repaired in a third less.
- **Memory of a file with many records** (`validate`): it stays below 9 MiB, where a million records took 19 MiB and 16 million 283. Past 65,536 records only an 8-byte hash of each name is kept, and past about a million the hashes go to a temporary file. The report is the same. A file with more than 65,536 records and a repeated name is read twice. With `--index`, 4 million records take 10 MiB instead of 110, and a million with a `.fai` in another order 49 instead of 127. From a pipe nothing changes. `--max-name-memory` of 10 MiB or more is no longer reached by the number of records.
- **Zig package**: `validation.NameSource` has `environ`, which allows the check a temporary file. Without it the hashes stay in memory.
- **Long lists of names, with a `.zfi`** (`get --names`): they take about half the memory, 8 MiB instead of 17 for all 575,748 names of Swiss-Prot. In file order they take up to 6% more time.
- **Lists of names, with a `.fai`** (`get --names`, `get --bed`): a long list takes less than half the memory and up to 60% less time. All names of Swiss-Prot take 39 MiB instead of 99. A list from a pipe costs what it costs from a file, up to 1/16 of the size of the `.fai`: on 4 million records, 1,000 names take 19 ms and 1 MiB instead of 490 ms and 318 MiB. A longer one takes about half the memory it did, and less time.
- **Opening a `.fai`** (Zig package): on files with many records it needs less than half the memory and is faster.
- **`index --emit-fai`** is faster on files with many records: about 25% less time on 1 million records and on Swiss-Prot, 14% on the human transcripts.

### Removed

- **Diagnostic codes for parts a `.zfi` no longer has:** `index.arithmetic_overflow`, `index.name_blob_out_of_bounds`, `index.name_footer_missing`, `index.name_out_of_bounds`, `index.name_table_invalid`, and the ten `index.side_` codes that `index.side_table_invalid` and `index.checksum_mismatch` replace. `index.record_count_limit_exceeded` loses `limit_role`, which had one value left.

### Fixed

- **A wrong line in a long list** (`get --names`, `get --bed`): a list in a file is checked to its end before anything is written, so a name that is not in the index, a region past the end of its record, or a damaged row leaves the output empty. Before, a list of more than 65,536 names or 4,096 rows could write the records of the lines before it, and in `z-fasta get ref.fa --bed list.bed | z-fasta stats -` the report was about those. A list from a pipe is still checked in parts.
- **Repeated names beside a `.fai`** (`stats`): every record with bases counts. samtools leaves the later records of a name out of its `.fai`, and `stats` took the list of records from there. It does not use a `.fai` any more, so an old or damaged one no longer stops it either.
- **Comment lines** (`validate`): a line that starts with `;` is an error of its own, `fasta.comment_line`, and its letters do not count as sequence. `--fix` refuses a file that holds one.
- **Marks inside a sequence line** (`validate`):
  - A `;` there gets a warning, `fasta.sequence_comment_marker`, and `--fix` refuses the file, as it does for a `>`.
  - With `--type any`, a `>` is found on every line. Before, it could go unnoticed after the first line of a record.
- **Changes of a repaired copy** (`validate --fix`): the last line of the report, and `copy` in the JSON, say what the copy changed. Before, the report of a file with CRLF line endings, or with blank lines before the first header, said `no findings` although the copy differed.
- **Temporary files** (`index`):
  - They go to `/var/tmp` before `/tmp`, which many Linux systems keep in memory. Before, a run could be stopped for lack of memory although `index` itself needed little.
  - A run that is stopped, with Ctrl-C for example, leaves none behind.

## [0.4.3] - 2026-12-09

`index` needs less memory for files with many records, and `validate` is faster on short sequence lines. The wiki is rewritten, and the benchmarks are built anew. Index files stay valid, and the output of every command is the same as in 0.4.2, except for one prefix of UniProt names.

### Changed

- **Files with many records** (`index`, `validate`):
  - `index` needs about half the memory.
  - `validate` is faster when many sequence lines are short.
  - Records whose header and last line are together as long as a full line no longer slow both commands down.
- **Wiki**: every page is rewritten. The examples are the output of the tool on files that the pages show, and a new page says what counts as a [name, a base, and a record](https://github.com/eneskemalergin/z-fasta/wiki/FASTA-Records).
- **Benchmarks** ([`bench/`](https://github.com/eneskemalergin/z-fasta/tree/main/bench)): every command has a page with tables and figures for what it is used for, and the answers of all tools are checked before they are timed. `tools/install.sh` installs each tool on its own, compares every download with its checksum, and checks with `--check` what is installed. The results of 0.3.5 to 0.4.1 are kept in `bench/HISTORY.md`.

### Fixed

- **UniProt names** (`validate --schema uniprot`): a complete name with the prefix `db`, such as `db|P12345|ABC_HUMAN`, gets a warning. The format description uses `db` as a placeholder, and real names start with `sp` or `tr`.
- **Figures in the benchmark reports** (`bench/`): the memory of z-fasta was that of the program that measured it, and the memory of noodles and rust-bio in the reports on `stats` was about twice too high. rust-bio was listed as an indexer, which it does not offer.

### Known limitations

- **Repairs of files with a `;`** (`validate --fix`): do not repair a file with comment lines, which start with `;`, or with a `;` inside a sequence line. In the copy, the text of a comment is part of the sequence, and a `;` from inside a line can stand at the start of one. With `--type any`, a `>` inside a sequence line can start a new record in the copy.
- **Repeated names beside a `.fai`** (`stats`): when a file has only a `.fai` from samtools, the report leaves out every record that repeats a name, because the `.fai` does not list it. With a `.zfi`, the report counts them all.

## [0.4.2] - 2026-12-02

Compressed files are refused by every command, `validate` works on pipes of any size, and the release binaries run on more computers. Index files and error codes are the same as in 0.4.1.

One change needs action:

- **Build z-fasta from source on x86-64 computers without AVX2.** The release binary needs it (`x86_64_v3`).

### Changed

- **Release binaries**: they are built for a named kind of processor, not for the computer that built them.
  - The Linux binary for arm64 runs on every 64-bit Arm processor. That of 0.4.1 needed SVE, which Apple Silicon, the Raspberry Pi, and Graviton2 lack.
  - The macOS binary for arm64 runs on every Mac with Apple Silicon.
  - The binaries are a little smaller.

### Fixed

- **Compressed files**: gzip and BGZF files stop every command and `RecordReader` with `input.unsupported_format`. Before, `get` could print compressed bytes as sequence and end with status 0, when a `.fai` of samtools stood beside the file. `index` and `validate` reported a missing header.
- **Pipes** (`validate`): a pipe or a FIFO as the file, as in `validate <(zcat genome.fa.gz)`, gives the same report as `validate -`. Before, the check broke off with `io.read_failed` for a file with many names or with a repeated one, and `--fix` failed with `input.changed`.
- **Directories** (`validate`): a directory in place of the file stops the command with `io.invalid_path`, as in the other commands.
- **RefSeq names** (`validate --schema refseq`): the prefixes `AC_`, `AP_`, `WP_`, and `YP_` are accepted, so protein sets of bacteria and viruses give no warnings.
- **A FASTA dated in the future** (`get`, `stats`): it works with its `.zfi`, which is checked by the size and the time that it holds. An outdated `.zfi` stops the command with `index.source_size_mismatch` or `index.source_mtime_mismatch` instead of `index.older_than_source`. A `.fai` is still checked by its age.
- **Errors as JSON** (`--error-format=json`): `may_be_partial` is `false` when standard output was written completely. Before, it could be `true` with `get --summary`, and when `validate` ended early but printed its report.
- **Place of an error** (`index`, `validate`): the error says at which record it happened when a sequence line is too long for an index, and when the memory runs out while a name is read or compared.

## [0.4.1] - 2026-11-22

Faults that turned up after 0.4.0 are fixed. Index files stay valid, and sequences from `get` are the same. `stats` can report another type and composition for a file with many gaps.

### Added

- **Header marks inside a sequence** (`validate`): a `>` in the middle of a sequence line gets the warning `fasta.sequence_header_marker`, and `--fix` refuses the file. In 0.4.0, such a mark could land at the start of a line of the copy and split the record. The revision of the codes is `0.4.1-1`.
- **Citation** (`CITATION.cff`): GitHub offers a reference to the project under "Cite this repository".

### Changed

- **What counts as FASTA**:
  - `index` and `RecordReader` skip blank lines before the first header, as `validate` does. A file with nothing else has no records (`fasta.no_records`).
  - A `.fai` may have CRLF line endings, as in samtools.
- **Numbers** (`get`, `validate`): regions and options accept only digits. Before, `chr1:1_0-2_0`, `chr1:+2-+4`, and `--width +4` were read as numbers.
- **Nucleotide or protein** (`get`, `stats`): gaps and stops are left out of the decision, so an alignment of nucleotides with gaps counts as nucleotide. `get --rc` decides by the first 256 bases of the record, whichever region is asked for.
- **Results of `validate`**:
  - A file with an error is `invalid`, even when the search for repeated names stopped at its limit.
  - `-o -` is refused. Before, it wrote a file named `-`.
- **Permissions** (`index`, `validate --fix`): a file that is replaced keeps its permissions.
- **Names and paths** (`stats`): control characters are shown as escapes, as in error messages ([#40](https://github.com/eneskemalergin/z-fasta/issues/40)).
- **README and wiki**: they say where z-fasta and samtools differ, and link to [z-fastq](https://github.com/eneskemalergin/z-fastq) and [Zipir](https://github.com/eneskemalergin/zipir).

### Fixed

- **Many records with one name** (`index`): the time grows with the number of records again. In 0.4.0, it grew with its square, so 200,000 such records took many seconds ([#39](https://github.com/eneskemalergin/z-fasta/issues/39)).
- **Damaged indexes** (`get`, `stats`): a damaged `.zfi` always ends in an error with its code, and never in a crash.
- **Inputs that are no regular files** (`index`, `get`, `stats`):
  - A pipe, a FIFO, or a directory as the FASTA or its index stops the command with `io.invalid_path`. Before, the error was `fasta.no_records`, and with a FIFO the command waited ([#41](https://github.com/eneskemalergin/z-fasta/issues/41)).
  - A directory in place of an output file stops the command before it starts to work.
  - A `.zfi` that is a dead link is an error. Before, the `.fai` was used without a word.
- **Reports of `validate`**:
  - `--index` goes on after a name that is too long for an index ([#42](https://github.com/eneskemalergin/z-fasta/issues/42)).
  - `--json --fix` says `aborted` when the copy was thrown away, and `fasta.duplicate_identifier` holds the name in `data.identifier`.
- **Uneven lines** (`index --emit-fai`): the error `index.nonuniform_fai` gives the width of the line as `observed` and that of the record as `expected`.

## [0.4.0] - 2026-10-15

Zig programs can use z-fasta as a package. `validate` is new from the ground up: it reads a file once, counts every finding exactly, and names each kind with a code. All commands are faster and most need less memory, and `get` returns the same sequences as in 0.3.5.

Three changes need action:

- **Index every FASTA again.** The `.zfi` has a new version, and an older file stops the command with `index.unsupported_version`. A `.fai` from samtools or from 0.3.5 stays valid.
- **Update scripts that read the output of `validate`.** Its report, its JSON, and its codes are new.
- **Remove `--dedup`, `--no-dedup`, `validate --summary`, and `--fix-format-only` from your commands.** They stop a command as unknown options. The index always holds every record, `--json` always prints one object, and `--fix` keeps letters outside the alphabet by itself.

### Added

- **Zig package** (`@import("z-fasta")`): Zig programs work with FASTA files by the rules of the commands. A call never prints or exits, and describes its failure in a `diagnostics.Failure` that the caller owns ([#35](https://github.com/eneskemalergin/z-fasta/issues/35), [#36](https://github.com/eneskemalergin/z-fasta/issues/36)).
  - `IndexedReader` opens a FASTA with its index once and fetches zero-based, half-open intervals by record or by name. Opening takes the same time for an index of any size.
  - `RecordReader` reads whole records from any `std.Io.Reader` into memory that the caller provides, and allocates nothing.
  - `validation.validate` and `validation.repair` do the work of `validate` and `--fix` on any reader.
  - [The wiki](https://github.com/eneskemalergin/z-fasta/wiki/Library) shows the setup and how to use each of them.
- **Check of an index** (`validate --index[=PATH]`): the same pass compares every record with its entry in the index that `get` would use, or in the `.zfi` or `.fai` that is named. Six `pair.*` codes report the differences.
- **Options of `validate`** (`--type`, `--width`, `--max-name-memory`):
  - `--type` names the alphabet: `dna`, `rna`, `protein`, or `any`. With `auto`, the first 100,000 symbols decide, as before.
  - `--width` sets the line width of a repaired copy, which is 60 by default.
  - `--max-name-memory` limits the memory for the search for repeated names. Past the limit, the report is incomplete and never clean.
  - `-` in place of the file reads standard input.
- **Names that are too long** (`validate`): a name of more than 65,535 bytes, which no index can hold, has the code `fasta.identifier_too_long`.

### Changed

- **Checks** (`validate`): the command needs little memory for a file of any size, and about as much time as `index`.
  - The report has one line for each kind of finding, with the exact number, the records concerned, and the first place. The list no longer ends after 10,000 findings ([#31](https://github.com/eneskemalergin/z-fasta/issues/31)).
  - `--json` prints one object with the outcome, the state of each check, and the totals. Names that are no valid text are given in base64, and a name that is cut has its full length beside it ([#30](https://github.com/eneskemalergin/z-fasta/issues/30)).
  - The codes replace the kinds of the old report. They are `header.convention_mismatch`, `sequence.invalid_symbol`, and those that start with `fasta.` or `format.`.
  - Blanks inside a sequence line are a warning, because `index` and `get` skip them. Other control characters, empty names, and text before the first header are errors. `--schema` looks at the name and not at the whole header.
- **Repairs** (`validate --fix`): the copy is written in the same pass. Repeated names and letters outside the alphabet stay in it and are reported. A repair is refused only for a file without records, with text before the first header, or with control characters.
- **Repeated names** (`index`, `stats`): every record with bases is in the index, so `stats` counts records with repeated names too. `get` still returns the first record of a name.
- **Speed and memory**:
  - `stats` and `validate --fix` are several times faster. So is `get` with a `.zfi`, because it reads only the entries that it needs.
  - `index` is faster than 0.3.4 again, after 0.3.5 was slower ([#34](https://github.com/eneskemalergin/z-fasta/issues/34)).
  - A `.zfi` is smaller, and every command starts faster.
  - The commands and the package need only a small stack, so they work in threads with little of it.
- **Closed output** (`get genome.fa chr1 | head`): when the reader stops early, the command ends quietly with status 141, as after `SIGPIPE`. Before, it printed `io.write_failed` and ended with status 1, as it still does for other failures to write.
- **Size of the program**: it is about an eighth larger than 0.3.5, for the new reports and for reading files piece by piece ([#37](https://github.com/eneskemalergin/z-fasta/issues/37)).

### Removed

- **Fields and codes of the JSON output**:
  - `schema_version` is gone. `catalog_revision` and `producer.version` say which version wrote a report.
  - `index.name_not_embedded`, `io.seek_failed`, the stage `seek`, `bound_source`, and values that no command ever produced are gone.
  - `index.no_indexable_records`, which means that every record is empty, and `index.name_footer_missing` have no fields any more.

### Fixed

- **Long rows of a `.fai`** (`get`, `stats`): a row of more than 64 KiB works for regions on the command line too, and in an index that is out of file order.
- **Index paths that are no files**: a directory gives the same error, `io.map_failed`, in every command. A FIFO fails at once. Before, the command waited for somebody to write to it.
- **Temporary files** (`index`): only their owner can read them.
- **Paths in messages**: they show 48 bytes instead of 24, so most file names are complete.
- **Help** (`--help`): it lists `get --summary`, `-h`, and `-V`.

## [0.3.5] - 2026-10-10

`index` no longer loses records, as versions 0.3.2 to 0.3.4 could. Every error has a stable code, names the place where it happened, and can be read as JSON. The format of the index files and the output of commands that succeed are otherwise the same as in 0.3.4.

One change needs action:

- **Index every FASTA again, and replace every `.fai` that `index` wrote.** An index of an older version can be wrong without an error, and the check for an outdated index does not notice it.
  - Versions 0.3.2 to 0.3.4 can leave out a record. When the last line of a record and the header after it are together exactly as long as a full line, both are taken for sequence. `get` then does not find the record of this header, and returns its header and its bases with the record before it. This happens in ordinary files with many short records and short headers.
  - Versions 0.3.0 to 0.3.4 can give wrong bases for a record that has a space or a tab in one of its later lines, or several short lines that are together exactly as long as a full one.

### Added

- **Error codes**: each error of a command has a code such as `request.sequence_not_found`, names the file, the record, and the position, and ends with a hint ([#32](https://github.com/eneskemalergin/z-fasta/issues/32)). [The wiki](https://github.com/eneskemalergin/z-fasta/wiki/Error-Diagnostics) explains them.
- **Errors as JSON** (`--error-format=json`): a failure is one JSON object on standard error, with its code, its place, its cause, and how far the output got. Bytes that are no valid text are given in base64, so nothing is lost. The `--summary` of `get` has the same form. The default is `text`, and the revision of the codes is `0.3.5-1`.

### Changed

- **Text of the messages**: errors start with `error` and their code instead of `error:`. Names and paths are escaped and cut to a fixed length.
- **Output that cannot be written**: a command ends with an error when its help, its version, or its last lines cannot be written. Before, it ended with status 0 ([#26](https://github.com/eneskemalergin/z-fasta/issues/26)).
- **Findings after the first 10,000** (`validate`): the message says that the count went on. Before, it said that the check had stopped ([#28](https://github.com/eneskemalergin/z-fasta/issues/28)).

### Fixed

- **Text before the first header** (`validate --fix`): the repair is refused. Before, this text was missing from the copy without a word ([#24](https://github.com/eneskemalergin/z-fasta/issues/24)).
- **Output of a repair** (`validate --fix`): the copy is not written when the FASTA changes during the run, or when the command cannot tell the output from the input ([#29](https://github.com/eneskemalergin/z-fasta/issues/29)). A file that was there before stays as it was.
- **A `.fai` with an empty column** (`get`, `stats`): the index is refused. Before, the columns behind it could be read in the wrong place ([#25](https://github.com/eneskemalergin/z-fasta/issues/25)).
- **Control characters in names** (`validate`): they are shown as escapes, so a name cannot change the terminal ([#27](https://github.com/eneskemalergin/z-fasta/issues/27)).

## [0.3.4] - 2026-10-07

`index` needs much less memory for files with many long names, and `get` for lists of names and BED files. The output and the index files are the same as in 0.3.3. As there, an index can lack records, which 0.3.5 corrects.

### Changed

- **Memory**:
  - `index` leaves the names of a large file in the FASTA, and moves the rest of its work to temporary files ([#13](https://github.com/eneskemalergin/z-fasta/issues/13)).
  - `get` keeps only the entries of the records that a list of names or a BED file asks for ([#14](https://github.com/eneskemalergin/z-fasta/issues/14)). When the list or the BED file comes from a pipe, it still loads the whole index.
- **Building from source**: the instructions use `zig` from the `PATH`, in version 0.16.0. Before, they named a script that the repository does not contain.
- **Benchmarks** (`bench/`): all results are measured again. The report on `get` shows where it has become slower.

### Fixed

- **Number of records** (`index`): a file with more than 4,294,967,295 records stops with an error, before the count overflows.

## [0.3.3] - 2026-08-18

The benchmarks use current versions of the other tools. The program does the same as 0.3.2. As there, an index can lack records, which 0.3.5 corrects.

### Added

- **Installer for the benchmark tools** (`tools/install.sh`): it builds every tool that z-fasta is compared with, in its pinned version, inside the folder of the project.

### Changed

- **noodles and rust-bio** (`tools/`): the small programs around both libraries use noodles 0.66.0 and rust-bio 4.0.1, and offer `index`, `get`, and a complete `stats`.

### Fixed

- **Comparison with samtools 1.24** (`bench/get`): this version breaks the lines in other places than z-fasta, which counted as a difference. The comparison checks headers, bases, and order, and leaves the line breaks aside.
- **Sizes of the programs** (`bench/README.md`): the table gives the sizes of the programs themselves. Before, it gave those of links or wrappers for some of them.

## [0.3.2] - 2026-08-08

Every command has one mode that is fast and needs little memory, so the options for special modes are gone. `stats` prints a new and longer report, and the documentation is a wiki. Index files made by 0.3.0 or 0.3.1 stay valid. Those that 0.3.2 writes can lack records, which 0.3.5 corrects.

Four changes need action:

- **Remove `--low-mem`, `--chunk-size`, and `--index-only` from your commands.** They stop a command as unknown options. `index` always needs as little memory as `--low-mem` did, `get` works through BED files of any size, and `stats` has one complete report.
- **Update scripts that read the report of `stats`.** Its lines have other names and another order.
- **Index files again whose `.zfi` is from 0.2.9 or older.** Such an index is refused as corrupt. Versions 0.3.0 and 0.3.1 still read it.
- **Run the Linux release in WSL on Windows.** There are no Windows archives any more.

### Added

- **Wiki**: installation, workflows, limits, recipes, and troubleshooting have [pages of their own](https://github.com/eneskemalergin/z-fasta/wiki), and the README is a short overview.
- **Report** (`stats`):
  - The lengths have quartiles and a range, and auN has two decimals.
  - For nucleotides, T and U are counted apart, and ambiguity codes and invalid symbols have lines of their own. U counts as a base in the GC content, so the share is lower for files with U. For proteins, every residue is listed, with stops and invalid symbols.

### Changed

- **Memory**:
  - `index` and `stats` read a FASTA through a small buffer instead of mapping it into memory as a whole. `index --emit-fai` prints its rows only when the whole FASTA fits into a `.fai`.
  - `get` keeps only the records that it needs from a `.fai`, and works through lists of names and BED files without holding all of their results.
- **Repeated names** (`get`, `stats`):
  - `get` returns the first record of a name. Before, it returned the last one when the index listed several.
  - `stats` describes the records in the index and no longer counts repeats, which `validate` reports.
- **One source of regions** (`get`): regions on the command line, `--names`, and `--bed` exclude each other. The time of `--summary` includes loading the index and reading the list.
- **BED coordinates** (`get --bed`): only digits are accepted. Before, `+0` was read as a number.
- **More than one FASTA** (`index`, `stats`): a second file stops the command. Before, all but the last were ignored.
- **Options of `validate`** (`-o`, `--fix-format-only`): both need `--fix`.
- **Notes in the header** (`get --annotate-rc`): the option works with `--strand-aware` alone, and the note says what was done to each row. Before, it needed `--rc`, `--complement-only`, or `--reverse-only`.
- **Protein letters** (`validate`): B, J, and Z are valid ambiguity codes.
- **Benchmarks** (`bench/`): they follow the single modes. For `stats`, SeqKit and seqtk are marked as partial, because they report less.

### Removed

- **Options** (`index --low-mem`, `get --chunk-size`, `stats --index-only`): the default modes do their work.
- **Windows archives**: releases are for Linux and macOS, on x86-64 and arm64.

### Fixed

- **Loss of the input** (`validate --fix`): an output path that is the input under another name, such as a symbolic link or `./genome.fa`, is refused. Versions 0.3.0 and 0.3.1 emptied the input file, also through a hard link. A hard link gets the copy now, and the input stays as it is.
- **A FASTA that changes while it is indexed** (`index`): the command stops when the size or the time of the file has changed, and writes no index.
- **Interrupted and failed output** (`index`, `validate --fix`): files get their name only when they are complete. A `.fai` that cannot be written to standard output is an error.
- **Limits** (`index`, `get`): a sequence line that is too long for an index stops with an error, and so does an index with entries that overlap.
- **Findings after the first 10,000** (`validate`): the counts go on. A last line that is wider than the others is reported.
- **Numbers** (`stats`): auN, percentages, and GC skew are exact for files of any size, and the command stops when an index does not fit its FASTA.

## [0.3.1] - 2026-08-02

A record without a name no longer makes an index unusable, and `validate --fix` repairs files with any number of findings. The commands, their options, and the index files are the same as in 0.3.0.

### Changed

- **Release files**: the binaries are about a tenth of their size, because they hold no debug information.
- **Memory** (`index --low-mem`): it needs less for files with many records.
- **Benchmarks** (`bench/`): the reports tell the `.zfi` from the `.fai` and compare more tools and modes. A report is only written from complete results.

### Fixed

- **Records without a name** (`get`, `stats`): a FASTA with a bare `>` works through its `.zfi` and its `.fai`. Before, both commands called the index corrupt.
- **Low memory** (`index --low-mem`): the index is the same as that of the default mode for lines with trailing blanks and for mixed line endings too, and `--emit-fai` refuses the same files in both modes. In 0.3.0, the two could differ.
- **Repairs of files with many findings** (`validate --fix`): after 10,000 findings, the command warns that its list is cut, and ends with status 0 when the copy is clean. Before, it ended with an error although the copy was written. A check without `--fix` still ends with an error there.

## [0.3.0] - 2026-07-28

A new command, `validate`, checks FASTA files and writes repaired copies. `get` and `stats` work on files with uneven lines, and z-fasta runs on Windows as well as on Linux and macOS. For files with even lines, the output is the same as in 0.2.9, apart from the changes below.

Two changes need action:

- **Index every FASTA again.** An older `.zfi` is still read, but it does not describe uneven lines, so `get` can return wrong bases from it. It may also not notice that a FASTA of the same size has changed.
- **Add `--emit-fai` where a script reads the `.fai` of `index --low-mem`.** This mode writes a `.zfi` now, as the default mode does, and standard output stays empty.

### Added

- **Checks** (`validate`): the command reports repeated names, invalid characters, NUL bytes, a UTF-8 byte order mark, lines of different width, trailing whitespace, empty records, mixed line endings, a missing line break at the end, and long headers.
  - `--schema` checks the headers against the form of UniProt or RefSeq, `--custom-alphabet` names the letters that are allowed, and `--max-header-len` sets the longest header, which is 1,024 bytes by default.
  - `--json` prints one object for each finding, or a single one with `--summary`.
  - The exit status is 1 after an error and 2 after a warning, which `--strict` counts as an error. After 10,000 findings, the check stops with an error.
- **Repairs** (`validate --fix -o FILE`): a copy gets even lines and loses blanks, blank lines, and other faults of the format. It is refused when the file has errors that a copy would keep, such as repeated names. With `--fix-format-only`, invalid characters do not stand in the way.
- **Files with uneven lines** (`index`, `get`, `stats`): lines of different width, trailing blanks, blank lines, and mixed line endings are described in the `.zfi`, so `get` returns the right bases. Before, `get` could return wrong bases for such a file without an error, or refuse its index as corrupt.
- **Windows**: z-fasta runs on Windows with the same commands. Releases have archives for Linux, macOS, and Windows, each for x86-64 and arm64.

### Changed

- **Index files** (`index`): a `.zfi` holds the names of the records, so a lookup does not read the headers in the FASTA. Beside the size of the FASTA, it holds the time, and is refused when one of them has changed. A `.fai` is still checked by its age only.
- **Low memory** (`index --low-mem`): it works for files with uneven lines and for a `.zfi`, and needs little memory for large genomes too.
- **Repeated names** (`stats`): the report counts the records that repeat an earlier name. With `--index-only`, it says `n/a`, unless the index was made with `--no-dedup`. Before, the number was always 0.
- **Unknown options**: every command stops with an error. Before, an unknown option was taken for a file or a region.
- **Nucleotide or protein** (`get`, `stats`, `validate`): all commands decide by the same rule. `get --rc` and `--complement-only` look at no more than 256 bases of a record.
- **Speed and memory** (`get`, `stats`): a single region through a `.fai` is much faster when the file has many records, and `--rc` and `--complement-only` are faster. `get` needs less memory with BED files, and `stats` with large files.
- **Benchmarks** (`bench/`): they run with zebrac instead of hyperfine, compare with noodles and rust-bio too, and include files with uneven lines. Downloaded data is checked by size and hash.

### Fixed

- **A `.fai` for uneven files** (`index --emit-fai`): the command stops with an error and names the `.zfi` as the way out. Before, it wrote rows that do not describe such a file.
- **No line break at the end** (`get`, `stats`): the last record of a file may end without one. Before, the index of such a file was refused as corrupt when its last line was a full one.

## [0.2.9] - 2026-06-24

An interrupted `index` leaves no cut index behind, and `get` limits its memory for many long regions. For files with lines of equal length, the output is the same as in 0.2.8.

### Changed

- **Memory** (`get`): a call with many long regions no longer holds all of them at once.
- **Speed**: `stats` is faster on files with lines of equal length, `get` with many regions, and `index` on records with lines of equal length.
- **Large inputs** (`get`): a list of names over 512 MiB is refused, and so is a BED file of that size with `--chunk-size -1`.
- **Messages and help**:
  - A BED row that is too long is named by its line number and the limit of 4,096 bytes.
  - `--help` says that `--low-mem` only writes a `.fai`, that `--no-dedup` keeps every record while `get` returns the last one of a name, that one call takes at most 1,024 regions, and that `--chunk-size 1` is only for debugging.

### Fixed

- **Interrupted runs** (`index`): the `.zfi` gets its name only when it is complete. Before, a run that was stopped left a cut file.
- **Rows before an error** (`index --emit-fai`, `index --low-mem`): when the command stops with an error, the rows of the records before it are printed. Before, they were missing.

## [0.2.8] - 2026-05-15

`get` returns the reverse complement, the complement, or the reverse of a sequence. `index` counts the bases of wrapped records correctly again.

One change needs action:

- **Index the files again that version 0.2.6 or 0.2.7 indexed.** Both counted the last line break of a wrapped record as a base when its last line was shorter than the others. The length of such a record is too high in the `.zfi` and the `.fai`, by one, or by two with CRLF line endings. `get` can then print the `>` of the next header after the bases.

### Added

- **Reverse and complement** (`get`): `--rc` returns the reverse complement, `--complement-only` the complement, and `--reverse-only` the reverse. They work for regions, lists of names, and BED rows.
  - `--rc` and `--complement-only` stop with an error for a protein.
  - `--annotate-rc` notes in the header what was done to the sequence.
- **Benchmark of the reverse complement** (`bench/`): `--rc` is measured beside samtools, and beside bedtools with seqtk.

### Changed

- **Headers of BED rows** (`get --strand-aware`): the header of a row on the `-` strand no longer ends with `:rc`.
- **Nucleotide or protein** (`stats`): all IUPAC codes and U count as nucleotides, in upper and lower case. Before, a file with many of them could be taken for protein.

## [0.2.7] - 2026-05-13

`get` takes its regions from a BED file, from a list of names, or from a pipe. Everything that worked in 0.2.6 gives the same output.

### Added

- **BED files** (`get --bed FILE`): every row gives one region, in BED coordinates. Comment, `track`, and `browser` lines are skipped, and `-` reads the rows from standard input.
  - With `--strand-aware`, or `--honor-strand`, rows with `-` in the strand column give the reverse complement, and their header ends with `:rc`.
  - `--chunk-size N` sets how many rows are worked on at once. The default is 4096, and `-1` takes all rows at once.
- **Lists of names** (`get --names FILE`): the file names one record on each line, and `get` returns the whole records. Empty lines and lines that start with `#` are skipped.
- **Summary** (`get --summary`): a line on standard error gives the number of regions and bases, the time, and the regions per second.

## [0.2.6] - 2026-04-27

All commands are faster. The output is the same as in 0.2.5, with one exception: `index` counts the last line break of a wrapped record as a base when its last line is shorter than the others, which 0.2.8 corrects.

### Changed

- **Speed**:
  - Every command starts faster.
  - `get` is faster with a few regions and with long sequences.
  - `stats` is faster on files with lines of equal length, and `--index-only` loads less of the index.
  - `index` is faster on records with lines of equal length.

## [0.2.5] - 2026-04-27

z-fasta is built with a new version of Zig. The commands and their output are the same as in 0.2.4.

One change needs action:

- **Build from source with Zig 0.16.0.** Zig 0.14.0 can no longer build z-fasta.

## [0.2.4] - 2026-04-02

`get` takes many regions in one call and reads the index only once for all of them. The output for a single region is the same as in 0.2.3.

### Added

- **Several regions** (`get`): one call takes up to 1,024 regions and writes them in the order in which they were given. A region may be given more than once.
- **Benchmark of several regions** (`bench/`): calls with 1 to 100 regions are measured, and their output is compared with samtools.

## [0.2.3] - 2026-03-30

`index --low-mem` writes the same `.fai` as the default mode, and `get` and `stats` use a good `.fai` when the `.zfi` is damaged or outdated. Commands, options, and index files are the same as in 0.2.2.

One change needs action:

- **Repeat `index --low-mem` for files of more than 4 MB.** Versions 0.1.0 to 0.2.2 read the file in pieces of 4 MB, and could cut a name short or give wrong line lengths where a header or a line crossed from one piece to the next.

### Changed

- **Benchmarks** (`bench/`):
  - pyfaidx takes part for `index` and `get`, and seqtk for `get` and `stats`. SeqKit is run as `seqkit stats -a`, which computes N50 and GC as z-fasta does.
  - A new part runs every indexer on files with uneven lines, CRLF line endings, and trailing spaces, and reports which of them accept such files.
  - A script checks the version of every tool, and installs pyfaidx.

### Fixed

- **Long names** (`index --low-mem`): a name of more than 4,096 bytes stops the command with an error. Before, it was cut.
- **Damaged and outdated indexes** (`get`, `stats`):
  - A `.zfi` with impossible entries is refused as corrupt. Before, it was used.
  - Without a good `.zfi`, a good `.fai` beside the FASTA is used. Before, a damaged or outdated `.zfi` stopped the command.

## [0.2.2] - 2026-03-08

The benchmarks cover all three commands. The program does the same as 0.2.1.

### Added

- **Benchmarks of `get` and `stats`** (`bench/`): `get` is measured beside samtools, SeqKit, and fastahack, and `stats` beside SeqKit, on files of growing size and on real data. Each command has a report with tables and figures. `--skip-real` leaves out the real data.

### Fixed

- **Speed of `stats --index-only`** (README): the stated time was too short and is corrected.

## [0.2.1] - 2026-03-07

This version changes the tests of the project. The program does the same as 0.2.0.

### Changed

- **Tests** (`zig build test`): they run without samtools. The comparison with samtools is a script of its own in `bench/`.

## [0.2.0] - 2026-03-06

z-fasta can read a sequence and describe a file, in addition to indexing it. `index` and the files it writes are the same as in 0.1.0.

### Added

- **Regions** (`get`): a record or a part of it is found through the index and written as `samtools faidx` writes it, with 60 bases in a line. A region is `NAME`, `NAME:START-END`, or `NAME:START-`.
  - A name may contain colons, as those of Ensembl do.
  - An end past the record is cut to its length, as in samtools.
- **Statistics** (`stats`): the report gives the number of sequences and bases, the shortest, longest, mean, and median length, N50, L50, N90, L90, and auN.
  - For nucleotides, it adds the shares of A, C, G, T, and N, the GC content without N, the GC skew, and the soft-masked share. For proteins, it adds the three most frequent amino acids with their names, and the lowercase share.
  - With `--index-only`, it reads only the index and leaves out the composition.
- **Choice of the index** (`get`, `stats`): both use the `.zfi` beside the FASTA, or a `.fai` when there is none. An index that is older than the FASTA is refused, and so is a `.zfi` when the size of the FASTA has changed.
- **Benchmarks** (`bench/`): the output of `get` is compared with samtools, and the numbers of `stats` with Biopython.

## [0.1.0] - 2026-02-28

This is the first release of z-fasta. It has one command, `index`, which writes the same `.fai` as `samtools faidx` several times faster and on a single core, or a compact index of its own.

### Added

- **Index** (`index`): a FASTA gets a binary index beside it, `{file}.zfi`. With `--emit-fai`, the index goes to standard output as a `.fai` instead, byte for byte as samtools writes it.
- **Repeated names** (`--no-dedup`): only the first record of a name is listed, as in samtools. The option lists every record.
- **Low memory** (`--low-mem`): the file is read piece by piece instead of being mapped into memory as a whole. This mode writes a `.fai`.
- **Benchmarks** (`bench/`): scripts compare the speed, the memory, and the output of `index` with samtools, on a human genome, transcriptome, and proteome and on awkward small files.
- **Help and version** (`--help`, `--version`): `z-fasta --help` explains the command and its options.
- **Building from source**: z-fasta needs Zig 0.14.0 and nothing else.

[0.4.3]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.4.3
[0.4.2]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.4.2
[0.4.1]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.4.1
[0.4.0]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.4.0
[0.3.5]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.3.5
[0.3.4]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.3.4
[0.3.3]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.3.3
[0.3.2]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.3.2
[0.3.1]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.3.1
[0.3.0]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.3.0
[0.2.8]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.2.8
[0.2.7]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.2.7
[0.2.6]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.2.6
[0.2.3]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.2.3
[0.1.0]: https://github.com/eneskemalergin/z-fasta/releases/tag/v0.1.0
