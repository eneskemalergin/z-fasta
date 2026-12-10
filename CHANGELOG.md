<!-- markdownlint-disable MD007 MD024 -->

# Changelog

All notable changes to z-fasta will be documented in this file.

## [Unreleased]

### Changed

- **Wiki.** The pages are rewritten so that each fact has one home. Examples are the tool's own output on files the pages show, and figures, light and dark, are drawn from the same files by `tools/wiki_figures.py`. A new page, FASTA Records, says what z-fasta takes for a name, a base, and a record.
- **Benchmarks** are rebuilt around what each command is for: a lookup against the number of records in the file, the cost of each further region, a whole chromosome, what each validator notices. Each command has a `README.md` in `bench/` with its tables and figures, light and dark, and [`bench/README.md`](bench/README.md) puts the four side by side. Answers are checked against programs that share no code with z-fasta, and every refusal and every defect against the code it must have. [`bench/HISTORY.md`](bench/HISTORY.md) keeps the measurements of 0.3.5 to 0.4.1.
- **Benchmark memory** is now the tool's own. The earlier reports gave z-fasta about 3.5 MiB on every file, which was the runner's footprint; a lookup peaks below 1 MiB.
- **rust-bio** is no longer listed as an indexer, since it has none: that lane timed code of this repository. Its `get` lane read the index twice, and no longer does.
- **noodles and rust-bio** were charged for this repository's own code in the earlier `stats` reports: the program around them kept every name twice. On files with many records their memory was given as about twice what it is, 86 MiB on Swiss-Prot instead of 46.
- **`tools/install.sh`** installs each benchmark tool on its own, the zebrac runner included, checks every download against a SHA-256, and can verify what is installed (`--check`). The runner's binary is no longer in the repository.
- **Memory figures** in the wiki are measured: `validate` keeps about 18 bytes per name, not 8 to 16.
- **Files with many short records** validate faster: on 1 million records of 100 bases, `validate` takes about 30% less time. Records whose header and last line are together as long as one full line no longer cost `validate` and `index` three times as much as others.
- **`index`** needs about half the memory to write a `.zfi` for a file with many records: 6 MiB instead of 10.6 for 1 million, 39 instead of 77 for 8 million. The files it writes are the same.

### Fixed

- **`validate --schema uniprot`** no longer accepts names that start with `db|`, the placeholder in UniProt's format description. Real headers start with `sp|` or `tr|`.

## [0.4.2] - 2026-12-02

A patch release: gzip input refused everywhere, `validate` on pipes, and release binaries built for a named CPU. `.zfi` files and the diagnostics catalog (`0.4.1-1`) are unchanged, so no re-index is needed.

### Changed

- **Release binaries name their CPU** instead of taking the build machine's. x86-64 binaries need AVX2 (`x86_64_v3`); older CPUs need a build from source. arm64 binaries run on any 64-bit Arm CPU on Linux, where 0.4.1 used SVE instructions that Apple Silicon, Raspberry Pi, and Graviton2 lack, and on any Apple Silicon Mac.
- **Smaller binary.** The stripped Linux x86-64 binary is about 33 KB smaller: `stats` sorts the records of an out-of-order `.fai` with the radix sort that its length percentiles use.

### Fixed

- **Gzip and BGZF input** fails with `input.unsupported_format` in every command. With a samtools `.fai` beside `genome.fa.gz`, `get` could print compressed bytes as sequence and exit 0; `index` and `validate` reported a missing header instead. `RecordReader` fails the same way.
- **`validate` on a pipe or FIFO path**, such as `validate <(zcat genome.fa.gz)`, gives the report that `validate -` gives. Files with more than about 77,000 names, or with a duplicate name, ended `interrupted` with `io.read_failed`; `--fix` on a FIFO failed with `input.changed`.
- **`validate` on a directory** fails with `io.invalid_path`, as the other commands do, instead of printing an interrupted report and `io.read_failed`.
- **`validate --schema refseq`** accepts the prefixes `AC_`, `AP_`, `WP_`, and `YP_`, so NCBI prokaryotic and viral protein sets no longer warn.
- **A FASTA dated ahead of the clock** loads through its `.zfi`, whose own age is no longer checked: the stored FASTA size and time decide. A stale `.zfi` therefore fails with `index.source_size_mismatch` or `index.source_mtime_mismatch`, never `index.older_than_source`; `.fai` keeps the age check.
- **`--error-format=json`** reports `may_be_partial: false` for stdout once the final flush succeeds, for `get --summary` and for a `validate` that stops early but delivers its report.
- **Three failures name their record**: in `index`, a sequence line whose line break takes it past 4 GiB, and running out of memory while reading an identifier; in `validate`, running out of memory while checking for duplicate identifiers.

## [0.4.1] - 2026-11-22

A maintenance release: fixes for what turned up after 0.4.0, documentation that matches the code, and links to z-fastq. `.zfi` files are unchanged, so no re-index is needed. The diagnostics catalog moves to `0.4.1-1`.

### Added

- **Citation file and social preview.** `CITATION.cff` enables GitHub's "Cite this repository"; `assets/social-preview.png` is built by `tools/social_preview.sh`.
- **`fasta.sequence_header_marker`.** A `validate` warning for each `>` inside a sequence line, which a rewrapped copy could turn into a header; `--fix` refuses such a file.

### Changed

- **Input rules.**
  - Blank lines before the first header are skipped by `index` and `RecordReader`, as `validate` skips them; a file of only blank lines reports `fasta.no_records`.
  - Region bounds and numeric options are ASCII digits only: `chr1:1_0-2_0`, `chr1:+2-+4`, and `--width +4` are no longer read as numbers.
  - `.fai` rows may end in CRLF, as samtools allows.
- **Sequence type.**
  - `get`'s complement guard samples each record's first 256 bases, so every request on a record gets the same verdict.
  - `get` and `stats` leave gap (`-`) and stop (`*`) bytes out of the count, so a gapped nucleotide alignment is nucleotide.
- **`validate`.**
  - Any error makes the outcome `invalid`, even when the duplicate check stopped at its budget.
  - `-o -` is refused instead of creating a file named `-`.
  - A replaced output keeps its permissions; so does a `.zfi` that `index` replaces.
- **`stats` escapes names and the path** as diagnostics do (closes [#40](https://github.com/eneskemalergin/z-fasta/issues/40)).
- **Docs.** The README and wiki link [z-fastq](https://github.com/eneskemalergin/z-fastq) and [Zipir](https://github.com/eneskemalergin/zipir), and say where z-fasta and samtools differ.

### Fixed

- **Performance.** Records sharing one name index in linear time instead of quadratic: 200,000 records named `a` take milliseconds instead of about 14 seconds (closes [#39](https://github.com/eneskemalergin/z-fasta/issues/39)).
- **Crashes and memory safety.** A damaged `.zfi` fails with its coded error in every build mode.
- **Inputs that are not regular files** (closes [#41](https://github.com/eneskemalergin/z-fasta/issues/41)).
  - A pipe, FIFO, or directory as the FASTA or a sidecar fails with `io.invalid_path` instead of `fasta.no_records`, without waiting on a FIFO.
  - A directory at an output path fails before any work.
  - A dangling `.zfi` link blocks `.fai` fallback instead of being treated as absent.
- **Diagnostics.**
  - `validate --index` goes on past an identifier too long for any index (closes [#42](https://github.com/eneskemalergin/z-fasta/issues/42)).
  - `index.nonuniform_fai` reports the offending line as `observed` and the record's width as `expected`.
  - `fasta.duplicate_identifier` fills `data.identifier`.
  - `validate --json --fix` reports a discarded output as `aborted`, matching stderr.

## [0.4.0] - 2026-10-15

The 0.4.0 update is a huge one. It makes z-fasta also a rudimentary library, so other Zig projects can take it as a package dependency. Another large change is the error codes and diagnostic flexibility I wanted to provide: begun in 0.3.5, they now cover `validate` too, which is rebuilt as one streaming pass. They have ballooned the binary size, but I believe they serve pipeline usage better and make it easy to track what went wrong. Alongside this I've made various improvements, especially around speed and memory footprint (`get`, `stats`, and `validate --fix` are several times faster), and fixed the issues and bugs that I could find.

Two changes need action:

- **Re-index.** `.zfi` is now version 2; an older `.zfi` fails with `index.unsupported_version`. `.fai` files are unchanged.
- **Update scripts that read `validate` output.** Its report, codes, and options changed; see Changed and Removed.

### Added

- **Zig package (closes [#35](https://github.com/eneskemalergin/z-fasta/issues/35), [#36](https://github.com/eneskemalergin/z-fasta/issues/36)).** `@import("z-fasta")` gives the CLI's rules without running it; calls fill a caller-owned `diagnostics.Failure` and never print or exit.
  - `IndexedReader` opens a FASTA and its sidecar once and fetches zero-based, half-open intervals by record or name; `open` costs the same for any index size (10 transcriptome regions: 1.3 ms and 3 MiB, against 19 ms and 37 MiB for a full load).
  - `RecordReader` streams whole records from any `std.Io.Reader` into caller storage, by `index`'s rules, without allocating.
  - `validation.validate` and `validation.repair` run `validate` and `--fix` over any reader.
  - The wiki's [Zig package](https://github.com/eneskemalergin/z-fasta/wiki/Library) page covers setup, the three APIs, and how zero-based ordinals relate to one-based diagnostics.
- **`validate --index[=PATH]`** checks in the same pass that the index `get` would load (or the named `.zfi` or `.fai`) describes the FASTA: each record `index` would write is compared with its entry, and six `pair.*` codes report the differences.
- **`validate` options.**
  - `--type auto|dna|rna|protein|any` names the alphabet instead of sampling the first 100,000 symbols.
  - `--width N` sets the `--fix` line width (default 60).
  - `--max-name-memory BYTES` bounds the duplicate check; past it the report is `incomplete`, never clean.
  - `validate -` reads standard input.
- **Codes.** `fasta.identifier_too_long` for an identifier over 65,535 bytes, which no index can hold; `resource.out_of_memory` names `output_buffer` for the `--fix` writer.

### Changed

- **`validate` (closes [#30](https://github.com/eneskemalergin/z-fasta/issues/30), [#31](https://github.com/eneskemalergin/z-fasta/issues/31)).**
  - **One pass, flat memory.** It reads through a fixed 256 KiB buffer by `index`'s rules: the 3.15 GB human genome takes 0.36 s and 3.6 MiB, about what `index` takes.
  - **One report.** Each finding code is counted exactly in its unit (byte, line, record, or file), with affected records and its first occurrence; nothing is capped. Text prints one line per code; `--json` prints one object with outcome, per-check states, totals, and progress.
  - **Finding codes** replace the old kinds: `fasta.*`, `header.convention_mismatch`, `sequence.invalid_symbol`, and six `format.*` codes.
  - **Rules.** Spaces and tabs in sequence lines are whitespace findings, as `index` and `get` skip them; other control bytes and empty identifiers are errors; `--schema` checks the identifier, not the whole header.
  - **Identifiers in JSON are reversible:** UTF-8 as text, other bytes as base64, with truncation and original length.
  - **`--fix` writes in the same pass,** wrapping at `--width`, and refuses only what the copy cannot keep (no records, content before the first header, control bytes); duplicates and symbols outside the alphabet are kept and reported. The human genome takes about 1.1 s.
- **`.zfi` version 2.**
  - Records take 24 bytes instead of 40 and side-table lines 24 instead of 32: with the name table included, indexes are 7% smaller on the human transcriptome and 18% on the proteome.
  - A name table (5 bytes per record) finds a name's first record directly, so `get` on a `.zfi` reads and checks only the records and side tables its requests use.
- **`index` keeps every record with symbols,** duplicate names included, so `stats` counts them all; `get` and the package resolve a name to its first record, and `validate` reports duplicates.
- **Faster, with identical output** (fixes [#34](https://github.com/eneskemalergin/z-fasta/issues/34)). Numbers are warm-cache means from the 0.3.5 and 0.4.0 reports in `bench/`.
  - `index` is faster than 0.3.4 and 0.3.5 on every real input, in one batch of all three (medians of 10 runs): the human genome `.fai` in 327 ms (0.3.5: 357 ms, 0.3.4: 353 ms), the transcriptome in 123 ms (157 ms, 143 ms). A million short records take 0.25 s and 3.6 MiB instead of 0.45 s and 19 MiB.
  - `get` on the transcriptome: one 1 kbp region in 2.2 ms and 3.8 MiB through `.zfi` instead of 8.2 ms and 22.5 MiB, 11.1 ms instead of 28.3 ms through `.fai`; 1,000 regions in 11.9 ms instead of 38.8 ms.
  - `stats`: the human genome in 0.41 s instead of 2.84 s; the transcriptome in 89 ms and 3.6 MiB instead of 396 ms and 12.5 MiB.
  - Every command starts faster: release builds no longer clear an unused 256 KiB signal stack.
- **Memory.** Every command and `IndexedReader.open` run within 64 KiB of stack, so the package works on small thread stacks such as musl's 128 KiB; `get --names` with a `.fai` peaks 66 MiB lower on a million short records.
- **A reader that closes stdout early** (`z-fasta get genome.fa chr1 | head`) ends the run quietly with exit status 141, as `SIGPIPE` would; other stdout write failures stay `io.write_failed` with status 1.
- **Binary size (answers [#37](https://github.com/eneskemalergin/z-fasta/issues/37)).** The stripped Linux x86_64 binary is 924,808 bytes, 12.7% over 0.3.5 built the same way: the validation report (+31 KB), the streamed stats scan (+27 KB), on-demand `.zfi` access (+21 KB), and the one-pass validator (+12 KB), less 14 KB of sorting code.

### Removed

- **Options:** `validate --summary` (`--json` always prints one object), `validate --fix-format-only`, and `index --dedup` and `--no-dedup`.
- **Report fields:** `schema_version` (`catalog_revision` and `producer.version` identify a report), and the 10,000-event list with its exit status.
- **Codes and fields.**
  - `index.no_indexable_records` has no fields and means that every record is empty.
  - `index.name_not_embedded` and the fields of `index.name_footer_missing`: every version 2 `.zfi` embeds its names.
  - `io.seek_failed` and the `seek` stage: no operation can fail to seek.
  - `bound_source`, which was always `actual`, and 26 enumerated values no command produced, among them the `win32` and `ntstatus` cause domains.

### Fixed

- **`.fai` name resolution** is the same for regions, names files, and BED files: a `.fai` row over 64 KiB failed only for command-line regions, and for `stats` on an index listed out of file order.
- **Sidecar paths that are not files.** A directory fails with `io.map_failed` in every command, empty or not; a FIFO fails at once as an empty index instead of waiting for a writer.
- **Temporary files** that `index` writes are readable only by their owner.
- **Text diagnostics** show up to 48 bytes of a path instead of 24, so most file names are no longer cut.
- **`--help`** lists `get --summary` and the `-h` and `-V` short forms.

## [0.3.5] - 2026-10-10

The `.zfi` file format and valid `.fai` rows are unchanged. **Re-index FASTA files that have a space or tab inside or at the end of a sequence line after a record's first line.** Version 0.3.4 indexed those records as fixed-width, so their `.zfi` and `.fai` sidecars report wrong lengths and GET returns the whitespace bytes; the stale-index check does not detect this. Other indexes remain valid. Existing successful FASTA, FAI, statistics and validator JSON v1 output keeps its format.

### Added

- Stable symbolic error codes and typed observed facts for CLI usage, input/output, index loading, indexing, GET/BED, statistics and validation operations. Reusable command functions return finite errors with caller-owned diagnostic storage instead of printing or terminating the caller.
- `--error-format=text` and `--error-format=json`, before the command or among its arguments. Machine failures use one newline-terminated v2 JSON stderr object with catalog revision `0.3.5-1`, primary and bounded secondary failures, source roles, original locations, native causes and separate output states.
- Reversible UTF-8/base64 encoding for operational diagnostic byte previews, explicit truncation and decimal-string wide integers. Requested GET machine summaries use the same envelope; validation findings retain JSON v1.
- Error-diagnostics documentation and separate native-caller, machine-consumer and delivery-failure checks.

### Changed

- Default stderr errors use coded text with escaped, bounded paths/identifiers and hints. Required success notices, help/version writes, final flushes, publication and observable cleanup affect the final status when they fail.
- Loader and request failures retain their original input positions and specific observed reasons across full and matched loading, streamed batches and deferred indexing work. Primary failures survive later cleanup or reporting failures.
- Validator text escapes opaque names and describes the 10000-example retention cap without claiming scanning stopped. Machine error mode omits the prose cap notice; existing v1 counts, truncation and warning/strict/cap statuses remain unchanged.

### Fixed

- Indexing no longer treats a record as fixed-width when a sequence line after the first contains a space or tab. Such records get correct lengths and non-uniform `.zfi` geometry, and `--emit-fai` rejects them.
- Legacy `.zfi` files without a source-identity block load correctly when a sequence name contains `ZFID`; the name is no longer mistaken for identity metadata.
- FAI parsing rejects a missing required column instead of shifting later fields into it, including long rows. Valid leading-zero decimals and ignored trailing columns remain accepted.
- Repair refuses non-null content before the first header instead of silently dropping it. Required unresolved output identity and observed source size/mtime changes prevent publication, preserving an existing destination. Separate hard-link destinations remain safe to replace; input aliases remain refused.
- Failed required stdout or stderr delivery returns failure, including help/version and post-work notices. Broken report sinks receive no recursive report attempt.

## [0.3.4] - 2026-10-07

The `.zfi` file format, `.fai` rows, and first-occurrence duplicate policy are unchanged. **Re-index not required.**

### Changed

- **Index memory (fixes [#13](https://github.com/eneskemalergin/z-fasta/issues/13)).** Indexing uses a 256 KiB read buffer and portable Zig vectors for identifier and sequence scanning. Large inputs use compact exact-name references, stream `.zfi` records, and spill name and side-table staging to temporary files. Small inputs retain their in-memory catalogs.
- **GET lookup memory (fixes [#14](https://github.com/eneskemalergin/z-fasta/issues/14)).** Seekable BED and names files retain only requested index records, names, and required non-uniform side tables while validating the complete `.zfi` or `.fai` sidecar. Stdin and named FIFOs keep full index loading. Request order, repeated output, first-duplicate selection, and diagnostic order stay the same.
- Build and contributor documentation now requires stable Zig 0.16.0 from `PATH`; obsolete repository wrapper references have been removed from current guidance, benchmark runners, and diagnostics.
- Index, GET, and stats reports, figures, README tables, Wiki tables, and six summary SVGs use the sequential 2026-10-07 benchmark runs. The GET report records historical timing increases and a same-host comparison with `main`; RSS labels use MiB in individual reports and decimal MB in summaries.
- README, Wiki, and benchmark documentation describes the current four-platform release matrix, automatic Wiki publication, and the installed stripped benchmark bundle. Installation examples use 0.3.4 archive names and version output.

### Fixed

- Indexing rejects more than 4294967295 retained records before emitting the excess record or overflowing the sequence count.
- Benchmark scripts disable peer core dumps, and GET checks build fresh private sidecars instead of trusting tracked index mtimes.
- CI checks the current package version's changelog section and rejects a mismatched CLI version instead of checking the 0.3.1 section.

## [0.3.3] - 2026-08-18

Benchmark toolchain and report refresh. Peer tools now build and resolve from `tools/`, and GET parity accounts for samtools 1.24 output wrapping. No `.zfi` format change. **Re-index not required.**

### Added

- `tools/install.sh` builds and publishes the local peers under `tools/bin/`, with source and build state kept under `tools/src/`, `tools/build/`, and `tools/venv/`. `tools/versions.sh` is the shared version source for the installer, verifier, benchmark runners, and reports.
- Noodles 0.66.0 and rust-bio 4.0.1 wrappers expose `index`, `get`, and `stats` CLI lanes. The rust-bio wrapper keeps its custom strict FAI indexer; both wrappers include the benchmark stats output through `tools/stats_peer.rs`.
- `tools/README.md` and `bench/README.md` document the local build, peer versions, wrapper scope, and current executable sizes.

### Changed

- Benchmark scripts resolve peers from `tools/` by default, while `bench/shared/install_tools.sh` only verifies the local bundle and pins. Report helpers use `tools/venv`.
- GET FASTA comparisons now ignore line-wrapping differences from samtools 1.24 while still checking headers, sequence content, order, exits, errors, indexes, and non-FASTA output through their existing checks.
- GET report pins come from `tools/versions.sh`; the z-fasta size comparison uses `./zig build -Doptimize=ReleaseFast -Dstrip=true`.

### Fixed

- False GET parity failures caused by samtools 1.24's fixed output wrapping.
- Stale `.peer-tools`, `.venv`, wrapper-target, and duplicate-peer path assumptions.
- Binary-size documentation that confused the `faidx` symlink or Rust wrappers with the underlying installed programs or crates.

## [0.3.2] - 2026-08-08

This release moves detailed documentation into a tracked GitHub Wiki and consolidates single-path performance and memory improvements across `index`, `get`, and `stats`, with CLI and validation hardening. Obsolete modes and unsupported native Windows release lanes are removed. No `.zfi` format change. **Re-index not required.**

### Added

- A tracked project Wiki now owns installation, workflows, behavior, limits, recipes, troubleshooting, and contributor guidance. Wiki changes are validated and synchronized automatically.

### Changed

- **Index**
  - Default `.zfi` and compatible `.fai` output now share one buffered scanner with no FASTA mapping or second parser.
  - Sequence payload memory stays fixed while record, name, deduplication, and side-table state grows only when the index requires it.
  - `.fai` output uses temporary disk storage proportional to the emitted FAI before writing to stdout, preserving all-or-nothing output without a second memory mode.

- **Get**
  - Names and BED requests use reusable active storage instead of retaining complete inputs or command-lifetime BED names.
  - FASTA extraction reads requested spans through one portable path across positional, names, BED, strand, and orientation work, without a mapped fallback or retained complete output.
  - Positional `.fai` loading retains only requested records; `.zfi` remains authoritative when present. Both formats resolve duplicate names to the first exact match.
  - Each invocation accepts one request source. Summary timing includes index loading and streamed request acquisition, and annotations describe the final composed orientation.

- **Stats**
  - Output now uses stable `File`, `Lengths`, `Nx`, and `Composition` sections with exact file and index details.
  - Length output adds quartiles, range, N50/L50, N90/L90, `auN`, and the shortest and longest record names.
  - Nucleotide output covers T, U, mixed T/U, IUPAC ambiguity, invalid symbols, GC, GC skew, and lowercase content. Protein output covers the complete residue alphabet, stop and invalid symbols, and lowercase content.
  - Composition uses bounded indexed reads instead of mapping the complete FASTA. `.fai` loading retains only the two names required by the report.
  - Statistics describe the records retained by the selected index. `validate` remains responsible for duplicate-name reporting.

- **Benchmarks**
  - The index report now compares the four product configurations directly: `.zfi` or `.fai`, each with deduplication on or off.
  - Real-data and scaling results cover the single production index path and retain the existing peer comparisons.
  - GET correctness passes 418 checks. Performance compares `.zfi` and `.fai` across positional, multi-region, BED, and reverse-complement work without obsolete chunk-mode lanes.
  - Stats correctness passes 57 permanent checks across `.zfi`, `.fai`, noodles, rust-bio, SeqKit, and Seqtk. Performance compares the complete `.zfi` and `.fai` report with complete Rust peers; SeqKit and Seqtk remain explicitly labeled partial references.

- **Project maintenance**
  - The README is now a concise project and performance overview; detailed usage lives in the Wiki.
  - Test suites share deterministic fixture helpers, isolate mutable sidecars, and cover expanded parser, index, GET, stats, and validate edge cases.
  - Routine CI and tagged releases target Linux and macOS on x86_64 and arm64.

### Removed

- `index --low-mem`. Bare `index` now provides the same bounded sequence-memory behavior.
- `get --chunk-size`, including its all-memory `-1` mode. BED input now has one streaming path.
- `stats --index-only`. It produced a partial report that was not comparable with normal stats work; `stats` now has one complete mode, and the old flag follows the normal unknown-option error path.
- The Stats `Duplicates` section and source-header duplicate count. `validate` owns duplicate-name reporting, while `stats` reports the population retained by the selected index.
- Native Windows release archives. Windows users can run the Linux release through WSL.

### Fixed

- **CLI and Get**
  - `index` and `stats` reject extra FASTA paths. `validate` rejects `-o` and `--fix-format-only` unless `--fix` is present.
  - BED coordinates require unsigned decimal fields, and large grouped GET requests fall back to bounded per-region reads when they exceed the shared buffer.

- **Index**
  - Indexing rejects a detected source size or modification-time change before publishing `.zfi` or replaying `.fai` output.
  - Sequence lines above the index geometry limit fail cleanly, `.zfi` publication uses independent atomic files, and loaders reject overlapping non-uniform side-table spans.
  - `.fai` stdout write and flush failures return an error, and temporary output is cleaned after handled success or failure.

- **Stats**
  - `auN`, percentages, and GC skew use overflow-safe integer arithmetic and exact rounding.
  - Invalid index geometry, mismatched sequence totals, read failures, and write failures now stop cleanly.

- **Validate**
  - `--fix` writes atomically and refuses output paths that resolve to the input file.
  - Counts, remaining warnings, and fix blockers stay complete after the 10000-event report cap.
  - Final sequence lines wider than the established width are reported, and B, Z, and J are accepted protein ambiguity codes.

## [0.3.1] - 2026-08-02

Release hardening and benchmark consolidation. No new commands or `.zfi` format changes. **Re-index not required.**

### Changed

- **Release builds and CI**
  - ReleaseFast artifacts strip debug information by default; Debug builds remain unchanged.
  - All six Linux, macOS, and Windows lanes test and smoke the ship-mode binary. Linux x86_64 also keeps Debug safety-check coverage.
  - Release publication rejects version mismatches, unexpectedly large or unstripped binaries, and incomplete platform archives.

- **Benchmarks**
  - Index, get, and stats now use consistent correctness and performance gates and refuse incomplete results for published reports.
  - Reports separate the default `.zfi` path from `.fai` compatibility and expand peer and mode comparisons.
  - GET passes 409 correctness checks and stats passes 95. Index now reports 24 matching cases plus one binary-input policy review instead of claiming 25/25.

### Fixed

- **Index**
  - `index --low-mem` uses less memory on large record catalogs while producing the same index output.
  - Empty FASTA names load and resolve correctly through `.zfi` and `.fai`.
  - Default and low-memory indexing now agree on trailing whitespace and mixed LF/CRLF layouts; `--emit-fai` rejects layouts that FAI cannot represent.

- **Validate**
  - `validate --fix` completes the rewrite when the retained event list reaches 10000 entries, prints a truncation warning, and returns success when the repaired output is clean. Validation without `--fix` still fails when the report is incomplete.

## [0.3.0] - 2026-07-28

Hardening and feature-parity release. Adds `validate`, correct `get` on messy FASTA via `.zfi` side tables, streaming `index --low-mem`, portable Linux/macOS/Windows builds, safer indexes and CLI errors, and rebuilt index/get/stats verification. Version is `0.3.0`. **Re-index required** for existing `.zfi` files (embedded names and stronger source identity).

### Added

- **`validate` command**
  - Checks structure, alphabets, and headers (duplicate names, invalid characters, null bytes, UTF-8 BOM, inconsistent line widths, trailing whitespace, empty sequences, missing terminal newlines, mixed line endings, long headers, optional UniProt/RefSeq schemas).
  - Human text output; `--json` / `--json --summary`; `--strict`; `--fix -o <file>` (streamed rewrite); `--fix-format-only`; `--custom-alphabet`; `--max-header-len N` (default 1024).
  - Stops after 10000 reported issues with a deterministic error.

- **Index and `.zfi`**
  - Default indexes embed sequence names for fast lookup without rescanning FASTA headers.
  - Stronger source identity on new indexes (FASTA size and mtime); stale or mismatched indexes fail cleanly. Older indexes without the new identity keep the previous weaker check. `.fai` remains mtime-only.
  - `index --low-mem`: bounded-RAM build with the same `.zfi` output as the default path on supported inputs (including messy FASTA).
  - Duplicate-name identity uses the real name string on both index paths (not hash-only).

- **Messy FASTA `get`**
  - Non-uniform records (variable widths, trailing whitespace, blank lines, mixed line endings) extract correctly through `.zfi` side tables.
  - Uniform records keep O(1) byte-offset extraction.

- **Portability**
  - Linux, macOS, and Windows share the same command behavior through a portable file-mapping and argument layer (POSIX memory advice is optional and unused on Windows).

### Changed

- **Version and docs**
  - Package, CLI (`--version` / `-V`), and README current-release banner are `0.3.0`.
  - README covers all four commands, index format rules, messy FASTA, duplicates, platform support, a support/limits matrix, and verify entry points.

- **Index**
  - Default and `--low-mem` both write `{file}.zfi` (streaming path is no longer FAI-oriented by default).
  - `--emit-fai` still writes samtools-compatible `.fai` to stdout only when every record has fixed line geometry; otherwise it fails and points you at `.zfi`.
  - `.fai` loads follow the same lookup modes as `.zfi` (full name map only when needed).

- **Get**
  - Multi-region, BED, and names loads use a full name map when more than one region is requested.
  - `--names` reads the whole file up to 512 MiB; BED stays chunked by default (`--chunk-size -1` keeps the 512 MiB cap).
  - Lower RSS on dense and sparse BED workloads; protein detection for `--rc` / `--complement-only` samples at most 256 bases per record.

- **Stats**
  - `Duplicates` reports source-level extras (`k-1` per repeated name) on a full scan.
  - `--index-only` prints `n/a (run without --index-only)` on a deduplicated index (never a fabricated `0`); with an `--no-dedup` index, reports repeats kept in the index.
  - Shared sequence-type detection with get and validate; full-scan composition uses less peak RSS on large files.
  - On-disk file size prints in human-readable units.

- **CLI**
  - Unknown options are rejected in every command instead of being treated as a FASTA path or region.

- **Benchmarks and datasets**
  - Index, get, and stats suites use zebrac runners (`bench/*/run.sh`, `bench/*/verify.sh`).
  - Get verify: 409 checks. Stats verify: 92 checks. Index edge cases: 25/25.
  - Shared download manifest with size/hash checks (`bench/shared/datasets.manifest`).
  - Messy correctness fixtures: `bench/index/messy_fixtures/`. Messy perf fixtures: `bench/shared/messy_perf/`.

### Fixed

- `--emit-fai` no longer writes a misleading `.fai` for non-uniform FASTA.
- `--low-mem` matches default indexing on trailing blank lines and no longer blows RSS on large uniform genomes.
- `get` on messy FASTA returns the correct sequence (no garbage or silent failure).
- Single-region `.fai` get is much faster on large catalogs (no unnecessary full name map).
- `--rc` / `--complement-only` no longer pay a large per-call protein-guard or complement cost on the hot path.

### Removed

- Old hyperfine-based benchmark runners and wrappers, replaced by the zebrac suites above.
- Obsolete index report figures `scaling_seqs.png` and `speedup.png`.

## [0.2.9] - 2026-06-24

Various memory safety, optimizations and re-building benchmarking framework to work with less dependencies. Also some code cleanup, standardization.

### Changed

- `src/main.zig`: write `.zfi` indexes via a temp file and rename on success
- `src/getter.zig`: cap multi-region sort buffers at 64 MiB per region and 256 MiB total; reject BED inputs over 512 MiB when `--chunk-size -1` (`--names` always uses the same size cap)
- `src/getter.zig`: use `MADV.SEQUENTIAL` on multi-region sort-path reads; keep `MADV.RANDOM` for BED, reverse reads, and batches under 16 regions
- `src/index_format.zig`: reject `.zfi` records whose `seq_offset` is past EOF
- `src/indexer.zig`: restore fast `seq_len` counting on uniform records while keeping v0.2.8 validation on messy records
- `src/stats.zig`: SIMD `countCompositionSlice` on the fixed-width full-scan path
- `.gitignore`: ignore Python bytecode, caches, and `.venv/`
- `src/main.zig`: route CLI errors through `index_format.printErrorAndExit`; flush stdout before `--emit-fai` error exit; VERSION bumped to 0.2.9; help text for `--low-mem`, `--no-dedup`, region cap, and `--chunk-size 1`
- `build.zig.zon`: package version bumped to 0.2.9
- `src/indexer.zig`: flush stdout before `--low-mem` error exit
- `src/getter.zig`: clearer BED `StreamTooLong` error (line number and 4096-byte buffer limit); `detectRecordType` documents base-not-byte sampling
- `src/stats.zig`: reuse one 64-byte `formatComma` buffer (byte-identical output)
- `README.md`: index/get flag docs aligned with CLI help

### Added

- `bench/save_baseline.py`, `bench/compare_baseline.py`, `bench/run_all_and_baseline.sh`: local baseline snapshots under `bench/baselines/` for regression diffing
- `src/getter.zig`: unit tests for sort-buffer caps and sequential `madvise` gating
- `src/stats.zig`: unit test for `countCompositionSlice`
- `tests/test_index.zig`: `seq_len` edge-case tests and `seq_offset` EOF rejection test

### Removed

- Tracked `__pycache__/*.pyc` files
- `src/getter.zig`: dead `resolveRegionsByRecordScan`

### Validation

- `./zig build test --summary all` (108/108 tests passed)
- `./zig build -Doptimize=ReleaseFast`
- `bash bench/index/run_tests.sh` (20/20 passed)
- `bash bench/get/verify_get.sh` (90/90 passed)
- `bash bench/get/verify_multi_get.sh` (22/22 passed)
- `bash bench/get/verify_bed.sh` (16/16 passed)
- `bash bench/get/verify_rc.sh` (19/19 passed)
- `.venv/bin/python bench/stats/verify_stats.py` (107/107 passed)

## [0.2.8] - 2026-05-15

### Added

- `z-fasta get --rc`: reverse-complement extraction for positional regions, names-file batches, and BED-driven extraction
- `z-fasta get --complement-only`: complement extraction without reversing
- `z-fasta get --reverse-only`: reverse extraction without complementing
- `z-fasta get --annotate-rc`: optional transform annotation for FASTA headers
- `bench/get/verify_rc.sh`: RC / reverse / complement verification against `samtools`, `bedtools`, and `seqtk`
- `bench/get/RC_STRATEGY.md`: checked-in note for the shipped reverse strategy and the current measurement slice

### Changed

- `src/getter.zig`: extraction now carries a composable orientation model through positional, names-file, and BED request resolution
- `src/getter.zig`: complement-based transforms now reject protein sequences with a clear error instead of emitting biologically invalid output
- `src/getter.zig`: complement validation now caches the last detected record type so BED / batch complement paths do not rescan the same record sample repeatedly
- `src/stats.zig`: nucleotide/protein detection now treats the full IUPAC nucleotide alphabet, including lowercase ambiguity codes and `U/u`, as nucleotide-like
- `src/indexer.zig`: fixed wrapped short-tail sequence length accounting so whole-sequence reverse extraction does not start from a trailing newline
- `bench/get/run_benchmarks.sh` and `bench/get/generate_report.py`: the main GET benchmark/report flow now includes the RC review slice by default, including RC timing and RSS comparisons against `samtools faidx -i` and `bedtools + seqtk` where applicable
- `README.md` and `bench/get/README.md`: release-surface docs updated for `--rc`, `--reverse-only`, `--complement-only`, `--annotate-rc`, and the checked-in reverse-strategy note

### Validation

- `./zig build test --summary all` (102/102 tests passed)
- `./zig build -Doptimize=ReleaseFast`
- `bash bench/get/verify_get.sh` (90/90 passed)
- `bash bench/get/verify_multi_get.sh` (22/22 passed)
- `bash bench/get/verify_bed.sh` (16/16 passed)
- `bash bench/get/verify_rc.sh` (19/19 passed)

## [0.2.7] - 2026-05-13

### Added

- `src/complement.zig`: shared IUPAC complement and reverse-complement helpers for strand-aware extraction work
- `src/bed_parser.zig`: BED line parser with 0-based half-open to 1-based inclusive conversion, comment skipping, and optional strand capture
- `z-fasta get --bed <path|->`: BED-driven extraction from files or stdin
- `z-fasta get --names <path>`: batch whole-sequence extraction from a plain text names file
- `z-fasta get --strand-aware`: strand-aware BED extraction with reverse-complement output for `-` strand rows
- `z-fasta get --honor-strand`: compatibility alias for `--strand-aware`
- `z-fasta get --summary`: stderr-only extraction summary with region count, total bases, elapsed time, and regions/sec

### Changed

- `src/getter.zig`: unified positional-region, BED, names-file, stdin, and strand-aware extraction through the same resolved-region path
- `src/main.zig`: `get` help text and CLI parsing updated for BED, names, strand, and summary flags
- `src/main.zig` and `src/getter.zig`: default BED `--chunk-size` lowered to `4096` after benchmark validation showed the 4K batch size matched or beat larger batches while using materially less memory
- `src/main.zig`: VERSION bumped to 0.2.7
- `build.zig.zon`: package version bumped to 0.2.7
- `build.zig`: standalone module tests for `src/complement.zig` and `src/bed_parser.zig` now run as part of `zig build test`
- `zig`: repo-local wrapper now points at the vendored Zig 0.16.0 toolchain instead of stale 0.15/0.14 paths

### Validation

- `zig build test --summary all` (99/99 tests passed)
- `zig build -Doptimize=ReleaseFast`
- `bench/get/verify_bed.sh` (16/16 passed)
- direct release-binary checks for `--bed`, `--bed -`, `--names`, `--strand-aware`, `--honor-strand`, and `--summary`

## [0.2.6] - 2026-04-27

### Added

- `bench/perf-recovery/run_startup.sh`: startup-floor benchmark harness for Zig 0.16 CLI entry-point overhead
- `bench/perf-recovery/README.md`: notes for the performance recovery harness

### Changed

- `src/main.zig`: VERSION bumped to 0.2.6 and CLI startup moved to `std.process.Init.Minimal`, with direct Linux stdout writes for top-level `--help` and `--version`
- `src/index_format.zig`: split index loading by use case so stats and small lookups can avoid rebuilding the full name map
- `src/getter.zig`: small multi-region batches resolve in one record scan; sequence emission now uses buffered chunk writes
- `src/stats.zig`: stats uses records-only loading and a fixed-width composition fast path for regular FASTA layouts
- `src/indexer.zig`: fixed-width records avoid recounting sequence bytes during indexing when line metrics are regular
- `README.md` and benchmark reports refreshed with v0.2.6 performance data
- `build.zig.zon`: package version bumped to 0.2.6

### Validation

- `zig build -Doptimize=ReleaseFast`
- `zig build test --summary all` (86/86 tests passed)
- `bench/index/run_tests.sh` (20/20 edge cases match samtools)
- `bench/get/verify_get.sh` (90/90 passed)
- `bench/get/verify_multi_get.sh` (22/22 passed)
- `bench/stats/verify_stats.py` (107/107 passed)

## [0.2.5] - 2026-04-27

### Changed

- Migrated the toolchain from Zig 0.14.0 to Zig 0.16.0
- `build.zig`: updated to the Zig 0.16 module-based build API for executable and test targets
- `src/main.zig`: migrated CLI entry to `std.process.Init` and `std.process.Args.Iterator`
- `src/index_format.zig`, `src/indexer.zig`, `src/getter.zig`, `src/stats.zig`: migrated file and stream handling from `std.io`/`std.fs` call sites to `std.Io`
- Collections updated for Zig 0.16 unmanaged APIs (`ArrayList`, related allocator-explicit append/deinit patterns)
- Tests updated for Zig 0.16 I/O, allocator, process spawning, and timestamp APIs
- `.github/workflows/ci.yml`: Zig CI pin updated to 0.16.0
- `README.md`: version and Zig installation/docs references updated to 0.16.0 / v0.2.5
- `build.zig.zon`: package version bumped to 0.2.5 and minimum Zig version kept at 0.16.0

### Validation

- `zig build`
- `zig build test`
- `zig build -Doptimize=ReleaseFast`

## [0.2.4] - 2026-04-02

### Added

- **Multi-region `get`**: `z-fasta get <file.fasta> <region> [region ...]` now accepts multiple regions in a single invocation, loads the index once, and streams results in CLI order
- `bench/get/verify_multi_get.sh`: byte-identical multi-region verification against `samtools faidx`, covering duplicate regions, reversed CLI order, and the sort-path used for larger region lists
- `bench/get/run_benchmarks.sh`: multi-region extraction benchmark module for 1, 10, 50, and 100 regions in a single CLI call
- `bench/get/generate_report.py`: multi-region benchmark loader and report section generation

### Changed

- `src/getter.zig` and `src/main.zig`: CLI and extraction flow updated to resolve and emit multiple requested regions per invocation without re-loading the index
- `tests/test_get.zig`: expanded coverage for multi-region parsing, ordering, duplicate requests, and output behavior
- `README.md`: `get` command usage updated to document multi-region extraction, correctness counts updated, and a v0.2.4 performance table added
- `bench/get/REPORT.md`: added the Multi-Region Extraction section and updated figures
- `src/main.zig`: VERSION bumped to 0.2.4
- `build.zig.zon`: version bumped to 0.2.4

## [0.2.3] - 2026-03-30

### Added

- **pyfaidx** added to index and get benchmark suites (`faidx --no-output` for indexing, `faidx file region` for extraction)
- **seqtk** added to get and stats benchmark suites (`seqtk subseq` via BED file for extraction, `seqtk comp` for per-sequence composition)
- **seqkit stats -a** replaces `seqkit stats` in stats benchmarks (adds N50, GC% to comparison)
- `bench/shared/install_tools.sh`: verification helper for all pinned tool versions; installs pyfaidx into `.venv` automatically
- **Messy FASTA benchmark** (`bench/shared/messy_perf/`): four derived FASTA variants (mixed_widths, crlf_endings, trailing_whitespace, all_messy) benchmarked against all indexing tools; `compatibility.csv` with per-tool exit-code results
- Messy FASTA compatibility section added to `bench/index/REPORT.md` (auto-generated from `generate_report.py`)

### Changed

- `bench/index/generate_report.py`: pyfaidx added to COLORS/TOOL_ORDER; figure paths corrected to `results/figures/`; messy compatibility section added; em-dashes removed from all generated prose
- `bench/get/generate_report.py`: seqtk and pyfaidx added; figure paths corrected; em-dashes removed
- `bench/stats/generate_report.py`: seqtk-comp added; seqkit-stats renamed to seqkit-stats-a throughout; figure paths corrected; em-dashes removed
- `README.md`: version bumped to v0.2.3; performance tables updated with pyfaidx and seqtk columns; messy FASTA correctness bullet added; roadmap updated
- `src/main.zig`: VERSION bumped to 0.2.3
- `build.zig.zon`: version bumped to 0.2.3

## [0.2.2] - 2026-03-08

### Added

- **GET benchmark suite** (`bench/get/`): hyperfine timing, RSS memory, region-size scaling, real dataset benchmarks; `--skip-real` flag; `verify_get.sh` (90 diff tests); rewritten `generate_report.py` with human-readable names, per-module figures, and auto-generated `REPORT.md`
- **STATS benchmark suite** (`bench/stats/`): index-only vs. full-scan, file-size scaling (1 MB - 1 GB), throughput CSV; `--skip-real` flag; `verify_stats.py` (107 BioPython tests); rewritten `generate_report.py` with μs index-only speedup table, seqkit in all comparisons, and auto-generated `REPORT.md`
- `bench/README.md`: GET and STATS added to Quick Start; `--skip-real` documented

### Fixed

- Memory CSV column order mismatch in `bench/stats/run_benchmarks.sh`
- Seqkit throughput not written to CSV due to incorrect `2>&1` redirect in time group
- figure folder exceptions in .gitignore to render report images in markdowns in GitHub UI

### Changed

- `README.md`: test count corrected (63/63); `--index-only` timing corrected to `< 1 ms`; performance section split into Index / Get / Stats with per-module tables and report links; tagline and description clarified (SIMD scoped to indexer, arena-allocated); roadmap reorganized

## [0.2.1] - 2026-03-07

### Changed

- Removed samtools dependency from unit tests (`test_get.zig`)
    - 17 samtools comparison integration tests removed (coverage moved to `bench/verify_get.sh`)
    - `test_get.zig` now contains only self-contained `parseRegion` unit tests and `loadIndex` tests (12 tests)
    - Total test count: 63 (19 index + 12 get + 32 stats)
- CI no longer installs samtools; `Generate test indexes` step uses only `z-fasta index`
    - Eliminated the `samtools faidx` call from the CI index generation loop

### Fixed

- CI fresh-checkout failures caused by missing `.zfi`/`.fai` index files (gitignored)
    - Added `Generate test indexes` step to CI that runs `z-fasta index` on all test FASTA files before `zig build test`

## [0.2.0] - 2026-03-06

### Added

- **`z-fasta get <file.fasta> <region>`**: O(1) byte-offset sequence extraction
    - Output byte-identical to `samtools faidx` (verified via `diff` on 90 test cases)
    - Region formats: `NAME`, `NAME:START-END`, `NAME:START-`
    - Handles Ensembl-style names with embedded colons (right-to-left parsing)
    - mmap + MADV_RANDOM for point-access extraction
    - Coordinate clamping matches samtools behavior (END > seq_len silently clamped)
- **`z-fasta stats <file.fasta>`**: assembly/proteome statistics
    - Tier 1 (index-only, `--index-only`): sequence count, total bases, min/max/mean/median, N50, L50, N90, L90, AU, duplicates -- completes in <500 μs
    - Tier 2 (full scan): branchless composition counting, nucleotide vs protein auto-detection
    - Nucleotide: A/C/G/T/N frequencies, GC content (N excluded), GC skew, soft-masked fraction
    - Protein: top 3 amino acids with full names, lowercase fraction
- **Shared index loading** (`index_format.zig`): .zfi preferred, .fai fallback with mtime/size staleness checks
- **Test suites:** 80 unit tests (19 index + 29 get + 32 stats), 90 samtools-diff tests, 107 BioPython verification tests
- `bench/verify_get.sh` -- automated byte-identical comparison against samtools
- `bench/verify_stats.py` -- automated stats verification against BioPython

### Changed

- Source split into 5 modules: `main.zig`, `indexer.zig`, `getter.zig`, `stats.zig`, `index_format.zig`
- `build.zig` updated with 3 test targets sharing a single main module
- `main.zig` is now a slim CLI dispatcher (~280 lines)

### Technical

- Zig 0.14.0
- .fai parsing: `ArenaAllocator`-owned name strings fed into `StringHashMap`
- Extraction: O(1) byte-offset formula + newline-skipping loop, wraps at 60 chars/line
- Composition: single-pass 256-element `u64` array indexed by byte value, branchless
- N50/L50/N90/L90/AU computed in one sort + one pass

## [0.1.0] - 2026-02-28

### Added

- Initial release of z-fasta FASTA indexer
- SIMD-accelerated header scanning (32-byte vector chunks)
- Memory-mapped I/O with sequential read optimization
- Output byte-identical to `samtools faidx`
- Buffered stdout for efficient multi-sequence output
- Low-memory chunked mode (`--low-mem`) for constant 4 MB usage
- Duplicate name filtering on by default (`--no-dedup` to disable)
- `--help` and `--version` flags
- ZFI binary index format alongside FAI text output
- Comprehensive benchmark suite (`bench/`)
- Edge case test generator and correctness tests

### Performance

- 6-16x faster than samtools on real datasets:
    - Human Genome (3.0 GB): 0.57s vs 9.15s (16.1x)
    - Transcriptome (972 MB): 0.20s vs 1.80s (9.0x)
    - Proteome (66 MB): 0.008s vs 0.054s (6.8x)
- Single-threaded, allocation-free scanning

### Technical

- Zig 0.14.0
- mmap + madvise(SEQUENTIAL)
- ArenaAllocator for leak-safe memory
- ~670 lines of code
