# For Contributors

I prefer changes that start from something a user can see and then trace inward. The commands share their rules, so a small change to how a header is read can reach all four of them. This page maps the code, its tests, and these pages onto each other, so a change to one can find the others.

## Build and test

Install Zig 0.16.0 exactly, from the [Zig download page](https://ziglang.org/download/) or your version manager.

```bash
zig build test --summary all                              # safety checks on
zig build test -Doptimize=ReleaseFast --summary all       # the mode that ships
zig build -Doptimize=ReleaseFast                          # zig-out/bin/z-fasta
```

A change is finished when both test runs pass. While you work, one suite is quicker, and a filter quicker still:

```bash
zig build test-get
zig build test-validate -Dtest-filter=repair
```

The suites are `test-index`, `test-get`, `test-stats`, `test-validate`, `test-library`, `test-cli`, `test-reporting`, and `test-diagnostics`. Tests use copies of the fixtures inside the build cache, so they leave nothing beside the sources.

The tests do not need samtools. The suites in `bench/` do: they compare every command with other tools on real files, and should pass before a change to that command is done. [`bench/README.md`](https://github.com/eneskemalergin/z-fasta/blob/main/bench/README.md) says what they need.

```bash
bench/get/run.sh check          # answers only, no timing; fails when z-fasta is wrong
bench/get/run.sh ab HEAD        # your change against the last commit, on every case
```

## Where things are

| File                   | Owns                                                              | Pages                                          |
| ---------------------- | ----------------------------------------------------------------- | ---------------------------------------------- |
| `src/main.zig`         | command line, help, exit status                                   | [Cheat sheet](Command-Cheat-Sheet)             |
| `src/root.zig`         | the Zig package                                                   | [Zig package](Library)                         |
| `src/fasta.zig`        | bases, identifiers, alphabets, the record scanner and reader      | [FASTA records](FASTA-Records)                 |
| `src/indexer.zig`      | `index`: scanning, writing, replacing                             | [Indexing](Indexing)                           |
| `src/index_format.zig` | both index formats, loading, checking, lookup                     | [Index formats](Index-Formats)                 |
| `src/getter.zig`       | `get`: requests, coordinates, transforms, output                  | [Extracting sequences](Extracting-Sequences)   |
| `src/bed_parser.zig`   | BED rows                                                          | [BED and strand](BED-and-Strand-Workflows)     |
| `src/stats.zig`        | `stats`                                                           | [Statistics](Statistics)                       |
| `src/validator.zig`    | `validate` and `--fix`                                            | [Validation and repair](Validation-and-Repair) |
| `src/diagnostics.zig`  | every code and its facts                                          | [Error diagnostics](Error-Diagnostics)         |
| `src/reporting.zig`    | turning those facts into text and JSON                            | [Error diagnostics](Error-Diagnostics)         |
| `src/platform.zig`     | memory maps and opening files                                     |                                                |

Command modules do not import each other. What two of them need moves down into a format module or a shared one.

## What must stay true

- A `.zfi` that is present is the one used. There is no fallback past a bad one.
- `--emit-fai` refuses a record it cannot describe, and never writes a row that points at the wrong base.
- `get` returns the bases samtools returns, for the same region of the same file.
- A repeated name means its first record.
- A `.zfi` from another version is refused, not reinterpreted. A change to its bytes needs a new version number.
- `--fix` keeps every symbol and the text of every header, and never writes over its input.
- Memory does not grow with the length of an evenly wrapped sequence.

## Failures

A command function takes a `diagnostics.Failure` from its caller, fills it, and returns an error. It does not print and does not exit; `main.zig` does both. Several codes share one Zig error, so tests check the code.

- Reset the `Failure` once, where the operation starts. Helpers add to it.
- The first failure is the primary one. A cleanup that fails afterwards is recorded beside it and does not replace it.
- Release files and memory before returning, so the caller can call again. `tests/consumer_commands.zig` does that with every command.
- Names and paths kept in a `Failure` are borrowed. They must outlive the report.

A new code needs an entry in `src/diagnostics.zig`, a message in `src/reporting.zig`, a test, and a line in [Error diagnostics](Error-Diagnostics#every-code).

## Changing these pages

The pages live in `wiki/` in the repository and are published from `main`, so edit them there and not on GitHub's wiki tab. A fact belongs on one page; the others link to it.

- An example that can run is a `console` block: a `$` before each command and its real output below. A comment `<!-- file: NAME -->` above a block saves it under that name first, so the reader and the check use the same file. Run a changed example and paste what it prints.
- Figures come from `tools/wiki_figures.py`, which draws them from the examples on the pages, light and dark. Change the script, not the PNG.
- `bash .github/scripts/wiki_check.sh` finds broken links and images.

When a command changes, look at its own page, the [cheat sheet](Command-Cheat-Sheet), [Recipes](Recipes), [Troubleshooting](Troubleshooting), [Limits](Limits-and-Supported-Formats), and the help text in `src/main.zig`.
