# Command Cheat Sheet

Every command, option, and exit status on one page. The command pages explain them.

```text
z-fasta index    [--emit-fai] FASTA
z-fasta get      FASTA [options] REGION...  |  --names FILE  |  --bed FILE
z-fasta stats    [options] FASTA...
z-fasta validate [options] FASTA
```

Options may come before or after the FASTA. `-` reads standard input as the FASTA of `validate` and `stats`, and as the file of `--names` and `--bed`.

## index

[Indexing](Indexing) | [Index formats](Index-Formats)

- `z-fasta index genome.fa` writes `genome.fa.zfi`.
- `--emit-fai` prints a `.fai` to standard output instead: `z-fasta index --emit-fai genome.fa > genome.fa.fai`.

## get

[Extracting sequences](Extracting-Sequences) | [BED and strand workflows](BED-and-Strand-Workflows)

| Request              | Means                                          |
| -------------------- | ---------------------------------------------- |
| `chr1`               | the whole record                               |
| `chr1:1000-2000`     | bases 1000 to 2000, both included              |
| `chr1:1000-`         | base 1000 to the end; `chr1:1000` is the same  |
| `chr1:-2000`         | the first 2000 bases                           |
| `--names FILE`       | one whole record per line of FILE              |
| `--bed FILE`         | one interval per BED row, counted from 0       |

| Option              | Effect                                          |
| ------------------- | ----------------------------------------------- |
| `--rc`              | reverse complement                              |
| `--reverse-only`    | reverse the order                               |
| `--complement-only` | complement each base                            |
| `--annotate-rc`     | name the change in the header                   |
| `--strand-aware`    | with `--bed`, turn `-` rows to their own strand |
| `--honor-strand`    | the same as `--strand-aware`                    |
| `--summary`         | counts and time on standard error               |

## validate

[Validation and repair](Validation-and-Repair)

| Option                     | Effect                                             |
| -------------------------- | -------------------------------------------------- |
| `--strict`                 | warnings exit 1 instead of 2                       |
| `--json`                   | one JSON object instead of text                    |
| `--type TYPE`              | `auto` (default), `dna`, `rna`, `protein`, `any`   |
| `--custom-alphabet CHARS`  | accept exactly these bytes, case included          |
| `--schema NAME`            | `none` (default), `uniprot`, `refseq`              |
| `--max-header-len N`       | warn above N bytes (default 1024)                  |
| `--max-name-memory BYTES`  | cap the memory of the repeated-name check          |
| `--index`, `--index=PATH`  | compare the file with its index                    |
| `--fix -o FILE`            | write a repaired copy                              |
| `--width N`                | with `--fix`, symbols per line (default 60)        |

## stats

[Statistics](Statistics)

`z-fasta stats genome.fa` prints one report, from the index beside the file or from the file itself. Several files give several reports.

| Option            | Effect                                         |
| ----------------- | ---------------------------------------------- |
| `--table`         | one tab-separated row for each file            |
| `--json`          | one JSON object for each file, on one line     |
| `--genome-size N` | add NG50, NG90, and auNG for a genome of N     |
| `--assembly`      | add gaps and contigs; 10 or more N are a gap   |

## Every command

- `--error-format=text` (default) or `--error-format=json` sets how a failure is written to standard error. The `=` is required. [Error diagnostics](Error-Diagnostics) describes both.
- `-h`, `--help` prints the built-in help, and after a command, as in `z-fasta get --help`, the help of that command.
- `-V`, `--version` prints the version, and works only without a command or after `index`.

## Exit status

- **0**: done, and for `validate`, nothing found.
- **1**: failed, or for `validate`, errors were found. `--strict` adds warnings.
- **2**: `validate` found only warnings.
- **141**: the program reading the output stopped early, as `head` does. What it received is correct.
