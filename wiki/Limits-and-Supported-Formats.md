# Limits and Supported Formats

z-fasta has a deliberately narrow input contract. Check this page before you build a pipeline around compressed data, another format, or unusually large requests.

## What it reads and writes

| Supported                                                          | Not supported                                               |
| ------------------------------------------------------------------ | ----------------------------------------------------------- |
| uncompressed FASTA, any line layout                                | gzip and BGZF                                               |
| DNA, RNA, and protein, in either case                              | FASTQ                                                       |
| `.zfi` and `.fai` indexes                                          | `.gzi`, and indexes of compressed files                     |
| BED intervals and strand                                           | GFF, VCF, and the blocks of a BED12 row                     |
| Linux and macOS, x86-64 and arm64                                  | Windows, except through WSL                                 |
| local files                                                        | URLs                                                        |
| standard input for `validate`, `stats`, `--names`, and `--bed`     | a pipe as the FASTA of `index` or `get`                     |

A gzip or BGZF file is refused with `input.unsupported_format`, even when samtools has put a `.fai` beside it: the offsets in that index are for the uncompressed text.

z-fasta never changes a file it reads, and never builds an index you did not ask for.

## Names and requests

| What                                         |           Limit | Past it                                  |
| -------------------------------------------- | --------------: | ---------------------------------------- |
| an identifier                                |    65,535 bytes | `index` stops; `validate` reports it     |
| records in one index                         |   4,294,967,295 | `index` stops                            |
| names or regions on the command line         |           1,024 | use `--names` or `--bed`                 |
| rows in a names file or BED table            |            none |                                          |
| one line of a names file or BED table        |    69,631 bytes | the run stops at that line               |
| a FASTA indexed to `.zfi`                    |          16 TiB | `index` stops                            |
| a sequence in a `.zfi`                       |           1 TiB | `index` stops                            |
| bases on one sequence line                   |   4,294,967,295 | `index` stops; wrap the line first       |

A names file is answered 65,536 names at a time and a BED table 4,096 rows at a time. Those are batches, not limits. They matter only when a later request fails, because earlier batches may already have been written ([Extracting sequences](Extracting-Sequences#when-a-request-fails)).

## Samples

Three decisions rest on a sample of the sequence, not on all of it:

- `validate` picks its alphabet from the first 100,000 symbols of the file, unless `--type` or `--custom-alphabet` names it.
- `get` decides whether a record may be complemented from the record's first 256 symbols.
- `validate` warns about headers over 1,024 bytes; `--max-header-len` moves the line.

[FASTA records](FASTA-Records#nucleotide-or-protein) gives the rule the first two use.

## Memory

Sequence passes through buffers of a fixed size, so the length of a chromosome does not matter: every command handles one record of 30 million bases in 1 MiB or less. Some commands have to remember something about each record, though, and those grow with the number of records. These peaks were measured on Linux, on files whose records have four bases each, so that names outweigh sequence:

| Command                        | 1 million records, 14 MB | 4 million records, 59 MB |
| ------------------------------ | -----------------------: | -----------------------: |
| `get`, one record              |                  0.8 MiB |                  0.8 MiB |
| `get`, long piped list, `.fai` |                   46 MiB |                  153 MiB |
| `index --emit-fai`             |                  0.9 MiB |                  0.9 MiB |
| `stats`, `stats --assembly`    |                  0.8 MiB |                  0.8 MiB |
| `validate`                     |                  8.4 MiB |                  8.9 MiB |
| `validate`, from a pipe        |                   33 MiB |                  133 MiB |
| `validate --index`             |                   13 MiB |                   28 MiB |
| `index`                        |                    2 MiB |                  2.3 MiB |

- `validate` keeps a hash of 8 bytes for each name to find repeats. More than about a million of them go to a temporary file, so 16 million records take no more memory than 4 million. From a pipe it keeps the names themselves, and with `--index` it also rebuilds the table of names of a `.zfi`, 5 bytes for each record. `--max-name-memory` sets a cap ([Validation and repair](Validation-and-Repair#memory)).
- `index` builds its table of names in parts, from a temporary file with 10 bytes per record, so 16 million records take 2.5 MiB. The list of the runs of N adds 16 bytes for each, and at most 4 MiB. Temporary files are on disk unless you say otherwise ([where they go](Indexing#safe-to-run-again)), and the table above does not count them.
- `get` with names from a pipe and a `.fai` reads the pipe first, up to 1/64 of the size of the `.fai`. A list that ends there, 30,000 names or more for each million records, costs what it costs from a file: about 1 MiB for 1,000 names. For a longer one `get` makes a table of every name, 13 bytes each, and maps the `.fai` itself, which is most of the figure above. With a `.zfi`, or with the names in a file, it needs neither.
- `stats` counts how often each length occurs instead of keeping one per record. A file with millions of records has a few thousand different lengths, so on every file I measured it stays near 1 MiB.
- **An uneven record** costs memory for its lines. With 30 million bases on 500,000 lines of different widths, `index` peaks at 13 MiB, and `get` at 12 MiB when it reads from that record.

## If you need more

Compressed references, FASTQ, BED12, GFF, and VCF are all well served by other tools, and [Choosing a FASTA tool](Choosing-a-FASTA-Tool) says which. If compressed FASTA would change your day, tell me: I would be happy to revisit it if enough people need it.
