<!-- markdownlint-disable MD033 MD041 -->

<div align="center">
  <img src="assets/logo-readme.svg" alt="z-fasta" width="220">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/tagline-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/tagline-light.svg">
    <img src="assets/tagline-light.svg" alt="Lightning FASTA work without the toolchain sprawl" width="700">
  </picture>
  <p><strong>Index, extract, validate, and inspect uncompressed FASTA with one static executable built in Zig.</strong></p>
  <p>
    <a href="https://github.com/eneskemalergin/z-fasta/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/eneskemalergin/z-fasta/ci.yml?branch=main&amp;style=flat-square&amp;label=CI&amp;logo=githubactions" alt="CI status"></a>
    <a href="https://github.com/eneskemalergin/z-fasta/releases/latest"><img src="https://img.shields.io/github/v/release/eneskemalergin/z-fasta?style=flat-square" alt="Latest release"></a>
    <a href="https://github.com/eneskemalergin/z-fasta/wiki"><img src="https://img.shields.io/badge/wiki-documentation-2563eb?style=flat-square" alt="Wiki"></a>
    <a href="CHANGELOG.md"><img src="https://img.shields.io/badge/changelog-history-7c3aed?style=flat-square" alt="Changelog"></a>
    <a href="bench/"><img src="https://img.shields.io/badge/benchmarks-reports-f59e0b?style=flat-square" alt="Benchmarks"></a>
    <a href="https://ziglang.org/download/"><img src="https://img.shields.io/badge/Zig-0.16.0-F7A41D?style=flat-square&logo=zig&logoColor=white" alt="Zig 0.16.0"></a>
    <a href="LICENSE"><img src="https://img.shields.io/github/license/eneskemalergin/z-fasta?style=flat-square" alt="MIT License"></a>
  </p>
</div>

---

I built z-fasta around the four FASTA jobs I use most. One CLI, also usable as a Zig package, with no runtime dependencies. I kept the scope small on purpose:

- `index`: Build the default `.zfi` index or emit a samtools-compatible `.fai` for representable FASTA.
- `get`: Extract records, regions, names files, or BED intervals with optional strand and orientation transforms.
- `validate`: Check structure, identifiers, alphabet, and layout in one streaming pass, compare with an index, or write a repaired copy.
- `stats`: Report length, Nx, and DNA, RNA, or protein statistics at once from the index, or in one pass over a FASTA or a pipe, as text, a table, or JSON. Assemblies get gaps, contigs, and NG50 on request.
- [Zig package](https://github.com/eneskemalergin/z-fasta/wiki/Library): `IndexedReader`, `RecordReader`, and `validation` give other Zig programs the same rules without the CLI.

z-fasta accepts uncompressed FASTA and writes FASTA or reports. It does not handle gzip or BGZF; for FASTQ, see [z-fastq](https://github.com/eneskemalergin/z-fastq).

<!-- benchmarks: figure -->
<p align="center">
  <a href="bench/README.md">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="bench/summary/jobs-dark.png">
      <source media="(prefers-color-scheme: light)" srcset="bench/summary/jobs-light.png">
      <img src="bench/summary/jobs-light.png" alt="Ten jobs, with every tool that does them placed at its multiple of z-fasta's time and peak memory" width="100%">
    </picture>
  </a>
</p>
<p align="center"><sub>Ten jobs on real files. Each mark is another tool, at its multiple of z-fasta's time and peak memory, the median of several runs. <a href="bench/README.md">The benchmarks</a> have the numbers, the method, and every tool.</sub></p>
<!-- end of figure -->

## A few honest tradeoffs

I would like to support Windows properly. Right now, keeping the native builds reliable takes more time than I can justify, and I would rather be honest about that than publish an executable I cannot support well. If you use Windows, you can still run z-fasta through WSL with the Linux release. I am sorry for the extra step.

FASTQ has its own project, [z-fastq](https://github.com/eneskemalergin/z-fastq), built around the same priorities: speed, low memory use, and portability.

Compressed FASTA is a different tradeoff. z-fasta reads uncompressed FASTA only, and gzip or BGZF input has no release target yet. I wrote [Zipir](https://github.com/eneskemalergin/zipir), the gzip implementation z-fastq reads through, because compressed files are the norm for FASTQ; it is where compressed FASTA support would start, and I would be happy to revisit it if enough people need it.

## Start

Grab a binary from [Releases](https://github.com/eneskemalergin/z-fasta/releases), or [build it from source with Zig 0.16.0](https://github.com/eneskemalergin/z-fasta/wiki/Installation).

```bash
z-fasta validate reference.fa
z-fasta index reference.fa
z-fasta get reference.fa chr1:1000-2000
z-fasta stats reference.fa
```

Work through the [five-minute example](https://github.com/eneskemalergin/z-fasta/wiki/Getting-Started), then keep the [command cheat sheet](https://github.com/eneskemalergin/z-fasta/wiki/Command-Cheat-Sheet) nearby.

## Documentation

The Wiki holds the details that would otherwise bury this page:

[Indexing](https://github.com/eneskemalergin/z-fasta/wiki/Indexing) | [Extraction](https://github.com/eneskemalergin/z-fasta/wiki/Extracting-Sequences) | [BED and strand](https://github.com/eneskemalergin/z-fasta/wiki/BED-and-Strand-Workflows) | [Validation](https://github.com/eneskemalergin/z-fasta/wiki/Validation-and-Repair) | [Statistics](https://github.com/eneskemalergin/z-fasta/wiki/Statistics) | [Zig package](https://github.com/eneskemalergin/z-fasta/wiki/Library)

[FASTA records](https://github.com/eneskemalergin/z-fasta/wiki/FASTA-Records) | [Index formats](https://github.com/eneskemalergin/z-fasta/wiki/Index-Formats) | [Coordinates and names](https://github.com/eneskemalergin/z-fasta/wiki/Coordinates-and-Sequence-Names) | [Limits](https://github.com/eneskemalergin/z-fasta/wiki/Limits-and-Supported-Formats) | [Recipes](https://github.com/eneskemalergin/z-fasta/wiki/Recipes) | [Troubleshooting](https://github.com/eneskemalergin/z-fasta/wiki/Troubleshooting)

[Error diagnostics](https://github.com/eneskemalergin/z-fasta/wiki/Error-Diagnostics) covers the JSON report and every error code.

## Performance

<!-- benchmarks: performance -->

Medians of 3 to 5 runs on one CPU of a Ryzen 9 3950X, z-fasta 0.4.2, at 63749a8, with the file already in the page cache. Lower is better. Every answer was checked before it was timed. *(part)* marks a tool that does only part of the job.

### Index

Writing a `.fai` as the other tools do, and z-fasta's own `.zfi`:

| File              | Records |    Size | z-fasta .fai | z-fasta .zfi | noodles | samtools | SeqKit |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -----: |
| Human genome      |     194 | 2.9 GiB |       302 ms |       296 ms |  1.14 s |   8.08 s | 1.04 s |
| Human transcripts | 254,070 | 459 MiB |       127 ms |       178 ms |  330 ms |   1.62 s | 1.53 s |
| Human proteome    |  20,652 |  13 MiB |       6.2 ms |       6.7 ms | 12.9 ms |  57.1 ms | 116 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       137 ms |       136 ms |  292 ms |   1.25 s | 2.82 s |

[Everything about index](bench/index/README.md)

### Get

One region of 50 bases, through each tool's index:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | samtools |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | -------: |
| Human genome      |     194 | 2.9 GiB |       0.5 ms |       0.5 ms |  1.3 ms |   1.3 ms |   1.6 ms |
| Human transcripts | 254,070 | 459 MiB |       0.4 ms |       5.3 ms | 83.2 ms |   389 ms |   334 ms |
| Human proteome    |  20,652 |  13 MiB |       0.5 ms |       0.7 ms |  5.3 ms |  10.3 ms |  11.1 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       0.5 ms |       5.2 ms |  115 ms |   489 ms |   413 ms |

The gap grows with the number of records in the file. The other indexed tools read the whole `.fai` before they answer, z-fasta reads it up to the name it needs, and in a `.zfi` it goes straight there:

<p align="center">
  <a href="bench/get/README.md">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="bench/get/results/figures/lookup-dark.png">
      <source media="(prefers-color-scheme: light)" srcset="bench/get/results/figures/lookup-light.png">
      <img src="bench/get/results/figures/lookup-light.png" alt="Time and peak memory of getting one region from a FASTA, for ten tools, as the number of records in the file grows from 100 to 1,000,000. Every tool that reads a .fai climbs, z-fasta too, though it stays lowest; with a .zfi z-fasta stays level." width="100%">
    </picture>
  </a>
</p>

[Everything about get](bench/get/README.md)

### Stats

The full report, lengths and composition:

| File              | Records |    Size | z-fasta .zfi | z-fasta .fai | noodles | rust-bio | SeqKit (part) |
| ----------------- | ------: | ------: | -----------: | -----------: | ------: | -------: | ------------: |
| Human genome      |     194 | 2.9 GiB |       451 ms |       423 ms |  9.02 s |   5.96 s |        8.18 s |
| Human transcripts | 254,070 | 459 MiB |       103 ms |       116 ms |  1.03 s |   1.02 s |        1.11 s |
| Human proteome    |  20,652 |  13 MiB |       9.2 ms |      10.1 ms | 30.3 ms |  33.0 ms |       42.9 ms |
| Swiss-Prot        | 575,748 | 275 MiB |       174 ms |       207 ms |  899 ms |   851 ms |        481 ms |

[Everything about stats](bench/stats/README.md)

### Validate

No other tool here does this job whole: samtools checks line widths, and SeqKit letters.

| File              | Records |    Size | z-fasta | samtools (part) | SeqKit (part) |
| ----------------- | ------: | ------: | ------: | --------------: | ------------: |
| Human genome      |     194 | 2.9 GiB |  362 ms |          8.09 s |        6.94 s |
| Human transcripts | 254,070 | 459 MiB |  140 ms |          1.63 s |        724 ms |
| Human proteome    |  20,652 |  13 MiB |  9.5 ms |         51.9 ms |       83.1 ms |
| Swiss-Prot        | 575,748 | 275 MiB |  211 ms |          1.25 s |        472 ms |

[Everything about validate](bench/validate/README.md), with what each tool notices in 600 broken files.

### Speed and memory together

<p align="center">
  <a href="bench/README.md">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="bench/summary/headline-dark.png">
      <source media="(prefers-color-scheme: light)" srcset="bench/summary/headline-light.png">
      <img src="bench/summary/headline-light.png" alt="Bars of time, with peak memory beside them, for three jobs: indexing a human genome, getting one region from the human transcripts, and full statistics of a human genome. z-fasta has the shortest bars in each, with either index format." width="100%">
    </picture>
  </a>
</p>

[All the benchmarks](bench/README.md) have the method, every tool on one plane of time and memory, what each does with broken input, and where z-fasta is not ahead.
<!-- end of performance -->

## License

MIT. See [LICENSE](LICENSE).

---

<p align="center"><em>Aligned life in bytes,<br>
FASTA sings through mirrored streams.<br>
Humans bloom as code.</em></p>
