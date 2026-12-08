# Performance and Correctness

I care about correct output before timing. Every benchmark suite checks what the tools print first, and times nothing if a check fails.

## How it is checked

The expected answer never comes from z-fasta or from a tool it is compared with. Small separate programs work it out from the FASTA itself:

- **`index`:** every `.fai` row is compared with one computed from the text of the file, which matches `samtools faidx` on all four real files. A `.zfi` is decoded from its bytes, and each record and line in it is held against the FASTA.
- **`get`:** the bases of every region are cut from the FASTA beforehand. Another check sends about 4,000 random requests through every source, transform, line layout, and index format.
- **`stats`:** every field is compared with a separate count, on files up to the human genome.
- **`validate`:** real records get one defect each, in fifteen ways, and every one has to be noticed. Repaired copies must hold the same bases.
- **Damaged input:** indexes that are cut short, stale, or point past the end of the file must be refused, by z-fasta and as a comparison by the others.

## How fast it is

One run of each job on one CPU, with the file already in the disk cache. The other tool is the fastest one that does the whole job, and its time and memory are given as multiples of z-fasta's. *(part)* marks a job no other tool here does whole.

<!-- benchmarks: jobs -->

| Job                           | z-fasta time | z-fasta memory | Fastest other tool | Its time | Its memory |
| ----------------------------- | -----------: | -------------: | ------------------ | -------: | ---------: |
| Index a genome                |       298 ms |        0.9 MiB | SeqKit             |    3.52x |      22.4x |
| Index transcripts             |       126 ms |        0.9 MiB | noodles            |    2.74x |      54.3x |
| One region of a genome        |       0.4 ms |        0.6 MiB | noodles            |    2.20x |      3.52x |
| One region of transcripts     |       0.5 ms |        0.6 MiB | noodles            |     259x |      76.5x |
| 10,000 regions of transcripts |      22.9 ms |        2.3 MiB | rust-bio           |    16.7x |      41.6x |
| 1,000 proteins by name        |       3.6 ms |        0.9 MiB | samtools           |    99.9x |      85.1x |
| A whole chromosome            |      22.7 ms |        0.9 MiB | rust-bio           |    11.0x |       277x |
| Statistics of a genome        |       500 ms |        0.9 MiB | rust-bio           |    17.1x |       277x |
| Statistics of proteins        |       178 ms |        2.8 MiB | noodles            |    4.89x |      30.6x |
| Validate a genome             |       362 ms |        0.8 MiB | SeqKit (part)      |    19.5x |     1,181x |

<p align="center">
  <a href="https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/README.md">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/results/figures/lookup-dark.png?raw=1">
      <source media="(prefers-color-scheme: light)" srcset="https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/results/figures/lookup-light.png?raw=1">
      <img src="https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/results/figures/lookup-light.png?raw=1" alt="Time and peak memory of getting one region from a FASTA, for ten tools, as the number of records in the file grows from 100 to 1,000,000. Every other indexed tool climbs; z-fasta stays level." width="100%">
    </picture>
  </a>
</p>
<p align="center"><sub><b>Figure 1.</b> One region from 100 MiB of sequence, cut into more and more records. The other indexed tools read their whole index before they answer, so they climb. With a <code>.fai</code>, z-fasta reads it only up to the name it needs; with a <code>.zfi</code> it goes straight there.</sub></p>
<!-- end of jobs -->

These numbers describe one machine and a few files. Your disk, your files, and your number of requests matter more than the ranking, so time your own workload when it counts.

## Many small requests

Every call pays for starting up and finding the index before the first base arrives. After that, a region costs next to nothing:

<!-- benchmarks: regions -->

| Tool           | Human genome: first region | each more | Human transcripts: first region | each more | Human proteome: first region | each more |
| -------------- | -------------------------: | --------: | ------------------------------: | --------: | ---------------------------: | --------: |
| z-fasta        |                     0.5 ms |   1.32 us |                          0.5 ms |   2.24 us |                       0.5 ms |   1.40 us |
| z-fasta (.fai) |                     0.5 ms |   1.28 us |                          8.0 ms |   2.25 us |                       0.7 ms |   1.50 us |
| noodles        |                     1.0 ms |   2.41 us |                         83.3 ms | 461.76 us |                       5.5 ms |  47.68 us |
| rust-bio       |                     0.9 ms |   1.99 us |                          303 ms |   7.91 us |                       9.7 ms |   2.27 us |
| samtools       |                     1.1 ms |   6.11 us |                          297 ms |   9.88 us |                      10.6 ms |   6.23 us |
| seqtk          |                     1.36 s |   2.03 us |                          218 ms |   7.61 us |                       7.7 ms |   1.31 us |
| bedtools       |                     2.1 ms |   8.30 us |                          628 ms |  14.89 us |                      24.6 ms |  10.00 us |
| SeqKit         |                    16.4 ms |   3.53 us |                          419 ms |  18.41 us |                      31.2 ms |   4.31 us |
| pyfaidx        |                    60.6 ms |  55.59 us |                          1.28 s |  59.96 us |                       130 ms |  59.38 us |
<!-- end of regions -->

So ask for regions together. A thousand calls for one region each cost a thousand starts; one call with a table costs one:

```bash
z-fasta get genome.fa --bed regions.bed > regions.fa
```

## Why memory stays flat

- **Sequence** passes through fixed buffers in every command, so a longer chromosome takes longer and no more memory. Only a record with uneven lines costs more, for the table of its lines.
- **`get`** looks up only the names it was asked for. With a `.zfi` it goes straight to them; with a `.fai` it reads the index only until it has found them all. The exception is a list of names from a pipe with a `.fai`, which needs every name in memory, because a pipe cannot be read twice.
- **`stats`** keeps one length per record.
- **`index`** moves names and tables to temporary files when the FASTA is over 32 MiB.
- **`validate`** remembers every name to find repeats, which makes it the command whose memory grows fastest with the number of records.

[Limits and supported formats](Limits-and-Supported-Formats#memory) has the peaks, measured.

## The full reports

- [All four commands side by side](https://github.com/eneskemalergin/z-fasta/blob/main/bench/README.md): the method, what each tool does with broken input, and where z-fasta is not ahead.
- [get](https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/README.md), [index](https://github.com/eneskemalergin/z-fasta/blob/main/bench/index/README.md), [stats](https://github.com/eneskemalergin/z-fasta/blob/main/bench/stats/README.md), and [validate](https://github.com/eneskemalergin/z-fasta/blob/main/bench/validate/README.md): every file and tool, with the figures and commands.
