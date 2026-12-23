# Performance and Correctness

I care about correct output before timing. Every benchmark suite checks what the tools print first, and times nothing if a check fails.

## How it is checked

The expected answer never comes from z-fasta or from a tool it is compared with. Small separate programs work it out from the FASTA itself:

- **`index`:** every `.fai` row is compared with one computed from the text of the file, which matches `samtools faidx` on all four real files. A `.zfi` is decoded from its bytes, and each record and line in it is held against the FASTA.
- **`get`:** the bases of every region are cut from the FASTA beforehand. Another check sends about 4,000 random requests through every source, transform, line layout, and index format.
- **`stats`:** every field is compared with a separate count, on files up to the human genome. NG50 and its relatives equal what QUAST works out from the same lengths, and the contig N50 of GRCh38, 57,879,411, is the one NCBI publishes.
- **`validate`:** real records get one defect each, in fifteen ways, and every one has to be noticed. Repaired copies must hold the same bases.
- **Damaged input:** indexes that are cut short, stale, or point past the end of the file must be refused, by z-fasta and as a comparison by the others.

## How fast it is

Each job on one CPU, the median of several runs, with the file already in the page cache. z-fasta writes a `.fai` in the index jobs, as the others do, and reads its own `.zfi` in the rest. The other tool is the fastest one that does the whole job, and its time and memory are given as multiples of z-fasta's. *(part)* marks a job no other tool here does whole.

<!-- benchmarks: jobs -->

| Job                           | z-fasta time | z-fasta memory | Fastest other tool | Its time | Its memory |
| ----------------------------- | -----------: | -------------: | ------------------ | -------: | ---------: |
| Index a genome (.fai)         |       261 ms |        1.0 MiB | SeqKit             |    3.79x |      18.2x |
| Index transcripts (.fai)      |      93.5 ms |        1.3 MiB | noodles            |    3.18x |      37.1x |
| One region of a genome        |       0.4 ms |        0.8 MiB | rust-bio           |    2.20x |      2.79x |
| One region of transcripts     |       0.5 ms |        0.8 MiB | noodles            |     160x |      61.3x |
| 10,000 regions of transcripts |      16.8 ms |        2.3 MiB | rust-bio           |    18.7x |      42.3x |
| 1,000 proteins by name        |       2.7 ms |        1.0 MiB | samtools           |     140x |      72.3x |
| A whole chromosome            |      18.0 ms |        1.0 MiB | rust-bio           |    11.7x |       236x |
| Statistics of a genome        |       304 ms |        1.1 MiB | rust-bio           |    18.7x |       225x |
| Statistics of proteins        |      78.9 ms |        1.1 MiB | noodles            |    8.51x |      43.0x |
| Validate a genome             |       276 ms |        0.8 MiB | SeqKit (part)      |    22.1x |     1,234x |

<p align="center">
  <a href="https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/README.md">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/results/figures/lookup-dark.png?raw=1">
      <source media="(prefers-color-scheme: light)" srcset="https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/results/figures/lookup-light.png?raw=1">
      <img src="https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/results/figures/lookup-light.png?raw=1" alt="Time and peak memory of getting one region from a FASTA, for ten tools, as the number of records in the file grows from 100 to 1,000,000. Every tool that reads a .fai climbs, z-fasta too, though it stays lowest; with a .zfi z-fasta stays level." width="100%">
    </picture>
  </a>
</p>
<p align="center"><sub><b>Figure 1.</b> One region from 100 MiB of sequence, cut into more and more records. The other indexed tools read their whole index before they answer, so they climb. With a <code>.fai</code>, z-fasta reads it only up to the name it needs; with a <code>.zfi</code> it goes straight there.</sub></p>
<!-- end of jobs -->

These numbers describe one machine and a few files. Your disk, your files, and your number of requests matter more than the ranking, so time your own workload when it counts.

## Many small requests

Every call pays for starting up and finding the index before the first base arrives. After that, a region costs next to nothing:

<!-- benchmarks: regions -->

| Tool         | Human genome: first region | each more | Human transcripts: first region | each more | Human proteome: first region | each more |
| ------------ | -------------------------: | --------: | ------------------------------: | --------: | ---------------------------: | --------: |
| z-fasta .zfi |                     0.5 ms |   1.27 us |                          0.5 ms |   1.63 us |                       0.5 ms |   1.27 us |
| z-fasta .fai |                     0.5 ms |   1.22 us |                          5.5 ms |   1.74 us |                       0.6 ms |   1.37 us |
| noodles      |                     0.9 ms |   2.57 us |                         71.8 ms | 363.35 us |                       4.8 ms |  39.14 us |
| rust-bio     |                     0.8 ms |   1.80 us |                          292 ms |   2.16 us |                       9.0 ms |   1.93 us |
| samtools     |                     1.0 ms |   4.93 us |                          269 ms |   7.46 us |                       9.9 ms |   6.25 us |
| seqtk        |                     1.16 s |   6.22 us |                          188 ms |   3.45 us |                       7.1 ms |   1.09 us |
| bedtools     |                     2.1 ms |   8.28 us |                          608 ms |   6.20 us |                      23.7 ms |   9.28 us |
| SeqKit       |                    15.0 ms |   3.59 us |                          405 ms |  10.29 us |                      30.3 ms |   3.70 us |
| pyfaidx      |                    58.0 ms |  49.46 us |                          1.18 s |  52.12 us |                       123 ms |  51.40 us |
<!-- end of regions -->

So ask for regions together. A thousand calls for one region each cost a thousand starts; one call with a table costs one:

```bash
z-fasta get genome.fa --bed regions.bed > regions.fa
```

The order of a list starts to matter when it is long. Up to 10,000 names it makes little difference, but a list of every record is answered 2.5 to 4 times faster in the order of the file than shuffled, because `get` can read the file from front to back. A list that was taken from the file itself is in that order already.

## Why memory stays flat

- **Sequence** passes through fixed buffers in every command, so a longer chromosome takes longer and no more memory. Only a record with uneven lines costs more, for the table of its lines.
- **`get`** looks up only the names it was asked for. With a `.zfi` it goes straight to them; with a `.fai` it reads the index only until it has found them all. The exception is a long list of names from a pipe with a `.fai`: a pipe cannot be read twice, so for a list of more than 1/16 of the size of the `.fai`, `get` makes a table of every name in the index.
- **`stats`** counts equal lengths instead of keeping them, so its memory stays level however many records there are. With a `.zfi` it reads no sequence. Without one it reads it once.
- **`index`** builds its table of names in parts, from a temporary file, so its memory stays level too.
- **`validate`** keeps a hash of every name to find repeats, up to 8 MiB of them in memory and the rest in a temporary file, so its memory is level from about a million records on. From a pipe it has to keep the names themselves.

[Limits and supported formats](Limits-and-Supported-Formats#memory) has the peaks, measured.

## The full reports

- [All four commands side by side](https://github.com/eneskemalergin/z-fasta/blob/main/bench/README.md): the method, what each tool does with broken input, and where z-fasta is not ahead.
- [get](https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/README.md), [index](https://github.com/eneskemalergin/z-fasta/blob/main/bench/index/README.md), [stats](https://github.com/eneskemalergin/z-fasta/blob/main/bench/stats/README.md), and [validate](https://github.com/eneskemalergin/z-fasta/blob/main/bench/validate/README.md): every file and tool, with the figures and commands.
