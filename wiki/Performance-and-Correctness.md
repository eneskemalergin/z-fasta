# Performance and Correctness

I care about correct output before timing. Every benchmark suite checks what the tools print first, and times nothing if a check fails.

## How it is checked

- **Against samtools.** `.fai` rows and extracted regions are compared with `samtools faidx` on a human genome, a transcriptome, and a proteome, and on 19 small files made to be awkward.
- **Against bedtools and seqtk.** BED extraction, strand, and reverse complement.
- **Against a second implementation.** `stats` is compared with an exact calculation written separately in Python, and with noodles, rust-bio, and SeqKit where they report the same fields.
- **Against damaged input.** Indexes are cut short, altered, and swapped in the tests, and each must be refused with the right code.
- **Against itself.** `validate --index` must accept every index that `index` writes, and a repaired copy must yield the same sequences as its source.

## How fast it is

Times are from the v0.4.1 benchmark run of 2026-11-22, on an AMD Ryzen 9 3950X with the files already in the disk cache. The middle column is the fastest other tool that does the same work.

| Task                              | Data                    | z-fasta | Next fastest       | samtools |
| --------------------------------- | ----------------------- | ------: | -----------------: | -------: |
| Write a `.fai`                    | human genome, 2.9 GiB   |  0.30 s |    SeqKit, 1.04 s  |   8.12 s |
| Write a `.fai`                    | transcriptome, 459 MiB  |  0.12 s |   noodles, 0.39 s  |   1.69 s |
| Get one 1,000-base region         | human genome            |  2.2 ms |   noodles, 2.5 ms  |   8.3 ms |
| Get one 1,000-base region         | transcriptome           |  2.4 ms |  noodles, 87.5 ms  | 289.1 ms |
| Full statistics                   | human genome            |  0.42 s |  rust-bio, 7.00 s  |          |
| Full statistics                   | transcriptome           |  0.13 s |  rust-bio, 1.17 s  |          |
| Validate                          | human genome            |  0.37 s |                    |          |

- `get` here reads the `.zfi`. The transcriptome shows what that saves: with 254,070 records, the other tools first read the whole index.
- samtools has no matching command for full statistics or validation. SeqKit's `stats -a` takes 7.85 s and 1.10 s on the same two files, for fewer fields.
- On a file of 1 MiB, noodles indexes as fast as z-fasta does.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://github.com/eneskemalergin/z-fasta/blob/main/bench/summary/04-headline-dark.svg?raw=1">
    <source media="(prefers-color-scheme: light)" srcset="https://github.com/eneskemalergin/z-fasta/blob/main/bench/summary/04-headline-light.svg?raw=1">
    <img alt="Bars of time for three jobs, for every tool that does all of the work. z-fasta has the shortest bar in each: 0.30 seconds to index a human genome, 2.4 milliseconds to get 1,000 bases from a transcriptome, and 0.42 seconds for full statistics of a human genome, using 4 MB each time." src="https://github.com/eneskemalergin/z-fasta/blob/main/bench/summary/04-headline-light.svg?raw=1" width="820">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Three of the rows above, with every tool that finishes the job, and the memory each needed. With the <code>.fai</code> of a transcriptome, z-fasta takes four times as long as with its own <code>.zfi</code>, because it has to read the text to find the name.</sub></p>

These numbers describe one machine and three files. Your disk, your files, and your number of requests matter more than the ranking, so time your own workload when it counts.

## Many small requests

Getting one region from the transcriptome takes 2.4 ms. Getting a thousand in one run takes 12 ms, so a region costs about a hundredth of a millisecond, and the rest is the price of starting. A thousand runs would take 2.4 seconds, so put the regions in one table:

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

Methods, every tool's version, all sizes and error bars, and what each comparison leaves out:

- [Index](https://github.com/eneskemalergin/z-fasta/blob/main/bench/index/REPORT.md), [GET](https://github.com/eneskemalergin/z-fasta/blob/main/bench/get/REPORT.md), [stats](https://github.com/eneskemalergin/z-fasta/blob/main/bench/stats/REPORT.md), and [validate](https://github.com/eneskemalergin/z-fasta/blob/main/bench/validate/REPORT.md)
- [How the benchmarks are run](https://github.com/eneskemalergin/z-fasta/blob/main/bench/README.md)
