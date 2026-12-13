<p align="center">
  <img src="https://github.com/eneskemalergin/z-fasta/blob/main/assets/logo-readme.svg?raw=1" alt="z-fasta" width="220">
</p>

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://github.com/eneskemalergin/z-fasta/blob/main/assets/tagline-dark.svg?raw=1">
    <source media="(prefers-color-scheme: light)" srcset="https://github.com/eneskemalergin/z-fasta/blob/main/assets/tagline-light.svg?raw=1">
    <img src="https://github.com/eneskemalergin/z-fasta/blob/main/assets/tagline-light.svg?raw=1" alt="Lightning FASTA work without the toolchain sprawl" width="900">
  </picture>
</p>

<p align="center"><strong>Index, extract, validate, and inspect uncompressed FASTA with one static executable.</strong></p>

<p align="center"><a href="Installation">Install</a> | <a href="Getting-Started">Five-minute start</a> | <a href="Command-Cheat-Sheet">Cheat sheet</a> | <a href="Troubleshooting">Troubleshooting</a></p>

I built z-fasta to keep four common FASTA jobs in one place: check a file, index it, pull out the records you need, and understand what is inside. It is a single executable with nothing to install around it.

```mermaid
flowchart LR
    F[genome.fa] --> V[validate<br/>is the file sound?]
    F --> I[index<br/>where is each record?]
    V -. "--fix" .-> C[a repaired copy]
    I --> X[(genome.fa.zfi)]
    X --> G[get<br/>records and regions]
    X --> S[stats<br/>lengths and<br/>composition]
    classDef idx fill:#f7a41d,stroke:#f7a41d,color:#1f2328
    class X idx
```

<p align="center"><sub><b>Figure 1.</b> The four commands. <code>validate</code> needs only the FASTA. <code>get</code> and <code>stats</code> need the index in the middle: <code>get</code> to find its way in the FASTA, and <code>stats</code> for the lengths and letters that are already counted there.</sub></p>

```bash
z-fasta validate genome.fa
z-fasta index genome.fa
z-fasta get genome.fa chr1:1000-2000
z-fasta stats genome.fa
```

> [!NOTE]
> This Wiki documents z-fasta v0.4.3. `z-fasta --version` prints yours.

## Where to start

New here? [Install z-fasta](Installation), then follow [Getting started](Getting-Started), which runs all four commands on one small file.

**Use it**

- [Validation and repair](Validation-and-Repair): what is wrong with a file, and a copy with a clean layout.
- [Indexing](Indexing): the index `get` needs and `stats` answers from, and one for other tools.
- [Extracting sequences](Extracting-Sequences): records, regions, lists of names, and the other strand.
- [BED and strand workflows](BED-and-Strand-Workflows): intervals from a table.
- [Statistics](Statistics): N50, GC, and the rest of the report.
- [Zig package](Library): the same rules inside a Zig program.

**Understand it**

- [FASTA records](FASTA-Records): what z-fasta takes for a name, a base, and a record.
- [Index formats](Index-Formats): how a base is found without reading the file.
- [Coordinates and sequence names](Coordinates-and-Sequence-Names): counting from 1, counting from 0, and names full of colons.
- [Performance and correctness](Performance-and-Correctness): how fast, how much memory, and how it is checked.
- [Limits and supported formats](Limits-and-Supported-Formats): the edges, with their numbers.
- [Choosing a FASTA tool](Choosing-a-FASTA-Tool): when samtools, bedtools, or SeqKit is the better choice.

**Look it up**

- [Command cheat sheet](Command-Cheat-Sheet): every option and exit status.
- [Recipes](Recipes): commands for common jobs.
- [Troubleshooting](Troubleshooting): from an error to its fix.
- [Error diagnostics](Error-Diagnostics): the JSON report and every error code.
- [FAQ](FAQ): short answers.

## What it leaves out

I intentionally keep z-fasta focused on uncompressed FASTA. FASTQ has its own project, [z-fastq](https://github.com/eneskemalergin/z-fastq), with the same focus on speed, low memory use, and portability. gzip and BGZF input have no release target yet; [Zipir](https://github.com/eneskemalergin/zipir), the gzip implementation z-fastq reads through, is where that work would start.
