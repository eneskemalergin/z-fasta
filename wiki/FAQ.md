# FAQ

Short answers first. Follow the linked concept pages when the reason affects a pipeline decision.

## Does GET create an index automatically?

No. Run `z-fasta index <file>` first. Automatic index creation is outside the current command contract.

## Should I use `.zfi` or `.fai`?

I recommend `.zfi` for z-fasta. Use `.fai` when another tool requires the standard text format and the FASTA has fixed line geometry. See [Index formats](Index-Formats).

## Why does `.fai` work in another tool but z-fasta still fails?

A present `.zfi` is authoritative. If it is stale or corrupt, z-fasta does not fall back to `.fai`.

## Are regions 0-based or 1-based?

Positional GET is 1-based inclusive. BED is 0-based half-open. Output FASTA headers are 1-based inclusive.

## Why does the output header keep an end beyond sequence length?

GET clamps the extracted bytes but preserves the requested end in the header for samtools-faidx compatibility.

## Can sequence names contain colons?

Yes. Only a valid decimal range after the rightmost colon is treated as coordinates. Use `--names` when a literal identifier itself ends in range syntax.

## Are header descriptions preserved?

No. Index lookup and GET output use the identifier before the first space or tab.

## What happens to duplicate names?

Indexing keeps every non-empty record, duplicates included, and stats counts them all. GET returns the first exact match. Validate reports duplicates as errors.

## What happens to empty sequences?

Validate warns. Index skips them. Stats and GET therefore operate on a population that excludes empty records.

## Can z-fasta index a file with mixed line widths?

Yes through default `.zfi` side tables. `.fai` emission rejects it.

## Can validate fix mixed widths?

Yes when no blocking finding prevents repair. Every record is rewrapped at `--width` symbols per line (default 60).

## Does fix change biological sequence bytes?

No. It keeps every symbol in order and drops only what is not a symbol: spaces and tabs in sequence lines, blank lines, CR line ends, and a leading BOM. It does not replace invalid characters or invent bases. Use a strict post-fix validation as the gate.

## Can fix overwrite the input?

No. It requires `-o` and refuses a destination that resolves to the input.

## Does z-fasta support FASTQ?

No. FASTQ has its own project, [z-fastq](https://github.com/eneskemalergin/z-fastq), built around the same priorities: speed, low memory use, and portability.

## Does z-fasta support compressed FASTA?

No. Current input is uncompressed FASTA only, and gzip or BGZF input has no release target yet. Every command refuses a gzip or BGZF file with `input.unsupported_format`, even when samtools wrote a `.fai` beside it. `validate` reads a decompressed stream: `zcat genome.fa.gz | z-fasta validate -`; the other commands need the decompressed file. [Zipir](https://github.com/eneskemalergin/zipir), the gzip implementation z-fastq reads through, is where that work would start.

## Does z-fasta publish Windows binaries?

No. I would like to support Windows properly, but keeping native builds reliable currently takes more time than I can justify. For now, use the Linux release through Windows Subsystem for Linux. I am sorry for the extra step.

## Can I extract BED12 blocks?

No. GET uses the BED chromosome, start, end, and optional strand. It does not concatenate BED12 blocks.

## Why is reverse-complement rejected for my file?

The requested sample classified as protein. Complement-based transforms are nucleotide-only. Reverse-only is still available.

## How is sequence type detected?

Case-insensitive IUPAC nucleotide symbols must be strictly more than 90 percent of counted symbols. Stats uses the full indexed population, validate samples the first 100000 symbols unless `--type` names the alphabet, and GET samples each record's first 256 bases for complement eligibility. Stats and GET leave gap (`-`) and stop (`*`) bytes out of the count, so a gapped nucleotide alignment reads as nucleotide. Validate counts them, since it is choosing the alphabet to check against and only the protein alphabet holds `-` and `*`; pass `--type any` or `--custom-alphabet` for alignments.

## Can names or BED come from stdin?

Yes, use `--names -` or `--bed -`.

## Is streamed output all-or-nothing?

No. GET can write earlier valid records before a later names or BED request fails. Index `.fai` emission uses a spool and does not replay a partial scan.

## Where does the GET summary go?

Stderr after successful stdout output. It is suppressed on failure.

## How do I cite z-fasta?

Use the "Cite this repository" button on the repository page; it reads `CITATION.cff` and gives APA and BibTeX. Cite the version you ran, from `z-fasta --version`.

## How do I report a problem safely?

Include version, platform, command, status, stdout, stderr, sidecar names, and a minimized non-sensitive fixture. Never attach private biological data to a public report.
