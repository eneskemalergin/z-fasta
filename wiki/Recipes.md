# Recipes

Commands for jobs that come up again and again, ready to copy. The file names are placeholders, so these are shown and not run here; each option is explained on the page linked beside it.

## Prepare a new reference

```bash
z-fasta validate --strict genome.fa &&
  z-fasta index genome.fa &&
  z-fasta stats genome.fa > genome.stats.txt
```

`&&` stops the chain at the first command that fails. With `--strict`, that includes a file with only warnings; drop it if uneven lines or long headers are fine for you ([Validation and repair](Validation-and-Repair#exit-status)).

## Make a `.fai` from a file with uneven lines

```bash
z-fasta validate --fix -o genome.even.fa genome.fa
z-fasta validate --strict genome.even.fa &&
  z-fasta index --emit-fai genome.even.fa > genome.even.fa.fai
```

The first command exits 1 or 2 when the copy still has a problem that new line breaks cannot solve. The second is the gate. Every tool downstream must then read `genome.even.fa`, since the index describes that file ([Indexing](Indexing#an-index-for-other-tools)).

## Get features on their own strand

```bash
z-fasta get genome.fa --bed genes.bed --strand-aware --annotate-rc > genes.fa
```

Minus rows come out reverse-complemented and say so in the header ([BED and strand workflows](BED-and-Strand-Workflows#strand)).

## Get the sequence around each feature

BED arithmetic is easiest in `awk`. This takes 100 bases before and after each row, and stops at the start of the chromosome:

```bash
awk 'BEGIN { FS = OFS = "\t" } !/^#/ { $2 = ($2 > 100) ? $2 - 100 : 0; $3 += 100; print }' peaks.bed |
  z-fasta get genome.fa --bed - > flanks.fa
```

An end past the chromosome is cut to its length, and the header keeps the larger number ([Coordinates](Coordinates-and-Sequence-Names#open-and-overlong-ends)).

## Take records named in a spreadsheet

```bash
cut -f 1 hits.tsv | tail -n +2 | z-fasta get proteins.fa --names - > hits.fa
```

`tail -n +2` drops the column title, which would otherwise be looked up as a name ([Extracting sequences](Extracting-Sequences#a-list-of-names)).

## Drop records you do not want

`get` has no option to exclude, but a list of the others is quick to make:

```bash
z-fasta index --emit-fai genome.fa | cut -f 1 | grep -vxFf unwanted.txt |
  z-fasta get genome.fa --names - > kept.fa
```

The names come from the index, so this needs a FASTA with even lines, and each name only once.

## Publish only a complete result

A run can fail after it has written part of its output, when the disk fills up, for example, or when a long list from a pipe has a wrong line far down. Write beside the final name, and move it there on success:

```bash
if z-fasta get genome.fa --bed regions.bed > regions.fa.tmp; then
  mv regions.fa.tmp regions.fa
else
  rm -f regions.fa.tmp
  exit 1
fi
```

## Check files in CI

```bash
z-fasta validate --strict --json incoming.fa > report.json || {
  jq -r '.validation.codes[] | "\(.severity) \(.code) x\(.occurrences)"' report.json
  exit 1
}
```

The job fails on any finding and prints a short list. Keep `report.json` as an artifact for the details ([Validation and repair](Validation-and-Repair#for-scripts)).

## Check a RefSeq download

```bash
zcat GCF_000001405.40_GRCh38.p14_genomic.fna.gz | z-fasta validate --type dna --schema refseq -
```

`validate` reads the decompressed stream, so nothing needs to be unpacked first. `stats` can do the same. `index` and `get` need the file itself.

## Replace a reference in place

```bash
z-fasta validate --strict genome.next.fa &&
  mv genome.next.fa genome.fa &&
  z-fasta index genome.fa
```

Between the last two commands the old index is stale, and any `get` that runs then stops with `index.source_size_mismatch` or `index.source_mtime_mismatch` instead of reading the wrong bases ([Index formats](Index-Formats#stale-indexes)).
