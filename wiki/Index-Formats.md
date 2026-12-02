# Index Formats

My default recommendation is simple: use `.zfi` for z-fasta. Reach for `.fai` when another tool needs the established five-column format.

## Default `.zfi`

Create it with:

```bash
z-fasta index genome.fa
```

`.zfi` stores:

- source FASTA size;
- source FASTA mtime;
- indexed record geometry;
- embedded identifiers;
- a name table that finds an identifier's first record directly;
- optional side tables for non-uniform records.

Uniform records use direct byte-offset arithmetic. Non-uniform records use a binary-searchable per-line table. Each record takes 24 bytes plus its identifier and 5 bytes of name table, and a non-uniform record adds an 8-byte line count and 24 bytes per sequence line. `index` builds a FASTA of up to 32 MiB in memory, side tables included, so a file of very short non-uniform lines needs about 24 bytes of memory per line while it is indexed. Everything is read in place: GET looks a name up and checks only the records it uses, so opening even a large index costs about as much as opening a small one. The Zig package's `IndexedReader` checks each record the first time it reads it; `stats` and `validate --index` check every record.

## Compatibility `.fai`

Create it with:

```bash
z-fasta index --emit-fai genome.fa > genome.fa.fai
```

Each FASTA record is one tab-separated line containing name, sequence length, first-base byte offset, line bases, and line bytes. When reading a `.fai`, a row may end in LF or CRLF.

`.fai` can represent ordinary fixed-width records whose final sequence line may be shorter. It cannot represent arbitrary mixed widths, interior blank lines, or sequence-line whitespace.

## Which format is selected

GET and stats follow this order:

1. Look for `<fasta>.zfi`.
2. If `.zfi` exists, load it or fail.
3. Look for `<fasta>.fai` only when `.zfi` is absent.
4. Fail when neither usable sidecar exists.

> [!WARNING]
> A stale, corrupt, inaccessible, or unsupported `.zfi` blocks `.fai` fallback. Remove or regenerate it deliberately; z-fasta never hides an authoritative-index failure.

## Staleness and source identity

Current `.zfi` loading checks:

- embedded source size equals FASTA size;
- embedded source mtime equals FASTA mtime.

The sidecar's own mtime does not matter.

A `.zfi` written by an earlier z-fasta version fails with `index.unsupported_version`; rebuild it with `z-fasta index`.

`.fai` has no embedded source identity. z-fasta can only check that the sidecar is not older than the FASTA, so a FASTA dated ahead of the clock needs a `.zfi` or a corrected time.

Sidecars are not full-content fingerprints, so size and time cannot see every change: a same-size rewrite that keeps the FASTA's timestamp, or lands within one filesystem timestamp tick, still looks fresh. Rebuild the index after any in-place edit. A sidecar is read through a memory map, so truncating it while z-fasta reads it ends the process with `SIGBUS`; replace sidecars by writing a new file and renaming it, as `index` does (it keeps an existing `.zfi`'s permissions).

## Messy FASTA

`.zfi` side tables support:

- mixed sequence-line widths;
- trailing spaces or tabs;
- interior blank lines;
- mixed LF and CRLF;
- a missing terminal newline.

If another program needs `.fai`, normalize a separate source copy:

```bash
z-fasta validate --fix -o genome.clean.fa genome.fa
z-fasta validate --strict genome.clean.fa
z-fasta index --emit-fai genome.clean.fa > genome.clean.fa.fai
```

## Keep both formats

You can keep both when you understand precedence:

```text
genome.fa
genome.fa.zfi
genome.fa.fai
```

z-fasta uses `.zfi`. Other FAI consumers can use `.fai`.

## Compatibility boundary

The `.zfi` layout is a versioned little-endian format with explicit magic and version bytes. Unknown versions are rejected rather than reinterpreted. `.fai` follows the five-column FASTA layout used by samtools-compatible tools.

## Related pages

- [Indexing](Indexing)
- [Limits and supported formats](Limits-and-Supported-Formats)
- [Troubleshooting](Troubleshooting)
- [Choosing a FASTA tool](Choosing-a-FASTA-Tool)
