# Index Formats

To read the millionth base of a chromosome without reading the 999,999 before it, a tool needs to know which byte of the file that base is. The line breaks are in the way: they take up bytes without being bases. An index records just enough about each record to work the byte out.

<!-- file: example.fa -->
```text
>chr1 chromosome one
ACGTACGTAC
GGCCTTAAGG
TTGCA
>chr2
GATTACAGAT
TACA
```

[How an index finds a base](#how-an-index-finds-a-base) | [Uneven lines](#when-the-lines-are-uneven) | [What a `.zfi` holds](#what-a-zfi-holds) | [Which index is used](#which-index-is-used) | [Stale indexes](#stale-indexes) | [Which to make](#which-to-make)

## How an index finds a base

The `.fai` format is a text table with five columns, one row per record:

```console
$ z-fasta index --emit-fai example.fa
chr1	25	21	10	11
chr2	14	55	10	11
```

For `chr1` they say that the record has 25 bases, that the first one is at byte 21, and that each line holds 10 bases in 11 bytes. Four numbers are enough to place every base.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/byte-offset-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/byte-offset-light.png">
    <img alt="The three sequence lines of chr1, which start at bytes 21, 32, and 43. Base 14, a C, is highlighted in the second line. Below, the sum: byte 21, the first base, plus 1 times 11 for the full line before it, plus 3 bases into its line, is byte 35." src="assets/byte-offset-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Finding base 14 of <code>chr1</code>. The sum uses only numbers from the <code>.fai</code> row, so the cost is the same for the first base and the last.</sub></p>

Written out, base $`p`$ of a record whose first base is at byte $`f`$, with $`b`$ bases and $`w`$ bytes on each line, is at:

```math
f + \left\lfloor \frac{p - 1}{b} \right\rfloor w + (p - 1) \bmod b
```

Reading seven bytes from there gives the bases `get` gives:

```console
$ tail -c +36 example.fa | head -c 7
CTTAAGG
$ echo
$ z-fasta index example.fa
wrote example.fa.zfi (2 sequences)
$ z-fasta get example.fa chr1:14-20
>chr1:14-20
CTTAAGG
```

## When the lines are uneven

The sum works because every line has the same width. In this file they differ, so no single pair of line numbers fits, and `--emit-fai` refuses to write a row that would send a reader to the wrong base:

<!-- file: uneven.fa -->
```text
>chr1 uneven lines
ACGTAC
GTACGTACGT
ACG
```

```console
$ z-fasta index --emit-fai uneven.fa
error [index.nonuniform_fai] index: "uneven.fa" offset=0 record=1: Record has a nonuniform layout that FAI cannot represent. reason=wider_line expected=line_bases=6 line_bytes=7 observed=line_bases=10 line_bytes=11
hint: Use ZFI for sequence layout that FAI cannot represent.
$ echo $?
1
```

z-fasta's own format, `.zfi`, keeps a side table for such a record, with one row for each run of equal lines, and looks the base up in it:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/side-table-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/side-table-light.png">
    <img alt="Three lines of 6, 10, and 3 bases starting at bytes 19, 26, and 37. Beside them, the side table lists for each line its first base, 1, 7, and 17, its byte, and its number of bases. The second row is highlighted because base 9 falls in bases 7 to 16, so the base is at byte 28." src="assets/side-table-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> The side table for <code>uneven.fa</code>, whose three lines all differ, so each has a row. Base 9 is found by searching the first column, so even a record of a million lines takes about twenty steps.</sub></p>

```console
$ z-fasta index uneven.fa
wrote uneven.fa.zfi (1 sequence)
$ z-fasta get uneven.fa chr1:9-12
>chr1:9-12
ACGT
```

Uniform records in the same file still use the sum. Only the uneven ones carry a table.

## What a `.zfi` holds

- the size and modification time of the FASTA it was made from
- 16 bytes for each record: where its header is, how many bases it has, and its line shape
- a table that leads from a name to the first record with that name, about 5 bytes per record
- a side table for each uneven record: 16 bytes, and 24 more for each run of equal lines
- how often each letter occurs in the whole file, and how many are lower case: 8 bytes per letter
- for a file of nucleotides, where each run of `N` is: 16 bytes per run

It does not hold the names. The table says which record should have the name you ask for, and z-fasta reads that record's header in the FASTA to be sure. If another header is there, the index belongs to another version of the file, and the command stops with `pair.header_mismatch`.

`get` reads only the parts that lead to the records you ask for, so opening the index of a large assembly costs about as much as opening a small one. Every part carries a check number, and a part with a changed byte stops the command that reads it with `index.checksum_mismatch`, before it can point at a wrong base. [`stats`](Statistics) needs the lengths and the letters, and reads no sequence at all. The layout is little-endian and carries a version number, and a version this z-fasta does not know is refused with `index.unsupported_version` instead of guessed at. Rebuilding with `z-fasta index` is the fix.

## Which index is used

`get` and `validate --index` look beside the FASTA:

```mermaid
flowchart LR
    A["is there a<br/>genome.fa.zfi?"] -->|yes| B["sound, and made<br/>from this FASTA?"]
    A -->|no| C["is there a<br/>genome.fa.fai?"]
    B -->|yes| D([use the .zfi])
    B -->|no| E([stop with an error])
    C -->|no| E
    C -->|yes| F["sound, and not older<br/>than the FASTA?"]
    F -->|no| E
    F -->|yes| G([use the .fai])
    classDef stop fill:#f7a41d,stroke:#f7a41d,color:#1f2328
    class E stop
```

<p align="center"><sub><b>Figure 3.</b> A <code>.zfi</code> that is present is always the one used. There is no arrow from a bad <code>.zfi</code> to the <code>.fai</code>.</sub></p>

`stats` uses a `.zfi` by the same rule. Without one it reads the whole FASTA instead of stopping, since a `.fai` has no letters to count ([Statistics](Statistics#without-an-index)).

The arrow that is missing is missing on purpose. If z-fasta quietly fell back to an older `.fai`, a damaged index would go unnoticed. It stops instead, even with a good `.fai` right there:

```console
$ z-fasta index --emit-fai example.fa > example.fa.fai
$ echo damaged > example.fa.zfi
$ z-fasta get example.fa chr1:1-4
error [index.invalid_magic] get: "example.fa.zfi" offset=0: Index signature does not match the expected magic. expected_magic="ZFI\x03" actual="dama"
hint: If this is the right FASTA, make its index again with: z-fasta index example.fa
$ rm example.fa.zfi
$ z-fasta get example.fa chr1:1-4
>chr1:1-4
ACGT
```

## Stale indexes

An index describes the file as it was. After an edit, its byte numbers point at the wrong bases, so each format checks what it can:

- **`.zfi`** stores the FASTA's size and modification time, and both must still match.
- **`.fai`** stores neither. The best z-fasta can do is refuse a `.fai` that is older than the FASTA.

```console
$ z-fasta index example.fa
wrote example.fa.zfi (2 sequences)
$ echo ACGT >> example.fa
$ z-fasta get example.fa chr2
error [index.source_size_mismatch] get: "example.fa.zfi" offset=8: Index source size differs from the FASTA size. stored_bytes=71 actual_bytes=76
hint: If this is the right FASTA, make its index again with: z-fasta index example.fa
```

Neither check reads the sequence, so an edit that keeps both the size and the modification time can go unseen. Rebuild the index after any change made in place, or compare the whole file with [`validate --index`](Indexing#check-an-index-against-its-fasta).

A FASTA dated in the future is a special case: no `.fai` written today can be newer than it. A `.zfi` works, because its own date does not matter.

> [!WARNING]
> z-fasta can read an index through a memory map. If another program shortens the file at that moment, the process ends with `SIGBUS`. Replace an index by writing a new file and renaming it over the old one, as `z-fasta index` does.

## Which to make

My recommendation is simple: use `.zfi` for z-fasta, and add a `.fai` when another tool needs one. They can sit side by side, and each reader takes its own.

## Related pages

- [Indexing](Indexing): making either index, and what `index` does with a file it cannot describe.
- [FASTA records](FASTA-Records#lines): what makes a record uniform.
- [Performance and correctness](Performance-and-Correctness): what the lookups cost on real genomes.
