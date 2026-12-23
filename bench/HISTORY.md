<!-- markdownlint-disable MD033 MD041 -->

# Measurements of earlier versions

What was measured for each release, as it was written then. Peak RSS here is never below the runner's own footprint, about 3.5 MiB.

## v0.3.5 measurements

The refresh compares matched z-fasta commands with the v0.3.4 runs from 2026-10-07 on the same host. A wall-time increase is flagged when it exceeds both 10% and 1 ms; an RSS increase is flagged when it exceeds both 10% and 1 MiB. Peer commands also moved by up to a few percent between the two sessions, so small differences do not isolate code changes.

The checks cover 30 index, 118 GET, and 28 stats measurements for z-fasta. 26 wall-time increases and one RSS increase cross the thresholds:

- **Index:** 15 of 30 cases, from 10% to 40% slower, with peak RSS within 0.4 MiB. Human genome `.fai` takes 382.4 ms (previously 321.2 ms); the 1,000,000-sequence scaling input takes 445.8 ms (previously 317.5 ms). 0.3.5 adds coded diagnostics to indexing and validates whitespace before accepting fixed-width records; this run does not attribute the increase to either change.
- **GET:** ten transcriptome `.zfi` cases take 1.2 to 1.9 ms longer, such as the 1 kbp region at 8.2 ms (previously 6.3 ms), plus one genome `.fai` batch of 10,000 BED rows at 18.8 ms (previously 16.8 ms). Genome and proteome positional GET stay within the thresholds.
- **Stats:** the 500,000-sequence `.fai` scaling input uses 39.0 MiB (previously 35.0 MiB). Stats times stay within the thresholds.

Transcriptome `.fai` stats uses less memory: 20.2 MiB, down from 23.7 MiB. Index, GET, and stats remain faster than every reported peer on all three real datasets.

## v0.4.0 baseline

The baseline runs are index `20261013_094246`, GET `20261013_101405`, stats `20261013_102006`, and validate `20261013_103504`, each with five measured samples, three warmups, and a 5,000 ms budget, on the same host as the v0.3.5 runs. The host was busier (load average about 23 on 32 cores), and load differs between sessions, so wall time is compared only inside one zebrac batch. Across sessions, instruction counts are compared instead: they do not depend on load.

- **Against v0.3.5, by instructions:** every index, GET, and stats workload is within 3%. Wall times on short runs differ by up to tens of percent between the sessions, with cycles moving the same way and instructions not, which is host contention rather than code.
- **Against peers in the same batch:** z-fasta is fastest in every index, GET, stats, and validate workload; on the 1 MB `.fai` scaling input it ties with noodles.
- **Against v0.3.4 in one batch** (the tip twice as an A/A control, then v0.3.4; 15 samples; unpinned, since pinning to one busy core spread the A/A control by 16%): the genome indexes 2% to 4% faster. The 1,000,000-sequence input is slower: `.fai` 482.8 ms against 444.6 ms (+8.6%, instructions +28%) and `.zfi` 472.9 ms against 404.7 ms (+16.8%, instructions +32%). Per symbol, the added instructions are per-line whitespace counting (+160 M), the scan loop (+195 M), catalog appends (+65 M), the duplicate check (+55 M), and the dense-line check (+35 M).
- **Positional GET through `.zfi` on the transcriptome:** 6.9 ms against 5.3 ms for v0.3.4, with 58% more instructions, from checking the whole index when it loads; peak RSS is 164 KiB higher. Through `.fai` it takes 27 ms, parsing the 34.5 MB index for one lookup.
- **Transcriptome stats through `.zfi`:** 398.7 ms against 391.8 ms for v0.3.4 (+1.8%).
- **Genome stats:** 14.9 billion instructions, 99.6% of them in per-byte composition counting, at 1.57 instructions per cycle.
- **`RecordReader` on the genome:** 853 ms, 2.46 times `index --emit-fai` and 3.3 times a plain read of the file; its storage holds the largest record (238 MiB).
- **Process start:** `--version` takes 0.58 ms and 1.05 million instructions, as in v0.3.4 and v0.3.5.

Peak live heap, from a counting allocator around each command's allocator (mapped indexes, runtime I/O buffers, and stack arrays are not heap); every command frees everything it allocates:

| Command                  |    Genome | Transcriptome |  Proteome |
| ------------------------ | --------: | ------------: | --------: |
| `index`                  |   837 KiB |     5,346 KiB | 1,542 KiB |
| `index --emit-fai`       |   835 KiB |     5,346 KiB |   800 KiB |
| `get` (1 region)         |     324 B |         324 B |     324 B |
| `get --bed` (1,000 rows) |   353 KiB |     1,025 KiB |   623 KiB |
| `stats`                  |   1.5 KiB |     1,985 KiB |   161 KiB |
| `validate`               | 1,114 KiB |     5,625 KiB | 1,400 KiB |
| `validate --index`       | 1,307 KiB |     5,818 KiB | 1,592 KiB |

Peak stack, from Valgrind Massif on the stripped binary (it samples, so it is not a proven maximum); most of it is fixed read buffers declared on the stack:

| Command                  |    Genome |  Proteome |
| ------------------------ | --------: | --------: |
| `index`                  | 878,016 B | 557,792 B |
| `index --emit-fai`       | 817,968 B | 555,024 B |
| `get` (1 region)         | 569,616 B | 569,616 B |
| `get --bed` (1,000 rows) | 657,296 B | 657,296 B |
| `stats`                  | 490,432 B | 490,432 B |
| `validate`               | 162,352 B | 162,352 B |
| `validate --index`       | 310,128 B | 310,128 B |

`stats` uses 10,192 bytes more stack than v0.3.4 (480,240 B) and 1,936 bytes more than v0.3.5 (488,496 B).

Stripped ReleaseFast binary bytes, attributed by building with one command's entry point unreachable; "shared" is code that two or more commands use, and "base" is the CLI, diagnostics, reporting, and runtime:

| Part            |  v0.3.5 |  v0.4.0 |   Change |
| --------------- | ------: | ------: | -------: |
| `validate` only |  54,240 | 128,192 |  +73,952 |
| `index` only    |  98,512 |  94,784 |   -3,728 |
| `get` only      |  72,624 |  71,552 |   -1,072 |
| `stats` only    |  75,488 |  75,648 |     +160 |
| shared          |  68,272 |  86,288 |  +18,016 |
| base            | 451,480 | 469,208 |  +17,728 |
| total           | 820,616 | 925,672 | +105,056 |

The binary is 12.8% larger than v0.3.5 and within the 1 MiB release limit. The validate rewrite accounts for 70% of the growth; the code `index` and `validate` now share in `fasta.zig` counts as shared.

## v0.4.0 measurements

The release runs are index `20261015_121432`, GET `20261015_124422`, stats `20261015_124934`, and validate `20261015_130219`: source `faf505d`, the stripped 924,808-byte ReleaseFast binary, five measured samples after three warmups, and a 5,000 ms budget, on the same host as the v0.3.5 runs (load average about 4 to 5 on 32 cores). The manifests mark the checkout dirty because documentation was being edited; no source or build file differed from `faf505d`, and the binary's hash was checked after every suite. Correctness: GET 483, stats 66, and validate 81 checks passed; index matched the peers on 24 edge cases, with the expected review of binary input, which z-fasta rejects, and every messy layout passed through `.zfi`.

- **Against the v0.3.5 reports:**
  - Index: human genome `.fai` 327.9 ms (382.4 ms); 1,000,000 fixed sequences 253.4 ms and 3.6 MiB (445.8 ms and 19.2 MiB).
  - GET on the transcriptome: one 1 kbp region 2.2 ms and 3.8 MiB through `.zfi` (8.2 ms and 22.5 MiB), 11.1 ms through `.fai` (28.3 ms); 1,000 regions 11.9 ms (38.8 ms).
  - Stats: human genome 0.413 s (2.840 s); transcriptome through `.zfi` 88.9 ms and 3.6 MiB (396 ms and 12.5 MiB).
- **Against peers in the same batch:** z-fasta is fastest in every index, GET, stats, and validate workload in which a peer completes. On the four messy index layouts every peer exits nonzero, except one that indexes `mixed_crlf` in 26.1 ms against 19.0 ms.
- **Against v0.3.4 and v0.3.5 in one batch** ([#34](https://github.com/eneskemalergin/z-fasta/issues/34)): the three versions were built stripped at their tags and timed interleaved by zebrac, 10 samples after three warmups, each indexing its own symlink to the same input. Medians in milliseconds; peak RSS stayed within 0.1 MiB except the transcriptome, where 0.4.0 uses 3.7 MiB against 5.8 MiB for v0.3.4:

| Input                | v0.3.4 | v0.3.5 | v0.4.0 |
| -------------------- | -----: | -----: | -----: |
| Genome `.fai`        |  353.1 |  356.5 |  326.5 |
| Genome `.zfi`        |  351.3 |  361.0 |  326.3 |
| Transcriptome `.fai` |  143.3 |  156.9 |  123.1 |
| Transcriptome `.zfi` |  177.0 |  194.8 |  168.6 |
| Proteome `.fai`      |    8.3 |    9.3 |    7.1 |
| Proteome `.zfi`      |   11.0 |   11.4 |   11.0 |

- `.zfi` sizes, version 2 against v0.3.5's version 1: genome 7,397 bytes (9,529), transcriptome 36,477,118 (39,271,886), proteome 1,030,891 (1,258,059), name table included.
- The stripped binary is 924,808 bytes, 12.7% over v0.3.5 built the same way (820,616); see the attribution under v0.4.0 baseline and [#37](https://github.com/eneskemalergin/z-fasta/issues/37).

## v0.4.1 measurements

The release runs are index `20261122_081415`, GET `20261122_084205`, stats `20261122_084711`, and validate `20261122_085834`: source `6817fdb`, the stripped 933,608-byte ReleaseFast binary, five measured samples after three warmups, and a 5,000 ms budget, on the same host as the v0.4.0 runs. The peers are at their latest releases (`tools/versions.sh`; see [Binary sizes](#binary-sizes)). The manifests mark the checkout dirty because the regenerated figures and one CHANGELOG line were not yet committed; no source or build file differed from `6817fdb`. Correctness: GET 483, stats 66, and validate 81 checks passed; index matched samtools on 19 FAI parity cases, with the expected review of binary input, which z-fasta rejects, and every messy layout passed through `.zfi`.

- **Against the v0.4.0 reports:**
  - Index: human genome `.fai` 301.9 ms (327.9 ms); transcriptome `.fai` 122.3 ms (125.2 ms).
  - GET on the transcriptome: one 1 kbp region 2.4 ms through `.zfi` (2.2 ms) and 9.5 ms through `.fai` (11.1 ms).
  - Stats: human genome 0.421 s (0.413 s); proteome 10.5 ms (10.4 ms).
- **Transcriptome stats:** the suite measured 131.5 ms through `.zfi` and 170.0 ms through `.fai`, against 88.9 ms and 107.0 ms for v0.4.0. In the same section noodles went from 1.125 s to 1.554 s and rust-bio did not move, which points to host load during that section. v0.4.0 and v0.4.1, built stripped and timed together in one zebrac batch on the same `.zfi` (56 samples each after three warmups), take 89.0 ms and 89.7 ms, with 644 million and 645 million instructions and identical output.
- **Against peers in the same batch:** z-fasta is fastest in every index, GET, stats, and validate workload in which a peer completes; on the 1 MiB index scaling input it ties with noodles (3.6 ms against 3.5 ms).

### Binary sizes

These sizes describe the Linux x86_64 tool bundle used for the 0.4.1 reports. Compiler versions, link mode, debug information, stripping, and dependency versions all change the sizes. Every compiled executable in this historical table was stripped. The table compares that build bundle; it does not rank the projects.

| Command     | Version              |      Bytes |
| ----------- | -------------------- | ---------: |
| `z-fasta`   | 0.4.1                |    933,608 |
| `noodles`   | noodles-fasta 0.69.0 |    450,192 |
| `rustbio`   | rust-bio 4.2.2       |    482,728 |
| `samtools`  | 1.25                 |    881,520 |
| `bedtools`  | 2.31.1               |  2,098,216 |
| `seqkit`    | 2.14.0               | 20,476,064 |
| `seqtk`     | 1.5-r133             |     77,600 |
| `fastahack` | 1.0.0                |     89,664 |
| `zebrac`    | 0.6.2                |    588,584 |

- `z-fasta` is the Zig `ReleaseFast` build, stripped; `noodles` and `rustbio` are the local wrappers; `samtools` is built with HTSlib 1.25; `seqkit` is the upstream Linux amd64 release binary; `zebrac` is a static stripped binary.
- `faidx` (pyfaidx 0.9.2.3) has no binary size: `tools/bin/faidx` is a 17-byte symlink into `tools/venv`, and the actual command is a Python entry point with its environment and installed package outside that link.

## v0.4.3 measurements

[The pages of that release](https://github.com/eneskemalergin/z-fasta/tree/v0.4.3/bench) have every number, for every tool. They call the program 0.4.2, but it was built from the code of 0.4.3. Time and memory are of the tool alone from here on, while the sections above include the runner, so the two do not compare.

| File              | `index --emit-fai` |  `index` | `get`, `.zfi` | `get`, `.fai` | `stats`, `.zfi` | `stats`, `.fai` | `validate` |
| ----------------- | -----------------: | -------: | ------------: | ------------: | --------------: | --------------: | ---------: |
| Human genome      |             302 ms |   296 ms |        0.5 ms |        0.5 ms |          451 ms |          423 ms |     362 ms |
| Human transcripts |             127 ms |   178 ms |        0.4 ms |        5.3 ms |          103 ms |          116 ms |     140 ms |
| Human proteome    |             6.2 ms |   6.7 ms |        0.5 ms |        0.7 ms |          9.2 ms |         10.1 ms |     9.5 ms |
| Swiss-Prot        |             137 ms |   136 ms |        0.5 ms |        5.2 ms |          174 ms |          207 ms |     211 ms |

- `get` fetches one region of 50 bases.
- **Peak memory** on these files: 0.8 MiB for `index --emit-fai`, up to 3.8 for `index`, 0.6 for `get`, up to 3.1 for `stats`, and up to 10.6 for `validate`.
- The binary has 927,880 bytes.
