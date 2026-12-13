# Statistics

`stats` answers what an assembly or a proteome looks like as a whole: how many sequences, how long, how evenly spread, and made of what. A `.zfi` already holds the lengths and the letter counts, so the report takes milliseconds, whatever the size of the genome. With a `.fai`, which holds only the lengths, or without any index, `stats` reads every base once.

<!-- file: contigs.fa -->
```text
>ctg1
ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
>ctg2
GGCCATATGGCCATATGGCCATATG
>ctg3
ACGTNNNACGTacgt
>ctg4
TTTTCCCCGGGG
>ctg5
ATATA
>ctg6
GCG
```

```console
$ z-fasta index contigs.fa
wrote contigs.fa.zfi (6 sequences)
$ z-fasta stats contigs.fa
File:
  path: contigs.fa
  index: contigs.fa.zfi
  size_bytes: 142

Lengths:
  records: 6
  total_symbols: 100
  shortest_length: 3
  shortest_name: ctg6
  longest_length: 40
  longest_name: ctg1
  mean: 16
  q1: 5
  median: 13
  q3: 25
  range: 37

Nx:
  n50: 25
  l50: 2
  n90: 12
  l90: 4
  aun: 26.28

Composition:
  type: nucleotide_t
  percent_denominator: total_symbols
  a: 22 22.00%
  c: 24 24.00%
  g: 26 26.00%
  t: 25 25.00%
  u: 0 0.00%
  n: 3 3.00%
  iupac_ambiguous: 0 0.00%
  gap: 0 0.00%
  stop: 0 0.00%
  invalid: 0 0.00%
  gc: 51.55%
  gc_skew: 0.040
  lowercase: 4 4.00%
```

[Which records count](#which-records-count) | [Lengths](#lengths) | [N50 and its relatives](#n50-and-its-relatives) | [Composition](#composition) | [Without an index](#without-an-index) | [Using the report](#using-the-report)

## Which records count

`stats` describes every record with bases, including records that repeat a name. A `.fai` made by samtools leaves the repeats out, and so does the report made from it, until there is a `.zfi`. Records without bases are in neither, and [`validate`](Validation-and-Repair) is the command that counts those.

## Lengths

The mean is rounded down to a whole number, and so is a median that falls between two lengths. `q1` and `q3` are the medians of the shorter and the longer half; with an odd number of records, the middle one belongs to neither half. When two records tie for shortest or longest, the first one is named.

## N50 and its relatives

A mean says little about an assembly, because thousands of small fragments drag it down. N50 asks a better question: put the contigs end to end, longest first, and see which one you are standing in at the halfway point.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/nx-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/nx-light.png">
    <img alt="Six contigs laid end to end, longest first: 40, 25, 15, 12, 5, and 3 bases, 100 in all. The 50 percent mark falls in the second contig, so N50 is 25 and L50 is 2. The 90 percent mark falls in the fourth, so N90 is 12 and L90 is 4." src="assets/nx-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> The contigs of <code>contigs.fa</code>. N50 is the length of the contig at the halfway mark, and L50 its place in the line. N90 and L90 are the same at 90 percent.</sub></p>

N50 jumps when one contig crosses the mark. `aun` does not: it averages over every point along the line, so it moves smoothly with every change. It is the area under the whole Nx curve:

```math
\mathrm{auN} = \frac{\sum_i \ell_i^2}{\sum_i \ell_i} = \frac{40^2 + 25^2 + 15^2 + 12^2 + 5^2 + 3^2}{100} = 26.28
```

## Composition

The `type` line comes first, because it decides what follows. It is worked out from every symbol except gaps and stops, by the [90 percent rule](FASTA-Records#nucleotide-or-protein). For nucleotide sequence it also says which of `T` and `U` occur: `nucleotide_t`, `nucleotide_u`, `nucleotide_mixed_tu`, or plain `nucleotide` when neither does.

- Counts ignore case. `lowercase` counts the soft-masked symbols among them.
- Each percentage is a share of all symbols.
- `gc` is a share of A, C, G, T, and U only, so runs of `N` do not dilute it. `ctg3` holds three N, and the report above counts them under `n`.
- `gc_skew` is `(G - C) / (G + C)`.
- `iupac_ambiguous` holds the other nucleotide codes, such as `R` and `Y`. Gaps (`-`) and stops (`*`) have lines of their own, and `invalid` holds everything that is no code at all.

For protein, the report lists the 20 standard residues, then the codes for ambiguous and rare ones, gaps, stops, and invalid symbols:

<!-- file: protein.fa -->
```text
>insulin
MALWMRLLPLLALLALWGPDPAAAFVNQHL
```

```console
$ z-fasta index protein.fa
wrote protein.fa.zfi (1 sequence)
$ z-fasta stats protein.fa | sed -n '/^Composition/,$p'
Composition:
  type: protein
  percent_denominator: total_symbols
  a_alanine: 6 20.00%
  r_arginine: 1 3.33%
  n_asparagine: 1 3.33%
  d_aspartate: 1 3.33%
  c_cysteine: 0 0.00%
  e_glutamate: 0 0.00%
  q_glutamine: 1 3.33%
  g_glycine: 1 3.33%
  h_histidine: 1 3.33%
  i_isoleucine: 0 0.00%
  l_leucine: 9 30.00%
  k_lysine: 0 0.00%
  m_methionine: 2 6.67%
  f_phenylalanine: 1 3.33%
  p_proline: 3 10.00%
  s_serine: 0 0.00%
  t_threonine: 0 0.00%
  w_tryptophan: 2 6.67%
  y_tyrosine: 0 0.00%
  v_valine: 1 3.33%
  b_asx: 0 0.00%
  z_glx: 0 0.00%
  j_xle: 0 0.00%
  x_unknown: 0 0.00%
  u_selenocysteine: 0 0.00%
  o_pyrrolysine: 0 0.00%
  gap: 0 0.00%
  stop: 0 0.00%
  invalid: 0 0.00%
  lowercase: 0 0.00%
```

A file that mixes DNA and protein gets one report for the mixture, which is rarely what you want. Split it first.

## Without an index

A file that has no index is read once, from the first byte to the last, and nothing is written. `index: none` in the report says so. A name of `-` reads standard input, which is the way to a compressed file:

```console
$ gzip -c contigs.fa | zcat | z-fasta stats - | head -8
File:
  path: stdin
  index: none
  size_bytes: 142

Lengths:
  records: 6
  total_symbols: 100
```

It is also the way to a part of a file, because `get` prints FASTA. Names, regions, and BED files all work:

```console
$ z-fasta get contigs.fa ctg1 ctg4 ctg2:1-10 | z-fasta stats - | sed -n '/^Lengths/,/longest_name/p'
Lengths:
  records: 3
  total_symbols: 62
  shortest_length: 10
  shortest_name: ctg2:1-10
  longest_length: 40
  longest_name: ctg1
```

A name that `get` cannot find stops both. In a list of more than 65,536 names, or a BED file of more than 4,096 rows, `get` may have printed some records by then, and `stats` reports on those. `set -o pipefail` in a script makes the whole line fail.

Without an index, `stats` refuses what [`index` refuses](Indexing#damaged-files).

## Using the report

The report is made for reading. Its labels may change between versions, so a script that parses it should pin the version of z-fasta it was written for. For comparing two assemblies by eye, `diff` is enough:

<!-- run: skip needs two assemblies, which the wiki does not ship -->
```console
$ z-fasta stats assembly-a.fa > a.txt
$ z-fasta stats assembly-b.fa > b.txt
$ diff a.txt b.txt
```

Before it prints, `stats` checks that the letters add up to the lengths. If they do not, the index does not fit the file, and it fails instead of reporting numbers that look right. With a `.zfi` the report describes the FASTA as it was indexed, so the rules for [stale indexes](Index-Formats#stale-indexes) hold here too.

## Related pages

- [Indexing](Indexing): makes `stats` answer at once, and the files it refuses.
- [Performance and correctness](Performance-and-Correctness): how long a human genome takes, and what the numbers are checked against.
