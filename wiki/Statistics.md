# Statistics

`stats` answers what an assembly or a proteome looks like as a whole: how many sequences, how long, how evenly spread, and made of what. A `.zfi` already holds the lengths and the letter counts, so the report takes milliseconds, whatever the size of the genome. Without one, `stats` reads every base once.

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

[Which records count](#which-records-count) | [Lengths](#lengths) | [N50 and its relatives](#n50-and-its-relatives) | [Against a genome size](#against-a-genome-size) | [Gaps and contigs](#gaps-and-contigs) | [Composition](#composition) | [Without an index](#without-an-index) | [Several files](#several-files) | [For scripts](#for-scripts) | [When the numbers do not add up](#when-the-numbers-do-not-add-up)

## Which records count

`stats` describes every record with bases, including records that repeat a name. Records without bases are left out, and [`validate`](Validation-and-Repair) is the command that counts those.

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

## Against a genome size

N50 measures an assembly against itself, so one that lacks half of the genome can still have a good N50. `--genome-size N` measures it against the size you expect, in bases. If the genome behind `contigs.fa` had 120:

```console
$ z-fasta stats --genome-size 120 contigs.fa | sed -n '/^Genome size/,$p'
Genome size:
  genome_size: 120
  span_ratio: 0.8333
  ng50: 25
  lg50: 2
  ng90: n/a
  lg90: n/a
  aung: 21.90
```

The halfway point is now at 60 bases, still in the second contig. Ninety percent is at 108, and all six contigs together are 100, so there is no NG90. `aung` is the sum of squares from above, divided by 120.

`span_ratio` is the length of all records over the genome size. It is not completeness: sequence that is in the file twice raises it, and repeats that were collapsed into one lower it. The size is your estimate, and `stats` takes it as it is, for every file on the line.

## Gaps and contigs

An assembler that knows two contigs belong together, but not what lies between them, joins them with a run of N. `--assembly` takes such records apart again: 10 or more N in a row are a gap, and what lies between two gaps is a contig.

<!-- file: scaffolds.fa -->
```text
>scaffold1
ACGTACGTACGTACGTACGTNNNNNNNNNNNN
NNNACGTACGTACGT
>scaffold2
GGCCATATNNGGCCATAT
```

```console
$ z-fasta index scaffolds.fa
wrote scaffolds.fa.zfi (2 sequences)
$ z-fasta stats --assembly scaffolds.fa | sed -n '/^Assembly/,$p'
Assembly:
  gap_min_length: 10
  gaps: 1
  gap_symbols: 15
  contigs: 3
  contig_symbols: 50
  longest_contig: 20
  contig_n50: 18
  contig_l50: 2
  contig_n90: 12
  contig_l90: 3
  contig_aun: 17.36
  records_at_least_1000: 0 0
  records_at_least_5000: 0 0
  records_at_least_10000: 0 0
  records_at_least_25000: 0 0
  records_at_least_50000: 0 0
  contigs_at_least_1000: 0 0
  contigs_at_least_5000: 0 0
  contigs_at_least_10000: 0 0
  contigs_at_least_25000: 0 0
  contigs_at_least_50000: 0 0
```

The 15 N of `scaffold1` run over a line end and are one gap. The two in `scaffold2` are bases that could not be read, and its contig goes on through them. The limit of 10 is the one of [NCBI](https://www.ncbi.nlm.nih.gov/genbank/wgs_gapped/) and of QUAST.

- The `at_least` lines give two numbers: how many records or contigs have that many symbols or more, and how many symbols those hold together.
- With `--genome-size`, the contigs get their own `contig_ng50`, `contig_ng90`, and so on.
- The `n50` further up is that of the records. For a genome built into chromosomes it is higher than the scaffold N50 that NCBI publishes, because a FASTA does not say where one scaffold ends and the next begins.

A `.zfi` knows where the runs of N are, so this takes milliseconds too. Without one, `stats` reads the file once. It does the same for a file with more than 262,144 runs of N, which an index leaves out. A file with anything but nucleotide codes, gaps, and stops in it is refused, because N is asparagine in a protein.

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

A file that has no `.zfi` is read once, from the first byte to the last, and nothing is written. `index: none` in the report says so. A `.fai` beside the file changes nothing: it holds no letters, and one made by samtools leaves out the records that repeat a name. A name of `-` reads standard input, which is the way to a compressed file:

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

A name that `get` cannot find stops both, because `get` checks a list in a file before it prints anything. When the list itself comes from a pipe, and has more than 65,536 names or 7,168 BED rows, `get` may have printed some records by then, and `stats` reports on those. `set -o pipefail` in a script makes the whole line fail.

Without an index, `stats` refuses the damage that [`index` refuses](Indexing#damaged-files). How the lines are broken makes no difference: uneven widths, blank lines, and a line too long for an index are all counted.

## Several files

`stats` takes any number of files and prints one report after another. To put them side by side, `--table` makes one row of each:

```console
$ z-fasta stats --table contigs.fa protein.fa | column -t
path        type          records  total_symbols  shortest_length  mean  longest_length  n50  l50  gc     n
contigs.fa  nucleotide_t  6        100            3                16    40              25   2    51.55  3
protein.fa  protein       1        30             30               30    30              30   1    n/a    n/a
```

The columns are the labels of the report, and `gc` is in percent. `--genome-size` adds `ng50` and `lg50`, and `--assembly` adds `gaps`, `contigs`, `contig_n50`, and `contig_l50`. A tab stands between them, so a spreadsheet opens the output as it is; `column` only lines it up for reading.

Compressed files go in the same way, each through a pipe that bash opens for it. The pipes have no names worth showing, so the order says which file is which:

```console
$ gzip -k contigs.fa protein.fa
$ z-fasta stats --table <(zcat contigs.fa.gz) <(zcat protein.fa.gz) | cut -f 2-4
type	records	total_symbols
nucleotide_t	6	100
protein	1	30
```

A file that `stats` cannot read gets its message on standard error. The others are still answered, and the exit status is 1.

## For scripts

The text report is made for reading, and its labels may change between versions. `--json` prints one object for each file, on a line of its own, with the same sections and the same names:

```console
$ z-fasta stats --json contigs.fa | jq -c '.stats.nx'
{"n50":"25","l50":"2","n90":"12","l90":"4","aun":"26.28"}
$ z-fasta stats --json contigs.fa protein.fa | jq -r '[.stats.file.path.value, .stats.lengths.total_symbols] | @tsv'
contigs.fa	100
protein.fa	30
```

- Every number is a string, and a letter has its count alone, without the percentage.
- An `at_least` line is an object with `count` and `symbols`.
- `index` is `zfi`, or `null` when `stats` read the whole file.
- What the text calls `n/a` is `null`: an NG90 that is not reached, or the `gc` of a sequence of N.

[Error diagnostics](Error-Diagnostics#reading-the-object) describes the object around `stats`, which every command shares.

## When the numbers do not add up

Before it prints, `stats` checks that the letters add up to the lengths. If they do not, the index does not fit the file, and it fails instead of reporting numbers that look right. With a `.zfi` the report describes the FASTA as it was indexed, so the rules for [stale indexes](Index-Formats#stale-indexes) hold here too.

## Related pages

- [Indexing](Indexing): makes `stats` answer at once, and the files it refuses.
- [Performance and correctness](Performance-and-Correctness): how long a human genome takes, and what the numbers are checked against.
