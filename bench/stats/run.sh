#!/usr/bin/env bash
# Benchmark: statistics of a FASTA file.
source "$(dirname -- "$0")/../lib/bench.sh"

job "statistics of a FASTA file"

lane z-fasta subject
lane z-fasta-zfi subject "z-fasta with its own index beside the FASTA, which it answers from"
lane z-fasta-fai subject "z-fasta with only a \`.fai\` beside the FASTA, which holds the lengths and not the letters"
lane noodles complete "noodles-fasta reads the records, each one whole; the counting is this repository's, since the library has no such report"
lane rust-bio complete "rust-bio reads the records, each one whole; the counting is this repository's, since the library has no such report"
lane seqkit partial "\`stats -a\`: lengths and GC, no base counts; its GC is a share of all symbols, N included, where the others leave out what is not a known base"
lane seqtk partial "\`comp\`: a row of base counts for each record; the totals checked here are the sums of its rows"

family full "the statistics of one file"
command z-fasta "{bin} stats {link}" stdout=.txt
command z-fasta-zfi "{bin} stats {zfi}"
command z-fasta-fai "{bin} stats {in}"
command noodles "{bin} stats {in}"
command rust-bio "{bin} stats {in}"
command seqkit "{bin} stats -a -T -j 1 {in}"
command seqtk "{bin} comp {in}"
input "$REAL_SOURCES"
input "$SIZE_SWEEP"
input records-1k,records-10k,records-100k,records-1m

family uneven "a file with uneven lines"
command z-fasta "{bin} stats {link}" stdout=.txt
command z-fasta-zfi "{bin} stats {zfi}"
command noodles "{bin} stats {in}"
command rust-bio "{bin} stats {in}"
command seqkit "{bin} stats -a -T -j 1 {in}"
command seqtk "{bin} comp {in}"
input uneven

PYTHON="$REPO/tools/venv/bin/python"
facts_of() { printf '%s/facts/%s\n' "$DATA" "${1#"$BENCH"/}.facts"; } # fasta
# The indexes, and the counted statistics, which fact reads as the last path.
case_paths() { printf '%s%s %s.zfi %s\n' "$2" "$([[ ! -f "$2.fai" ]] || echo " $2.fai")" "$(zfi_link "$2")" "$(facts_of "$2")"; } # family fasta
feature_prepare() {
    local src fasta facts key
    for src in $(tr ' ' '\n' <<<"${FAM_INPUTS[*]}" | sort -u); do
        fasta="$(fasta_of "$src")"
        facts="$(facts_of "$fasta")" key="$(fileid "$fasta") $(cksum <"$BENCH/lib/facts.py")"
        if [[ "$(cat "$facts.key" 2>/dev/null)" != "$key" ]]; then
            mkdir -p -- "$(dirname -- "$facts")"
            "$PYTHON" -I "$BENCH/lib/facts.py" "$fasta" >"$facts.part"
            if cmp -s -- "$facts.part" "$facts"; then rm -- "$facts.part"; else mv -- "$facts.part" "$facts"; fi
            printf '%s\n' "$key" >"$facts.key"
        fi
        printf '%s\n' "$fasta"
    done | make_zfi
    make_stats_edges
}
fact() {
    local tool="$LANE" facts="${IN##* }"
    if [[ "$RC" != 0 ]]; then cat >/dev/null; reject_code; return; fi
    [[ -z "$LINK" ]] || exec <"$LINK.txt"
    [[ "$tool" != z-fasta* ]] || tool=z-fasta
    if [[ "$EXPECTED" == reject ]]; then
        if [[ -f "$facts" ]]; then "$PYTHON" -I "$BENCH/lib/facts.py" --check "$facts" "$tool" | sed '1s/^accept$/right anyway/'; else cat >/dev/null; echo accept; fi
        return
    fi
    if [[ "$EXPECTED" == policy ]]; then
        case "$tool" in
            seqkit) awk -F'\t' 'NR == 2 { print $4, $5 }' ;;
            seqtk) awk -F'\t' '{ n++; b += $2 } END { print n + 0, b + 0 }' ;;
            *) awk '{ sub(/:$/, "", $1); v[$1] = $2 } END { print v["records"] + v["indexed_records"], v["total_symbols"] + 0 }' ;;
        esac | awk '{ printf "%d record%s, %d bp\n", $1, ($1 == 1 ? "" : "s"), $2 }'
        return
    fi
    "$PYTHON" -I "$BENCH/lib/facts.py" --check "$facts" "$tool"
}

# --- edge cases ---------------------------------------------------------------
STATS_EDGES="$CACHE/edges/stats"
edge_rows() {
    cat <<'ROWS'
dna	accept	>a\nACGTACGTGG\n>b\nTTGA\n	two DNA records
rna	accept	>a\nACGUACGUGG\n>b\nUUGA\n	RNA
protein	accept	>p\nMKVLLAGHWY\n>q\nMSTNPKPQRK\n	protein
lower	accept	>a\nACGTacgtnnGG\n	lowercase bases and `n`
iupac	accept	>a\nACGTRYSWKMACGTACGT\n	IUPAC codes
crlf	accept	>a\r\nACGTACGT\r\nGG\r\n	CRLF line endings
nofinal	accept	>a\nACGTACGT\nGGA	no final newline
ties	accept	>a\nACGT\n>b\nTTTT\n>c\nGG\n>d\nCA\n	records of equal length
gconly	accept	>a\nATATATAT\n	no G or C, so no GC skew
uneven	accept	>a\nACGT\nACGTACGT\nAC\n	uneven lines
gapsym	policy	>a\nACGT--ACGT*\n	gaps and a stop in DNA
dupname	policy	>a\nACGT\n>a\nGG\n	the same name twice
emptyrec	policy	>a\n>b\nACGT\n	an empty record before a full one
trailsp	policy	>a\nACGT  \nACGT\n	spaces at line ends
nohead	reject	ACGT\n>a\nACGT\n	sequence before the first header
notfasta	reject	hello, world\n	not a FASTA file
stale	reject	>a\nACGT\n>b\nGG\n	an index older than the FASTA
ROWS
}
edge_codes() {
    cat <<'CODES'
nohead	index.initial_header_required
notfasta	index.initial_header_required
z-fasta-zfi:stale	index.source_size_mismatch
z-fasta-fai:stale	index.older_than_source
CODES
}
edge_list() { edge_rows | awk -F'\t' -v OFS='\t' '{ print $1, $2, $4 }'; }
make_stats_edges() {
    local key e="$STATS_EDGES" name expected text lane
    key="$({ declare -f make_stats_edges edge_rows; cksum <"$BENCH/lib/facts.py"; zfasta_id; } | cksum)"
    [[ "$(cat "$e/edges.key" 2>/dev/null)" != "$key" ]] || return 0
    mkdir -p -- "$e"
    rm -f -- "$e/edges.key"
    while IFS=$'\t' read -r name expected text _; do
        printf "$text" >"$e/$name.fa"
        rm -f -- "$e/$name.fa.fai" "$e/$name.facts" "$(zfi_link "$e/$name.fa").key"
        OUT="$e/$name.fa.fai" awk -f "$BENCH/lib/corpus/fai.awk" <"$e/$name.fa" >/dev/null 2>&1 || rm -f -- "$e/$name.fa.fai"
        [[ "$expected" != accept ]] || "$PYTHON" -I "$BENCH/lib/facts.py" "$e/$name.fa" >"$e/$name.facts" || die "no statistics of edge case $name"
        # A file z-fasta refuses to index leaves no .zfi, and stats then refuses too.
        printf '%s\n' "$e/$name.fa" | (make_zfi) 2>/dev/null || true
    done < <(edge_rows)
    # The stale file gains a line after its indexes were made; a tool that reads only the FASTA is still right.
    touch -d '1 hour ago' -- "$e/stale.fa.fai"
    printf 'TTT\n' >>"$e/stale.fa"
    # Its statistics come from a copy with no index beside it, which facts.py would read.
    cp -- "$e/stale.fa" "$e/bare.fa"
    "$PYTHON" -I "$BENCH/lib/facts.py" "$e/bare.fa" >"$e/stale.facts"
    rm -- "$e/bare.fa"
    printf '%s\n' "$key" >"$e/edges.key"
}
edge_case() { # lane edge
    EDGE_FAM=full EDGE_PATHS="$STATS_EDGES/$2.fa $STATS_EDGES/$2.facts"
    # Without a .fai there is nothing for this lane to read.
    [[ "$1" != z-fasta-fai || -f "$STATS_EDGES/$2.fa.fai" || "$2" == nohead || "$2" == notfasta ]] || EDGE_FAM=""
}

# --- options ------------------------------------------------------------------
# z-fasta alone: a genome size, the assembly view, and every form of the report
# on each real file (bench/lib/assembly.py).
option_jobs() { tr , '\n' <<<"$REAL_SOURCES"; }
option_one() { # source
    local fasta="$(fasta_of "$1")" rc=0
    python3 -I "$BENCH/lib/assembly.py" "$ZFASTA" "$fasta" "$(zfi_link "$fasta")" | sed "s/^/$1\t/" || rc=$?
    ((rc <= 1))
}
memory_jobs() { printf '%s\n' 'stats without an index|none|stats' 'stats from a .zfi|zfi|stats' 'stats with a .fai|fai|stats' \
    'contigs without an index|none|stats --assembly' 'contigs from a .zfi|zfi|stats --assembly'; }
feature_check() {
    memory_stays_level
    cached_step options "$(zfasta_id; cksum <"$BENCH/lib/assembly.py")" option_jobs option_one
    ! grep 'wrong: ' "$RESULTS/options.tsv" >&2 || die 'an option of z-fasta stats gave another answer'
}

# --- report -------------------------------------------------------------------
# From its own index z-fasta reads no sequence, which is another job than the one compared here.
figure isocost isocost "Time against memory, relative to z-fasta" "full/The full report/z-fasta-zfi"
figure files files "Statistics of each real file" "full"
figure sweep size "Statistics, by the size of the file" "full/bytes/size-1m+size-10m+size-100m+size-1g"
figure sweep records "Statistics, by the number of records in the file" "full/records/size-100m+records-1k+records-10k+records-100k+records-1m"
figure edges edges "What each tool does with awkward files" "-"

feature_readme() {
    local name
    readme_head "Statistics" "\`z-fasta stats\` against $((${#LANES[@]} - 3)) other tools that summarize a FASTA."
    cat <<MD
A report on a FASTA has two halves: the lengths, with everything made from them such as N50, and the composition, for which every base has to be read and counted once. So the time follows the size of the file. A median needs every length, which costs most tools memory for each record; z-fasta counts equal lengths instead of keeping them. The comparison is on files without an index, which every tool here reads from start to end. A \`.zfi\` holds both halves already, and z-fasta answers from it without reading a base.

## Findings

- **A genome:** the full report on 3.1 billion bases takes $(rep value full human-genome z-fasta time). The fastest other tool with the same fields is $(rep lead full human-genome), and SeqKit, with fewer, takes $(rep value full human-genome seqkit time).
- **Many records:** Swiss-Prot, 575,748 proteins, takes $(rep value full swissprot z-fasta time); the fastest full report by another tool is $(rep lead full swissprot).
- **Memory:** $(rep range full z-fasta memory real) on the real files and $(rep value full records-1m z-fasta memory) with 1,000,000 records. Neither the bases nor the records make it grow.
- **With an index:** a \`.zfi\` answers for the genome in $(rep value full human-genome z-fasta-zfi time) and for Swiss-Prot in $(rep value full swissprot z-fasta-zfi time). A \`.fai\` holds no letters, so the genome still takes $(rep value full human-genome z-fasta-fai time).

$(picture isocost "Time and peak memory of each tool relative to z-fasta")
## What each tool reports

A field counts only when it was in the report and right.

$(rep fields human-transcripts human-proteome)

MD
    for name in "${LANES[@]}"; do [[ -z "${LANE_NOTE[$name]}" ]] || printf -- '- `%s %s`: *%s*\n' "${TOOL_LABEL[$name]}" "$(version_of "$name")" "${LANE_NOTE[$name]}"; done
    printf '\n'
    readme_right "Every field is compared with a separate count over the file's text that uses no index and none of these tools. A number a tool rounds may differ by half its last digit."
    cat <<MD
## The real files

$(picture files "Time and memory of the statistics of each real file")
$(rep times full)

$(more full scan)

## What a tool pays for

First the size of the file, always with 100 records in it:

$(picture size "Time and peak memory as the file grows from 1 MiB to 1 GiB")
Then the number of records, always in 100 MiB:

$(picture records "Time and peak memory as the number of records grows from 100 to 1,000,000")
## With an index

$(rep formats full)

## Where z-fasta is not ahead

$(rep behind full uneven)

MD
    readme_repro
}

bench_main "$@"
