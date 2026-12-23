#!/usr/bin/env bash
# Benchmark: indexing FASTA files.
source "$(dirname -- "$0")/../lib/bench.sh"

job "indexing FASTA files"

lane z-fasta subject
label z-fasta "z-fasta .fai"
lane z-fasta-zfi subject "z-fasta's own format, which its other commands read first"
lane noodles complete
lane samtools complete
lane seqkit complete
lane fastahack partial "does not check that lines are even"
lane pyfaidx partial "does not check that lines are even"

family fai "one index, a \`.fai\` from every tool"
command z-fasta "{bin} index --emit-fai {link}" stdout=.fai
command z-fasta-zfi "{bin} index {link}" outputs=.zfi
command noodles "{bin} index {link}" outputs=.fai
command samtools "{bin} faidx {link}" outputs=.fai
command seqkit "{bin} faidx {link}" outputs=.fai
command fastahack "{bin} -i {link}" outputs=.fai
command pyfaidx "{bin} {link} --no-output" outputs=.fai
input "$REAL_SOURCES"
input "$SIZE_SWEEP"
input records-1k,records-10k,records-100k,records-1m

family uneven "a file with uneven lines, which only a \`.zfi\` can describe"
command z-fasta-zfi "{bin} index {link}" outputs=.zfi
input uneven

# A line's width in bytes decides nothing in a record that has only one line,
# so tools that disagree there are all right.
fai_lines() { awk -F'\t' -v OFS='\t' '{ print $1, $2, $3, $4, ($2 <= $4 ? "-" : $5) }' "$1"; }
fact() {
    if [[ "$RC" != 0 ]]; then reject_code; return; fi
    if [[ "$LANE" == z-fasta-zfi ]]; then
        if [[ "$EXPECTED" == policy ]]; then od -An -tu4 -j4 -N4 "$LINK.zfi" | awk '{ print $1 " record" ($1 == 1 ? "" : "s") }'
        else python3 -I "$BENCH/lib/zfi.py" "$LINK.zfi" "${IN%% *}"; fi
        return
    fi
    if [[ ! -f "$LINK.fai" ]]; then echo "wrong: no index"
    elif [[ "$EXPECTED" == policy ]]; then awk -F'\t' '{ n++; b += $2 } END { printf "%d record%s, %d bp\n", n, (n == 1 ? "" : "s"), b }' "$LINK.fai"
    elif [[ "$EXPECTED" == reject ]]; then echo accept
    elif cmp -s <(fai_lines "$LINK.fai") <(fai_lines "${IN%% *}.fai"); then echo accept
    else { diff <(fai_lines "${IN%% *}.fai") <(fai_lines "$LINK.fai") || true; } | awk '/^>/ { n++ } END { printf "wrong: %d row%s\n", n, (n == 1 ? "" : "s") }'; fi
}

# --- edge cases ---------------------------------------------------------------
EDGES="$CACHE/edges/index"
edge_list() {
    cat <<'TABLE'
lf	accept	two records, LF lines
nofinal	accept	no final newline
crlf	accept	CRLF line endings
lower	accept	lowercase bases and `N`
symbols	accept	`*`, `-`, and `X` in a protein
longline	accept	one 1 MiB sequence line
longname	accept	a 10,000-byte name
pipes	accept	UniProt name with `|`
tabname	accept	tab after the name
utf8	accept	UTF-8 letters in the name
gtdesc	accept	`>` in the description
blankend	accept	blank line between records
blank	reject	blank line inside a record
longer	reject	a line longer than the first
shorter	reject	a short line before the last
mixedeol	reject	CRLF and LF in one record
nohead	reject	sequence before the first header
spacehead	reject	space before `>`
crline	reject	CR alone as the line ending
gzip	reject	gzip-compressed input
empty	policy	empty file
headonly	policy	a header and no sequence
emptyrec	policy	an empty record before a full one
noname	policy	header with no name
spname	policy	space between `>` and the name
dup	policy	the same name twice
trailsp	policy	spaces at line ends
gtseq	policy	`>` inside a sequence line
nul	policy	NUL byte in the sequence
TABLE
}
# Writes NAME.fa from a printf format and, when given, its .fai lines.
edge_file() { # name content [fai]
    printf "$2" >"$EDGES/$1.fa"
    if [[ -n "${3:-}" ]]; then printf "$3" >"$EDGES/$1.fa.fai"; else rm -f -- "$EDGES/$1.fa.fai"; fi
}
make_edges() { # each a small FASTA, with a hand-written .fai where the format allows one
    local key long
    key="$(declare -f make_edges edge_file | cksum)"
    [[ "$(cat "$EDGES/edges.key" 2>/dev/null)" != "$key" ]] || return 0
    mkdir -p -- "$EDGES"
    rm -f -- "$EDGES/edges.key"
    edge_file lf '>r1\nACGT\nAC\n>r2\nGGTT\n' 'r1\t6\t4\t4\t5\nr2\t4\t16\t4\t5\n'
    edge_file nofinal '>r1\nACGT\nAC\n>r2\nGGTT' 'r1\t6\t4\t4\t5\nr2\t4\t16\t4\t5\n'
    edge_file crlf '>r1\r\nACGT\r\nAC\r\n>r2\r\nGGTT\r\n' 'r1\t6\t5\t4\t6\nr2\t4\t20\t4\t6\n'
    edge_file lower '>r1\nACGTNN\nacgtnn\n' 'r1\t12\t4\t6\t7\n'
    edge_file symbols '>r1\nMKV*-X\n' 'r1\t6\t4\t6\t7\n'
    long="$(head -c 1048576 /dev/zero | tr '\0' A)"
    edge_file longline ">r1\n$long\n" 'r1\t1048576\t4\t1048576\t1048577\n'
    long="$(head -c 10000 /dev/zero | tr '\0' A)"
    edge_file longname ">$long d\nACGT\n" "$long\t4\t10004\t4\t5\n"
    edge_file pipes '>sp|P12345|PROT_HUMAN Protein\nMKWV\n' 'sp|P12345|PROT_HUMAN\t4\t30\t4\t5\n'
    edge_file tabname '>r1\tx y\nACGT\n' 'r1\t4\t8\t4\t5\n'
    edge_file utf8 '>s\303\251q\nACGT\n' 's\303\251q\t4\t6\t4\t5\n'
    edge_file gtdesc '>r1 a > b\nACGT\n' 'r1\t4\t10\t4\t5\n'
    edge_file gtseq '>r1\nAC>GT\n' 'r1\t5\t4\t5\t6\n'
    edge_file blankend '>r1\nACGT\nAC\n\n>r2\nGG\n' 'r1\t6\t4\t4\t5\nr2\t2\t17\t2\t3\n'
    edge_file blank '>r1\nACGT\n\nACGT\n'
    edge_file longer '>r1\nACGT\nACGTAC\n'
    edge_file shorter '>r1\nACGT\nAC\nACGT\n'
    edge_file mixedeol '>r1\nACGT\r\nACGT\nAC\n'
    edge_file nohead 'ACGT\n>r1\nACGT\n'
    edge_file spacehead ' >r1\nACGT\n'
    edge_file crline '>r1\rACGT\r'
    edge_file empty ''
    edge_file headonly '>r1\n'
    edge_file emptyrec '>r1\n>r2\nACGT\n'
    edge_file noname '>\nACGT\n'
    edge_file spname '> r1\nACGT\n'
    edge_file dup '>d\nAAAA\n>d\nCCCC\n'
    edge_file trailsp '>r1\nACGT  \nACGT\n'
    edge_file nul '>r1\nAC\000GT\n'
    gzip -nc -- "$EDGES/lf.fa" >"$EDGES/gzip.fa"
    printf '%s\n' "$key" >"$EDGES/edges.key"
}
edge_codes() {
    cat <<'CODES'
blank	index.nonuniform_fai
longer	index.nonuniform_fai
shorter	index.nonuniform_fai
mixedeol	index.nonuniform_fai
trailsp	index.nonuniform_fai
nul	fasta.sequence_control_byte
gtseq	fasta.sequence_header_marker
nohead	index.initial_header_required
spacehead	index.initial_header_required
crline	index.no_indexable_records
headonly	index.no_indexable_records
empty	fasta.no_records
gzip	input.unsupported_format
z-fasta-zfi:blank	
z-fasta-zfi:longer	
z-fasta-zfi:shorter	
z-fasta-zfi:mixedeol	
z-fasta-zfi:trailsp	
CODES
}
edge_case() { # lane edge
    EDGE_FAM=fai EDGE_PATHS="$EDGES/$2.fa"
    # A .zfi can describe uneven lines, so what a .fai must refuse it must get right.
    case "$1:$2" in z-fasta-zfi:blank | z-fasta-zfi:longer | z-fasta-zfi:shorter | z-fasta-zfi:mixedeol) expected=accept ;; esac
}

# --- report -------------------------------------------------------------------
figure isocost isocost "Time against memory, relative to z-fasta" "fai/Indexing a file"
figure files files "Indexing each real file" "fai"
figure sweep size "Indexing, by the size of the file" "fai/bytes/size-1m+size-10m+size-100m+size-1g"
figure sweep records "Indexing, by the number of records in the file" "fai/records/size-100m+records-1k+records-10k+records-100k+records-1m"
figure edges edges "What each tool does with awkward files" "-"

# The index each format leaves on disk.
sizes_table() {
    local src fasta
    {
        printf 'File\tRecords\t`.fai`\t`.zfi`\n'
        for src in ${REAL_SOURCES//,/ }; do
            fasta="$(fasta_of "$src")"
            printf '%s\t%s\t%s\t%s\n' "${DESCRIBE[$src]}" "$(commas "$(wc -l <"$fasta.fai")")" "$(stat -c%s -- "$fasta.fai")" "$(stat -L -c%s -- "$(zfi_link "$fasta").zfi")"
        done | awk -F'\t' -v OFS='\t' 'function size(x) { return x >= 2^20 ? sprintf("%.1f MiB", x / 2^20) : sprintf("%.1f KiB", x / 2^10) } { $3 = size($3); $4 = size($4); print }'
    } | rep tsv lrrr
}
tools_table() {
    local name writes even
    {
        printf 'Tool\tVersion\tWrites\tChecks that lines are even\n'
        for name in "${LANES[@]}"; do
            writes='`.fai`' even=yes
            [[ "${LANE_CLASS[$name]}" != partial ]] || even=no
            [[ "$name" != z-fasta-zfi ]] || writes='`.zfi`' even='not needed'
            printf '%s\t%s\t%s\t%s\n' "${TOOL_LABEL[$name]}" "$(version_of "$name")" "$writes" "$even"
        done
    } | rep tsv
}
feature_prepare() {
    local src
    for src in ${REAL_SOURCES//,/ }; do fasta_of "$src"; done | make_zfi
    make_edges
}
memory_jobs() { printf '%s\n' 'index|none|index' 'index --emit-fai|none|index --emit-fai'; }
feature_check() { memory_stays_level; }
feature_readme() {
    readme_head "Indexing" "\`z-fasta index\` against $((${#LANES[@]} - 2)) other tools that index a FASTA."
    cat <<MD
Indexing happens once per file, before any region can be read from it. There are two things to pay for: every byte has to be read to find the line ends, and every record needs a row. Most files are heavy in one of them: a genome is all bytes, a set of transcripts or proteins is all records.

## Findings

- **A genome:** a \`.fai\` for 3.1 billion bases takes $(rep value fai human-genome z-fasta time). The fastest other tool is $(rep lead fai human-genome) that, and samtools takes $(rep value fai human-genome samtools time).
- **Many records:** a \`.fai\` for Swiss-Prot, 575,748 proteins, takes $(rep value fai swissprot z-fasta time); the fastest other tool is $(rep lead fai swissprot).
- **Memory:** writing a \`.fai\` takes $(rep range fai z-fasta memory), whatever the file. Writing a \`.zfi\` takes $(rep range fai z-fasta-zfi memory real) on the real files and $(rep value fai records-1m z-fasta-zfi memory) with 1,000,000 records, since its table of names is built one part at a time.
- **A \`.zfi\`,** with every letter counted for \`stats\` on the way, takes $(rep value fai human-genome z-fasta-zfi time) for the genome and $(rep value fai swissprot z-fasta-zfi time) for Swiss-Prot.
- **Files a \`.fai\` cannot describe:** z-fasta refuses them and points to the \`.zfi\`. No \`.fai\` for them can be right, but some still get one from $(rep answered), with exit status 0.

$(picture isocost "Time and peak memory of each indexer relative to z-fasta")
## Compared tools

$(tools_table)

MD
    printf 'rust-bio reads a `.fai` but has no command or function that makes one, so it is not here.\n\n'
    readme_right "The expected \`.fai\` is written from each file's text by a separate program, and equals samtools' on the four real files. A \`.zfi\` is decoded from its bytes by another, and each record and line in it compared with the FASTA. The matrix holds small files where tools part ways. Those between the two rules have no right \`.fai\`; a \`.zfi\` can describe the ones whose lines are merely uneven."
    cat <<MD
## The real files

$(picture files "Time and memory of indexing each real file")
$(rep times fai)

$(more fai scan)

## What a tool pays for

Each figure moves one thing. First the size of the file, always with 100 records in it:

$(picture size "Time and peak memory of indexing as the file grows from 1 MiB to 1 GiB")
Then the number of records, always in 100 MiB:

$(picture records "Time and peak memory of indexing as the number of records grows from 100 to 1,000,000")
A line that is flat on the left of the second figure and climbs on the right belongs to a tool that pays for records. Its memory climbs too when it keeps something for each until the end: every row in most tools, the table of names in z-fasta's \`.zfi\`. z-fasta's \`.fai\` keeps nothing.

## \`.fai\` or \`.zfi\`

$(sizes_table)

A \`.zfi\` also holds a table that leads from a name to its record, which is what makes [a lookup](../get/README.md) cost the same on any file. A file with uneven lines can only have a \`.zfi\`, which keeps the place of every line:

$(rep times uneven)

It peaks at $(rep value uneven uneven z-fasta-zfi memory).

## Where z-fasta is not ahead

$(rep behind fai)

MD
    readme_repro
}

bench_main "$@"
