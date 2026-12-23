#!/usr/bin/env bash
# Benchmark: extracting sequence by name and position.
source "$(dirname -- "$0")/../lib/bench.sh"

job "extracting sequence by name and position"

lane z-fasta subject
label z-fasta "z-fasta .zfi"
lane z-fasta-fai subject "z-fasta with only a \`.fai\` beside the FASTA"
lane z-fasta-package subject "a small program around \`IndexedReader\` of the Zig package (bench/get/library.zig)"
lane noodles complete "noodles-fasta's indexed reader; reads the whole \`.fai\` first, and returns a region whole"
lane rust-bio complete "rust-bio's indexed reader; reads the whole \`.fai\` first, and returns a region whole"
lane samtools complete "reads the whole \`.fai\` first"
lane bedtools complete "takes BED rows only"
lane seqkit complete
lane pyfaidx complete "a Python package; every call starts Python and loads it"
lane fastahack partial "prints the bases without a header; takes a list of regions only from standard input, which is not timed here"
lane seqtk partial "no index: reads the whole FASTA, and writes records in file order"

family lookup "one region of 50 bases"
repeat 11
command z-fasta "{bin} get {zfi} {region}"
command z-fasta-fai "{bin} get {in} {region}"
command noodles "{bin} get {in} {region}"
command rust-bio "{bin} get {in} {region}"
command samtools "{bin} faidx {in} {region}"
command bedtools "{bin} getfasta -fi {in} -bed {bed}"
command seqkit "{bin} faidx {in} {region}"
command pyfaidx "{bin} {in} {region}"
command fastahack "{bin} -r {dotted} {in}"
command seqtk "{bin} subseq {in} {bed}"
input "$REAL_SOURCES"
input "$RECORD_SWEEP"

family requests "many regions of 200 bases in one call"
repeat 7
vary n 1,10,100,1000,10000
command z-fasta "{bin} get {zfi} --bed {bed}"
command z-fasta-fai "{bin} get {in} --bed {bed}"
command noodles "{bin} get {in} --bed {bed}"
command rust-bio "{bin} get {in} --bed {bed}"
command samtools "{bin} faidx -r {regions} {in}"
command bedtools "{bin} getfasta -fi {in} -bed {bed}"
command seqkit "{bin} faidx -l {regions} {in}"
command pyfaidx "{bin} --bed {bed} {in}"
command seqtk "{bin} subseq {in} {bed}"
input human-genome,human-transcripts,human-proteome

family length "one region of 100 to 1,000,000 bases"
repeat 7
vary bases 100,1000,10000,100000,1000000
command z-fasta "{bin} get {zfi} {region}"
command z-fasta-fai "{bin} get {in} {region}"
command noodles "{bin} get {in} {region}"
command rust-bio "{bin} get {in} {region}"
command samtools "{bin} faidx {in} {region}"
command bedtools "{bin} getfasta -fi {in} -bed {bed}"
command seqkit "{bin} faidx {in} {region}"
command pyfaidx "{bin} {in} {region}"
command fastahack "{bin} -r {dotted} {in}"
input human-genome

family record "the longest record, whole"
repeat 7
command z-fasta "{bin} get {zfi} {region}"
command z-fasta-fai "{bin} get {in} {region}"
command noodles "{bin} get {in} {region}"
command rust-bio "{bin} get {in} {region}"
command samtools "{bin} faidx {in} {region}"
command seqkit "{bin} faidx {in} {region}"
command pyfaidx "{bin} {in} {region}"
command fastahack "{bin} -r {region} {in}"
command seqtk "{bin} subseq {in} {regions}"
input "$REAL_SOURCES"

family names "1,000 whole records from a list of names"
repeat 7
command z-fasta "{bin} get {zfi} --names {regions}"
command z-fasta-fai "{bin} get {in} --names {regions}"
command noodles "{bin} get {in} --names {regions}"
command rust-bio "{bin} get {in} --names {regions}"
command samtools "{bin} faidx -r {regions} {in}"
command seqkit "{bin} faidx -l {regions} {in}"
command seqtk "{bin} subseq {in} {regions}"
input human-transcripts,human-proteome,swissprot

family lists "1,000 whole records by name, 100,000, or all, in the order of the file or shuffled"
repeat 5
vary list 1000,1000-shuffled,100000,100000-shuffled,all,all-shuffled
command z-fasta "{bin} get {zfi} --names {regions}"
command z-fasta-fai "{bin} get {in} --names {regions}"
command rust-bio "{bin} get {in} --names {regions}"
command samtools "{bin} faidx -r {regions} {in}"
command seqkit "{bin} grep -f {regions} {in}"
command seqtk "{bin} subseq {in} {regions}"
input swissprot

family rc "the reverse complement of 1,000,000 bases"
repeat 11
command z-fasta "{bin} get {zfi} {region} --rc"
command z-fasta-fai "{bin} get {in} {region} --rc"
command noodles "{bin} get {in} {region} --rc"
command rust-bio "{bin} get {in} {region} --rc"
command samtools "{bin} faidx -i {in} {region}"
command bedtools "{bin} getfasta -s -fi {in} -bed {bed}"
command seqkit "{bin} faidx {in} {backward}"
command pyfaidx "{bin} --complement --reverse {in} {region}"
command seqtk "{bin} subseq -s {in} {bed}"
input human-genome

family turn "1,000,000 bases as they are, complemented, reversed, or both"
repeat 11
vary how plain,complement,reverse,rc
command z-fasta "{bin} get {zfi} {region} {flag}"
command z-fasta-fai "{bin} get {in} {region} {flag}"
input human-genome

family uneven "regions from the same sequence in even and in uneven lines"
repeat 11
vary n 1,1000
command z-fasta "{bin} get {zfi} --bed {bed}"
input records-100k,uneven

family package "many regions through the Zig package"
repeat 11
vary n 1,1000,10000
command z-fasta "{bin} get {zfi} --bed {bed}"
command z-fasta-package "{bin} {zfi} {regions}"
input human-genome,human-transcripts

# The request list of each family, by source: its answer is part of the case.
request() { # family source value -> stem
    case "$1" in
        requests | package | uneven) printf '%s/requests/%s/many-%s\n' "$DATA" "$2" "$3" ;;
        length) printf '%s/requests/%s/span-%s\n' "$DATA" "$2" "$3" ;;
        lists) printf '%s/requests/%s/list-%s\n' "$DATA" "$2" "$3" ;;
        turn) printf '%s/requests/%s/%s\n' "$DATA" "$2" "$3" ;;
        record | names | rc) printf '%s/requests/%s/%s\n' "$DATA" "$2" "$1" ;;
        *) printf '%s/requests/%s/one\n' "$DATA" "$2" ;;
    esac
}
case_params() { # family source value
    local stem region flag=""
    stem="$(request "$1" "$2" "$3")"
    case "$1" in
        requests | package | uneven) printf 'bed=%s.bed;regions=%s.regions\n' "$stem" "$stem" ;;
        names | lists) printf 'regions=%s.regions\n' "$stem" ;;
        *)
            region="$(head -1 "$stem.regions" 2>/dev/null)" || region=missing
            case "$1:$3" in turn:rc) flag=--rc ;; turn:complement | turn:reverse) flag="--$3-only" ;; esac
            # SeqKit reads a region that ends before it starts as its reverse complement.
            printf 'region=%s;dotted=%s..%s;backward=%s:%s-%s;bed=%s.bed;regions=%s.regions;flag=%s\n' "$region" "${region%-*}" "${region##*-}" \
                "${region%:*}" "${region##*-}" "$(sed 's/.*:\([0-9]*\)-[0-9]*$/\1/' <<<"$region")" "$stem" "$stem" "$flag"
            ;;
    esac
}
# The indexes, and the answer to the request, which facts reads as the last path.
case_paths() { # family fasta source value
    printf '%s%s %s.zfi %s.sum\n' "$2" "$([[ ! -f "$2.fai" ]] || echo " $2.fai")" "$(zfi_link "$2")" "$(request "$1" "$3" "$4")"
}
feature_prepare() {
    [[ "$ZFASTA" != "$ZFASTA_DEFAULT" ]] || (cd "$REPO" && zig build bench-library -Doptimize=ReleaseFast -Dcpu=x86_64_v3)
    local src key dir more
    for src in $(tr ' ' '\n' <<<"${FAM_INPUTS[*]}" | sort -u); do
        more="$([[ " ${FAM_INPUTS[lists]}" != *" $src "* ]] || echo lists)"
        dir="$DATA/requests/$src" key="$(fileid "$(fasta_of "$src")") $(cksum <"$BENCH/lib/requests.py") $more"
        if [[ "$(cat "$dir/requests.key" 2>/dev/null)" != "$key" ]]; then
            python3 -I "$BENCH/lib/requests.py" "$(fasta_of "$src")" "$dir" $more
            printf '%s\n' "$key" >"$dir/requests.key"
        fi
        fasta_of "$src"
    done | make_zfi
    make_get_edges
}
fact() {
    if [[ "$RC" != 0 ]]; then cat >/dev/null; reject_code; return; fi
    # An edge case has its answer in its parameters, a corpus case in its .sum.
    local sum="${IN##* }"
    [[ -z "$EXPECTED" ]] || sum="$(tr ';' '\n' <<<"$PARAMS" | sed -n 's/^sum=//p')"
    # An answer where there is none is wrong. Past a damaged index there is one,
    # and a tool that rebuilds the index or never reads it may still give it.
    if [[ "$EXPECTED" == reject && ! -f "$sum" ]]; then cat >/dev/null; echo accept; return; fi
    if [[ "$EXPECTED" == policy ]]; then
        awk '/^>/ { n++; next } { b += length($0) } END { printf "%d bases\n", b }'
        return
    fi
    # fastahack prints bases with no header line. z-fasta must print what samtools prints, byte for byte.
    # seqtk always writes in the order of the file, and SeqKit does where it picks records by a list.
    local how=""
    case "$LANE:$FAMILY" in seqtk:* | seqkit:lists) how=any-order ;; z-fasta*) how=exact ;; esac
    { [[ "$LANE" != fastahack ]] || printf '>fastahack\n'; cat; } |
        python3 -I "$BENCH/lib/requests.py" --check "$sum" ${how:+"$how"} |
        sed "$([[ "$EXPECTED" != reject ]] || echo 's/^accept$/right anyway/')"
}

# --- edge cases ---------------------------------------------------------------
# One small FASTA per layout, and copies whose index no longer fits. A row is
# a file, a record and range (0-based start, end), and what must come back.
GET_EDGES="$CACHE/edges/get"
edge_rows() {
    cat <<'ROWS'
across	accept	plain	r1	7	13	a region across a line break
last	accept	plain	r2	13	14	the last base of the file, no final newline
colon	accept	plain	a:b	1	5	a region of a record named `a:b`
crlf	accept	crlf	r1	7	13	a region across a CRLF line break
lower	accept	lower	r1	2	8	lowercase bases stay lowercase
symbols	accept	protein	p1	0	8	`*` and `-` in a protein
listed	accept	plain	list	-	-	three regions from a list, in its order
backward	reject	plain	r1	12	7	a range that ends before it starts
beyond	reject	plain	r1	40	50	a range past the end of the record
unknown	reject	plain	nope	0	5	an unknown name
oneunknown	reject	plain	badlist	-	-	an unknown name in a list of known ones
cutindex	reject	cutindex	r2	0	5	an index cut short
offindex	reject	offindex	r2	0	5	an index whose place for the record is damaged
stale	reject	stale	r2	0	5	an index older than the FASTA
clipped	policy	plain	r1	20	40	a range that runs 15 bases past the end
dupname	policy	dupname	d	0	12	a name used by two records, 4 and 12 bases
ROWS
}
edge_codes() {
    cat <<'CODES'
backward	request.end_before_start
beyond	request.start_after_sequence
unknown	request.sequence_not_found
oneunknown	request.sequence_not_found
cutindex	index.truncated
z-fasta-fai:cutindex	index.fai.field_missing
offindex	index.checksum_mismatch
z-fasta-fai:offindex	index.sequence_offset_out_of_bounds
stale	index.source_size_mismatch
z-fasta-fai:stale	index.older_than_source
CODES
}
edge_list() { edge_rows | awk -F'\t' -v OFS='\t' '{ print $1, $2, $7 }'; }
# Each lane works on its own copy, since some tools rewrite an index they find
# stale and would repair the file for the next one.
make_get_edges() {
    local key e="$GET_EDGES" f lane zfi files="plain crlf lower protein dupname cutindex offindex stale"
    key="$({ declare -f make_get_edges edge_rows; zfasta_id; } | cksum)"
    [[ "$(cat "$e/edges.key" 2>/dev/null)" != "$key" ]] || return 0
    mkdir -p -- "$e"
    rm -f -- "$e/edges.key"
    for lane in "${LANES[@]}"; do
        mkdir -p -- "$e/$lane"
        printf '>r1 one\nACGTACGTAC\nGGTTAACCGG\nTTAGA\n>a:b\nCCCCGGGG\n>r2\nGATTACAGAT\nTACA' >"$e/$lane/plain.fa"
        printf 'r1\t25\t8\t10\t11\na:b\t8\t41\t8\t9\nr2\t14\t54\t10\t11\n' >"$e/$lane/plain.fa.fai"
        printf '>r1\r\nACGTACGTAC\r\nGGTTAACCGG\r\n' >"$e/$lane/crlf.fa"
        printf 'r1\t20\t5\t10\t12\n' >"$e/$lane/crlf.fa.fai"
        printf '>r1\nACgtnnGTAC\n' >"$e/$lane/lower.fa"
        printf 'r1\t10\t4\t10\t11\n' >"$e/$lane/lower.fa.fai"
        printf '>p1\nMKV*-LLA\n' >"$e/$lane/protein.fa"
        printf 'p1\t8\t4\t8\t9\n' >"$e/$lane/protein.fa.fai"
        printf '>d\nAAAA\n>d\nCCCCCCCCCCCC\n' >"$e/$lane/dupname.fa"
        printf 'd\t4\t3\t4\t5\nd\t12\t11\t12\t13\n' >"$e/$lane/dupname.fa.fai"
        for f in cutindex offindex stale; do cp -- "$e/$lane/plain.fa" "$e/$lane/$f.fa"; done
        printf 'r1\t25\t8\t10\t11\nr2\t14\t5' >"$e/$lane/cutindex.fa.fai"
        printf 'r1\t25\t8\t10\t11\nr2\t14\t5400\t10\t11\n' >"$e/$lane/offindex.fa.fai"
        cp -- "$e/$lane/plain.fa.fai" "$e/$lane/stale.fa.fai"
        printf 'r2\t2\t9\na:b\t0\t4\nr1\t9\t12\n' >"$e/$lane/list.bed"
        printf 'r2:3-9\na:b:1-4\nr1:10-12\n' >"$e/$lane/list.regions"
        printf 'r2\t2\t9\nnope\t0\t4\n' >"$e/$lane/badlist.bed"
        printf 'r2:3-9\nnope:1-4\n' >"$e/$lane/badlist.regions"
    done
    for f in across:TACGGT last:A colon:CCCG crlf:TACGGT lower:gtnnGT 'symbols:MKV*-LLA' 'listed:TTACAGA CCCC CGG' cutindex:GATTA offindex:GATTA stale:GATTA; do
        python3 -I "$BENCH/lib/requests.py" --sum ${f#*:} >"$e/${f%%:*}.sum"
    done
    # The .zfi of each file, then the same damage: cut in half, and a wrong
    # place for the third record. Byte 24 holds the number of sections, and the
    # records, 16 bytes each, follow the list of sections and its check.
    for f in $files; do rm -f -- "$(zfi_link "$e/z-fasta/$f.fa").key"; printf '%s\n' "$e/z-fasta/$f.fa"; done | make_zfi 2>/dev/null
    zfi="$(zfi_link "$e/z-fasta/cutindex.fa").zfi"
    truncate -s "$(($(stat -c%s -- "$zfi") / 2))" -- "$zfi"
    zfi="$(zfi_link "$e/z-fasta/offindex.fa").zfi"
    printf '\377\377\377' | dd of="$zfi" bs=1 seek="$((40 + 16 * $(od -An -tu4 -j24 -N4 -- "$zfi") + 32))" conv=notrunc status=none
    # The FASTA of the stale case gained a line after its indexes were made.
    for lane in "${LANES[@]}"; do
        touch -d '1 hour ago' -- "$e/$lane/stale.fa.fai"
        sed -i '1a GGGGGGGGGG' "$e/$lane/stale.fa"
    done
    printf '%s\n' "$key" >"$e/edges.key"
}
edge_case() { # lane edge
    local file name start end dir="$GET_EDGES/$1"
    IFS=$'\t' read -r _ _ file name start end _ < <(edge_rows | awk -F'\t' -v e="$2" '$1 == e')
    EDGE_FAM=lookup EDGE_PATHS="$dir/$file.fa"
    if [[ "$start" == - ]]; then
        EDGE_FAM=requests EDGE_PARAMS="bed=$dir/$name.bed;regions=$dir/$name.regions;sum=$GET_EDGES/$2.sum"
    else
        printf '%s\t%s\t%s\n' "$name" "$start" "$end" >"$dir/$2.bed"
        EDGE_PARAMS="region=$name:$((start + 1))-$end;dotted=$name:$((start + 1))..$end;bed=$dir/$2.bed;sum=$GET_EDGES/$2.sum"
    fi
    [[ -v "CMD[$EDGE_FAM|$1]" ]] || EDGE_FAM=""
}

# --- options ------------------------------------------------------------------
# z-fasta alone: random requests through every source, transform, layout, and
# index format (bench/lib/options.py), about 4,000 commands.
option_jobs() { echo all; }
option_one() {
    local work rc=0
    work="$(mktemp -d /var/tmp/bench-get-options.XXXXXX)"
    python3 -I "$BENCH/lib/options.py" "$ZFASTA" "$work" 10 || rc=$?
    rmdir -- "$work"
    # A wrong answer is a result, and the step's; a crash of the checker is not.
    ((rc <= 1))
}
# The package's other reader: every record of a file through RecordReader, held
# against `get --names` over all of its names.
record_jobs() { printf '%s\n' human-transcripts human-proteome swissprot; }
record_one() { # source
    local fasta="$(fasta_of "$1")" longest
    longest="$(cut -f2 "$fasta.fai" | sort -n | tail -1)"
    if cmp -s <("$REPO/zig-out/bin/z-fasta-library" --records "$fasta" $((longest * 2 + 65536))) <(cut -f1 "$fasta.fai" | "$ZFASTA" get "$fasta" --names -); then
        printf '%s accept\n' "$1"
    else printf '%s wrong: other records\n' "$1"; fi
}
feature_check() {
    cached_step records "$(binid "$REPO/zig-out/bin/z-fasta-library"; zfasta_id)" record_jobs record_one
    ! grep ' wrong' "$RESULTS/records.tsv" >&2 || die 'RecordReader and get disagree'
    cached_step options "$(zfasta_id; cksum <"$BENCH/lib/options.py")" option_jobs option_one
    ! grep ' wrong' "$RESULTS/options.tsv" >&2 || die 'z-fasta gave wrong bases on the option sweep'
}

# --- report -------------------------------------------------------------------
figure isocost isocost "Time against memory, relative to z-fasta" "lookup/One region;requests/Many regions in one call"
figure sweep lookup "One region, by the number of records in the file" "lookup/records/size-100m+records-1k+records-10k+records-100k+records-1m"
figure files files "One region of 50 bases from each real file" "lookup"
figure vary requests "Many regions in one call" "requests/n/regions in one call/human-genome+human-transcripts+human-proteome"
figure vary length "One region, by its length" "length/bases/bases in the region/human-genome"
figure files record "The longest record of each file, whole" "record"
figure edges edges "What each tool does with awkward requests" "-"

yes_no() { if [[ -v "CMD[$2|$1]" ]]; then echo yes; elif [[ "$1:$2" == fastahack:requests ]]; then echo untimed; else echo -; fi; } # lane family
tools_table() {
    local name
    {
        printf 'Tool\tVersion\tRegion\tMany regions\tRecords by name\tReverse complement\tUneven lines\n'
        for name in "${LANES[@]}"; do
            [[ "$name" != z-fasta-package ]] || continue
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${TOOL_LABEL[$name]}" "$(version_of "$name")" "$(yes_no "$name" lookup)" "$(yes_no "$name" requests)" "$(yes_no "$name" names)" "$(yes_no "$name" rc)" "$(yes_no "$name" uneven)"
        done
    } | rep tsv
}
feature_readme() {
    local name
    readme_head "Extracting sequence" "\`z-fasta get\` against $((${#LANES[@]} - 3)) other tools that pull regions and records out of a FASTA by name."
    cat <<MD
An index is built once and then used for every lookup, so what a lookup costs is what decides how a pipeline feels. The other indexed tools read the whole \`.fai\` each time they start. A \`.zfi\` is laid out so that z-fasta can go straight to the record it was asked for.

## Findings

- **One region:** with a \`.zfi\`, z-fasta takes $(rep range lookup z-fasta time) on every file here, from 100 records to 1,000,000. The fastest other tool is $(rep lead lookup human-genome) its time on the human genome, with 194 records, and $(rep lead lookup records-1m) in the generated file with 1,000,000.
- **With a \`.fai\`:** z-fasta reads it only as far as the name it needs, so its time depends on the file: $(rep range lookup z-fasta-fai time).
- **Many regions:** 10,000 regions of the human transcripts take $(rep value requests human-transcripts:n=10000 z-fasta time) in one call; the fastest other tool is $(rep lead requests human-transcripts:n=10000). After the start, a region costs the same with either index.
- **A whole chromosome:** chromosome 1, 249 million bases, takes $(rep value record human-genome z-fasta time) and $(rep value record human-genome z-fasta memory) of memory. samtools takes $(rep value record human-genome samtools time) and $(rep value record human-genome samtools memory).
- **Long lists:** all 575,748 records of Swiss-Prot by name take $(rep value lists swissprot:list=all z-fasta time) in the order of the file and $(rep value lists swissprot:list=all-shuffled z-fasta time) shuffled. SeqKit takes $(rep value lists swissprot:list=all-shuffled seqkit time) for the shuffled list, because it writes in the order of the file.
- **Memory:** $(rep range lookup z-fasta memory) for one region, on every file and with either index.
- **Bad requests:** z-fasta refuses every request it cannot answer. Several tools print something and exit 0; the [matrix below](#right-answers) shows which.

$(picture isocost "Time and peak memory of each tool relative to z-fasta, for one region and for many")
## Compared tools

$(tools_table)

MD
    for name in "${LANES[@]}"; do [[ -z "${LANE_NOTE[$name]}" ]] || printf -- '- `%s`: *%s*\n' "${TOOL_LABEL[$name]}" "${LANE_NOTE[$name]}"; done
    printf '\n'
    readme_right "The expected bases are cut from each FASTA by a separate program that uses none of these tools, and compared with what each tool prints, headers and line widths aside; from z-fasta they have to be exactly what samtools prints. Another $(awk '{ n += $3 } END { print n }' "$RESULTS/options.tsv") random commands cover every source of regions, every transform, open ranges, annotation, seven line layouts, and both index formats, and the package's \`RecordReader\` gave every record of three files as \`get\` does. The matrix holds small requests where tools part ways: names and ranges that do not exist, indexes that are damaged or out of date."
    cat <<MD
## One region

$(picture lookup "Time and peak memory of one lookup as the number of records grows from 100 to 1,000,000")
The files behind this figure hold the same 100 MiB, cut into more and more records. A line climbs when a tool has to read a \`.fai\` before it answers. The other indexed tools read all of it; z-fasta reads it up to the name it needs, so its own \`.fai\` line climbs later and lower. Only the \`.zfi\` line stays level. On real files:

$(picture files "Time and memory of one region from each real file")
$(rep times lookup)

$(more lookup)

## Many regions in one call

$(picture requests "Time against the number of regions in one call, on the human genome and the human transcripts")
Starting costs the same for one region or ten thousand, so regions are cheapest asked for together. The table splits each tool's time into the first region, which pays for starting and reading the index, and each region after it.

$(rep starts requests)

$(details "The time of every point")

$(rep times requests)

$(details_end)

$(more requests)

## Longer regions

$(picture length "Time and peak memory of one region of a chromosome as it grows from 100 to 1,000,000 bases")
A short region is all start-up. A long one shows how a tool moves bases: through a buffer, or by building the whole region in memory first.

$(rep times length)

$(more length)

## Whole records

$(picture record "Time and memory of the longest record of each real file")

$(rep times record)

$(more record)

The longest record is chromosome 1 in the genome and titin in the proteome. z-fasta copies a record through a fixed buffer. Tools that build the whole sequence in memory first pay for its length. A list of 1,000 records by name:

$(rep times names)

$(more names)

SeqKit is asked with \`faidx -l\`, which keeps the order of the list.

## Long lists of names

Swiss-Prot has 575,748 records. Here 1,000 of them are asked for by name, then 100,000, then all, each time in the order of the file and shuffled:

$(rep times lists)

$(more lists)

z-fasta, rust-bio, and samtools write the records in the order of the list, so a shuffled one sends them back and forth through the file. SeqKit, here with \`grep -f\`, and seqtk read the whole file and write in its order, whatever the list says. Where that order will do, a shuffled list costs them nothing. noodles is not timed: it searches its index from the start for every name, and 100,000 names take it more than a minute.

## Reverse complement

1,000,000 bases from the middle of chromosome 1:

$(rep times rc)

$(more rc)

What turning costs z-fasta, on the same bases: as they are, with \`--complement-only\`, with \`--reverse-only\`, and with both, \`--rc\`:

$(rep times turn)

## With a \`.fai\` instead

The same region through each index. The bigger the index, the more a \`.zfi\` saves:

$(rep formats lookup)

## Uneven lines

A file whose lines differ in width has no \`.fai\` at all. A \`.zfi\` keeps the place of each line, so \`get\` works on it as on any other. 100,000 records in 100 MiB, once in even lines and once in uneven ones, as one region and as 1,000:

$(rep times uneven)

## From Zig

The [Zig package](https://github.com/eneskemalergin/z-fasta/wiki/Library) reads the same index with the same code. A program that keeps a reader open pays for starting only once; this one starts afresh for each list of regions, as the command does:

$(rep times package)

## Where z-fasta is not ahead

$(rep behind lookup requests length record names lists rc)

MD
    readme_repro
}

bench_main "$@"
