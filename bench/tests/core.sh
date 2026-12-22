#!/usr/bin/env bash
# Check the benchmark core without timing anything: syntax, help, declaration
# mistakes, case parameters, the lane identity, batch reuse, wrong answers, and
# the checkers of each feature. Runs in seconds on fixtures it writes itself.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bench="$(dirname -- "$here")"
work="$(mktemp -d /var/tmp/bench-core-check.XXXXXX)"
cleanup() {
    rm -f -- "$work"/feat/results/batches/*/* "$work"/data/*/*/* "$work"/feat/results/{edges.tsv,about} "$work"/feat/run.sh "$work"/bin/* "$work"/list "$work"/err "$work"/out "$work"/lib
    rmdir -- "$work"/feat/results/batches/* "$work"/data/*/* "$work"/data/* "$work/data" "$work/cache" "$work/feat/results/batches" "$work/feat/results" "$work/feat" "$work/bin" "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}
for f in "$bench"/lib/*.sh "$bench"/lib/*/*.sh "$bench"/*/run.sh; do bash -n "$f" || fail "syntax: $f"; done
for f in "$bench"/lib/*.py; do python3 -I -c 'import ast, sys; ast.parse(open(sys.argv[1]).read())' "$f" || fail "syntax: $f"; done

# A scratch feature over the real core, with its own files and tools.
mkdir -p -- "$work/feat" "$work/bin" "$work/cache" "$work/data/real/small" "$work/data/synthetic/made"
ln -s -- "$bench/lib" "$work/lib"
printf '>r1\nACGT\n>r2\nGG\n' >"$work/data/real/small/whole.fa"
printf 'source\tfile\trecords\tbytes\nsmall\twhole.fa\t2\t15\n' >"$work/data/real/small/manifest.tsv"
cp -- "$work/data/real/small/whole.fa" "$work/data/synthetic/made/whole.fa"
printf 'source\tfile\trecords\tbytes\nmade\twhole.fa\t2\t15\n' >"$work/data/synthetic/made/manifest.tsv"
feature() { # extra declaration lines -> feat/run.sh
    cat >"$work/feat/run.sh" <<FEATURE
source "\$(dirname -- "\$0")/../lib/bench.sh"
describe small "Small"
describe made "Made"
job "counting"
lane z-fasta subject
lane samtools complete
family count "one file"
command z-fasta "/usr/bin/grep -c > {in}"
command samtools "/usr/bin/grep -c > {in}"
input small,made
fact() { [[ "\$RC" == 0 ]] || { echo reject; return; }; read -r n; [[ "\$n" == 2 ]] && echo accept || echo "wrong: \$n"; }
$1
[[ "\${1:-}" == __probe ]] && return 0
bench_main "\$@"
FEATURE
}
feature ''
bash "$work/feat/run.sh" | grep -q '^  ab REV ' || fail 'no help without a mode'
if bash "$work/feat/run.sh" nonsense >/dev/null 2>&1; then fail 'unknown mode accepted'; fi
bash "$work/feat/run.sh" list >"$work/list" || fail 'list failed on a valid feature'
[[ "$(cut -f1,2,4,5,7 "$work/list" | tr '\t\n' ' ;')" == 'count small 2 15 real;count made 2 15 synthetic;' ]] || fail "list: $(cat "$work/list")"
[[ "$(CASES=mad bash "$work/feat/run.sh" list | cut -f2)" == made ]] || fail 'CASES did not select'

# Validation names each mistake and stops before work.
invalid() { # declarations, message part
    feature "$1"
    if bash "$work/feat/run.sh" list >/dev/null 2>"$work/err"; then fail "accepted: $1"; fi
    grep -qF -- "$2" "$work/err" || fail "message lacks '$2': $(cat "$work/err")"
}
invalid "unset 'DESCRIBE[made]'" 'source made has no describe line'
invalid 'command samtools "{bin} -n {nope} {in}"' 'uses {nope}, which has no value'
invalid 'command samtools "{bin} {in}" outputs=.fai' 'names an output file but no {link}'
invalid 'command seqtk "{bin} {in}"' 'seqtk is not a lane'
invalid 'command samtools "{bin} {in}" cores=2' 'unknown option cores=2'

# Inside the core: values, identities, batch reuse, and verdicts.
feature 'family many "by count"
command samtools "{bin} {n} {in}"
vary n 1,10
input small'
# shellcheck disable=SC1091,SC2034,SC2154  # the sourced core's own names
(
    BASH_ARGV0="$work/feat/run.sh"
    source "$work/feat/run.sh" __probe
    [[ "$(cases | awk -F'\t' '$1 == "many" { printf "%s %s;", $2, $8 }')" == 'small:n=1 n=1;small:n=10 n=10;' ]] || fail 'varied values are not in the case'
    for name in "${!TOOL_PATH[@]}"; do TOOL_PATH[$name]=/usr/bin/grep; done
    CUR=count
    command samtools "x {in} {n} {link} {name}"
    [[ "$(expand count samtools 'IN SECOND' 'n=3;name=a|b&c')" == 'x IN 3 LINK a|b&c' ]] || fail "expand: $(expand count samtools 'IN SECOND' 'n=3;name=a|b&c')"

    # A lane's identity covers its command and its program.
    command samtools "/usr/bin/grep -c > {in}"
    read_ids
    first="${LANE_ID[count|samtools]}"
    [[ -n "$first" && "$(check_key count samtools F -)" != "$(check_key count samtools F n=1)" ]] || fail 'two values share a check'
    command samtools "/usr/bin/grep -c -- > {in}"
    read_ids
    [[ "${LANE_ID[count|samtools]}" != "$first" ]] || fail 'changing a command kept the lane identity'
    command samtools "/usr/bin/grep -c > {in}"
    TOOL_PATH[samtools]=/usr/bin/true
    read_ids
    [[ "${LANE_ID[count|samtools]}" != "$first" ]] || fail 'changing the program kept the lane identity'

    # A stored batch stands for a planned one when its inputs, values, CPU, limits,
    # and zexec match, it has at least as many runs, and every lane is in it.
    ZEXEC=/usr/bin/true stem="$work/feat/results/batches/c-"
    mkdir -p -- "${stem}1"
    batch_meta count IN - 11 z-fasta samtools >"${stem}1/meta"
    : >"${stem}1/summary.tsv"
    if find_batch "$stem" "$(batch_meta count IN - 11 z-fasta)" >/dev/null; then fail 'a batch that does not say what timed it was reused'; fi
    echo 'zebrac 0' >"${stem}1/about"
    stands() { find_batch "$stem" "$(batch_meta "$@")" >/dev/null; }
    stands count IN - 11 z-fasta || fail 'a batch with one lane more was not reused'
    stands count IN - 3 z-fasta || fail 'a full batch did not stand for a quick look'
    if stands count IN - 21 z-fasta; then fail 'a batch with fewer runs was reused'; fi
    if stands count OTHER - 11 z-fasta; then fail 'a batch of another input was reused'; fi
    if stands count IN n=1 11 z-fasta; then fail 'a batch of another value was reused'; fi
    limits=("${BENCH_LIMITS[@]}") BENCH_LIMITS=()
    if REPORTING=1 stands count IN - 11 z-fasta; then fail 'a report took a batch with other limits'; fi
    BENCH_LIMITS=("${limits[@]}")

    # A page names the version alone for a release, tagged or being made, and with
    # the commit when the source has moved on since the tag. It names the version it
    # is written for, not the one its batches were timed under.
    stub() { echo 'z-fasta 0.2.0'; }
    git() { case " $* " in *' rev-parse '*) "$tagged" ;; *' diff '*) "$same" ;; *' log '*) echo abc1234 ;; esac; }
    ZFASTA=stub ZFASTA_DEFAULT=stub
    named() { tagged="$1" same="$2" zfasta_label; }
    [[ "$(named false false); $(named true true); $(named true false)" == '0.2.0; 0.2.0; 0.2.0, at abc1234' ]] || fail "labels: $(named false false); $(named true true); $(named true false)"
    (
        tagged=false REPORT_DIR="$RESULTS"
        cases() { printf 'count\tc\tIN\t1\t1\tsmall\treal\t-\n'; }
        plan_batch() { BATCH_LANES=(z-fasta) META="$(batch_meta count IN - 11 z-fasta)"; }
        stem_of() { echo "$stem"; }
        build_label() { echo build; }
        collect >/dev/null
        [[ "$(<"$REPORT_DIR/about")" == $'0.2.0\tzebrac 0\tbuild' ]] || fail "a report names $(<"$REPORT_DIR/about")"
    ) || exit 1

    LANE_ID["count|z-fasta"]=other
    if stands count IN - 11 z-fasta; then fail 'a batch of another build was reused'; fi

    # The quartiles of five runs after one warmup, by rank.
    WARMUPS=1
    printf '9\n5\n1\n4\n2\n3\n' >"${stem}1/runs"
    [[ "$(rank "${stem}1/runs" 1 10 1) $(median "${stem}1/runs" 1 10) $(rank "${stem}1/runs" 1 10 3)" == '20 30 40' ]] || fail 'quartiles'

    # The verdicts of a check, and a lane that writes a file it did not declare.
    row() { observe samtools count "$DATA/real/small/whole.fa" -; printf '%s %s %s' "$OBS_BROKEN" "$OBS_RC" "$OBS_VALUE"; }
    command samtools "/usr/bin/grep -c > {in}"
    [[ "$(row)" == '0 0 accept' ]] || fail "a right answer: $(row)"
    command samtools "/usr/bin/echo 3"
    [[ "$(row)" == '0 0 wrong: 3' ]] || fail "a wrong answer: $(row)"
    command samtools "/usr/bin/false"
    [[ "$(row)" == '0 1 reject' ]] || fail "a refusal: $(row)"
    # An answer larger than a pipe holds, from a fact that reads one line of it.
    command samtools "/usr/bin/seq 2 200000"
    [[ "$(row)" == '0 0 accept' ]] || fail "a long answer: $(row)"
    fact() { return 3; }
    [[ "$(row)" == '3 '* ]] || fail "a broken checker went unnoticed: $(row)"
    exit 0
) 2>"$work/err" || { cat "$work/err" >&2; exit 1; }
[[ ! -s "$work/err" ]] || fail "the core printed errors: $(head -3 "$work/err")"

# z-fasta wrong anywhere fails the run; another tool wrong does not.
feature ''
# shellcheck disable=SC1091,SC2034
right() { # checks edges -> exit status of subject_right
    (
        BASH_ARGV0="$work/feat/run.sh"
        source "$work/feat/run.sh" __probe
        mkdir -p -- "$RESULTS"
        printf "$2" >"$RESULTS/edges.tsv"
        eval "current_checks() { printf '$1'; }"
        subject_right 2>/dev/null
    )
}
right 'z-fasta\tsmall\tpass\taccept\tc\tf\nsamtools\tsmall\tfail\tx\tc\tf\n' 'samtools\te\twrong: exit 0\n' || fail 'another tool failing stopped the run'
if right 'z-fasta\tsmall\tfail\twrong: 3\tc\tf\n' ''; then fail 'a wrong z-fasta did not fail the run'; fi
if right 'z-fasta\tsmall\tpass\taccept\tc\tf\n' 'z-fasta-fai\te\trefused\n'; then fail 'a wrong edge case did not fail the run'; fi
feature "edge_codes() { printf 'e\ta.b\nz-fasta-fai:e\tc.d\n'; }"
right 'z-fasta\tsmall\tpass\taccept\tc\tf\n' 'z-fasta\te\treject a.b\nz-fasta-fai\te\treject c.d\nsamtools\te\treject\n' || fail 'the declared codes did not pass'
if right 'z-fasta\tsmall\tpass\taccept\tc\tf\n' 'z-fasta\te\treject a.c\n'; then fail 'another code did not fail the run'; fi

# The checkers: each must accept the right answer and name a wrong one.
fa="$work/data/real/small/whole.fa"
req() { python3 -I "$bench/lib/requests.py" "$@"; }
req --sum ACGT GG >"$work/out"
[[ "$(printf '>x\nAC\nGT\n>y\nGG\n' | req --check "$work/out")" == accept ]] || fail 'requests: other line widths'
[[ "$(printf '>y\nGG\n>x\nACGT\n' | req --check "$work/out")" == 'wrong: order' ]] || fail 'requests: order'
[[ "$(printf '>y\nGG\n>x\nACGT\n' | req --check "$work/out" any-order)" == accept ]] || fail 'requests: any order'
[[ "$(printf '>x\nACGA\n>y\nGG\n' | req --check "$work/out")" == 'wrong: other bases' ]] || fail 'requests: a changed base'
[[ "$(printf '>x\nACGT\n' | req --check "$work/out")" == 'wrong: 1 of 2 records' ]] || fail 'requests: a missing record'
# From a file: the bases, and with exact the header and 60 bases to a line too.
{ printf '>r\n'; for _ in 1 2 3; do printf 'ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n'; done; } >"$work/bin/x.fa"
req "$work/bin/x.fa" "$work/bin/lists"
line=ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
[[ "$(printf '>r\n%s\n%s\n' "$line" "$line" | req --check "$work/bin/lists/record.sum" exact)" == accept ]] || fail 'requests: the exact text'
[[ "$(printf '>r\n%s%s\n' "$line" "$line" | req --check "$work/bin/lists/record.sum" exact)" == 'wrong: headers or line width' ]] || fail 'requests: another line width'
[[ "$(printf '>r\n%s%s\n' "$line" "$line" | req --check "$work/bin/lists/record.sum")" == accept ]] || fail 'requests: line width counted without exact'
[[ "$(sed 1d "$work/bin/lists/one.bed" | wc -l) $(cat "$work/bin/lists/one.regions")" == '0 r:36-85' ]] || fail 'requests: the middle region'
printf '>c 1\n%s\n>a\n%s\n>b\n%s\n' "$line" "$line" "$line" >"$work/bin/x.fa"
req "$work/bin/x.fa" "$work/bin/lists" lists
[[ "$(paste -sd' ' "$work/bin/lists/list-all.regions") $(sort "$work/bin/lists/list-all-shuffled.regions" | paste -sd' ')" == 'c a b a b c' ]] || fail 'requests: a list of every record'
[[ "$(printf '>c\n%s\n>a\n%s\n>b\n%s\n' "$line" "$line" "$line" | req --check "$work/bin/lists/list-all.sum" exact)" == accept ]] || fail 'requests: the answer to such a list'
rm -- "$work"/bin/lists/*
rmdir -- "$work/bin/lists"
# Statistics worked out by hand: five records of 5, 4, 3, 2, and 1 bases, two
# of them lowercase, then a protein that is 9 of 11 base letters without its gap
# and its stop, and has one byte that is no code.
printf '>e\nACGTA\n>d\nCCNN\n>c\nggg\n>b\nTA\n>a\nr\n' >"$work/out"
facts() { python3 -I "$bench/lib/facts.py" "$work/out" | tr '\n' ';'; }
want='records 5;total_symbols 15;shortest_length 1;shortest_name a;longest_length 5;longest_name e;mean 3;mean_exact 3.000000;q1 1;q1_exact 1.5;median 3;median_exact 3.0;q3 4;q3_exact 4.5;range 4;n50 4;l50 2;n90 2;l90 4;aun 3.67;gap 0;stop 0;invalid 0;type nucleotide;a 3;c 3;g 4;t 2;u 0;n 2;iupac_ambiguous 1;gc 58.33;gc_of_all 46.67;gc_skew 0.143;lowercase 4;'
[[ "$(facts)" == "$want" ]] || fail "facts: $(facts)"
OUT="$work/out.fai" awk -f "$bench/lib/corpus/fai.awk" <"$work/out" >/dev/null
[[ "$(facts)" == "$want" ]] || fail "facts, by way of a .fai: $(facts)"
rm -- "$work/out.fai"
# A quartile that ends in a half is right rounded either way, and one base further is not.
python3 -I "$bench/lib/facts.py" "$work/out" >"$work/bin/facts"
seqkit_row() { printf 'num_seqs\tsum_len\tmin_len\tavg_len\tmax_len\tQ1\tQ2\tQ3\tN50\tN50_num\tGC(%%)\tsum_n\n5\t15\t1\t3.0\t5\t%s\t3\t5\t4\t2\t46.67\t2\n' "$1" | python3 -I "$bench/lib/facts.py" --check "$work/bin/facts" seqkit | head -1; }
[[ "$(seqkit_row 1) $(seqkit_row 2) $(seqkit_row 3)" == 'accept accept wrong: q1_exact' ]] || fail "facts: a rounded quartile: $(seqkit_row 1) $(seqkit_row 2) $(seqkit_row 3)"
rm -- "$work/bin/facts"
printf '>p\nACGTACGTAL-*?\n' >"$work/out"
[[ "$(facts)" == *';gap 1;stop 1;type protein;a_alanine 3;'*';l_leucine 1;'*';invalid 1;'* ]] || fail "facts of a protein: $(facts)"
if [[ -x "$bench/../zig-out/bin/z-fasta" ]]; then
    ln -s -- "$fa" "$work/bin/l.fa"
    "$bench/../zig-out/bin/z-fasta" index "$work/bin/l.fa" >/dev/null 2>&1
    [[ "$(python3 -I "$bench/lib/zfi.py" "$work/bin/l.fa.zfi" "$fa")" == accept ]] || fail 'zfi: a right index'
    # A length changed in two bytes, which keeps the record's check right.
    python3 -I -c 'import sys; d = bytearray(open(sys.argv[1], "rb").read()); at = 48 + 16 * d[24]; d[at] ^= 1; d[at + 1] ^= 1; open(sys.argv[1], "wb").write(d)' "$work/bin/l.fa.zfi"
    [[ "$(python3 -I "$bench/lib/zfi.py" "$work/bin/l.fa.zfi" "$fa")" == 'wrong: record 1' ]] || fail 'zfi: a changed length'
    # A repeated name has the slot of its first record, and an empty slot in its place is a fault.
    printf '>b\nAC\n>a\nG\n>b\nT\n' >"$work/bin/r.fa"
    "$bench/../zig-out/bin/z-fasta" index "$work/bin/r.fa" >/dev/null 2>&1
    [[ "$(python3 -I "$bench/lib/zfi.py" "$work/bin/r.fa.zfi" "$work/bin/r.fa")" == accept ]] || fail 'zfi: a repeated name'
    python3 -I -c 'import sys; d = bytearray(open(sys.argv[1], "rb").read()); at = 32 + 16 * d[24] + 8 + 48 + 8; d[at : at + 16] = bytes(16); open(sys.argv[1], "wb").write(d)' "$work/bin/r.fa.zfi"
    [[ "$(python3 -I "$bench/lib/zfi.py" "$work/bin/r.fa.zfi" "$work/bin/r.fa")" == 'wrong: the name table' ]] || fail 'zfi: a missing name'
    # Every option of validate on eighty proteins, and with a tool that drops --strict.
    awk 'BEGIN { srand(1); for (i = 0; i < 80; i++) { printf ">sp|P%d|X_HUMAN protein %d\n", i, i; for (l = 0; l < 4; l++) { s = ""; for (j = 0; j < 60; j++) s = s substr("ACDEFGHIKLMNPQRSTVWY", 1 + int(rand() * 20), 1); print s } } }' >"$work/bin/p.fa"
    OUT="$work/bin/p.fa.fai" awk -f "$bench/lib/corpus/fai.awk" <"$work/bin/p.fa" >/dev/null
    tool="$(cd "$bench/.." && pwd)/zig-out/bin/z-fasta"
    python3 -I "$bench/lib/findings.py" "$tool" "$work/bin/p.fa" protein "$work/bin" >"$work/out" || fail "findings: $(grep wrong "$work/out")"
    [[ "$(grep -c accept "$work/out")" == 29 ]] || fail "findings: $(wc -l <"$work/out") checks"
    printf '#!/bin/bash\nfor a; do shift; [[ "$a" == --strict ]] || set -- "$@" "$a"; done\nexec %q "$@"\n' "$tool" >"$work/bin/lax"
    chmod 755 "$work/bin/lax"
    if python3 -I "$bench/lib/findings.py" "$work/bin/lax" "$work/bin/p.fa" protein "$work/bin" >"$work/out"; then fail 'findings: a dropped option went unnoticed'; fi
    grep -q '^an empty record, --strict.*wrong' "$work/out" || fail "findings: $(grep wrong "$work/out")"
fi
printf 'pass: syntax, help, declaration mistakes, values, identities, batch reuse, verdicts, exit status, checkers, hand-worked statistics\n'
