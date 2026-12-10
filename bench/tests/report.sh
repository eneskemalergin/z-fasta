#!/usr/bin/env bash
# Check the report tables and sentences on made-up measurements whose right
# numbers can be worked out by eye; draws nothing and times nothing.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
work="$(mktemp -d /var/tmp/bench-report-check.XXXXXX)"
trap 'rm -f -- "$work"/*; rmdir -- "$work"' EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}
rep() { python3 -I "$here/../lib/report.py" "$work" "$@"; }
row() { tr -s ' ' <<<"$1" | grep -F -- "$2" || true; }

printf 'lane\tlabel\tclass\tlight\tdark\tshape\torder\tversion\n' >"$work/style.tsv"
printf 'z-fasta\tz-fasta\tsubject\t#f\t#f\tcircle\t0\t1.0\nsamtools\tsamtools\tcomplete\t#f\t#f\tsquare\t1\t1.0\nseqtk\tseqtk\tpartial\t#f\t#f\tcross\t2\t1.0\n' >>"$work/style.tsv"
printf 'family\tcase\tsource\tkind\trecords\tbytes\tlabel\tparams\n' >"$work/cases.tsv"
printf 'job\tbig\tbig\treal\t1000\t2147483648\tBig\t-\njob\tsmall\tsmall\treal\t10\t1048576\tSmall\t-\njob\tmade\tmade\tsynthetic\t10\t1048576\tMade\t-\n' >>"$work/cases.tsv"
printf 'many\tbig:n=1\tbig\treal\t1000\t2147483648\tBig\tn=1\nmany\tbig:n=101\tbig\treal\t1000\t2147483648\tBig\tn=101\n' >>"$work/cases.tsv"
head="family case lane wall_ns rss_kib faults instructions cycles cache_misses branch_misses runs load wall_q1_ns wall_q3_ns"
tr ' ' '\t' <<<"$head" >"$work/summary.tsv"
line() { printf '%s\t%s\t%s\t%s\t%s\t10\t2000000\t1000000\t1000\t1000\t3\t0\t%s\t%s\n' "$@" "$(($4 * 98 / 100))" "$(($4 * 104 / 100))" >>"$work/summary.tsv"; }
line job big z-fasta 1000000000 1024; line job big samtools 8000000000 4096; line job big seqtk 500000000 2048
line job small z-fasta 1000000 1024; line job small samtools 2000000 1024
line job made z-fasta 1000000 1024; line job made samtools 100000 1024
line many big:n=1 z-fasta 1000000 1024; line many big:n=101 z-fasta 2000000 1024
line many big:n=1 samtools 5000000 1024; line many big:n=101 samtools 5000000 1024

[[ "$(row "$(rep times job)" '| Big |')" == '| Big | 1,000 | 2.0 GiB | 1.00 s | 8.00 s | 500 ms |' ]] || fail "times: $(rep times job)"
[[ "$(row "$(rep times job)" '| Small |')" == '| Small | 10 | 1 MiB | 1.0 ms | 2.0 ms | - |' ]] || fail "times: $(rep times job)"
[[ "$(row "$(rep times job samtools)" '| Big |')" == '| Big | 1,000 | 2.0 GiB | 8.00 s |' ]] || fail "times of one tool: $(rep times job samtools)"
[[ "$(row "$(rep ratios job time)" '| Big |')" == '| Big | 1,000 | 2.0 GiB | 1.00x | 8.00x | 0.50x |' ]] || fail "ratios: $(rep ratios job time)"
[[ "$(row "$(rep ratios job memory)" '| Big |')" == '| Big | 1,000 | 2.0 GiB | 1.00x | 4.00x | 2.00x |' ]] || fail "memory ratios: $(rep ratios job memory)"
[[ "$(row "$(rep rate job)" '| Big |')" == '| Big | 1,000 | 2.0 GiB | 2,048 | 256 | 4,096 |' ]] || fail "rate: $(rep rate job)"
[[ "$(row "$(rep spread job)" '| Big |')" == '| Big | 1,000 | 2.0 GiB | 3.0% | 3.0% | 3.0% |' ]] || fail "spread: $(rep spread job)"
[[ "$(row "$(rep faults job)" '| Big |')" == '| Big | 1,000 | 2.0 GiB | 10 | 10 | 10 |' ]] || fail "faults: $(rep faults job)"
# Over the real files the lead is the geometric mean of 8x and 2x; the generated file does not count.
[[ "$(rep lead job)" == 'samtools at 4.00x' ]] || fail "lead over the files: $(rep lead job)"
[[ "$(row "$(rep starts many)" z-fasta)" == '| z-fasta | 1.0 ms | 10.00 us |' ]] || fail "starts: $(rep starts many)"
# The partial tool is never the lead, however fast.
[[ "$(rep lead job big)" == 'samtools at 8.00x' ]] || fail "lead: $(rep lead job big)"
[[ "$(rep range job z-fasta time)" == '1.0 ms to 1.00 s' ]] || fail "range: $(rep range job z-fasta time)"
behind="$(rep behind job)"
grep -q 'job, Big.*seqtk takes 0.50x' <<<"$behind" || fail "behind misses a faster tool: $behind"
grep -q 'job, Made.*samtools takes 0.10x' <<<"$behind" || fail "behind misses a generated file: $behind"
[[ "$(grep -c '^- ' <<<"$behind")" == 2 ]] || fail "behind: $behind"
[[ "$(rep behind many)" == 'On none of the timed cases'* ]] || fail "behind on a clean family: $(rep behind many)"
printf 'row\tlabel\texpected\ttool\tcell\tverdict\n0\ta\treject\tz-fasta\trefused\tright\n0\ta\treject\tsamtools\texit 0\twrong\n1\tb\taccept\tsamtools\trefused\trefused\n2\tc\treject\tsamtools\t-\tpolicy\n' >"$work/edges.tsv"
[[ "$(row "$(rep refused)" samtools)" == '| samtools | 1 | 0 | 1 | 0 |' ]] || fail "refused: $(rep refused)"
printf 'z-fasta\tbig\tpass\taccept;groups mean/GC\tbig\tjob\nsamtools\tbig\tpass\taccept;groups mean\tbig\tjob\nseqtk\tbig\tfail\twrong: mean;groups GC\tbig\tjob\n' >"$work/checks.tsv"
[[ "$(row "$(rep fields big)" '| GC |')" == '| GC | yes | - | - |' ]] || fail "fields: $(rep fields big)"
[[ "$(printf 'A\tB\nx\t1\n' | rep tsv lr)" == $'| A   |   B |\n| --- | --: |\n| x   |   1 |' ]] || fail 'tsv'

# A page has one blank line between blocks, and is not written when a piece of
# it failed.
BENCH="$here/.." CACHE="$work" REPO="$work" REPORT_DIR="$work"
die() { printf '%s\n' "$*" >&2; exit 1; }
source "$here/../lib/summary.sh"
whole() { printf 'a\n</picture>\nb\n\n\n%s\n\n' "$(rep lead job)"; }
broken() { printf 'a %s\n' "$(rep value job none z-fasta time 2>/dev/null)"; }
write_page "$work/page" whole
[[ "$(cat "$work/page"; echo .)" == $'a\n</picture>\n\nb\n\nsamtools at 4.00x\n.' ]] || fail "page: $(cat "$work/page")"
if (write_page "$work/page" broken) 2>"$work/err"; then fail 'wrote a page with a failed piece'; fi
grep -q 'page is not written: no value' "$work/err" || fail "message of a failed page: $(cat "$work/err")"
grep -q 'samtools at' "$work/page" || fail 'a failed page took the place of the last one'
printf 'pass: times, start costs, leads, ranges, where another tool is ahead, refusals, fields, multiples, rates, spread, pages\n'
