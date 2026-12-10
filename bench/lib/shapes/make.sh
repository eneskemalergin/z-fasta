#!/usr/bin/env bash
# Build the synthetic files of synthetic.json, each with its truth .fai and a
# manifest.tsv, under bench/data/synthetic/ID/. The size files differ only in
# bytes, and the records files only in how many records hold the same bytes; in
# each the lengths are spread around their mean as in a real file.
# uneven is records-100k with lines of uneven width.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
catalog="${SHAPES_CATALOG:-$here/synthetic.json}"
root="${SHAPES_ROOT:-$here/../../data/synthetic}"
corpus="${CORPUS_ROOT:-$here/../../data/real}"
usage() {
    cat <<'HELP'
Usage: bash bench/lib/shapes/make.sh ID...|all
ID: a file of synthetic.json. It is kept while its entry there, the generator,
and the pool are unchanged. The pool of bases is a real source, which
bench/lib/corpus/make.sh builds.
Environment: SHAPES_ROOT, SHAPES_CATALOG, CORPUS_ROOT.
HELP
}
die() {
    printf 'error: %s\n' "$*" >&2
    exit 1
}
ids=()
while (($#)); do
    case "$1" in
        -h | --help) usage; exit 0 ;;
        -*) die "unknown option: $1" ;;
        all) mapfile -t -O "${#ids[@]}" ids < <(jq -r '.shapes[].id' "$catalog") ;;
        *) ids+=("$1") ;;
    esac
    shift
done
((${#ids[@]})) || { usage >&2; exit 2; }
pool="$corpus/$(jq -r .pool "$catalog")/whole.fa"
[[ -f "$pool" ]] || die "missing pool $pool; build it with: bash bench/lib/corpus/make.sh $(jq -r .pool "$catalog")"

build() { # id
    local id="$1" bytes symbols shortest longest identity dir file
    IFS=$'\t' read -r BYTES RECORDS WIDTHS ENDINGS < <(jq -r --arg id "$id" \
        '.shapes[] | select(.id == $id) | [.bytes, .records, ((.widths // [60]) | map(tostring) | join(" ")), (.line_endings // "lf")] | @tsv' "$catalog") ||
        die "unknown file: $id"
    export BYTES RECORDS WIDTHS ENDINGS POOL="$pool"
    read -r bytes symbols shortest longest < <(MODE=plan awk -f "$here/records.awk")
    dir="$root/$id" file="$root/$id/whole.fa"
    mkdir -p -- "$dir"
    identity="$({ printf '%s\n' "$BYTES" "$RECORDS" "$WIDTHS" "$ENDINGS" "$(stat -c%s -- "$pool")"; cat -- "$here/records.awk"; } | cksum | cut -d' ' -f1)"
    if [[ -f "$file" && "$(stat -c%s -- "$file")" == "$bytes" && -f "$dir/manifest.tsv" && "$(cat "$dir/made.key" 2>/dev/null)" == "$identity" ]]; then
        printf 'fresh: %s\n' "$id"
        return
    fi
    rm -f -- "$dir/made.key"
    awk -f "$here/records.awk" >"$file.part"
    [[ "$(stat -c%s -- "$file.part")" == "$bytes" ]] || die "unexpected size: $file.part"
    # A file whose lines differ in width has no .fai.
    if [[ "$WIDTHS" == *" "* ]]; then
        rm -f -- "$file.fai"
    else
        OUT="$file.fai.part" awk -f "$here/../corpus/fai.awk" <"$file.part" >/dev/null || die "no .fai for $file"
        mv -- "$file.fai.part" "$file.fai"
    fi
    mv -- "$file.part" "$file"
    {
        printf 'source\tfile\trecords\tbytes\tsymbols\tmin_len\tmax_len\n'
        printf '%s\twhole.fa\t%s\t%s\t%s\t%s\t%s\n' "$id" "$RECORDS" "$bytes" "$symbols" "$shortest" "$longest"
    } >"$dir/manifest.tsv"
    printf '%s\n' "$identity" >"$dir/made.key"
    printf 'made: %s, %s records, %s bytes\n' "$id" "$RECORDS" "$bytes"
}
# Four at a time.
running=0 failed=0
for id in "${ids[@]}"; do
    ((running < 4)) || { wait -n || failed=1; running=$((running - 1)); }
    (build "$id") &
    running=$((running + 1))
done
while ((running)); do wait -n || failed=1; running=$((running - 1)); done
exit "$failed"
