#!/usr/bin/env bash
# Check the truth .fai, the corpus builder, and the generated files on tiny
# local inputs; never contacts a dataset server.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
lib="$here/../lib"
work="$(mktemp -d /var/tmp/bench-corpus-check.XXXXXX)"
export CORPUS_ROOT="$work/real" SHAPES_ROOT="$work/made" CORPUS_CATALOG="$work/corpus.json" SHAPES_CATALOG="$work/shapes.json"
cleanup() {
    rm -f -- "$work"/real/*/* "$work"/made/*/* "$work"/*.json "$work"/in "$work"/fai "$work"/err
    rmdir -- "$work"/real/* "$work"/made/* "$work/real" "$work/made" "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}
# fai CONTENT -> the .fai rows, or "refused".
fai() {
    printf "$1" >"$work/in"
    if OUT="$work/fai" awk -f "$lib/corpus/fai.awk" <"$work/in" >/dev/null 2>"$work/err"; then tr '\t\n' ' ;' <"$work/fai"; else printf 'refused'; fi
}
expect() { [[ "$(fai "$1")" == "$2" ]] || fail "$3: got $(fai "$1")"; }
expect '>a x\nACGT\nAC\n>b\nGG\n' 'a 6 5 4 5;b 2 16 2 3;' 'two records'
expect '>a\r\nACGT\r\nAC\r\n' 'a 6 4 4 6;' 'CRLF lines'
expect '>a\nACGT\n>a\nGG\n' 'a 4 3 4 5;a 2 11 2 3;' 'a repeated name keeps both rows'
expect '>a\nACGT\nACGTA\n' refused 'a longer line'
expect '>a\nACGT\nAC\nACGT\n' refused 'a short line before the last'
expect '>a\nACGT\r\nACGT\n' refused 'mixed line endings'
expect 'ACGT\n>a\nACGT\n' refused 'sequence before the first header'
expect '>a\n\nACGT\n' refused 'a blank line'

# A file in place is checked by size and SHA-256 and never fetched.
mkdir -p -- "$work/real/tiny"
printf '>r1\nACGTACGTACGTACGT\n>r2\nGGGGTTTTCCCCAAAA\n' >"$work/real/tiny/whole.fa"
sum="$(sha256sum <"$work/real/tiny/whole.fa")"
catalog() { jq -n --arg s "$1" --argjson b "$2" '{sources: [{id: "tiny", release: "test", url: "https://fixture.invalid/x.gz", bytes: $b, sha256: $s}]}' >"$CORPUS_CATALOG"; }
bytes="$(stat -c%s -- "$work/real/tiny/whole.fa")"
catalog "${sum%% *}" "$bytes"
[[ "$(bash "$lib/corpus/make.sh" tiny)" == "made: tiny, 2 records, $bytes bytes" ]] || fail 'a file in place was not taken'
[[ "$(sed -n 2p "$work/real/tiny/manifest.tsv" | tr '\t' ' ')" == "tiny whole.fa 2 $bytes 32 16 16" ]] || fail 'manifest row'
[[ "$(bash "$lib/corpus/make.sh" tiny)" == 'fresh: tiny' ]] || fail 'a complete source was built again'
rm -- "$work/real/tiny/manifest.tsv"
catalog "${sum%% *}" 1
if bash "$lib/corpus/make.sh" tiny >/dev/null 2>"$work/err"; then fail 'accepted a wrong size'; fi
grep -q 'size mismatch' "$work/err" || fail 'size message'
catalog 0000 "$bytes"
if bash "$lib/corpus/make.sh" tiny >/dev/null 2>"$work/err"; then fail 'accepted a wrong checksum'; fi
grep -q 'SHA-256 mismatch' "$work/err" || fail 'checksum message'

# Generated files: the size asked for, every record, the declared layout.
printf '>p\n' >"$work/real/tiny/whole.fa"
awk 'BEGIN { srand(1); for (i = 0; i < 60000; i++) { s = ""; for (j = 0; j < 60; j++) s = s substr("ACGT", 1 + int(rand() * 4), 1); print s } }' >>"$work/real/tiny/whole.fa"
jq -n '{pool: "tiny", shapes: [{id: "even", bytes: 20000, records: 10}, {id: "crlf", bytes: 20000, records: 10, line_endings: "crlf"},
    {id: "one", bytes: 20000, records: 10, widths: [0]}, {id: "uneven", bytes: 20000, records: 10, widths: [60, 47, 71]}]}' >"$SHAPES_CATALOG"
bash "$lib/shapes/make.sh" all >/dev/null || fail 'shapes were not built'
for id in even crlf one uneven; do
    file="$work/made/$id/whole.fa"
    [[ "$(grep -c '^>' "$file")" == 10 ]] || fail "$id: records"
    size="$(stat -c%s -- "$file")"
    ((size <= 20000 && size > 19000)) || fail "$id: $size bytes"
    [[ "$(sed -n 2p "$work/made/$id/manifest.tsv" | cut -f4)" == "$size" ]] || fail "$id: manifest size"
done
fai="$work/made/even/whole.fa.fai"
[[ "$(cut -f1 "$fai" | sort -u | wc -l) $(cut -f2 "$fai" | sort -u | wc -l)" == '10 10' ]] || fail 'even: a name or a length twice'
[[ "$(sed -n 2p "$work/made/even/manifest.tsv" | cut -f5-)" == "$(sort -nk2,2 "$fai" | awk '{ s += $2; if (NR == 1) low = $2 } END { print s "\t" low "\t" $2 }')" ]] || fail 'even: symbols, shortest, or longest'
[[ "$(sed -n 2p "$work/made/even/whole.fa" | wc -c)" == 61 ]] || fail 'even: line width'
[[ "$(grep -c $'\r$' "$work/made/crlf/whole.fa")" == "$(wc -l <"$work/made/crlf/whole.fa")" ]] || fail 'crlf: a line without CR'
[[ "$(wc -l <"$work/made/one/whole.fa")" == 20 ]] || fail 'one: more than one line per record'
[[ -f "$work/made/even/whole.fa.fai" && ! -e "$work/made/uneven/whole.fa.fai" ]] || fail 'a .fai where there is none, or none where there is one'
[[ "$(bash "$lib/shapes/make.sh" even)" == 'fresh: even' ]] || fail 'an unchanged file was built again'
printf 'pass: truth .fai, corpus size, checksum, manifest, reuse, generated sizes, records, names, lengths, line layouts\n'
