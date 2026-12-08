#!/usr/bin/env bash
# Build the real-data corpus: fetch each pinned FASTA file whole and write its
# truth beside it, a .fai computed without z-fasta, and one manifest.tsv.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
catalog="${CORPUS_CATALOG:-$here/real-data.json}"
root="${CORPUS_ROOT:-$here/../../data/real}"
usage() {
    cat <<'HELP'
Usage: bash bench/lib/corpus/make.sh SOURCE...
SOURCE: an ID from real-data.json, or "all"

Output per source, under bench/data/real/ID/, kept while manifest.tsv is there:
  whole.fa  whole.fa.fai  manifest.tsv
  manifest.tsv: source file records bytes symbols min_len max_len
A missing file is downloaded, resumed when a transfer breaks, and kept only
when its size and SHA-256 are the catalogue's. A file already in place is
checked, never fetched again. UniProt keeps one address for every release, so
an old pin there can stop matching what the address serves.
Environment: CORPUS_ROOT, CORPUS_CATALOG.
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
        all) mapfile -t -O "${#ids[@]}" ids < <(jq -r '.sources[].id' "$catalog") ;;
        *) ids+=("$1") ;;
    esac
    shift
done
((${#ids[@]})) || { usage >&2; exit 2; }

# Fetch URL into FILE.gz.part, resuming from its current size, and unpack it.
fetch_file() { # file url
    local file="$1" url="$2" have last=-1 stalls=0
    printf 'fetch: %s\n' "$url"
    # Servers drop long transfers; retry while each attempt makes progress.
    until curl --fail --location --silent --show-error --proto '=https' --speed-limit 1024 --speed-time 60 \
        --continue-at - --output "$file.gz.part" "$url"; do
        have="$(stat -c%s -- "$file.gz.part" 2>/dev/null || echo 0)"
        if ((have > last)); then stalls=0; else stalls=$((stalls + 1)); fi
        last="$have"
        ((stalls < 5)) || die "download stopped at $have bytes: $url"
    done
    gzip -dc -- "$file.gz.part" >"$file.part" || die "broken gzip: $file.gz.part"
    rm -- "$file.gz.part"
    mv -- "$file.part" "$file"
}
# The file is on disk with the size its manifest records, and has its .fai.
fresh() { # directory
    local bytes
    [[ -f "$1/manifest.tsv" && -f "$1/whole.fa" && -f "$1/whole.fa.fai" ]] || return 1
    bytes="$(awk -F'\t' '$2 == "whole.fa" { print $4 }' "$1/manifest.tsv")"
    [[ "$(stat -c%s -- "$1/whole.fa")" == "$bytes" ]]
}
build() {
    local id="$1" dir file url bytes sha got records symbols low high
    IFS=$'\t' read -r url bytes sha < <(jq -r --arg id "$id" '.sources[] | select(.id == $id) | [.url, .bytes, .sha256] | @tsv' "$catalog") ||
        die "unknown source: $id"
    dir="$root/$id" file="$root/$id/whole.fa"
    mkdir -p -- "$dir"
    if fresh "$dir"; then
        printf 'fresh: %s\n' "$id"
        return
    fi
    [[ -f "$file" ]] || fetch_file "$file" "$url"
    got="$(stat -c%s -- "$file")"
    [[ "$got" == "$bytes" ]] || die "size mismatch: $file has $got bytes, the catalogue $bytes"
    got="$(sha256sum <"$file")"
    [[ "${got%% *}" == "$sha" ]] || die "SHA-256 mismatch: $file has ${got%% *}"
    read -r records symbols low high < <(OUT="$file.fai.part" awk -f "$here/fai.awk" <"$file") || die "no .fai for $file"
    mv -- "$file.fai.part" "$file.fai"
    {
        printf 'source\tfile\trecords\tbytes\tsymbols\tmin_len\tmax_len\n'
        printf '%s\twhole.fa\t%s\t%s\t%s\t%s\t%s\n' "$id" "$records" "$bytes" "$symbols" "$low" "$high"
    } >"$dir/manifest.tsv.part"
    mv -- "$dir/manifest.tsv.part" "$dir/manifest.tsv"
    printf 'made: %s, %s records, %s bytes\n' "$id" "$records" "$bytes"
}
for id in "${ids[@]}"; do build "$id"; done
