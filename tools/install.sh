#!/usr/bin/env bash
# Install the tools the benchmarks need, at the versions in versions.sh. Each
# goes to tools/.local/NAME-VERSION with a link in tools/bin, so what is
# installed is what its folder says. Nothing outside tools/ changes.
#   tools/install.sh all | NAME...    install what is missing
#   tools/install.sh --check          say what is missing, and fail if anything is
# Names: samtools bedtools seqkit seqtk fastahack zebrac python (pyfaidx, Matplotlib)
set -euo pipefail
TOOLS="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
JOBS="${JOBS:-4}"
# shellcheck source=versions.sh
source "$TOOLS/versions.sh"
ALL=(samtools bedtools seqkit seqtk fastahack zebrac python)
WORK=""
die() { printf 'error: %s\n' "$*" >&2; exit 1; }
# The build directory goes entry by entry, never through a link, and only when
# it is the one this run made.
clean() {
    local path
    [[ "$WORK" == /var/tmp/z-fasta-tools.* && -d "$WORK" && ! -L "$WORK" ]] || return 0
    while IFS= read -r -d '' path; do
        if [[ -d "$path" && ! -L "$path" ]]; then rmdir -- "$path"; else rm -f -- "$path"; fi
    done < <(find -P "$WORK" -xdev -depth -print0)
    WORK=""
}
trap clean EXIT
version_of() { local v="${1^^}_VERSION"; printf '%s\n' "${!v}"; }
python_ready() {
    "$TOOLS/venv/bin/python" -I -c 'import sys, matplotlib, pyfaidx; sys.exit((matplotlib.__version__, pyfaidx.__version__) != tuple(sys.argv[1:]))' "$MATPLOTLIB_VERSION" "$PYFAIDX_VERSION" 2>/dev/null
}
installed() { if [[ "$1" == python ]]; then python_ready; else [[ -x "$TOOLS/.local/$1-$(version_of "$1")/$1" && "$TOOLS/bin/$1" -ef "$TOOLS/.local/$1-$(version_of "$1")/$1" ]]; fi; }
# Downloads and unpacks one release into WORK.
fetch() { # url sha256
    curl --fail --location --retry 3 --silent --show-error --proto '=https' --output "$WORK/archive" "$1"
    [[ "$(sha256sum <"$WORK/archive")" == "$2  -" ]] || die "SHA-256 mismatch: $1"
    tar -xf "$WORK/archive" -C "$WORK"
}
# Builds one tool in WORK and prints the path of its program.
build() {
    local v hub=https://github.com
    v="$(version_of "$1")"
    case "$1" in
        samtools)
            fetch "$hub/samtools/samtools/releases/download/$v/samtools-$v.tar.bz2" "$SAMTOOLS_SHA256"
            (cd "$WORK/samtools-$v" && ./configure --quiet --without-curses --disable-bz2 --disable-lzma --disable-libcurl CFLAGS='-O3 -march=native' && make -s -j "$JOBS" samtools) >&2
            echo "$WORK/samtools-$v/samtools" ;;
        bedtools)
            fetch "$hub/arq5x/bedtools2/releases/download/v$v/bedtools-$v.tar.gz" "$BEDTOOLS_SHA256"
            make -s -C "$WORK/bedtools2" -j "$JOBS" bin/bedtools >&2
            echo "$WORK/bedtools2/bin/bedtools" ;;
        seqkit)
            fetch "$hub/shenwei356/seqkit/releases/download/v$v/seqkit_linux_amd64.tar.gz" "$SEQKIT_SHA256"
            echo "$WORK/seqkit" ;;
        seqtk)
            fetch "$hub/lh3/seqtk/archive/refs/tags/v$v.tar.gz" "$SEQTK_SHA256"
            make -s -C "$WORK/seqtk-$v" CFLAGS='-O3 -march=native' >&2
            echo "$WORK/seqtk-$v/seqtk" ;;
        fastahack)
            fetch "$hub/ekg/fastahack/archive/refs/tags/v$v.tar.gz" "$FASTAHACK_SHA256"
            make -s -C "$WORK/fastahack-$v" CXXFLAGS='-O3 -march=native -D_FILE_OFFSET_BITS=64' fastahack >&2
            echo "$WORK/fastahack-$v/fastahack" ;;
        zebrac)
            fetch "$hub/eneskemalergin/zebrac/releases/download/v$v/zebrac-v$v-x86_64-linux.tar.gz" "$ZEBRAC_SHA256"
            echo "$WORK/zebrac" ;;
    esac
}
install_one() {
    local home program
    mkdir -p -- "$TOOLS/bin"
    if [[ "$1" == python ]]; then
        # A venv outlives the Python it was made with, and then has no pip.
        "$TOOLS/venv/bin/python" -m pip --version >/dev/null 2>&1 || python3 -m venv --clear "$TOOLS/venv"
        "$TOOLS/venv/bin/python" -m pip install --quiet --disable-pip-version-check --no-cache-dir "matplotlib==$MATPLOTLIB_VERSION" "pyfaidx==$PYFAIDX_VERSION"
        ln -sfn -- ../venv/bin/faidx "$TOOLS/bin/faidx"
        return
    fi
    home="$TOOLS/.local/$1-$(version_of "$1")" WORK="$(mktemp -d /var/tmp/z-fasta-tools.XXXXXX)"
    program="$(build "$1" 2>"$WORK/log")" || { tail -20 "$WORK/log" >&2; die "$1 did not build"; }
    mkdir -p -- "$home"
    install -m 755 -- "$program" "$home/$1"
    ln -sfn -- "../.local/$1-$(version_of "$1")/$1" "$TOOLS/bin/$1"
    clean
}
(($#)) || { sed -n '2,/^set /p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 2; }
[[ "$1" != all ]] || set -- "${ALL[@]}"
if [[ "$1" == --check ]]; then
    missing=()
    for name in "${ALL[@]}"; do installed "$name" || missing+=("$name"); done
    ((${#missing[@]} == 0)) || die "not installed at the pinned version: ${missing[*]} (tools/install.sh all)"
    exit 0
fi
[[ "$(uname -sm)" == 'Linux x86_64' ]] || die 'the benchmark tools are set up for Linux x86-64 only'
for name; do
    [[ " ${ALL[*]} " == *" $name "* ]] || die "unknown tool: $name"
    installed "$name" || { printf 'installing %s\n' "$name"; install_one "$name"; }
    installed "$name" || die "$name was installed and is not ready"
done
