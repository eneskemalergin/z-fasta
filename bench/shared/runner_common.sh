#!/usr/bin/env bash
# Shared helpers for bench/*/run.sh (after zebrac_runner / tools).
#
# Source this instead of zebrac_runner.sh directly from suite runners.

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    echo "runner_common.sh is a library; source it from a benchmark script." >&2
    exit 1
fi

source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/zebrac_runner.sh"

report_python() {
    if [[ -x "$PROJECT_ROOT/tools/venv/bin/python" ]]; then
        echo "$PROJECT_ROOT/tools/venv/bin/python"
    else
        echo python3
    fi
}

# Reports need more than the standard library, and a system upgrade can leave the venv without it.
check_report_python() {
    "$1" -c 'import matplotlib, pandas, tabulate' 2> /dev/null && return
    echo "error: $1 cannot import matplotlib, pandas, and tabulate; run tools/install.sh" >&2
    return 1
}

ensure_real_data() {
    declare -gA REAL_DATASETS=()
    [[ -f "$DATA_DIR/REAL_Genome.fa" ]] && REAL_DATASETS["Genome"]="$DATA_DIR/REAL_Genome.fa"
    [[ -f "$DATA_DIR/REAL_Transcriptome.fa" ]] && REAL_DATASETS["Transcriptome"]="$DATA_DIR/REAL_Transcriptome.fa"
    [[ -f "$DATA_DIR/REAL_Proteome.fasta" ]] && REAL_DATASETS["Proteome"]="$DATA_DIR/REAL_Proteome.fasta"
    if [[ ${#REAL_DATASETS[@]} -eq 0 ]]; then
        echo "  Fetching REAL_* datasets..."
        bash "$BENCH_ROOT/shared/download_data.sh"
        [[ -f "$DATA_DIR/REAL_Genome.fa" ]] && REAL_DATASETS["Genome"]="$DATA_DIR/REAL_Genome.fa"
        [[ -f "$DATA_DIR/REAL_Transcriptome.fa" ]] && REAL_DATASETS["Transcriptome"]="$DATA_DIR/REAL_Transcriptome.fa"
        [[ -f "$DATA_DIR/REAL_Proteome.fasta" ]] && REAL_DATASETS["Proteome"]="$DATA_DIR/REAL_Proteome.fasta"
    fi
    if [[ ${#REAL_DATASETS[@]} -eq 0 ]]; then
        echo "error: no REAL_* datasets under $DATA_DIR" >&2
        exit 1
    fi
}

# Rebuild when the FASTA or the binary is newer than the index, or the index lacks its name-table footer.
preload_indexes_for_file() {
    local fa="$1"
    [[ -f "$fa" ]] || return 1
    local need_zfi=false
    local rebuilt_zfi=false
    if [[ ! -f "${fa}.zfi" ]] || [[ "$fa" -nt "${fa}.zfi" ]] || [[ "$ZFASTA" -nt "${fa}.zfi" ]]; then
        need_zfi=true
    elif ! tail -c 12 "${fa}.zfi" | grep -q 'ZFNM'; then
        need_zfi=true
    fi
    if $need_zfi; then
        if ! "$ZFASTA" index "$fa" > /dev/null; then
            echo "error: z-fasta index failed for $fa" >&2
            return 1
        fi
        rebuilt_zfi=true
    fi
    if [[ ! -s "${fa}.zfi" ]]; then
        echo "error: missing or empty ${fa}.zfi after preload" >&2
        return 1
    fi
    # Only rebuilt indexes are validated, so reused inputs keep their page-cache state.
    if $rebuilt_zfi; then
        local validation_error
        if ! validation_error="$("$ZFASTA" stats "$fa" 2>&1 >/dev/null)"; then
            echo "error: freshly built ${fa}.zfi failed z-fasta stats validation" >&2
            [[ -n "$validation_error" ]] && printf '%s\n' "$validation_error" >&2
            return 1
        fi
    fi
    if bench_has_tool samtools; then
        if [[ ! -f "${fa}.fai" ]] || [[ "$fa" -nt "${fa}.fai" ]]; then
            if ! "$SAMTOOLS" faidx "$fa" > /dev/null 2>&1; then
                echo "error: samtools faidx failed for $fa" >&2
                return 1
            fi
        fi
        if [[ ! -s "${fa}.fai" ]]; then
            echo "error: missing or empty ${fa}.fai after preload" >&2
            return 1
        fi
    fi
}

preload_real_indexes() {
    bench_require_tool z-fasta
    echo "  Preloading REAL_* indexes (.zfi + .fai)..."
    local fa
    for fa in "${REAL_DATASETS[@]}"; do
        preload_indexes_for_file "$fa"
    done
}

bench_group() {
    local json_out="$1"
    zebrac_run_current_group "$json_out" "$METADATA_JSONL"
    zebrac_clear_commands
}

existing_section_dir() {
    local prefix="$1"
    local dir="$RESULTS_DIR/${prefix}_${TIMESTAMP}"
    if [[ -d "$dir" ]] && compgen -G "${dir}/*.json" > /dev/null; then
        echo "${prefix}_${TIMESTAMP}"
    fi
}

manifest_tool_version() {
    local version
    version="$(bench_tool_version "$1" 2>/dev/null)" || version=unknown
    printf '%s\n' "${version:-unknown}"
}

export_manifest_core_versions() {
    BENCH_VER_ZEBRAC="$(manifest_tool_version zebrac)"
    BENCH_VER_ZFASTA="$(manifest_tool_version z-fasta)"
    BENCH_VER_SAMTOOLS="$(manifest_tool_version samtools)"
    export BENCH_VER_ZEBRAC BENCH_VER_ZFASTA BENCH_VER_SAMTOOLS
}

export_manifest_required_tool_versions() {
    local tool upper ver
    for tool in "$@"; do
        case "$tool" in
            seqtk)
                ver="$(manifest_tool_version seqtk | head -1)"
                export BENCH_VER_SEQTK="${ver:-unknown}"
                ;;
            *)
                upper="${tool^^}"
                export "BENCH_VER_${upper}=$(manifest_tool_version "$tool")"
                ;;
        esac
    done
}

export_manifest_optional_tool_versions() {
    local tool upper
    for tool in "$@"; do
        if bench_has_tool "$tool"; then
            upper="${tool^^}"
            export "BENCH_VER_${upper}=$(bench_tool_version "$tool")"
        fi
    done
}

# Builds the ReleaseFast subject a run times, and declares how, so no suite times a stale `zig-out`.
bench_prepare_subject() {
    echo "Building ReleaseFast benchmark subject..."
    (cd "$PROJECT_ROOT" && zig build -Doptimize=ReleaseFast -Dstrip=true) || return 1
    if [[ "$ZFASTA" == "$PROJECT_ROOT/zig-out/bin/z-fasta" ]]; then
        export BENCH_BUILD_OPTIMIZE=ReleaseFast
        BENCH_BUILD_ZIG_VERSION="$(zig version)"
        BENCH_BUILD_TARGET="$(zig env | sed -n 's/^[[:space:]]*\.target = "\([^" ]*\)",/\1/p')"
        BENCH_BUILD_REVISION=""
        if [[ -z "$(git -C "$PROJECT_ROOT" status --porcelain --untracked-files=normal 2>/dev/null)" ]]; then
            BENCH_BUILD_REVISION="$(git -C "$PROJECT_ROOT" rev-parse HEAD 2>/dev/null)" || BENCH_BUILD_REVISION=""
        fi
        export BENCH_BUILD_ZIG_VERSION BENCH_BUILD_REVISION BENCH_BUILD_TARGET
    fi
}
