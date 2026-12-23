#!/usr/bin/env bash
# Benchmark core, sourced by bench/FEATURE/run.sh. A feature declares its tools
# (lane), its jobs (family), their commands and inputs, and a fact function
# that judges an answer. This file checks every answer, times the tools that
# were right, keeps both until something they depend on changes, and has the
# feature's README written. Modes: run.sh help.
set -euo pipefail
export LC_ALL=C
# Record names may hold any character, & included.
shopt -u patsub_replacement 2>/dev/null || true
# Tools get broken input on purpose. A limit of one byte keeps a crash from
# leaving a core file and from reaching the system's crash handler.
prlimit --pid "$$" --core=1:1

BENCH="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
REPO="$(dirname -- "$BENCH")"
FEATURE_DIR="$(cd -- "$(dirname -- "$0")" && pwd)"
FEATURE="$(basename -- "$FEATURE_DIR")"
RESULTS="$FEATURE_DIR/results"
DATA="$BENCH/data"
CACHE="$BENCH/cache"
ZEXEC="$CACHE/zexec"
ZEBRAC="$REPO/tools/bin/zebrac"
# The z-fasta measured; ZFASTA=PATH takes a build kept elsewhere as it is.
ZFASTA_DEFAULT="$REPO/zig-out/bin/z-fasta"
ZFASTA="${ZFASTA:-$ZFASTA_DEFAULT}"
BENCH_CPU="${BENCH_CPU:-3}"
# The kernel slows a writer down when its group has much that is not on the disk
# yet, and how much is a share of this limit: with 4G, less than an index of 35 MB.
BENCH_MEM="${BENCH_MEM:-8G}"
# A timed tool goes before the other programs on its CPU. Behind one of them, a
# run of half a millisecond takes three.
BENCH_LIMITS=(-p CPUQuota=100% -p CPUWeight=10000 -p "MemoryMax=$BENCH_MEM")
BENCH_JOBS="${BENCH_JOBS:-4}"

# Every tool: name, path, its pin in tools/versions.sh, light and dark color,
# marker, label. This order is the order of every table and figure. A color
# follows the tool's language: Zig orange, rust reds, grays for C, magentas for
# C++, Go's cyan, Python's blue. Every pair stays apart under red-green color
# deficiency, and the markers differ too. z-fasta on its other index format, or
# through its package, is a paler orange with a marker of its own.
declare -A TOOL_PATH TOOL_PIN TOOL_STYLE TOOL_LABEL
TOOLS=()
while read -r name path pin light dark shape label; do
    TOOLS+=("$name") TOOL_PATH[$name]="$REPO/$path" TOOL_PIN[$name]="$pin" TOOL_STYLE[$name]="$light"$'\t'"$dark"$'\t'"$shape" TOOL_LABEL[$name]="$label"
done <<'TABLE'
z-fasta zig-out/bin/z-fasta - #f7a41d #f7a41d circle z-fasta
z-fasta-fai zig-out/bin/z-fasta - #f7a41d #f7a41d hexagon z-fasta .fai
z-fasta-zfi zig-out/bin/z-fasta - #f7a41d #f7a41d triangle-right z-fasta .zfi
z-fasta-package zig-out/bin/z-fasta-library - #f7a41d #f7a41d hexagon z-fasta package
noodles bench/cache/adapters/noodles-adapter NOODLES_VERSION #e74d0a #fa5654 diamond noodles
rust-bio bench/cache/adapters/rust-bio-adapter RUSTBIO_VERSION #8d2b00 #aa4e00 triangle rust-bio
samtools tools/bin/samtools SAMTOOLS_VERSION #828282 #d7d9dc square samtools
seqtk tools/bin/seqtk SEQTK_VERSION #394956 #5a6576 cross seqtk
bedtools tools/bin/bedtools BEDTOOLS_VERSION #b701a1 #ca31b3 pentagon bedtools
fastahack tools/bin/fastahack FASTAHACK_VERSION #500030 #fa87f1 triangle-down fastahack
seqkit tools/bin/seqkit SEQKIT_VERSION #27b3e8 #5aacac star SeqKit
pyfaidx tools/bin/faidx PYFAIDX_VERSION #4061e6 #7e70f1 plus pyfaidx
TABLE
for name in z-fasta z-fasta-fai z-fasta-zfi; do TOOL_PATH[$name]="$ZFASTA"; done

# Measured runs by input size, after one warmup; odd, since the median of an
# even count would be the upper middle value. A family whose cost does not
# follow the size says its own (repeat). BENCH_RUNS=N overrides both, without a
# warmup, for a quick look; the report shows the number.
runs_for() { # family bytes
    if [[ -n "${BENCH_RUNS:-}" ]]; then echo "$BENCH_RUNS"
    elif [[ -v "FAM_RUNS[$1]" ]]; then echo "${FAM_RUNS[$1]}"
    elif (($2 < 32 << 20)); then echo 21
    elif (($2 < 700 << 20)); then echo 7
    else echo 3; fi
}
WARMUPS=$([[ -n "${BENCH_RUNS:-}" ]] && echo 0 || echo 1)

# --- declarations -------------------------------------------------------------
LANES=() FAMILIES=() FIGURES=() JOB="" CUR=""
declare -A LANE_CLASS LANE_NOTE DESCRIBE CMD OUTS OUT_STD
declare -A FAM_DESC FAM_LANES FAM_INPUTS FAM_VARY FAM_RUNS
job() { JOB="$1"; }
describe() { DESCRIBE[$1]="$2"; } # source, in a reader's words
# z-fasta reads and writes two index formats, and a page says which one a number is about.
label() { TOOL_LABEL[$1]="$2"; } # lane text
lane() { # name subject|complete|partial [note]
    [[ -v "TOOL_PATH[$1]" ]] || die "lane $1 is not a known tool"
    LANES+=("$1") LANE_CLASS[$1]="$2" LANE_NOTE[$1]="${3:-}"
}
family() { FAMILIES+=("$1") CUR="$1" FAM_DESC[$1]="$2" FAM_LANES[$1]="" FAM_INPUTS[$1]="" FAM_VARY[$1]=""; } # name description
# command LANE "TEMPLATE" [outputs=SUFFIX] [stdout=SUFFIX]: how LANE does the
# current family's job; the lane joins the family. A command that names {link}
# runs on a fresh link to its input, since an index is written beside the file
# it describes; outputs= is the file it leaves there, {link}SUFFIX, and stdout=
# sends its output to one, so that every tool of a batch ends with a file.
command() {
    local key="$CUR|$1" arg
    FAM_LANES[$CUR]+="$1 " CMD[$key]="$2" OUTS[$key]="" OUT_STD[$key]=""
    for arg in "${@:3}"; do
        case "$arg" in outputs=*) OUTS[$key]="${arg#*=}" ;; stdout=*) OUT_STD[$key]="${arg#*=}" ;; *) die "command: unknown option $arg" ;; esac
    done
}
vary() { FAM_VARY[$CUR]="$1 ${2//,/ }"; } # NAME V1,V2,...: a case per value on every input
repeat() { FAM_RUNS[$CUR]="$1"; }
input() { FAM_INPUTS[$CUR]+="${1//,/ } "; } # sources, comma-separated
figure() { FIGURES+=("$1|$2|$3|$4"); }      # KIND STEM TITLE SPEC, drawn by plot.py
# shellcheck source=sources.sh
source "$BENCH/lib/sources.sh"

# --- log ------------------------------------------------------------------------
STAGE=run N_TIMED=0 N_CACHED=0
log() { printf '%(%H:%M:%S)T %-7s %-5s %s\n' -1 "$1" "$2" "$3" >&2; } # stage tag message
die() { log "$STAGE" STOP "$*"; exit 1; }
duration() { if (($1 >= 60)); then printf '%d min %d s' $(($1 / 60)) $(($1 % 60)); else printf '%d s' "$1"; fi; }

# --- identities -------------------------------------------------------------------
# A file is its size, time, and inode; a program its size and contents, so the
# same bytes built again keep their checks and timings.
fileid() { TZ=UTC stat -L -c '%s:%y:%i' -- "$@" | paste -sd, -; }
binid() { printf '%s:%s\n' "$(stat -L -c %s -- "$1")" "$(cksum <"$1" | cut -d' ' -f1)"; }
# A committed z-fasta is the source it is built from and the compiler, so a new
# version number keeps every result; any other is its binary.
zfasta_id() {
    if [[ "$ZFASTA" == "$ZFASTA_DEFAULT" && -z "$(git -C "$REPO" status --porcelain -- src build.zig)" ]]; then
        printf '%s:%s:zig-%s\n' "$(git -C "$REPO" rev-parse --short=12 HEAD:src)" "$(git -C "$REPO" rev-parse --short=12 HEAD:build.zig)" "$(zig version)"
    else
        binid "$ZFASTA"
    fi
}
# What a reader is told was measured: the release, or the commit after it. A
# version without a tag is the release being made.
zfasta_label() {
    local version
    version="$("$ZFASTA" --version | awk '{ print $2 }')"
    if [[ "$ZFASTA" != "$ZFASTA_DEFAULT" ]]; then echo "$version, a separate build"
    elif [[ -n "$(git -C "$REPO" status --porcelain -- src build.zig)" ]]; then echo "$version, with uncommitted changes"
    elif ! git -C "$REPO" rev-parse -q --verify "refs/tags/v$version" >/dev/null || git -C "$REPO" diff --quiet "v$version" HEAD -- src build.zig; then echo "$version"
    else echo "$version, at $(git -C "$REPO" log -1 --format=%h -- src build.zig)"; fi
}
version_of() { # lane
    local pin="${TOOL_PIN[$1]}"
    if [[ "$pin" == - ]]; then "$ZFASTA" --version | awk '{ print $2 }'; else (source "$REPO/tools/versions.sh"; printf '%s\n' "${!pin}"); fi
}
# A lane in a family is its program and its command. Read once per run.
declare -A LANE_ID=()
CHECK_ID=""
read_ids() {
    local key name
    local -A program=()
    for key in "${!CMD[@]}"; do
        name="${key#*|}"
        [[ -v "program[$name]" ]] || program[$name]="$(if [[ "${TOOL_PATH[$name]}" == "$ZFASTA" ]]; then zfasta_id; else binid "${TOOL_PATH[$name]}"; fi)"
        LANE_ID[$key]="${program[$name]}#$(printf '%s>%s' "${CMD[$key]}" "${OUT_STD[$key]}" | cksum | cut -d' ' -f1)"
    done
    # A verdict also depends on the code that gives it: observe, the functions
    # the feature names in CHECK_CODE, and the checkers they run.
    CHECK_ID="$({ declare -f observe reject_code $CHECK_CODE; cat -- "$BENCH"/lib/{requests,zfi,facts}.py; } | cksum | cut -d' ' -f1)"
}
CHECK_CODE=fact

# --- cases ------------------------------------------------------------------------
# A source is one FASTA file, whole.fa, in its own directory with its truth.
kind_of() { if [[ -d "$DATA/real/$1" ]]; then echo real; else echo synthetic; fi; }
fasta_of() { printf '%s/%s/%s/whole.fa\n' "$DATA" "$(kind_of "$1")" "$1"; }
facts_of_source() { awk -F'\t' 'NR == 2 { print $3, $4 }' "$DATA/$(kind_of "$1")/$1/manifest.tsv"; } # -> records bytes
# The .zfi of a FASTA, in bench/cache beside a link to it, so the corpus holds
# only what the other tools read.
zfi_link() { printf '%s/zfi/%s\n' "$CACHE" "${1#"$BENCH"/}"; } # fasta
# Every case: family, case id, paths, records, bytes, source, kind, parameters.
# The paths are the FASTA and what else the answer depends on: a feature adds
# its indexes and request lists in case_paths, and values for its commands'
# placeholders in case_params. CASES=REGEX keeps the ids it matches.
cases() {
    local fam src fasta records bytes vname vals v params paths id
    for fam in "${FAMILIES[@]}"; do
        read -r vname vals <<<"${FAM_VARY[$fam]}"
        for src in ${FAM_INPUTS[$fam]}; do
            fasta="$(fasta_of "$src")"
            read -r records bytes < <(facts_of_source "$src") || die "missing input $src (bench/lib/corpus/make.sh, bench/lib/shapes/make.sh)"
            for v in ${vals:--}; do
                id="$src${vname:+:$vname=$v}" params="${vname:+$vname=$v}" paths="$fasta"
                [[ -z "${CASES:-}" || "$id" =~ $CASES ]] || continue
                if declare -F case_params >/dev/null; then params+="${params:+;}$(case_params "$fam" "$src" "$v")"; fi
                if declare -F case_paths >/dev/null; then paths="$(case_paths "$fam" "$fasta" "$src" "$v")"; fi
                printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$fam" "$id" "$paths" "$records" "$bytes" "$src" "$(kind_of "$src")" "${params:--}"
            done
        done
    done
}
# A command with its values: {bin}, {in} (the FASTA, its .fai beside it), {zfi}
# (a link to it with only a .zfi beside it), {link} (LINK), and each parameter.
expand() { # family lane paths params
    local t="${CMD[$1|$2]}" fasta="${3%% *}" kv
    t="${t//\{bin\}/${TOOL_PATH[$2]}}" t="${t//\{in\}/$fasta}" t="${t//\{link\}/${LINK:-LINK}}"
    [[ "$t" != *"{zfi}"* ]] || t="${t//\{zfi\}/$(zfi_link "$fasta")}"
    if [[ "$4" != - ]]; then for kv in ${4//;/ }; do t="${t//\{${kv%%=*}\}/${kv#*=}}"; done; fi
    printf '%s\n' "$t"
}

# --- builds -----------------------------------------------------------------------
build_subject() { [[ "$ZFASTA" != "$ZFASTA_DEFAULT" ]] || (cd "$REPO" && zig build -Doptimize=ReleaseFast -Dcpu=x86_64_v3); }
prepare() {
    STAGE=build
    local c name p
    for c in jq gawk systemd-run taskset cksum zig cargo; do builtin command -v "$c" >/dev/null || die "$c not found"; done
    [[ -x "$ZEBRAC" ]] || die "zebrac is not installed: tools/install.sh all"
    read -r p </proc/sys/kernel/perf_event_paranoid
    ((p <= 2)) || die "perf_event_paranoid is $p; zebrac needs 2 or lower"
    mkdir -p -- "$CACHE/adapters" "$RESULTS"
    build_subject
    [[ -x "$ZEXEC" && ! "$BENCH/lib/zexec.zig" -nt "$ZEXEC" ]] ||
        zig build-exe "$BENCH/lib/zexec.zig" -OReleaseSmall -fstrip -fsingle-threaded -target x86_64-linux-none -femit-bin="$ZEXEC"
    if [[ ! -x "$CACHE/adapters/noodles-adapter" || -n "$(find "$REPO"/tools/wrappers/{src,Cargo.toml,Cargo.lock} -newer "$CACHE/adapters/noodles-adapter" -print -quit)" ]]; then
        log build RUN "the noodles and rust-bio adapters"
        CARGO_HOME="$CACHE/cargo-home" CARGO_TARGET_DIR="$CACHE/cargo-target" RUSTFLAGS="-C target-cpu=native" \
            cargo build --quiet --locked --release --jobs "$BENCH_JOBS" --manifest-path "$REPO/tools/wrappers/Cargo.toml"
        install -m 755 "$CACHE"/cargo-target/release/{noodles,rust-bio}-adapter "$CACHE/adapters/"
    fi
    if declare -F feature_prepare >/dev/null; then feature_prepare; fi
    for name in "${LANES[@]}"; do [[ -x "${TOOL_PATH[$name]}" ]] || die "$name is not installed: tools/install.sh all"; done
}
# Writes the .zfi of each FASTA on stdin with the current z-fasta; the file
# changes only when its bytes do, so an unchanged format keeps every result.
make_zfi() {
    local fasta link key id
    id="$(zfasta_id)"
    while IFS= read -r fasta; do
        link="$(zfi_link "$fasta")" key="$id $(fileid "$fasta")"
        [[ ! -f "$link.zfi" || "$(cat "$link.key" 2>/dev/null)" != "$key" ]] || continue
        mkdir -p -- "${link%/*}"
        ln -sfn -- "$fasta" "$link"
        ln -sfn -- "$fasta" "${link%/*}/new.fa"
        "$ZFASTA" index "${link%/*}/new.fa" >/dev/null 2>&1 || die "z-fasta could not index $fasta"
        if cmp -s -- "${link%/*}/new.fa.zfi" "$link.zfi"; then rm -f -- "${link%/*}/new.fa.zfi"; else mv -- "${link%/*}/new.fa.zfi" "$link.zfi"; fi
        rm -f -- "${link%/*}/new.fa"
        printf '%s\n' "$key" >"$link.key"
    done
}

# --- checks -----------------------------------------------------------------------
# One run of a lane, judged by the feature's fact: "accept" when the answer is
# right, "wrong: WHAT" when it is not and the tool exits 0, "reject" with the
# code it named when it exits with an error; more facts may follow on their own
# lines. fact reads the lane's output on stdin, and LANE, FAMILY, IN (the
# paths), PARAMS, RC, ERR (its stderr), LINK (its link, output files beside
# it), and EXPECTED on an edge case. Sets OBS_RC, OBS_VALUE, and OBS_BROKEN,
# which is nonzero when the checker itself failed.
OBS_RC=0 OBS_VALUE="" OBS_BROKEN=0
observe() { # lane family paths params [expected]
    local name="$1" fam="$2" key="$2|$1" work link="" rc=0
    local -a st
    work="$(mktemp -d "/var/tmp/bench-$FEATURE.XXXXXX")"
    fact_of() { LANE="$name" FAMILY="$fam" IN="$paths" PARAMS="$params" RC="$rc" ERR="$work/err" LINK="$link" EXPECTED="$expected" fact; }
    local paths="$3" params="$4" expected="${5:-}"
    OBS_BROKEN=0
    set +e
    # The groups keep the shell's own note about a crash out of the log.
    if [[ "${CMD[$key]}" == *"{link}"* ]]; then
        link="$work/input.fa"
        ln -s -- "${paths%% *}" "$link"
        { $(LINK="$link" expand "$fam" "$name" "$paths" "$params") >"${OUT_STD[$key]:+$link}${OUT_STD[$key]:-/dev/null}" 2>"$work/err"; } 2>/dev/null
        rc=$?
        (set -e; fact_of </dev/null) >"$work/value" || OBS_BROKEN=$?
        rm -f -- "$link" ${OUTS[$key]:+"$link${OUTS[$key]}"} ${OUT_STD[$key]:+"$link${OUT_STD[$key]}"}
    else
        { $(expand "$fam" "$name" "$paths" "$params") 2>"$work/err" | { (set -e; fact_of) >"$work/value"; rc=$?; cat >/dev/null; exit $rc; }; } 2>/dev/null
        st=("${PIPESTATUS[@]}")
        rc="${st[0]}" OBS_BROKEN="${st[1]}"
        # A lane that failed is judged by its exit and its message alone.
        if ((rc != 0)); then OBS_BROKEN=0; (set -e; fact_of </dev/null) >"$work/value" || OBS_BROKEN=$?; fi
    fi
    set -e
    OBS_RC=$rc OBS_VALUE="$(paste -sd';' - <"$work/value")"
    rm -f -- "$work/err" "$work/value"
    rmdir -- "$work" || { log "$STAGE" WARN "$name left files in $work that its command does not declare"; OBS_BROKEN=1; }
}
# The code a z-fasta message names, as "reject CODE"; "reject" for another tool.
reject_code() {
    local code=""
    [[ "$LANE" != z-fasta* ]] || code="$(grep -o -m1 -E '\[[a-z_]+(\.[a-z_]+)+\]' "$ERR" | tr -d '[]')" || code=""
    printf 'reject%s\n' "${code:+ $code}"
}
# Calls FUNCTION LINE for every line on stdin, BENCH_JOBS at a time.
pool() { # function
    local line running=0 result=0
    while IFS= read -r line; do
        ((running < BENCH_JOBS)) || { wait -n || result=1; running=$((running - 1)); }
        (set -e; "$1" "$line") &
        running=$((running + 1))
    done
    while ((running)); do wait -n || result=1; running=$((running - 1)); done
    return "$result"
}
# A step whose result is kept in results/NAME.tsv until KEY changes: JOBS prints
# a line per job, and FUNCTION turns each line into result lines.
cached_step() { # name key jobs function
    local out="$RESULTS/$1.tsv" t0=$SECONDS
    STAGE="$1"
    [[ ! -f "$out" || "$(cat "$RESULTS/$1.key" 2>/dev/null)" != "$2" ]] || return 0
    "$3" | pool "$4" >"$out.part" || die "a job failed; the previous results are unchanged"
    mv -- "$out.part" "$out"
    printf '%s\n' "$2" >"$RESULTS/$1.key"
    log "$1" DONE "$(wc -l <"$out") results in $(duration $((SECONDS - t0)))"
}
# Memory that does not follow the number of records: a command of z-fasta may peak at most
# MORE KiB (2 MiB) higher on 1,000,000 records than on 1,000, in files of the same 100 MiB.
# INDEX is what lies beside the FASTA: none, zfi, or fai. Prints "NAME accept: ..." or
# "NAME wrong: ...".
level_memory() { # "NAME|INDEX|ARGS|MORE"
    local name index args more src fasta dir peaks=()
    IFS='|' read -r name index args more <<<"$1"
    for src in records-1k records-1m; do
        fasta="$(fasta_of "$src")" dir="$(mktemp -d /var/tmp/bench-memory.XXXXXX)"
        ln -s -- "$fasta" "$dir/input.fa"
        case "$index" in
            zfi) ln -s -- "$(zfi_link "$fasta").zfi" "$dir/input.fa.zfi" ;;
            fai) ln -s -- "$fasta.fai" "$dir/input.fa.fai" ;;
        esac
        for _ in 1 2 3; do "$ZEXEC" -r "$dir/runs" -- "$ZFASTA" $args "$dir/input.fa" >/dev/null 2>&1 || { rm -f -- "$dir"/*; rmdir -- "$dir"; return 1; }; done
        peaks+=("$(median "$dir/runs" 1 1)")
        rm -f -- "$dir"/*
        rmdir -- "$dir"
    done
    if ((peaks[1] <= peaks[0] + ${more:-2048})); then echo "$name accept: ${peaks[0]} and ${peaks[1]} KiB"
    else echo "$name wrong: ${peaks[0]} KiB with 1,000 records, ${peaks[1]} with 1,000,000"; fi
}
memory_stays_level() { # needs the function memory_jobs, one job on a line
    cached_step memory "$(zfasta_id; { declare -f level_memory memory_jobs; } | cksum)" memory_jobs level_memory
    ! grep ' wrong: ' "$RESULTS/memory.tsv" >&2 || die 'z-fasta takes more memory for more records'
}
# checks.tsv: key, pass or fail, exit, verdict. A key is the lane and its
# command, the input files, the parameters, and the checking code.
CHECKS="$RESULTS/checks.tsv"
declare -A CHECKED=()
check_key() { printf '%s|%s|%s|%s|%s\n' "$2" "${LANE_ID[$1|$2]}" "$3" "$4" "$CHECK_ID"; } # family lane input-id params
load_checks() { local k s; [[ ! -f "$CHECKS" ]] || while IFS=$'\t' read -r k s _; do CHECKED[$k]="$s"; done <"$CHECKS"; }
check_one() { # "key lane family paths params"
    local key name fam paths params status=fail
    IFS=$'\t' read -r key name fam paths params <<<"$1"
    observe "$name" "$fam" "$paths" "$params"
    ((OBS_BROKEN == 0)) || { log check FAIL "the checker failed on $name, ${paths%% *}"; return 1; }
    [[ "$OBS_RC" != 0 || "${OBS_VALUE%%;*}" != accept ]] || status=pass
    printf '%s\t%s\t%s\t%s\n' "$key" "$status" "$OBS_RC" "$OBS_VALUE"
}
# Every check this feature needs: key, lane, family, paths, parameters, case, source.
wanted_checks() {
    local fam id paths src params name inid
    while IFS=$'\t' read -r fam id paths _ _ src _ params; do
        inid="$(fileid $paths)"
        for name in ${FAM_LANES[$fam]}; do
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$(check_key "$fam" "$name" "$inid" "$params")" "$name" "$fam" "$paths" "$params" "$id" "$src"
        done
    done < <(cases)
}
run_checks() {
    STAGE=check
    local t0=$SECONDS key rest jobs="" n
    load_checks
    while IFS=$'\t' read -r key rest; do [[ -v "CHECKED[$key]" ]] || jobs+="$key"$'\t'"$rest"$'\n'; done < <(wanted_checks | sort -u -t$'\t' -k1,1)
    if [[ -n "$jobs" ]]; then
        n="$(grep -c . <<<"$jobs")"
        log check RUN "$n answers, $BENCH_JOBS at a time"
        # Only finished checks are kept, and only the current ones.
        { wanted_checks | awk -F'\t' 'FNR == NR { want[$1] = 1; next } $1 in want' - <(cat -- "$CHECKS" 2>/dev/null); printf '%s' "$jobs" | pool check_one; } >"$CHECKS.part" || die "a checker failed"
        mv -- "$CHECKS.part" "$CHECKS"
        load_checks
    fi
    current_checks | awk -F'\t' '$3 != "pass" { print $1 "  " $6 ", " $5 "  " $4 }' | while IFS= read -r key; do log check WRONG "$key"; done
    log check DONE "$(current_checks | awk -F'\t' '{ n++; if ($3 == "pass") p++ } END { printf "%d of %d answers right", p, n }') in $(duration $((SECONDS - t0)))"
}
# The checks of the declared cases: lane, source, status, verdict, case, family.
current_checks() {
    wanted_checks | awk -F'\t' -v OFS='\t' 'FNR == NR { s[$1] = $2; v[$1] = $4; next } $1 in s { print $2, $7, s[$1], v[$1], $6, $3 }' "$CHECKS" -
}

# --- edge cases ---------------------------------------------------------------------
# A feature lists its small awkward inputs in edge_list (name, accept, reject,
# or policy where no answer is the only right one, and a label), and says in
# edge_case what a lane runs for one: EDGE_FAM (empty when it has no command
# for it), EDGE_PATHS, and EDGE_PARAMS. A cell reads "accept", "reject CODE",
# "wrong: WHAT", "refused" for a valid input that failed, or "crash"; a policy
# row shows what the tool made of the input.
edge_jobs() { local name; for name in "${LANES[@]}"; do edge_list | awk -F'\t' -v OFS='\t' -v l="$name" '{ print l, $1, $2 }'; done; }
edge_one() { # "lane edge expected"
    local name edge expected cell EDGE_FAM="" EDGE_PATHS="" EDGE_PARAMS=-
    IFS=$'\t' read -r name edge expected <<<"$1"
    edge_case "$name" "$edge"
    if [[ -z "$EDGE_FAM" ]]; then printf '%s\t%s\t-\n' "$name" "$edge"; return 0; fi
    observe "$name" "$EDGE_FAM" "$EDGE_PATHS" "$EDGE_PARAMS" "$expected"
    ((OBS_BROKEN == 0)) || return 1
    cell="${OBS_VALUE%%;*}"
    # A signal death is 128 + the signal; exit 255 is a tool's own error.
    if ((OBS_RC > 128 && OBS_RC <= 192)); then cell=crash
    elif [[ "$expected" == reject && "$OBS_RC" == 0 && "$cell" != "right anyway" ]]; then cell="wrong: exit 0"
    elif [[ "$expected" == accept && "$OBS_RC" != 0 ]]; then cell=refused; fi
    printf '%s\t%s\t%s\n' "$name" "$edge" "$cell"
}
# The files of the edge cases carry their own key, beside them.
run_edges() { cached_step edges "$({ declare -f edge_one edge_case; edge_list; cat -- "$CACHE/edges/$FEATURE/edges.key"; printf '%s\n' "$CHECK_ID" "${LANE_ID[@]}" | sort; } | cksum)" edge_jobs edge_one; }
# Another tool's mistakes are results; z-fasta's fail the run.
subject_right() {
    local bad
    # A feature lists the code of each refusal (edge_codes: edge, code), or of one lane's (lane:edge).
    if declare -F edge_codes >/dev/null; then
        bad="$(edge_codes | awk -F'\t' 'FNR == NR { want[$1] = $2; next } $1 ~ /^z-fasta/ && $3 != "-" {
            code = ($1 ":" $2) in want ? want[$1 ":" $2] : want[$2]; if (code != "" && $3 != "reject " code) print $1 " " $2 ": " $3 ", not " code }' - "$RESULTS/edges.tsv")"
        [[ -z "$bad" ]] || { log check FAIL "the code of a refusal: ${bad//$'\n'/; }"; return 1; }
    fi
    bad="$(current_checks | awk -F'\t' '$1 ~ /^z-fasta/ && $3 != "pass" { print $6 ", " $5 ": " $4 }'
        awk -F'\t' '$1 ~ /^z-fasta/ && $3 ~ /^(wrong|refused|crash)/ { print "edge case " $2 ": " $3 }' "$RESULTS/edges.tsv")"
    [[ -z "$bad" ]] || { log check FAIL "z-fasta: ${bad//$'\n'/; }"; return 1; }
}

# --- timing ---------------------------------------------------------------------------
# A batch is one case timed for all its right lanes at once. Its identity: input
# files, parameters, runs, CPU, limits, zexec, and one "lane NAME ID" line per
# lane.
batch_meta() { # family input-id params runs lanes...
    local fam="$1" name
    printf 'inputs %s\nparams %s\nruns %s\ncpu %s\nlimits %s\nzexec %s\n' "$2" "$3" "$4" "$BENCH_CPU" "${BENCH_LIMITS[*]}" "$(binid "$ZEXEC")"
    for name in "${@:5}"; do printf 'lane %s %s\n' "$name" "${LANE_ID[$fam|$name]}"; done
}
# The newest stored batch that holds every line of META, or nothing. More lanes
# or runs in it do no harm, so a full batch stands for a quick look and never
# the other way; a report takes the newest whatever its runs and CPU.
find_batch() { # stem meta
    local dir line have
    while IFS= read -r dir; do
        [[ -f "$dir/summary.tsv" && -f "$dir/about" ]] || continue
        have=$'\n'"$(<"$dir/meta")"$'\n'
        while IFS= read -r line; do
            [[ -z "${REPORTING:-}" || ! "$line" =~ ^(runs|cpu)\  ]] || continue
            if [[ "$line" == "runs "* && "$have" =~ $'\n'runs\ ([0-9]+) ]] && ((BASH_REMATCH[1] >= ${line#runs })); then continue; fi
            [[ "$have" == *$'\n'"$line"$'\n'* ]] || continue 2
        done <<<"$2"
        printf '%s\n' "$dir"
        return 0
    done < <(ls -dt -- "$1"* 2>/dev/null)
    return 1
}
# Times NAME=COMMAND... in one zebrac batch into DIR and writes its summary:
# lane, wall ns, peak RSS KiB, page faults, instructions, cycles, cache misses,
# branch misses, runs, load, and the quartiles of the wall time. Time, memory, and faults are zexec's, of the tool
# alone, since starting zexec takes longer than a lookup does; the counters are
# zebrac's.
time_batch() { # dir family paths params runs name=lane[=build]...
    local dir="$1" fam="$2" paths="$3" params="$4" runs="$5" spec name lane build link opts cmds=() names=() out key load i=0
    out="$(mktemp -d /var/tmp/bench-outputs.XXXXXX)"
    for spec in "${@:6}"; do
        IFS='=' read -r name lane build <<<"$spec"
        key="$fam|$lane" opts="" link="$out/$name-@RUN@.fa"
        names+=("$name")
        : >"$dir/$name.runs"
        if [[ "${CMD[$key]}" == *"{link}"* ]]; then
            opts=" -l ${paths%% *}=$link"
            [[ -z "${OUTS[$key]}" ]] || opts+=" -u $link${OUTS[$key]}"
            [[ -z "${OUT_STD[$key]}" ]] || opts+=" -o $link${OUT_STD[$key]} -u $link${OUT_STD[$key]}"
        fi
        cmds+=("$ZEXEC -r $dir/$name.runs$opts -- $(LINK="$link" expand_with "$fam" "$lane" "$paths" "$params" "${build:-}")")
    done
    # Read once, so every run finds the files in the page cache.
    cat -- $paths >/dev/null
    read -r load _ </proc/loadavg
    systemd-run --user --scope -q "${BENCH_LIMITS[@]}" taskset -c "$BENCH_CPU" \
        "$ZEBRAC" -q -w "$WARMUPS" -i "$runs" -a "$runs" -d 1 --json="$dir/zebrac.json" "${cmds[@]}" 2>"$dir/zebrac.err" || die "zebrac failed: $(head -c 400 "$dir/zebrac.err")"
    rmdir -- "$out" || die "a tool left files in $out"
    for name in "${names[@]}"; do
        [[ "$(awk -F'\t' '$5 == 0' "$dir/$name.runs" | wc -l)" == $((runs + WARMUPS)) ]] || die "$name failed while it was timed"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$(median "$dir/$name.runs" 6 1000)" "$(median "$dir/$name.runs" 1 1)" "$(median "$dir/$name.runs" 4 1)" \
            "$(jq -r --argjson i "$i" '.results[$i] | [.instructions.median, .cpu_cycles.median, .cache_misses.median, .branch_misses.median] | @tsv' "$dir/zebrac.json")" "$runs" "$load" "$(rank "$dir/$name.runs" 6 1000 1)" "$(rank "$dir/$name.runs" 6 1000 3)"
        i=$((i + 1))
    done >"$dir/summary.tsv"
    rm -- "$dir/zebrac.json" "$dir/zebrac.err" "$dir"/*.runs
}
expand_with() { if [[ -n "$5" ]]; then local -A TOOL_PATH=([$2]="$5"); fi; expand "$1" "$2" "$3" "$4"; } # family lane paths params build
# The value a quarter of the way through a column's sorted runs, two, or three.
rank() { tail -n +"$((WARMUPS + 1))" "$1" | cut -f"$2" | sort -n | awk -v k="$3" -v q="$4" '{ v[NR] = $1 } END { at = NR * q / 4; printf "%.0f", v[int(at) + (at > int(at))] * k }'; } # file column scale quarter
median() { rank "$1" "$2" "$3" 2; } # file column scale
build_label() {
    [[ "$ZFASTA" != "$ZFASTA_DEFAULT" ]] || printf 'Zig %s, ReleaseFast, x86-64-v3, ' "$(zig version)"
    printf '%s bytes\n' "$(commas "$(stat -L -c%s -- "$ZFASTA")")"
}
# The right lanes of one case into BATCH_LANES, and the identity of its batch.
plan_batch() { # family paths bytes params -> META, BATCH_LANES
    local name inid
    inid="$(fileid $2)" BATCH_LANES=()
    for name in ${FAM_LANES[$1]}; do [[ "${CHECKED[$(check_key "$1" "$name" "$inid" "$4")]:-}" != pass ]] || BATCH_LANES+=("$name"); done
    META="$(batch_meta "$1" "$inid" "$4" "$(runs_for "$1" "$3")" "${BATCH_LANES[@]}")"
}
stem_of() { printf '%s/batches/%s-%s-\n' "$RESULTS" "$1" "${2//:/-}"; } # family case
run_timing() {
    STAGE=time
    local list specs case lane fam id paths bytes params dir t0 k=0 n
    mkdir -p -- "$RESULTS/batches"
    mapfile -t list < <(cases)
    n=${#list[@]}
    for case in "${list[@]}"; do
        IFS=$'\t' read -r fam id paths _ bytes _ _ params <<<"$case"
        k=$((k + 1))
        plan_batch "$fam" "$paths" "$bytes" "$params"
        ((${#BATCH_LANES[@]})) || continue
        if find_batch "$(stem_of "$fam" "$id")" "$META" >/dev/null; then N_CACHED=$((N_CACHED + 1)); continue; fi
        t0=$SECONDS dir="$(stem_of "$fam" "$id")$(cksum <<<"$META" | cut -d' ' -f1)"
        mkdir -p -- "$dir"
        specs=() && for lane in "${BATCH_LANES[@]}"; do specs+=("$lane=$lane"); done
        printf '%s\n' "$META" >"$dir/meta"
        "$ZEBRAC" --version >"$dir/about"
        time_batch "$dir" "$fam" "$paths" "$params" "$(runs_for "$fam" "$bytes")" "${specs[@]}"
        N_TIMED=$((N_TIMED + 1))
        log time DONE "$k/$n $fam $id, $(duration $((SECONDS - t0))): $(awk -F'\t' '{ ms = $2 / 1e6; printf "%s%s %s", (NR > 1 ? ", " : ""), $1, (ms >= 1000 ? sprintf("%.1f s", ms / 1000) : sprintf("%.1f ms", ms)) }' "$dir/summary.tsv")"
    done
}
# The stored batches of the declared cases, as one table, and what they were
# measured with. A batch belongs to its source, whatever version number that
# gets, so a page names the version it is written for.
collect() {
    local REPORTING=1 fam id paths bytes params dir label build
    label="$(zfasta_label)" build="$(build_label)"
    printf 'family\tcase\tlane\twall_ns\trss_kib\tfaults\tinstructions\tcycles\tcache_misses\tbranch_misses\truns\tload\twall_q1_ns\twall_q3_ns\n'
    : >"$REPORT_DIR/about"
    while IFS=$'\t' read -r fam id paths _ bytes _ _ params; do
        plan_batch "$fam" "$paths" "$bytes" "$params"
        ((${#BATCH_LANES[@]})) || continue
        dir="$(find_batch "$(stem_of "$fam" "$id")" "$META")" || { log report SKIP "$fam $id is not timed yet"; continue; }
        printf '%s\t%s\t%s\n' "$label" "$(<"$dir/about")" "$build" >>"$REPORT_DIR/about"
        awk -v l=" ${BATCH_LANES[*]} " -v OFS='\t' -v f="$fam" -v c="$id" 'index(l, " " $1 " ") { print f, c, $0 }' "$dir/summary.tsv"
    done < <(cases)
}

# ab: this z-fasta against the one of another commit, on every case, with the
# other one timed twice to show the noise.
run_ab() { # revision
    STAGE=ab
    local sha other fam id paths bytes params dir wt="$CACHE/worktree"
    sha="$(git -C "$REPO" rev-parse --verify "$1^{commit}")" || die "unknown revision $1"
    other="$CACHE/builds/$sha/z-fasta" dir="$RESULTS/ab"
    if [[ ! -x "$other" ]]; then
        if [[ -d "$wt" ]]; then git -C "$wt" checkout -q --detach "$sha"; else git -C "$REPO" worktree add -q --detach "$wt" "$sha"; fi
        (cd "$wt" && zig build -Doptimize=ReleaseFast -Dcpu=x86_64_v3)
        mkdir -p -- "${other%/*}"
        install -m 755 "$wt/zig-out/bin/z-fasta" "$other"
    fi
    mkdir -p -- "$dir"
    printf '%-44s %10s %10s %8s %8s %8s  %s\n' case "$1" now change noise instr verdict
    while IFS=$'\t' read -r fam id paths _ bytes _ _ params; do
        [[ " ${FAM_LANES[$fam]}" == *" z-fasta "* ]] || continue
        time_batch "$dir" "$fam" "$paths" "$params" "$(runs_for "$fam" "$bytes")" "a1=z-fasta=$other" "a2=z-fasta=$other" "b=z-fasta"
        # A change counts beyond twice the A/A spread and 3%. The same work in
        # another time is usually where the linker put the code.
        awk -F'\t' -v id="$fam $id" '{ w[$1] = $2; n[$1] = $5 } END {
            a = (w["a1"] + w["a2"]) / 2; ch = 100 * (w["b"] - a) / a; sp = 100 * (w["a1"] - w["a2"]) / a; if (sp < 0) sp = -sp
            ins = 100 * (2 * n["b"] / (n["a1"] + n["a2"]) - 1)
            v = (ch < -2 * sp && ch < -3) ? "faster" : (ch > 2 * sp && ch > 3) ? "slower" : "same"
            if (v != "same" && ins > -1 && ins < 1) v = v " (same work)"
            printf "%-44s %8.2fms %8.2fms %+7.1f%% %7.1f%% %+7.2f%%  %s\n", id, a / 1e6, w["b"] / 1e6, ch, sp, ins, v }' "$dir/summary.tsv"
    done < <(cases)
}

# --- main -------------------------------------------------------------------------------
source "$BENCH/lib/summary.sh"
# A mistake in a declaration stops every mode before any work.
validate() {
    local key ph known src errs=()
    for key in "${!CMD[@]}"; do
        [[ -v "LANE_CLASS[${key#*|}]" ]] || errs+=("${key%%|*}: ${key#*|} is not a lane")
        src="${FAM_INPUTS[${key%%|*}]%% *}"
        known=" bin in zfi link $(if declare -F case_params >/dev/null; then case_params "${key%%|*}" "$src" 0 | tr ';' '\n' | sed 's/=.*//' | tr '\n' ' '; fi)"
        for ph in $(grep -o '{[a-z0-9_]*}' <<<"${CMD[$key]}" | tr -d '{}'); do [[ "$known" == *" $ph "* ]] || errs+=("${key%%|*}: ${key#*|} uses {$ph}, which has no value"); done
        [[ "${CMD[$key]}" == *"{link}"* || -z "${OUTS[$key]}${OUT_STD[$key]}" ]] || errs+=("${key%%|*}: ${key#*|} names an output file but no {link}")
    done
    for src in ${FAM_INPUTS[*]}; do [[ -v "DESCRIBE[$src]" ]] || errs+=("source $src has no describe line"); done
    ((${#errs[@]} == 0)) || { printf 'run.sh: %s\n' "${errs[@]}" >&2; exit 2; }
}
usage() {
    cat <<USAGE
bench/$FEATURE/run.sh MODE: $JOB

  check      check every answer and edge case, without timing; fails when z-fasta
             is wrong. Only what changed is checked again.
  release    check, time every case not timed yet, and write README.md
  report     README.md and its figures from the stored measurements
  summary    bench/README.md and the main README's numbers, from every feature
  ab REV     this z-fasta against the one at REV, on every case
  list       the cases: family, id, paths, records, bytes, source, kind, parameters

CASES=REGEX keeps the case ids it matches. BENCH_RUNS=N times every case N times
and without a warmup, for a quick look. Results stay in bench/$FEATURE/results
and are reused until the tool, the input, or the command changes.
USAGE
}
bench_main() {
    local mode="${1:-help}"
    case "$mode" in
        help | -h | --help) usage; return 0 ;;
        summary) summary_report; return 0 ;;
        check | release | report | ab | list) validate ;;
        *) usage >&2; exit 2 ;;
    esac
    [[ "$mode" != list ]] || { cases; return 0; }
    mkdir -p -- "$CACHE" "$RESULTS"
    if [[ "$mode" == report ]]; then build_subject; else
        # One run at a time: they share a CPU, and would slow each other.
        exec 9>"$CACHE/timing.lock"
        flock -n 9 || die "another benchmark is running"
        prepare
    fi
    read_ids
    case "$mode" in
        check | release)
            run_checks
            run_edges
            if declare -F feature_check >/dev/null; then feature_check; fi
            subject_right || exit 1
            [[ "$mode" == release ]] || return 0
            run_timing
            log time DONE "$N_TIMED cases timed, $N_CACHED kept"
            report
            ;;
        report) load_checks; report ;;
        ab) run_ab "${2:?usage: run.sh ab REV}" ;;
    esac
}
