# Benchmark reports, sourced by bench.sh: the tables and figures of a feature
# and the parts its README shares with the others. Each feature writes its own
# README from these in feature_readme. Nothing here decides a verdict or a
# timing, so editing it keeps every cached check and batch.
# Bash goes on when a command inside a page's text fails, so each failure is
# noted, and the page is not written.
PAGE_FAILED="$CACHE/page-failed"
rep() { python3 -I "$BENCH/lib/report.py" "$REPORT_DIR" "$@" || echo "$1" >>"$PAGE_FAILED"; }
write_page() { # file function
    rm -f -- "$PAGE_FAILED"
    "$2" | page >"$1.part"
    [[ ! -e "$PAGE_FAILED" ]] || die "${1#"$REPO"/} is not written: no $(paste -sd, "$PAGE_FAILED")"
    mv -- "$1.part" "$1"
}
# A figure at its own share of the page's width, so the text in all of them is
# the same size. Bytes 16 to 19 of a PNG hold its width.
picture() { # stem alt [directory under bench/, for the summary]
    local dir="${3:-results/figures}" file width
    file="$([[ -n "${3:-}" ]] && echo "$BENCH" || echo "$FEATURE_DIR")/$dir/$1-light.png"
    [[ -e "$file" ]] || { echo "figure $1" >>"$PAGE_FAILED"; return 0; }
    width="$(od -An -tu1 -j16 -N4 -- "$file" | awk '{ w = (($1 * 256 + $2) * 256 + $3) * 256 + $4; w = w / 23.4; print (w < 97) ? int(w) : 100 }')"
    cat <<HTML
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="$dir/$1-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="$dir/$1-light.png">
  <img src="$dir/$1-light.png" alt="$2" width="$width%">
</picture>
HTML
}
# A finished page: one blank line between blocks, and one after a picture or a
# closed section, whose own is lost when a command's output is inserted.
page() { awk '/^$/ { gap = seen; next } { if (gap) print ""; print; seen = 1; gap = /^<\/(picture|details)>$/ }'; }
details() { printf '<details><summary>%s</summary>\n\n' "$1"; } # summary; the caller closes it
details_end() { printf '\n</details>\n\n'; }
style_tsv() {
    printf 'lane\tlabel\tclass\tlight\tdark\tshape\torder\tversion\n'
    local name n=0
    for name in "${TOOLS[@]}"; do
        n=$((n + 1))
        [[ ! -v "LANE_CLASS[$name]" ]] || printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "${TOOL_LABEL[$name]}" "${LANE_CLASS[$name]}" "${TOOL_STYLE[$name]}" "$n" "$(version_of "$name")"
    done
}
cases_tsv() {
    printf 'family\tcase\tsource\tkind\trecords\tbytes\tlabel\tparams\n'
    local fam id records bytes src kind params
    while IFS=$'\t' read -r fam id _ records bytes src kind params; do
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$fam" "$id" "$src" "$kind" "$records" "$bytes" "${DESCRIBE[$src]}" "$params"
    done < <(cases)
}
# The edge-case matrix: row, label, expected, tool, cell, verdict.
edges_tsv() {
    printf 'row\tlabel\texpected\ttool\tcell\tverdict\n'
    local row=0 edge expected label name cell verdict
    while IFS=$'\t' read -r edge expected label; do
        for name in "${LANES[@]}"; do
            grep -q "^$name"$'\t'".*[^-]\$" "$RESULTS/edges.tsv" || continue
            cell="$(awk -F'\t' -v l="$name" -v e="$edge" '$1 == l && $2 == e { print $3 }' "$RESULTS/edges.tsv")"
            case "$cell" in
                wrong*) verdict=wrong ;;
                crash*) verdict=crash ;;
                refused) verdict=refused ;;
                -) verdict=policy ;;
                *) verdict=right ;;
            esac
            [[ "$expected" != policy || "$verdict" == crash ]] || verdict=policy
            [[ "$verdict:$cell" != policy:accept ]] || cell=accepted
            # The matrix shows that a request was refused; the code is z-fasta's own.
            printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$row" "${label//\`/}" "$expected" "${TOOL_LABEL[$name]}" "$(sed 's/^reject.*/refused/; s/^accept$\|^right anyway$/right/; s/^wrong: exit 0$/exit 0/; s/^wrong: \([0-9]* \)row/\1wrong row/' <<<"${cell:--}")" "$verdict"
        done
        row=$((row + 1))
    done < <(for expected in accept reject policy; do edge_list | awk -F'\t' -v e="$expected" '$2 == e'; done)
}
# What the shown batches were measured with, as noted when they ran: 1 the
# z-fasta, 2 the runner, 3 the build.
measured() { cut -f"$1" "$REPORT_DIR/about" | sort -u | paste -sd';' - | sed 's/;/; /g'; } # field
commas() { sed ':a; s/\B[0-9]\{3\}\>/,&/; ta' <<<"$1"; } # number
cpu_model() { awk -F': ' '/model name/ { print $2; exit }' /proc/cpuinfo; }
bytes_text() { awk -v b="$1" 'BEGIN { print (b >= 2^30) ? sprintf("%.1f GiB", b / 2^30) : sprintf("%.0f MiB", b / 2^20) }'; }
# Title, what the page is, and the identity of everything measured.
readme_head() { # title subtitle
    local src records bytes
    cat <<MD
<!-- markdownlint-disable MD013 MD033 MD041 -->

# $1

> <sub>$2 This page is written by \`bench/$FEATURE/run.sh report\` from its last measurements.</sub>

- \`z-fasta\`: *$(measured 1)*
- \`build\`: *$(measured 3)*
- \`machine\`: *$(cpu_model | sed 's/^AMD //; s/^Intel(R) Core(TM) //; s/ [0-9]*-Core Processor$//'), Linux; one CPU per run, files in the page cache*
- \`runner\`: *$(measured 2), starting each tool through zexec ([why](../README.md#how-it-is-measured))*
- \`files\`: *real, whole:*
MD
    for src in $(cases | awk -F'\t' '$7 == "real" && !seen[$6]++ { print $6 }'); do
        read -r records bytes < <(awk -F'\t' 'NR > 1 { print $3, $4 }' "$DATA/real/$src/manifest.tsv")
        printf -- '  - `%s`: *%s, %s records, %s*\n' "${DESCRIBE[$src]}" "$(jq -r --arg id "$src" '.sources[] | select(.id == $id) | .release' "$BENCH/lib/corpus/real-data.json")" "$(commas "$records")" "$(bytes_text "$bytes")"
    done
    if cases | cut -f7 | grep -qx synthetic; then
        printf -- '- `sweeps`: *generated from real sequence; each moves one thing, the size of the file or the number of records in it, with lengths spread and names formed as in Swiss-Prot*\n'
    fi
    [[ " ${LANE_CLASS[*]} " != *" partial "* ]] || printf -- '- `(part)`: *the tool does only part of the job; its notes say which*\n'
    printf '\n'
}
# The other numbers of a family, closed until they are wanted. A job that reads
# the whole file also has its speed.
more() { # family [scan]
    local table
    details "Memory, multiples of z-fasta's,$([[ "${2:-}" != scan ]] || echo ' speed,') page faults, and spread"
    for table in memory "ratios time" "ratios memory" ${2:+rate} faults spread; do
        case "$table" in
            memory) printf 'Peak memory:\n\n' ;;
            "ratios time") printf "Time as a multiple of z-fasta's:\\n\\n" ;;
            "ratios memory") printf "Peak memory as a multiple of z-fasta's:\\n\\n" ;;
            rate) printf 'MiB of the file read per second:\n\n' ;;
            faults) printf 'Page faults:\n\n' ;;
            spread) printf 'Spread between runs, half the distance between the quartiles of the time as a share of the median:\n\n' ;;
        esac
        rep "${table%% *}" "$1" $([[ "$table" != *" "* ]] || echo "${table#* }")
        printf '\n'
    done
    details_end
}
# How the answers were checked, the edge matrix, and any wrong answer.
readme_right() { # how
    local total bad
    printf '## Right answers\n\n%s\n\n' "$1"
    read -r total bad < <(awk -F'\t' '$1 ~ /^z-fasta/ { n++; if ($3 != "pass") b++ } END { print n + 0, b + 0 }' "$REPORT_DIR/checks.tsv")
    if ((bad)); then printf 'z-fasta was wrong on %d of the %d jobs timed here. ' "$bad" "$total"; else printf 'z-fasta was right on all %d jobs timed here. ' "$total"; fi
    if [[ -n "$(rep wrong)" ]]; then
        printf 'These answers were wrong, and are not timed:\n\n'
        rep wrong
        printf '\n'
    else
        printf 'So was every other tool on every file it was timed on.\n\n'
    fi
    picture edges "What each tool does on small awkward inputs"
    if [[ -n "$(rep refused)" ]]; then
        printf 'The second block of the matrix, counted. Those inputs have no right answer, so a tool has to refuse; a tool that reads around the damage and is still right counts as well:\n\n'
        rep refused
        printf '\n'
    fi
}
readme_repro() {
    local name fam params out
    printf '## Reproduce\n\n```bash\n%-36s # check, time, and write this page\n```\n\nIt needs the other tools and the files, which [the front page](../README.md#reproduce) says how to get. [How it is measured](../README.md#how-it-is-measured) is the same for every page. For this one:\n\n' "bench/$FEATURE/run.sh release"
    printf -- '- `runs per case`: *%s*\n- `spread of z-fasta between runs`: *%s*\n- `load when batches started`: *%s*\n\n' \
        "$(awk -F'\t' 'NR > 1 { print $11 }' "$REPORT_DIR/summary.tsv" | sort -nu | paste -sd, | sed 's/,/, /g')" "$(rep steady)" \
        "$(awk -F'\t' 'NR > 1 { print $12 }' "$REPORT_DIR/summary.tsv" | sort -n | sed -n '1p;$p' | paste -sd- | sed 's/-/ to /')"
    details "Commands"
    printf '`FASTA` has a `.fai` beside it, `FASTA.zfi` stands for the same file with only a `.zfi` beside it.\n\n'
    for fam in "${FAMILIES[@]}"; do
        printf -- '- `%s`, %s:\n' "$fam" "${FAM_DESC[$fam]}"
        for name in ${FAM_LANES[$fam]}; do
            out="${OUT_STD[$fam|$name]}"
            printf -- '  - `%s`: *%s%s*\n' "${TOOL_LABEL[$name]}" "$(sed "s#{bin}#$(basename -- "${TOOL_PATH[$name]}")#; s#{zfi}#FASTA.zfi#; s#{in}#FASTA#g; s#{link}#FASTA#g; s#{\([a-z]*\)}#\U\1#g" <<<"${CMD[$fam|$name]}")" "${out:+ > FASTA$out}"
        done
    done
    details_end
    details "Hardware counters (${FAM_DESC[${FAMILIES[0]}]}, geometric means over the real files)"
    rep counters "${FAMILIES[0]}"
    details_end
}
report() {
    STAGE=report
    REPORT_DIR="$RESULTS/report"
    local figures="$RESULTS/figures" key f stamp
    mkdir -p -- "$REPORT_DIR" "$figures"
    collect >"$REPORT_DIR/summary.tsv.part"
    [[ "$(wc -l <"$REPORT_DIR/summary.tsv.part")" -gt 1 && -f "$RESULTS/edges.tsv" ]] || die "nothing is measured yet: run.sh release"
    mv -- "$REPORT_DIR/summary.tsv.part" "$REPORT_DIR/summary.tsv"
    style_tsv >"$REPORT_DIR/style.tsv"
    cases_tsv >"$REPORT_DIR/cases.tsv"
    edges_tsv >"$REPORT_DIR/edges.tsv"
    current_checks >"$REPORT_DIR/checks.tsv"
    if declare -F feature_tables >/dev/null; then feature_tables; fi
    # Figures depend only on these tables, plot.py, and their declarations;
    # they are redrawn only when one of them changed.
    key="$(printf '%s\n' "${FIGURES[@]}" | cat - "$REPORT_DIR"/*.tsv "$BENCH/lib/plot.py" | cksum)"
    if [[ "$(cat "$REPORT_DIR/figures.key" 2>/dev/null)" != "$key" ]]; then
        stamp="$REPORT_DIR/stamp"
        : >"$stamp"
        "$REPO/tools/venv/bin/python" -I "$BENCH/lib/plot.py" "$REPORT_DIR" "$figures" "${FIGURES[@]}"
        # A figure this step did not write belongs to nothing declared now.
        for f in "$figures"/*.svg "$figures"/*.png; do [[ ! -e "$f" || "$f" -nt "$stamp" ]] || rm -- "$f"; done
        printf '%s\n' "$key" >"$REPORT_DIR/figures.key"
    fi
    write_page "$FEATURE_DIR/README.md" feature_readme
    log report DONE "${FEATURE_DIR#"$REPO"/}/README.md, ${#FIGURES[@]} figures in light and dark"
}
# --- summary across features ------------------------------------------------
# bench/README.md and bench/summary/, from every feature's report tables; it
# checks and times nothing.
SUMMARY_FEATURES="get index stats validate"
sum_table() { python3 -I "$BENCH/lib/summary.py" "$BENCH" "$@" || echo "$1" >>"$PAGE_FAILED"; } # table [metric]
summary_report() {
    STAGE=summary
    local f="$BENCH/summary/stamp" old feat
    for feat in $SUMMARY_FEATURES; do [[ -f "$BENCH/$feat/results/report/summary.tsv" ]] || die "no report of $feat yet: bench/$feat/run.sh release"; done
    mkdir -p -- "$BENCH/summary"
    : >"$f"
    "$REPO/tools/venv/bin/python" -I "$BENCH/lib/summary.py" "$BENCH" figures "$BENCH/summary"
    # A figure this step did not write belongs to nothing drawn now.
    for old in "$BENCH/summary"/*.png "$BENCH/summary"/*.svg; do [[ ! -e "$old" || "$old" -nt "$f" ]] || rm -- "$old"; done
    rm -- "$f"
    write_page "$BENCH/README.md" summary_readme
    write_parts README.md figure performance
    write_parts wiki/Performance-and-Correctness.md jobs regions
    log summary DONE "bench/README.md, the numbers in README.md and the wiki, $(ls "$BENCH/summary"/*-light.png | wc -l) figures in light and dark"
}
# The parts of the main README and the wiki that hold measured numbers, each
# between two marker lines and written by the function part_NAME. Every other
# line stays as it is.
write_parts() { # file name...
    local file="$REPO/$1" name text
    for name in "${@:2}"; do
        grep -qxF -- "<!-- benchmarks: $name -->" "$file" && grep -qxF -- "<!-- end of $name -->" "$file" || die "$1 has no place for the $name"
        text="$(part_"$name")"
        [[ ! -e "$PAGE_FAILED" ]] || die "$1 keeps its old $name: no $(paste -sd, "$PAGE_FAILED")"
        awk -v begin="<!-- benchmarks: $name -->" -v end="<!-- end of $name -->" -v text="$text" \
            '$0 == begin { print; print text; skip = 1; next } $0 == end { skip = 0 } !skip' "$file" >"$BENCH/part"
        # Written into the file in place, so it keeps its mode.
        cat -- "$BENCH/part" >"$file"
        rm -- "$BENCH/part"
    done
}
main_picture() { # path alt link [url-prefix url-suffix]
    cat <<HTML
<p align="center">
  <a href="$3">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="${4:-}$1-dark.png${5:-}">
      <source media="(prefers-color-scheme: light)" srcset="${4:-}$1-light.png${5:-}">
      <img src="${4:-}$1-light.png${5:-}" alt="$2" width="100%">
    </picture>
  </a>
</p>
HTML
}
part_figure() {
    main_picture bench/summary/jobs "Ten jobs, each with one bar for time and one for peak memory, from z-fasta to the closest other tool, which is named, and on to the costliest" bench/README.md
    echo '<p align="center"><sub>Ten jobs on real files, as multiples of z-fasta'"'"'s time and peak memory. Orange runs to the closest other tool, gray on to the costliest. <a href="bench/README.md">The benchmarks</a> have the numbers, the method, and every tool.</sub></p>'
}
# The runs behind a number, over every page: "3", or "3 to 5".
runs_text() { awk -F'\t' 'FNR > 1 { print $11 }' "$BENCH"/{get,index,stats,validate}/results/report/summary.tsv | sort -nu | sed -n '1p;$p' | uniq | paste -sd- | sed 's/-/ to /'; }
of() { REPORT_DIR="$BENCH/$1/results/report" rep "${@:2}"; } # feature report-command...
part_performance() {
    cat <<MD

Medians of $(runs_text) runs on one CPU of a $(cpu_model | sed 's/^AMD //; s/ [0-9]*-Core Processor$//'), z-fasta $(REPORT_DIR="$BENCH/get/results/report" measured 1), with the file already in the page cache. Lower is better. Every answer was checked before it was timed. *(part)* marks a tool that does only part of the job.

### Index

Writing a \`.fai\` as the other tools do, and z-fasta's own \`.zfi\`:

$(of index times fai z-fasta z-fasta-zfi noodles samtools seqkit)

[Everything about index](bench/index/README.md)

### Get

One region of 50 bases, through each tool's index:

$(of get times lookup z-fasta z-fasta-fai noodles rust-bio samtools)

The gap grows with the number of records in the file. The other indexed tools read the whole \`.fai\` before they answer, z-fasta reads it up to the name it needs, and in a \`.zfi\` it goes straight there:

$(main_picture bench/get/results/figures/lookup "Time and peak memory of getting one region from a FASTA, for ten tools, as the number of records in the file grows from 100 to 1,000,000. Every tool that reads a .fai climbs, z-fasta too, though it stays lowest; with a .zfi z-fasta stays level." bench/get/README.md)

[Everything about get](bench/get/README.md)

### Stats

The full report, lengths and composition, from a file without an index, and from one with a \`.zfi\`:

$(of stats times full z-fasta z-fasta-zfi noodles rust-bio seqkit)

[Everything about stats](bench/stats/README.md)

### Validate

No other tool here does this job whole: samtools checks line widths, and SeqKit letters.

$(of validate times valid)

[Everything about validate](bench/validate/README.md), with what each tool notices in 600 broken files.

### Speed and memory together

$(main_picture bench/summary/headline "Bars of time to the right and of peak memory to the left for three jobs: indexing a human genome, getting one region from the human transcripts, and full statistics of a human genome. z-fasta has the shortest bars in each, with either index format." bench/README.md)

[All the benchmarks](bench/README.md) have the method, every tool on one plane of time and memory, what each does with broken input, and where z-fasta is not ahead.

MD
}
part_jobs() {
    local at=https://github.com/eneskemalergin/z-fasta/blob/main
    cat <<MD

$(sum_table jobs)

$(main_picture bench/get/results/figures/lookup "Time and peak memory of getting one region from a FASTA, for ten tools, as the number of records in the file grows from 100 to 1,000,000. Every tool that reads a .fai climbs, z-fasta too, though it stays lowest; with a .zfi z-fasta stays level." "$at/bench/get/README.md" "$at/" "?raw=1")
<p align="center"><sub><b>Figure 1.</b> One region from 100 MiB of sequence, cut into more and more records. The other indexed tools read their whole index before they answer, so they climb. With a <code>.fai</code>, z-fasta reads it only up to the name it needs; with a <code>.zfi</code> it goes straight there.</sub></p>

MD
}
part_regions() { printf '\n%s\n\n' "$(of get starts requests)"; }
# The program of each tool, stripped, since a build keeps its symbols or not.
sizes() {
    local name file="$CACHE/stripped"
    {
        printf 'Tool\tVersion\tBytes\n'
        for name in z-fasta noodles rust-bio samtools seqtk bedtools fastahack seqkit; do
            strip -o "$file" -- "$(readlink -f -- "${TOOL_PATH[$name]}")"
            printf '%s\t%s\t%s\n' "$([[ "$name" == z-fasta ]] && echo z-fasta || echo "${TOOL_LABEL[$name]}")" "$(version_of "$name")" "$(commas "$(stat -c%s -- "$file")")"
        done
        rm -f -- "$file"
    } | of get tsv lrr
}
summary_readme() {
    local feat
    cat <<MD
<!-- markdownlint-disable MD013 MD033 MD041 -->

# Benchmarks

z-fasta has four commands, and each has its own page here: what it was compared with, which answers were right, and what it cost on real files. This page puts the four side by side. All of it is generated from the measurements, by the \`run.sh\` of each command.

| Page                           | Question                                         |
| ------------------------------ | ------------------------------------------------ |
| [get](get/README.md)           | How long until the bases I asked for are here?   |
| [index](index/README.md)       | What does it cost to make a file ready for that? |
| [stats](stats/README.md)       | What is in this file?                            |
| [validate](validate/README.md) | Is this file sound, and if not, where?           |

## Three jobs

The one to read first: absolute time and memory, on linear scales, for the tools that do all of the work.

$(picture headline "Bars of time to the right and of peak memory to the left for three jobs, for every tool that does all of the work" summary)

## Every job

$(picture jobs "For every job, how far the closest other tool and the costliest one are from z-fasta, in time and in peak memory" summary)
$(sum_table jobs)

- The other tool is the fastest one that does the whole job; _(part)_ marks a job no other tool does whole.
- Times and memory are medians of $(runs_text) runs on one CPU, with the file already in the page cache. The other tool's are multiples of z-fasta's.
- z-fasta writes a \`.fai\` in the index jobs, since that is what the others write, and reads its own \`.zfi\` in the rest.

$(details "Every tool at every job")

Time as a multiple of z-fasta's:

$(sum_table multiples time)

Peak memory as a multiple of z-fasta's:

$(sum_table multiples memory)

$(details_end)

## Time and memory together

$(picture isocost "Every tool on one plane of time against memory, relative to z-fasta, with curves of equal cost" summary)
## Does an index pay?

$(picture payback "Total time from a bare human genome to N lookups, for three indexed tools and one that scans" summary)
$(sum_table payback)

An index is worth making from the first lookup when making it takes less time than one scan of the file.

## Wrong answers

$(picture refused "The share of broken or impossible inputs each tool refused, answered with exit status 0, or crashed on" summary)
$(sum_table refused)

Each feature's page has the matrix behind these counts, one row per input.

## Where z-fasta is not ahead

$(sum_table behind)

## How it is measured

- **Right first.** Every tool's output is compared with an answer worked out separately from the FASTA. A tool is timed only on the files it got right, and a run in which z-fasta is wrong anywhere fails.
- **Exact text from z-fasta.** The other tools may write other headers or line widths, as long as the bases are right. z-fasta has to print what samtools prints, byte for byte.
- **One batch per case.** All tools of a case run in one [zebrac](https://github.com/eneskemalergin/zebrac) batch, in changing order, so they see the same machine load. Read the multiples; the times belong to one machine.
- **One CPU each,** where the tool goes before other programs, and $BENCH_MEM of memory. The input is read once before, so files come from the page cache. Standard output is discarded unless the job is to write a file, so a long sequence costs its making, not its delivery.
- **The tool alone.** zebrac starts each tool through zexec, a small static program that notes the time and peak memory of the tool. Measured from the runner, no process could look smaller than the runner, about 3.5 MiB, or faster than its start. The hardware counters are zebrac's. The kernel's peak can lag by up to 0.5 MiB.
- **Medians.** A number is the median of a case's runs. A multiple over several files is their geometric mean. On the planes of time against memory, the thin bars are the 95% confidence interval of a median over cases: they say how much a tool varies from job to job, not from run to run.
- **As documented.** Each tool is called the way its own documentation shows for the job, with the options the job needs and its defaults for the rest. The one exception is SeqKit's \`stats\` and \`seq\`, which are told to use one thread, since every tool has one CPU. What makes a tool slow or large is left as it is, and nothing here works around it.
- **Whole jobs and parts.** A tool that does part of a job is marked. It is named as the fastest only where no other tool does the whole job.
- **Builds.** z-fasta is the released kind, for any CPU with AVX2. samtools, seqtk, fastahack, and the programs around noodles and rust-bio are compiled for this machine; SeqKit is its project's own release.

## What is checked

$(cat "$BENCH/lib/coverage.md")

## What the numbers do and do not say

- They are measurements of these commands on these files, not a claim about a library or a project. A benchmark can expose a bottleneck, or hide one nobody has found yet.
- Four real files, all human or Swiss-Prot. A plant genome or a metagenome may behave differently.
- Uncompressed FASTA only, which is what z-fasta reads. samtools, noodles, and pyfaidx also read BGZF.
- noodles and rust-bio are libraries; their times are those of a small program around them, in [\`tools/wrappers\`](../tools/wrappers). It makes the calls the library's documentation shows, parses arguments, and prints. For \`stats\` it also counts, since neither library has such a report. A program that uses a library's lower-level calls may be faster or need less memory. rust-bio has no indexer, so it is not on the \`index\` page.
- pyfaidx is a Python package. Every call starts Python and loads it, which is most of the time of a short lookup; a script that keeps it open pays that once.
- One CPU. A tool with threads may do better with them; none of the jobs here offers any for FASTA except SeqKit's.

## Size of the programs

$(sizes)

Linux x86-64, stripped. noodles and rust-bio are the programs around the libraries. samtools carries HTSlib, and SeqKit is its project's own release. pyfaidx is a Python package and has no program to weigh.

## Earlier versions

[The history](HISTORY.md) keeps what was measured for 0.3.5, 0.4.0, and 0.4.1, with the heap, the stack, and what each part of the binary weighs.

## Reproduce

\`\`\`bash
tools/install.sh all                # the other tools, pinned
bench/lib/corpus/make.sh all        # the real files, 3.7 GiB
bench/lib/shapes/make.sh all        # the generated files, 1.9 GiB
bench/get/run.sh release            # one feature: check, time, and write its page
bench/get/run.sh summary            # this page, from the four features' results
\`\`\`

\`run.sh check\` only checks answers, and \`run.sh help\` lists every mode.
MD
}
