#!/usr/bin/env bash
# Benchmark: validating FASTA files.
source "$(dirname -- "$0")/../lib/bench.sh"

job "validating FASTA files"

lane z-fasta subject
lane seqkit partial "\`seq -v\` checks letters against the alphabet it is told, and writes every record out again"
lane samtools partial "\`faidx\` checks that lines are even, since an index depends on it"

family valid "a valid file"
command z-fasta "{bin} validate {in}"
command seqkit "{bin} seq -v -t {type} -j 1 {in}"
command samtools "{bin} faidx {link}" outputs=.fai
input "$REAL_SOURCES"
input "$SIZE_SWEEP"
input records-1k,records-10k,records-100k,records-1m

family index "a valid file together with its index"
command z-fasta "{bin} validate --index={in}.fai {in}"
input "$REAL_SOURCES"

family fix "a file with uneven lines, rewrapped at 60"
command z-fasta "{bin} validate --fix -o {link}.fixed {link}" outputs=.fixed
command seqkit "{bin} seq -w 60 -j 1 {link}" stdout=.fixed
input uneven

case_params() { # family source params
    [[ "$1" == valid ]] || return 0
    case "$2" in human-proteome | swissprot) echo type=protein ;; *) echo type=dna ;; esac
}
case_paths() { if [[ "$1" == index ]]; then printf '%s %s.fai\n' "$2" "$2"; else printf '%s\n' "$2"; fi; }
rewrapped() { # fasta: every sequence on lines of 60
    awk '/^>/ { flush(); print; next } { sub(/[ \t\r]+$/, ""); s = s $0 } END { flush() }
        function flush(  i) { for (i = 1; i <= length(s); i += 60) print substr(s, i, 60); s = "" }' "$1" | cksum
}
fact() {
    if [[ "$FAMILY" == fix ]]; then
        if [[ "$RC" != 0 ]]; then reject_code
        elif [[ "$(cksum <"$LINK.fixed")" == "$(rewrapped "${IN%% *}")" ]]; then echo accept
        else echo "wrong: other bytes"; fi
    elif [[ "$RC" == 0 ]]; then echo accept
    # z-fasta exits 2 when it has warnings and no error.
    elif [[ "$LANE:$RC" == z-fasta:2 ]]; then echo warns
    else echo reject; fi
}

# --- edge cases ---------------------------------------------------------------
# Valid files that look unusual: a validator that stops on one cries wolf.
VALID_EDGES="$CACHE/edges/validate"
edge_rows() {
    cat <<'ROWS'
lower	accept	dna	>a\nACGTacgtnnGG\n	lowercase bases and `n`
iupac	accept	dna	>a\nACGTRYSWKMBDHVN\n	every IUPAC base code
rna	accept	rna	>a\nACGUACGUGG\n	RNA
rare	accept	protein	>p\nMKVUOBZXJ*\n	U, O, B, Z, X, J, and `*` in a protein
crlf	accept	dna	>a\r\nACGTACGT\r\nGG\r\n	CRLF line endings
oneline	accept	dna	>a\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>b\nAC\n	a long line beside a short one
pipes	accept	protein	>sp|P12345|PROT_HUMAN Some protein OS=Homo sapiens\nMKWV\n	UniProt header
utf8	accept	dna	>s\303\251q\nACGT\n	UTF-8 letters in the name
nofinal	policy	dna	>a\nACGTACGT\nGG	no final newline
gap	policy	dna	>a\nACGT--ACGT\n	gaps in DNA
stopdna	policy	dna	>a\nACGT*\n	`*` in DNA
uracil	policy	dna	>a\nACGTUACGT\n	U in DNA
dot	policy	dna	>a\nACGT.ACGT\n	`.` as a gap in DNA
spaced	policy	dna	>a\nACGT ACGT\n	a space inside a line
tabend	policy	dna	>a\nACGTACGT\t\nACGTACGT\n	a tab at the end of a line
twice	policy	dna	>a\nACGT\n>b\nACGT\n	two records with the same sequence
emptyfile	policy	dna		an empty file
ROWS
}
edge_list() { edge_rows | awk -F'\t' -v OFS='\t' '{ print $1, $2, $5 }'; }
edge_case() { # lane edge
    EDGE_FAM=valid EDGE_PATHS="$VALID_EDGES/$2.fa"
    EDGE_PARAMS="type=$(edge_rows | awk -F'\t' -v e="$2" '$1 == e { print $3 }')"
}

# --- defect sweep -------------------------------------------------------------
# Real records with one defect each: per tool and kind, how many files it
# noticed, by its exit status or a warning, and how many of those it placed on
# the defect's line. The last field of a kind is the code z-fasta must give it.
SWEEP_SOURCES="human-transcripts human-proteome"
SWEEP_PER_KIND=40
SWEEP_KINDS="longer|a line longer than the first|format.inconsistent_wrapping
shorter|a short line before the last|format.inconsistent_wrapping
blank|a blank line inside a record|format.blank_sequence_line
mixedeol|CRLF on one line only|format.mixed_line_endings
trailing|spaces at the end of a line|format.sequence_whitespace
inner|a space inside a line|format.sequence_whitespace
letter|a letter outside the alphabet|sequence.invalid_symbol
digit|a digit in the sequence|sequence.invalid_symbol
control|a control byte in the sequence|fasta.sequence_control_byte
lostmark|a header that lost its >|sequence.invalid_symbol
joined|a header joined to the line before it|fasta.sequence_header_marker
noname|a header with no name|fasta.empty_identifier
samename|a name used twice|fasta.duplicate_identifier
empty|a record with no sequence|fasta.empty_record
before|text before the first header|fasta.content_before_header"
# Writes FILE with one KIND defect at a place SEED picks; prints the first and
# last line that show it.
inject() { # source kind seed file
    awk -v kind="$2" -v seed="$3" -v out="$4" -v protein="$([[ "$1" == human-proteome ]] && echo 1 || echo 0)" '
        { line[NR] = $0; if (/^>/) head[++heads] = NR; else if (NR > 2 && line[NR - 1] !~ /^>/) inside[++n] = NR - 1 }
        END {
            srand(seed)
            # A full line inside a record, neither its first nor its last.
            do { at = inside[1 + int(rand() * n)] } while (line[at] ~ /^>/ || line[at - 1] ~ /^>/ || line[at + 1] ~ /^>/)
            h = head[2 + int(rand() * (heads - 2))]; p = 2 + int(rand() * (length(line[at]) - 3)); first = last = at
            left = substr(line[at], 1, p - 1); right = substr(line[at], p + 1)
            if (kind == "longer") line[at] = line[at] "ACA"
            else if (kind == "shorter") { line[at] = substr(line[at], 4); last = at + 1 }
            else if (kind == "blank") { line[at] = "\n" line[at]; last = at + 1 }
            else if (kind == "mixedeol") { line[at] = line[at] "\r"; first = at - 1; last = at + 1 }
            else if (kind == "trailing") line[at] = line[at] "  "
            else if (kind == "inner") line[at] = left " " right
            else if (kind == "letter") line[at] = left (protein ? "!" : "E") right
            else if (kind == "digit") line[at] = left "7" right
            else if (kind == "control") line[at] = left "\001" right
            else {
                first = last = h
                if (kind == "lostmark") line[h] = substr(line[h], 2)
                else if (kind == "joined") { line[h - 1] = line[h - 1] line[h]; line[h] = ""; skip = h; first = last = h - 1 }
                else if (kind == "noname") line[h] = ">"
                else if (kind == "samename") line[h] = line[head[1]]
                else if (kind == "empty") { line[h] = ">an_empty_record\n" line[h]; last = h + 1 }
                else if (kind == "before") { line[1] = "exported today\n" line[1]; first = 1; last = 2 }
            }
            for (i = 1; i <= NR; i++) if (i != skip) print line[i] > out
            print first, last
        }' "$VALID_EDGES/$1.sample"
}
sweep_jobs() { local kind i; while IFS='|' read -r kind _; do for ((i = 0; i < SWEEP_PER_KIND; i++)); do printf '%s %s\n' "$kind" "$i"; done; done <<<"$SWEEP_KINDS"; }
sweep_one() { # "kind index"
    local kind="${1% *}" i="${1#* }" src sources first last name rc line file cmd type codes
    read -r -a sources <<<"$SWEEP_SOURCES"
    src="${sources[$((i % ${#sources[@]}))]}" type="$(case_params valid "$src")"
    file="$(mktemp "/var/tmp/bench-validate-sweep.XXXXXX")"
    read -r first last < <(inject "$src" "$kind" $((i * 7919 + ${#kind})) "$file")
    for name in "${LANES[@]}"; do
        rc=0
        cmd="$(LINK="$file" expand valid "$name" "$file" "$type")"
        $cmd >"$file.out" 2>"$file.err" || rc=$?
        rm -f -- "$file.fai"
        # Each tool's own words for a line, from its first message, and z-fasta's codes.
        codes=-
        [[ "$name" != z-fasta ]] || codes="$(sed -n -E 's/^(error|warning) \[([a-z_.]+)\].*/\2/p' "$file.out" | sort | paste -sd+)"
        case "$name" in
            z-fasta) line="$(grep -o -m1 -E 'first at line [0-9]+' "$file.out" | grep -o '[0-9]*$')" || line="" ;;
            samtools) line="$(grep -o -m1 -E 'at line [0-9]+' "$file.err" | grep -o '[0-9]*$')" || line=""; [[ "$rc" != 0 ]] || ! grep -q '^\[W::' "$file.err" || rc=1 ;;
            *) line="$(sed 's/\x1b\[[0-9;]*m//g' "$file.err" | grep -o -m1 -E 'line:? [0-9]+' | grep -o '[0-9]*$')" || line="" ;;
        esac
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$kind" "$i" "$rc" "$([[ -z "$line" ]] && echo - || { ((line >= first && line <= last)) && echo 1 || echo 0; })" "${codes:--}"
    done
    rm -f -- "$file" "$file.out" "$file.err"
}
feature_prepare() {
    local key src name text
    key="$({ declare -f feature_prepare edge_rows; for src in $SWEEP_SOURCES; do fileid "$(fasta_of "$src")"; done; } | cksum)"
    [[ "$(cat "$VALID_EDGES/edges.key" 2>/dev/null)" != "$key" ]] || return 0
    mkdir -p -- "$VALID_EDGES"
    while IFS=$'\t' read -r name _ _ text _; do printf "$text" >"$VALID_EDGES/$name.fa"; done < <(edge_rows)
    # The first records of each source that together pass 200 KB, whole.
    for src in $SWEEP_SOURCES; do awk '/^>/ && b > 200000 { exit } { b += length($0); print }' "$(fasta_of "$src")" >"$VALID_EDGES/$src.sample"; done
    printf '%s\n' "$key" >"$VALID_EDGES/edges.key"
}
# What --fix makes of each kind of defect: "clean" when the copy then passes
# without a warning and holds the same bases, "same" when z-fasta says the
# defect is still there, "refused" when it writes no copy, or what went wrong.
repair_jobs() { local kind i; while IFS='|' read -r kind _; do for i in 1 2 3 4 5 6; do printf '%s %s\n' "$kind" "$i"; done; done <<<"$SWEEP_KINDS"; }
bases_of() { grep -v '^>' "$1" | tr -d ' \t\r\n' | cksum; }
repair_one() { # "kind index"
    local kind="${1% *}" i="${1#* }" file state rc=0
    file="$(mktemp "/var/tmp/bench-validate-repair.XXXXXX")"
    inject "$([[ $((i % 2)) == 0 ]] && echo human-transcripts || echo human-proteome)" "$kind" $((i * 104729)) "$file" >/dev/null
    "$ZFASTA" validate --fix -o "$file.fixed" "$file" >/dev/null 2>&1 || true
    if [[ ! -s "$file.fixed" ]]; then state=refused
    elif [[ "$(bases_of "$file")" != "$(bases_of "$file.fixed")" ]]; then state='wrong: other bases'
    else
        "$ZFASTA" validate "$file.fixed" >/dev/null 2>&1 || rc=$?
        if [[ "$rc" == 0 ]]; then state=clean; else state=same; fi
    fi
    printf '%s\t%s\t%s\n' "$kind" "$i" "$state"
    rm -f -- "$file" "$file.fixed"
}
# Every option of validate on each real file (bench/lib/findings.py).
option_jobs() { tr , '\n' <<<"$REAL_SOURCES"; }
option_one() { # source
    local work rc=0 type
    type="$(case_params valid "$1")"
    work="$(mktemp -d /var/tmp/bench-validate-options.XXXXXX)"
    python3 -I "$BENCH/lib/findings.py" "$ZFASTA" "$(fasta_of "$1")" "${type#type=}" "$work" | sed "s/^/$1\t/" || rc=$?
    rmdir -- "$work"
    ((rc <= 1))
}
memory_jobs() { printf '%s\n' 'validate|none|validate|8448' 'validate --index|zfi|validate --index|8832'; }
feature_check() {
    memory_stays_level
    cached_step options "$(zfasta_id; cksum <"$BENCH/lib/findings.py")" option_jobs option_one
    ! grep 'wrong: ' "$RESULTS/options.tsv" >&2 || die 'an option of z-fasta validate gave another answer'
    cached_step sweep "$(printf '%s\n' "${LANE_ID[@]}" | sort; printf '%s\n' "$SWEEP_KINDS" "$SWEEP_PER_KIND" "$SWEEP_SOURCES"; declare -f inject sweep_one | cksum)" sweep_jobs sweep_one
    # z-fasta must notice every defect it is given.
    awk -F'\t' '$1 == "z-fasta" && $4 != 1 && $4 != 2 { n[$2]++ } END { for (k in n) { print k, n[k]; bad = 1 } exit bad }' "$RESULTS/sweep.tsv" >"$RESULTS/sweep.missed" ||
        die "z-fasta missed defects: $(paste -sd, - <"$RESULTS/sweep.missed")"
    awk -F'\t' -v kinds="$SWEEP_KINDS" 'BEGIN { n = split(kinds, k, "\n"); for (i = 1; i <= n; i++) { split(k[i], q, "|"); want[q[1]] = q[3] } }
        $1 == "z-fasta" && index("+" $6 "+", "+" want[$2] "+") == 0 { print $2 ": " $6; bad = 1 } END { exit bad }' "$RESULTS/sweep.tsv" >"$RESULTS/sweep.missed" ||
        die "z-fasta gave a defect another code: $(sort -u "$RESULTS/sweep.missed" | paste -sd, -)"
    cached_step repair "$(zfasta_id; printf '%s\n' "$SWEEP_KINDS"; declare -f inject repair_one | cksum)" repair_jobs repair_one
    ! grep 'wrong' "$RESULTS/repair.tsv" >&2 || die 'z-fasta --fix changed bases'
}

# --- report -------------------------------------------------------------------
figure defects defects "One defect in real records: who notices, and who finds the line" "$SWEEP_PER_KIND"
figure files files "Validating each real file" "valid"
figure isocost isocost "Time against memory, relative to z-fasta" "valid/Validating a file"
figure sweep size "Validating, by the size of the file" "valid/bytes/size-1m+size-10m+size-100m+size-1g"
figure sweep records "Validating, by the number of records in the file" "valid/records/size-100m+records-1k+records-10k+records-100k+records-1m"
figure edges edges "What each tool does with unusual but valid files" "-"

# defects.tsv for plot.py and the table: tool, kind, label, noticed, located.
feature_tables() {
    {
        printf 'tool\tkind\tlabel\tnoticed\tlocated\tgiven\n'
        awk -F'\t' -v kinds="$SWEEP_KINDS" 'FILENAME ~ /style.tsv$/ { if (FNR > 1) { name[++t] = $1; label[$1] = $2 } next }
            { given[$1, $2]++; if ($4 != 0 && ($4 < 128 || $4 == 255)) seen[$1, $2]++; if ($4 != 0 && $5 == 1) at[$1, $2]++ }
            END { n = split(kinds, k, "\n"); for (i = 1; i <= n; i++) { split(k[i], q, "|"); for (j = 1; j <= t; j++)
                printf "%s\t%s\t%s\t%d\t%d\t%d\n", label[name[j]], q[1], q[2], seen[name[j], q[1]], at[name[j], q[1]], given[name[j], q[1]] } }' "$REPORT_DIR/style.tsv" "$RESULTS/sweep.tsv"
    } >"$REPORT_DIR/defects.tsv"
}
repair_table() {
    awk -F'\t' -v kinds="$SWEEP_KINDS" '{ s[$1] = s[$1] (index(s[$1], $3) ? "" : (s[$1] == "" ? "" : ", ") $3) }
        END { print "Defect\tCode\tAfter `--fix`"; say["clean"] = "repaired"; say["same"] = "reported again"; say["refused"] = "no copy written"
            n = split(kinds, k, "\n"); for (i = 1; i <= n; i++) { split(k[i], q, "|"); m = split(s[q[1]], v, ", "); out = ""
                for (j = 1; j <= m; j++) out = out (j > 1 ? ", or " : "") say[v[j]]; printf "%s\t`%s`\t%s\n", q[2], q[3], out } }' "$RESULTS/repair.tsv" | rep tsv
}
defects_total() { # tool label column
    awk -F'\t' -v l="$1" -v c="$2" '$1 == l { n += $c; g += $6 } END { printf "%d of %d", n, g }' "$REPORT_DIR/defects.tsv"
}
feature_readme() {
    local name
    readme_head "Validating" "\`z-fasta validate\` beside the two tools people use to check a FASTA. Neither does the same job: one checks letters, the other line widths."
    cat <<MD
A broken FASTA rarely fails where it broke. It fails three tools later, or gives a wrong answer and no error at all. So the first question here is not speed but what a check would have caught.

## Findings

- **Defects noticed:** with one defect put into real records, in $(grep -c . <<<"$SWEEP_KINDS") ways, z-fasta noticed $(defects_total z-fasta 4), samtools $(defects_total samtools 4), and SeqKit $(defects_total SeqKit 4).
- **Defects located:** z-fasta named the line of $(defects_total z-fasta 5).
- **A genome:** a full check of 3.1 billion bases takes $(rep value valid human-genome z-fasta time). SeqKit takes $(rep value valid human-genome seqkit time) and samtools $(rep value valid human-genome samtools time) for their part of it.
- **Memory:** $(rep range valid z-fasta memory real) on the real files and $(rep value valid records-1m z-fasta memory) with 1,000,000 records. Finding a name used twice takes 8 bytes for each name, up to 8 MiB, and more names go to a temporary file; the other two do not look for that.

## What each tool notices

$(picture defects "For each kind of defect, the share of files in which each tool noticed it and found its line")
Each bar is $SWEEP_PER_KIND files: the start of the human transcripts or the human proteome with one defect in a random place. The dark part is where the tool named the right line. Noticed means an exit status other than 0, or a warning. The kinds are what z-fasta checks for, so the figure says how much of that the other two cover. It is not a verdict on them: neither was made to validate.

MD
    for name in "${LANES[@]}"; do [[ -z "${LANE_NOTE[$name]}" ]] || printf -- '- `%s %s`: *%s*\n' "${TOOL_LABEL[$name]}" "$(version_of "$name")" "${LANE_NOTE[$name]}"; done
    printf '\n'
    readme_right "The corpus files are valid, so the right answer to each is to accept it. The matrix holds small files that look unusual and are fine: a validator that stops on them cries wolf. Every option was also run on the real files, $(grep -c accept "$RESULTS/options.tsv") checks in all, with the expected counts from \`grep\`, \`tr\`, and a regular expression: each alphabet, both schemas, the header and name limits, both index formats, \`--strict\`, \`--fix --width\`, and standard input."
    cat <<MD
## The real files

$(picture files "Time and memory of validating each real file")
$(rep times valid)

$(more valid scan)

$(picture isocost "Time and peak memory of each tool relative to z-fasta")
## What a tool pays for

First the size of the file, always with 100 records in it:

$(picture size "Time and peak memory as the file grows from 1 MiB to 1 GiB")
Then the number of records, always in 100 MiB:

$(picture records "Time and peak memory as the number of records grows from 100 to 1,000,000")
## With the index, and with repair

\`--index\` compares the file with its index in the same pass. The other tools have nothing like it:

$(rep times index)

\`--fix\` writes a repaired copy in the same pass. It repairs layout and never touches bases, so a defect that needs a decision is reported again:

$(repair_table)

Rewrapping the uneven file, against SeqKit's \`seq -w 60\`, which checks nothing on the way:

$(rep times fix)

Peak memory:

$(rep memory fix)

## Where z-fasta is not ahead

$(rep behind valid fix)

MD
    readme_repro
}

bench_main "$@"
