# One synthetic FASTA file on stdout: RECORDS records, together just under
# BYTES, wrapped at WIDTHS in turn (0: one line), starting over in each record.
# MODE=plan prints the file's bytes, symbols, shortest, and longest record.
# Lengths are spread around their mean as the lengths in Swiss-Prot are, names
# have the form and size of UniProt's, and bases are slices of the pool, a real
# FASTA file. Values arrive through ENVIRON, without awk -v escape processing.
function mulmod(seed, factor, modulus) {
    return (((int(seed / 65536) * factor) % modulus) * 65536 + (seed % 65536) * factor) % modulus
}
# A length as a multiple of the mean: SHARE percent of Swiss-Prot is shorter.
function multiple(share,   i) {
    for (i = 2; share > percent[i]; i++) { }
    return ratio[i - 1] + (ratio[i] - ratio[i - 1]) * (share - percent[i - 1]) / (percent[i] - percent[i - 1])
}
function length_of(r,   len) {
    len = int(multiple(mulmod(r, 1103515245, 1000003) / 1000003 * 99.8) * mean)
    return len < 1 ? 1 : len
}
function lines_of(len,   whole) {
    if (nw == 1) return widths[1] + 0 ? int((len + widths[1] - 1) / widths[1]) : 1
    whole = int(len / turn); len -= whole * turn; whole *= nw
    for (i = 1; len > 0; i++) { len -= widths[i]; whole++ }
    return whole
}
# No two of the first 36^6 records share an accession.
function accession(r,   code, text, i) {
    code = mulmod(r, 1000000007, 2176782336)
    for (i = 0; i < 6; i++) { text = text substr("ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789", code % 36 + 1, 1); code = int(code / 36) }
    return text
}
BEGIN {
    points = split("0 1 5 10 20 30 40 50 60 70 80 90 95 98 99 99.8", percent, " ")
    split("0.006 0.083 0.201 0.275 0.405 0.534 0.667 0.815 0.961 1.143 1.369 1.832 2.421 3.377 4.236 7.710", ratio, " ")
    n = ENVIRON["RECORDS"] + 0; eol = ENVIRON["ENDINGS"] == "crlf" ? "\r\n" : "\n"
    nw = split(ENVIRON["WIDTHS"], widths, " ")
    for (i = 1; i <= nw; i++) turn += widths[i]
    head = length(">gn|" accession(1) "|" accession(1) "_SEQ synthetic" eol)
    # Corrects the mean until the file is at most half a percent short.
    target = ENVIRON["BYTES"] + 0; mean = target / n - head
    for (tries = 1; ; tries++) {
        bytes = symbols = longest = 0; shortest = target
        for (r = 1; r <= n; r++) {
            len = length_of(r); symbols += len; bytes += head + len + lines_of(len) * length(eol)
            if (len < shortest) shortest = len
            if (len > longest) longest = len
        }
        if (bytes <= target && bytes >= 0.995 * target) break
        if (tries == 40) { print "error: no mean length fits" > "/dev/stderr"; exit 1 }
        mean *= target * 0.998 / bytes
    }
    if (ENVIRON["MODE"] == "plan") { printf "%.0f %.0f %d %d\n", bytes, symbols, shortest, longest; exit }
    want = longest + 4000000
    while (have < want && (getline line < ENVIRON["POOL"]) > 0)
        if (line !~ /^>/) { part[++parts] = line; have += length(line) }
    for (i = 1; i <= parts; i++) { chunk = chunk part[i]; if (i % 1000 == 0) { pool = pool chunk; chunk = "" } }
    pool = pool chunk
    slots = length(pool) - longest
    if (slots < 1) { print "error: the pool is too short" > "/dev/stderr"; exit 1 }
    for (r = 1; r <= n; r++) {
        name = accession(r); len = length_of(r); from = mulmod(r, 2654435761, slots) + 1
        printf ">gn|%s|%s_SEQ synthetic%s", name, name, eol
        for (i = at = 0; at < len; at += width) {
            width = widths[i++ % nw + 1] + 0
            if (!width || width > len - at) width = len - at
            printf "%s%s", substr(pool, from + at, width), eol
        }
    }
}
