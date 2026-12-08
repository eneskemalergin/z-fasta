# One synthetic FASTA file on stdout: RECORDS records of equal length, together
# just under BYTES, wrapped at WIDTHS in turn (0: one line), starting over in
# each record. MODE=plan prints the file's exact bytes and symbols instead.
# Bases are slices of the pool, a real FASTA file, so letters are distributed
# as in one. Values arrive through ENVIRON, without awk -v escape processing.
function mulmod(seed, factor, modulus) {
    return (((int(seed / 65536) * factor) % modulus) * 65536 + (seed % 65536) * factor) % modulus
}
# The bytes of one record of LEN bases; leaves its line starts and widths.
function record(len,   at, w) {
    lines = 0
    for (at = 1; at <= len; at += w) {
        w = widths[lines % nw + 1] + 0
        if (!w || w > len) w = len
        start[++lines] = at; size[lines] = w
    }
    return head + len + lines * length(eol)
}
BEGIN {
    n = ENVIRON["RECORDS"] + 0; eol = ENVIRON["ENDINGS"] == "crlf" ? "\r\n" : "\n"
    nw = split(ENVIRON["WIDTHS"], widths, " ")
    header = ">r%07d synthetic" eol; head = length(sprintf(header, 1))
    share = int(ENVIRON["BYTES"] / n)
    lo = 1; hi = share
    while (lo < hi) { mid = int((lo + hi + 1) / 2); if (record(mid) <= share) lo = mid; else hi = mid - 1 }
    len = lo; bytes = record(len) * n
    if (ENVIRON["MODE"] == "plan") { printf "%.0f %.0f %d\n", bytes, len * n, len; exit }
    want = len < 2000000 ? 4000000 : len + 2000000
    while (have < want && (getline line < ENVIRON["POOL"]) > 0)
        if (line !~ /^>/) { part[++parts] = line; have += length(line) }
    for (i = 1; i <= parts; i++) { chunk = chunk part[i]; if (i % 1000 == 0) { pool = pool chunk; chunk = "" } }
    pool = pool chunk
    slots = length(pool) - len
    if (slots < 1) { print "error: the pool is too short" > "/dev/stderr"; exit 1 }
    for (r = 1; r <= n; r++) {
        s = substr(pool, mulmod(r, 2654435761, slots) + 1, len)
        printf header, r
        for (i = 1; i <= lines; i++) printf "%s%s", substr(s, start[i], size[i]), eol
    }
}
