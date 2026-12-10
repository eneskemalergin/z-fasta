# The .fai of one FASTA file, from its text alone: one "name length offset
# line_bases line_bytes" line per record into OUT, duplicate names included.
# Prints "records symbols min_len max_len". A blank line, a line longer than
# the record's first, or a line after a shorter one has no .fai: exit 1.
# Run with LC_ALL=C, so a character is a byte.
function fail(msg) { printf "error: %s at line %d\n", msg, NR > "/dev/stderr"; failed = 1; exit 1 }
function finish() {
    if (name == "") return
    if (!length_) fail("record " name " holds no sequence, before")
    printf "%s\t%.0f\t%.0f\t%d\t%d\n", name, length_, offset, bases, width > OUT
    records++; symbols += length_
    if (low == "" || length_ < low) low = length_
    if (length_ > high) high = length_
}
BEGIN { OUT = ENVIRON["OUT"]; at = 0 }
/^>/ {
    finish()
    at += length($0) + 1
    name = substr($1, 2)
    sub(/\r$/, "", name)
    if (name == "") fail("empty name")
    offset = at; length_ = bases = width = short = 0
    next
}
{
    raw = length($0); n = raw
    if (substr($0, raw) == "\r") n--
    if (name == "") fail("sequence before the first header")
    if (!n) fail("blank line")
    if (!bases) { bases = n; width = raw + 1 }
    else if (short || n > bases) fail("uneven line in " name)
    if (n < bases) short = 1
    else if (raw + 1 != width) fail("mixed line ending in " name)
    length_ += n; at += raw + 1
}
END {
    if (failed) exit 1
    finish()
    if (failed) exit 1
    printf "%d %.0f %d %d\n", records, symbols, low, high
}
