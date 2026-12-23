"""The statistics of a FASTA file, counted from its text alone, and the check
of a tool's report against them.

    facts.py FASTA > FACTS
    facts.py --check FACTS TOOL [any] < REPORT

FACTS holds "field value" lines with z-fasta's field names. Record places come
from FASTA.fai where there is one, otherwise from the lines. The check prints
accept, or "wrong: FIELD" at the first field that differs, and then the groups
of fields the report holds. A number a tool rounds may differ by half its last
printed digit.
"""

import re
import sys
from math import floor
from pathlib import Path

AMINO = dict(
    a_alanine="A", r_arginine="R", n_asparagine="N", d_aspartate="D", c_cysteine="C", e_glutamate="E", q_glutamine="Q", g_glycine="G",
    h_histidine="H", i_isoleucine="I", l_leucine="L", k_lysine="K", m_methionine="M", f_phenylalanine="F", p_proline="P", s_serine="S",
    t_threonine="T", w_tryptophan="W", y_tyrosine="Y", v_valine="V", b_asx="B", z_glx="Z", j_xle="J", x_unknown="X", u_selenocysteine="U",
    o_pyrrolysine="O")
AMBIGUOUS = "RYSWKMBDHV"
# What a reader asks a report for, and the fields that answer it.
GROUPS = {
    "records and bases": ("records", "total_symbols"),
    "shortest and longest": ("shortest_length", "longest_length"),
    "their names": ("shortest_name", "longest_name"),
    "mean": ("mean",),
    "quartiles": ("q1", "median", "q3"),
    "N50 and L50": ("n50", "l50"),
    "N90 and L90": ("n90", "l90"),
    "auN": ("aun",),
    "GC": ("gc",),
    "GC skew": ("gc_skew",),
    "A, C, G, T": ("a", "c", "g", "t"),
    "N, U, IUPAC codes": ("n", "u", "iupac_ambiguous"),
    "lowercase": ("lowercase",),
    "amino acids": tuple(AMINO),
}


def tally(text):
    """How often each byte occurs. NumPy counts a genome in seconds; without it this is slow, and the same."""
    try:
        import numpy as np
    except ImportError:
        return [text.count(byte) for byte in range(256)]
    return np.bincount(np.frombuffer(text, dtype=np.uint8), minlength=256).tolist()


def records(path):
    """Names, lengths, and the counts of every byte in the sequences."""
    names, lengths, counts = [], [], [0] * 256
    index = Path(f"{path}.fai")
    with open(path, "rb") as file:
        if index.exists():
            while chunk := file.read(1 << 24):
                counts = list(map(int.__add__, counts, tally(chunk)))
            # Between the last base of a record and the first of the next lies a header.
            end, headers = 0, []
            for line in index.read_text().splitlines():
                name, length, offset, bases, width = line.rsplit("\t", 4)
                length, offset, bases, width = int(length), int(offset), int(bases), int(width)
                file.seek(end)
                headers.append(file.read(offset - end))
                end = offset + (length - 1) // bases * width + (length - 1) % bases + 1
                names.append(name)
                lengths.append(length)
            file.seek(end)
            headers.append(file.read())
            counts = list(map(int.__sub__, counts, tally(b"".join(headers))))
        else:
            pending = []
            for line in file:
                if line.startswith(b">"):
                    names.append(line[1:].split()[0].decode())
                    lengths.append(0)
                else:
                    pending.append(line.translate(None, b" \t\r\n"))
                    lengths[-1] += len(pending[-1])
                    if len(pending) == 100000:
                        counts = list(map(int.__add__, counts, tally(b"".join(pending))))
                        pending.clear()
            counts = list(map(int.__add__, counts, tally(b"".join(pending))))
    return names, lengths, [0] * 33 + counts[33:]


def median(values):
    """The whole number z-fasta prints, and the exact one, since a tool may round a half up."""
    middle = len(values) // 2
    twice = 2 * values[middle] if len(values) % 2 else values[middle - 1] + values[middle]
    return twice // 2, twice / 2


def rounded(numerator, denominator, places):
    """Half away from zero, in integers, so no digit depends on a float."""
    scaled = (abs(numerator) * 10**places * 2 + denominator) // (2 * denominator)
    sign = "-" if numerator < 0 and scaled else ""
    return f"{sign}{scaled // 10**places}.{scaled % 10**places:0{places}d}"


def facts(path):
    names, lengths, counts = records(path)
    up, total, half = sorted(lengths), sum(lengths), len(lengths) // 2
    yield "records", len(lengths)
    yield "total_symbols", total
    for which, length in (("shortest", up[0]), ("longest", up[-1])):
        yield f"{which}_length", length
        yield f"{which}_name", names[lengths.index(length)]
    yield "mean", total // len(lengths)
    yield "mean_exact", f"{total / len(lengths):.6f}"
    for field, part in (("q1", up[:half] or up), ("median", up), ("q3", up[-half:] if half else up)):
        yield field, median(part)[0]
        yield f"{field}_exact", median(part)[1]
    yield "range", up[-1] - up[0]
    for share in (50, 90):
        seen = 0
        for rank, length in enumerate(reversed(up), 1):
            seen += length
            if seen * 100 >= total * share:
                break
        yield f"n{share}", length
        yield f"l{share}", rank
    yield "aun", rounded(sum(length * length for length in lengths), total, 2)
    letter = lambda code: counts[ord(code)] + counts[ord(code.lower())]
    gap, stop = counts[ord("-")], counts[ord("*")]
    yield "gap", gap
    yield "stop", stop
    nucleotides = sum(map(letter, "ACGTUN" + AMBIGUOUS))
    if nucleotides * 10 > (total - gap - stop) * 9 or total == gap + stop:
        yield "invalid", total - gap - stop - nucleotides
        yield "type", "nucleotide"
        for code in "ACGTUN":
            yield code.lower(), letter(code)
        yield "iupac_ambiguous", sum(map(letter, AMBIGUOUS))
        g, c = letter("G"), letter("C")
        canonical = sum(map(letter, "ACGTU"))
        yield "gc", rounded(100 * (g + c), canonical, 2) if canonical else "n/a"
        yield "gc_of_all", rounded(100 * (g + c), total, 2)
        yield "gc_skew", rounded(g - c, g + c, 3) if g + c else "n/a"
    else:
        yield "type", "protein"
        for field, code in AMINO.items():
            yield field, letter(code)
        yield "invalid", total - gap - stop - sum(map(letter, AMINO.values()))
    yield "lowercase", sum(counts[ord("a") : ord("z") + 1])


def reported(tool, text, protein):
    """The fields of a tool's report: (name, value, tolerance)."""
    if tool == "seqkit":
        head, row = (line.split("\t") for line in text.splitlines()[:2])
        cell = dict(zip(head, row))
        for field, column in dict(records="num_seqs", total_symbols="sum_len", shortest_length="min_len", longest_length="max_len",
                                  q1_exact="Q1", median_exact="Q2", q3_exact="Q3", n50="N50", l50="N50_num").items():
            yield field, cell[column], 0.5 if field.endswith("_exact") else 0
        yield "mean_exact", cell["avg_len"], 0.05
        if not protein:
            yield "gc_of_all", cell["GC(%)"], 0.005
            yield "n", cell["sum_n"], 0
    elif tool == "seqtk":
        rows = [line.rsplit("\t", 12) for line in text.splitlines()]
        yield "records", len(rows), 0
        yield "total_symbols", sum(int(row[1]) for row in rows), 0
        if not protein:
            for at, field in enumerate("acgt", 2):
                yield field, sum(int(row[at]) for row in rows), 0
    else:
        for line in text.splitlines():
            if match := re.match(r"\s*([a-z][a-z0-9_]*)(?:: |\t)([^\t]*)", line):
                field, value = match.groups()
                field = field.removeprefix("indexed_")
                if field == "type":
                    value = value.split("_")[0]
                if field in ("path", "index", "size_bytes", "percent_denominator") or tool != "z-fasta" and field in ("gap", "stop", "invalid"):
                    continue
                yield field, value if field.endswith("_name") else value.split(" ")[0].rstrip("%"), 0


def check(path, tool):
    truth = dict(line.split(" ", 1) for line in Path(path).read_text().splitlines())
    seen = set()
    for field, value, tolerance in reported(tool, sys.stdin.read(), truth["type"] == "protein"):
        want = truth.get(field)
        if want is None:
            return f"wrong: {field} not expected"
        if str(value) != want and not (tolerance and abs(float(value) - float(want)) <= tolerance + 1e-9):
            return f"wrong: {field}"
        seen.add("gc" if field == "gc_of_all" else field.removesuffix("_exact"))
    groups = [name for name, fields in GROUPS.items() if seen.issuperset(fields)]
    return "accept\ngroups " + "/".join(groups) if seen else "wrong: no report"


if __name__ == "__main__":
    if sys.argv[1] == "--check":
        print(check(*sys.argv[2:4]))
    else:
        for name, value in facts(sys.argv[1]):
            print(name, value)
