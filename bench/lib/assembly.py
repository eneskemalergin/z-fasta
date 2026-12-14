"""Every form of `z-fasta stats` on one file, against gaps and contigs worked out here.

    assembly.py Z_FASTA FASTA INDEXED

INDEXED is a link to FASTA with a .zfi beside it. The report is asked for with a
genome size and the assembly view, from the file, from its index, and from a
pipe. The counts come from the text alone: a gap is 10 or more N, and a contig
what lies between two. The text, the table, and the JSON must hold the same
values. A protein file must be refused, and is then compared without the view.
Prints one line per check, "CHECK accept" or "CHECK wrong: ...", and exits 1
when one is wrong.
"""

import json
import mmap
import re
import subprocess
import sys

GAP = b"N" * 10
MARKS = (1_000, 5_000, 10_000, 25_000, 50_000)
UPPER = bytes(range(256)).upper()


def records(path):
    """Each sequence, in capitals and without white space; one at a time, since a genome is larger than the memory allowed."""
    with open(path, "rb") as file, mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ) as text:
        at = text.find(b">")
        while at != -1:
            line = text.find(b"\n", at)
            end = text.find(b"\n>", line)
            yield text[line : end if end != -1 else len(text)].translate(UPPER, b"\r\n \t")
            at = -1 if end == -1 else end + 1


def pieces(sequence):
    """The lengths of the gaps and of what lies between them."""
    gaps, contigs, at = [], [], 0
    first = sequence.find(GAP)
    while first != -1:
        last = re.compile(b"N+").match(sequence, first).end()
        gaps.append(last - first)
        contigs.append(first - at)
        at, first = last, sequence.find(GAP, last)
    contigs.append(len(sequence) - at)
    return gaps, [length for length in contigs if length]


def reach(lengths, size, share):
    """The length and the rank at which the longest hold SHARE percent of SIZE."""
    held = 0
    for rank, length in enumerate(lengths, 1):
        held += length
        if held * 100 >= size * share:
            return str(length), str(rank)
    return None, None


def rounded(numerator, denominator, places=2):
    scaled = (numerator * 10**places * 2 + denominator) // (2 * denominator)
    return f"{scaled // 10**places}.{scaled % 10**places:0{places}d}"


def marks(prefix, g, lengths, size):
    for share in (50, 90):
        length, rank = reach(lengths, size, share)
        yield f"{prefix}n{g}{share}", length
        yield f"{prefix}l{g}{share}", rank
    yield f"{prefix}aun{g}", rounded(sum(length * length for length in lengths), size) if size else None


def expected(path, size):
    """The two sections, named as in the JSON."""
    lengths, gaps, contigs = [], [], []
    for sequence in records(path):
        if sequence:
            lengths.append(len(sequence))
            for found, all_of in zip(pieces(sequence), (gaps, contigs)):
                all_of.extend(found)
    lengths.sort(reverse=True)
    contigs.sort(reverse=True)
    genome = {"genome_size": str(size), "span_ratio": rounded(sum(lengths), size, 4), **dict(marks("", "g", lengths, size))}
    view = {"gap_min_length": "10", "gaps": str(len(gaps)), "gap_symbols": str(sum(gaps)), "contigs": str(len(contigs)),
            "contig_symbols": str(sum(contigs)), "longest_contig": str(contigs[0] if contigs else 0),
            **dict(marks("contig_", "", contigs, sum(contigs))), **dict(marks("contig_", "g", contigs, size))}
    for kind, found in (("records", lengths), ("contigs", contigs)):
        for mark in MARKS:
            kept = [length for length in found if length >= mark]
            view[f"{kind}_at_least_{mark}"] = {"count": str(len(kept)), "symbols": str(sum(kept))}
    return genome, view


def shown(value):
    """A value of the JSON as the text writes it."""
    if value is None:
        return "n/a"
    if isinstance(value, dict):
        return value["value"] if "value" in value else f"{value['count']} {value['symbols']}"
    return value


def main(tool, fasta, indexed):
    def ask(*options, path=fasta, stdin=None):
        return subprocess.run([tool, "stats", *options, path], stdin=stdin, capture_output=True, text=True)

    def judge(check, problem):
        nonlocal wrong
        wrong |= bool(problem)
        print(check, f"wrong: {problem}" if problem else "accept")

    wrong = False
    size = 3_100_000_000
    options = ["--genome-size", str(size), "--assembly"]
    genome, view = expected(fasta, size)
    if json.loads(ask("--json").stdout)["stats"]["composition"]["type"] == "protein":
        refused = [ask("--assembly", path=path) for path in (fasta, indexed)]
        judge("assembly of proteins", next((f"exit {run.returncode}" for run in refused if run.returncode != 1 or "[usage.option_requires]" not in run.stderr), ""))
        options, view = options[:2], None
    with open(fasta, "rb") as pipe:
        reports = {"file": ask("--json", *options), "index": ask("--json", *options, path=indexed), "pipe": ask("--json", *options, path="-", stdin=pipe)}
    for route, run in reports.items():
        stats = json.loads(run.stdout)["stats"] if run.returncode == 0 else {}
        judge(f"genome size, {route}", "" if stats.get("genome_size") == genome else "other marks")
        if view:
            judge(f"assembly, {route}", "" if stats.get("assembly") == view else "other gaps or contigs")

    values = {key: shown(value) for section in json.loads(reports["index"].stdout)["stats"].values() for key, value in section.items() if key != "index"}
    lines = dict(re.findall(r"^  (\w+): (.*)$", ask(*options, path=indexed).stdout, re.M))
    differs = [key for key, value in values.items() if lines.get(key) not in (value, f"{value}%") and not re.fullmatch(re.escape(value) + r" [\d.]+%", lines.get(key, ""))]
    judge("text and JSON", ", ".join(differs[:3]))
    head, row = (line.split("\t") for line in ask("--table", *options, path=indexed).stdout.splitlines())
    differs = [key for key, cell in zip(head, row) if cell != values.get(key, "n/a")]
    judge("table and JSON", ", ".join(differs[:3]))
    return wrong


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:4]))
