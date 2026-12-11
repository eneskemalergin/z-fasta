"""Every way of asking `z-fasta get` for sequence, against answers computed here.

    options.py Z_FASTA WORK_DIR [ROUNDS]

Writes small FASTA files in seven layouts, with names that hold ":" and "|",
lowercase, and every IUPAC code, then sends random requests through each source
(regions, open ranges, names, BED, and lists on stdin), each transform, and
both index formats, half of them with --annotate-rc and --summary, and compares
the whole output and the counts of the summary. Prints one line per layout:
"LAYOUT accept CHECKS", or "LAYOUT wrong: ..." with the first command that
differs, and exits 1 then.
"""

import random
import subprocess
import sys
from pathlib import Path

CODES = "ACGTURYSWKMBDHVN"
PAIRS = "TGCAAYRSWMKVHDBN"
COMPLEMENT = str.maketrans(CODES + CODES.lower(), PAIRS + PAIRS.lower())
# Each transform as (complemented, reversed).
TRANSFORMS = {(): (0, 0), ("--rc",): (1, 1), ("--complement-only",): (1, 0), ("--reverse-only",): (0, 1)}


def wrapped(sequence, widths, end="\n"):
    lines, at, turn = [], 0, 0
    while at < len(sequence):
        width = widths[turn % len(widths)]
        lines.append(sequence[at : at + width] + end)
        at, turn = at + width, turn + 1
    return "".join(lines)


LAYOUTS = {
    "even": lambda s, i: wrapped(s, [60]),
    "crlf": lambda s, i: wrapped(s, [60], "\r\n"),
    "oneline": lambda s, i: s + "\n",
    "narrow": lambda s, i: wrapped(s, [7]),
    "uneven": lambda s, i: wrapped(s, [60, 41, 73, 5]),
    "spaced": lambda s, i: wrapped(s, [50], "  \n") if i % 2 else wrapped(s, [50]),
    "blanks": lambda s, i: wrapped(s, [40]) + "\n" * (i % 3),
}
# Layouts whose records a .fai can describe.
EVEN = ("even", "crlf", "oneline", "narrow")


def make(draw, layout, path):
    records = {}
    for i in range(40):
        name = draw.choice(["r{}", "sp|P{}|X_HUMAN", "HLA:{}:01", "chr{}.alt"]).format(i)
        size = draw.choice([1, 2, 59, 60, 61, 120, 500, 3000, 70000 if i == 7 else 200])
        records[name] = "".join(draw.choices("ACGT" if i % 3 else CODES + "acgtn", k=size))
    text = "".join(f">{name} record {i}\n" + LAYOUTS[layout](s, i) for i, (name, s) in enumerate(records.items()))
    if layout == "crlf":
        text = text.replace("\r\n", "\n").replace("\n", "\r\n")
    path.write_bytes(text.encode())
    return records


def printed(answers):
    """What `get` prints: the header, and 60 bases to a line."""
    return "".join(f">{head}\n{wrapped(bases, [60])}" for head, bases in answers)


def requests(draw, records):
    """The sources with their arguments, stdin, and the (header, bases, strand) of each answer."""
    names = [draw.choice(list(records)) for _ in range(draw.choice([1, 2, 17, 90]))]
    spans = []
    for name in names:
        size = len(records[name])
        start = draw.randint(1, size)
        spans.append((name, start, draw.randint(start, size)))
    cut = lambda name, start, end: records[name][start - 1 : end]
    plain = [(f"{n}:{a}-{b}", cut(n, a, b), "+") for n, a, b in spans]
    whole = [(n, records[n], "+") for n in names]
    opened = [(f"{n}:{a}-{len(records[n])}", records[n][a - 1 :], "+") for n, a, _ in spans]
    leading = [(f"{n}:1-{b}", cut(n, 1, b), "+") for n, _, b in spans]
    strands = [draw.choice("+-.") for _ in spans]
    rows = "".join(f"{n}\t{a - 1}\t{b}\tx\t0\t{s}\n" for (n, a, b), s in zip(spans, strands))
    stranded = [(head, bases, s) for (head, bases, _), s in zip(plain, strands)]
    listed = "\n".join(names) + "\n"
    yield [f"{n}:{a}-{b}" for n, a, b in spans], None, plain
    yield [f"{n}:{a}-" for n, a, _ in spans], None, opened
    yield [f"{n}:{a}" for n, a, _ in spans], None, opened
    yield [f"{n}:-{b}" for n, _, b in spans], None, leading
    yield names, None, whole
    yield ["--names", "@"], listed, whole
    yield ["--names", "-"], listed, whole
    yield ["--bed", "@"], rows, plain
    yield ["--bed", "-"], rows, plain
    yield ["--bed", "@", "--strand-aware"], rows, stranded
    yield ["--bed", "-", "--honor-strand"], rows, stranded


def expected(answers, transform, annotate):
    """A minus row is turned first, and turning or complementing twice puts the bases back."""
    says = {(1, 1): " (reverse complement)", (1, 0): " (complement)", (0, 1): " (reverse)", (0, 0): ""}
    out = []
    for head, bases, strand in answers:
        complemented, turned = (flag ^ (strand == "-") for flag in TRANSFORMS[transform])
        bases = bases.translate(COMPLEMENT) if complemented else bases
        out.append((head + (says[complemented, turned] if annotate else ""), bases[::-1] if turned else bases))
    return out


def main(tool, work, rounds):
    draw, bad = random.Random(7), False
    work = Path(work)
    for layout in LAYOUTS:
        path, listing, checks, wrong = work / f"{layout}.fa", work / "list", 0, None
        records = make(draw, layout, path)
        for suffix in (".zfi", ".fai") if layout in EVEN else (".zfi",):
            for old in (".zfi", ".fai"):
                Path(f"{path}{old}").unlink(missing_ok=True)
            if suffix == ".zfi":
                subprocess.run([tool, "index", path], check=True, capture_output=True)
            else:
                rows = subprocess.run([tool, "index", "--emit-fai", path], check=True, capture_output=True).stdout
                Path(f"{path}.fai").write_bytes(rows)
            for _ in range(rounds):
                for args, text, answers in requests(draw, records):
                    for transform in TRANSFORMS:
                        # Alone, --annotate-rc has nothing to say and is refused.
                        extra = checks % 2 == 1 and bool(transform or "--strand-aware" in args or "--honor-strand" in args)
                        command = [tool, "get", str(path), *(str(listing) if a == "@" else a for a in args), *transform]
                        command += ["--annotate-rc", "--summary"] if extra else []
                        if "@" in args:
                            listing.write_text(text)
                        run = subprocess.run(command, input=text if "-" in args else "", capture_output=True, text=True)
                        checks += 1
                        want = expected(answers, transform, extra)
                        said = f"summary: regions={len(want)} total_bases={sum(len(bases) for _, bases in want)} " if extra else ""
                        if wrong is None and (run.returncode or run.stdout != printed(want) or not run.stderr.startswith(said)):
                            wrong = f"{suffix} {' '.join(command[3:])[:120]} (exit {run.returncode})"
        print(f"{layout} wrong: {wrong}" if wrong else f"{layout} accept {checks}")
        bad = bad or wrong is not None
        for name in (path, listing, Path(f"{path}.zfi"), Path(f"{path}.fai")):
            name.unlink(missing_ok=True)
    return bad


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 3))
