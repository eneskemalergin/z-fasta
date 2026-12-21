"""Request lists for `get` and the bases each must return, from the FASTA alone.

    requests.py FASTA OUT_DIR [lists]
    requests.py --sum BASES... > SUM
    requests.py --check SUM [any-order|exact] < OUTPUT

The first writes, with a fixed seed:
  one.region        50 bases in the record halfway through the file
  many-N.bed        N regions of 200 bases (or the longest record that fits),
                    records drawn in proportion to their length; N is 1 to 10,000
  names.txt         1,000 whole records of at most 100,000 bases
  record.region     the longest record
  rc.region         up to 1,000,000 bases from the middle of the longest record,
                    reverse-complemented; plain, complement, and reverse hold
                    the same region turned in the other ways, or not at all
  span-N.region     N bases from the same place, N being 100 to 1,000,000
and with lists, for a file of many records:
  list-N.txt        N whole records in the order of the file, N being 1,000,
                    100,000, or all of them; list-N-shuffled holds the same
                    names shuffled
Each list has a .regions twin (NAME:START-END, or NAME) and a .sum holding three
checksums of its answer: one sequence per line, in request order and sorted, and
the text samtools prints, the region as the header and 60 bases to a line.
A record's place comes from FASTA.fai where there is one; otherwise the file is
scanned line by line.

The second writes the .sum of the sequences given, without the third checksum.
The third prints a verdict on a tool's FASTA output against a .sum: accept, or
"wrong: " and what differs. Headers and line widths count only with exact. With
any-order the records may come in another order, for a tool that writes them as
it meets them.
"""

import bisect
import mmap
import random
import sys
import zlib
from itertools import accumulate
from pathlib import Path

COUNTS = (1, 10, 100, 1000, 10000)
SPANS = (100, 1000, 10000, 100000, 1000000)
COMPLEMENT = bytes.maketrans(b"ACGTURYSWKMBDHVNacgturyswkmbdhvn", b"TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn")


class Fasta:
    def __init__(self, path):
        with open(path, "rb") as file:
            self.data = mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ)
        self.names, self.lengths, self.places = [], [], []
        index = Path(f"{path}.fai")
        if index.exists():
            for line in index.read_text().splitlines():
                name, length, offset, bases, width = line.rsplit("\t", 4)
                self.add(name, int(length), (int(offset), int(bases), int(width)))
        else:
            self.scan()

    def add(self, name, length, place):
        self.names.append(name)
        self.lengths.append(length)
        self.places.append(place)

    def scan(self):
        at = self.data.find(b">")
        while at >= 0:
            start = self.data.find(b"\n", at) + 1
            after = self.data.find(b"\n>", start - 1)
            end = after + 1 if after >= 0 else len(self.data)
            name = self.data[at + 1 : start].split()[0].decode()
            self.add(name, len(strip(self.data[start:end])), (start, end))
            at = after + 1 if after >= 0 else -1

    def bases(self, record, start, end):
        """Bases START to END of a record, 1-based and inclusive."""
        place = self.places[record]
        if len(place) == 2:
            return strip(self.data[place[0] : place[1]])[start - 1 : end]
        offset, bases, width = place
        byte = lambda base: offset + base // bases * width + base % bases
        return strip(self.data[byte(start - 1) : byte(end - 1) + 1])


def strip(text):
    return text.translate(None, b"\r\n \t")


def save(path, text):
    """An unchanged file keeps its time, and with it every check made on it."""
    if not path.exists() or path.read_text() != text:
        path.write_text(text)


def write(out, stem, fasta, rows, whole=False, turn=bytes, strand=""):
    answers = [turn(fasta.bases(*row)) for row in rows]
    names = [fasta.names[row[0]] for row in rows]
    regions = names if whole else [f"{name}:{start}-{end}" for name, (_, start, end) in zip(names, rows)]
    save(out / f"{stem}.regions", "".join(f"{region}\n" for region in regions))
    if not whole:
        save(out / f"{stem}.bed", "".join(f"{name}\t{start - 1}\t{end}{strand}\n" for name, (_, start, end) in zip(names, rows)))
    text = 0
    for region, bases in zip(regions, answers):
        text = zlib.crc32(b">" + region.encode() + b"\n" + b"".join(bases[i : i + 60] + b"\n" for i in range(0, len(bases), 60)), text)
    save(out / f"{stem}.sum", " ".join([*summary(answers), f"{text:08x}"]) + "\n")


def summary(answers):
    """The number of sequences and bases, and their checksums in order and sorted."""
    sums = []
    for order in (answers, sorted(answers)):
        total = 0
        for bases in order:
            total = zlib.crc32(b"\n", zlib.crc32(bases, total))
        sums.append(f"{total:08x}")
    return [str(len(answers)), str(sum(map(len, answers))), *sums]


def check(path, any_order, exact):
    text = sys.stdin.buffer.read()
    records = text[1:].split(b"\n>") if text.startswith(b">") else []
    got = summary([record.partition(b"\n")[2].translate(None, b"\r\n") for record in records])
    want = Path(path).read_text().split()
    if got == want[:4] or (any_order and got[3] == want[3]):
        return "wrong: headers or line width" if exact and len(want) > 4 and f"{zlib.crc32(text):08x}" != want[4] else "accept"
    if got[0] != want[0]:
        return f"wrong: {got[0]} of {want[0]} records"
    if got[1] != want[1]:
        return f"wrong: {got[1]} of {want[1]} bases"
    return "wrong: order" if got[3] == want[3] else "wrong: other bases"


def main(path, out, *more):
    fasta, out = Fasta(path), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    draw = random.Random(20)
    count = len(fasta.names)
    longest = max(range(count), key=fasta.lengths.__getitem__)

    middle = next(record for record in range(count // 2, count) if fasta.lengths[record] >= 50)
    start = (fasta.lengths[middle] - 50) // 2 + 1
    write(out, "one", fasta, [(middle, start, start + 49)])

    size = min(200, fasta.lengths[longest])
    ends = list(accumulate(length if length >= size else 0 for length in fasta.lengths))
    rows = []
    for _ in range(max(COUNTS)):
        record = bisect.bisect_right(ends, draw.randrange(ends[-1]))
        start = draw.randint(1, fasta.lengths[record] - size + 1)
        rows.append((record, start, start + size - 1))
    for wanted in COUNTS:
        write(out, f"many-{wanted}", fasta, rows[:wanted])

    short = [record for record in range(count) if fasta.lengths[record] <= 100000]
    picked = draw.sample(short, min(1000, len(short)))
    if picked:
        write(out, "names", fasta, [(record, 1, fasta.lengths[record]) for record in picked], whole=True)
    write(out, "record", fasta, [(longest, 1, fasta.lengths[longest])], whole=True)
    span = min(1000000, fasta.lengths[longest])
    start = (fasta.lengths[longest] - span) // 2 + 1
    turns = {"plain": bytes, "complement": lambda b: b.translate(COMPLEMENT), "reverse": lambda b: b[::-1], "rc": lambda b: b.translate(COMPLEMENT)[::-1]}
    for stem, turn in turns.items():
        write(out, stem, fasta, [(longest, start, start + span - 1)], turn=turn, strand="\t.\t0\t-" if stem == "rc" else "")
    for wanted in SPANS:
        if wanted <= fasta.lengths[longest]:
            write(out, f"span-{wanted}", fasta, [(longest, start, start + wanted - 1)])
    if "lists" in more:
        for wanted in (1000, 100000, count):
            picked = sorted(draw.sample(range(count), min(wanted, count)))
            for order in ("", "-shuffled"):
                if order:
                    draw.shuffle(picked)
                stem = f"list-{'all' if wanted == count else wanted}{order}"
                write(out, stem, fasta, [(record, 1, fasta.lengths[record]) for record in picked], whole=True)


if __name__ == "__main__":
    if sys.argv[1] == "--check":
        print(check(sys.argv[2], "any-order" in sys.argv, "exact" in sys.argv))
    elif sys.argv[1] == "--sum":
        print(*summary([bases.encode() for bases in sys.argv[2:]]))
    else:
        main(*sys.argv[1:])
