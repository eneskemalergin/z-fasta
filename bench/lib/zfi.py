"""Whether a .zfi describes its FASTA, read from its bytes alone.

    zfi.py INDEX FASTA

Decodes the records and side tables of a version 3 .zfi, reads each name in the
FASTA where the index puts the record's header, and compares them with the .fai
truth beside FASTA, or with a scan of FASTA when no .fai can describe it. The
name table must hold the first record of each name, once, the letters must add up
to the bases, and each run of N must be one in the FASTA, with none left out.
Prints accept, or "wrong: " and the first difference.
"""

import mmap
import re
import struct
import sys
from collections import deque
from itertools import zip_longest
from pathlib import Path

HEADER, SECTION = struct.Struct("<4sIQQII"), struct.Struct("<4sIQ")
NAME = re.compile(rb">([^ \t\r\n]*)")


def low(value, bits):
    return value & (1 << bits) - 1


def sections(data):
    """The bytes of each section, by its tag."""
    at = HEADER.size + SECTION.size * HEADER.unpack_from(data)[4] + 8
    found = {}
    for entry in range(HEADER.size, at - 8, SECTION.size):
        tag, _, size = SECTION.unpack_from(data, entry)
        found[tag] = data[at : at + size]
        at += size + -size % 8
    return found


def lines(sides, at, length):
    """(first base, offset, bytes, bases) of each line, from the runs of equal lines that a side table holds."""
    count = int.from_bytes(sides[at + 8 : at + 16], "little")
    runs = list(struct.iter_unpack("<QQII", sides[at + 16 : at + 16 + 24 * count]))
    out = []
    for (first, offset, width, bases), end in zip(runs, [run[0] for run in runs[1:]] + [length]):
        out += [(first + i * bases, offset + i * width, width, bases) for i in range((end - first) // bases)]
    return out


def records(parts, text):
    """(name, length, offset, line bases, line bytes), or a record's lines in place of the last two."""
    for a, b in struct.iter_unpack("<QQ", parts[b"RECS"]):
        check = a ^ b
        check ^= check >> 32
        check ^= check >> 16
        header, length, shape = low(a, 44), low(b, 40), a >> 44 | low(b >> 40, 14) << 20
        name = NAME.match(text, header)
        if low(check ^ check >> 8, 8) != 0xA5 or not name:
            yield None
        elif b >> 55 & 1:
            table = lines(parts[b"SIDE"], 8 * shape, length)
            yield name[1], length, table[0][1], table
        else:
            bases = shape >> 16 or length
            yield name[1], length, header + low(shape, 16), bases, bases + 1 + (b >> 54 & 1)


def numbers(table, count):
    """The record numbers in the slots of a name table, ascending."""
    slots = (slot for at in range(0, len(table), 512) for slot, in struct.iter_unpack("<I", table[at + 8 : at + 512]))
    return sorted(filter(None, (low(slot, count.bit_length()) for slot in slots)))


def cut(text, record, start, end):
    """The bases of a record from start up to end, from the FASTA."""
    if len(record) == 5:
        bases, width = record[3:]
        first, last = (record[2] + at // bases * width + at % bases for at in (start, end - 1))
        return text[first : last + 1].translate(None, b"\r\n")
    covered = [line for line in record[3] if line[0] < end and line[0] + line[3] > start]
    return b"".join(text[line[1] : line[1] + line[2]] for line in covered).translate(None, b" \t\r\n")[start - covered[0][0] :][: end - start]


def is_run(text, record, start, size):
    """Whether a record has size N at start, and another base or its end on both sides."""
    before, after = min(start, 1), min(record[1] - start - size, 1)
    found = cut(text, record, start - before, start + size + after).upper()
    return found[before : before + size] == b"N" * size and b"N" not in found[:before] + found[before + size :]


def described(index):
    for line in index.read_bytes().splitlines():
        name, length, offset, bases, width = line.rsplit(b"\t", 4)
        yield name, int(length), int(offset), int(bases), int(width)


def scanned(fasta):
    """The same facts from the FASTA: every line of a record that holds bases."""
    name, found, at, total = None, [], 0, 0
    with open(fasta, "rb") as file:
        for line in file:
            if line.startswith(b">"):
                if found:
                    yield name, total, found[0][1], found
                name, found, total = NAME.match(line)[1], [], 0
            elif bases := len(line.translate(None, b" \t\r\n")):
                found.append((total, at, len(line), bases))
                total += bases
            at += len(line)
    if found:
        yield name, total, found[0][1], found


def same(got, want):
    if got is None or want is None or got[:3] != want[:3]:
        return False
    if len(want) == 5:
        # The bytes of a line decide nothing in a record that has only one.
        return got[3:4] == want[3:4] and (len(got) == 5) and (got[4] == want[4] or want[1] <= want[3])
    if len(got) == 4:
        return got[3] == want[3]
    # A record with even lines may keep only their shape: its lines must fit it.
    bases, width = got[3:]
    return all(line[0] == i * bases and line[1] == got[2] + i * width and line[3] <= bases for i, line in enumerate(want[3]))


def main(index, fasta):
    data = Path(index).read_bytes()
    magic, count, source, *_ = HEADER.unpack_from(data)
    if magic != b"ZFI\x03":
        return "wrong: not a version 3 .zfi"
    if source != Path(fasta).stat().st_size:
        return "wrong: another file's size"
    parts, truth = sections(data), Path(f"{fasta}.fai")
    letters = {word >> 56: low(word, 56) for word, in struct.iter_unpack("<Q", parts[b"LETT"][16:])}
    runs, bases, ns = deque(struct.iter_unpack("<QII", parts.get(b"NRUN", bytes(8))[8:])), 0, 0
    first = {}
    with open(fasta, "rb") as file, mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ) as text:
        for at, (got, want) in enumerate(zip_longest(records(parts, text), described(truth) if truth.exists() else scanned(fasta))):
            if not same(got, want):
                return f"wrong: record {at + 1}"
            first.setdefault(got[0], at + 1)
            bases += got[1]
            while runs and runs[0][1] == at:
                start, _, size = runs.popleft()
                if not is_run(text, got, start, size):
                    return f"wrong: a run of N in record {at + 1}"
                ns += size
    if len(parts[b"RECS"]) != 16 * count or numbers(parts[b"NAME"], count) != list(first.values()):
        return "wrong: the name table"
    if sum(letters.values()) != bases:
        return "wrong: the letters"
    if b"NRUN" in parts and (runs or ns != letters.get(ord("N"), 0)):
        return "wrong: the runs of N"
    return "accept"


if __name__ == "__main__":
    print(main(*sys.argv[1:3]))
