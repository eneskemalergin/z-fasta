"""Whether a .zfi describes its FASTA, read from its bytes alone.

    zfi.py INDEX FASTA

Decodes the records, names, and side tables of a version 2 .zfi and compares
them with the .fai truth beside FASTA, or with a scan of FASTA when no .fai can
describe it. Prints accept, or "wrong: " and the first difference.
"""

import struct
import sys
from itertools import zip_longest
from pathlib import Path


def records(data, count):
    """(name, length, offset, line bases, line bytes), or a record's side-table lines in place of the last two."""
    table = 4 * (count + count // 4 + 1)
    blob_size = int.from_bytes(data[-8:], "little")
    blob = len(data) - 24 - table - blob_size
    for a, b, c in struct.iter_unpack("<QQQ", data[16 : 16 + 24 * count]):
        length, at = b & (1 << 48) - 1, b >> 48 | (c & (1 << 24) - 1) << 16
        name = data[blob + at : blob + at + (a >> 48)]
        if c >> 63:
            start = c >> 24 & (1 << 39) - 1
            lines = int.from_bytes(data[start : start + 8], "little")
            yield name, length, a & (1 << 48) - 1, list(struct.iter_unpack("<QQII", data[start + 8 : start + 8 + 24 * lines]))
        else:
            bases = c >> 24 & (1 << 32) - 1
            yield name, length, a & (1 << 48) - 1, bases, bases + (c >> 56 & 127)


def described(index):
    for line in index.read_bytes().splitlines():
        name, length, offset, bases, width = line.rsplit(b"\t", 4)
        yield name, int(length), int(offset), int(bases), int(width)


def scanned(fasta):
    """The same facts from the FASTA: every line of a record that holds bases."""
    name, lines, at, total = None, [], 0, 0
    with open(fasta, "rb") as file:
        for line in file:
            if line.startswith(b">"):
                if lines:
                    yield name, total, lines[0][1], lines
                name, lines, total = (line[1:].split() or [b""])[0], [], 0
            elif bases := len(line.translate(None, b" \t\r\n")):
                lines.append((total, at, len(line), bases))
                total += bases
            at += len(line)
    if lines:
        yield name, total, lines[0][1], lines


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
    magic, count, source = struct.unpack_from("<4sIQ", data)
    if magic != b"ZFI\x02" or data[-24:-20] != b"ZFID" or data[-12:-8] != b"ZFNM":
        return "wrong: not a version 2 .zfi"
    if source != Path(fasta).stat().st_size:
        return "wrong: another file's size"
    truth = Path(f"{fasta}.fai")
    for at, (got, want) in enumerate(zip_longest(records(data, count), described(truth) if truth.exists() else scanned(fasta)), 1):
        if not same(got, want):
            return f"wrong: record {at}"
    return "accept"


if __name__ == "__main__":
    print(main(*sys.argv[1:3]))
