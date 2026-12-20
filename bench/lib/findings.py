"""Every option of `z-fasta validate` on a real file, against answers worked out here.

    findings.py Z_FASTA FASTA dna|protein WORK_DIR

First copies of the file's opening records, each with one defect or one messy
layout: the report must hold exactly the codes and the exit status that defect
has. A file above 1 GiB, of a few long records, has no such copies and only the
options that need no second pass. Then the whole file through each option, where the expected count comes
from grep, tr, and a regular expression. Prints "NAME accept" or "NAME wrong:
..." per check, and exits 1 when any is wrong. Copies are removed afterwards.
"""

import json
import re
import subprocess
import sys
from pathlib import Path

DNA = b"ACGTNRYWSMKHBVDacgtnrywsmkhbvd"
RNA = b"ACGUNRYWSMKHBVDacgunrywsmkhbvd"
PROTEIN = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz*-"
REFSEQ = rb">(AC|AP|NC|NG|NM|NP|NR|NT|NW|NZ|WP|XM|XP|XR|YP)_"
UNIPROT = rb">(sp|tr)\|[^|\s]+\|[^|\s]"


def report(tool, path, *options, stdin=None):
    """Exit status and the validation part of the JSON report."""
    run = subprocess.run([tool, "validate", "--json", *options, str(path)], stdin=stdin, capture_output=True)
    return run.returncode, json.loads(run.stdout)["validation"] if run.stdout.strip() else None


def codes(found):
    return sorted(code["code"] for code in found["codes"]) if found else ["no report"]


def count(found, code):
    return sum(int(entry["occurrences"]) for entry in found["codes"] if entry["code"] == code)


def opening(path, records=600):
    """The first records of the file as (header, sequence lines)."""
    out = []
    with open(path, "rb") as file:
        for line in file:
            if line.startswith(b">"):
                if len(out) == records:
                    break
                out.append((line, []))
            else:
                out[-1][1].append(line)
    return out


def join(records):
    return b"".join(header + b"".join(lines) for header, lines in records)


def edited(records, at, header=None, line=None):
    """The records with one header, or the first sequence line of one record, changed."""
    out = list(records)
    head, lines = out[at]
    out[at] = (header(head) if header else head, [line(lines[0]), *lines[1:]] if line else lines)
    return join(out)


def every(records, change):
    """The records with each line of a record of three or more passed through CHANGE with its place."""
    return join((head, [change(i, len(lines), line) for i, line in enumerate(lines)] if len(lines) > 2 else lines) for head, lines in records)


def widths(records):
    out = []
    for head, lines in records:
        bases, at, i, cut = b"".join(line.rstrip() for line in lines), 0, 0, []
        while at < len(bases):
            cut.append(bases[at : at + (60, 41, 73)[i % 3]] + b"\n")
            at, i = at + (60, 41, 73)[i % 3], i + 1
        out.append((head, cut))
    return join(out)


def crafted(records):
    """Name, bytes, options, exit status, and the codes the report must hold."""
    whole, space = join(records), "format.sequence_whitespace"
    yield "as it is", whole, (), 0, []
    yield "a name used twice", whole + join(records[:1]), (), 1, ["fasta.duplicate_identifier"]
    yield "a digit", edited(records, 10, line=lambda s: s[:5] + b"1" + s[6:]), (), 1, ["sequence.invalid_symbol"]
    yield "a NUL in a header", edited(records, 20, header=lambda s: s[:4] + b"\0" + s[4:]), (), 1, ["fasta.header_control_byte"]
    yield "a byte order mark", b"\xef\xbb\xbf" + whole, (), 2, ["format.leading_bom"]
    yield "a comment above the first header", b";~ made by hand\n" + whole, (), 2, ["fasta.leading_comment"]
    empty = join([*records[:30], (b">an_empty_record\n", []), *records[30:]])
    yield "an empty record", empty, (), 2, ["fasta.empty_record"]
    yield "an empty record, --strict", empty, ("--strict",), 1, ["fasta.empty_record"]
    yield "no final newline", whole[:-1], (), 2, ["format.missing_terminal_newline"]
    yield "a space inside a line", edited(records, 40, line=lambda s: s[:10] + b" " + s[10:]), (), 2, [space]
    yield "a header of 2,000 bytes", edited(records, 50, header=lambda s: s[:-1] + b" " + b"x" * (2000 - len(s)) + b"\n"), (), 2, ["fasta.long_header"]
    yield "uneven lines", widths(records), (), 2, ["format.inconsistent_wrapping"]
    yield "spaces at line ends", every(records, lambda i, n, s: s[:-1] + b"  \n" if i % 2 else s), (), 2, [space]
    yield "CRLF on every other line", every(records, lambda i, n, s: s[:-1] + b"\r\n" if i % 2 and i < n - 1 else s), (), 2, ["format.mixed_line_endings"]
    yield "blank lines inside records", every(records, lambda i, n, s: s + b"\n" if i == 0 else s), (), 2, ["format.blank_sequence_line"]


def outside(path, letters):
    """Sequence bytes that are neither one of LETTERS nor white space."""
    text = f"LC_ALL=C grep -v '^>' \"$0\" | LC_ALL=C tr -d \"$1\"'\\n\\r \\t' | wc -c"
    return int(subprocess.run(["bash", "-c", text, str(path), letters.decode()], check=True, capture_output=True).stdout)


def headers(path):
    return subprocess.run(["grep", "^>", str(path)], check=True, capture_output=True, env={"LC_ALL": "C"}).stdout.splitlines()


def sequences(path):
    out = []
    for block in Path(path).read_bytes()[1:].split(b"\n>"):
        head, _, body = block.partition(b"\n")
        out.append((head, body.translate(None, b"\r\n \t")))
    return out


def options(tool, path, kind, work):
    """Name, what was found, and what it must be, for each option on the whole file."""
    path, size = Path(path), Path(path).stat().st_size
    status, plain = report(tool, path)
    invalid = lambda *extra: count(report(tool, path, *extra)[1], "sequence.invalid_symbol")
    with open(path, "rb") as file:
        yield "standard input", (lambda r: (r[0], codes(r[1])))(report(tool, "-", stdin=file)), (status, codes(plain))
    yield "--type any", invalid("--type", "any"), 0
    own = (DNA, "dna") if kind == "dna" else (PROTEIN, "protein")
    yield f"--type {own[1]}", invalid("--type", own[1]), outside(path, own[0])
    view = work / "view.fa"
    view.symlink_to(path.resolve())
    subprocess.run([tool, "index", view], check=True, capture_output=True)
    found = report(tool, view, "--index")[1]
    yield "--index", (found["index"]["format"], found["checks"]["index_match"]), ("zfi", "passed")
    fai = Path(f"{path}.fai")
    found = report(tool, view, f"--index={fai}")[1]
    yield "--index=PATH", (found["index"]["format"], found["checks"]["index_match"]), ("fai", "passed")
    # An index that no longer says what the file holds.
    rows = fai.read_text().splitlines(keepends=True)
    name, length, rest = rows[0].split("\t", 2)
    (work / "wrong.fai").write_text("".join([f"{name}\t{int(length) - 1}\t{rest}", *rows[1:]]))
    status, found = report(tool, view, f"--index={work / 'wrong.fai'}")
    yield "--index=PATH, one length wrong", (status, found["checks"]["index_match"] if found else "refused"), (1, "failed")
    if size > 2**30:
        return
    # What a second alphabet, a schema, and a limit make of the same file.
    other = (RNA, "rna") if kind == "dna" else (DNA, "dna")
    yield f"--type {other[1]}", invalid("--type", other[1]), outside(path, other[0])
    letters = b"ACGT" if kind == "dna" else b"ACDEFGHIKLMNPQRSTVWY"
    yield "--custom-alphabet", invalid("--custom-alphabet", letters.decode()), outside(path, letters)
    heads = headers(path)
    for schema, pattern in (("refseq", REFSEQ), ("uniprot", UNIPROT)):
        yield f"--schema {schema}", count(report(tool, path, "--schema", schema)[1], "header.convention_mismatch"), sum(not re.match(pattern, h) for h in heads)
    yield "--max-header-len", count(report(tool, path, "--max-header-len", "100")[1], "fasta.long_header"), sum(len(h) - 1 > 100 for h in heads)
    found = report(tool, path, "--max-name-memory", "2000")[1]
    yield "--max-name-memory", (found["completion"], found["checks"]["identifiers"]), ("incomplete", "incomplete")
    fixed = work / "fixed.fa"
    subprocess.run([tool, "validate", "--fix", "--width", "80", "-o", fixed, path], capture_output=True)
    lines = (len(line) for line in fixed.read_bytes().split(b"\n") if not line.startswith(b">"))
    yield "--fix --width 80", (sequences(fixed) == sequences(path), max(lines), report(tool, fixed, "--strict")[0]), (True, 80, 0)
    # --fix never writes over its input. A small copy, so that a mistake cannot reach the real file.
    small = work / "small.fa"
    small.write_bytes(join(opening(path, 20)))
    before = small.read_bytes()
    run = subprocess.run([tool, "validate", "--error-format=json", "--fix", "-o", small, small], capture_output=True)
    code = json.loads(run.stderr)["failure"]["primary"]["code"]
    yield "--fix onto the input", (code, small.read_bytes() == before), ("repair.output_is_input", True)


def main(tool, path, kind, work):
    work, bad = Path(work), 0
    copy, checks = work / "copy.fa", []
    if Path(path).stat().st_size <= 2**30:
        for name, text, extra, status, want in crafted(opening(path)):
            copy.write_bytes(text)
            got = report(tool, copy, *extra)
            checks.append((name, (got[0], codes(got[1])), (status, sorted(want))))
    for name, got, want in [*checks, *options(tool, path, kind, work)]:
        print(f"{name}\taccept" if got == want else f"{name}\twrong: {got}, not {want}")
        bad += got != want
    for name in ("copy.fa", "view.fa", "view.fa.zfi", "wrong.fai", "fixed.fa", "small.fa"):
        (work / name).unlink(missing_ok=True)
    return bad > 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:5]))
