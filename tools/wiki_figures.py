"""Draw the wiki's figures, each as a light and a dark PNG.

    uv run --no-project --python 3.14 --with matplotlib==3.11.2 --with pillow \
        python tools/wiki_figures.py [PNG_DIR] [SVG_DIR]

PNG_DIR is wiki/assets by default. SVG_DIR is optional and holds the same
figures as SVG, for checking text size and contrast. Every figure draws the
example its page shows, and every offset is computed from those bytes. Titles
and legends belong to the page. Zig orange marks the one thing to look at.
"""

import io
import sys
from pathlib import Path

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from PIL import Image  # noqa: E402

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
MONO = "DejaVu Sans Mono"

THEMES = {
    "light": dict(bg="#ffffff", ink="#1f2328", ink2="#59636e", muted="#818b98", rule="#d1d9e0", cell="#e4e8ec",
                  orange="#f7a41d", orange_text="#945700", orange_soft="#fde4bb", blue="#4c8ff7",
                  violet="#8250df"),
    "dark": dict(bg="#0d1117", ink="#f0f6fc", ink2="#9198a1", muted="#656c76", rule="#3d444d", cell="#30363d",
                 orange="#f7a41d", orange_text="#f7a41d", orange_soft="#5c4216", blue="#4c8ff7",
                 violet="#a371f7"),
}
ON_ORANGE = "#1f2328"
# The ink that reads on each role's solid fill, at 4.5:1 or more in both themes.
ON = {"light": dict(orange="#1f2328", blue="#1f2328", violet="#ffffff"), "dark": dict(orange="#1f2328", blue="#1f2328", violet="#0d1117")}

EXAMPLE = b">chr1 chromosome one\nACGTACGTAC\nGGCCTTAAGG\nTTGCA\n>chr2\nGATTACAGAT\nTACA\n"
UNEVEN = b">chr1 uneven lines\nACGTAC\nGTACGTACGT\nACG\n"
MESSY = b">chr1 first copy\nACGTAC  \nGTACGTACGT\n\nACG?\n>chr1 second copy\nGGTTAA\n>empty"
REPAIRED = b">chr1 first copy\nACGTACGTACGTACGTACG?\n>chr1 second copy\nGGTTAA\n>empty\n"
CONTIGS = (40, 25, 15, 12, 5, 3)
NUCLEOTIDE_CODES = "ACGTURYSWKMBDHVN"
PEPTIDES = (("MSGKRTDACW", "nucleotide"), ("MALWMRLLPL", "protein"))
ENSEMBL = "chromosome:GRCh38:1:1:12:1"
ERROR = (("error", "[request.bed.invalid_interval]", "get:"), ('"rows.bed":2 column=6', "offset=14", "request=2:"),
         ("BED end must be greater than start.",), ("start=9 end=5 coordinate_system=zero_based_half_open",))
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def lines_of(data):
    """Each line with the byte offset it starts at."""
    out, at = [], 0
    for line in data.decode().splitlines(keepends=True):
        out.append((at, line.rstrip("\n")))
        at += len(line)
    return out


def canvas(theme, width, height, xlim, ylim):
    t = THEMES[theme]
    fig, ax = plt.subplots(figsize=(width, height))
    fig.patch.set_facecolor(t["bg"])
    ax.set_facecolor(t["bg"])
    ax.axis("off")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    return t, fig, ax


def label(ax, x, y, text, color, **kw):
    kw.setdefault("fontsize", 9.5)
    kw.setdefault("va", "center")
    ax.text(x, y, text, color=color, **kw)


def cell(ax, x, y, letter, t, fill=None, ink=None, height=0.8, edge="none"):
    """One byte, one column wide, starting at x."""
    ax.add_patch(Rectangle((x + 0.05, y - height / 2), 0.9, height, facecolor=fill or t["cell"], edgecolor=edge, linewidth=1))
    label(ax, x + 0.5, y - 0.02, letter, ink or t["ink"], ha="center", fontfamily=MONO, fontweight="bold", fontsize=10)


def newline(ax, x, y, t, height=0.8, fill=None, ink=None):
    """A line break: one byte that is not a base."""
    ax.add_patch(Rectangle((x + 0.1, y - height / 2 + 0.05), 0.8, height - 0.1, facecolor=fill or "none", edgecolor="none" if fill else t["muted"], linewidth=0.9, linestyle=(0, (2, 2))))
    label(ax, x + 0.5, y - 0.02, r"\n", ink or t["ink2"], ha="center", fontfamily=MONO, fontsize=6.8)


def bracket(ax, x0, x1, y, color, drop=0.16, width=1.6):
    """A line over [x0, x1] whose ends point down (drop > 0 points up)."""
    ax.plot([x0, x0, x1, x1], [y - drop, y, y, y - drop], color=color, linewidth=width, solid_joinstyle="miter")


def fasta_record(theme):
    """One record: the identifier, the description, the symbols, and the line breaks."""
    t, fig, ax = canvas(theme, 7.6, 2.75, (-0.3, 38.5), (-0.75, 5.9))
    header, *body = [text for _, text in lines_of(EXAMPLE)[:4]]
    name = header[1:].split(" ")[0]
    y = 4.0
    for i, letter in enumerate(header):
        hot = 1 <= i <= len(name)
        cell(ax, i, y, letter, t, fill=t["orange"] if hot else t["cell"] if i == 0 else t["bg"], ink=ON_ORANGE if hot else t["ink"] if i == 0 else t["ink2"])
    bracket(ax, 1.05, 1 + len(name) - 0.05, 4.9, t["orange"])
    label(ax, 1, 5.5, "identifier", t["orange_text"], fontweight="bold")
    bracket(ax, 2 + len(name), len(header) - 0.05, 4.9, t["muted"])
    label(ax, 2 + len(name), 5.5, "description", t["ink2"])
    label(ax, 23, y, "header line", t["ink2"])
    for row, text in enumerate(body):
        for i, letter in enumerate(text):
            cell(ax, i, 2.6 - row, letter, t)
        newline(ax, len(text), 2.6 - row, t)
    for row, note in enumerate(("10 symbols, then a line break", "10 symbols: the same width", "5 symbols: the last line may be shorter")):
        label(ax, 13, 2.6 - row, note, t["ink2"])
    label(ax, 0.05, -0.45, "25 symbols in 3 lines, with only the last one shorter: a uniform record", t["ink"])
    return fig


def byte_offset(theme):
    """How a uniform record turns a base number into a byte offset."""
    t, fig, ax = canvas(theme, 7.6, 3.3, (-5.2, 32), (-2.05, 5.1))
    rows = lines_of(EXAMPLE)[1:4]
    start, width = rows[0][0], len(rows[0][1])
    base = 14
    line, column = divmod(base - 1, width)
    label(ax, -0.4, 4.75, "byte", t["ink2"], ha="right")
    for r, (at, text) in enumerate(rows):
        y = 3.8 - r * 1.15
        label(ax, -0.4, y, str(at), t["ink2"], ha="right", fontfamily=MONO)
        for i, letter in enumerate(text):
            hot = r == line and i == column
            cell(ax, i, y, letter, t, fill=t["orange"] if hot else None, ink=ON_ORANGE if hot else None, height=0.95)
        newline(ax, len(text), y, t, height=0.95)
    y = 3.8 - line * 1.15
    label(ax, 12.6, y, f"base {base} of chr1", t["orange_text"], fontweight="bold")
    label(ax, 12.6, 3.8, f"bases start at byte {start}", t["ink2"])
    label(ax, 12.6, 3.8 - 2.3, f"a full line: {width} bases, {width + 1} bytes", t["ink2"])
    offset = start + line * (width + 1) + column
    assert EXAMPLE.decode()[offset] == rows[line][1][column]
    y = -0.65
    terms = ((-5.1, "byte", "", t["ink"]), (-1.5, "=", "", t["ink2"]), (0.1, str(start), "first base", t["ink"]), (4.4, "+", "", t["ink2"]),
             (5.9, f"{line} x {width + 1}", "full lines before it", t["ink"]), (13.4, "+", "", t["ink2"]),
             (15.0, str(column), "bases into its line", t["ink"]), (21.9, "=", "", t["ink2"]), (23.5, str(offset), "read here", t["orange_text"]))
    for x, big, small, color in terms:
        label(ax, x, y, big, color, fontfamily=MONO, fontweight="bold", fontsize=13)
        label(ax, x, y - 1.05, small, t["ink2"], fontsize=9)
    return fig


def side_table(theme):
    """Uneven lines, and the table a .zfi keeps so it can still jump to a base."""
    t, fig, ax = canvas(theme, 7.6, 2.8, (-5.2, 32), (-0.85, 5.1))
    rows = lines_of(UNEVEN)[1:]
    base, hot_row, seen = 9, 0, 0
    label(ax, -0.4, 4.75, "byte", t["ink2"], ha="right")
    label(ax, 14.2, 4.75, "first base", t["ink2"])
    label(ax, 20.2, 4.75, "at byte", t["ink2"])
    label(ax, 25.0, 4.75, "bases", t["ink2"])
    for r, (at, text) in enumerate(rows):
        y = 3.8 - r * 1.15
        hot = seen < base <= seen + len(text)
        label(ax, -0.4, y, str(at), t["ink2"], ha="right", fontfamily=MONO)
        for i, letter in enumerate(text):
            on = hot and seen + i + 1 == base
            cell(ax, i, y, letter, t, fill=t["orange"] if on else None, ink=ON_ORANGE if on else None, height=0.95)
        newline(ax, len(text), y, t, height=0.95)
        if hot:
            ax.add_patch(Rectangle((13.6, y - 0.5), 14.6, 1.0, facecolor=t["orange_soft"], edgecolor="none"))
            hot_row, offset = r, at + base - 1 - seen
        for x, value in ((14.2, seen + 1), (20.2, at), (25.0, len(text))):
            label(ax, x, y, str(value), t["ink"], fontfamily=MONO, fontweight="bold" if hot else "normal", fontsize=10.5)
        seen += len(text)
    assert UNEVEN.decode()[offset] == rows[hot_row][1][base - 7]
    label(ax, -4.6, -0.35, f"base {base}: the second row covers bases 7 to 16, so read byte 26 + {base - 7} = {offset}", t["ink"])
    return fig


def coordinates(theme):
    """One interval in both notations: numbered bases above, numbered gaps below."""
    t, fig, ax = canvas(theme, 7.6, 2.9, (-5.6, 26), (-3.2, 3.0))
    sequence, first, last = "ACGTACGTAC", 3, 6
    for i, letter in enumerate(sequence):
        hot = first <= i + 1 <= last
        cell(ax, i, 0, letter, t, fill=t["orange"] if hot else None, ink=ON_ORANGE if hot else None, height=1.15)
        label(ax, i + 0.5, 1.0, str(i + 1), t["orange_text"] if hot else t["ink2"], ha="center", fontfamily=MONO, fontweight="bold" if hot else "normal", fontsize=9)
    for i in range(len(sequence) + 1):
        hot = i in (first - 1, last)
        ax.plot([i, i], [-0.72, -0.95], color=t["orange"] if hot else t["muted"], linewidth=1.8 if hot else 0.9)
        label(ax, i, -1.35, str(i), t["orange_text"] if hot else t["ink2"], ha="center", fontfamily=MONO, fontweight="bold" if hot else "normal", fontsize=9)
    bracket(ax, first - 0.95, last - 0.05, 1.75, t["orange"])
    label(ax, (first - 1 + last) / 2, 2.45, f"chr1:{first}-{last}", t["ink"], ha="center", fontfamily=MONO, fontweight="bold", fontsize=11)
    bracket(ax, first - 1, last, -2.1, t["orange"], drop=-0.16)
    label(ax, (first - 1 + last) / 2, -2.8, f"chr1  {first - 1}  {last}", t["ink"], ha="center", fontfamily=MONO, fontweight="bold", fontsize=11)
    label(ax, -5.4, 1.0, "get numbers\nthe bases", t["ink2"], linespacing=1.2)
    label(ax, -5.4, -1.3, "BED numbers\nthe gaps", t["ink2"], linespacing=1.2)
    label(ax, 12.0, 2.45, "from 1, both ends included", t["ink2"])
    label(ax, 12.0, -2.8, "from 0, the end left out", t["ink2"])
    label(ax, 12.0, 0, f"{last - first + 1} bases: {last} - {first} + 1, or {last} - {first - 1}", t["ink2"])
    return fig


def orientations(theme):
    """One region under each transform, with its first base marked so the eye can follow it."""
    t, fig, ax = canvas(theme, 7.6, 2.7, (-10.6, 21.5), (-3.75, 1.15))
    region = "".join(text for _, text in lines_of(EXAMPLE)[1:4])[13:20]
    rows = (
        ("as stored", region, 0, "", False),
        ("--reverse-only", region[::-1], len(region) - 1, "the order turns round", True),
        ("--complement-only", region.translate(COMPLEMENT), 0, "each base becomes its partner", True),
        ("--rc", region.translate(COMPLEMENT)[::-1], len(region) - 1, "both: the other strand, read 5' to 3'", True),
    )
    for r, (name, sequence, hot, note, option) in enumerate(rows):
        y = 0.55 - r * 1.25
        label(ax, -10.5, y, name, t["ink"] if option else t["ink2"], **(dict(fontfamily=MONO, fontweight="bold") if option else {}))
        for i, letter in enumerate(sequence):
            cell(ax, i, y, letter, t, fill=t["orange"] if i == hot else None, ink=ON_ORANGE if i == hot else None, height=0.95)
        label(ax, len(region) + 0.7, y, note, t["ink2"])
    ax.plot([-10.5, 7], [-0.07, -0.07], color=t["rule"], linewidth=1)
    return fig


def messy_lines(ax, x0, data, theme, marks, step=1.0):
    """The lines of a file, one cell per byte. `marks` gives a role to (line, column) or to a whole line."""
    t, on, text = THEMES[theme], ON[theme], data.decode()
    rows = text.split("\n")
    if text.endswith("\n"):
        rows.pop()
    for r, line in enumerate(rows):
        y = -r * step
        for i, letter in enumerate(line):
            role = marks.get((r + 1, i)) or marks.get((r + 1, None))
            plain = t["bg"] if line.startswith(">") else t["cell"]
            cell(ax, x0 + i, y, letter, t, fill=t[role] if role else plain, ink=on[role] if role else t["ink"], height=0.8 * step)
        if r + 1 < len(rows) or text.endswith("\n"):
            role = marks.get((r + 1, len(line)))
            newline(ax, x0 + len(line), y, t, height=0.8 * step, fill=t[role] if role else None, ink=on[role] if role else None)
        elif (r + 1, len(line)) in marks:
            ax.add_patch(Rectangle((x0 + len(line) + 0.1, y - 0.35 * step), 0.8, 0.7 * step, facecolor="none", edgecolor=t["blue"], linewidth=1.4))


ERRORS = {(5, 3): "orange", (6, 1): "orange", (6, 2): "orange", (6, 3): "orange", (6, 4): "orange"}
LAYOUT = {(2, 6): "blue", (2, 7): "blue", (3, None): "blue", (4, 0): "blue", (8, 6): "blue"}
EMPTY = {(8, i): "violet" for i in range(1, 6)}


MARKS = {**ERRORS, **LAYOUT, **EMPTY}


def messy_file(theme):
    """What validate finds in messy.fa, line by line."""
    t, fig, ax = canvas(theme, 7.6, 3.35, (-1.9, 44.5), (-7.75, 0.75))
    messy_lines(ax, 0, MESSY, theme, MARKS)
    for r in range(8):
        label(ax, -0.7, -r, str(r + 1), t["ink2"], ha="right", fontfamily=MONO, fontsize=8.5)
    notes = {2: ("blue", "two spaces after the symbols"), 3: ("blue", "10 symbols, where the first line has 6"), 4: ("blue", "a blank line inside the record"),
             5: ("orange", "? is not a nucleotide code"), 6: ("orange", "chr1 again"), 8: ("violet", "a record with no symbols")}
    for line, (role, note) in notes.items():
        ax.add_patch(Rectangle((19.8, -line + 1 - 0.24), 0.8, 0.48, facecolor=t[role], edgecolor="none"))
        label(ax, 21.3, -line + 1, note, t["ink2"])
    ax.add_patch(Rectangle((8.4, -7 - 0.24), 0.8, 0.48, facecolor=t["blue"], edgecolor="none"))
    label(ax, 9.9, -7, "no final newline", t["ink2"])
    return fig


def repair(theme):
    """messy.fa and the copy --fix writes: layout changes, content stays."""
    t, fig, ax = canvas(theme, 7.6, 3.4, (-0.3, 44.5), (-8.0, 1.6))
    label(ax, 0.05, 1.15, "messy.fa", t["ink"], fontfamily=MONO, fontweight="bold")
    label(ax, 23.05, 1.15, "the copy", t["ink"], fontweight="bold")
    messy_lines(ax, 0, MESSY, theme, MARKS)
    kept = {(2, 19): "orange", **{(3, i): "orange" for i in range(1, 5)}, **{(5, i): "violet" for i in range(1, 6)}}
    messy_lines(ax, 23, REPAIRED, theme, kept)
    ax.annotate("", xy=(22.1, -2), xytext=(19.3, -2), arrowprops=dict(arrowstyle="-|>", color=t["ink2"], linewidth=1.6, mutation_scale=14))
    label(ax, 20.7, -1.1, "--fix", t["ink"], ha="center", fontfamily=MONO, fontweight="bold")
    for y, role, note in ((-5.6, "blue", "layout: gone from the copy"), (-6.4, "orange", "errors: copied, still reported"), (-7.2, "violet", "empty record: copied")):
        ax.add_patch(Rectangle((23.05, y - 0.22), 0.8, 0.44, facecolor=t[role], edgecolor="none"))
        label(ax, 24.5, y, note, t["ink2"])
    return fig


def nx(theme):
    """N50 and N90: contigs end to end, longest first, and the one each mark falls in."""
    t, fig, ax = canvas(theme, 7.6, 2.0, (-1, 101), (-1.75, 2.6))
    total, at = sum(CONTIGS), 0
    for length in CONTIGS:
        half, most = at < total * 0.5 <= at + length, at < total * 0.9 <= at + length
        ax.add_patch(Rectangle((at + 0.15, -0.5), length - 0.3, 1.0, facecolor=t["orange"] if half else t["blue"] if most else t["cell"], edgecolor="none"))
        label(ax, at + length / 2, -0.02, str(length), ON_ORANGE if half or most else t["ink"], ha="center", fontfamily=MONO, fontweight="bold", fontsize=11)
        at += length
    for share, name, value, rank in ((50, "N50", 25, 2), (90, "N90", 12, 4)):
        ax.plot([share, share], [-0.85, 0.95], color=t["ink"], linewidth=1.3, linestyle=(0, (3, 2)))
        label(ax, share, 1.95, f"{name} = {value}", t["ink"], ha="center", fontweight="bold", fontsize=10.5)
        label(ax, share, 1.35, f"L{share} = {rank}", t["ink2"], ha="center", fontsize=9)
        label(ax, share, -1.3, f"{share}%", t["ink2"], ha="center")
    label(ax, 0, -1.3, "0", t["ink2"])
    return fig


def letters(theme):
    """Which letters are nucleotide codes, and why a short peptide can pass for DNA."""
    t, fig, ax = canvas(theme, 7.6, 2.75, (-5.6, 32), (-4.9, 1.75))
    label(ax, -5.5, 0.6, "A to Z", t["ink2"])
    for i in range(26):
        letter = chr(ord("A") + i)
        hot = letter in NUCLEOTIDE_CODES
        cell(ax, i, 0.6, letter, t, fill=t["orange"] if hot else None, ink=ON_ORANGE if hot else t["ink2"], height=1.0)
    label(ax, 0.05, -0.55, "16 letters are nucleotide codes, and 14 of them are amino acids too", t["ink2"])
    for row, (peptide, verdict) in enumerate(PEPTIDES):
        y = -2.1 - row * 1.5
        share = sum(letter in NUCLEOTIDE_CODES for letter in peptide)
        assert (share * 10 > len(peptide) * 9) == (verdict == "nucleotide")
        label(ax, -5.5, y, "peptide", t["ink2"])
        for i, letter in enumerate(peptide):
            hot = letter in NUCLEOTIDE_CODES
            cell(ax, i, y, letter, t, fill=t["orange"] if hot else None, ink=ON_ORANGE if hot else t["ink"], height=1.0)
        label(ax, 11.0, y, f"{share} of {len(peptide)}", t["ink"], fontweight="bold")
        label(ax, 15.4, y, f"read as {verdict}", t["ink2"])
    return fig


def strand(theme):
    """The same interval on both strands: a plus row reads the top, a minus row the bottom, from the right."""
    t, fig, ax = canvas(theme, 7.6, 3.0, (-5.4, 26.5), (-3.5, 3.3))
    whole = "".join(text for _, text in lines_of(EXAMPLE)[1:4])
    first, start, end = 10, 13, 20
    shown = whole[first:]
    x0, x1 = start - first, end - first
    for i, letter in enumerate(shown):
        inside = x0 <= i < x1
        cell(ax, i, 0.55, letter, t, fill=t["blue"] if inside else None, ink=ON["light"]["blue"] if inside else t["ink2"], height=0.95)
        cell(ax, i, -0.55, letter.translate(COMPLEMENT), t, fill=t["orange"] if inside else None, ink=ON_ORANGE if inside else t["ink2"], height=0.95)
    for y, text in ((0.55, "as stored"), (-0.55, "its partner")):
        label(ax, -5.3, y, text, t["ink2"])
    arrow = dict(arrowstyle="-|>", linewidth=2.2, mutation_scale=16, shrinkA=0, shrinkB=0)
    ax.annotate("", xy=(x1, 1.6), xytext=(x0, 1.6), arrowprops=dict(color=t["blue"], **arrow))
    ax.annotate("", xy=(x0, -1.6), xytext=(x1, -1.6), arrowprops=dict(color=t["orange"], **arrow))
    region = whole[start:end]
    label(ax, x0, 2.45, "geneA  +", t["ink"], fontfamily=MONO, fontweight="bold")
    label(ax, x0, -2.45, "geneB  -", t["ink"], fontfamily=MONO, fontweight="bold")
    label(ax, 16.0, 0.55, region, t["ink"], fontfamily=MONO, fontweight="bold", fontsize=11)
    label(ax, 16.0, 1.6, "read left to right", t["ink2"])
    label(ax, 16.0, -0.55, region.translate(COMPLEMENT)[::-1], t["orange_text"], fontfamily=MONO, fontweight="bold", fontsize=11)
    label(ax, 16.0, -1.6, "read right to left", t["ink2"])
    label(ax, -5.3, -3.2, f"both rows: chr1  {start}  {end}", t["ink2"])
    return fig


def region_parse(theme):
    """How a name full of colons is split: only the part after the last colon can be a region."""
    t, fig, ax = canvas(theme, 7.6, 3.1, (-0.2, 42.2), (-6.15, 1.65))
    rows = ((":3-6", "a number and a dash:\na region"), (":6", "no record has this name:\na region"), ("", "a record has this name:\nall of it is the name"))
    for row, (suffix, note) in enumerate(rows):
        y = 0.4 - row * 2.6
        word = ENSEMBL + suffix
        last = word.rindex(":")
        for i, letter in enumerate(word):
            region = bool(suffix) and i > last
            cell(ax, i, y, letter, t, fill=t["orange"] if region else t["cell"] if i != last or not suffix else t["bg"], ink=ON_ORANGE if region else t["ink"], height=1.05)
        bracket(ax, last + 0.05, last + 0.95, y - 0.95, t["muted"], drop=-0.16)
        label(ax, last + 0.5, y - 1.4, "the last colon", t["ink2"], ha="center", fontsize=9)
        label(ax, 31.2, y, note, t["ink2"], linespacing=1.2)
    return fig


def error_line(theme):
    """The parts of one error line, broken into rows to fit."""
    t, fig, ax = canvas(theme, 7.6, 3.75, (-0.5, 66.5), (-10.9, 1.1))
    notes = {"[request.bed.invalid_interval]": "the code: what a script should test", "get:": "the command", '"rows.bed":2 column=6': "file, line, and column",
             "offset=14": "byte, from 0", "request=2:": "which request", "BED end must be greater than start.": "the message, for people",
             "start=9 end=5 coordinate_system=zero_based_half_open": "the facts behind it"}
    for r, row in enumerate(ERROR):
        y = -r * 3.1
        for piece in row:
            x = " ".join(row).index(piece)
            hot = piece.startswith("[")
            # 10.4 points makes one monospaced character one unit wide on this canvas.
            ax.text(x, y, piece, color=t["orange_text"] if hot else t["ink"], fontfamily=MONO, fontsize=10.4, fontweight="bold" if hot else "normal", va="center")
            if piece in notes:
                bracket(ax, x + 0.1, x + len(piece) - 0.1, y - 0.95, t["orange"] if hot else t["muted"], drop=-0.22, width=1.9 if hot else 1.1)
                label(ax, x, y - 1.65, notes[piece], t["orange_text"] if hot else t["ink2"], fontsize=9)
    return fig


FIGURES = (("fasta-record", fasta_record), ("byte-offset", byte_offset), ("side-table", side_table), ("coordinates", coordinates), ("orientations", orientations),
           ("messy-file", messy_file), ("repair", repair), ("nx", nx), ("letters", letters),
           ("strand", strand), ("region-parse", region_parse), ("error-line", error_line))


def main():
    png_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "wiki" / "assets"
    svg_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    for name, draw in FIGURES:
        for theme in THEMES:
            fig = draw(theme)
            options = dict(facecolor=THEMES[theme]["bg"], bbox_inches="tight", pad_inches=0.15)
            if svg_dir:
                fig.savefig(svg_dir / f"{name}-{theme}.svg", format="svg", **options)
            buffer = io.BytesIO()
            fig.savefig(buffer, format="png", dpi=200, **options)
            plt.close(fig)
            image = Image.open(buffer).convert("RGB").quantize(256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
            image.save(png_dir / f"{name}-{theme}.png", format="png", optimize=True)


if __name__ == "__main__":
    main()
