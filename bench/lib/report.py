"""Markdown tables and computed sentences for the benchmark READMEs, from the
tables bench.sh writes. Nothing here times or checks anything.

    report.py REPORT_DIR COMMAND [ARG...]

  times FAMILY [LANE...]    a row per real file, a column per tool: the time of
                     a run; only the named tools when some are named
  memory FAMILY      the same for peak memory
  faults FAMILY      the same for page faults
  rate FAMILY        the same for the MiB of the file read per second
  spread FAMILY      the same for the spread between runs
  ratios FAMILY time|memory     the same as multiples of z-fasta's
  starts FAMILY      for a family that varies n: per tool, the cost of a call
                     with one request, and of each request after it
  formats FAMILY     z-fasta on a .zfi and on a .fai, a row per file
  refused            per tool, how many edge cases with no right answer it was
                     given, refused or still got right, answered with exit 0, or
                     crashed on
  tsv [ALIGN]        the tab-separated lines on standard input, the first as
                     the head; ALIGN is l or r per column
  answered           the tools that answered such a case with exit 0, as a list
  behind FAMILY...   the cases where another tool is faster or smaller
  counters FAMILY    hardware counters per tool
  fields SOURCE...   the groups of fields each tool reported, and got right, on
                     any of these files
  wrong              the checked inputs a tool got wrong
  value FAMILY CASE LANE time|memory
  range FAMILY LANE time|memory [real]     smallest to largest over the cases,
                     or over the real files
  steady             how far z-fasta's runs of one case lie apart
  lead FAMILY [CASE] the fastest other tool that does the whole job, and its
                     multiple of z-fasta's time, over the real files or on CASE
"""

import csv
import math
import sys
from pathlib import Path

SUBJECT = "z-fasta"


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def gmean(values):
    return math.exp(sum(map(math.log, values)) / len(values))


def seconds(ns):
    ms = ns / 1e6
    if ms >= 3.6e6:
        return f"{ms / 3.6e6:.1f} h"
    if ms >= 1e5:
        return f"{ms / 1000:.0f} s"
    if ms >= 1000:
        return f"{ms / 1000:.2f} s" if ms < 10000 else f"{ms / 1000:.1f} s"
    return f"{ms:.1f} ms" if ms < 100 else f"{ms:.0f} ms"


def mib(kib):
    value = kib / 1024
    if value >= 1024:
        return f"{value / 1024:.2f} GiB"
    return f"{value:.1f} MiB" if value < 100 else f"{value:.0f} MiB"


def size(count):
    count = int(count)
    return f"{count / 2**30:.1f} GiB" if count >= 2**30 else f"{count / 2**20:.0f} MiB"


def times(ratio):
    return f"{ratio:,.0f}x" if ratio >= 100 else f"{ratio:.1f}x" if ratio >= 10 else f"{ratio:.2f}x" if ratio >= 0.095 else f"{ratio:.1g}x"


def table(head, align, rows):
    cells = [head, *rows]
    widths = [max(3, *(len(str(row[i])) for row in cells)) for i in range(len(head))]
    pad = lambda text, i: str(text).rjust(widths[i]) if align[i] == "r" else str(text).ljust(widths[i])
    print("| " + " | ".join(pad(c, i) for i, c in enumerate(head)) + " |")
    print("| " + " | ".join("-" * (w - 1) + ":" if a == "r" else "-" * w for w, a in zip(widths, align)) + " |")
    for row in rows:
        print("| " + " | ".join(pad(c, i) for i, c in enumerate(row)) + " |")


class Report:
    def __init__(self, path):
        self.path = Path(path)
        self.style = {r["lane"]: r for r in read(self.path / "style.tsv")}
        self.order = sorted(self.style, key=lambda n: int(self.style[n]["order"]))
        self.cases = {(r["family"], r["case"]): r for r in read(self.path / "cases.tsv")}
        self.rows = {}
        for r in read(self.path / "summary.tsv"):
            self.rows.setdefault((r["family"], r["case"]), {})[r["lane"]] = r

    def label(self, lane):
        return self.style[lane]["label"]

    def family(self, name, real=False):
        return [(k, self.rows[k]) for k, c in self.cases.items() if k[0] == name and k in self.rows and (not real or c["kind"] == "real")]

    def lanes(self, rows):
        return [n for n in self.order if any(n in row for _, row in rows)]

    def others(self, rows, whole=False):
        return [n for n in self.lanes(rows) if self.style[n]["class"] != "subject" and (not whole or self.style[n]["class"] == "complete")]

    # ---- tables ---------------------------------------------------------------

    def by_file(self, family, cell, lanes=None):
        """CELL gives the text of a tool's row, from that row, z-fasta's own, and the case."""
        rows = self.family(family, real=True) or self.family(family)
        lanes = [n for n in self.lanes(rows) if not lanes or n in lanes]
        out = []
        for key, row in rows:
            case = self.cases[key]
            vary = "".join(f", {p.replace('=', ' = ')}" for p in case["case"].split(":")[1:])
            out.append([case["label"] + vary, f"{int(case['records']):,}", size(case["bytes"]),
                        *(cell(row[n], row.get(SUBJECT), case) if n in row else "-" for n in lanes)])
        heads = (self.label(n) + (" (part)" if self.style[n]["class"] == "partial" else "") for n in lanes)
        table(["File", "Records", "Size", *heads], "lrr" + "r" * len(lanes), out)

    def times(self, family, *lanes):
        self.by_file(family, lambda r, own, case: seconds(float(r["wall_ns"])), lanes)

    def memory(self, family, *lanes):
        self.by_file(family, lambda r, own, case: mib(float(r["rss_kib"])), lanes)

    def faults(self, family):
        self.by_file(family, lambda r, own, case: f"{int(float(r['faults'])):,}")

    def rate(self, family):
        self.by_file(family, lambda r, own, case: f"{int(case['bytes']) / 2**20 / (float(r['wall_ns']) / 1e9):,.0f}")

    def spread(self, family):
        self.by_file(family, lambda r, own, case: f"{(float(r['wall_q3_ns']) - float(r['wall_q1_ns'])) / 2 / float(r['wall_ns']):.1%}")

    def ratios(self, family, metric):
        column = "wall_ns" if metric == "time" else "rss_kib"
        self.by_file(family, lambda r, own, case: times(float(r[column]) / float(own[column])) if own else "-")

    def ratio(self, rows, lane, column):
        pairs = [float(row[lane][column]) / float(row[SUBJECT][column]) for _, row in rows if lane in row and SUBJECT in row]
        return gmean(pairs) if pairs else None

    def starts(self, family):
        sources = list(dict.fromkeys(self.cases[k]["source"] for k, _ in self.family(family)))
        head, out = ["Tool"], {}
        for source in sources:
            points = {}
            for key, row in self.family(family):
                case = self.cases[key]
                if case["source"] == source:
                    points[int(dict(p.split("=", 1) for p in case["params"].split(";"))["n"])] = row
            low, high = points[min(points)], points[max(points)]
            name = next(c["label"] for c in self.cases.values() if c["source"] == source)
            head += [f"{name}: first region", "each more"]
            for lane in self.lanes(self.family(family)):
                cell = ["-", "-"]
                if lane in low and lane in high:
                    first, last = float(low[lane]["wall_ns"]), float(high[lane]["wall_ns"])
                    each = max(0.0, last - first) / (max(points) - min(points))
                    # A tool that reads the whole FASTA pays no more for ten thousand regions than for one.
                    cell = [seconds(first), f"{each / 1e3:.2f} us" if each >= 5 else "~0 us"]
                out.setdefault(lane, []).extend(cell)
        table(head, "l" + "r" * (len(head) - 1), [[self.label(n), *out[n]] for n in out])

    def formats(self, family):
        out = []
        for key, row in self.family(family):
            # Where z-fasta's own row has no index, its .zfi has a row of its own.
            zfi, fai, case = row.get("z-fasta-zfi", row.get(SUBJECT)), row.get("z-fasta-fai"), self.cases[key]
            if zfi and fai:
                out.append([case["label"], f"{int(case['records']):,}", seconds(float(zfi["wall_ns"])), seconds(float(fai["wall_ns"])),
                            mib(float(zfi["rss_kib"])), mib(float(fai["rss_kib"]))])
        table(["File", "Records", "`.zfi` time", "`.fai` time", "`.zfi` memory", "`.fai` memory"], "lrrrrr", out)

    def refused(self):
        rows = [r for r in read(self.path / "edges.tsv") if r["expected"] == "reject" and r["cell"] != "-"]
        out = []
        for lane in self.order:
            mine = [r["verdict"] for r in rows if r["tool"] == self.label(lane)]
            if mine:
                out.append([self.label(lane), len(mine), mine.count("right"), mine.count("wrong"), mine.count("crash")])
        if out:
            table(["Tool", "Inputs to refuse", "Refused, or still right", "Wrong, exit 0", "Crashed"], "lrrrr", out)

    def tsv(self, align=None):
        head, *rows = (line.rstrip("\n").split("\t") for line in sys.stdin)
        table(head, align or "l" * len(head), rows)

    def answered(self):
        wrong = {r["tool"] for r in read(self.path / "edges.tsv") if r["expected"] == "reject" and r["verdict"] == "wrong"}
        names = [self.label(n) for n in self.order if self.label(n) in wrong]
        print(" and ".join([", ".join(names[:-1]), names[-1]] if len(names) > 1 else names) or "no tool", end="")

    def counters(self, family):
        rows, out = self.family(family, real=True), []
        for lane in self.lanes(rows):
            mine = [row[lane] for _, row in rows if lane in row and float(row[lane]["instructions"] or 0) > 0]
            if not mine:
                continue
            mean = lambda f: gmean([max(1.0, f(r)) for r in mine])
            out.append([self.label(lane), f"{mean(lambda r: float(r['instructions'])) / 1e6:,.1f}",
                        f"{gmean([float(r['instructions']) / float(r['cycles']) for r in mine]):.2f}",
                        f"{mean(lambda r: float(r['cache_misses'])) / 1e3:,.1f}", f"{mean(lambda r: float(r['branch_misses'])) / 1e3:,.1f}",
                        f"{mean(lambda r: float(r['faults'])):,.0f}"])
        table(["Tool", "Instructions (M)", "Per cycle", "Cache misses (k)", "Branch misses (k)", "Page faults"], "lrrrrr", out)

    def checks(self):
        """One row per check: lane, source, status, verdict, case, family."""
        with open(self.path / "checks.tsv", newline="") as f:
            return list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))

    def fields(self, *sources):
        has = {n: {} for n in self.order}
        for lane, source, status, verdict, *_ in self.checks():
            for part in verdict.split(";") if status == "pass" and source in sources else []:
                if part.startswith("groups "):
                    has[lane].update(dict.fromkeys(part.removeprefix("groups ").split("/")))
        # z-fasta comes first and gives the order; what only others report follows.
        groups = dict.fromkeys(g for lane in has for g in has[lane])
        table(["Reports", *(self.label(n) for n in has)], "l" * (len(has) + 1), [[g, *("yes" if g in has[n] else "-" for n in has)] for g in groups])

    def wrong(self):
        rows = [r for r in self.checks() if r[2] != "pass"]
        if rows:
            table(["Tool", "Job", "File", "Verdict"], "llll", [[self.label(r[0]), r[6], r[5], r[4].split(";")[0] or "nothing"] for r in rows])

    # ---- sentences --------------------------------------------------------------

    def behind(self, *families):
        print("\n".join(self.behind_lines(families))
              or "On none of the timed cases is another tool faster by more than 3%, or smaller by more than 0.5 MiB.")

    def behind_lines(self, families, real=False):
        """Slower counts beyond 3%, larger beyond the 0.5 MiB the kernel's counter can lag."""
        lines = []
        for family in families:
            for key, row in self.family(family, real):
                if SUBJECT not in row:
                    continue
                own, case = row[SUBJECT], self.cases[key]
                where = f"{family}, {case['label']}" + "".join(f", {p}" for p in case["case"].split(":")[1:])
                for lane in self.others([(key, row)]):
                    ratio = float(row[lane]["wall_ns"]) / float(own["wall_ns"])
                    spare = (float(own["rss_kib"]) - float(row[lane]["rss_kib"])) / 1024
                    if ratio < 0.97:
                        lines.append(f"- `{where}`: *{self.label(lane)} takes {times(ratio)} z-fasta's time, {seconds(float(row[lane]['wall_ns']))} against {seconds(float(own['wall_ns']))}*")
                    if spare > 0.5:
                        lines.append(f"- `{where}`: *{self.label(lane)} peaks at {mib(float(row[lane]['rss_kib']))} against {mib(float(own['rss_kib']))}*")
        return lines

    def value(self, family, case, lane, metric):
        row = self.rows[family, case][lane]
        print(seconds(float(row["wall_ns"])) if metric == "time" else mib(float(row["rss_kib"])), end="")

    def range(self, family, lane, metric, real=None):
        column, text = ("wall_ns", seconds) if metric == "time" else ("rss_kib", mib)
        values = sorted(float(row[lane][column]) for _, row in self.family(family, real=bool(real)) if lane in row)
        low, high = text(values[0]), text(values[-1])
        print(low if low == high else f"{low} to {high}", end="")

    def steady(self):
        """Half the distance between the quartiles of the time, as a share of the median."""
        spreads = sorted(((float(row[SUBJECT]["wall_q3_ns"]) - float(row[SUBJECT]["wall_q1_ns"])) / 2 / float(row[SUBJECT]["wall_ns"]), key)
                         for key, row in self.rows.items() if SUBJECT in row and key in self.cases)
        share, key = spreads[-1]
        print(f"{spreads[len(spreads) // 2][0]:.1%} in the middle case, {share:.0%} at most ({key[0]}, {self.cases[key]['label']})", end="")

    def lead(self, family, case=None):
        rows = [(k, r) for k, r in self.family(family, real=case is None) if case in (None, k[1])]
        ratios = {n: self.ratio(rows, n, "wall_ns") for n in self.others(rows, whole=True)}
        best = min((n for n in ratios if ratios[n]), key=ratios.get)
        print(f"{self.label(best)} at {times(ratios[best])}", end="")


if __name__ == "__main__":
    getattr(Report(sys.argv[1]), sys.argv[2])(*sys.argv[3:])
