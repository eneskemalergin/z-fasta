"""The summary across the features, from their report tables; it times nothing.

    summary.py BENCH_DIR figures FIGURE_DIR
    summary.py BENCH_DIR TABLE

Figures, light and dark: headline (three jobs in absolute numbers, on linear
scales), jobs (every job, the closest other tool, and the costliest), isocost
(time against memory for all of them), payback (from a bare FASTA to N
lookups), and refused (what each tool does with input it must refuse).
Tables: jobs, multiples time, multiples memory, payback, refused, behind.
"""

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from report import Report, mib, read, seconds, size, table, times  # noqa: E402

SUBJECT = "z-fasta"
# Feature, family, case, and the job in a reader's words, in page order.
JOBS = (
    ("index", "fai", "human-genome", "Index a genome (.fai)"),
    ("index", "fai", "human-transcripts", "Index transcripts (.fai)"),
    ("get", "lookup", "human-genome", "One region of a genome"),
    ("get", "lookup", "human-transcripts", "One region of transcripts"),
    ("get", "requests", "human-transcripts:n=10000", "10,000 regions of transcripts"),
    ("get", "names", "swissprot", "1,000 proteins by name"),
    ("get", "record", "human-genome", "A whole chromosome"),
    ("stats", "full", "human-genome", "Statistics of a genome"),
    ("stats", "full", "swissprot", "Statistics of proteins"),
    ("validate", "valid", "human-genome", "Validate a genome"),
)
FEATURES = ("index", "get", "stats", "validate")
# The three jobs of the headline, as in JOBS, with the title of each panel.
HEADLINE = (
    ("index", "fai", "human-genome", "Index a human genome"),
    ("get", "lookup", "human-transcripts", "Get one region from the human transcripts"),
    ("stats", "full", "human-genome", "Full statistics of a human genome"),
)
# A tool that scans the FASTA for every lookup, and those that index it once.
PAYBACK = ("human-genome", (SUBJECT, "noodles", "samtools", "seqtk"))


class Summary:
    def __init__(self, bench):
        self.bench = Path(bench)
        self.reports = {f: Report(self.bench / f / "results/report") for f in FEATURES if (self.bench / f / "results/report/summary.tsv").exists()}
        self.style = {}
        for report in self.reports.values():
            for lane, row in report.style.items():
                known = self.style.setdefault(lane, dict(row))
                # A tool that does all of one job counts as whole; each job marks the tools that do part of it.
                if row["class"] == "complete":
                    known["class"] = "complete"
        # On the pages the subject is named by its index format; across them it is one tool.
        self.style[SUBJECT]["label"] = SUBJECT

    def jobs_rows(self):
        """Per job: z-fasta's own row, and each other tool as (lane, whole job, time ratio, memory ratio)."""
        for feature, family, case, name in JOBS:
            report = self.reports.get(feature)
            row = report and report.rows.get((family, case))
            if not row or SUBJECT not in row:
                continue
            own, others = row[SUBJECT], []
            for lane in report.others([(None, row)]):
                others.append((lane, report.style[lane]["class"] == "complete", float(row[lane]["wall_ns"]) / float(own["wall_ns"]),
                               float(row[lane]["rss_kib"]) / float(own["rss_kib"])))
            yield name, own, sorted(others, key=lambda o: o[2])

    def jobs(self):
        out = []
        for name, own, others in self.jobs_rows():
            whole = [o for o in others if o[1]] or others
            lane, complete, time, memory = whole[0]
            out.append([name, seconds(float(own["wall_ns"])), mib(float(own["rss_kib"])), self.style[lane]["label"] + ("" if complete else " (part)"),
                        times(time), times(memory)])
        table(["Job", "z-fasta time", "z-fasta memory", "Fastest other tool", "Its time", "Its memory"], "lrrlrr", out)

    def multiples(self, metric):
        """Every tool at every job, which the figure leaves out."""
        at, rows = 2 if metric == "time" else 3, list(self.jobs_rows())
        tools = [n for n in sorted(self.style, key=lambda n: int(self.style[n]["order"])) if any(o[0] == n for _, _, others in rows for o in others)]
        out = []
        for name, _, others in rows:
            cells = {o[0]: times(o[at]) + ("" if o[1] else " (part)") for o in others}
            out.append([name, *(cells.get(n, "-") for n in tools)])
        table(["Job", *(self.style[n]["label"] for n in tools)], "l" + "r" * len(tools), out)

    def payback_costs(self):
        """Per tool, the time to index the file (none for a scan) and of one lookup after it."""
        source, lanes = PAYBACK
        index, look = (self.reports[f].rows.get((fam, source), {}) for f, fam in (("index", "fai"), ("get", "lookup")))
        for lane in lanes:
            # z-fasta's lookups read the .zfi, so its index is that one.
            built = index.get("z-fasta-zfi" if lane == SUBJECT else lane)
            if lane in look:
                yield lane, float(built["wall_ns"]) if built else 0.0, float(look[lane]["wall_ns"])

    def payback(self):
        out = [[self.style[lane]["label"], seconds(first) if first else "none", seconds(each), *(seconds(first + n * each) for n in (1, 100, 10000))]
               for lane, first, each in self.payback_costs()]
        table(["Tool", "Index", "One lookup", "Then 1", "100", "10,000 lookups"], "lrrrrr", out)

    def refusals(self):
        """Per tool: inputs that must be refused, refused or still right, wrong, crashed. An input counts once for z-fasta
        too, as right only when it is right with either index."""
        count = {}
        for feature, report in self.reports.items():
            lanes = {report.label(n): self.style[SUBJECT if report.style[n]["class"] == "subject" else n]["label"] for n in report.order}
            for row in read(self.bench / feature / "results/report/edges.tsv"):
                if row["expected"] == "reject" and row["cell"] != "-":
                    seen = count.setdefault(lanes[row["tool"]], {})
                    if seen.get((feature, row["row"]), "right") == "right":
                        seen[feature, row["row"]] = row["verdict"]
        for tool in sorted(count, key=lambda t: (t != SUBJECT, -list(count[t].values()).count("right") / len(count[t]))):
            seen = list(count[tool].values())
            yield tool, len(seen), seen.count("right"), seen.count("wrong"), seen.count("crash")

    def refused(self):
        table(["Tool", "Inputs to refuse", "Refused, or still right", "Wrong, exit 0", "Crashed"], "lrrrr", [list(row) for row in self.refusals()])

    def behind(self):
        """The real files first, then the generated ones."""
        found = {True: [], False: []}
        for feature, report in self.reports.items():
            families = dict.fromkeys(k[0] for k in report.cases)
            real = report.behind_lines(families, real=True)
            found[True] += [(feature, line) for line in real]
            found[False] += [(feature, line) for line in report.behind_lines(families) if line not in real]
        lines = {real: "\n".join(line.replace("- `", f"- `{feature}: ", 1) for feature, line in some) for real, some in found.items()}
        print(lines[True] or "On none of the real files, in none of the jobs timed, is another tool faster by more than 3%, or smaller by more than 0.5 MiB.")
        if lines[False]:
            print("\nOn the generated files:\n\n" + lines[False])

    # ---- figures --------------------------------------------------------------

    def figures(self, out):
        import plot

        draw = plot.Figures.__new__(plot.Figures)
        draw.out, draw.style, draw.order = Path(out), self.style, sorted(self.style, key=lambda n: int(self.style[n]["order"]))
        draw.out.mkdir(parents=True, exist_ok=True)
        for theme in plot.THEMES:
            self.headline_figure(plot, draw, theme)
            self.jobs_figure(plot, draw, theme)
            self.isocost_figure(plot, draw, theme)
            self.payback_figure(plot, draw, theme)
            self.refused_figure(plot, draw, theme)

    def headline_figure(self, plot, draw, theme):
        """Every tool that does all of the job: time to the right and memory to the left, each on a linear scale from 0."""
        t, panels = plot.THEMES[theme], []
        for feature, family, case, title in HEADLINE:
            report = self.reports[feature]
            row = {n: v for n, v in report.rows[family, case].items() if report.style[n]["class"] != "partial"}
            info = report.cases[family, case]
            panels.append((f"{title}, {size(info['bytes'])}, {int(info['records']):,} records", report, sorted(row.items(), key=lambda kv: float(kv[1]["wall_ns"]))))
        counts = [len(row) for _, _, row in panels]
        fig, axes = draw.frame(theme, len(panels), 1, 11.5, 0.27 * sum(counts) + 0.80 * len(panels), grid=None, gridspec_kw=dict(height_ratios=counts))
        for ax, (title, report, row) in zip(axes[:, 0], panels):
            own = dict(row)[SUBJECT]
            # The longest bar of a side fills 1 of the 1.5 it has; the rest holds the numbers.
            ax.set(xlim=(-1.5, 1.5), ylim=(len(row) - 0.4, -0.6), xticks=[])
            for column, side, text, name in (("rss_kib", -1, mib, "peak memory"), ("wall_ns", 1, seconds, "time")):
                most = max(float(v[column]) for _, v in row)
                for y, (lane, v) in enumerate(row):
                    value, mine = float(v[column]), report.style[lane]["class"] == "subject"
                    ax.barh(y, side * value / most, height=0.62, zorder=2, color=self.style[SUBJECT][theme] if mine else plot.mix(t["faint"], t["bg"], 0.65))
                    words = [text(value)] + ([] if lane == SUBJECT else [times(value / float(own[column]))])
                    ax.annotate("  ".join(words[::side]), (side * value / most, y), xytext=(6 * side, 0), textcoords="offset points", ha="left" if side > 0 else "right",
                                va="center_baseline", fontsize=9.5, color=t["ink"], fontweight="bold" if mine else "normal")
                ax.annotate(name, (0, -0.66), xytext=(6 * side, 0), textcoords="offset points", ha="left" if side > 0 else "right", va="bottom", fontsize=8.5,
                            color=t["soft"], annotation_clip=False)
            ax.axvline(0, color=t["faint"], linewidth=0.8, zorder=3)
            for side in ("left", "bottom"):
                ax.spines[side].set_visible(False)
            ax.set_yticks(range(len(row)), [report.label(n) for n, _ in row], fontsize=9.5, color=t["ink"])
            ax.set_title(title, loc="left", fontsize=10.5, color=t["ink"], fontweight="bold", pad=18)
        draw.finish(fig, "headline", theme, "Three jobs, and every tool that does all of the work", "Median time to the right and peak memory to the left, each on a "
                    "linear scale from 0, with its multiple of z-fasta's. Shorter is better. The file is in the page cache.")

    def jobs_figure(self, plot, draw, theme):
        """How far the closest other tool is, and the costliest one. A tool that does part of a job counts only where none does all of it."""
        t, rows = plot.THEMES[theme], list(self.jobs_rows())
        own, gray = self.style[SUBJECT][theme], plot.mix(t["faint"], t["bg"], 0.42)
        pale, panels = plot.mix(own, t["bg"], 0.45), []
        for at in (2, 3):
            bars = []
            for _, _, others in rows:
                rivals = [o for o in others if o[1]] or others
                best = min(rivals, key=lambda o: o[at])
                bars.append((best[at], max(o[at] for o in rivals), best[1], f"{plot.ratio_text(best[at])}  {self.style[best[0]]['label']}{'' if best[1] else ' (part)'}"))
            panels.append(bars)
        fig, axes = draw.frame(theme, 1, 2, 11.5, 0.38 * len(rows) + 1.0, grid="x", sharey=True)
        # The same scale in both halves, wide enough for every name behind its bar.
        wide = max(math.log10(max(far, 1)) / (1 - 0.017 * len(words) - 0.03) for bars in panels for _, far, _, words in bars)
        low = min(1, *(near for bars in panels for near, *_ in bars))
        for ax, bars, name, column, text in zip(axes[0], panels, ("Time", "Peak memory"), ("wall_ns", "rss_kib"), (seconds, mib)):
            ax.set(xscale="log", ylim=(len(rows) - 0.4, -0.6), xlim=(low if low == 1 else low / 1.2, 10 ** wide))
            for y, ((_, mine, _), (near, far, whole, words)) in enumerate(zip(rows, bars)):
                ax.barh(y, far - 1, left=1, height=0.62, color=gray, zorder=2)
                ax.barh(y, near - 1, left=1, height=0.62, color=(own if whole else pale) if near >= 1 else t["soft"], zorder=3)
                ax.annotate(words, (max(far, 1), y), xytext=(6, 0), textcoords="offset points", va="center_baseline", fontsize=9, color=t["ink"])
                ax.annotate(text(float(mine[column])), (0, y), xycoords=("axes fraction", "data"), xytext=(-7, 0), textcoords="offset points", ha="right",
                            va="center_baseline", fontsize=9, color=t["soft"], annotation_clip=False)
            ax.axvline(1, color=own, linewidth=1.3, zorder=4)
            ax.set_title(name, loc="left", fontsize=10, color=t["ink"], fontweight="bold", pad=8)
            ax.set_xlabel("times z-fasta's", fontsize=9, color=t["soft"])
            ax.spines["left"].set_visible(False)
            plot.ticks(ax.xaxis, lambda v: f"{v:,g}x")
        axes[0, 0].set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=9.5, color=t["ink"])
        axes[0, 0].tick_params(axis="y", pad=56)
        handles = [plot.Patch(color=own, label="to the closest tool, which is named"), plot.Patch(color=gray, label="on to the costliest one")]
        if not all(whole for bars in panels for _, _, whole, _ in bars):
            handles.insert(1, plot.Patch(color=pale, label="the closest does part of the job"))
        draw.finish(fig, "jobs", theme, "Every job, and how far away the next tool is", "Multiples of z-fasta's time and peak memory on the same file, log scale. "
                    "z-fasta is the line at 1x, and its own cost stands to the left of each bar.", handles)

    def isocost_figure(self, plot, draw, theme):
        t = plot.THEMES[theme]
        points = {}
        for _, _, others in self.jobs_rows():
            for lane, whole, time, memory in others:
                points.setdefault(lane, []).append((time, memory, whole))
        fig, axes = draw.frame(theme, 1, 1, 11.5, 6.2)
        ax = axes[0, 0]
        draw.plane(ax, points, theme)
        ax.set_ylabel("peak memory, times z-fasta's", fontsize=9, color=t["soft"])
        draw.finish(fig, "isocost", theme, "What each tool costs, in time and memory together", "Up and to the right is worse; log scales. Small marks: one job "
                    "each. Large marks: a tool's median over its jobs, with bars for the median's 95% confidence interval when it "
                    "has more than five. Thin curves: equal cost, the mean of the two multiples. Shaded: faster and smaller than z-fasta.", draw.legend({SUBJECT, *points}, theme),
                    key=True)

    def payback_figure(self, plot, draw, theme):
        t = plot.THEMES[theme]
        fig, axes = draw.frame(theme, 1, 1, 11.5, 4.6, grid="y")
        ax, shown = axes[0, 0], []
        counts = [10 ** (i / 8) for i in range(0, 33)]
        for lane, first, each in self.payback_costs():
            total = [(first + n * each) / 1e6 for n in counts]
            ax.plot(counts, total, linewidth=2.8 if lane == SUBJECT else 1.8, zorder=5 if lane == SUBJECT else 3, markevery=8, **draw.look(lane, theme, 7))
            shown.append(lane)
        ax.set(xscale="log", yscale="log")
        ax.margins(x=0.02, y=0.08)
        plot.ticks(ax.xaxis, lambda v: f"{v:,g}")
        plot.ticks(ax.yaxis, plot.ms_tick)
        ax.set_xlabel("separate lookups in a human genome", fontsize=9, color=t["soft"])
        draw.finish(fig, "payback", theme, "From a bare genome to N lookups", "Total time, log scales: indexing the human genome once, then one process per lookup. "
                    "seqtk has no index and reads the whole file each time. Computed from the measured time of each step.", draw.legend(shown, theme, line=True))

    def refused_figure(self, plot, draw, theme):
        t, rows = plot.THEMES[theme], list(self.refusals())
        fig, axes = draw.frame(theme, 1, 1, 11.5, 0.34 * len(rows) + 0.9, grid=None)
        ax = axes[0, 0]
        colors = [plot.mix(plot.VERDICTS[v][0], t["bg"], 0.60) for v in ("right", "wrong", "crash")]
        for y, (tool, given, *parts) in enumerate(rows):
            left = 0.0
            for part, color in zip(parts, colors):
                if part:
                    ax.barh(y, part / given - 0.004, left=left + 0.002, height=0.60, color=color, zorder=2)
                left += part / given
            ax.annotate(f"{parts[0]} of {given}", (1, y), xytext=(8, 0), textcoords="offset points", va="center", fontsize=9, color=t["ink"],
                        fontweight="bold" if tool == SUBJECT else "normal")
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
        ax.set(xlim=(0, 1.1), ylim=(len(rows) - 0.5, -0.5), xticks=[])
        ax.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=9.5, color=t["ink"])
        handles = [plot.Patch(color=c, label=words) for c, words in zip(colors, ("refused, or still right", "wrong answer, exit 0", "crashed"))]
        draw.finish(fig, "refused", theme, "Input a tool must not get wrong", "Broken files, damaged indexes, and impossible requests across the features, as the "
                    "share each tool refused. A wrong answer with exit status 0 looks like a right one to a script.", handles)


if __name__ == "__main__":
    getattr(Summary(sys.argv[1]), sys.argv[2])(*sys.argv[3:])
