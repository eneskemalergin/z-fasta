"""Benchmark figures, light and dark, from the tables bench.sh writes.

    plot.py REPORT_DIR FIGURE_DIR KIND|STEM|TITLE|SPEC...

REPORT_DIR holds summary.tsv (one line per case and tool), cases.tsv, style.tsv,
and edges.tsv. Each figure is written per theme as an SVG and as the PNG the
README shows. SPEC names what it shows:

  isocost  time against peak memory, both relative to z-fasta, one panel per
           family; SPEC is FAMILY/PANEL TITLE, or FAMILY/PANEL TITLE/LANE to
           leave out a lane that does another job, separated by semicolons. A
           small mark per case, a large one at their median with its 95%
           confidence interval on both axes, and curves of equal cost, the mean
           of the two ratios
  sweep    time and peak memory against the number of records or bytes of the
           file; SPEC is FAMILY/X/SOURCES, X being records or bytes
  vary     time against the parameter a family varies, one panel per source, or
           time and memory for one source; SPEC is FAMILY/PARAM/X LABEL/SOURCES
  files    per file, time as bars to the right and peak memory as bars to the left,
           both as multiples of z-fasta's on one scale
  edges    what each tool did on each edge case
  defects  per kind of defect, the share of files in which each tool noticed it
           and named its line, from defects.tsv
"""

import csv
import math
import sys
import textwrap
from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter, NullLocator  # noqa: E402
from PIL import Image  # noqa: E402

plt.rcParams.update({"font.family": "DejaVu Sans", "svg.hashsalt": "z-fasta"})

THEMES = {
    "light": dict(bg="#ffffff", ink="#1f2328", soft="#59636e", faint="#818b98", grid="#e4e8ec", win="#fff4e0"),
    "dark": dict(bg="#0d1117", ink="#f0f6fc", soft="#9198a1", faint="#656c76", grid="#262c36", win="#2a1f0c"),
}
MARKERS = dict(zip(("circle", "square", "diamond", "triangle", "triangle-down", "triangle-right", "plus", "star", "cross", "pentagon", "hexagon"), "osD^v>P*XpH"))
# Drawn at one size, the shapes do not look the same size.
SCALE = {"star": 1.45, "plus": 1.15, "cross": 1.15, "triangle": 1.15, "triangle-down": 1.15, "triangle-right": 1.35, "pentagon": 1.2, "hexagon": 1.5}
SUBJECT = "z-fasta"
# What a cell of the edge matrix says about its tool: color and strength per theme.
VERDICTS = {
    "right": ("#0ca30c", (0.28, 0.40), "right"),
    "refused": ("#fab219", (0.50, 0.45), "refused, though valid"),
    "crash": ("#8250df", (0.42, 0.55), "crashed"),
    "wrong": ("#d03b3b", (0.50, 0.50), "wrong answer, exit 0"),
    "policy": (None, (0, 0), "no single right answer"),
}


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def median(values):
    """The low end of the median's 95% confidence interval, the median, and the high end. The interval is the middle 95%
    of the medians of 20,000 resamples. On a log scale, as the axes are."""
    logs = np.log(values)
    medians = np.median(np.random.default_rng(1).choice(logs, (20000, len(logs))), axis=1)
    return tuple(np.exp([np.quantile(medians, 0.025), np.median(logs), np.quantile(medians, 0.975)]))


def mix(color, bg, weight):
    return tuple(weight * a + (1 - weight) * b for a, b in zip(to_rgb(color), to_rgb(bg)))


def ms_text(ms):
    if ms >= 1000:
        return f"{ms / 1000:.2f} s" if ms < 10000 else f"{ms / 1000:.0f} s"
    return f"{ms:.1f} ms" if ms < 10 else f"{ms:.0f} ms"


def mib_text(mib):
    if mib >= 1024:
        return f"{mib / 1024:.1f} GiB"
    return f"{mib:.1f} MiB" if mib < 10 else f"{mib:.0f} MiB"


def ratio_text(r):
    return f"{r:,.0f}x" if r >= 10 else f"{r:.1f}x" if r >= 0.095 else f"{r:.1g}x"


def ms_tick(v):
    return f"{v / 1000:,g} s" if v >= 1000 else f"{v:g} ms"


def mib_tick(v):
    return f"{v:,.0f} MiB" if v >= 1 else f"{v:g} MiB"


def ticks(axis, text, subs=(1.0,)):
    axis.set_major_locator(LogLocator(base=10, subs=subs, numticks=30))
    axis.set_major_formatter(FuncFormatter(lambda v, _: text(v)))
    axis.set_minor_locator(NullLocator())
    axis.set_minor_formatter(NullFormatter())


def count_text(v):
    return f"{v / 1e6:g}M" if v >= 1e6 else f"{v / 1e3:g}k" if v >= 1e3 else f"{v:g}"


def bytes_text(v):
    return f"{v / 2**30:.0f} GiB" if v >= 0.9 * 2**30 else f"{v / 2**20:.0f} MiB"


class Figures:
    def __init__(self, report, out):
        self.report, self.out = Path(report), Path(out)
        self.out.mkdir(parents=True, exist_ok=True)
        self.style = {r["lane"]: r for r in read(self.report / "style.tsv")}
        self.order = sorted(self.style, key=lambda n: int(self.style[n]["order"]))
        self.cases = {(r["family"], r["case"]): r for r in read(self.report / "cases.tsv")}
        self.rows = {}
        for r in read(self.report / "summary.tsv"):
            values = dict(ms=float(r["wall_ns"]) / 1e6, mib=float(r["rss_kib"]) / 1024)
            self.rows.setdefault((r["family"], r["case"]), {})[r["lane"]] = values

    # ---- shared pieces ------------------------------------------------------

    def frame(self, theme, rows, cols, width, height, grid="both", **kw):
        t = THEMES[theme]
        fig, axes = plt.subplots(rows, cols, figsize=(width, height), squeeze=False, **kw)
        fig.patch.set_facecolor(t["bg"])
        for ax in axes.flat:
            ax.set_facecolor(t["bg"])
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            for side in ("left", "bottom"):
                ax.spines[side].set_color(t["faint"])
                ax.spines[side].set_linewidth(0.8)
            ax.tick_params(colors=t["soft"], labelsize=8.5, length=0, pad=5)
            if grid:
                ax.grid(True, axis=grid, color=t["grid"], linewidth=0.8)
            ax.set_axisbelow(True)
        return fig, axes

    def finish(self, fig, stem, theme, title, note, handles=(), key=False):
        """Title and note above, legend below, with KEY what filled and hollow marks mean, then the SVG and a 256-color PNG."""
        t = THEMES[theme]
        fig.tight_layout(h_pad=2.0, w_pad=2.4)
        inch = 1 / fig.get_figheight()
        boxes = [ax.get_tightbbox() for ax in fig.axes if ax.get_visible()]
        left, right = min(b.x0 for b in boxes) / fig.bbox.width, max(b.x1 for b in boxes) / fig.bbox.width
        top, bottom = max(b.y1 for b in boxes) / fig.bbox.height, min(b.y0 for b in boxes) / fig.bbox.height
        # As few lines as fit, and then as even as they go.
        wide = int(fig.get_figwidth() * 14)
        rows = len(textwrap.wrap(note, wide))
        while len(textwrap.wrap(note, wide - 1)) == rows:
            wide -= 1
        lines = textwrap.wrap(note, wide)
        fig.text(left, top + 0.20 * inch, "\n".join(lines), fontsize=9, color=t["soft"], va="bottom", linespacing=1.5)
        fig.text(left, top + (0.32 + 0.19 * len(lines)) * inch, title, fontsize=13, color=t["ink"], fontweight="bold", va="bottom")
        place = bottom - 0.20 * inch
        rows = [(handles, t["ink"])] if handles else []
        if key:
            mark = dict(linestyle="none", marker="o", markersize=8, color=t["soft"], markeredgecolor=t["soft"], markeredgewidth=1.4)
            rows.append(([Line2D([], [], label="filled: does the same job", **mark), Line2D([], [], label="hollow: does part of it", markerfacecolor=t["bg"], **mark)],
                         t["soft"]))
        for row, ink in rows:
            # Centered, in one line or two. The legend fills its columns first, so the order is turned to read along the lines.
            wide = len(row) if len(row) <= 5 else math.ceil(len(row) / 2)
            turned = [row[at] for column in range(wide) for at in range(column, len(row), wide)]
            lines = any(isinstance(h, Line2D) and h.get_linestyle() != "None" for h in row)
            fig.add_artist(fig.legend(handles=turned, loc="upper center", bbox_to_anchor=((left + right) / 2, place), ncol=wide, frameon=False,
                                      fontsize=9.5, labelcolor=ink, handlelength=3.4 if lines else 1.8, handletextpad=0.6, columnspacing=2.0,
                                      borderaxespad=0, labelspacing=0.8))
            place -= (0.26 * math.ceil(len(row) / wide) + 0.06) * inch
        path = self.out / f"{stem}-{theme}"
        save = dict(facecolor=t["bg"], bbox_inches="tight", pad_inches=0.25)
        fig.savefig(f"{path}.svg", format="svg", metadata={"Date": None}, **save)
        buffer = BytesIO()
        fig.savefig(buffer, format="png", dpi=200, **save)
        # An octree palette keeps every tool's color; a median cut shifts the rarer ones.
        image = Image.open(buffer).convert("RGB").quantize(256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
        image.save(f"{path}.png", optimize=True)
        plt.close(fig)

    def variant(self, lane):
        """z-fasta run another way: on its other index format, or through its package."""
        return lane != SUBJECT and self.style[lane]["class"] == "subject"

    def partial(self, lane):
        return self.style[lane]["class"] == "partial"

    def look(self, lane, theme, size=8, partial=None):
        """One marker per tool, filled when it does the same job as z-fasta and hollow when it does part of it. A variant
        of z-fasta is paler, and large enough to show around z-fasta's own mark where the two are equal."""
        st, t = self.style[lane], THEMES[theme]
        partial = self.partial(lane) if partial is None else partial
        fill = t["bg"] if partial else mix(st[theme], t["bg"], 0.45) if self.variant(lane) else st[theme]
        # A ring of the page color keeps solid shapes apart; it would eat thin ones.
        edged = partial or self.variant(lane) or st["shape"] in ("star", "plus", "cross")
        return dict(marker=MARKERS[st["shape"]], markersize=size * (1.25 if lane == SUBJECT else SCALE.get(st["shape"], 1)), color=st[theme],
                    markerfacecolor=fill, markeredgecolor=st[theme] if edged else t["bg"], markeredgewidth=min(1.4, size / 6) if partial else 0.8 if edged else 1.0)

    def legend(self, lanes, theme, line=False):
        return [Line2D([], [], linestyle="none" if not line else (0, (4, 2)) if self.variant(n) else "-", linewidth=2,
                       label=f"{self.style[n]['label']} (v{self.style[n]['version']})", **self.look(n, theme, 6.5 if self.variant(n) else 8))
                for n in self.order if n in lanes]

    # ---- time against memory ------------------------------------------------

    def plane(self, ax, data, theme):
        """Tools on time against memory, both as multiples of z-fasta's. DATA holds each tool's points, drawn small under
        their median, and hollow where a third value says that the tool did only part of the job. The bars, on both axes,
        are the median's 95% confidence interval; with five points or fewer that is always their whole range, so there are
        none."""
        t = THEMES[theme]
        spans = {n: tuple(median(axis) for axis in list(zip(*points))[:2]) for n, points in data.items()}
        centers = {n: (x[1], y[1]) for n, (x, y) in spans.items()}
        xs, ys = ([p[i] for points in data.values() for p in points] for i in (0, 1))
        x0, x1, y0, y1 = min(*xs, 1) / 1.8, max(xs) * 1.8, min(*ys, 1) / 1.8, max(ys) * 1.8
        ax.set(xscale="log", yscale="log", xlim=(x0, x1), ylim=(y0, y1))
        ax.grid(False)
        ax.add_patch(Rectangle((x0, y0), 1 - x0, 1 - y0, facecolor=t["win"], edgecolor="none", zorder=0))
        for line in (ax.axvline, ax.axhline):
            line(1, color=self.style[SUBJECT][theme], linewidth=1.1, dashes=(5, 3), zorder=1)
        for cost in (3, 10, 30, 100, 300, 1000, 3000, 10000):
            if 2 * cost > 0.8 * (x1 + y1):
                break
            # Sampled along both axes, since the curve is flat at one end and upright at the other.
            along = np.concatenate([np.geomspace(x0, 2 * cost - y0, 300), 2 * cost - np.geomspace(y0, 2 * cost - x0, 300)])
            along = np.unique(along.clip(x0, 2 * cost - y0))
            ax.plot(along, 2 * cost - along, color=t["faint"], linewidth=0.7, alpha=0.55, zorder=1)
            if 2 * cost - y0 < x1:
                ax.annotate(f"{cost:,}x", (2 * cost - y0, y0), xytext=(-4, 5), textcoords="offset points", fontsize=7.5, color=t["faint"], ha="right",
                            va="bottom", zorder=1)
            elif y0 < 2 * cost - x1 < y1 / 2:
                ax.annotate(f"{cost:,}x", (x1, 2 * cost - x1), xytext=(-2, 9), textcoords="offset points", fontsize=7.5, color=t["faint"], ha="right",
                            va="bottom", zorder=1)
        for lane in self.order:
            if lane not in data:
                continue
            for x, y, *whole in data[lane] if len(data[lane]) > 1 else ():
                ax.plot(x, y, linestyle="none", alpha=0.45, zorder=2.5, **self.look(lane, theme, 4, partial=not whole[0] if whole else None))
            if len(data[lane]) > 5:
                (x0, x, x1), (y0, y, y1) = spans[lane]
                ax.errorbar(x, y, xerr=[[x - x0], [x1 - x]], yerr=[[y - y0], [y1 - y]], fmt="none", ecolor=self.style[lane][theme], elinewidth=1.1,
                            capsize=2, capthick=1.1, alpha=0.6, zorder=3)
            ax.plot(*centers[lane], linestyle="none", zorder=4, **self.look(lane, theme, 10))
        ax.plot(1, 1, linestyle="none", zorder=6, **self.look(SUBJECT, theme, 10))
        ax.set_xlabel("time, times z-fasta's", fontsize=9, color=t["soft"])
        ticks(ax.xaxis, lambda v: f"{v:,g}x")
        ticks(ax.yaxis, lambda v: f"{v:,g}x")

    def isocost(self, stem, title, spec, theme):
        t = THEMES[theme]
        panels = [(*p.split("/"), None)[:3] for p in spec.split(";")]
        fig, axes = self.frame(theme, 1, len(panels), 11.5, 5.6)
        shown = {SUBJECT}
        for ax, (family, name, left_out) in zip(axes[0], panels):
            data, cases = {}, [k for k in self.rows if k[0] == family and SUBJECT in self.rows[k]]
            for key in cases:
                own = self.rows[key][SUBJECT]
                for lane, v in self.rows[key].items():
                    if lane not in (SUBJECT, left_out):
                        data.setdefault(lane, []).append((v["ms"] / own["ms"], v["mib"] / own["mib"]))
            self.plane(ax, data, theme)
            ax.set_title(f"{name}: {len(cases)} cases", loc="left", fontsize=10, color=t["ink"], fontweight="bold", pad=8)
            shown.update(data)
        axes[0, 0].set_ylabel("peak memory, times z-fasta's", fontsize=9, color=t["soft"])
        self.finish(fig, stem, theme, title, "Up and to the right is worse; log scales. Small marks: one case each, a real or a generated file. Large "
                    "marks: a tool's median over the cases, with bars for the median's 95% confidence interval. Thin curves: equal cost, the mean of "
                    "the two multiples. Shaded: faster and smaller than z-fasta.", self.legend(shown, theme), any(map(self.partial, shown)))

    # ---- lines --------------------------------------------------------------

    def lines(self, ax, series, metric, theme):
        """One line per tool; the tools drawn."""
        drawn = [n for n in self.order if len(series.get(n, [])) > 1]
        for lane in drawn:
            points = sorted((x, v[metric]) for x, v in series[lane])
            ax.plot(*zip(*points), linewidth=2.6 if lane == SUBJECT else 1.6, zorder=5 if lane == SUBJECT else 4 if self.variant(lane) else 3,
                    solid_capstyle="round", linestyle=(0, (4, 2)) if self.variant(lane) else "-", **self.look(lane, theme, 6))
        ax.set(xscale="log", yscale="log")
        ax.margins(x=0.04, y=0.10)
        ticks(ax.yaxis, ms_tick if metric == "ms" else mib_tick, (1.0, 3.0) if ax.get_ylim()[1] / ax.get_ylim()[0] < 100 else (1.0,))
        return drawn

    def sweep(self, stem, title, spec, theme):
        t = THEMES[theme]
        family, x, names = spec.split("/", 2)
        sources = names.split("+")
        fig, axes = self.frame(theme, 1, 2, 11.5, 4.6, grid="y")
        series = {}
        for source in sources:
            for lane, v in self.rows.get((family, source), {}).items():
                series.setdefault(lane, []).append((float(self.cases[family, source][x]), v))
        for ax, metric, name in zip(axes[0], ("ms", "mib"), ("Time", "Peak memory")):
            shown = self.lines(ax, series, metric, theme)
            ticks(ax.xaxis, count_text if x == "records" else bytes_text)
            if x == "bytes":
                ax.set_xticks([float(self.cases[family, s][x]) for s in sources])
            ax.set_title(name, loc="left", fontsize=10, color=t["ink"], fontweight="bold", pad=8)
            ax.set_xlabel("records in the file" if x == "records" else "size of the file", fontsize=9, color=t["soft"])
        fixed = "every file holds 100 MiB, so only the number of records changes" if x == "records" else "every file holds 100 records, so only its size changes"
        self.finish(fig, stem, theme, title, f"Lower is better, log scales; {fixed}. Each point is the median of its runs.",
                    self.legend(shown, theme, line=True), any(map(self.partial, shown)))

    def vary(self, stem, title, spec, theme):
        t = THEMES[theme]
        family, param, xlabel, names = spec.split("/", 3)
        sources = names.split("+")
        # Several sources side by side, or the time and memory of one.
        panels = [(source, "ms") for source in sources] if len(sources) > 1 else [(sources[0], "ms"), (sources[0], "mib")]
        fig, axes = self.frame(theme, 1, len(panels), 11.5, 4.6, grid="y", sharey=len(sources) > 1)
        for ax, (source, metric) in zip(axes[0], panels):
            series = {}
            for key, lanes in self.rows.items():
                info = self.cases[key]
                if key[0] != family or info["source"] != source:
                    continue
                value = dict(kv.split("=", 1) for kv in info["params"].split(";"))[param]
                for lane, v in lanes.items():
                    series.setdefault(lane, []).append((float(value), v))
            shown = self.lines(ax, series, metric, theme)
            ticks(ax.xaxis, count_text)
            info = next(i for i in self.cases.values() if i["source"] == source)
            name = f"{info['label']}, {int(info['records']):,} records" if len(sources) > 1 else "Time" if metric == "ms" else "Peak memory"
            ax.set_title(name, loc="left", fontsize=10, color=t["ink"], fontweight="bold", pad=8)
            ax.set_xlabel(xlabel, fontsize=9, color=t["soft"])
        self.finish(fig, stem, theme, title, "One call, lower is better, log scales. Where a line is flat, starting up and reading the index is all the "
                    "cost. Each point is the median of its runs.", self.legend(shown, theme, line=True), any(map(self.partial, shown)))

    # ---- bars by file -------------------------------------------------------

    def files(self, stem, title, spec, theme):
        t = THEMES[theme]
        cases = [(c["family"], c["case"]) for c in self.cases.values() if c["family"] == spec and c["kind"] == "real" and (spec, c["case"]) in self.rows]
        lanes = [n for n in self.order if any(n in self.rows[c] for c in cases)]
        cols = 2 if len(cases) > 2 else len(cases)
        rows = math.ceil(len(cases) / cols)
        fig, axes = self.frame(theme, rows, cols, 5.75 * cols, (0.30 * len(lanes) + 1.05) * rows, grid=None)
        for ax in axes.flat[len(cases):]:
            ax.set_visible(False)
        # One scale of decades for every panel: memory goes left and time right, each from a 1x line of its own, with
        # room for half of it between the two. The rest of the width holds the numbers.
        half = math.log10(2) + 0.06
        reach = {m: max(math.log10(v[m] / self.rows[c][SUBJECT][m]) for c in cases for v in self.rows[c].values()) for m in ("mib", "ms")}
        room = 0.17 * (2 * half + sum(reach.values())) / (1 - 2 * 0.17)
        bare = {}
        for ax, case in zip(axes.flat, cases):
            row, info = self.rows[case], self.cases[case]
            here = [n for n in lanes if n in row]
            ax.set(xlim=(-half - reach["mib"] - room, half + reach["ms"] + room), ylim=(len(here) - 0.4, -0.6))
            places = []
            for metric, side, text, name in (("mib", -1, mib_text, "peak memory"), ("ms", 1, ms_text, "time")):
                for k in range(math.floor(reach[metric]) + 1):
                    ax.axvline(side * (half + k), color=self.style[SUBJECT][theme] if k == 0 else t["grid"], linewidth=1.3 if k == 0 else 0.8, zorder=3 if k == 0 else 1)
                    places.append((side * (half + k), f"{10 ** k:,}x"))
                for y, lane in enumerate(here):
                    st, away = self.style[lane], math.log10(row[lane][metric] / row[SUBJECT][metric])
                    if lane == SUBJECT:
                        ax.plot(side * half, y, linestyle="none", zorder=4, **self.look(SUBJECT, theme, 7))
                    elif away < -math.log10(2):
                        bare.setdefault(name, st["label"])
                    else:
                        part = self.partial(lane)
                        fill = mix(st[theme], t["bg"], 0 if part else 0.45 if self.variant(lane) else 1)
                        ax.barh(y, side * away, left=side * half, height=0.62, zorder=2, linewidth=1.2, edgecolor=st[theme] if part else fill, facecolor=fill)
                    ax.annotate(text(row[lane][metric]), (side * (half + max(away, 0)), y), xytext=(side * (8 if lane == SUBJECT else 5), 0),
                                textcoords="offset points", ha="left" if side > 0 else "right", va="center_baseline", fontsize=8.5, color=t["ink"],
                                fontweight="bold" if lane == SUBJECT else "normal")
                ax.annotate(name, (side * half, -0.66), ha="left" if side > 0 else "right", va="bottom", fontsize=8.5, color=t["soft"], annotation_clip=False)
            ax.set_xticks(*zip(*sorted(places)))
            ax.set_yticks(range(len(here)), [self.style[n]["label"] for n in here], fontsize=9, color=t["ink"])
            for side in ("left", "bottom"):
                ax.spines[side].set_visible(False)
            size = int(info["bytes"])
            ax.set_title(f"{info['label']}, {bytes_text(size) if size < 2**30 else f'{size / 2**30:.1f} GiB'}, {int(info['records']):,} records",
                         loc="left", fontsize=10, color=t["ink"], fontweight="bold", pad=18)
        handles = [Patch(facecolor=t["soft"], edgecolor=t["soft"], label="filled: does the same job"), Patch(facecolor=t["bg"], edgecolor=t["soft"], label="hollow: does part of it")]
        self.finish(fig, stem, theme, title, "Bars are multiples of z-fasta's, on one log scale, so a length means the same on both sides and in every panel. "
                    "The number is the value itself." + "".join(f" The {name} of {label} is off this scale, so it has no bar." for name, label in bare.items()),
                    handles if any(map(self.partial, lanes)) else ())

    # ---- edge cases ---------------------------------------------------------

    def edges(self, stem, title, spec, theme):
        t = THEMES[theme]
        rows = read(self.report / "edges.tsv")
        tools = [self.style[n]["label"] for n in self.order if any(r["tool"] == self.style[n]["label"] for r in rows)]
        labels = {int(r["row"]): (r["label"], r["expected"]) for r in rows}
        fig, axes = self.frame(theme, 1, 1, 3.6 + 1.12 * len(tools), 0.31 * len(labels) + 0.9, grid=None)
        ax = axes[0, 0]
        ax.set(xlim=(-3.3, len(tools)), ylim=(len(labels) + 0.1, -0.9), xticks=[], yticks=[])
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
        for r in rows:
            x, y = tools.index(r["tool"]), int(r["row"])
            color, strength, _ = VERDICTS[r["verdict"]]
            text = "not run" if r["cell"] == "-" else r["cell"].removeprefix("wrong: ")
            if text != "not run":
                ax.add_patch(Rectangle((x + 0.03, y + 0.05), 0.94, 0.90, edgecolor="none" if color else t["grid"], linewidth=0.8,
                                       facecolor=mix(color, t["bg"], strength[theme == "dark"]) if color else "none"))
            ax.text(x + 0.5, y + 0.5, textwrap.shorten(text, 19, placeholder="..."), ha="center", va="center", color=t["ink"] if text != "not run" else t["faint"],
                    fontsize=7.6 if len(text) < 16 else 6.6, fontweight="bold" if r["verdict"] in ("wrong", "crash") else "normal")
        previous = None
        for y, (label, expected) in sorted(labels.items()):
            if previous not in (None, expected):
                ax.axhline(y, color=t["faint"], linewidth=0.8)
            previous = expected
            ax.text(-3.25, y + 0.5, label, va="center", fontsize=8.6, color=t["ink"])
        for x, tool in enumerate(tools):
            ax.text(x + 0.5, -0.4, tool, ha="center", va="center", fontsize=8.6, color=t["ink"], fontweight="bold" if tool == self.style[SUBJECT]["label"] else "normal")
        used = {r["verdict"] for r in rows}
        handles = [Patch(facecolor=mix(c, t["bg"], s[theme == "dark"]) if c else t["bg"], edgecolor="none" if c else t["faint"], label=words)
                   for v, (c, s, words) in VERDICTS.items() if v in used]
        blocks = dict.fromkeys(expected for _, expected in labels.values())
        says = {"accept": "there is one right answer", "reject": "a tool must refuse, or still be right", "policy": "tools may differ"}
        places = ("In the first block", "in the second", "in the third") if len(blocks) > 1 else ("In every row",)
        self.finish(fig, stem, theme, title, "Each cell is what the tool did. "
                    + "; ".join(f"{place} {says[block]}" for place, block in zip(places, blocks)) + ".", handles)

    # ---- defect sweep -------------------------------------------------------

    def defects(self, stem, title, spec, theme):
        t = THEMES[theme]
        rows = read(self.report / "defects.tsv")
        tools = [self.style[n] for n in self.order if any(r["tool"] == self.style[n]["label"] for r in rows)]
        labels = list(dict.fromkeys(r["label"] for r in rows))
        fig, axes = self.frame(theme, 1, len(tools), 3.4 + 2.3 * len(tools), 0.31 * len(labels) + 1.0, grid=None, sharey=True)
        for ax, tool in zip(axes[0], tools):
            for side in ("left", "bottom"):
                ax.spines[side].set_visible(False)
            for r in rows:
                if r["tool"] != tool["label"]:
                    continue
                y, given = labels.index(r["label"]), int(r["given"])
                noticed, located = int(r["noticed"]) / given, int(r["located"]) / given
                ax.barh(y, 1, height=0.58, color=t["grid"], zorder=1)
                ax.barh(y, noticed, height=0.58, color=mix(tool[theme], t["bg"], 0.55), zorder=2)
                ax.barh(y, located, height=0.58, color=tool[theme], zorder=3)
                ax.annotate(r["noticed"], (1, y), xytext=(6, 0), textcoords="offset points", va="center", fontsize=8.5,
                            color=t["ink"] if noticed == 1 else t["soft"])
            ax.set(xlim=(0, 1.16), ylim=(len(labels) - 0.5, -0.5), xticks=[])
            ax.set_yticks(range(len(labels)), labels, fontsize=9, color=t["ink"])
            ax.set_title(tool["label"], loc="left", fontsize=10, color=t["ink"], fontweight="bold", pad=8)
        accent = self.style[SUBJECT][theme]
        handles = [Patch(color=accent, label="noticed, and named the line"), Patch(color=mix(accent, t["bg"], 0.55), label="noticed"),
                   Patch(color=t["grid"], label="passed as fine")]
        self.finish(fig, stem, theme, title, f"{spec} files of real records per kind, one defect in each, at a random place. The number is how many "
                    "of them the tool noticed.", handles)

    def draw(self, specs):
        for spec in specs:
            kind, stem, title, rest = spec.split("|", 3)
            for theme in THEMES:
                getattr(self, kind)(stem, title, rest, theme)


if __name__ == "__main__":
    Figures(*sys.argv[1:3]).draw(sys.argv[3:])
