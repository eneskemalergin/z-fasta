#!/usr/bin/env python3
"""Three jobs, every tool that does all of the work, time as bars and peak memory as numbers."""

from representation_common import configure, extract, provenance, save

import matplotlib.pyplot as plt

PANELS = (
    ("INDEX", "Genome", "Index a human genome", "3.15 GB, 194 sequences"),
    ("GET", "Transcriptome", "Get 1,000 bases from a transcriptome", "481 MB, 254,070 sequences"),
    ("STATS", "Genome", "Full statistics of a human genome", "3.15 GB, 194 sequences"),
)
ROW = 0.27


def duration(seconds, longest):
    """One unit for a whole panel, chosen by its longest bar."""
    value, unit = (seconds * 1000, "ms") if longest < 1 else (seconds, "s")
    return f"{value:.0f} {unit}" if value >= 100 else f"{value:.1f} {unit}" if value >= 1 else f"{value:.2f} {unit}"


def render(frame, theme, meta):
    panels = []
    for task, dataset, title, detail in PANELS:
        lanes = frame[(frame["task"] == task) & (frame["dataset"] == dataset) & (frame["comparison"] == "complete")]
        panels.append((title, detail, lanes.sort_values("wall")))
    heights = [len(lanes) for _, _, lanes in panels]
    fig, axes = plt.subplots(
        len(panels), 1, figsize=(8.2, sum(heights) * ROW + 1.95),
        gridspec_kw=dict(height_ratios=heights, hspace=0.55, left=0.13, right=0.98, top=0.905, bottom=0.06),
    )
    for ax, (title, detail, lanes) in zip(axes, panels):
        longest, best = lanes["wall"].max(), lanes["wall"].min()
        for y, lane in enumerate(lanes.itertuples()):
            own = lane.tool.startswith("z-fasta")
            ax.barh(y, lane.wall, height=0.66, color="#F7A41D" if own else theme.muted, alpha=1.0 if own else 0.55, linewidth=0)
            weight = "bold" if own else "normal"
            ax.text(-longest * 0.012, y, lane.display, ha="right", va="center", fontsize=9.5, color=theme.ink, fontweight=weight)
            ax.text(lane.wall + longest * 0.012, y, duration(lane.wall, longest), ha="left", va="center", fontsize=9.5, color=theme.ink, fontweight=weight)
            ratio = lane.wall / best
            if ratio >= 1.05:
                ax.text(0.845, y, f"{ratio:.0f}x" if ratio >= 9.5 else f"{ratio:.1f}x", ha="right", va="center", fontsize=9.5, color=theme.muted, transform=ax.get_yaxis_transform())
            ax.text(1.0, y, f"{lane.rss:,.0f} MB", ha="right", va="center", fontsize=9.5, color=theme.ink, fontweight=weight, transform=ax.get_yaxis_transform())
        ax.set_xlim(0, longest * 1.45)
        ax.set_ylim(len(lanes) - 0.4, -0.6)
        ax.axis("off")
        ax.text(0, 1.0 + 0.13 / (len(lanes) * ROW), title, transform=ax.transAxes, ha="left", va="bottom", fontsize=11, fontweight="bold", color=theme.ink)
        ax.text(0.845, 1.0 + 0.13 / (len(lanes) * ROW), detail, transform=ax.transAxes, ha="right", va="bottom", fontsize=9, color=theme.muted)
    for x, align, text in ((0.13, "left", "time, shorter is better"), (0.13 + 0.85 * 0.845, "right", "against the best"), (0.98, "right", "peak memory")):
        fig.text(x, 0.988, text, ha=align, va="top", fontsize=9, color=theme.muted)
    fig.text(0.98, 0.012, f"z-fasta {meta.zfasta_version}, measured {meta.benchmark_date} with files in the disk cache", ha="right", va="bottom", fontsize=8.5, color=theme.muted)
    return fig


if __name__ == "__main__":
    data, meta = extract(), provenance()
    for name in ("light", "dark"):
        save(render(data, configure(name), meta), f"04-headline-{name}", dpi=200)
