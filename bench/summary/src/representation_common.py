#!/usr/bin/env python3

from __future__ import annotations

import io
import json
import re
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
import os

MPL_CONFIG_DIR = Path(__file__).resolve().parents[3] / "tools" / "build" / "matplotlib"
MPL_CONFIG_DIR.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CONFIG_DIR))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1]
INDEX = ROOT / "bench/index/results/perf_20261122_081415"
GET = ROOT / "bench/get/results/perf_pos_20261122_084205"
STATS = ROOT / "bench/stats/results/perf_full_20261122_084711"

DATASETS = ["Genome", "Transcriptome", "Proteome"]
TASKS = ["INDEX", "GET", "STATS"]
TOOLS = [
    "z-fasta .zfi", "z-fasta .fai", "noodles", "rust-bio", "samtools",
    "seqkit", "seqtk", "fastahack", "pyfaidx",
]

MARKERS = {
    "z-fasta .zfi": "D", "z-fasta .fai": "s", "noodles": "o",
    "rust-bio": "^", "samtools": "v", "seqkit": "P", "seqtk": "*",
    "fastahack": "X", "pyfaidx": "h",
}

TASK_COLORS_LIGHT = {
    "INDEX": {
        "z-fasta .fai": "#F7A41D", "noodles": "#C45C26",
        "rust-bio": "#8B3A2A", "samtools": "#555555",
        "seqkit": "#009485", "fastahack": "#F34B7D", "pyfaidx": "#3572A5",
    },
    "GET": {
        "z-fasta .zfi": "#F7A41D", "z-fasta .fai": "#FFC45C",
        "noodles": "#C45C26", "rust-bio": "#8B3A2A",
        "samtools": "#555555", "seqtk": "#6A1B9A",
    },
    "STATS": {
        "z-fasta .zfi": "#F7A41D", "z-fasta .fai": "#FFB74D",
        "noodles": "#C45C26", "rust-bio": "#8B3A2A",
        "seqkit": "#1565C0", "seqtk": "#6A1B9A",
    },
}

TASK_COLORS_DARK = {
    "INDEX": {
        "z-fasta .fai": "#F7A41D", "noodles": "#E07A3F",
        "rust-bio": "#D46A54", "samtools": "#B8C0C5",
        "seqkit": "#25BDB0", "fastahack": "#FF6B9C", "pyfaidx": "#6CA7D9",
    },
    "GET": {
        "z-fasta .zfi": "#F7A41D", "z-fasta .fai": "#FFD078",
        "noodles": "#E07A3F", "rust-bio": "#D46A54",
        "samtools": "#B8C0C5", "seqtk": "#C58AF9",
    },
    "STATS": {
        "z-fasta .zfi": "#F7A41D", "z-fasta .fai": "#FFD078",
        "noodles": "#E07A3F", "rust-bio": "#D46A54",
        "seqkit": "#58A6FF", "seqtk": "#C58AF9",
    },
}


@dataclass(frozen=True)
class Theme:
    name: str
    background: str
    ink: str
    muted: str
    grid: str
    section: str
    colors: dict[str, dict[str, str]]


THEMES = {
    "light": Theme(
        name="light", background="#FFFFFF", ink="#1F2328", muted="#59636E",
        grid="#D0D7DE", section="#B66C11", colors=TASK_COLORS_LIGHT,
    ),
    "dark": Theme(
        name="dark", background="#0D1117", ink="#F0F3F6", muted="#9DA7B0",
        grid="#30363D", section="#F7A41D", colors=TASK_COLORS_DARK,
    ),
}

DATASET_DETAILS = {
    "Genome": "3.15 GB  ·  194 sequences",
    "Transcriptome": "481 MB  ·  254K sequences",
    "Proteome": "13.7 MB  ·  20.7K sequences",
}

DATASET_IDENTITIES = {
    "Genome": "GRCh38 primary (Ensembl 113)",
    "Transcriptome": "GENCODE v46",
    "Proteome": "UniProt UP000005640",
}

TASK_DETAILS = {
    "INDEX": "FAI build",
    "GET": "1 kbp positional",
    "STATS": "complete stats",
}

BASELINE_TOOL = {
    "INDEX": "z-fasta .fai",
    "GET": "z-fasta .zfi",
    "STATS": "z-fasta .zfi",
}

Y_LIMITS = (-1.72, 8.72)


@dataclass(frozen=True)
class Provenance:
    zfasta_version: str
    zig_version: str
    zebrac_version: str
    samples: int
    warmups: int
    duration_ms: int
    index_run: str
    get_run: str
    stats_run: str
    benchmark_date: str


def run_manifests() -> list[dict]:
    """The manifest each selected run wrote. Labels come from here, never from the checkout."""
    return [load_json(section.parent / f"run_{section.name[-15:]}.json") for section in (INDEX, GET, STATS)]


def agreed(what: str, values) -> str:
    found = {value for value in values if value is not None}
    if len(found) != 1:
        raise ValueError(f"selected benchmark runs do not share one {what}: {sorted(found)}")
    return found.pop()


def version_number(text: str) -> str:
    return re.search(r"\d+(?:\.\d+)+(?:-r\d+)?", text).group()


def provenance() -> Provenance:
    runs = run_manifests()
    manifests = [
        load_json(INDEX / "Genome.json"),
        load_json(GET / "Genome_1kbp_mid.json"),
        load_json(STATS / "Genome__z-fasta-zfi.json"),
    ]
    configs = [manifest["config"] for manifest in manifests]
    config_fields = ("min_samples", "max_samples", "warmup", "duration_ms")
    if any(
        config[field] != configs[0][field]
        for config in configs[1:]
        for field in config_fields
    ):
        raise ValueError("selected benchmark runs do not share one sampling configuration")

    config = configs[0]
    run_ids = {
        "index": INDEX.name.removeprefix("perf_"),
        "get": GET.name.removeprefix("perf_pos_"),
        "stats": STATS.name.removeprefix("perf_full_"),
    }
    run_dates = [datetime.strptime(run_id[:8], "%Y%m%d").strftime("%Y-%m-%d") for run_id in run_ids.values()]
    return Provenance(
        zfasta_version=agreed("z-fasta version", (version_number(run["z_fasta"]) for run in runs)),
        zig_version=agreed("Zig version", (run["z_fasta_build"]["declared_build"]["zig_version"] for run in runs)),
        zebrac_version=agreed("zebrac version", (manifest["zebrac_version"] for manifest in manifests)),
        samples=config["max_samples"],
        warmups=config["warmup"],
        duration_ms=config["duration_ms"],
        index_run=run_ids["index"],
        get_run=run_ids["get"],
        stats_run=run_ids["stats"],
        benchmark_date=agreed("benchmark date", run_dates),
    )


def tool_versions(zfasta_version: str) -> dict[str, str]:
    runs = run_manifests()
    peers = {"noodles": "noodles", "rust-bio": "rustbio", "samtools": "samtools", "seqkit": "seqkit",
             "seqtk": "seqtk", "fastahack": "fastahack", "pyfaidx": "pyfaidx"}
    versions = {name: agreed(f"{name} version", (version_number(run["tools"][key]) for run in runs if key in run["tools"]))
                for name, key in peers.items()}
    return {"z-fasta .zfi": zfasta_version, "z-fasta .fai": zfasta_version, **versions}


def configure(name: str) -> Theme:
    theme = THEMES[name]
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "svg.fonttype": "none",
        "figure.facecolor": theme.background,
        "axes.facecolor": theme.background,
        "savefig.facecolor": theme.background,
        "text.color": theme.ink,
        "axes.labelcolor": theme.muted,
        "xtick.color": theme.muted,
        "ytick.color": theme.ink,
        "axes.edgecolor": theme.grid,
        "svg.hashsalt": "z-fasta-benchmark-summary",
    })
    return theme


def load_json(path: Path) -> dict:
    with path.open() as handle:
        return json.load(handle)


def classify_command(command: str) -> str | None:
    if "/zig-out/bin/z-fasta" in command:
        return "z-fasta"
    for token, label in (
        ("/tools/bin/noodles", "noodles"),
        ("/tools/bin/rustbio", "rust-bio"),
        ("/tools/bin/samtools", "samtools"),
        ("/tools/bin/seqkit", "seqkit"),
        ("/tools/bin/seqtk", "seqtk"),
        ("/tools/bin/fastahack", "fastahack"),
        ("/tools/bin/faidx", "pyfaidx"),
    ):
        if token in command:
            return label
    return None


def observation(
    task: str,
    dataset: str,
    tool: str,
    result: dict,
    comparison: str = "complete",
    display: str | None = None,
) -> dict:
    return {
        "task": task,
        "dataset": dataset,
        "tool": tool,
        "display": display or tool,
        "comparison": comparison,
        "wall": result["wall_time"]["mean"] / 1e9,
        "wall_std": result["wall_time"]["std_dev"] / 1e9,
        "rss": result["peak_rss"]["mean"] / 1e6,
        "rss_std": result["peak_rss"]["std_dev"] / 1e6,
    }


def extract() -> pd.DataFrame:
    rows: list[dict] = []
    for dataset in DATASETS:
        for result in load_json(INDEX / f"{dataset}.json")["results"]:
            command = result["command"]
            tool = classify_command(command)
            if tool == "z-fasta":
                if "index\\ --emit-fai" not in command or "--no-dedup" in command:
                    continue
                tool = "z-fasta .fai"
            if tool is not None:
                display = "SeqKit faidx" if tool == "seqkit" else tool
                rows.append(observation("INDEX", dataset, tool, result, display=display))

    for dataset in DATASETS:
        for result in load_json(GET / f"{dataset}_1kbp_mid.json")["results"]:
            command = result["command"]
            tool = classify_command(command)
            if tool == "z-fasta":
                tool = "z-fasta .zfi" if "/zfi/" in command else "z-fasta .fai"
            if tool in {"z-fasta .zfi", "z-fasta .fai", "noodles", "rust-bio", "samtools", "seqtk"}:
                comparison = "reference" if tool == "seqtk" else "complete"
                display = "seqtk scan ref" if tool == "seqtk" else tool
                rows.append(observation("GET", dataset, tool, result, comparison, display))

    for path in sorted(STATS.glob("*.json")):
        dataset, raw_tool = path.stem.split("__", maxsplit=1)
        tool = {"z-fasta-zfi": "z-fasta .zfi", "z-fasta-fai": "z-fasta .fai", "rustbio": "rust-bio"}.get(raw_tool, raw_tool)
        if tool not in {"z-fasta .zfi", "z-fasta .fai", "noodles", "rust-bio", "seqkit", "seqtk"}:
            continue
        comparison = "partial" if tool in {"seqkit", "seqtk"} else "complete"
        display = f"{tool} partial" if comparison == "partial" else tool
        rows.append(observation("STATS", dataset, tool, load_json(path)["results"][0], comparison, display))

    frame = pd.DataFrame(rows)
    frame["task"] = pd.Categorical(frame["task"], TASKS, ordered=True)
    frame["dataset"] = pd.Categorical(frame["dataset"], DATASETS, ordered=True)
    frame["tool"] = pd.Categorical(frame["tool"], TOOLS, ordered=True)
    return frame.sort_values(["task", "dataset", "tool"]).reset_index(drop=True)


def plot_color(task: str, tool: str, theme: Theme) -> str:
    return theme.colors[task][tool]


def row_geometry() -> tuple[dict[tuple[str, str], float], list[float]]:
    positions: dict[tuple[str, str], float] = {}
    boundaries: list[float] = []
    y = 8.0
    for task_i, task in enumerate(TASKS):
        for dataset in DATASETS:
            positions[(task, dataset)] = y
            y -= 1.0
        if task_i < len(TASKS) - 1:
            next_top = y - 0.55
            boundaries.append((positions[(task, DATASETS[-1])] + next_top) / 2)
            y = next_top
    return positions, boundaries


def clean_axis(ax: plt.Axes, theme: Theme, grid: bool = True) -> None:
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(theme.grid)
    ax.tick_params(axis="both", length=0, labelsize=8)
    if grid:
        ax.grid(axis="x", color=theme.grid, linewidth=0.7, linestyle=(0, (2, 4)))
        ax.set_axisbelow(True)


def draw_points(ax: plt.Axes, subset: pd.DataFrame, metric: str, y: float, theme: Theme, spread: float = 0.28) -> None:
    task = str(subset.iloc[0]["task"])
    ordered = [tool for tool in TOOLS if tool in set(subset["tool"].astype(str))]
    offsets = np.linspace(spread, -spread, max(len(ordered), 1))
    for offset, tool in zip(offsets, ordered, strict=True):
        row = subset[subset["tool"].astype(str) == tool].iloc[0]
        value = float(row[metric])
        error = float(row[f"{metric}_std"])
        is_zfasta = tool.startswith("z-fasta")
        secondary = row["comparison"] != "complete"
        color = plot_color(task, tool, theme)
        ax.errorbar(
            value, y + offset, xerr=error if error > 0 else None,
            marker=MARKERS[tool], markersize=7.5 if is_zfasta else 5.5,
            markerfacecolor=theme.background if secondary else color,
            markeredgecolor=theme.ink if is_zfasta else color, markeredgewidth=1.0,
            color=color, ecolor=mcolors.to_rgba(color, 0.55), elinewidth=1,
            capsize=1.5, linewidth=0, zorder=4 if is_zfasta else 3,
        )


def tool_legend(
    fig: plt.Figure,
    theme: Theme,
    y: float = 0.02,
    x: float = 0.5,
    loc: str = "lower center",
    ncol: int = 9,
    fontsize: float = 8,
    versions: dict[str, str] | None = None,
) -> None:
    specs = [
        ("z-fasta .zfi", "z-fasta .zfi", "GET", False),
        ("z-fasta .fai", "z-fasta .fai", "INDEX", False),
        ("noodles", "noodles", "INDEX", False),
        ("rust-bio", "rust-bio", "INDEX", False),
        ("samtools", "samtools", "INDEX", False),
        ("seqkit", "SeqKit faidx", "INDEX", False),
        ("seqkit", "SeqKit partial", "STATS", True),
        ("seqtk", "seqtk reference", "GET", True),
        ("fastahack", "fastahack", "INDEX", False),
        ("pyfaidx", "pyfaidx", "INDEX", False),
    ]
    handles = []
    for tool, label, task, secondary in specs:
        color = plot_color(task, tool, theme)
        display = f"{label} {versions[tool]}" if versions is not None else label
        handles.append(Line2D(
            [0], [0], marker=MARKERS[tool], color=color if secondary else "none",
            markerfacecolor=theme.background if secondary else color, markeredgecolor=color,
            linestyle="--" if secondary else "none", markeredgewidth=1,
            markersize=7, label=display,
        ))
    fig.legend(
        handles=handles, loc=loc, bbox_to_anchor=(x, y), ncol=ncol,
        frameon=False, fontsize=fontsize, handletextpad=0.35, columnspacing=1.0,
    )


def format_time(value: float) -> str:
    return f"{value * 1000:.3g} ms" if value < 0.1 else f"{value:.3g} s"


def format_rss(value: float) -> str:
    return f"{value:,.0f} MB" if value >= 100 else f"{value:.3g} MB"


def format_multiple(value: float) -> str:
    return f"{value:.1f}×" if value < 10 else f"{value:.0f}×"


def save(fig: plt.Figure, stem: str, dpi: int = 150) -> None:
    """Write STEM.png, which the pages show, and STEM.svg, which stays local for a close look."""
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{stem}.svg", metadata={"Creator": stem, "Date": None})
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi)
    plt.close(fig)
    image = Image.open(buffer).convert("RGB").quantize(256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    image.save(OUT / f"{stem}.png", format="png", optimize=True)


def draw_header(fig: plt.Figure, theme: Theme, meta: Provenance) -> None:
    # The logo's box in points from the top left corner.
    x, y, width, height = 51.84, 16.5, 88, 67.1
    page_width, page_height = fig.get_size_inches() * 72
    logo = fig.add_axes((x / page_width, 1 - (y + height) / page_height, width / page_width, height / page_height))
    logo.imshow(Image.open(ROOT / "assets/icon.png"), interpolation="lanczos")
    logo.axis("off")
    fig.text(
        0.145, 0.956, "Speed and memory across real FASTA shapes",
        ha="left", va="top", fontsize=22, fontweight="bold", color=theme.ink,
    )
    fig.text(
        0.145, 0.902,
        "FASTA index construction | 1 kbp positional extraction | complete statistics output",
        ha="left", va="top", fontsize=10.2, color=theme.muted,
    )
    fig.text(
        0.985, 0.952, f"z-fasta v{meta.zfasta_version}",
        ha="right", va="top", fontsize=10.5, fontweight="bold", color=theme.ink,
    )
    fig.text(
        0.985, 0.925, "github.com/eneskemalergin/z-fasta",
        ha="right", va="top", fontsize=7.2, fontweight="bold", color=theme.section,
    )
    fig.text(
        0.985, 0.894, "REAL FASTA BENCHMARK SUMMARY",
        ha="right", va="top", fontsize=7.4, fontweight="bold", color=theme.muted,
    )
    fig.add_artist(plt.Line2D(
        [0.145, 0.985], [0.852, 0.852], transform=fig.transFigure,
        color=theme.grid, linewidth=0.8,
    ))


def draw_footer(fig: plt.Figure, theme: Theme, meta: Provenance, key: tuple[str, str, str, str]) -> None:
    footer_top = 0.135
    for x in (0.415, 0.705):
        fig.add_artist(plt.Line2D(
            [x, x], [0.027, footer_top], transform=fig.transFigure,
            color=theme.grid, linewidth=0.8,
        ))
    fig.text(0.025, 0.116, "HUMAN DATASETS", ha="left", va="center", fontsize=7.0, fontweight="bold", color=theme.section)
    for y, dataset in zip((0.087, 0.060, 0.033), DATASETS, strict=True):
        details = DATASET_DETAILS[dataset].replace("  ·  ", " | ")
        fig.text(
            0.025, y, f"{dataset}  {DATASET_IDENTITIES[dataset]} | {details}",
            ha="left", va="center", fontsize=6.6, color=theme.ink,
        )
    fig.text(0.560, 0.116, key[0], ha="center", va="center", fontsize=7.0, fontweight="bold", color=theme.section)
    fig.text(0.560, 0.087, key[1], ha="center", va="center", fontsize=6.8, fontweight="bold", color=theme.ink)
    fig.text(0.560, 0.060, key[2], ha="center", va="center", fontsize=6.8, fontweight="bold", color=theme.ink)
    fig.text(0.560, 0.033, key[3], ha="center", va="center", fontsize=6.6, color=theme.muted)
    fig.text(0.975, 0.116, "MEASUREMENT", ha="right", va="center", fontsize=7.0, fontweight="bold", color=theme.section)
    fig.text(0.975, 0.087, f"zebrac {meta.zebrac_version} | {meta.samples} samples | {meta.warmups} warmups", ha="right", va="center", fontsize=6.8, fontweight="bold", color=theme.ink)
    fig.text(0.975, 0.060, f"{meta.duration_ms} ms budget | Zig {meta.zig_version}", ha="right", va="center", fontsize=6.8, color=theme.ink)
    fig.text(0.975, 0.033, f"Warm-cache benchmark | {meta.benchmark_date}", ha="right", va="center", fontsize=6.6, color=theme.muted)


def draw_row_labels(labels: plt.Axes, y_map: dict[tuple[str, str], float], theme: Theme) -> None:
    labels.set_xlim(0, 1)
    labels.set_ylim(*Y_LIMITS)
    labels.axis("off")
    for task in TASKS:
        center = np.mean([y_map[(task, dataset)] for dataset in DATASETS])
        labels.text(
            0.08, center, task, rotation=90, ha="center", va="center",
            fontsize=11.5, fontweight="bold", color=theme.section,
        )
        labels.plot(
            [0.19, 0.19], [center - 1.15, center + 1.15],
            color=theme.grid, linewidth=0.8,
        )
        for dataset in DATASETS:
            labels.text(
                0.97, y_map[(task, dataset)], dataset,
                ha="right", va="center", fontsize=9.2,
            )


def main(render, stem: str) -> None:
    data = extract()
    run_meta = provenance()
    peer_versions = tool_versions(run_meta.zfasta_version)
    for theme_name in ("light", "dark"):
        save(render(data, configure(theme_name), run_meta, peer_versions), f"{stem}-{theme_name}")
