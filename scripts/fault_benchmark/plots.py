"""One question per single-column figure. Split long grids at the same font size."""

import math
import statistics
from itertools import islice
from textwrap import wrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import theme_nature as tn

BLUE = "#006F94"
WARM = "#F4D3B9"


def save(fig, base):
    base.parent.mkdir(exist_ok=True, parents=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(base.with_suffix("." + ext))
    plt.close(fig)
    return base


def figure(height_mm):
    return plt.figure(figsize=(tn.WIDTH_MM / 25.4, height_mm / 25.4))


def chunks(values, size):
    values = iter(values)
    while part := list(islice(values, size)):
        yield part


def matrix(base, title, corner, rows, columns, cells, *, continuous=False):
    """Cells map (row label, column label) to observations from one condition."""
    longest = max(len(str(len(samples))) for samples in cells.values())
    # Reserve enough space for the largest count or mean ± SE.
    per_page = 3 if continuous else max(1, min(5, 54 // (6 + 3 * longest)))
    if len(columns) == 4 and per_page == 3:
        per_page = 2
    page = 0
    for row_page in chunks(rows, 10):
        for col_page in chunks(columns, per_page):
            if not any((r, c) in cells for r in row_page for c in col_page):
                continue
            page += 1
            name = base if page == 1 else base.with_name(f"{base.name}-{page}")
            yield draw_matrix(
                name, title, corner, cells, row_page, col_page, continuous
            )


def draw_matrix(base, title, corner, cells, rows, columns, continuous):
    labels = ["\n".join(wrap(row, width=21)) for row in rows]
    heights = [6.8 + label.count("\n") * 3 for label in labels]
    height = 20 + sum(heights)
    fig = figure(height)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, tn.WIDTH_MM), ylim=(height, 0))
    ax.set_axis_off()
    left = 32 if max(map(len, rows)) > 13 else 22
    width = (tn.WIDTH_MM - left - 1) / len(columns)
    ax.text(1, 3.2, title, weight="bold", va="center")
    ax.text(1, 9, corner, va="center")
    for i, col in enumerate(columns):
        ax.text(left + (i + 0.5) * width, 9, col, ha="center", va="center")
    ax.hlines([6, 11.5, height - 7], 1, tn.WIDTH_MM - 1, color="black", lw=0.5)
    y = 12.2
    for row, label, h in zip(rows, labels, heights):
        ax.text(1, y + h / 2, label, va="center")
        for i, col in enumerate(columns):
            x = left + i * width
            samples = cells.get((row, col))
            text = "–"
            if samples:
                mean = statistics.mean(samples)
                color = WARM if mean == 0 else plt.cm.Blues(0.05 + 0.36 * mean)
                ax.add_patch(
                    Rectangle(
                        (x + 0.3, y + 0.3),
                        width - 0.6,
                        h - 0.6,
                        facecolor=color,
                        edgecolor="none",
                    )
                )
                text = f"{sum(samples)}/{len(samples)}"
                if continuous:
                    text = f"{mean * 100:.1f}"
                    if len(samples) > 1:
                        se = statistics.stdev(samples) / math.sqrt(len(samples))
                        text += f" ± {se * 100:.1f}"
            ax.text(x + width / 2, y + h / 2, text, va="center", ha="center")
        y += h
    note = "Mean ± SE (%)" if continuous else "Successes / trials"
    sizes = {len(cells[r, c]) for r in rows for c in columns if (r, c) in cells}
    if continuous and len(sizes) == 1:
        n = next(iter(sizes))
        note = f"Mean ± SE (%), n = {n}" if n > 1 else "Observed value (%), n = 1"
    if any((r, c) not in cells for r in rows for c in columns):
        note += "    /    –  No damage trial"
    ax.text(1, height - 3.5, note, va="center")
    return save(fig, base)


def failed_streams(base, counts):
    """Count failed processes by the fraction of correct records they emitted."""
    fig = figure(42)
    ax = fig.add_axes([0.25, 0.28, 0.70, 0.54])
    fig.text(
        0.015,
        0.91,
        f"Correct reads emitted by failed unpacks (n = {sum(counts):,})",
        weight="bold",
        va="center",
    )
    rates = [100 * n / sum(counts) for n in counts]
    ax.barh(range(3), rates, color=BLUE, height=0.55)
    for i, (n, rate) in enumerate(zip(counts, rates)):
        ax.text(
            rate + 1.8 if rate < 64 else rate - 1.8,
            i,
            f"{n:,} ({rate:.1f}%)",
            va="center",
            ha="left" if rate < 64 else "right",
            color="black" if rate < 64 else "white",
        )
    ax.set_yticks(range(3), ["None", "Some", "All"])
    ax.set(xlim=(0, 100), xticks=range(0, 101, 25), xlabel="Failed unpacks (%)")
    ax.invert_yaxis()
    return save(fig, base)


def cost(base, condition, settings):
    """Categorical rows retain each measured cost, including equal rounded costs."""
    height = 22 + 7 * len(settings)
    fig = figure(height)
    ax = fig.add_axes([0.36, 11 / height, 0.49, 7 * len(settings) / height])
    fig.text(
        0.015,
        1 - 3 / height,
        f"Complete FASTQ recovery  ·  {condition}",
        va="center",
        weight="bold",
    )
    fig.text(0.015, 1 - 8 / height, "Parity  /  extra storage", va="center")
    fig.text(0.985, 1 - 8 / height, "Restored", ha="right", va="center")
    labels = []
    for i, (p, overhead, values) in enumerate(settings):
        label = f"p = {p}" if p else "Off"
        labels.append(f"{label}    +{overhead:.2%}")
        mean = statistics.mean(values)
        se = statistics.stdev(values) / math.sqrt(len(values)) if len(values) > 1 else 0
        ax.errorbar(
            mean * 100,
            i,
            xerr=se * 100 if se else None,
            color=BLUE,
            fmt="o",
            markersize=4,
            capsize=2,
            lw=0.7,
        )
        ax.text(
            1.27,
            i,
            f"{sum(values)}/{len(values)}",
            va="center",
            ha="right",
            transform=ax.get_yaxis_transform(),
        )
    ax.set_yticks(range(len(labels)), labels)
    ax.set(
        ylim=(len(labels) - 0.5, -0.5),
        xlim=(-5, 105),
        xticks=range(0, 101, 25),
        xlabel="Recovery (%, mean ± SE)"
        if any(len(v) > 1 for _, _, v in settings)
        else "Recovery (%)",
    )
    return save(fig, base)
