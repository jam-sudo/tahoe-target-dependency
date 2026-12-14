from pathlib import Path

import matplotlib
import numpy as np

from inputs import index_rows, read_tsv

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

INK = "#202831"
GRAY = "#536371"
LINE = "#C1CBD1"
RED = "#B81D24"
FIGURES = ("association.png", "repeats.png", "sensitivity.png")


def heading(fig, x, y, letter, label):
    fig.text(x, y, letter, fontsize=11, weight="bold", va="baseline")
    fig.text(x + 0.035, y, label, fontsize=9.5, weight="bold", va="baseline")


def guide(ax, direction="x"):
    ax.set_axisbelow(True)
    ax.grid(axis=direction, color=LINE, lw=0.45, ls=(0, (1.5, 3)))
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=4)
    ax.tick_params(axis="x", length=2.5)
    if direction == "x":
        ax.axvline(0, color=GRAY, lw=0.9)


def key(fig, x, y, first, second):
    marks = [
        Line2D([], [], marker="o", color=RED, ms=5, ls="none"),
        Line2D([], [], marker="D", mfc="white", mec=GRAY, ms=4, mew=0.95, ls="none"),
    ]
    fig.legend(
        marks,
        [first, second],
        loc="center left",
        bbox_to_anchor=(x, y),
        ncols=2,
        frameon=False,
        handletextpad=0.3,
        columnspacing=1.6,
        borderaxespad=0,
    )


def paired(ax, labels, primary, reference, limits, ticks, xlabel):
    y = np.arange(len(labels))
    guide(ax)
    ax.set(yticks=y, yticklabels=labels, ylim=(len(y) - 0.5, -0.5), xlim=limits, xticks=ticks, xlabel=xlabel)
    ax.grid(axis="y", color="#ECF0F2", linewidth=0.5)
    ax.hlines(y, primary, reference, color="#95A3AD", lw=1.1)
    ax.scatter(reference, y + 0.07, marker="D", facecolor="white", edgecolor=GRAY, lw=0.95, s=15, zorder=3)
    ax.scatter(primary, y - 0.07, color=RED, edgecolor="white", lw=0.45, s=22, zorder=4)


def permutation_histogram(values: np.ndarray, bins: int = 32) -> tuple[np.ndarray, np.ndarray]:
    # Round only for display so floating-point noise cannot split rank ties at a bin edge.
    edges = np.histogram_bin_edges(values, bins=bins).round(12)
    return np.histogram(values.round(12), bins=edges)


def association(folder):
    rho = {
        m: {r["drug"]: float(r["rho"]) for r in read_tsv(folder / f"drug_rho_{m}.tsv") if r["rho"]}
        for m in ("L", "R")
    }
    drugs = sorted(rho["L"], key=lambda drug: rho["L"][drug], reverse=True)
    null = np.array([float(r["median_rho"]) for r in read_tsv(folder / "null_L.tsv")])
    summary = index_rows(read_tsv(folder / "summary.tsv"), "metric")["L"]
    observed = float(summary["median_rho"])
    fig = plt.figure(figsize=(7.6, 5.45))
    heading(fig, 0.019, 0.938, "a", "Target dependency and response")
    key(fig, 0.042, 0.883, "L  ·  primary", "R  ·  sensitivity")
    ax = fig.add_axes((0.219, 0.108, 0.284, 0.736))
    x = [rho["L"][d] for d in drugs]
    y = [rho["R"].get(d, np.nan) for d in drugs]
    limit = max(0.4, np.ceil(5 * np.nanmax(np.abs(x + y))) / 5)
    paired(ax, drugs, x, y, (-limit, limit), np.linspace(-limit, limit, 5), "Within-drug Spearman ρ")
    fig.add_artist(Line2D([0.54, 0.54], [0.066, 0.954], color=LINE, lw=0.65, transform=fig.transFigure))

    heading(fig, 0.575, 0.938, "b", "Within-lineage permutations")
    fig.text(
        0.61,
        0.876,
        f"L   ·   {len(null):,} permutations   ·   one-sided $P$ = {float(summary['one_sided_p']):.3f}",
        color=GRAY,
    )
    dist = fig.add_axes((0.643, 0.61, 0.324, 0.213))
    guide(dist, "y")
    counts, edges = permutation_histogram(null)
    dist.bar(
        edges[:-1], counts, width=np.diff(edges), align="edge", color="#A9B8C2", edgecolor="white", lw=0.3
    )
    dist.axvline(observed, lw=1.45, color=RED)
    dist.text(
        observed + 0.006,
        0.89,
        f"{observed:.3f}",
        transform=dist.get_xaxis_transform(),
        color=RED,
        weight="bold",
    )
    dist.set(xlabel="Median ρ under the null", ylabel="Count")

    heading(fig, 0.575, 0.438, "c", "Resampling uncertainty")
    fig.text(0.61, 0.382, "L   ·   central 95% of bootstrap estimates", color=GRAY)
    interval = fig.add_axes((0.675, 0.108, 0.292, 0.227))
    guide(interval)
    rows = {r["unit"]: r for r in read_tsv(folder / "uncertainty.tsv") if r["metric"] == "L"}
    groups = {"targets": "Targets", "models": "Cell lines", "crossed": "Both"}
    for i, k in enumerate(groups):
        row = rows[k]
        lo, mid, hi = (float(row[f]) for f in ("q025", "median_rho", "q975"))
        color = RED if k == "crossed" else GRAY
        interval.hlines(i, lo, hi, lw=1.35, color=color)
        interval.scatter([lo, hi], [i, i], marker="|", s=25, color=color, lw=1)
        interval.scatter(mid, i, color=color, s=17, zorder=3)
    interval.set(yticks=range(3), yticklabels=groups.values(), ylim=(2.6, -0.6), xlabel="Bootstrap median ρ")
    return fig


def repeats(folder):
    rows = [r for r in read_tsv(folder / "repeat_drugs.tsv") if r["scope"] == "all"]
    rows.sort(key=lambda r: float(r["rho_residual"] or "-inf"), reverse=True)
    fig = plt.figure(figsize=(7.6, 4.75))
    for j, (left, letter, title, main, other, metric) in enumerate(
        (
            (
                0.24,
                "a",
                "Gene expression profiles",
                "pearson",
                "other_pearson",
                "Profile similarity  ·  Pearson r",
            ),
            (0.628, "b", "Cell line rankings", "rho_residual", "rho_L", "Response ranks  ·  Spearman ρ"),
        )
    ):
        heading(fig, left - 0.022, 0.927, letter, title)
        if j == 0:
            key(fig, left - 0.025, 0.865, "Same drug", "Other drugs")
        else:
            key(fig, left - 0.025, 0.865, "Count-adjusted L", "Raw L")
        ax = fig.add_axes((left, 0.13, 0.33, 0.673))
        names = [r["drug"] if j == 0 else "" for r in rows]
        x = [float(r[main] or "nan") for r in rows]
        y = [float(r[other] or "nan") for r in rows]
        paired(ax, names, x, y, (-1, 1), [-1, -0.5, 0, 0.5, 1], metric)
    return fig


def sensitivity(folder):
    fig = plt.figure(figsize=(7.6, 3.6))
    heading(fig, 0.02, 0.907, "a", "Omitting one lineage at a time")
    key(fig, 0.04, 0.824, "L  ·  primary", "R  ·  sensitivity")
    rows = {
        (r["metric"], r["level"]): float(r["median_rho"])
        for r in read_tsv(folder / "influence.tsv")
        if r["scope"] == "without_lineage" and r["median_rho"]
    }
    labels = sorted((k for m, k in rows if m == "L"), key=lambda k: rows["L", k], reverse=True)
    ax = fig.add_axes((0.203, 0.163, 0.278, 0.595))
    paired(
        ax,
        labels,
        [rows["L", k] for k in labels],
        [rows.get(("R", k), np.nan) for k in labels],
        (-0.025, 0.11),
        [0, 0.05, 0.1],
        "Median ρ after refitting",
    )

    heading(fig, 0.553, 0.907, "b", "Detection in simulated data")
    power = read_tsv(folder / "power.tsv")
    fig.text(0.59, 0.8, f"L   ·   {int(power[0]['simulations']):,} simulations per signal", color=GRAY)
    curve = fig.add_axes((0.635, 0.163, 0.33, 0.595))
    guide(curve, "y")
    for r in power:
        x, y, lo, hi = (float(r[k]) for k in ("beta", "rate", "mc_low", "mc_high"))
        curve.vlines(x, lo, hi, color=INK, lw=0.9)
        curve.hlines([lo, hi], x - 0.007, x + 0.007, color=INK, lw=0.8)
        curve.scatter(x, y, s=18, color=RED, zorder=3)
    curve.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    curve.set(
        xlim=(-0.025, 0.525),
        ylim=(0, 1.045),
        yticks=[0, 0.25, 0.50, 0.75, 1],
        ylabel="Detection rate",
        xlabel="Added signal β  ·  SD units",
    )
    return fig


def draw(folder):
    style = matplotlib.RcParams(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans"],
            "font.size": 7.7,
            "ytick.labelsize": 7.2,
            "xtick.labelsize": 7.5,
            "axes.labelpad": 5,
            "axes.edgecolor": GRAY,
            "axes.linewidth": 0.65,
            "axes.labelcolor": INK,
            "ytick.color": INK,
            "xtick.color": INK,
            "text.color": INK,
        }
    )
    with plt.rc_context():
        plt.rcdefaults()
        plt.rcParams.update(style)
        for name, render in zip(FIGURES, (association, repeats, sensitivity), strict=True):
            fig = render(folder)
            fig.savefig(folder / name, dpi=600, metadata={"Software": None})
            plt.close(fig)


if __name__ == "__main__":
    draw(Path("results/exploratory"))
