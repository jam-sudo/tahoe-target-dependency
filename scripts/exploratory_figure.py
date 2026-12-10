from pathlib import Path

import matplotlib
import numpy as np

from inputs import read_tsv

matplotlib.use("Agg")
from matplotlib import pyplot as plt


def draw(folder):
    files = {m: read_tsv(folder / f"drug_rho_{m}.tsv") for m in ("L", "R")}
    rho = {m: {row["drug"]: float(row["rho"]) for row in rows if row["rho"]} for m, rows in files.items()}
    path = folder / "association.png"
    if not rho["L"]:
        path.unlink(missing_ok=True)
        return
    drugs = sorted(rho["L"], key=rho["L"].get)
    null = [float(r["median_rho"]) for r in read_tsv(folder / "null_L.tsv")]
    summary = next(r for r in read_tsv(folder / "summary.tsv") if r["metric"] == "L")
    observed = float(summary["median_rho"])
    fig, (ax, dist) = plt.subplots(
        1,
        2,
        figsize=(10, max(4, len(drugs) * 0.24 + 1.3)),
        gridspec_kw={"width_ratios": (1.3, 1)},
        layout="constrained",
    )
    y = np.arange(len(drugs))
    ax.axvline(0, color="#bbbbbb", linewidth=1)
    for j, drug in enumerate(drugs):
        if drug in rho["R"]:
            ax.plot([rho["L"][drug], rho["R"][drug]], [j, j], color="#aab3b9", lw=1)
    ax.scatter([rho["L"][d] for d in drugs], y, label="L2 magnitude (L)", color="#245a78", s=28, zorder=3)
    ax.scatter(
        [rho["R"].get(d, np.nan) for d in drugs],
        y,
        label="SE-corrected (R)",
        marker="x",
        color="#b65132",
        s=28,
        zorder=4,
    )
    ax.set(yticks=y, yticklabels=drugs, xlim=(-1, 1), xlabel="Within-drug Spearman correlation")
    ax.tick_params(axis="y", labelsize=8)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1), ncol=2, fontsize=8)
    dist.hist(null, bins=35, color="#9ab8c5")
    dist.axvline(observed, color="#245a78", linewidth=2, label=f"Observed median = {observed:.3f}")
    dist.set(xlabel="Median correlation after shuffling within lineage", ylabel="Permutations")
    dist.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.06), fontsize=9)
    for panel in (ax, dist):
        panel.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    draw(Path("results/exploratory"))
