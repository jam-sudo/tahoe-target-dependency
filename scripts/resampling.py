from collections import defaultdict
from collections.abc import Iterator, Sequence
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.stats import binomtest, rankdata

from associations import dependencies
from hypothesis import DrugResponse, Scores, ranked_unit
from inputs import index_rows, read_tsv, write_tsv
from permutations import random_orders

BETAS = (0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50)


def observed_pairs(folder, metric, models, eligible, scores):
    points = read_tsv(folder / f"points_{metric}.tsv")
    targets = {drug: row["entrez"] for drug, row in index_rows(eligible, "drug").items()}
    indices = {model: i for i, model in enumerate(models)}
    by_drug = defaultdict(dict)
    for (drug, model), row in index_rows(points, "drug", "model").items():
        i = indices[model]
        if not np.isclose(scores[targets[drug]][i], float(row["dependency"]), atol=1e-12, rtol=0):
            raise ValueError(f"Dependency score mismatch: {drug}, {model}")
        by_drug[drug][i] = float(row["adjusted_response"])
    pairs = []
    for drug, values in sorted(by_drug.items()):
        mask = np.array(sorted(values))
        y = np.array([values[i] for i in mask])
        if len(y) < 20 or not np.isfinite(y).all() or np.ptp(y) == 0:
            raise ValueError(f"Invalid observation count or adjusted response: {drug}")
        pairs.append((drug, targets[drug], mask, y))
    return pairs


def resampled_correlations(x, mask, y, draws):
    observed = np.full(len(x), np.nan)
    observed[mask] = y
    response = observed[draws]
    keep = np.isfinite(response)
    n = keep.sum(axis=1)

    def centered(values):
        ranks = rankdata(np.where(keep, values, np.inf), axis=1)
        return np.where(keep, ranks - (n[:, None] + 1) / 2, 0)

    a, b = centered(x[draws]), centered(response)
    scale = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    return np.divide((a * b).sum(axis=1), scale, out=np.full(len(n), np.nan), where=(n >= 20) & (scale > 0))


def weighted_medians(values, weights):
    order = np.argsort(values, axis=1)
    counts = np.cumsum(np.take_along_axis(weights, order, axis=1), axis=1)
    total = counts[:, -1]
    middle = np.stack([(total - 1) // 2, total // 2], axis=1)
    positions = (counts[:, :, None] <= middle[:, None, :]).sum(axis=1)
    sorted_values = np.take_along_axis(values, order, axis=1)
    result = np.take_along_axis(sorted_values, positions, axis=1).mean(axis=1)
    result[np.any((weights > 0) & ~np.isfinite(values), axis=1)] = np.nan
    return result


def bootstrap(
    pairs: list[DrugResponse], scores: Scores, lineages: NDArray[np.str_], size: int = 10000
) -> dict[str, NDArray[np.float64]]:
    """Resample targets as clusters and share within-lineage model draws across drugs."""
    rng = np.random.Generator(np.random.PCG64(20261213))
    targets, membership = np.unique([p[1] for p in pairs], return_inverse=True)
    sampled = rng.integers(len(targets), size=(size, len(targets)))
    weights = np.stack([(sampled == i).sum(axis=1) for i in range(len(targets))], axis=1)[:, membership]
    active = np.unique(np.concatenate([mask for _, _, mask, _ in pairs]))
    blocks = [active[lineages[active] == k] for k in sorted(set(lineages[active]))]
    draws = np.concatenate([rng.choice(b, (size, len(b))) for b in blocks], axis=1)
    original = np.array([ranked_unit(scores[e][mask]) @ ranked_unit(y) for _, e, mask, y in pairs])
    resampled = np.stack(
        [resampled_correlations(scores[e], mask, y, draws) for _, e, mask, y in pairs], axis=1
    )
    return {
        "targets": weighted_medians(np.broadcast_to(original, weights.shape), weights),
        "models": np.median(resampled, axis=1),
        "crossed": weighted_medians(resampled, weights),
    }


def standardize(x):
    sd = np.std(x, axis=-1, keepdims=True)
    if np.any(sd == 0):
        raise ValueError("Simulated signal or response has zero variance")
    return (x - np.mean(x, axis=-1, keepdims=True)) / sd


def tail_counts(null_ranks, response_ranks, observed):
    hits = []
    for start in range(0, len(observed), 64):
        batch = slice(start, start + 64)
        threshold = observed[batch, None] - 1e-12
        products = (y[batch] @ x.T for x, y in zip(null_ranks, response_ranks, strict=True))
        if len(null_ranks) % 2:
            # For an odd number of drugs, the median reaches the threshold iff a majority do.
            above = sum((r >= threshold).astype(np.int16) for r in products)
            extreme = above > len(null_ranks) // 2
        else:
            extreme = np.median(np.stack(list(products)), axis=0) >= threshold
        hits.extend(extreme.sum(axis=1))
    return np.array(hits)


def simulate(
    pairs: list[DrugResponse],
    scores: Scores,
    lineages: NDArray[np.str_],
    size: int = 2000,
    permutations: int = 9999,
    betas: Sequence[float] = BETAS,
) -> Iterator[tuple[float, np.ndarray, np.ndarray, np.ndarray]]:
    """Inject a common standardized effect after adjustment and reuse the same null draws."""
    ids = np.arange(len(lineages))
    assignments = np.stack(list(random_orders(ids, lineages, size, 20261214)))
    reference = np.stack(list(random_orders(ids, lineages, permutations, 20261215)))
    effects, null_ranks = [], []
    for _, gene, mask, y in pairs:
        x = scores[gene]
        shuffled = x[assignments[:, mask]]
        within = shuffled.copy()
        for label in sorted(set(lineages[mask])):
            group = lineages[mask] == label
            within[:, group] -= shuffled[:, group].mean(axis=1, keepdims=True)
        effects.append((ranked_unit(shuffled), standardize(within), standardize(y)))
        null_ranks.append(ranked_unit(x[reference[:, mask]]))
    for beta in betas:
        response = [ranked_unit(y + beta * signal) for _, signal, y in effects]
        rho = [(x * y).sum(axis=1) for (x, _, _), y in zip(effects, response, strict=True)]
        observed = np.median(rho, axis=0)
        hits = tail_counts(null_ranks, response, observed)
        p = (1 + hits) / (1 + permutations)
        yield beta, observed, hits, (observed > 0) & (p <= 0.05)


def estimate(folder: Path) -> None:
    panel = sorted(read_tsv("config/panel.tsv"), key=lambda r: r["model_id"])
    models = list(index_rows(panel, "model_id"))
    lineages = np.array([r["lineage"] for r in panel])
    eligible = [d for d in read_tsv("config/drug_targets.tsv") if d["decision"] == "eligible"]
    scores = dependencies(folder, models, eligible)
    intervals, power, simulations = [], [], []
    for metric in ("L", "R"):
        pairs = observed_pairs(folder, metric, models, eligible, scores)
        if not pairs:
            continue
        for unit, draws in bootstrap(pairs, scores, lineages).items():
            valid = draws[np.isfinite(draws)]
            quantiles = np.quantile(valid, [0.025, 0.5, 0.975]) if len(valid) else [None] * 3
            intervals.append((metric, unit, len(draws), len(valid), *quantiles))
        if metric == "L":
            for beta, obs, hits, detected in simulate(pairs, scores, lineages):
                n, count = len(obs), int(detected.sum())
                ci = binomtest(count, n).proportion_ci(method="wilson")
                power.append(
                    (beta, n, 9999, *np.quantile(obs, [0.025, 0.5, 0.975]), count, count / n, ci.low, ci.high)
                )
                simulations.extend(
                    (beta, i, t, b, int(ok))
                    for i, (t, b, ok) in enumerate(zip(obs, hits, detected, strict=True), 1)
                )
    write_tsv(
        folder / "uncertainty.tsv",
        ("metric", "unit", "attempted", "valid", "q025", "median_rho", "q975"),
        intervals,
    )
    write_tsv(
        folder / "power.tsv",
        (
            "beta",
            "simulations",
            "permutations",
            "q025",
            "median_rho",
            "q975",
            "detected",
            "rate",
            "mc_low",
            "mc_high",
        ),
        power,
    )
    write_tsv(
        folder / "power_draws.tsv", ("beta", "draw", "median_rho", "exceedances", "detected"), simulations
    )


if __name__ == "__main__":
    estimate(Path("results/exploratory"))
