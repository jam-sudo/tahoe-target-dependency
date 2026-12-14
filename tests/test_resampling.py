import numpy as np
import pytest
from scipy.stats import spearmanr

from resampling import bootstrap, resampled_correlations, simulate, weighted_medians


def test_masked_bootstrap_reranks_duplicates_and_checks_observation_count():
    x = np.arange(22, dtype=float)
    mask = np.arange(1, 22)
    y = (mask % 5).astype(float)
    draws = np.array([np.arange(22), np.arange(22) % 12, [0] * 3 + list(range(1, 20)), [1] * 22])
    values = resampled_correlations(x, mask, y, draws)
    for i in (0, 1):
        take = draws[i][draws[i] != 0]
        assert values[i] == pytest.approx(spearmanr(x[take], y[take - 1]).statistic)
    assert np.isnan(values[2:]).all()


def test_weighted_median_excludes_only_selected_missing_data():
    values = np.array([[0.2, -0.1, 0.8, np.nan]] * 4)
    weights = np.array([[1, 1, 0, 0], [2, 0, 3, 0], [0, 1, 0, 1], [0, 2, 1, 0]])
    result = weighted_medians(values, weights)
    expected = [np.median(np.repeat(row, w)) for row, w in zip(values, weights, strict=True)]
    np.testing.assert_allclose(result, expected, equal_nan=True)


def test_cluster_bootstrap_keeps_drugs_with_the_same_target_together():
    mask = np.arange(25)
    x = mask.astype(float)
    pairs = [("A", "1", mask, x), ("B", "1", mask, -x), ("C", "2", mask, x)]
    result = bootstrap(pairs, {"1": x, "2": x}, np.array(["L"] * 24 + ["S"]), size=200)
    np.testing.assert_allclose(result["models"], 1)
    assert set(np.round(result["targets"], 6)) == {0, 1}
    np.testing.assert_allclose(result["targets"], result["crossed"], atol=1e-12)


@pytest.mark.parametrize("n_drugs", [2, 3])
def test_simulated_power_matches_explicit_permutations(n_drugs):
    lineages = np.array(["b", "a", "b", "a", "b", "s", "a"])
    scores = {
        "X": np.array([0.1, -0.2, 0.3, 0.6, 0.4, -0.4, 0.8]),
        "Z": np.array([7.0, 2.0, 1.0, 6.0, 8.0, 3.0, 4.0]),
    }
    pairs = [
        ("A", "X", np.arange(7), np.arange(7.0)),
        ("B", "X", np.array([0, 2, 3, 4, 6]), np.array([0.2, 0.1, 0.3, 0.6, 0.6])),
        ("C", "Z", np.arange(6), np.arange(6.0)[::-1]),
    ][:n_drugs]

    def shuffles(seed, n):
        rng = np.random.default_rng(seed)
        for _ in range(n):
            idx = np.arange(7)
            for group in ([1, 3, 6], [0, 2, 4], [5]):
                idx[group] = rng.permutation(group)
            yield idx

    result = list(simulate(pairs, scores, lineages, size=4, permutations=31, betas=[0, 0.2]))
    for beta, observed, hits, detected in result:
        for i, assignment in enumerate(shuffles(20261214, 4)):
            observed_rho, null = [], []
            for _, gene, mask, y in pairs:
                x = scores[gene]
                values = x[assignment[mask]]
                w = [v - values[lineages[mask] == group].mean() for v, group in zip(values, lineages[mask])]
                response = (y - y.mean()) / y.std() + beta * np.array(w) / np.std(w)
                observed_rho.append(spearmanr(values, response).statistic)
                null.append([spearmanr(x[p[mask]], response).statistic for p in shuffles(20261215, 31)])
            t = np.median(observed_rho)
            count = np.sum(np.median(null, axis=0) >= t - 1e-12)
            assert observed[i] == pytest.approx(t)
            assert hits[i] == count
            assert detected[i] == (t > 0 and (count + 1) / 32 <= 0.05)
