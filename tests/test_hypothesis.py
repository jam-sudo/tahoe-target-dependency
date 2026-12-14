import os
import subprocess
import sys
from itertools import permutations
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import spearmanr

from fixtures.synthetic import write_fixture
from hypothesis import dose_comparison, hypothesis_test, primary_pairs
from inputs import read_tsv, write_tsv


def test_exact_test_shares_each_shuffle_across_drugs():
    x = np.arange(4, dtype=float)
    pairs = [("A", "T", np.arange(4), x), ("B", "T", np.arange(4), x)]
    result, null = hypothesis_test(pairs, {"T": x}, ["L"] * 4)
    expected = [spearmanr(p, x).statistic for p in permutations(x)]
    np.testing.assert_allclose(null, expected, atol=1e-12)
    assert (result["permutation"], result["valid"], result["p"]) == ("exact", 24, 1 / 24)
    y = np.array([4.0, 2.0, 1.0, 3.0])
    result, null = hypothesis_test([pairs[0], ("B", "T", np.arange(4), y)], {"T": x}, ["L"] * 4)
    expected = [np.median([spearmanr(p, x).statistic, spearmanr(p, y).statistic]) for p in permutations(x)]
    np.testing.assert_allclose(null, expected, atol=1e-12)


def test_masks_ties_and_common_model_sample():
    drugs = [dict(drug="A", parent_chembl_id="P", entrez="1")]
    y = dict(enumerate(np.arange(20, dtype=float)))
    values = {("A", 0.5): y}
    scores = {"1": np.arange(21, dtype=float)}
    pairs, rows = primary_pairs(drugs, values, scores)
    assert len(pairs) == 1 and rows[0][-2] == pytest.approx(1)
    d, summary = dose_comparison(pairs, scores, values)
    assert d[0][-1] == "insufficient_common_models" and all(r[-1] == "no_common_drugs" for r in summary)
    assert primary_pairs(drugs, {("A", 0.5): {k: 0 for k in y}}, scores)[1][0][-1] == "constant_response"
    assert primary_pairs(drugs, {("A", 0.5): {0: 3}}, scores)[1][0][-1] == "insufficient_models"
    assert (
        primary_pairs(drugs, values, {"1": np.array([0] * 20 + [1])})[1][0][-1]
        == "possible_constant_dependency"
    )


def test_registered_pipeline_and_two_independent_stopping_rules(tmp_path):
    root = Path(__file__).resolve().parents[1]
    write_fixture(tmp_path)
    for f in ("scripts", "Makefile", "uv.lock", "pyproject.toml"):
        (tmp_path / f).symlink_to(root / f)
    env = dict(os.environ, UV_PROJECT_ENVIRONMENT=str(Path(sys.executable).parents[1]))

    def run():
        subprocess.run(["make", "report"], cwd=tmp_path, env=env, check=True, capture_output=True)
        return read_tsv(tmp_path / "results/tables/h1.tsv")[0]

    r = run()
    assert r["status"] == "supported" and float(r["T"]) == pytest.approx(1) and float(r["p"]) == 0.0001
    figures = tmp_path / "results/figures"
    assert all(
        (figures / name).read_bytes().startswith(b"\x89PNG") for name in ("hypothesis.png", "example.png")
    )
    assert "H1 supported" in (tmp_path / "README.md").read_text()
    tables = tmp_path / "results/tables"
    rho = [float(row["rho"]) for row in read_tsv(tables / "drug_rho.tsv")]
    null = [float(row["T"]) for row in read_tsv(tables / "h1_null.tsv")]
    assert len(rho) == 30 and np.median(rho) == pytest.approx(float(r["T"]))
    assert (1 + sum(v >= float(r["T"]) - 1e-12 for v in null)) / (len(null) + 1) == float(r["p"])
    assert all(float(d["median_rho"]) == pytest.approx(1) for d in read_tsv(tables / "dose_summary.tsv"))
    assert {d["drug"] for d in read_tsv(tmp_path / "data/derived/profiles/example_xy.tsv")} == {"D01"}

    path = tmp_path / "config/drug_targets.tsv"
    drugs = read_tsv(path)

    def save():
        write_tsv(path, drugs[0].keys(), [r.values() for r in drugs])

    for row in drugs:
        row["moa_fine"] = "one"
    save()
    r = run()
    assert (
        r["first_unmet_stage"] == "positive_control"
        and r["p"] == ""
        and read_tsv(tables / "h1_null.tsv") == []
    )
    assert not list(figures.glob("*.png"))
    assert "H1 on hold" in (tmp_path / "README.md").read_text()
    drugs[-1]["decision"] = "excluded"
    save()
    r = run()
    assert r["first_unmet_stage"] == "cohort" and r["cohort_parents"] == "29" and r["T"] == ""


def test_interleaved_lineages_preserve_singletons_and_rerank_observed_mask():
    x = np.array([1.0, 2.0, 3.0, 2.0, 5.0, 0.0])
    mask = np.array([0, 1, 2, 4])
    y = np.array([4.0, 3.0, 2.0, 1.0])
    _, null = hypothesis_test([("A", "T", mask, y)], {"T": x}, ["Z", "A", "Z", "A", "Z", "S"])
    expected = []
    for a in permutations([1, 3]):
        for z in permutations([0, 2, 4]):
            idx = np.arange(6)
            idx[[1, 3]] = a
            idx[[0, 2, 4]] = z
            expected.append(spearmanr(x[idx[mask]], y).statistic)
    np.testing.assert_allclose(null, expected, atol=1e-12)
