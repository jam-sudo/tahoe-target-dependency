import numpy as np
import pytest
from scipy.stats import spearmanr

from controls import control_breakdown
from inputs import index_rows, read_tsv, write_tsv
from repeatability import comparisons, plate_summary, repeat_scores, summarize_repeats
from responses import adjust_responses, cell_residuals
from sensitivity import adjustment_check, influence


def plate(drug, n, status="selected"):
    return dict(drug=drug, plate=str(n), dose_um="0.5", n_wells="1", decision=status)


def test_repeat_matches_exact_treatment_and_weights_other_parents_once():
    rows = [plate("A", 2), plate("A", 8, "higher_plate"), plate("A", 13, "higher_plate")]
    assert comparisons(rows) == [("A", 2, 8), ("A", 2, 13)]
    with pytest.raises(ValueError, match="duplicate"):
        comparisons(rows + [rows[0]])
    x = np.array([-1, 0, 1])
    parents = dict(A="P", B="P", C="Q", D="Q", E="")
    profiles = {
        ("A", 2, "M"): x,
        ("A", 8, "M"): -x,
        ("A", 13, "M"): x * 0,
        ("B", 8, "M"): x,
        ("C", 8, "M"): x,
        ("D", 8, "M"): -x,
        ("E", 8, "M"): -x,
    }
    scores = list(repeat_scores(comparisons(rows), ["M", "N"], profiles, parents))
    assert scores[0][4:] == pytest.approx((-1, -0.5, 2))
    assert all(r[4:] == (None, None, 0) for r in scores[1:])


def test_plate_summary_separates_rank_order_from_profile_direction():
    group = [
        dict(
            decision_a="complete",
            decision_b="complete",
            pearson="-1",
            other_pearson="0",
            L_a=str(i),
            L_b=str(i + 3),
            trt_a=50,
            trt_b=50,
            ctrl_a=60,
            ctrl_b=70,
        )
        for i in range(20)
    ]
    est = plate_summary(group)
    assert (est["matched"], est["valid"], est["paired"]) == (20, 20, 20)
    assert (est["pearson"], est["excess"], est["rho_L"], est["rho_residual"]) == pytest.approx((-1, -1, 1, 1))
    group[0]["decision_b"] = "low_cell_counts"
    assert plate_summary(group)["rho_L"] is None
    assert plate_summary(group)["pearson"] is None


def test_three_plates_count_the_treatment_once_and_missing_is_not_zero(tmp_path):
    rows = [
        plate("A", 2),
        plate("A", 8, "higher_plate"),
        plate("A", 13, "higher_plate"),
        plate("B", 8),
        plate("B", 13, "higher_plate"),
    ]
    models = [f"M{i}" for i in range(20)]
    records = [
        (d, a, b, m, "complete", "complete", int(b == 13), 0, 50, 80, i, 55, 90, i)
        for d, a, b in comparisons(rows)
        for i, m in enumerate(models)
    ]
    path = tmp_path / "inputs/repeat_pairs.tsv"
    cols = (
        "drug",
        "plate_a",
        "plate_b",
        "model",
        "decision_a",
        "decision_b",
        "pearson",
        "other_pearson",
        "trt_a",
        "ctrl_a",
        "L_a",
        "trt_b",
        "ctrl_b",
        "L_b",
    )
    write_tsv(path, cols, records)
    summarize_repeats(tmp_path, rows, models, {"B"})
    all_rows, no13, tested = read_tsv(tmp_path / "repeat_qc.tsv")
    assert (all_rows["drugs"], all_rows["valid_pairs"], float(all_rows["median_pearson"])) == (
        "2",
        "60",
        0.75,
    )
    assert float(no13["median_pearson"]) == 0
    assert float(tested["median_pearson"]) == 1
    write_tsv(path, cols, records[1:])
    with pytest.raises(ValueError, match="mismatch"):
        summarize_repeats(tmp_path, rows, models, {"B"})


def test_control_breakdown_removes_every_edge_touching_a_class_or_plate():
    pairs = [
        ("A", "B", 21, 0.8),
        ("A", "C", 22, 0.2),
        ("B", "D", 23, 0.6),
        ("C", "D", 24, -0.2),
        ("C", "E", 25, 0.3),
    ]
    plates = dict(A=2, B=5, C=5, D=8, E=8)
    labels = dict(A="a", B="a", C="b", D="b", E="c")
    rows = list(control_breakdown(pairs, plates, labels))
    result = {(k, name): v for k, name, *v, _ in rows}
    status = {(k, name): state for k, name, *_, state in rows}
    assert status["all", "all"] == "computed"
    assert status["moa", "c"] == "no_same_pairs"
    assert status["without_plate", 5] == "no_pairs"
    assert result["all", "all"] == pytest.approx([2, 3, 0.3, 0.3, 0])
    assert result["moa", "a"] == pytest.approx([1, 2, 0.8, 0.4, 0.4])
    assert result["without_moa", "a"] == pytest.approx([1, 1, -0.2, 0.3, -0.5])
    assert result["without_plate", 5] == [0, 0, None, None, None]
    assert result["plate_pair", "2-5"] == pytest.approx([1, 1, 0.8, 0.2, 0.6])


def test_adjustment_uses_the_specified_covariates_and_same_observations():
    models = [f"M{i}" for i in range(21)]
    parents = {f"D{i}": f"P{i}" for i in range(22)}
    responses = [
        dict(drug=d, dose=0.5, model=m, L=(i + 1) * (j + 2), trt=50 + i, ctrl=90 + i % 2)
        for j, d in enumerate(parents)
        for i, m in enumerate(models)
    ]
    rows = responses[:21]
    y = np.array([r["L"] for r in rows])
    design = np.column_stack((np.ones(21), np.log([r["ctrl"] for r in rows])))
    assert cell_residuals(rows, "L", ("ctrl",)) == pytest.approx(y - design @ np.linalg.pinv(design) @ y)
    adjust_responses(responses, parents, "L")
    x = np.arange(21)
    pairs = [("D0", "g", x, np.array([r["Y"] for r in rows]))]
    result = list(adjustment_check(pairs, models, {"g": x}, responses, parents, "L"))
    assert [r[2] for r in result] == ["raw", "counts", "control_background", "full"]
    assert all(r[3] == 21 for r in result)
    assert result[0][4] == 1
    assert result[-1][4] == pytest.approx(spearmanr(x, pairs[0][-1]).statistic)
    with pytest.raises(ValueError, match="duplicate"):
        index_rows(responses + [responses[0]], "drug", "model")


def test_target_weighting_and_empty_lineage_subset():
    x = np.arange(21)
    pairs = [(name, "T", x, x) for name in "ABC"] + [("D", "U", x, -x)]
    panel = [dict(model_id=str(i), lineage="a") for i in x]
    drugs = [dict(drug=d, entrez=g, tahoe_targets=g, parent_chembl_id=d) for d, g, _, _ in pairs]
    estimates = list(influence("L", pairs, {"T": x, "U": x}, panel, [], {}, drugs))
    stats = {(r[1], r[2]): r[-1] for r in estimates}
    assert stats["drug_weighted", "all"] == 1
    assert stats["target_weighted", "all"] == 0
    assert stats["without_target", "T"] == -1
    assert stats["without_lineage", "a"] is None
