from collections import Counter
from pathlib import Path

import numpy as np

from controls import CONTROL_FIELDS, control_breakdown, control_test
from hypothesis import RHO_FIELDS, hypothesis_test, primary_pairs, response_values
from inputs import index_rows, read_tsv, write_tsv
from repeatability import summarize_repeats
from responses import adjust_responses
from sensitivity import adjustment_check, count_associations, influence, summarize_adjustments


def dependencies(folder, models, eligible):
    scores = index_rows(read_tsv(folder / "inputs/dependencies.tsv"), "entrez", "model")
    genes = sorted({r["entrez"] for r in eligible})
    if scores.keys() != {(e, m) for e in genes for m in models}:
        raise ValueError("Target and model keys differ from the dependency table")
    values = {e: np.array([float(scores[e, m]["dependency"]) for m in models]) for e in genes}
    if any(not np.isfinite(x).all() for x in values.values()):
        raise ValueError("Missing dependency score")
    return values


def conditions(folder, primary, models):
    rows = read_tsv(folder / "inputs/conditions.tsv")
    observed = index_rows(rows, "drug", "model")
    counts = Counter()
    responses = []
    for r in sorted(rows, key=lambda r: (r["model"], r["drug"])):
        if r["model"] not in models or primary.get(r["drug"]) != int(r["plate"]):
            raise ValueError("Primary plate or model mapping mismatch")
        decision = r["decision"]
        counts[decision] += 1
        if decision != "complete":
            if r["L"] or r["R"]:
                raise ValueError("Excluded condition has a response")
            if decision == "low_cell_counts" and min(int(r["trt"]), int(r["ctrl"])) >= 50:
                raise ValueError("Cell counts contradict the exclusion reason")
            continue
        trt, ctrl, L, R = int(r["trt"]), int(r["ctrl"]), float(r["L"]), float(r["R"])
        if min(trt, ctrl) < 50 or not 0 <= R <= L or not np.isfinite(L):
            raise ValueError("Invalid cell count or response magnitude")
        responses.append(dict(drug=r["drug"], model=r["model"], dose=0.5, trt=trt, ctrl=ctrl, L=L, R=R))
    counts["usable"] = counts["complete"] + counts["incomplete_vector"]
    write_tsv(
        folder / "missing_conditions.tsv",
        ("drug", "plate", "model", "decision"),
        (
            (drug, primary[drug], model, "missing_condition")
            for drug in sorted(primary)
            for model in models
            if (drug, model) not in observed
        ),
    )
    write_tsv(folder / "condition_qc.tsv", ("decision", "conditions"), sorted(counts.items()))
    (qc,) = read_tsv(folder / "inputs/gene_qc.tsv")
    genes = read_tsv(folder / "inputs/genes.tsv")
    index_rows(genes, "gene")
    if len(genes) != int(qc["selected"]) or int(qc["primary_conditions"]) != counts["usable"]:
        raise ValueError("Fixed gene count or selection denominator mismatch")
    write_tsv(folder / "gene_qc.tsv", qc.keys(), [qc.values()])
    return responses


def controls(folder, primary, drugs):
    labels = {d: r["moa_fine"] for d, r in drugs.items()}
    pairs = []
    rows = read_tsv(folder / "inputs/control_pairs.tsv")
    for (a, b), r in index_rows(rows, "drug_a", "drug_b").items():
        n, pearson = int(r["models"]), float(r["median_pearson"])
        if a >= b or primary[a] == primary[b] or n < 20 or not abs(pearson) <= 1 + 1e-12:
            raise ValueError(f"Invalid positive control pair: {a}, {b}")
        pairs.append((a, b, n, pearson))
    control = control_test(pairs, primary, labels)
    write_tsv(folder / "positive_control.tsv", CONTROL_FIELDS, [[control.get(k) for k in CONTROL_FIELDS]])
    write_tsv(
        folder / "control_breakdown.tsv",
        (
            "scope",
            "level",
            "same_pairs",
            "other_pairs",
            "same_median",
            "other_median",
            "difference",
            "status",
        ),
        control_breakdown(pairs, primary, labels),
    )


def response_qc(folder, responses):
    clipped = sum(r["R"] == 0 for r in responses)
    n = len(responses)
    write_tsv(
        folder / "response_qc.tsv",
        ("dose", "complete_conditions", "clipped", "clipped_fraction", "residuals", "adjusted"),
        [
            (
                0.5,
                n,
                clipped,
                clipped / n if n else None,
                sum(r["e"] is not None for r in responses),
                sum(r["Y"] is not None for r in responses),
            )
        ],
    )


def evaluate(folder: Path) -> None:
    """Recompute the exploratory analysis from the six frozen input tables."""
    drugs = index_rows(read_tsv("config/drug_targets.tsv"), "drug")
    plates = read_tsv("config/plates.tsv")
    chosen = [r for r in plates if float(r["dose_um"]) == 0.5 and r["decision"] == "selected"]
    primary = {d: int(r["plate"]) for d, r in index_rows(chosen, "drug").items()}
    if not primary.keys() <= drugs.keys():
        raise ValueError("Treatment missing from the drug table")
    panel = sorted(read_tsv("config/panel.tsv"), key=lambda r: r["model_id"])
    models = list(index_rows(panel, "model_id"))
    eligible = [r for r in drugs.values() if r["decision"] == "eligible"]
    index_rows(eligible, "parent_chembl_id")
    parents = {d: r["parent_chembl_id"] for d, r in drugs.items()}
    scores = dependencies(folder, models, eligible)
    responses = conditions(folder, primary, models)
    controls(folder, primary, drugs)
    summaries, counts, checks, estimates = [], [], [], []
    for metric in ("L", "R"):
        groups = adjust_responses(responses, parents, metric)
        pairs, rows = primary_pairs(eligible, response_values(responses, models), scores)
        write_tsv(folder / f"drug_rho_{metric}.tsv", RHO_FIELDS, rows)
        if metric == "L":
            summarize_repeats(folder, plates, models, {p[0] for p in pairs})
        else:
            response_qc(folder, responses)
        counts.extend(count_associations(groups, metric))
        checks.extend(adjustment_check(pairs, models, scores, responses, parents, metric))
        estimates.extend(influence(metric, pairs, scores, panel, responses, parents, eligible))
        points = [
            (name, models[i], scores[e][i], value)
            for name, e, mask, y in pairs
            for i, value in zip(mask, y, strict=True)
        ]
        write_tsv(
            folder / f"points_{metric}.tsv", ("drug", "model", "dependency", "adjusted_response"), points
        )
        if pairs:
            stats, null = hypothesis_test(pairs, scores, [r["lineage"] for r in panel])
        else:
            stats, null = dict(T=None, attempted=0, exceedances=None, p=None, reason="no_evaluable_drugs"), []
        write_tsv(folder / f"null_{metric}.tsv", ("draw", "median_rho"), enumerate(null, 1))
        summaries.append(
            (
                metric,
                len(pairs),
                len({e for _, e, _, _ in pairs}),
                len(points),
                stats["T"],
                stats["attempted"],
                stats["exceedances"],
                stats["p"],
                stats["reason"] or "computed",
            )
        )
    write_tsv(
        folder / "summary.tsv",
        (
            "metric",
            "drugs",
            "targets",
            "drug_models",
            "median_rho",
            "permutations",
            "exceedances",
            "one_sided_p",
            "decision",
        ),
        summaries,
    )
    write_tsv(
        folder / "cell_count_correlations.tsv",
        ("drug", "dose", "cell_count", "response", "rho", "n_models"),
        counts,
    )
    summarize_adjustments(folder, checks)
    write_tsv(
        folder / "influence.tsv",
        ("metric", "scope", "level", "drugs", "targets", "models", "observations", "median_rho"),
        estimates,
    )
    for metric, n, targets, observations, rho, _, _, p, decision in summaries:
        result = (
            f"median rho = {rho:.4f}, one-sided p = {p:.4f}"
            if decision == "computed"
            else decision.replace("_", " ")
        )
        print(
            f"Exploratory {metric}: {n} drugs, {targets} targets, {observations} observations, {result}.",
            flush=True,
        )


if __name__ == "__main__":
    evaluate(Path("results/exploratory"))
