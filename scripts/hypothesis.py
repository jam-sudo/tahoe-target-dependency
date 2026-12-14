import csv
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.stats import rankdata

from inputs import Row, read_tsv, source_file, write_tsv
from permutations import permutation_result, permutations
from plates import DOSES
from responses import correlation

type Scores = dict[str, NDArray[np.float64]]
type DrugResponse = tuple[str, str, NDArray[np.intp], NDArray[np.float64]]

H1_FIELDS = (
    "registration_sha",
    "panel_models",
    "cohort_parents",
    "cohort_targets",
    "minimum_parents",
    "tested_parents",
    "tested_targets",
    "T",
    "null_q025",
    "null_q975",
    "permutation",
    "attempted",
    "valid",
    "exceedances",
    "p",
    "unconfirmed_methods",
    "first_unmet_stage",
    "reason",
    "status",
)
RHO_FIELDS = ("drug", "parent", "entrez", "models", "rho", "decision")
DOSE_FIELDS = ("drug", "models", "rho_0.05", "rho_0.5", "rho_5", "decision")


def dependency_scores(path: Path, models: list[str], drugs: list[Row]) -> Scores:
    """Index negative Chronos effects by Entrez ID in the fixed model order."""
    columns = {r["entrez"]: f"{r['tahoe_targets']} ({r['entrez']})" for r in drugs}
    scores = {e: np.full(len(models), np.nan) for e in columns}
    indexes = {m: i for i, m in enumerate(models)}
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        if header[0] or len(set(header)) != len(header):
            raise ValueError("Duplicate Chronos column or unexpected model header")
        positions = {e: header.index(col) for e, col in columns.items()}
        for row in reader:
            model = row[0]
            if model not in indexes:
                continue
            if model in seen or len(row) != len(header):
                raise ValueError("Duplicate Chronos model or invalid row length")
            seen.add(model)
            for e, j in positions.items():
                scores[e][indexes[model]] = -float(row[j])
    if seen != set(models) or any(not np.isfinite(x).all() for x in scores.values()):
        raise ValueError("Missing Chronos score for a fixed target or model")
    return scores


def response_values(rows, models):
    values = defaultdict(dict)
    indexes = {m: i for i, m in enumerate(models)}
    for r in rows:
        key = (r["drug"], float(r["dose"]))
        i = indexes[r["model"]]
        if i in values[key]:
            raise ValueError("Duplicate response for a drug, dose and model")
        y = float(r["Y"]) if r["Y"] not in ("", None) else None
        if y is not None and not np.isfinite(y):
            raise ValueError("Non-finite response in the saved table")
        values[key][i] = y
    return {k: {i: y for i, y in by_model.items() if y is not None} for k, by_model in values.items()}


def ranked_unit(x: NDArray[np.float64]) -> NDArray[np.float64]:
    """Center and normalize average ranks so their dot product gives Spearman rho."""
    ranks = rankdata(x, axis=-1, method="average")
    ranks -= ranks.mean(axis=-1, keepdims=True)
    return ranks / np.linalg.norm(ranks, axis=-1, keepdims=True)


def primary_pairs(
    drugs: list[Row], values: dict[tuple[str, float], dict[int, float]], scores: Scores
) -> tuple[list[DrugResponse], list[tuple]]:
    """Fix the evaluable drugs and observed model indices before permutation."""
    pairs = []
    rows = []
    for row in sorted(drugs, key=lambda r: r["drug"]):
        name, e = row["drug"], row["entrez"]
        primary = values.get((name, 0.5), {})
        mask = np.array(sorted(primary), dtype=int)
        y = np.array([primary[i] for i in mask])
        x = scores[e]
        rho = None
        if len(mask) < 20:
            decision = "insufficient_models"
        elif np.ptp(y) == 0:
            decision = "constant_response"
        elif max(Counter(x).values()) >= len(mask):
            decision = "possible_constant_dependency"
        else:
            decision = "eligible"
            rho = correlation(x[mask], y, ranks=True)
            pairs.append((name, e, mask, y))
        rows.append((name, row["parent_chembl_id"], e, len(mask), rho, decision))
    return pairs, rows


def hypothesis_test(
    pairs: list[DrugResponse], scores: Scores, lineages: list[str]
) -> tuple[dict, NDArray[np.float64]]:
    """Shuffle whole DepMap rows within lineage and rerank each drug's observed models."""
    exact, draws = permutations(np.arange(len(lineages)), np.asarray(lineages))
    orders = np.stack(list(draws))
    null_by_drug = []
    observed = []
    for _, gene, mask, y in pairs:
        x = scores[gene]
        ranked_y = ranked_unit(y)
        observed.append(float(np.dot(ranked_unit(x[mask]), ranked_y)))
        ranked_x = ranked_unit(x[orders[:, mask]])
        null_by_drug.append(np.einsum("ij,j->i", ranked_x, ranked_y))
    T = float(np.median(observed))
    null = np.median(null_by_drug, axis=0)
    stats = permutation_result(T, null, exact)
    status = "hold" if stats["reason"] else ("supported" if T > 0 and stats["p"] <= 0.05 else "not_supported")
    lo, hi = np.percentile(null, [2.5, 97.5])
    return dict(stats, T=T, null_q025=lo, null_q975=hi, status=status), null


def dose_comparison(pairs, scores, values):
    rows = []
    for name, e, _, _ in pairs:
        doses = [values.get((name, d), {}) for d in DOSES]
        common = sorted(set.intersection(*(set(v) for v in doses)))
        rho = [None] * len(DOSES)
        if len(common) < 20:
            decision = "insufficient_common_models"
        else:
            x = scores[e][common]
            rho = [correlation(x, [v[i] for i in common], ranks=True) for v in doses]
            decision = "eligible" if all(r is not None for r in rho) else "constant_on_common_models"
        rows.append((name, len(common), *rho, decision))
    passing = [r for r in rows if r[-1] == "eligible"]
    summary = [
        (
            d,
            len(passing),
            float(np.median([r[i + 2] for r in passing])) if passing else None,
            "computed" if passing else "no_common_drugs",
        )
        for i, d in enumerate(DOSES)
    ]
    return rows, summary


def build_h1(config=Path("config"), derived=Path("data/derived/profiles"), tables=Path("results/tables")):
    (gate,) = read_tsv(tables / "first_gate.tsv")
    (qc,) = read_tsv(tables / "qc.tsv")
    (control,) = read_tsv(tables / "positive_control.tsv")
    result: dict[str, str | float | int | None] = dict(
        registration_sha=gate["registration_sha"],
        panel_models=gate["panel_models"],
        cohort_parents=gate["eligible_parents"],
        cohort_targets=gate["unique_targets"],
        minimum_parents=gate["minimum_parents"],
        unconfirmed_methods=gate["unconfirmed_methods"],
        status="hold",
    )
    rows, null, doses, overview, points = [], [], [], [], []
    if gate["status"] == "hold":
        result.update(first_unmet_stage="cohort", reason=gate["reasons"])
    elif qc["status"] != "profiles_ready":
        result.update(first_unmet_stage="profiles", reason=qc["status"])
    elif control["status"] != "pass":
        result.update(
            first_unmet_stage="positive_control", reason=control["reason"] or "failed_positive_control"
        )
    else:
        drugs = [r for r in read_tsv(config / "drug_targets.tsv") if r["decision"] == "eligible"]
        panel = sorted(read_tsv(config / "panel.tsv"), key=lambda r: r["model_id"])
        models = [r["model_id"] for r in panel]
        (effect,) = [r for r in read_tsv(config / "sources.tsv") if r["path"] == "CRISPRGeneEffect.csv"]
        scores = dependency_scores(source_file(effect), models, drugs)
        values = response_values(read_tsv(derived / "responses.tsv"), models)
        pairs, rows = primary_pairs(drugs, values, scores)
        result.update(tested_parents=len(pairs), tested_targets=len({e for _, e, _, _ in pairs}))
        if len(pairs) < int(gate["minimum_parents"]):
            result.update(first_unmet_stage="h1", reason="insufficient_usable_parents")
        else:
            stats, null = hypothesis_test(pairs, scores, [r["lineage"] for r in panel])
            result.update(stats)
            if result["status"] == "hold":
                result["first_unmet_stage"] = "h1"
            else:
                doses, overview = dose_comparison(pairs, scores, values)
                name, e, mask, y = min(pairs, key=lambda p: (-len(p[2]), p[0]))
                points = [
                    (name, models[i], scores[e][i], response) for i, response in zip(mask, y, strict=True)
                ]
    write_tsv(tables / "drug_rho.tsv", RHO_FIELDS, rows)
    write_tsv(tables / "h1_null.tsv", ("permutation_id", "T"), enumerate(null, 1))
    write_tsv(tables / "dose.tsv", DOSE_FIELDS, doses)
    write_tsv(tables / "dose_summary.tsv", ("dose_um", "common_drugs", "median_rho", "status"), overview)
    write_tsv(derived / "example_xy.tsv", ("drug", "model", "X", "Y"), points)
    write_tsv(tables / "h1.tsv", H1_FIELDS, [[result.get(k) for k in H1_FIELDS]])
    return result
