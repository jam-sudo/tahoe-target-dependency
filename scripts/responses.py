from collections import defaultdict
from collections.abc import Iterable

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.stats import rankdata

from inputs import write_tsv


def median(values: Iterable[float | None]) -> float | None:
    valid = [x for x in values if x is not None]
    return float(np.median(valid)) if valid else None


def correlation(x: ArrayLike, y: ArrayLike, ranks: bool = False) -> float | None:
    x, y = np.asarray(x), np.asarray(y)
    if len(x) < 2 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return None
    if ranks:
        x, y = rankdata(x), rankdata(y)
    return float(np.corrcoef(x, y)[0, 1])


def cell_residuals(
    group, metric: str, counts: tuple[str, ...] = ("trt", "ctrl")
) -> NDArray[np.float64] | None:
    """Fit log cell counts within one drug and dose with at least 20 models."""
    y = np.array([r[metric] for r in group])
    if len(group) < 20 or np.ptp(y) == 0:
        return None
    design = np.array([[1.0, *(np.log(r[c]) for c in counts)] for r in group])
    residuals = y - design @ np.linalg.lstsq(design, y, rcond=None)[0]
    return residuals if np.ptp(residuals) > 1e-12 else None


def adjust_responses(
    rows, parents: dict[str, str], metric: str = "R", counts: tuple[str, ...] = ("trt", "ctrl")
):
    """Add residuals and leave-one-parent-out responses to each row in place."""
    by_drug, backgrounds = defaultdict(list), defaultdict(lambda: defaultdict(list))
    for r in rows:
        by_drug[r["drug"], r["dose"]].append(r)
        r.update(e=None, Y=None, background_parents=None)
    for (drug, dose), group in by_drug.items():
        residuals = cell_residuals(group, metric, counts)
        if residuals is None:
            continue
        parent = parents[drug] or drug
        for r, residual in zip(group, residuals, strict=True):
            r["e"] = float(residual)
            backgrounds[dose, r["model"]][parent].append(residual)
    means = {key: {p: np.mean(v) for p, v in groups.items()} for key, groups in backgrounds.items()}
    for r in rows:
        if r["e"] is None:
            continue
        others = [
            v for p, v in means[r["dose"], r["model"]].items() if p != (parents[r["drug"]] or r["drug"])
        ]
        r["background_parents"] = len(others)
        if len(others) >= 20:
            r["Y"] = float(r["e"] - np.mean(others))
    return by_drug


def magnitudes(lfc: ArrayLike, se: ArrayLike) -> tuple[float, float, bool]:
    """Return L, the SE-adjusted R and an indicator for clipping at zero."""
    lfc, se = np.asarray(lfc, dtype=np.float64), np.asarray(se, dtype=np.float64)
    squared = np.dot(lfc, lfc)
    corrected = squared - np.dot(se, se)
    return float(np.sqrt(squared)), float(np.sqrt(max(0.0, corrected))), bool(corrected <= 0)


def build_responses(con, derived, tables, parents):
    query = con.execute(
        """SELECT drug,dose,plate,model,selected,repeated,trt,ctrl,lfc,se
                           FROM read_parquet(?) ORDER BY model,drug,dose,plate""",
        [str(derived / "vectors.parquet")],
    )
    responses, repeats = [], []
    previous = None
    while batch := query.fetchmany(128):
        for drug, dose, plate, model, selected, repeated, trt, ctrl, lfc, se in batch:
            if repeated:
                key = (drug, dose, model)
                if plate == 6:
                    previous = (key, lfc)
                elif previous and previous[0] == key:
                    repeats.append((drug, dose, model, correlation(previous[1], lfc)))
            if selected:
                L, R, clipped = magnitudes(lfc, se)
                responses.append(
                    dict(
                        drug=drug,
                        dose=dose,
                        plate=plate,
                        model=model,
                        trt=trt,
                        ctrl=ctrl,
                        L=L,
                        R=R,
                        clipped=int(clipped),
                    )
                )
    by_drug = adjust_responses(responses, parents)
    fields = (
        "drug",
        "dose",
        "plate",
        "model",
        "trt",
        "ctrl",
        "L",
        "R",
        "clipped",
        "e",
        "background_parents",
        "Y",
    )
    write_tsv(derived / "responses.tsv", fields, ([r[k] for k in fields] for r in responses))
    correlations = []
    for (drug, dose), rows in sorted(by_drug.items()):
        for counts in ("trt", "ctrl"):
            for outcome in ("L", "R", "Y"):
                complete = [r for r in rows if r[outcome] is not None]
                x = [r[counts] for r in complete]
                y = [r[outcome] for r in complete]
                correlations.append((drug, dose, counts, outcome, correlation(x, y, ranks=True), len(y)))
    write_tsv(
        tables / "cell_count_correlations.tsv",
        ("drug", "dose", "cell_count", "response", "rho", "n_models"),
        correlations,
    )
    write_tsv(derived / "repeat_pairs.tsv", ("drug", "dose", "model", "pearson"), repeats)
    valid = [v for *_, v in repeats if v is not None]
    write_tsv(
        tables / "repeat_qc.tsv",
        ("median_pearson", "valid_pairs", "matched_pairs"),
        [(float(np.median(valid)) if valid else None, len(valid), len(repeats))],
    )
    write_tsv(
        tables / "response_qc.tsv",
        ("dose", "complete_conditions", "clipped", "clipped_fraction", "residuals", "adjusted"),
        [
            (
                dose,
                len(group),
                sum(r["clipped"] for r in group),
                np.mean([r["clipped"] for r in group]),
                sum(r["e"] is not None for r in group),
                sum(r["Y"] is not None for r in group),
            )
            for dose in sorted({r["dose"] for r in responses})
            if (group := [r for r in responses if r["dose"] == dose])
        ],
    )
