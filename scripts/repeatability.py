from collections import defaultdict
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from inputs import Row, index_rows, read_tsv, write_tsv
from responses import cell_residuals, correlation, median


def comparisons(plates: list[Row]) -> list[tuple[str, int, int]]:
    """Match each primary well to single wells of the same formulation on other plates."""
    primary = {}
    others = []
    for r in index_rows(plates, "drug", "dose_um", "plate").values():
        if float(r["dose_um"]) != 0.5 or int(r["n_wells"]) != 1:
            continue
        drug, plate = r["drug"], int(r["plate"])
        if r["decision"] == "selected":
            if drug in primary:
                raise ValueError(f"Duplicate primary plate: {drug}")
            primary[drug] = plate
        else:
            others.append((drug, plate))
    return sorted((d, primary[d], p) for d, p in others if d in primary)


def repeat_scores(combos, models, profiles, parents):
    by_plate = defaultdict(dict)
    for (drug, plate, model), vector in profiles.items():
        x = np.asarray(vector, dtype=float)
        v = x - x.mean()
        if np.ptp(x) > 0:
            by_plate[plate, model][drug] = v / np.linalg.norm(v)
    for drug, a, b in combos:
        for model in models:
            x = by_plate[a, model].get(drug)
            others = by_plate[b, model]
            y = others.get(drug)
            same, baseline, n = None, None, 0
            if x is not None and y is not None:
                same = float(x @ y)
                bg = defaultdict(list)
                for name, v in others.items():
                    if (parents[name] or name) != (parents[drug] or drug):
                        bg[parents[name] or name].append(float(x @ v))
                n = len(bg)
                baseline = median(median(group) for group in bg.values())
            yield drug, a, b, model, same, baseline, n


def plate_summary(rows: Sequence[Mapping[str, str | float]]) -> dict:
    """Compute paired differences before aggregating over shared cell lines."""
    matched = [r for r in rows if r["decision_a"] == r["decision_b"] == "complete"]
    valid = [r for r in matched if r["pearson"] not in ("", None)]
    paired = [r for r in valid if r["other_pearson"] not in ("", None)]
    result = dict(matched=len(matched), valid=len(valid), paired=len(paired))
    same = median(float(r["pearson"]) for r in valid) if len(valid) >= 20 else None
    other, excess = None, None
    if len(paired) >= 20:
        other = median(float(r["other_pearson"]) for r in paired)
        excess = median(float(r["pearson"]) - float(r["other_pearson"]) for r in paired)
    raw, adjusted = None, None
    if len(matched) >= 20:
        sides = [
            [{k: float(r[f"{k}_{side}"]) for k in ("L", "trt", "ctrl")} for r in matched]
            for side in ("a", "b")
        ]
        raw = correlation(*([r["L"] for r in group] for group in sides), ranks=True)
        left, right = (cell_residuals(group, "L") for group in sides)
        if left is not None and right is not None:
            adjusted = correlation(left, right, ranks=True)
    return dict(result, pearson=same, other_pearson=other, excess=excess, rho_L=raw, rho_residual=adjusted)


def summarize_repeats(folder: Path, plates: list[Row], models: list[str], tested: set[str]) -> None:
    rows = read_tsv(folder / "inputs/repeat_pairs.tsv")
    records = index_rows(rows, "drug", "plate_a", "plate_b", "model")
    combos = comparisons(plates)
    expected = {(d, str(a), str(b), m) for d, a, b in combos for m in models}
    if records.keys() != expected:
        raise ValueError("Repeat treatment, plate or model key mismatch")
    groups = defaultdict(list)
    for r in rows:
        groups[r["drug"], int(r["plate_a"]), int(r["plate_b"])].append(r)
    estimates = {key: plate_summary(group) for key, group in sorted(groups.items())}
    metrics = ("pearson", "other_pearson", "excess", "rho_L", "rho_residual")
    write_tsv(
        folder / "repeat_plates.tsv",
        ("drug", "plate_a", "plate_b", "matched", "valid", "paired", *metrics),
        ((*key, *est.values()) for key, est in estimates.items()),
    )
    tables = []
    details = []
    for scope in ("all", "without_plate_13", "tested"):
        by_drug = defaultdict(list)
        for (drug, a, b), est in estimates.items():
            if scope == "without_plate_13" and 13 in (a, b):
                continue
            if scope == "tested" and drug not in tested:
                continue
            by_drug[drug].append(est)
        summary = defaultdict(list)
        for drug, group in by_drug.items():
            values = []
            for k in metrics:
                v = median(r[k] for r in group)
                values.append(v)
                if v is not None:
                    summary[k].append(v)
            details.append((scope, drug, len(group), *values))
        included = [r for group in by_drug.values() for r in group]
        tables.append(
            (
                scope,
                len(by_drug),
                len(included),
                sum(r["matched"] for r in included),
                sum(r["valid"] for r in included),
                sum(r["paired"] for r in included),
                sum(x > 0 for x in summary["excess"]),
                *(v for k in metrics for v in (len(summary[k]), median(summary[k]))),
            )
        )
    write_tsv(folder / "repeat_drugs.tsv", ("scope", "drug", "comparisons", *metrics), details)
    write_tsv(
        folder / "repeat_qc.tsv",
        (
            "scope",
            "drugs",
            "comparisons",
            "matched_pairs",
            "valid_pairs",
            "paired",
            "positive_excess",
            *(col for k in metrics for col in (f"n_{k}", f"median_{k}")),
        ),
        tables,
    )
