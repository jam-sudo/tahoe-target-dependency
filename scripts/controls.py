from collections import defaultdict
from itertools import combinations
from pathlib import Path

import duckdb
import numpy as np

from inputs import Row, index_rows, read_tsv, write_tsv
from permutations import permutation_result, permutations

type PairScore = tuple[str, str, int, float]

PAIR_FIELDS = ("drug_a", "drug_b", "models", "median_pearson")
CONTROL_FIELDS = (
    "same_pairs",
    "other_pairs",
    "same_classes",
    "difference",
    "permutation",
    "attempted",
    "valid",
    "exceedances",
    "p",
    "reason",
    "status",
)


def pair_scores(path: Path, drugs: list[Row]) -> tuple[list[PairScore], dict[str, int]]:
    """Score cross-plate pairs by median profile correlation across shared models."""
    drug_rows = index_rows(drugs, "drug")
    with duckdb.connect() as con:
        rows = con.execute(
            """SELECT drug,plate,model,lfc FROM read_parquet(?) WHERE selected AND dose=0.5
                              ORDER BY drug,model""",
            [str(path)],
        )
        profiles = defaultdict(dict)
        plates = {}
        while batch := rows.fetchmany(64):
            for drug, plate, model, vector in batch:
                if drug_rows[drug]["moa_fine"].strip().lower() in {"", "unclear", "unknown", "na"}:
                    continue
                if model in profiles[drug] or plates.setdefault(drug, plate) != plate:
                    raise ValueError("Duplicate profile or inconsistent primary plate")
                v = np.asarray(vector, dtype=float)
                centered = v - v.mean()
                norm = np.linalg.norm(centered)
                profiles[drug][model] = centered / norm if norm and np.ptp(v) > 0 else None
    chosen = {}
    for name in sorted(profiles):
        row = drug_rows[name]
        p = row["parent_chembl_id"]
        key = (bool(p), p or name)
        priority = (not (p and p == row["molecule_chembl_id"]), name)
        if key not in chosen or priority < chosen[key]:
            chosen[key] = priority
    scores = []
    for a, b in combinations(sorted(name for _, name in chosen.values()), 2):
        if plates[a] == plates[b]:
            continue
        values = [
            np.dot(profiles[a][m], profiles[b][m])
            for m in sorted(profiles[a].keys() & profiles[b].keys())
            if profiles[a][m] is not None and profiles[b][m] is not None
        ]
        if len(values) >= 20:
            scores.append((a, b, len(values), float(np.median(values))))
    return scores, plates


def control_test(scores: list[PairScore], plates: dict[str, int], labels: dict[str, str]) -> dict:
    """Permute mechanism labels within plates while keeping drug pairs fixed."""
    drugs = sorted({name for a, b, _, _ in scores for name in (a, b)})
    ids = {name: i for i, name in enumerate(drugs)}
    left = np.array([ids[a] for a, _, _, _ in scores], dtype=int)
    right = np.array([ids[b] for _, b, _, _ in scores], dtype=int)
    values = np.array([v for _, _, _, v in scores])
    label = np.array([labels[d] for d in drugs])

    def compare(assign):
        same = assign[left] == assign[right]
        n = int(same.sum())
        k = len(set(assign[left[same]]))
        delta = (
            float(np.median(values[same]) - np.median(values[~same])) if k >= 2 and n < len(values) else None
        )
        return n, k, delta

    n, k, delta = compare(label)
    result = dict(same_pairs=n, other_pairs=len(scores) - n, same_classes=k, difference=delta)
    if delta is None:
        return dict(result, reason="insufficient_moa_pairs", status="indeterminate")
    exact, draws = permutations(label, np.array([plates[d] for d in drugs]))
    stats = permutation_result(delta, [compare(p)[2] for p in draws], exact)
    status = "indeterminate" if stats["reason"] else ("pass" if delta > 0 and stats["p"] <= 0.05 else "fail")
    return dict(result, **stats, status=status)


def build_controls(
    config=Path("config"), derived=Path("data/derived/profiles"), tables=Path("results/tables")
):
    (qc,) = read_tsv(tables / "qc.tsv")
    scores = []
    if qc["status"] == "profiles_ready":
        drugs = read_tsv(config / "drug_targets.tsv")
        scores, plates = pair_scores(derived / "vectors.parquet", drugs)
        result = control_test(scores, plates, {r["drug"]: r["moa_fine"] for r in drugs})
    elif qc["status"] in {"insufficient_genes", "held_at_first_gate"}:
        result = dict(reason=qc["status"], status="not_run")
    else:
        raise ValueError("Unknown profile status")
    write_tsv(tables / "control_pairs.tsv", PAIR_FIELDS, scores)
    write_tsv(tables / "positive_control.tsv", CONTROL_FIELDS, [[result.get(k) for k in CONTROL_FIELDS]])
    return result


def control_breakdown(pairs, plates, labels):
    rows = [
        (min(plates[a], plates[b]), max(plates[a], plates[b]), labels[a], labels[b], value)
        for a, b, _, value in pairs
    ]
    plate_pairs = sorted({(p, q) for p, q, *_ in rows})
    classes = sorted({m for _, _, a, b, _ in rows for m in (a, b)})

    def describe(scope, level, group):
        same, other = [], []
        for _, _, a, b, value in group:
            (same if a == b else other).append(value)
        x = float(np.median(same)) if same else None
        y = float(np.median(other)) if other else None
        if not same and not other:
            status = "no_pairs"
        elif not same:
            status = "no_same_pairs"
        elif not other:
            status = "no_other_pairs"
        else:
            status = "computed"
        return (
            scope,
            level,
            len(same),
            len(other),
            x,
            y,
            x - y if x is not None and y is not None else None,
            status,
        )

    yield describe("all", "all", rows)
    for p, q in plate_pairs:
        yield describe("plate_pair", f"{p}-{q}", (r for r in rows if r[:2] == (p, q)))
    for m in classes:
        yield describe("moa", m, (r for r in rows if m in r[2:4]))
        yield describe("without_moa", m, (r for r in rows if m not in r[2:4]))
    for p in sorted({v for pair in plate_pairs for v in pair}):
        yield describe("without_plate", p, (r for r in rows if p not in r[:2]))
