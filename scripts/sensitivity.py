from collections import defaultdict

import numpy as np

from hypothesis import primary_pairs, response_values
from inputs import write_tsv
from responses import adjust_responses, correlation, median


def count_associations(rows, metric):
    for (drug, dose), group in sorted(rows.items()):
        for c in ("trt", "ctrl"):
            for key in (metric, "Y"):
                complete = [r for r in group if r[key] is not None]
                x = [r[c] for r in complete]
                y = [r[key] for r in complete]
                name = metric if key == metric else f"adjusted_{metric}"
                yield drug, dose, c, name, correlation(x, y, ranks=True), len(y)


def adjustment_check(pairs, models, scores, responses, parents, metric):
    full = {(r["drug"], r["model"]): (r[metric], r["e"], r["Y"]) for r in responses}
    alternative = [r.copy() for r in responses]
    adjust_responses(alternative, parents, metric, counts=("ctrl",))
    ctrl = {(r["drug"], r["model"]): r for r in alternative}
    for drug, gene, mask, _ in pairs:
        values = []
        for i in mask:
            key = drug, models[i]
            raw, residual, adjusted = full[key]
            row = ctrl[key]
            if row["Y"] is not None:
                values.append((scores[gene][i], row["trt"], row["ctrl"], raw, residual, row["Y"], adjusted))
        for j, method in enumerate(("raw", "counts", "control_background", "full"), 3):
            rho = [None] * 3
            if len(values) >= 20:
                data = np.asarray(values)
                rho = [correlation(data[:, k], data[:, j], ranks=True) for k in range(3)]
            yield metric, drug, method, len(values), *rho


def summarize_adjustments(folder, rows):
    write_tsv(
        folder / "adjustment_drugs.tsv",
        ("metric", "drug", "method", "models", "rho", "trt_rho", "ctrl_rho"),
        rows,
    )
    groups = defaultdict(list)
    for metric, _, method, n, rho, trt, ctrl in rows:
        if rho is not None:
            groups[metric, method].append((n, rho, trt, ctrl))
    write_tsv(
        folder / "adjustments.tsv",
        ("metric", "method", "drugs", "observations", "median_rho", "median_trt_rho", "median_ctrl_rho"),
        (
            (*key, len(group), sum(r[0] for r in group), *(median(r[i] for r in group) for i in (1, 2, 3)))
            for key, group in groups.items()
        ),
    )


def influence(metric, pairs, scores, panel, responses, parents, eligible):
    models = [r["model_id"] for r in panel]
    names = {r["entrez"]: r["tahoe_targets"] for r in eligible}
    by_gene = defaultdict(list)
    for _, gene, mask, y in pairs:
        by_gene[gene].append(correlation(scores[gene][mask], y, ranks=True))

    def describe(group, level, subset):
        rho = [correlation(scores[e][idx], y, ranks=True) for _, e, idx, y in subset]
        value = median(rho)
        if group == "target_weighted":
            value = median(median(rr) for rr in by_gene.values())
        return (
            metric,
            group,
            level,
            len(subset),
            len({p[1] for p in subset}),
            len({i for p in subset for i in p[2]}),
            sum(len(p[2]) for p in subset),
            value,
        )

    yield describe("drug_weighted", "all", pairs)
    yield describe("target_weighted", "all", pairs)
    for gene in sorted(by_gene):
        yield describe("target", names[gene], [p for p in pairs if p[1] == gene])
        yield describe("without_target", names[gene], [p for p in pairs if p[1] != gene])
    tested = {p[0] for p in pairs}
    subset = [d for d in eligible if d["drug"] in tested]
    for lineage in sorted({r["lineage"] for r in panel}):
        omit = {r["model_id"] for r in panel if r["lineage"] == lineage}
        remaining = [r.copy() for r in responses if r["model"] not in omit]
        adjust_responses(remaining, parents, metric)
        reduced, _ = primary_pairs(subset, response_values(remaining, models), scores)
        yield describe("without_lineage", lineage, reduced)
