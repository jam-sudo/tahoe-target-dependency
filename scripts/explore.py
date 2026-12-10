from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from controls import CONTROL_FIELDS, control_test, pair_scores
from hypothesis import RHO_FIELDS, dependency_scores, hypothesis_test, primary_pairs, response_values
from inputs import read_tsv, source_file, write_tsv
from panel import KEY_QUERY, shard_keys
from plates import dose_um, plate_number
from profile_shards import project_shards
from profiles import de_shards, extract_profiles
from responses import adjust_responses, build_responses

DERIVED = Path("data/derived/exploratory")
OUT = Path("results/exploratory")


def collect(batch):
    i, shards, plates, models = batch
    cache = Path("data/derived/key_inventory") / sha256(KEY_QUERY.encode()).hexdigest()
    chosen = {(r["drug"], int(r["plate"])) for r in plates}
    needed = []
    for row in shards:
        if (cache / (row["checksum"] + ".json")).is_file():
            keys = shard_keys(row, cache)
            if not any(
                model in models
                and dose_um(dose, unit) == 0.5
                and ((drug or "").strip(), plate_number(plate)) in chosen
                for plate, drug, dose, unit, model in keys
            ):
                continue
        needed.append(row)
    if not needed:
        return [], []
    with duckdb.connect(config={"threads": 2, "memory_limit": "2GB"}) as con:
        return project_shards(con, needed, plates, models, DERIVED / f"shards-{i}")


def explore():
    inputs = read_tsv("config/sources.tsv")
    drugs = read_tsv("config/drug_targets.tsv")
    panel = sorted(read_tsv("config/panel.tsv"), key=lambda r: r["model_id"])
    models = [r["model_id"] for r in panel]
    plates = [
        r for r in read_tsv("config/plates.tsv") if float(r["dose_um"]) == 0.5 and r["decision"] == "selected"
    ]
    shards = de_shards(inputs)
    DERIVED.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    n_workers = min(3, len(shards))
    with ThreadPoolExecutor(max_workers=n_workers) as pool:
        batches = list(
            pool.map(collect, [(i, shards[i::n_workers], plates, models) for i in range(n_workers)])
        )
    paths = [p for group, _ in batches for p in group]
    audit = sorted(r for _, rows in batches for r in rows)
    write_tsv(DERIVED / "shards.tsv", ("path", "sha256", "raw_rows", "selected_rows"), audit)
    print(f"Projected {len(paths)}/{len(shards)} shards. Building fixed gene profiles.", flush=True)
    (gene_source,) = [r for r in inputs if r["path"] == "metadata/gene_metadata.parquet"]
    with (
        TemporaryDirectory(dir=DERIVED) as temp,
        duckdb.connect(
            str(Path(temp) / "profiles.duckdb"),
            config={"threads": 4, "memory_limit": "8GB", "preserve_insertion_order": "false"},
        ) as con,
    ):
        status, n_genes, counts = extract_profiles(
            con, paths, models, source_file(gene_source), Path(temp), DERIVED, OUT
        )
        write_tsv(OUT / "condition_qc.tsv", ("decision", "conditions"), sorted(counts.items()))
        if status != "profiles_ready":
            raise ValueError(f"{status}: {n_genes} genes")
        parents = {r["drug"]: r["parent_chembl_id"] for r in drugs}
        build_responses(con, DERIVED, OUT, parents)
    evaluate(drugs, panel, inputs)


def evaluate(drugs, panel, inputs):
    pairs, plates = pair_scores(DERIVED / "vectors.parquet", drugs)
    control = control_test(pairs, plates, {r["drug"]: r["moa_fine"] for r in drugs})
    write_tsv(OUT / "positive_control.tsv", CONTROL_FIELDS, [[control.get(k) for k in CONTROL_FIELDS]])
    models = [r["model_id"] for r in panel]
    eligible = [r for r in drugs if r["decision"] == "eligible"]
    (effect,) = [r for r in inputs if r["path"] == "CRISPRGeneEffect.csv"]
    scores = dependency_scores(source_file(effect), models, eligible)
    responses = [
        dict(
            drug=r["drug"],
            dose=float(r["dose"]),
            model=r["model"],
            trt=int(r["trt"]),
            ctrl=int(r["ctrl"]),
            L=float(r["L"]),
            R=float(r["R"]),
        )
        for r in read_tsv(DERIVED / "responses.tsv")
    ]
    parents = {r["drug"]: r["parent_chembl_id"] for r in drugs}
    summaries = []
    for metric in ("L", "R"):
        adjust_responses(responses, parents, metric)
        values = response_values(responses, models)
        pairs, rows = primary_pairs(eligible, values, scores)
        write_tsv(OUT / f"drug_rho_{metric}.tsv", RHO_FIELDS, rows)
        points = [
            (name, models[i], scores[e][i], value)
            for name, e, mask, y in pairs
            for i, value in zip(mask, y, strict=True)
        ]
        write_tsv(OUT / f"points_{metric}.tsv", ("drug", "model", "dependency", "adjusted_response"), points)
        if pairs:
            stats, null = hypothesis_test(pairs, scores, [r["lineage"] for r in panel])
        else:
            stats, null = dict(T=None, attempted=0, exceedances=None, p=None, reason="no_evaluable_drugs"), []
        write_tsv(OUT / f"null_{metric}.tsv", ("draw", "median_rho"), enumerate(null, 1))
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
        OUT / "summary.tsv",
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
    print(summaries, flush=True)


if __name__ == "__main__":
    explore()
