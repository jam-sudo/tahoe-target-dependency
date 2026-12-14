from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import duckdb

from associations import evaluate
from controls import PAIR_FIELDS, pair_scores
from hypothesis import dependency_scores
from inputs import index_rows, read_tsv, source_file, write_tsv
from panel import KEY_QUERY, shard_keys
from plates import dose_um, plate_number
from profile_shards import project_shards, selected_plates
from profiles import de_shards, extract_profiles
from repeatability import comparisons, repeat_scores
from resampling import estimate
from responses import magnitudes

DERIVED = Path("data/derived/exploratory")
OUT = Path("results/exploratory")


def collect(batch):
    i, shards, plates, models = batch
    cache = Path("data/derived/key_inventory") / sha256(KEY_QUERY.encode()).hexdigest()
    chosen = {(d, p) for d, _, p, _, _ in selected_plates(plates, all_repeats=True)}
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
        return project_shards(con, needed, plates, models, DERIVED / f"shards-{i}", all_repeats=True)


def extract(inputs, models):
    plates = [r for r in read_tsv("config/plates.tsv") if float(r["dose_um"]) == 0.5]
    shards = de_shards(inputs)
    DERIVED.mkdir(parents=True, exist_ok=True)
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
        status, n_genes, _ = extract_profiles(
            con, paths, models, source_file(gene_source), Path(temp), DERIVED, DERIVED
        )
        if status != "profiles_ready":
            raise ValueError(f"{status}: {n_genes} genes")


def save_profiles(derived, folder, parents, models, plates):
    combos = comparisons(plates)
    primary = {(d, a) for d, a, _ in combos}
    secondary = {b for _, _, b in combos}
    qc = index_rows(read_tsv(derived / "condition_qc.tsv"), "drug", "plate", "model")
    full = {key for key, row in qc.items() if row["decision"] == "complete"}
    genes = read_tsv(derived / "genes.tsv")
    index_rows(genes, "gene")
    profiles = {}
    with duckdb.connect() as con:
        query = con.execute(
            """SELECT drug,plate,model,lfc,se FROM read_parquet(?)
               WHERE dose=0.5 ORDER BY model,drug,plate""",
            [str(derived / "vectors.parquet")],
        )
        while batch := query.fetchmany(64):
            for drug, plate, model, lfc, se in batch:
                key = (drug, str(plate), model)
                if key not in full or len(lfc) != len(genes) or len(se) != len(genes):
                    raise ValueError(f"Duplicate condition or incorrect vector length: {key}")
                full.remove(key)
                L, R, _ = magnitudes(lfc, se)
                qc[key].update(L=L, R=R)
                if (drug, plate) in primary or plate in secondary:
                    profiles[drug, plate, model] = lfc
    if full:
        raise ValueError(f"Missing vectors for {len(full)} complete conditions")
    columns = ("drug", "plate", "model", "trt", "ctrl", "L", "R", "decision")
    write_tsv(
        folder / "conditions.tsv",
        columns,
        ([r.get(k) for k in columns] for r in qc.values() if r["selected"] == "True"),
    )
    fields = ("decision", "trt", "ctrl", "L")

    def pairs():
        for d, a, b, m, same, baseline, n in repeat_scores(combos, models, profiles, parents):
            values = []
            for plate in (a, b):
                r = qc.get((d, str(plate), m), {"decision": "missing_condition"})
                values.extend(r.get(k) for k in fields)
            yield d, a, b, m, *values, same, baseline, n

    write_tsv(
        folder / "repeat_pairs.tsv",
        (
            "drug",
            "plate_a",
            "plate_b",
            "model",
            *(f"{k}_{s}" for s in ("a", "b") for k in fields),
            "pearson",
            "other_pearson",
            "other_parents",
        ),
        pairs(),
    )
    for name in ("genes.tsv", "gene_qc.tsv"):
        copyfile(derived / name, folder / name)


def save_inputs(derived, folder, inputs, drugs, models):
    folder.mkdir(parents=True, exist_ok=True)
    drug_map = index_rows(drugs, "drug")
    parents = {d: r["parent_chembl_id"] for d, r in drug_map.items()}
    save_profiles(derived, folder, parents, models, read_tsv("config/plates.tsv"))
    pairs, _ = pair_scores(derived / "vectors.parquet", drugs)
    write_tsv(folder / "control_pairs.tsv", PAIR_FIELDS, pairs)
    eligible = [r for r in drugs if r["decision"] == "eligible"]
    (effect,) = [r for r in inputs if r["path"] == "CRISPRGeneEffect.csv"]
    scores = dependency_scores(source_file(effect), models, eligible)
    write_tsv(
        folder / "dependencies.tsv",
        ("entrez", "model", "dependency"),
        ((e, model, value) for e in sorted(scores) for model, value in zip(models, scores[e], strict=True)),
    )


def explore(folder=OUT):
    inputs = read_tsv("config/sources.tsv")
    drugs = read_tsv("config/drug_targets.tsv")
    models = sorted(index_rows(read_tsv("config/panel.tsv"), "model_id"))
    extract(inputs, models)
    save_inputs(DERIVED, folder / "inputs", inputs, drugs, models)
    evaluate(folder)


def rebuild():
    OUT.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=OUT) as temp:
        folder = Path(temp)
        explore(folder)
        estimate(folder)
        (OUT / "inputs").mkdir(exist_ok=True)
        for table in sorted(folder.rglob("*.tsv")):
            table.replace(OUT / table.relative_to(folder))


if __name__ == "__main__":
    rebuild()
