import csv
import hashlib
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import duckdb

from inputs import download, source_file, sources, temporary_path, verify, write_tsv
from plates import dose_um, plate_number

KEY_QUERY = """
SELECT DISTINCT plate, drug, concentration, concentration_unit, Cell_ID_DepMap
FROM read_parquet(?)
ORDER BY ALL
"""


def read_keys(path):
    with duckdb.connect(config={"threads": 2}) as conn:
        return conn.execute(KEY_QUERY, [str(path)]).fetchall()


def shard_keys(row, cache):
    output = cache / (row["checksum"] + ".json")
    if output.exists():
        try:
            payload = json.loads(output.read_text(encoding="utf-8"))
            content = payload["keys"].encode()
            if hashlib.sha256(content).hexdigest() == payload["sha256"]:
                return json.loads(content)
        except (KeyError, UnicodeError, json.JSONDecodeError, AttributeError, TypeError):
            pass
        print(f"Rebuilding invalid treatment key cache: {output.name}", flush=True)

    path = Path("data/raw/tahoe") / row["path"]
    if path.exists():
        verify(path, row)
        keys = read_keys(path)
    else:
        with temporary_path(cache) as temp:
            download(row, temp)
            keys = read_keys(temp)
    content = json.dumps(keys, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    payload = {"sha256": hashlib.sha256(content.encode()).hexdigest(), "keys": content}
    with temporary_path(cache) as temp:
        temp.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
        temp.replace(output)
    return keys


def census(shards):
    query_hash = hashlib.sha256(KEY_QUERY.encode()).hexdigest()
    cache = Path("data/derived/key_inventory") / query_hash
    keys = set()
    audit = []
    with ThreadPoolExecutor(max_workers=3) as workers:
        for row, records in zip(shards, workers.map(lambda r: shard_keys(r, cache), shards), strict=True):
            keys.update(map(tuple, records))
            audit.append((row["path"], row["checksum"], len(records)))
            if len(audit) % 100 == 0 or len(audit) == len(shards):
                print(f"Read treatment keys from {len(audit)}/{len(shards)} files", flush=True)
    return keys, audit


def depmap_models(model_path, effect_path):
    with model_path.open(encoding="utf-8-sig", newline="") as file:
        lineages = {}
        for row in csv.DictReader(file):
            model = row["ModelID"]
            if model in lineages:
                raise ValueError(f"Duplicate ModelID: {model}")
            lineages[model] = row["OncotreeLineage"].strip()
    with effect_path.open(encoding="utf-8-sig", newline="") as file:
        header = file.readline().split(",", 1)[0]
        if header != "":
            raise ValueError("Unexpected first column in the Chronos file")
        models = set()
        for line in file:
            model = line.split(",", 1)[0]
            if not re.fullmatch(r"ACH-[0-9]{6}", model) or model in models:
                raise ValueError(f"Invalid Chronos ModelID: {model}")
            models.add(model)
    return models, lineages


def model_panel(keys, plates, models, lineages):
    counts = {}
    reasons = Counter()
    for raw_plate, raw_drug, raw_dose, unit, model in keys:
        dose = dose_um(raw_dose, unit)
        plate = plate_number(raw_plate)
        drug = raw_drug.strip() if raw_drug else ""
        if dose is None:
            reason = "invalid_dose_or_unit"
        elif dose != 0.5:
            reason = "other_dose"
        elif plate is None or not drug:
            reason = "invalid_treatment_key"
        elif (drug, plate) not in plates:
            reason = "not_selected_drug_plate"
        else:
            reason = "selected_drug_plate"
            counts.setdefault(model or "", set()).add(drug)
        reasons[reason] += 1
    panel, overlap = [], []
    for model, drugs in sorted(counts.items()):
        lineage = lineages.get(model, "")
        if not re.fullmatch(r"ACH-[0-9]{6}", model):
            status = "invalid_model_id"
        elif model not in models:
            status = "no_chronos"
        elif not lineage:
            status = "no_lineage"
        else:
            status = "selected"
            panel.append((model, lineage))
        overlap.append((model, lineage, len(drugs), status))
    coverage = Counter(drug for model, _ in panel for drug in counts[model])
    return panel, overlap, sorted(reasons.items()), [(d, p, coverage[d]) for d, p in sorted(plates)]


def build_panel():
    inputs = sources()
    with Path("config/plates.tsv").open(encoding="utf-8", newline="") as file:
        plates = {
            (r["drug"], int(r["plate"]))
            for r in csv.DictReader(file, delimiter="\t")
            if r["dose_um"] == "0.5" and r["decision"] == "selected"
        }
    if not plates:
        raise ValueError("No primary plate selected at the primary dose")
    depmap = {r["path"]: source_file(r) for r in inputs if r["source"] == "depmap"}
    models, lineages = depmap_models(depmap["Model.csv"], depmap["CRISPRGeneEffect.csv"])
    shards = [r for r in inputs if r["path"].startswith("metadata/pseudobulk_differential_expression/")]
    if len(shards) != 1026 or len({r["path"] for r in shards}) != 1026:
        raise ValueError("DE file count differs from the manifest")
    keys, audit = census(shards)
    panel, overlap, reasons, coverage = model_panel(keys, plates, models, lineages)
    write_tsv("results/tables/primary_coverage.tsv", ("drug", "plate", "panel_models_observed"), coverage)
    write_tsv("results/tables/key_qc.tsv", ("decision", "n_distinct_keys"), reasons)
    write_tsv("results/tables/key_inventory.tsv", ("path", "sha256", "distinct_keys"), audit)
    write_tsv(
        "results/tables/model_overlap.tsv", ("model_id", "lineage", "n_primary_drugs", "decision"), overlap
    )
    write_tsv("config/panel.tsv", ("model_id", "lineage"), panel)
    print(f"{len(keys):,} distinct condition keys, {len(panel)} shared models")
