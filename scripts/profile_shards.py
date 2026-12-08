import hashlib
import json
from contextlib import contextmanager
from pathlib import Path

from inputs import download, temporary_path, verify
from plates import DOSES


def selected_plates(rows):
    selected = set()
    repeat_wells = {}
    for row in rows:
        key = (row["drug"], float(row["dose_um"]))
        plate = int(row["plate"])
        if row["decision"] == "selected":
            selected.add((*key, plate))
        if plate in (6, 14) and int(row["n_wells"]) == 1:
            repeat_wells.setdefault(key, set()).add(plate)
    if len({(drug, dose) for drug, dose, _ in selected}) != len(selected):
        raise ValueError("약물·농도별 주 plate 중복")
    repeated = {(*key, p) for key, wells in repeat_wells.items() if wells == {6, 14} for p in wells}
    return [(*key, key in selected, key in repeated) for key in sorted(selected | repeated)]


@contextmanager
def verified_shard(row, scratch):
    local = Path("data/raw") / row["source"] / row["path"]
    if local.is_file():
        verify(local, row)
        yield local
    else:
        with temporary_path(scratch) as temp:
            download(row, temp)
            yield temp


def file_sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def project_shards(con, shards, plates, models, directory):
    model_ids = sorted(models)
    plate_rows = selected_plates(plates)
    if len(model_ids) != len(set(model_ids)) or not model_ids or not plate_rows:
        raise ValueError("모델·plate 설정 오류")
    if not shards or len({r["path"] for r in shards}) != len(shards):
        raise ValueError("DE 파일 목록 누락 또는 중복")
    source_hash = file_sha(Path(__file__))
    settings = json.dumps([source_hash, plate_rows, model_ids, DOSES], separators=(",", ":")).encode()
    cache = directory / hashlib.sha256(settings).hexdigest()
    cache.mkdir(parents=True, exist_ok=True)
    con.execute("""CREATE TEMP TABLE plates(drug VARCHAR, dose DOUBLE, plate INTEGER,
                   selected BOOLEAN, repeated BOOLEAN, PRIMARY KEY(drug,dose,plate))""")
    con.executemany("INSERT INTO plates VALUES (?, ?, ?, ?, ?)", plate_rows)
    con.execute("CREATE TEMP TABLE models(model VARCHAR PRIMARY KEY)")
    con.executemany("INSERT INTO models VALUES (?)", [(model,) for model in model_ids])
    audit = []
    paths = []
    for row in shards:
        path = cache / (row["checksum"] + ".parquet")
        stamp = path.with_suffix(".json")
        record = None
        if path.is_file() and stamp.is_file():
            try:
                previous = json.loads(stamp.read_bytes())
                if file_sha(path) == previous["sha256"] and 0 <= previous["selected_rows"] <= previous["raw_rows"]:
                    record = previous
            except (TypeError, ValueError, KeyError):
                pass
        if record is None:
            with verified_shard(row, cache) as raw, temporary_path(cache) as temp:
                raw_rows = con.execute("SELECT num_rows FROM parquet_file_metadata(?)", [str(raw)]).fetchone()[0]
                con.execute("""COPY (
                    SELECT p.*, m.model, gene_name AS gene, baseMean AS base, log2FoldChange AS lfc,
                           lfcSE AS se, n_cells_trt AS trt, n_cells_ctrl AS ctrl
                    FROM read_parquet(?) AS r
                    JOIN models m ON r.Cell_ID_DepMap = m.model
                    JOIN plates p ON trim(r.drug) = p.drug AND abs(r.concentration::DOUBLE - p.dose) <= 0.00001
                         AND try_cast(regexp_extract(r.plate::VARCHAR, '^(?:plate)?([1-9][0-9]*)$', 1) AS INTEGER) = p.plate
                    WHERE r.concentration_unit IN ('uM','µM','μM')
                    ORDER BY model, plate, drug, dose, gene
                ) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)""", [str(raw), str(temp)])
                selected_rows = con.execute("SELECT num_rows FROM parquet_file_metadata(?)", [str(temp)]).fetchone()[0]
                record = {"raw_rows": raw_rows, "selected_rows": selected_rows, "sha256": file_sha(temp)}
                temp.replace(path)
            with temporary_path(cache) as temp:
                temp.write_text(json.dumps(record))
                temp.replace(stamp)
        paths.append(str(path))
        audit.append((row["path"], row["checksum"], record["raw_rows"], record["selected_rows"]))
    return paths, audit
