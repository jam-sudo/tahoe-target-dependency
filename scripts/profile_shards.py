import hashlib
import json
import shutil
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

from inputs import download, temporary_path, verify, write_tsv
from plates import DOSES


def selected_plates(rows, *, all_repeats=False):
    selected = set()
    repeat_wells = {}
    for row in rows:
        key = (row["drug"], float(row["dose_um"]))
        plate = int(row["plate"])
        if row["decision"] == "selected":
            selected.add((*key, plate))
        if (all_repeats or plate in (6, 14)) and int(row["n_wells"]) == 1:
            repeat_wells.setdefault(key, set()).add(plate)
    if len({(drug, dose) for drug, dose, _ in selected}) != len(selected):
        raise ValueError("Multiple primary plates for a drug and dose")
    repeated = {(*key, p) for key, wells in repeat_wells.items() if len(wells) > 1 for p in wells}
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


@contextmanager
def projection_profile(con, directory, enabled):
    if not enabled:
        yield None
        return
    with TemporaryDirectory(dir=directory) as temp:
        profile = Path(temp) / "projection.json"
        con.execute("SET enable_profiling='json'")
        try:
            con.execute("SET profiling_output=?", [str(profile)])
            yield profile
        finally:
            con.execute("PRAGMA disable_profiling")


def project_shards(con, shards, plates, models, directory, *, all_repeats=False):
    model_ids = sorted(models)
    plate_rows = selected_plates(plates, all_repeats=all_repeats)
    if len(model_ids) != len(set(model_ids)) or not model_ids or not plate_rows:
        raise ValueError("Invalid model or plate selection")
    if not shards or len({r["path"] for r in shards}) != len(shards):
        raise ValueError("Missing or duplicate DE file list entries")
    source_hash = file_sha(Path(__file__))
    settings = json.dumps([source_hash, plate_rows, model_ids, DOSES], separators=(",", ":")).encode()
    cache = directory / hashlib.sha256(settings).hexdigest()
    cache.mkdir(parents=True, exist_ok=True)
    con.execute("""CREATE TEMP TABLE plates(drug VARCHAR, dose DOUBLE, plate INTEGER,
                   selected BOOLEAN, repeated BOOLEAN, PRIMARY KEY(drug,dose,plate))""")
    con.executemany("INSERT INTO plates VALUES (?, ?, ?, ?, ?)", plate_rows)
    con.execute("CREATE TEMP TABLE models(model VARCHAR PRIMARY KEY)")
    con.executemany("INSERT INTO models VALUES (?)", [(model,) for model in model_ids])
    projected = {}
    pilot = sorted({0, len(shards) // 2, len(shards) - 1})
    measurements = []
    for index in [*pilot, *(i for i in range(len(shards)) if i not in pilot)]:
        row = shards[index]
        path = cache / (row["checksum"] + ".parquet")
        stamp = path.with_suffix(".json")
        record = None
        if path.is_file() and stamp.is_file():
            try:
                previous = json.loads(stamp.read_bytes())
                if (
                    file_sha(path) == previous["sha256"]
                    and 0 <= previous["selected_rows"] <= previous["raw_rows"]
                    and (index not in pilot or isinstance(previous.get("peak_temp"), int))
                ):
                    record = previous
            except (TypeError, ValueError, KeyError):
                pass
        if record is None:
            with verified_shard(row, cache) as raw, temporary_path(cache) as temp:
                raw_rows = con.execute(
                    "SELECT num_rows FROM parquet_file_metadata(?)", [str(raw)]
                ).fetchone()[0]
                with projection_profile(con, cache, index in pilot) as profile:
                    con.execute(
                        """COPY (
                        SELECT p.*, m.model, gene_name AS gene, baseMean AS base, log2FoldChange AS lfc,
                               lfcSE AS se, n_cells_trt AS trt, n_cells_ctrl AS ctrl
                        FROM read_parquet(?) AS r
                        JOIN models m ON r.Cell_ID_DepMap = m.model
                        JOIN plates p ON trim(r.drug) = p.drug AND abs(r.concentration::DOUBLE - p.dose) <= 0.00001
                             AND try_cast(regexp_extract(r.plate::VARCHAR, '^(?:plate)?([1-9][0-9]*)$', 1) AS INTEGER) = p.plate
                        WHERE r.concentration_unit IN ('uM','µM','μM')
                        ORDER BY model, plate, drug, dose, gene
                    ) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)""",
                        [str(raw), str(temp)],
                    )
                    peak_temp = (
                        json.loads(profile.read_bytes())["system"]["peak_temp_dir_size"] if profile else None
                    )
                selected_rows = con.execute(
                    "SELECT num_rows FROM parquet_file_metadata(?)", [str(temp)]
                ).fetchone()[0]
                record = {
                    "raw_rows": raw_rows,
                    "selected_rows": selected_rows,
                    "sha256": file_sha(temp),
                    "peak_temp": peak_temp,
                }
                temp.replace(path)
            with temporary_path(cache) as temp:
                temp.write_text(json.dumps(record))
                temp.replace(stamp)
        projected[index] = (
            str(path),
            (row["path"], row["checksum"], record["raw_rows"], record["selected_rows"]),
        )
        if index in pilot:
            peak = record["peak_temp"]
            if not isinstance(peak, int) or peak < 0:
                raise ValueError(f"Invalid peak temp storage for {row['path']}")
            measurements.append((row["path"], int(row["bytes"]), path.stat().st_size, peak))
        if index == pilot[-1]:
            projected_ratio = sum(m[2] for m in measurements) / sum(m[1] for m in measurements)
            uncached = [r for r in shards if not (cache / (r["checksum"] + ".parquet")).exists()]
            expected = round(sum(int(r["bytes"]) for r in uncached) * projected_ratio)
            next_raw = max((int(r["bytes"]) for r in uncached), default=0)
            estimate = expected + next_raw + max(m[3] for m in measurements)
            free = shutil.disk_usage(cache).free
            write_tsv(
                directory / "projection_space.tsv",
                (
                    "path",
                    "raw_bytes",
                    "projected_bytes",
                    "peak_temp_bytes",
                    "estimated_remaining_bytes",
                    "free_bytes",
                ),
                [(*m, estimate, free) for m in measurements],
            )
            print(f"Projection storage estimate {estimate:,} bytes, available {free:,} bytes")
    paths, audit = zip(*(projected[i] for i in range(len(shards))))
    return list(paths), list(audit)
