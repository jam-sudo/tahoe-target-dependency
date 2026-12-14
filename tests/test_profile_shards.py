import hashlib
from pathlib import Path

import duckdb
import pytest

from inputs import read_tsv
from profile_shards import project_shards, selected_plates


def plate(number, decision="selected", wells=1):
    return {"drug": "X", "dose_um": "0.05", "plate": str(number), "decision": decision, "n_wells": str(wells)}


def test_repeat_qc_needs_two_single_wells():
    assert selected_plates([plate(6), plate(14, "replicate_plate")]) == [
        ("X", 0.05, 6, True, True),
        ("X", 0.05, 14, False, True),
    ]
    assert selected_plates([plate(6), plate(14, "replicate_plate", 2)]) == [("X", 0.05, 6, True, False)]


def test_extra_plates_are_only_used_for_the_follow_up():
    rows = [plate(2), plate(8, "higher_plate"), plate(13, "higher_plate"), plate(11, "multiple_wells", 2)]
    assert selected_plates(rows) == [("X", 0.05, 2, True, False)]
    assert selected_plates(rows, all_repeats=True) == [
        ("X", 0.05, 2, True, True),
        ("X", 0.05, 8, False, True),
        ("X", 0.05, 13, False, True),
    ]


def test_resume_verified_projection_after_interruption(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    shards = []
    for i in range(2):
        upstream = tmp_path / f"{i}.parquet"
        with duckdb.connect() as con:
            con.execute(
                """COPY (SELECT ' X ' drug, 'plate6' plate, 0.050000000745 concentration,
                         'µM' concentration_unit, unnest(['ACH-000001','NA']) Cell_ID_DepMap,
                         'A' gene_name, 10 baseMean, ?::DOUBLE log2FoldChange, 1 lfcSE,
                         100 n_cells_trt, 90 n_cells_ctrl) TO ? (FORMAT PARQUET)""",
                [i, str(upstream)],
            )
        shards.append(
            dict(
                path=upstream.name,
                source="tahoe",
                bytes=upstream.stat().st_size,
                hash_type="sha256",
                checksum=hashlib.sha256(upstream.read_bytes()).hexdigest(),
                url=upstream.as_uri(),
            )
        )
    original = upstream.read_bytes()
    upstream.write_bytes(b"bad")

    def scan():
        with duckdb.connect() as con:
            return project_shards(con, shards, [plate(6)], ["ACH-000001"], Path("cache"))

    with pytest.raises(ValueError, match="File size mismatch"):
        scan()
    (tmp_path / "0.parquet").unlink()
    upstream.write_bytes(original)
    paths, audit = scan()
    space = read_tsv("cache/projection_space.tsv")
    assert [r["path"] for r in space] == [r["path"] for r in shards]
    assert all(
        int(r["peak_temp_bytes"]) >= 0 and int(r["free_bytes"]) > int(r["projected_bytes"]) for r in space
    )
    assert [r[2:] for r in audit] == [(2, 1), (2, 1)]
    assert duckdb.read_parquet(paths).select("drug, model, lfc").order("lfc").fetchall() == [
        ("X", "ACH-000001", 0),
        ("X", "ACH-000001", 1),
    ]
    Path(paths[1]).write_bytes(b"bad")
    assert scan() == (paths, audit)
