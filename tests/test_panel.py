import hashlib
import json
from pathlib import Path

import duckdb
import pytest

from inputs import source_file
from panel import depmap_models, model_panel, shard_keys


def test_panel_uses_primary_selected_drug_plate_and_chronos_lineage():
    keys = [
        ("2", " X ", 0.5, "uM", "ACH-000001"),
        ("2", "X", 0.5, "μM", "ACH-000001"),
        ("2", "X", 0.5, "µM", "ACH-000002"),
        ("2", "X", 0.5, "uM", "ACH-000003"),
        ("2", "X", 0.5, "uM", "NA"),
        ("14", "X", 0.5, "uM", "ACH-000004"),
        ("2", "X", 0.05, "uM", "ACH-000005"),
        ("2", "X", 0.5, "mM", "ACH-000006"),
    ]
    panel, overlap, reasons, coverage = model_panel(
        keys, {("X", 2), ("Z", 1)}, {"ACH-000001", "ACH-000003"}, {"ACH-000001": "Lung", "ACH-000002": "Skin"}
    )
    assert panel == [("ACH-000001", "Lung")]
    assert coverage == [("X", 2, 1), ("Z", 1, 0)]
    assert overlap == [
        ("ACH-000001", "Lung", 1, "selected"),
        ("ACH-000002", "Skin", 1, "no_chronos"),
        ("ACH-000003", "", 1, "no_lineage"),
        ("NA", "", 1, "invalid_model_id"),
    ]
    assert dict(reasons) == {
        "invalid_dose_or_unit": 1,
        "not_selected_drug_plate": 1,
        "other_dose": 1,
        "selected_drug_plate": 5,
    }


def test_key_projection_resume_and_corrupt_inputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    upstream = tmp_path / "upstream.parquet"
    with duckdb.connect() as con:
        con.execute(
            """COPY (SELECT '2' AS plate, 'X' AS drug, 0.5::DOUBLE AS concentration,
                       'uM' AS concentration_unit, 'ACH-000001' AS Cell_ID_DepMap
                       FROM range(5)) TO ? (FORMAT parquet)""",
            [str(upstream)],
        )
    sha = hashlib.sha256(upstream.read_bytes()).hexdigest()
    row = {
        "path": "metadata/fixture.parquet",
        "source": "tahoe",
        "hash_type": "sha256",
        "checksum": sha,
        "url": upstream.as_uri(),
        "bytes": upstream.stat().st_size,
    }
    cache = tmp_path / "cache"
    expected = [["2", "X", 0.5, "uM", "ACH-000001"]]
    assert list(map(list, shard_keys(row, cache))) == expected
    assert source_file(row).exists()
    upstream.unlink()
    assert shard_keys(row, cache) == expected
    cached = cache / (sha + ".json")
    payload = json.loads(cached.read_text())
    payload["keys"] = "[]"
    cached.write_text(json.dumps(payload))
    assert list(map(list, shard_keys(row, cache))) == expected
    assert shard_keys(row, cache) == expected
    Path("data/raw/tahoe/metadata/fixture.parquet").write_bytes(b"bad")
    with pytest.raises(ValueError, match="File size mismatch"):
        source_file(row)


def test_depmap_ids_are_unique(tmp_path):
    model = tmp_path / "Model.csv"
    effect = tmp_path / "effect.csv"
    model.write_text("ModelID,OncotreeLineage\nACH-000001,Lung\n")
    effect.write_text(",X (1)\nACH-000001,0.2\n")
    assert depmap_models(model, effect) == ({"ACH-000001"}, {"ACH-000001": "Lung"})
    with effect.open("a") as file:
        file.write("ACH-000001,0.3\n")
    with pytest.raises(ValueError, match="Chronos ModelID"):
        depmap_models(model, effect)


def test_interrupted_shard_scan_resumes_without_double_counting(tmp_path, monkeypatch):
    from panel import census

    monkeypatch.chdir(tmp_path)
    rows = []
    for i, models in enumerate([["ACH-000001"], ["ACH-000001", "ACH-000002"]]):
        path = tmp_path / f"shard{i}.parquet"
        with duckdb.connect() as con:
            con.execute(
                """COPY (SELECT 2 AS plate, 'X' AS drug, 0.5::DOUBLE AS concentration,
                           'uM' AS concentration_unit, unnest(?) AS Cell_ID_DepMap)
                           TO ? (FORMAT parquet)""",
                [models, str(path)],
            )
        data = path.read_bytes()
        rows.append(
            {
                "path": path.name,
                "source": "tahoe",
                "hash_type": "sha256",
                "checksum": hashlib.sha256(data).hexdigest(),
                "url": path.as_uri(),
                "bytes": len(data),
            }
        )
    path.write_bytes(b"truncated")
    with pytest.raises(ValueError, match="File size mismatch"):
        census(rows)
    (tmp_path / "shard0.parquet").unlink()
    path.write_bytes(data)
    keys, audit = census(rows)
    assert len(keys) == 2
    assert [r[-1] for r in audit] == [1, 2]
