import hashlib
from pathlib import Path

import duckdb
import pytest

import explore as pipeline
from associations import conditions
from explore import explore
from fixtures.synthetic import write_fixture
from inputs import read_tsv, write_tsv


def test_exploratory_association_below_registered_threshold(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_fixture(tmp_path)
    path = tmp_path / "config/drug_targets.tsv"
    drugs = read_tsv(path)
    for row in drugs[-4:]:
        row["decision"] = "excluded"
    write_tsv(path, drugs[0].keys(), (r.values() for r in drugs))
    explore()
    out = tmp_path / "results/exploratory"
    assert not (tmp_path / "results/tables").exists()
    results = read_tsv(out / "summary.tsv")
    assert [r["metric"] for r in results] == ["L", "R"]
    for row in results:
        assert int(row["drugs"]) == 26 and int(row["drug_models"]) == 520
        assert float(row["median_rho"]) == pytest.approx(1)
        assert float(row["one_sided_p"]) == 0.0001
    assert read_tsv(out / "positive_control.tsv")[0]["status"] == "pass"


def test_extra_well_only_enters_repeat_comparisons(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_fixture(tmp_path)
    plates = read_tsv("config/plates.tsv")
    plates.append(dict(drug="D01", dose_um="0.5", plate="3", n_wells="1", decision="higher_plate"))
    write_tsv("config/plates.tsv", plates[0].keys(), (r.values() for r in plates))
    sources = read_tsv("config/sources.tsv")
    with duckdb.connect() as con:
        for row in sources:
            path = tmp_path / "fixture_sources" / Path(row["path"]).name
            if not path.name.startswith("train-"):
                continue
            extra = path.with_suffix(".repeated.parquet")
            con.execute(
                """COPY (WITH original AS (SELECT * FROM read_parquet(?))
                   SELECT * FROM original UNION ALL
                   SELECT * REPLACE ('3' AS plate, -log2FoldChange AS log2FoldChange)
                   FROM original WHERE drug='D01' AND concentration=0.5) TO ? (FORMAT PARQUET)""",
                [str(path), str(extra)],
            )
            row.update(
                url=extra.as_uri(),
                bytes=extra.stat().st_size,
                checksum=hashlib.sha256(extra.read_bytes()).hexdigest(),
            )
    write_tsv("config/sources.tsv", sources[0].keys(), (r.values() for r in sources))
    explore()
    out = tmp_path / "results/exploratory"
    assert len(read_tsv(out / "inputs/conditions.tsv")) == 600
    assert read_tsv(out / "gene_qc.tsv")[0]["primary_conditions"] == "600"
    assert len(read_tsv(out / "inputs/control_pairs.tsv")) == 225
    assert [float(r["median_rho"]) for r in read_tsv(out / "summary.tsv")] == pytest.approx([1, 1])
    (repeat,) = read_tsv(out / "repeat_plates.tsv")
    assert (repeat["drug"], repeat["plate_a"], repeat["plate_b"]) == ("D01", "1", "3")
    assert repeat["valid"] == "20"
    assert float(repeat["pearson"]) == pytest.approx(-1)
    assert float(repeat["rho_L"]) == pytest.approx(1)
    assert repeat["other_pearson"] == repeat["excess"] == ""


def test_unobserved_conditions_are_distinct_from_filtered_and_zero(tmp_path):
    inputs = tmp_path / "inputs"
    columns = ("drug", "plate", "model", "trt", "ctrl", "L", "R", "decision")
    rows = [("D", 2, "M1", 50, 50, 1, 0, "complete"), ("D", 2, "M2", 49, 100, "", "", "low_cell_counts")]
    write_tsv(inputs / "conditions.tsv", columns, rows)
    write_tsv(inputs / "genes.tsv", ("gene",), [("A",)])
    write_tsv(inputs / "gene_qc.tsv", ("selected", "primary_conditions"), [(1, 1)])
    models = ["M1", "M2", "M3"]
    (observed,) = conditions(tmp_path, {"D": 2}, models)
    assert observed["model"] == "M1" and observed["R"] == 0
    (missing,) = read_tsv(tmp_path / "missing_conditions.tsv")
    assert missing == dict(drug="D", plate="2", model="M3", decision="missing_condition")
    write_tsv(inputs / "conditions.tsv", columns, [*rows, rows[0]])
    with pytest.raises(ValueError, match="duplicate"):
        conditions(tmp_path, {"D": 2}, models)


def test_failed_resampling_keeps_published_tables(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    path = pipeline.OUT / "summary.tsv"
    path.parent.mkdir(parents=True)
    path.write_text("saved")

    def stop(folder):
        raise ValueError("incomplete")

    monkeypatch.setattr(pipeline, "explore", lambda folder: (folder / "summary.tsv").write_text("partial"))
    monkeypatch.setattr(pipeline, "estimate", stop)
    with pytest.raises(ValueError, match="incomplete"):
        pipeline.rebuild()
    assert path.read_text() == "saved"
    assert list(path.parent.iterdir()) == [path]
