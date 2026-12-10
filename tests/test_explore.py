import pytest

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
