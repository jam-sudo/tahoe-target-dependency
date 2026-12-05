import runpy
from pathlib import Path

import pytest


module = runpy.run_path(str(Path(__file__).resolve().parents[1] / "scripts/02_targets.py"))
select_plates = module["select_plates"]


def test_wells_vehicles_and_replicates():
    drug = "Trametinib (DMSO_TF solvate)"
    def sample(s, p, n, dose=0.500000001):
        return s, p, n, repr([(n, dose, "μM")])

    rows = [sample("a", "plate2", drug + " "), sample("a", "plate2", drug + " "),
            sample("b", 2, drug), sample("c", "3", drug), sample("d", "plate4", drug),
            sample("e", "14", drug), sample("f", "1", "DMSO_TF", 0), sample("g", 1, drug, 0.51)]
    plates, excluded = select_plates(rows, [drug])
    assert plates == [(drug, 0.5, 2, 2, "multiple_wells"), (drug, 0.5, 3, 1, "selected"),
                      (drug, 0.5, 4, 1, "higher_plate"), (drug, 0.5, 14, 1, "replicate_plate")]
    assert [r[-1] for r in excluded] == ["vehicle", "invalid_dose_or_unit"]


def test_key_conflicts_and_combinations():
    row = ("a", "plate1", "X", "[('X',0.05,'uM')]")
    with pytest.raises(ValueError, match="표본 키 충돌"):
        select_plates([row, ("a", "plate2", *row[2:])], ["X"])
    rows, excluded = select_plates([row, ("b", "1", "X", "[('X',1,'uM'),('Y',1,'uM')]")], ["X", " X"])
    assert not rows
    assert [r[-1] for r in excluded] == ["unmapped_or_ambiguous_drug", "invalid_or_multiple_treatments"]
