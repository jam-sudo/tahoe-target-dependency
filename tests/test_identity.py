import pytest
from rdkit import Chem

from chemical_sources import PUBCHEM, ChemicalSources
from compound_identity import compatible, match_chembl, salt_parent


def test_cid_can_resolve_unspecified_but_not_contradictory_stereo():
    molecule = Chem.MolFromSmiles
    assert compatible(molecule("CC(O)F"), molecule("C[C@@H](O)F"))
    assert not compatible(molecule("C[C@H](O)F"), molecule("C[C@@H](O)F"))
    assert not compatible(molecule("F/C=C/F"), molecule("F/C=C\\F"))


def test_only_identified_counterions_are_removed():
    key = Chem.MolToInchiKey(Chem.MolFromSmiles("CN"))
    assert salt_parent(Chem.MolFromSmiles("C[NH3+].[Cl-]"), "X") == (key, "[Cl-]", False)
    assert salt_parent(Chem.MolFromSmiles("CN.CCO.Cl"), "X") == ("", "", True)
    assert salt_parent(Chem.MolFromSmiles("CN.NCCO"), "X") == ("", "", True)


def test_matches_keep_formulation_and_parent_separate():
    row = {"pubchem_inchikey": "salt", "active_inchikey": "base"}
    records = {"base": [{"molecule_chembl_id": "A", "molecule_hierarchy": {"parent_chembl_id": "A"}}]}
    assert match_chembl(row, records) == ("", "A", "salt_parent")
    records["salt"] = [{"molecule_chembl_id": "B", "molecule_hierarchy": {"parent_chembl_id": "A"}}]
    assert match_chembl(row, records) == ("B", "A", "exact_structure")
    records["salt"][0]["molecule_hierarchy"]["parent_chembl_id"] = "C"
    assert match_chembl(row, records) == ("B", "", "parent_conflict")


def test_recorded_response_replays_offline_and_detects_changes(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    url = PUBCHEM + "fixture"
    monkeypatch.setattr("chemical_sources.response_bytes", lambda url: b'{"CID":1}')
    api = ChemicalSources()
    assert api.get(url) == {"CID": 1}
    api.save()
    monkeypatch.setattr("chemical_sources.response_bytes", lambda url: pytest.fail(url))
    assert ChemicalSources().get(url) == {"CID": 1}
    next((tmp_path / "data/raw/pubchem").glob("*.json")).write_bytes(b'{"CID":2}')
    with pytest.raises(ValueError, match="Checksum"):
        ChemicalSources().get(url)
