from copy import deepcopy

import pytest

from chemical_sources import ChemicalSources
from mechanisms import mechanism_decision, select_formulations


def test_human_records_must_agree_on_action_component_and_gene():
    record = {
        "target_chembl_id": "T",
        "action_type": "INHIBITOR",
        "mechanism_refs": [{"ref_url": "https://pubmed.ncbi.nlm.nih.gov/1/", "ref_type": "PubMed"}],
    }
    component = {
        "accession": "P",
        "component_type": "PROTEIN",
        "target_component_synonyms": [
            {"syn_type": "GENE_SYMBOL", "component_synonym": "G"},
            {"syn_type": "GENE_SYMBOL_OTHER", "component_synonym": "OLD"},
        ],
    }
    target = {
        "target_chembl_id": "T",
        "organism": "Homo sapiens",
        "target_type": "SINGLE PROTEIN",
        "target_components": [component],
    }
    targets = {
        "T": target,
        "M": dict(target, organism="Mus musculus", target_chembl_id="M"),
        "U": dict(target, target_chembl_id="U"),
    }
    assert mechanism_decision([record, record], targets, "G") == "matched"
    assert mechanism_decision([record, dict(record, target_chembl_id="M")], targets, "OLD") == "matched"
    assert (
        mechanism_decision([record, dict(record, target_chembl_id="U")], targets, "G")
        == "multiple_human_targets"
    )
    assert (
        mechanism_decision([record, dict(record, target_chembl_id=None)], targets, "G")
        == "unresolved_mechanism_target"
    )
    assert (
        mechanism_decision([record, dict(record, action_type="AGONIST")], targets, "G") == "ineligible_action"
    )
    assert mechanism_decision([record], targets, "GG") == "gene_mismatch"
    assert mechanism_decision([dict(record, mechanism_refs=[])], targets, "G") == "original_reference_review"
    targets["T"] = dict(target, target_components=[component, deepcopy(component)])
    assert mechanism_decision([record], targets, "G") == "not_single_protein"


def test_parent_selection_prioritizes_eligible_parent_then_name():
    def form(name, molecule, parent, eligible=True):
        return dict(
            drug=name,
            molecule_chembl_id=molecule,
            parent_chembl_id=parent,
            decision="eligible" if eligible else "no_primary_plate",
            selected_formulation="",
        )

    rows = [
        form("A", "Q", "P"),
        form("Z", "P", "P"),
        form("C", "R", "Q"),
        form("B", "", "Q"),
        form("D", "Q", "Q", False),
    ]
    select_formulations(rows)
    assert [r["selected_formulation"] for r in rows] == ["Z", "Z", "B", "B", ""]
    assert [r["drug"] for r in rows if r["decision"] == "eligible"] == ["Z", "B"]


def test_incomplete_api_page_cannot_mean_no_mechanism(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    api = ChemicalSources()
    monkeypatch.setattr(
        api, "get", lambda u: {"mechanisms": [], "page_meta": {"next": None, "offset": 0, "total_count": 1}}
    )
    with pytest.raises(ValueError, match="Missing ChEMBL records"):
        api.records("mechanism", "molecule_chembl_id", ["P"], ["mec_id"])
