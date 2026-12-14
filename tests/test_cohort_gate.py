import pytest

from cohort_gate import METHODS, first_gate


def test_gate_records_independent_failures_and_admits_exact_threshold():
    drugs = [
        dict(drug=str(i), parent_chembl_id=str(i), decision="eligible", entrez=str(i % 2)) for i in range(30)
    ]
    panel = [{"model_id": "ACH-000001"}]
    methods = [dict(criterion=k, status="confirmed") for k in METHODS]
    assert first_gate(drugs, panel, methods)["status"] == "ready_for_profiles"
    assert first_gate(drugs[:-1], panel, methods)["reasons"] == "insufficient_parents"
    methods[-1]["status"] = "unconfirmed"
    assert first_gate(drugs, panel, methods)["reasons"] == "unconfirmed_de_method"
    gate = first_gate(drugs[:-1], panel, methods)
    assert gate["reasons"] == "unconfirmed_de_method|insufficient_parents"
    assert gate["unconfirmed_methods"] == METHODS[-1]
    assert gate["unique_targets"] == 2
    with pytest.raises(ValueError, match="DE method evidence"):
        first_gate(drugs, panel, methods[:1])
