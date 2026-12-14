from typing import TypedDict

from inputs import Row, read_tsv, write_tsv

REGISTRATION = "7ad12ec5b53bf0575bb0ae42e89b105801025d96"
METHOD_NOTES = {
    "plate_vehicle": "The plate and cell line matching of vehicle controls remains unclear.",
    "replicate_unit": "The unit of replication remains unclear.",
    "unshrunk_coefficient_and_se": "I could not verify that log2FoldChange is unshrunk and lfcSE is its standard error.",
}
METHODS = tuple(METHOD_NOTES)


class CohortDecision(TypedDict):
    registration_sha: str
    panel_models: int
    eligible_parents: int
    unique_targets: int
    minimum_parents: int
    unconfirmed_methods: str
    reasons: str
    status: str


def first_gate(drugs: list[Row], panel: list[Row], methods: list[Row]) -> CohortDecision:
    """Check parent count and DE provenance before reading response values."""
    statuses = {r["criterion"]: r["status"] for r in methods}
    if len(methods) != len(METHODS) or set(statuses) != set(METHODS):
        raise ValueError("Missing or duplicate DE method evidence")
    if not set(statuses.values()) <= {"confirmed", "unconfirmed"}:
        raise ValueError("Invalid DE method status")
    if not drugs or len({r["drug"] for r in drugs}) != len(drugs):
        raise ValueError("Missing or duplicate treatment name")
    if not panel or len({r["model_id"] for r in panel}) != len(panel):
        raise ValueError("Missing or duplicate panel model")
    eligible = [r for r in drugs if r["decision"] == "eligible"]
    parents = {r["parent_chembl_id"] for r in eligible}
    if "" in parents or len(parents) != len(eligible):
        raise ValueError("Missing or duplicate parent compound among eligible formulations")
    missing = [criterion for criterion in METHODS if statuses[criterion] != "confirmed"]
    reasons = (["unconfirmed_de_method"] if missing else []) + (
        ["insufficient_parents"] if len(parents) < 30 else []
    )
    return {
        "registration_sha": REGISTRATION,
        "panel_models": len(panel),
        "eligible_parents": len(parents),
        "unique_targets": len({r["entrez"] for r in eligible}),
        "minimum_parents": 30,
        "unconfirmed_methods": "|".join(missing),
        "reasons": "|".join(reasons),
        "status": "hold" if reasons else "ready_for_profiles",
    }


if __name__ == "__main__":
    gate = first_gate(
        read_tsv("config/drug_targets.tsv"), read_tsv("config/panel.tsv"), read_tsv("config/de_methods.tsv")
    )
    write_tsv("results/tables/first_gate.tsv", gate.keys(), [gate.values()])
    decision = "on hold" if gate["status"] == "hold" else "ready for profiles"
    print(
        f"Cohort {decision} ({gate['eligible_parents']} eligible parent compounds, minimum {gate['minimum_parents']})."
    )
    for key in gate["unconfirmed_methods"].split("|"):
        if key:
            print(METHOD_NOTES[key])
