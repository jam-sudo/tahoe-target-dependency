from inputs import read_tsv, write_tsv


REGISTRATION = "7ad12ec5b53bf0575bb0ae42e89b105801025d96"
METHODS = ("plate_vehicle", "replicate_unit", "unshrunk_coefficient_and_se")


def first_gate(drugs, panel, methods):
    statuses = {r["criterion"]: r["status"] for r in methods}
    if len(methods) != len(METHODS) or set(statuses) != set(METHODS):
        raise ValueError("DE 방법 근거표 누락 또는 중복")
    if not set(statuses.values()) <= {"confirmed", "unconfirmed"}:
        raise ValueError("DE 방법 판정값 오류")
    if not drugs or len({r["drug"] for r in drugs}) != len(drugs):
        raise ValueError("처리명이 없거나 중복됨")
    if not panel or len({r["model_id"] for r in panel}) != len(panel):
        raise ValueError("패널 모델이 없거나 중복됨")
    eligible = [r for r in drugs if r["decision"] == "eligible"]
    parents = {r["parent_chembl_id"] for r in eligible}
    if "" in parents or len(parents) != len(eligible):
        raise ValueError("채택한 제형의 parent 누락 또는 중복")
    missing = [criterion for criterion in METHODS if statuses[criterion] != "confirmed"]
    reasons = (["unconfirmed_de_method"] if missing else []) + (["insufficient_parents"] if len(parents) < 30 else [])
    return {"registration_sha": REGISTRATION, "panel_models": len(panel), "eligible_parents": len(parents),
            "unique_targets": len({r["entrez"] for r in eligible}), "minimum_parents": 30,
            "unconfirmed_methods": "|".join(missing), "reasons": "|".join(reasons),
            "status": "hold" if reasons else "ready_for_profiles"}


if __name__ == "__main__":
    gate = first_gate(read_tsv("config/drug_targets.tsv"), read_tsv("config/panel.tsv"), read_tsv("config/de_methods.tsv"))
    write_tsv("results/tables/first_gate.tsv", gate.keys(), [gate.values()])
    print(f"{gate['status']}, 적격 모화합물 {gate['eligible_parents']}개, 하한 {gate['minimum_parents']}개")
