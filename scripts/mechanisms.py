from collections import defaultdict

import duckdb

from chemical_sources import ChemicalSources
from inputs import read_tsv, source_file, sources, write_tsv

MECHANISM_FIELDS = (
    "mec_id",
    "molecule_chembl_id",
    "parent_molecule_chembl_id",
    "target_chembl_id",
    "action_type",
    "variant_sequence",
    "mechanism_of_action",
    "mechanism_refs",
    "direct_interaction",
)
TARGET_FIELDS = ("target_chembl_id", "organism", "target_type", "target_components")


def mechanism_records(identity):
    api = ChemicalSources()
    by_id = {}
    for field, key in (
        ("parent_molecule_chembl_id", "parent_chembl_id"),
        ("molecule_chembl_id", "molecule_chembl_id"),
    ):
        ids = {r[key] for r in identity if r[key]}
        for record in api.records("mechanism", field, ids, MECHANISM_FIELDS):
            if record[field] not in ids or by_id.setdefault(record["mec_id"], record) != record:
                raise ValueError(f"Inconsistent ChEMBL mechanism record: {record['mec_id']}")
    target_ids = {r["target_chembl_id"] for r in by_id.values() if r["target_chembl_id"]}
    targets = api.records("target", "target_chembl_id", target_ids, TARGET_FIELDS)
    by_target = {r["target_chembl_id"]: r for r in targets}
    if set(by_target) != target_ids or len(by_target) != len(targets):
        raise ValueError("Missing or duplicate ChEMBL target")
    api.save()
    return by_id, by_target


def component_symbols(component, kind):
    return {s["component_synonym"] for s in component["target_component_synonyms"] if s["syn_type"] == kind}


def mechanism_decision(records, targets, symbol):
    if not records:
        return "no_mechanism"
    matched = [targets.get(r["target_chembl_id"]) for r in records]
    if any(not t or not t["organism"] for t in matched):
        return "unresolved_mechanism_target"
    human = [(r, t) for r, t in zip(records, matched, strict=True) if t["organism"] == "Homo sapiens"]
    if not human:
        return "no_human_target"
    if len({t["target_chembl_id"] for _, t in human}) > 1:
        return "multiple_human_targets"
    t = human[0][1]
    if t["target_type"] != "SINGLE PROTEIN" or len(t["target_components"]) != 1:
        return "not_single_protein"
    component = t["target_components"][0]
    if component["component_type"] != "PROTEIN" or not component["accession"]:
        return "unresolved_component"
    if any(r["action_type"] not in {"INHIBITOR", "ANTAGONIST"} for r, _ in human):
        return "ineligible_action"
    approved = component_symbols(component, "GENE_SYMBOL")
    aliases = component_symbols(component, "GENE_SYMBOL_OTHER")
    if len(approved) != 1 or symbol not in approved | aliases:
        return "gene_mismatch"
    if not any(
        ref["ref_url"] and ref["ref_type"] in {"PubMed", "PMC", "DOI", "FDA", "EMA", "DailyMed"}
        for r, _ in human
        for ref in r["mechanism_refs"]
    ):
        return "original_reference_review"
    return "matched"


def joined(values):
    return "|".join(sorted({str(v) for v in values if v is not None and v != ""}))


def mechanism_evidence(records, targets):
    for r in sorted(records.values(), key=lambda r: r["mec_id"]):
        t = targets.get(r["target_chembl_id"], {})
        components = t.get("target_components", [])
        refs = r["mechanism_refs"]
        yield (
            r["mec_id"],
            r["molecule_chembl_id"],
            r["parent_molecule_chembl_id"],
            r["target_chembl_id"],
            t.get("organism"),
            t.get("target_type"),
            len(components),
            joined(c["accession"] for c in components),
            joined(g for c in components for g in component_symbols(c, "GENE_SYMBOL")),
            joined(g for c in components for g in component_symbols(c, "GENE_SYMBOL_OTHER")),
            (r["variant_sequence"] or {}).get("mutation"),
            r["action_type"],
            r["direct_interaction"],
            joined(ref["ref_url"] for ref in refs),
            f"https://www.ebi.ac.uk/chembl/api/data/mechanism/{r['mec_id']}.json",
        )


def select_formulations(rows):
    groups = {}
    for row in rows:
        if row["decision"] == "eligible":
            groups.setdefault(row["parent_chembl_id"], []).append(row)
    for parent, forms in groups.items():
        forms.sort(key=lambda r: (r["molecule_chembl_id"] != parent, r["drug"]))
        for row in forms:
            row["selected_formulation"] = forms[0]["drug"]
        for row in forms[1:]:
            row["decision"] = "duplicate_parent"


def curate():
    identity = read_tsv("config/compound_identity.tsv")
    by_id, targets = mechanism_records(identity)
    for ref in read_tsv("config/mechanism_references.tsv"):
        r = by_id[int(ref["mechanism_id"])]
        if ref["target_id"] != r["target_chembl_id"]:
            raise ValueError(f"Reference and ChEMBL target mismatch: {ref['drug']}")
        r["mechanism_refs"].append(ref)
    by_parent, by_molecule = defaultdict(set), defaultdict(set)
    for mid, r in by_id.items():
        by_parent[r["parent_molecule_chembl_id"]].add(mid)
        by_molecule[r["molecule_chembl_id"]].add(mid)
    source = next(r for r in sources() if r["path"] == "metadata/drug_metadata.parquet")
    metadata = duckdb.read_parquet(str(source_file(source))).select('drug, targets, "moa-fine"').fetchall()
    annotations = {d.strip(): (g or "", moa or "") for d, g, moa in metadata}
    if len(annotations) != len(identity) or set(annotations) != {r["drug"] for r in identity}:
        raise ValueError("Treatment name mapping mismatch")
    plates = {
        r["drug"]: r["plate"]
        for r in read_tsv("config/plates.tsv")
        if r["dose_um"] == "0.5" and r["decision"] == "selected"
    }
    coverage = {
        (r["drug"], r["plate"]): int(r["panel_models_observed"])
        for r in read_tsv("results/tables/primary_coverage.tsv")
    }
    if set(plates.items()) != set(coverage):
        raise ValueError("Primary plate and observed model keys differ")
    variation = {r["symbol"]: r for r in read_tsv("results/tables/target_variation.tsv")}
    rows = []
    for row in identity:
        drug = row["drug"]
        gene, moa = annotations[drug]
        n_models = coverage.get((drug, plates.get(drug)), 0)
        p, m = row["parent_chembl_id"], row["molecule_chembl_id"]
        mids = sorted(by_parent.get(p, set()) | by_molecule.get(m, set()))
        records = [by_id[i] for i in mids]
        single = bool(gene) and "," not in gene
        v = variation[gene] if single else {}
        mechanism = mechanism_decision(records, targets, gene) if p and single else "not_applicable"
        if not gene:
            decision = "no_tahoe_target"
        elif not single:
            decision = "multiple_tahoe_targets"
        elif drug not in plates:
            decision = "no_primary_plate"
        elif not p:
            decision = row["identity_decision"]
        elif v["decision"] != "eligible":
            decision = v["decision"]
        elif n_models < 20:
            decision = "insufficient_model_keys"
        elif mechanism != "matched":
            decision = mechanism
        else:
            decision = "eligible"
        row.update(
            tahoe_targets=gene,
            moa_fine=moa,
            primary_plate=plates.get(drug, ""),
            panel_models_observed=str(n_models),
            entrez=v.get("entrez", ""),
            sample_sd=v.get("sample_sd", ""),
            variation_decision=v.get("decision", ""),
            mechanism_decision=mechanism,
            mechanism_ids=joined(mids),
            target_ids=joined(r["target_chembl_id"] for r in records),
            actions=joined(r["action_type"] for r in records),
            selected_formulation="",
            decision=decision,
        )
        rows.append(row)
    select_formulations(rows)
    fields = (
        "drug",
        "pubchem_cid",
        "molecule_chembl_id",
        "parent_chembl_id",
        "identity_decision",
        "moa_fine",
        "tahoe_targets",
        "entrez",
        "primary_plate",
        "panel_models_observed",
        "sample_sd",
        "variation_decision",
        "mechanism_ids",
        "target_ids",
        "actions",
        "mechanism_decision",
        "selected_formulation",
        "decision",
    )
    write_tsv(
        "results/tables/mechanism_evidence.tsv",
        (
            "mechanism_id",
            "molecule_id",
            "parent_id",
            "target_id",
            "organism",
            "target_type",
            "n_components",
            "accessions",
            "gene_symbols",
            "gene_aliases",
            "mutation",
            "action",
            "direct_interaction",
            "reference_urls",
            "record_url",
        ),
        mechanism_evidence(by_id, targets),
    )
    write_tsv("config/drug_targets.tsv", fields, ([r[k] for k in fields] for r in rows))
    print(
        f"{len(by_id)} ChEMBL mechanisms, {sum(r['decision'] == 'eligible' for r in rows)} eligible parent compounds"
    )


if __name__ == "__main__":
    curate()
