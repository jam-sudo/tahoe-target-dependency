from collections import defaultdict
from pathlib import Path

import duckdb
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

from chemical_sources import PUBCHEM, ChemicalSources
from inputs import source_file, sources, write_tsv

FIELDS = (
    "drug",
    "drug_original",
    "pubchem_cid",
    "pubchem_inchikey",
    "active_inchikey",
    "salt_components",
    "molecule_chembl_id",
    "parent_chembl_id",
    "pubchem_url",
    "chembl_url",
    "identity_decision",
)
# Only remove known counterions. Other components may be active.
SALT_SMILES = (
    "O",
    "Cl",
    "[Cl-]",
    "Br",
    "[Br-]",
    "[Na+]",
    "[K+]",
    "[Ca+2]",
    "[Mg+2]",
    "CS(=O)(=O)O",
    "Cc1ccc(S(=O)(=O)O)cc1",
    "O=C(O)/C=C/C(=O)O",
    "O=C(O)/C=C\\C(=O)O",
    "O=C(O)C=CC(=O)O",
    "O=S(=O)(O)O",
    "O=S(=O)([O-])O",
    "O=P(O)(O)O",
    "CC(=O)O",
    "O=S(=O)(O)CCO",
    "O=C(O)C(=O)O",
    "O=C(O)CC(O)(CC(=O)O)C(=O)O",
)
SALT_KEYS = {Chem.MolToInchiKey(Chem.MolFromSmiles(s)) for s in SALT_SMILES}
FORMULATION_COMPONENT = {
    "Cabozantinib (S-malate)": "C([C@@H](C(=O)O)O)C(=O)O",
    "Dapagliflozin ((2S)-1,2-propanediol, hydrate)": "C[C@@H](CO)O",
    "Diammonium Glycyrrhizinate": "N",
    "Niclosamide (olamine)": "NCCO",
    "Perindopril (erbumine)": "CC(C)(C)N",
}


def salt_parent(molecule, name):
    fragments = Chem.GetMolFrags(molecule, asMols=True)
    if len(fragments) == 1:
        return "", "", False
    active = {}
    salts = []
    allowed = SALT_KEYS
    if name in FORMULATION_COMPONENT:
        allowed = allowed | {Chem.MolToInchiKey(Chem.MolFromSmiles(FORMULATION_COMPONENT[name]))}
    for frag in fragments:
        key = Chem.MolToInchiKey(frag)
        if key in allowed:
            salts.append(Chem.MolToSmiles(frag))
        else:
            active[key] = frag
    if len(active) != 1 or not salts:
        return "", "", True
    parent = rdMolStandardize.Uncharger().uncharge(next(iter(active.values())))
    return Chem.MolToInchiKey(parent), ".".join(sorted(salts)), False


def compatible(tahoe, pubchem):
    if tahoe is None or pubchem is None:
        return False
    left = Chem.MolToInchiKey(tahoe)
    right = Chem.MolToInchiKey(pubchem)
    return bool(
        left
        and right
        and (
            left == right
            or (
                left.split("-")[0] == right.split("-")[0]
                and tahoe.GetNumAtoms() == pubchem.GetNumAtoms()
                and tahoe.GetNumBonds() == pubchem.GetNumBonds()
                and pubchem.HasSubstructMatch(tahoe, useChirality=True)
            )
        )
    )


def compound_properties(api, cids):
    properties = {}
    ids = sorted(set(cids))
    for start in range(0, len(ids), 30):
        batch = ids[start : start + 30]
        url = PUBCHEM + "compound/cid/" + ",".join(map(str, batch)) + "/property/InChIKey,SMILES/JSON"
        records = api.get(url)["PropertyTable"]["Properties"]
        if sorted(r["CID"] for r in records) != batch:
            raise ValueError(f"Missing or duplicate PubChem CID: {url}")
        properties.update((r["CID"], r) for r in records)
    return properties


def match_chembl(row, by_key):
    full = by_key.get(row["pubchem_inchikey"], [])
    parent = by_key.get(row["active_inchikey"], [])
    if len(full) > 1 or len(parent) > 1:
        return "", "", "ambiguous_structure"
    if not full and not parent:
        return "", "", "no_structure_match"
    record = (full or parent)[0]
    mol_id = record["molecule_chembl_id"]
    parent_id = (record["molecule_hierarchy"] or {}).get("parent_chembl_id", "")
    if not parent_id:
        return mol_id, "", "missing_parent"
    if full and parent:
        parent_of_active = (parent[0]["molecule_hierarchy"] or {}).get("parent_chembl_id")
        if parent_of_active != parent_id:
            return mol_id, "", "parent_conflict"
    if not full and parent_id != mol_id:
        return "", "", "active_structure_requires_review"
    # A match to the active moiety alone does not identify the tested salt.
    return (mol_id if full else ""), parent_id, ("exact_structure" if full else "salt_parent")


def build_identity():
    api = ChemicalSources()
    metadata = next(r for r in sources() if r["path"] == "metadata/drug_metadata.parquet")
    drugs = (
        duckdb.read_parquet(str(source_file(metadata)))
        .select("drug, pubchem_cid, canonical_smiles")
        .fetchall()
    )
    if len({name.strip() for name, _, _ in drugs}) != len(drugs):
        raise ValueError("Treatment names collide after normalization")
    props = compound_properties(api, (int(cid) for _, cid, _ in drugs if cid is not None))
    rows = []
    for name, cid, smiles in sorted(drugs):
        row = dict.fromkeys(FIELDS, "")
        row.update(drug=name.strip(), drug_original=name)
        rows.append(row)
        if cid is None or not smiles:
            row["identity_decision"] = "missing_cid_or_structure"
            continue
        cid = int(cid)
        prop = props[cid]
        molecule = Chem.MolFromSmiles(prop["SMILES"])
        row.update(
            pubchem_cid=str(cid),
            pubchem_inchikey=prop["InChIKey"],
            pubchem_url=f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
        )
        if molecule is None or Chem.MolToInchiKey(molecule) != prop["InChIKey"]:
            row["identity_decision"] = "pubchem_structure_conflict"
        elif not compatible(Chem.MolFromSmiles(smiles), molecule):
            row["identity_decision"] = "tahoe_structure_conflict"
        else:
            parent, salts, mixture = salt_parent(molecule, row["drug"])
            row.update(active_inchikey=parent, salt_components=salts)
            if mixture:
                row["identity_decision"] = "unresolved_components"
    keys = {
        r[c]
        for r in rows
        if not r["identity_decision"]
        for c in ("pubchem_inchikey", "active_inchikey")
        if r[c]
    }
    molecules = api.records(
        "molecule",
        "molecule_structures__standard_inchi_key",
        keys,
        ("molecule_chembl_id", "molecule_hierarchy", "molecule_structures"),
    )
    by_key = defaultdict(list)
    for record in molecules:
        by_key[record["molecule_structures"]["standard_inchi_key"]].append(record)
    for row in rows:
        if row["identity_decision"]:
            continue
        mol, parent, status = match_chembl(row, by_key)
        row.update(molecule_chembl_id=mol, parent_chembl_id=parent, identity_decision=status)
        if mol or parent:
            row["chembl_url"] = f"https://www.ebi.ac.uk/chembl/api/data/molecule/{mol or parent}.json"
    api.save()
    write_tsv(Path("config/compound_identity.tsv"), FIELDS, ([r[k] for k in FIELDS] for r in rows))
    print(
        f"RDKit {rdBase.rdkitVersion} matched {sum(bool(r['parent_chembl_id']) for r in rows)} of {len(rows)} treatment names to parent compounds"
    )


if __name__ == "__main__":
    build_identity()
