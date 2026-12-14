import ast
import re
from collections import Counter, defaultdict

import duckdb

from inputs import source_file, sources, write_tsv

DOSES = (0.05, 0.5, 5.0)


def plate_number(value: str | int) -> int | None:
    match = re.fullmatch(r"(?:plate)?([1-9][0-9]*)", str(value))
    return int(match[1]) if match else None


def dose_um(value: object, unit: object) -> float | None:
    if unit not in ("uM", "µM", "μM") or not (type(value) is float or type(value) is int):
        return None
    return next((dose for dose in DOSES if abs(value - dose) <= 0.00001), None)


def treatment(text: str) -> tuple[str, object, object] | None:
    try:
        parts = ast.literal_eval(text)
    except (TypeError, ValueError, SyntaxError):
        return None
    if not isinstance(parts, list) or len(parts) != 1:
        return None
    entry = parts[0]
    if not isinstance(entry, tuple) or len(entry) != 3 or not isinstance(entry[0], str):
        return None
    return entry


def select_plates(samples, drugs):
    """Pick the first single-well plate at each dose, reserving plate 14 for repeats."""
    originals = defaultdict(set)
    for name in drugs:
        originals[name.strip()].add(name)

    seen = {}
    wells = defaultdict(Counter)
    excluded = []
    for sample, plate_text, original, text in samples:
        if not sample:
            raise ValueError("Missing sample ID")
        record = (plate_text, original, text)
        if sample in seen:
            if seen[sample] != record:
                raise ValueError(f"Conflicting sample key: {sample}")
            continue
        seen[sample] = record
        plate = plate_number(plate_text)
        entry = treatment(text)
        name = original.strip() if original else ""
        dose = None
        if plate is None:
            reason = "invalid_plate"
        elif entry is None:
            reason = "invalid_or_multiple_treatments"
        elif entry[0].strip() != name:
            reason = "drug_name_conflict"
        elif name == "DMSO_TF":
            reason = "vehicle"
        elif len(originals.get(name, ())) != 1:
            reason = "unmapped_or_ambiguous_drug"
        else:
            dose = dose_um(entry[1], entry[2])
            reason = "invalid_dose_or_unit" if dose is None else ""
        if reason:
            excluded.append((sample, plate_text, original, text, reason))
        else:
            wells[name, dose][plate] += 1

    rows = []
    for name, dose in sorted(wells):
        counts = wells[name, dose]
        eligible = [p for p, n in counts.items() if p != 14 and n == 1]
        selected = min(eligible, default=None)
        for plate, n in sorted(counts.items()):
            if plate == selected:
                reason = "selected"
            elif plate == 14:
                reason = "replicate_plate"
            elif n != 1:
                reason = "multiple_wells"
            else:
                reason = "higher_plate"
            rows.append((name, dose, plate, n, reason))
    return rows, sorted(excluded)


def plates():
    files = {r["path"]: r for r in sources() if r["source"] == "tahoe"}
    sample_path = source_file(files["metadata/sample_metadata.parquet"])
    drug_path = source_file(files["metadata/drug_metadata.parquet"])
    samples = duckdb.read_parquet(str(sample_path)).select("sample, plate, drug, drugname_drugconc")
    drugs = duckdb.read_parquet(str(drug_path)).select("drug")
    selected, excluded = select_plates(samples.fetchall(), [name for (name,) in drugs.fetchall()])
    write_tsv("config/plates.tsv", ("drug", "dose_um", "plate", "n_wells", "decision"), selected)
    write_tsv(
        "results/tables/sample_exclusions.tsv",
        ("sample", "plate", "drug_original", "drugname_drugconc", "reason"),
        excluded,
    )
