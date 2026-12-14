import csv
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import stdev

import duckdb

from inputs import source_file, sources, write_tsv

FIELDS = ("symbol", "entrez", "panel_models", "finite_scores", "sample_sd", "decision")


def target_variation(path, models, symbols):
    if len(models) < 2 or len(set(models)) != len(models):
        raise ValueError("Invalid model panel size or duplicate model")
    panel = set(models)
    seen = set()
    columns = defaultdict(list)
    entrez_counts = Counter()
    scores = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as file:
        rows = csv.reader(file)
        header = next(rows)
        if header[0] != "":
            raise ValueError("Unexpected first column in the Chronos file")
        for idx, name in enumerate(header[1:], start=1):
            gene = re.fullmatch(r"(.+) \(([0-9]+)\)", name)
            if gene is None:
                raise ValueError(f"Invalid Chronos gene header: {name}")
            symbol, entrez = gene.groups()
            entrez_counts[entrez] += 1
            if symbol in symbols:
                columns[symbol].append((idx, entrez))
        unique = {
            s: matches[0]
            for s, matches in columns.items()
            if len(matches) == 1 and entrez_counts[matches[0][1]] == 1
        }
        for row in rows:
            model = row[0]
            if model not in panel:
                continue
            if model in seen or len(row) != len(header):
                raise ValueError(f"Invalid Chronos model row: {model}")
            seen.add(model)
            for symbol, (index, _) in unique.items():
                value = row[index]
                if value and value != "NA":
                    score = float(value)
                    if math.isfinite(score):
                        scores[symbol].append(score)
    if seen != panel:
        raise ValueError(f"Missing Chronos panel rows: {sorted(panel - seen)}")

    out = []
    for symbol in sorted(symbols):
        sd, entrez = None, ""
        values = scores[symbol]
        if symbol not in columns:
            decision = "no_gene_column"
        elif symbol not in unique:
            decision = "ambiguous_gene_column"
        else:
            entrez = unique[symbol][1]
            if len(values) == len(panel):
                sd = stdev(values)
                decision = "eligible" if sd >= 0.15 else "low_variation"
            else:
                decision = "incomplete_panel_scores"
        out.append((symbol, entrez, len(panel), len(values), sd, decision))
    return out


def build_variation():
    inputs = {r["path"]: r for r in sources()}
    drugs = source_file(inputs["metadata/drug_metadata.parquet"])
    targets = duckdb.read_parquet(str(drugs)).select("targets").fetchall()
    symbols = {g.strip() for (value,) in targets if value for g in value.split(",")}
    with Path("config/panel.tsv").open(encoding="utf-8", newline="") as file:
        models = [r["model_id"] for r in csv.DictReader(file, delimiter="\t")]
    effect = source_file(inputs["CRISPRGeneEffect.csv"])
    rows = target_variation(effect, models, symbols)
    write_tsv("results/tables/target_variation.tsv", FIELDS, rows)
    print(
        f"{len(models)} models, {len(rows)} Tahoe targets, {sum(r[-1] == 'eligible' for r in rows)} targets with sufficient variation"
    )
