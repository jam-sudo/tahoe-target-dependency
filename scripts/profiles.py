from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from cohort_gate import first_gate
from inputs import read_tsv, source_file, temporary_path, write_tsv
from profile_shards import project_shards
from responses import build_responses


def group_model(con, projections, model):
    con.execute(
        """CREATE OR REPLACE TEMP TABLE entries AS
        SELECT drug,dose,plate,model,selected,repeated,gene,first(base) AS base,first(lfc) AS lfc,
               first(se) AS se,first(trt) AS trt,first(ctrl) AS ctrl,count(*) AS raw_rows,
               count(DISTINCT (base,lfc,se,trt,ctrl))>1 AS conflict
        FROM read_parquet(?) WHERE model=? GROUP BY drug,dose,plate,model,selected,repeated,gene""",
        [projections, model],
    )
    con.execute("""CREATE OR REPLACE TEMP TABLE conditions AS
        SELECT drug,dose,plate,model,selected,repeated, min(trt) AS trt,min(ctrl) AS ctrl,
               sum(raw_rows) AS raw_rows,count(*) AS gene_keys,
               CASE WHEN bool_or(conflict) THEN 'conflicting_gene_rows'
                    WHEN count(trt)<>count(*) OR count(ctrl)<>count(*) OR min(trt)<>max(trt)
                         OR min(ctrl)<>max(ctrl) THEN 'inconsistent_cell_counts'
                    WHEN min(trt)<50 OR min(ctrl)<50 THEN 'low_cell_counts'
                    ELSE 'usable' END AS decision
        FROM entries GROUP BY drug,dose,plate,model,selected,repeated""")


def fixed_genes(con, references, denominator, gene_metadata):
    con.execute(
        """CREATE TEMP TABLE symbols AS
        SELECT gene_symbol AS gene, min(ensembl_id) AS ensembl_id FROM read_parquet(?)
        WHERE gene_symbol IS NOT NULL AND gene_symbol <> '' AND ensembl_id IS NOT NULL AND ensembl_id <> ''
        GROUP BY gene_symbol HAVING count(DISTINCT ensembl_id)=1""",
        [str(gene_metadata)],
    )
    candidates = []
    for bucket in range(16):
        candidates.extend(
            con.execute(
                """SELECT gene, ensembl_id, median(base) FILTER (WHERE isfinite(base)) AS med,
                   count(*) FILTER (WHERE qualifies) AS n FROM read_parquet(?) JOIN symbols USING (gene)
            WHERE hash(gene)%16=? GROUP BY gene,ensembl_id HAVING 100*n >= 95*?""",
                [references, bucket, denominator],
            ).fetchall()
        )
    return sorted(candidates, key=lambda r: (-r[2], r[0]))


def extract_profiles(con, projections, models, gene_metadata, working, derived, tables):
    references, counts, qc, parts = [], Counter(), [], []
    paths_by_model = {}
    for model, path in con.execute(
        "SELECT DISTINCT model, filename FROM read_parquet(?, filename=true) ORDER BY model, filename",
        [projections],
    ).fetchall():
        paths_by_model.setdefault(model, []).append(path)
    primary_conditions = 0
    for i, model in enumerate(models):
        group_model(con, paths_by_model.get(model, projections[:1]), model)
        primary_conditions += con.execute("""SELECT count(*) FROM conditions
            WHERE selected AND dose=0.5 AND decision='usable'""").fetchone()[0]
        for decision, n in con.execute(
            "SELECT decision,count(*) FROM conditions GROUP BY decision"
        ).fetchall():
            counts[decision] += n
        path = str(working / f"reference-{i}.parquet")
        con.execute(
            """COPY (SELECT e.gene,e.base,isfinite(e.base) AND e.base>=10 AND isfinite(e.lfc)
                    AND isfinite(e.se) AND e.se>0 AS qualifies FROM entries e JOIN conditions c
                    USING(drug,dose,plate,model) WHERE c.selected AND c.dose=0.5 AND c.decision='usable')
                    TO ? (FORMAT PARQUET, COMPRESSION ZSTD)""",
            [path],
        )
        references.append(path)
    candidates = fixed_genes(con, references, primary_conditions, gene_metadata)
    genes = candidates[:1000]
    annotated = con.execute("SELECT count(*) FROM symbols").fetchone()[0]
    write_tsv(
        tables / "gene_qc.tsv",
        ("primary_conditions", "unique_symbols", "below_coverage", "above_cap", "selected"),
        [
            (
                primary_conditions,
                annotated,
                annotated - len(candidates),
                len(candidates) - len(genes),
                len(genes),
            )
        ],
    )
    write_tsv(
        derived / "genes.tsv",
        ("gene", "ensembl_id", "median_base", "qualifying_conditions", "primary_conditions"),
        [(*r, primary_conditions) for r in genes],
    )
    if len(genes) < 500:
        return "insufficient_genes", len(genes), counts

    con.execute("CREATE TEMP TABLE fixed(gene VARCHAR PRIMARY KEY, idx INTEGER)")
    con.executemany("INSERT INTO fixed VALUES (?,?)", [(r[0], i) for i, r in enumerate(genes)])
    for i, model in enumerate(models):
        group_model(con, paths_by_model.get(model, projections[:1]), model)
        con.execute(
            """CREATE OR REPLACE TEMP TABLE vectors AS
            SELECT drug,dose,plate,model,list(e.lfc::DOUBLE ORDER BY idx) AS lfc,
                   list(e.se::DOUBLE ORDER BY idx) AS se FROM entries e JOIN fixed USING(gene)
            JOIN conditions c USING(drug,dose,plate,model)
            WHERE c.decision='usable' AND isfinite(e.lfc) AND isfinite(e.se) AND e.se>0
            GROUP BY drug,dose,plate,model HAVING count(*)=?""",
            [len(genes)],
        )
        conditions = con.execute("""SELECT c.drug,c.dose,c.plate,c.model,c.selected,c.repeated,c.trt,c.ctrl,
                 c.raw_rows,c.gene_keys,CASE WHEN c.decision='usable' AND v.lfc IS NULL THEN 'incomplete_vector'
                     WHEN c.decision='usable' THEN 'complete' ELSE c.decision END
                 FROM conditions c LEFT JOIN vectors v USING(drug,dose,plate,model) ORDER BY c.drug,c.dose,c.plate""").fetchall()
        for row in conditions:
            qc.append(row)
            if row[-1] in ("complete", "incomplete_vector"):
                counts[row[-1]] += 1
        part = str(working / f"vectors-{i}.parquet")
        con.execute(
            """COPY (SELECT c.drug,c.dose,c.plate,c.model,c.selected,c.repeated,c.trt,c.ctrl,
                      v.lfc,v.se FROM conditions c JOIN vectors v USING(drug,dose,plate,model)
                      ORDER BY c.drug,c.dose,c.plate) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)""",
            [part],
        )
        parts.append(part)
    write_tsv(
        derived / "condition_qc.tsv",
        (
            "drug",
            "dose",
            "plate",
            "model",
            "selected",
            "repeated",
            "trt",
            "ctrl",
            "raw_rows",
            "gene_keys",
            "decision",
        ),
        qc,
    )
    with temporary_path(derived) as temp:
        con.execute(
            "COPY (SELECT * FROM read_parquet(?) ORDER BY model,drug,dose,plate) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)",
            [parts, str(temp)],
        )
        temp.replace(derived / "vectors.parquet")
    return "profiles_ready", len(genes), counts


def de_shards(inputs):
    prefix = "metadata/pseudobulk_differential_expression/train-"
    shards = [r for r in inputs if r["path"].startswith(prefix)]
    count = len(shards)
    expected = {f"{prefix}{i:05}-of-{count:05}.parquet" for i in range(count)}
    if not count or {r["path"] for r in shards} != expected:
        raise ValueError("Missing or duplicate DE file list entries")
    return sorted(shards, key=lambda r: r["path"])


def build_profiles(
    config=Path("config"), derived=Path("data/derived/profiles"), tables=Path("results/tables")
):
    drugs = read_tsv(config / "drug_targets.tsv")
    panel = read_tsv(config / "panel.tsv")
    gate = first_gate(drugs, panel, read_tsv(config / "de_methods.tsv"))
    counts, n_genes = {}, None
    if gate["status"] == "hold":
        status = "held_at_first_gate"
    else:
        inputs = read_tsv(config / "sources.tsv")
        shards = de_shards(inputs)
        gene_file = next(r for r in inputs if r["path"] == "metadata/gene_metadata.parquet")
        models = sorted(r["model_id"] for r in panel)
        derived.mkdir(parents=True, exist_ok=True)
        with (
            TemporaryDirectory(dir=derived) as temp,
            duckdb.connect(str(Path(temp) / "profiles.duckdb")) as con,
        ):
            paths, audit = project_shards(
                con, shards, read_tsv(config / "plates.tsv"), models, derived / "projections"
            )
            write_tsv(
                tables / "profile_shards.tsv", ("path", "input_sha256", "raw_rows", "projected_rows"), audit
            )
            status, n_genes, counts = extract_profiles(
                con, paths, models, source_file(gene_file), Path(temp), derived, tables
            )
            if status == "profiles_ready":
                build_responses(con, derived, tables, {r["drug"]: r["parent_chembl_id"] for r in drugs})
    if status != "profiles_ready":
        for name in ("vectors.parquet", "condition_qc.tsv", "responses.tsv", "repeat_pairs.tsv"):
            (derived / name).unlink(missing_ok=True)
        for name in ("repeat_qc.tsv", "response_qc.tsv", "cell_count_correlations.tsv"):
            (tables / name).unlink(missing_ok=True)
        if status == "held_at_first_gate":
            (derived / "genes.tsv").unlink(missing_ok=True)
            (tables / "profile_shards.tsv").unlink(missing_ok=True)
            (tables / "gene_qc.tsv").unlink(missing_ok=True)
    measured = status != "held_at_first_gate"
    excluded = ("conflicting_gene_rows", "inconsistent_cell_counts", "low_cell_counts")
    entered = sum(counts.get(k, 0) for k in ("usable", *excluded))
    write_tsv(
        tables / "qc.tsv",
        (
            "n_genes",
            "conditions_entered",
            "usable_before_vector",
            "complete_vectors",
            *excluded,
            "incomplete_vector",
            "status",
        ),
        [
            (
                n_genes,
                entered if measured else None,
                counts.get("usable", 0) if measured else None,
                counts.get("complete", 0) if status == "profiles_ready" else None,
                *(counts.get(k, 0) if measured else None for k in excluded),
                counts.get("incomplete_vector", 0) if status == "profiles_ready" else None,
                status,
            )
        ],
    )
    return status
