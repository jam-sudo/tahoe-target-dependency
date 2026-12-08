import hashlib

import duckdb

from cohort_gate import METHODS
from inputs import write_tsv
from plates import DOSES


def write_fixture(root):
    drugs = [f"D{i:02}" for i in range(1, 31)]
    models = [f"ACH-{i:06}" for i in range(1, 21)]
    config = root / "config"
    write_tsv(config / "panel.tsv", ("model_id", "lineage"), [(m, "lung") for m in models])
    write_tsv(config / "de_methods.tsv", ("criterion", "status"), [(k, "confirmed") for k in METHODS])
    write_tsv(
        config / "drug_targets.tsv",
        ("drug", "parent_chembl_id", "molecule_chembl_id", "entrez", "tahoe_targets", "moa_fine", "decision"),
        [(d, d, d, str(i % 2 + 1), f"T{i % 2 + 1}", f"M{i % 3}", "eligible") for i, d in enumerate(drugs)],
    )
    write_tsv(
        config / "plates.tsv",
        ("drug", "dose_um", "plate", "n_wells", "decision"),
        [(d, dose, 1 + i // 15, 1, "selected") for i, d in enumerate(drugs) for dose in DOSES],
    )
    upstream = root / "fixture_sources"
    upstream.mkdir()
    files = []
    with duckdb.connect() as con:
        gene = upstream / "gene_metadata.parquet"
        con.execute(
            """COPY (SELECT printf('G%03d',j) gene_symbol, printf('ENSG%06d',j) ensembl_id
                       FROM range(1,501) r(j)) TO ? (FORMAT PARQUET)""",
            [str(gene)],
        )
        files.append(("tahoe", "metadata/" + gene.name, gene))
        for part in range(2):
            path = upstream / f"train-{part:05}-of-00002.parquet"
            con.execute(
                """COPY (SELECT printf('D%02d',d+1) AS drug, (1+d//15)::VARCHAR AS plate,
                    dose AS concentration,'uM' AS concentration_unit,printf('ACH-%06d',i) AS Cell_ID_DepMap,
                    printf('G%03d',j) AS gene_name,20.0 AS baseMean,
                    (21+CASE WHEN d%2=0 THEN i ELSE -i END)*cos(2*pi()*(d%3+1)*j/500) AS log2FoldChange,
                    0.1 AS lfcSE,100 AS n_cells_trt,100 AS n_cells_ctrl
                    FROM range(30) ds(d), range(1,21) ms(i), unnest([0.05,0.5,5.0]) doses(dose),
                         range(?,?) genes(j)) TO ? (FORMAT PARQUET)""",
                [1 + 250 * part, 251 + 250 * part, str(path)],
            )
            files.append(("tahoe", "metadata/pseudobulk_differential_expression/" + path.name, path))
    effect = upstream / "CRISPRGeneEffect.csv"
    effect.write_text(",T1 (1),T2 (2)\n" + "".join(f"{m},{-i},{i}\n" for i, m in enumerate(models, start=1)))
    files.append(("depmap", effect.name, effect))
    write_tsv(
        config / "sources.tsv",
        ("source", "path", "url", "bytes", "hash_type", "checksum"),
        [
            (source, name, p.as_uri(), p.stat().st_size, "sha256", hashlib.sha256(p.read_bytes()).hexdigest())
            for source, name, p in files
        ],
    )
