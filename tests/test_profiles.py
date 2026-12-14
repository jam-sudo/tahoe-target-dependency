from pathlib import Path

import duckdb
import numpy as np
import pytest

from fixtures.synthetic import write_fixture
from inputs import read_tsv
from profiles import build_profiles, fixed_genes, group_model
from responses import adjust_responses, magnitudes


def test_magnitude_and_leave_parent_out_background():
    assert magnitudes([3, 4], [1, 2]) == (5, pytest.approx(np.sqrt(20)), False)
    assert magnitudes([1, 1], [3, 3]) == (pytest.approx(np.sqrt(2)), 0, True)
    parents = {f"D{d}": f"P{max(1, d)}" for d in range(22)}
    rows = [
        dict(drug=f"D{d}", model=f"M{m}", dose=0.5, trt=100, ctrl=100, R=(d + 1) * m)
        for d in range(22)
        for m in range(20)
    ]
    adjust_responses(rows, parents)
    row = rows[0]
    assert row["background_parents"] == 20
    assert row["Y"] == pytest.approx(-9.5 * (1 - np.mean(np.arange(3, 23))))
    one_other = next(r for r in rows if r["drug"] == "D2" and r["model"] == "M0")
    assert one_other["Y"] == pytest.approx(-9.5 * (3 - np.mean([1.5, *range(4, 23)])))


def test_two_shards_and_duplicate_columns(tmp_path):
    with duckdb.connect() as con:
        con.execute("""CREATE TABLE input AS SELECT 'A' drug,0.5 dose,1 plate,'M' model,true selected,
                    false repeated,'G' gene,20 base,1.0 lfc,0.1 se,100 trt,90 ctrl""")
        pp = []
        for i in range(2):
            p = str(tmp_path / f"{i}.parquet")
            con.execute("COPY input TO ? (FORMAT parquet)", [p])
            pp.append(p)
        group_model(con, pp, "M")
        assert con.execute("SELECT raw_rows,gene_keys,decision FROM conditions").fetchone() == (
            2,
            1,
            "usable",
        )
        con.execute("UPDATE input SET lfc=2")
        con.execute("COPY input TO ? (FORMAT parquet)", [pp[1]])
        group_model(con, pp, "M")
        assert con.execute("SELECT decision FROM conditions").fetchone() == ("conflicting_gene_rows",)


def test_gene_coverage_counts_absent_rows_and_uses_global_median(tmp_path):
    with duckdb.connect() as con:
        genes = str(tmp_path / "genes.parquet")
        con.execute(
            """COPY (SELECT * FROM (VALUES ('A','E1'),('B','E2'),('C','E3'),('C','E4'))
                    AS g(gene_symbol,ensembl_id)) TO ? (FORMAT parquet)""",
            [genes],
        )
        p = str(tmp_path / "ref.parquet")
        con.execute(
            """COPY (SELECT s AS gene,i AS base,true AS qualifies FROM range(20) t(i),
                    unnest(['A','B','C']) n(s) WHERE s='C' OR (s='A' AND i<19) OR (s='B' AND i<18))
                    TO ? (FORMAT parquet)""",
            [p],
        )
        assert fixed_genes(con, [p], 20, genes) == [("A", "E1", 9, 19)]


def test_registered_fixture_builds_three_doses(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_fixture(tmp_path)
    assert build_profiles() == "profiles_ready"
    derived = Path("data/derived/profiles")
    rows = read_tsv(derived / "responses.tsv")
    assert len(rows) == 1800 and len({(r["drug"], r["dose"], r["model"]) for r in rows}) == 1800
    assert len(read_tsv(derived / "genes.tsv")) == 500
    for dose in (0.05, 0.5, 5.0):
        a = [r for r in rows if float(r["dose"]) == dose and r["drug"] == "D01"]
        a.sort(key=lambda r: r["model"])
        expected = (21 + np.arange(1, 21)) ** 2 * 250
        np.testing.assert_allclose([float(r["R"]) for r in a], np.sqrt(expected - 5))
        assert all(int(r["background_parents"]) == 29 for r in a)
        assert np.all(np.diff([float(r["Y"]) for r in a]) > 0)
    assert read_tsv("results/tables/repeat_qc.tsv")[0]["valid_pairs"] == "0"


def test_incomplete_vector_and_paired_repeat_qc(tmp_path):
    from profiles import extract_profiles
    from responses import build_responses

    with duckdb.connect() as con:
        source = str(tmp_path / "projection.parquet")
        con.execute(
            """COPY (
            SELECT printf('D%02d',i) drug,0.5 dose,p plate,'M' model,p=6 selected,i=1 repeated,
                   printf('G%d',j) gene,20 base,(CASE WHEN p=14 THEN -j ELSE j END)::DOUBLE lfc,
                   1 se,100 trt,90 ctrl
            FROM range(1,21) d(i),range(500) g(j),unnest([6,14]) pl(p)
            WHERE (p=6 OR i=1) AND NOT (i=20 AND j=499)) TO ? (FORMAT parquet)""",
            [source],
        )
        gene = tmp_path / "symbols.parquet"
        con.execute(
            """COPY (SELECT printf('G%d',j) gene_symbol,printf('E%d',j) ensembl_id
                             FROM range(500) r(j)) TO ? (FORMAT parquet)""",
            [str(gene)],
        )
        status, n_genes, counts = extract_profiles(con, [source], ["M"], gene, tmp_path, tmp_path, tmp_path)
        assert status == "profiles_ready" and n_genes == 500
        assert counts["incomplete_vector"] == 1 and counts["complete"] == 20
        build_responses(con, tmp_path, tmp_path, {f"D{i:02}": "" for i in range(1, 21)})
        assert len(read_tsv(tmp_path / "responses.tsv")) == 19
        repeat = read_tsv(tmp_path / "repeat_qc.tsv")[0]
        assert repeat["valid_pairs"] == "1" and float(repeat["median_pearson"]) == pytest.approx(-1)


def test_held_gate_skips_all_expression_sources(tmp_path, monkeypatch):
    from cohort_gate import METHODS
    from inputs import write_tsv

    monkeypatch.chdir(tmp_path)
    write_tsv("config/panel.tsv", ["model_id"], [["M"]])
    write_tsv(
        "config/drug_targets.tsv",
        ["drug", "parent_chembl_id", "entrez", "decision"],
        [["D", "P", "1", "eligible"]],
    )
    write_tsv("config/de_methods.tsv", ["criterion", "status"], [(k, "confirmed") for k in METHODS])
    derived = Path("data/derived/profiles")
    derived.mkdir(parents=True)
    (derived / "vectors.parquet").write_bytes(b"previous run")
    assert build_profiles() == "held_at_first_gate"
    qc = read_tsv("results/tables/qc.tsv")[0]
    assert qc["n_genes"] == qc["complete_vectors"] == ""
    assert not (derived / "vectors.parquet").exists()


def test_missing_manifest_shard_fails_before_projection():
    from profiles import de_shards

    prefix = "metadata/pseudobulk_differential_expression/train-"
    rows = [dict(path=prefix + f"{i:05}-of-00002.parquet") for i in range(2)]
    assert de_shards(rows[::-1]) == rows
    with pytest.raises(ValueError, match="DE file list"):
        de_shards(rows[:1])
