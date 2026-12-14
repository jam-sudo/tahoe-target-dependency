import pytest

from dependency import target_variation


def test_sample_variation_requires_one_gene_and_complete_panel(tmp_path):
    path = tmp_path / "effect.csv"
    path.write_text(
        ",A (1),B (2),C (3),C (4),D (5),E (6),F (7),ALIAS (7)\n"
        "one,0,2,0,0,0,inf,1,1\ntwo,0.22,2,1,1,,0,2,2\nother,9,9,9,9,9,9,9,9\n"
    )
    rows = target_variation(path, ["one", "two"], set("ABCDEFG"))
    assert rows[0] == ("A", "1", 2, 2, pytest.approx(0.22 / 2**0.5), "eligible")
    assert rows[1:] == [
        ("B", "2", 2, 2, 0.0, "low_variation"),
        ("C", "", 2, 0, None, "ambiguous_gene_column"),
        ("D", "5", 2, 1, None, "incomplete_panel_scores"),
        ("E", "6", 2, 1, None, "incomplete_panel_scores"),
        ("F", "", 2, 0, None, "ambiguous_gene_column"),
        ("G", "", 2, 0, None, "no_gene_column"),
    ]
    with pytest.raises(ValueError, match="Missing Chronos panel rows"):
        target_variation(path, ["one", "missing"], {"A"})
