from pathlib import Path

import pytest

from reproduce import compare_table, frozen_inputs, replay


def test_compare_table_matches_keys_and_preserves_missing_values(tmp_path):
    a, b = tmp_path / "published.tsv", tmp_path / "fresh.tsv"
    a.write_text("drug\tmodels\trho\nA\t20\t0.5\nB\t19\t\n")
    b.write_text("drug\tmodels\trho\nB\t19\t\nA\t20\t0.500000001\n")
    compare_table(a, b)
    for text in (
        "A\t20\t0.6\nB\t19\t\n",
        "A\t20\t0.5\nB\t19\t0\n",
        "A\t20\t0.5\nA\t20\t0.5\n",
        "A\t20\t0.5\nB\t20\t\n",
    ):
        b.write_text("drug\tmodels\trho\n" + text)
        with pytest.raises(ValueError):
            compare_table(a, b)


def test_frozen_cohort_replays_without_local_data(tmp_path):
    root = Path(__file__).resolve().parents[1]
    frozen_inputs(root, tmp_path)
    # No expression inputs are needed for the registered stopping decision.
    with pytest.MonkeyPatch.context() as patch:
        original = Path.is_dir
        patch.setattr(Path, "is_dir", lambda path: False if path == root / "data/raw" else original(path))
        assert replay(root, tmp_path) == 9
    assert not (tmp_path / "data/raw").exists()
