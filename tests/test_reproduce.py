import re
import subprocess
from pathlib import Path
from urllib.parse import urlsplit

import numpy as np
import pytest
from PIL import Image

from cohort_gate import REGISTRATION
from exploratory_figure import permutation_histogram
from inputs import write_tsv
from portfolio import coverage
from reproduce import compare_figure, compare_table, frozen_inputs, replay


def test_report_counts_unobserved_and_low_cell_conditions_separately(tmp_path):
    panel = [{"model_id": m} for m in ("M1", "M2")]
    labels = {"D": {"decision": "eligible"}, "E": {"decision": "excluded"}}
    rows = [
        {"drug": "D", "model": "M1", "decision": "complete"},
        {"drug": "D", "model": "M2", "decision": "low_cell_counts"},
        {"drug": "E", "model": "M1", "decision": "low_cell_counts"},
    ]
    write_tsv(tmp_path / "missing_conditions.tsv", ("drug", "model"), [("E", "M2")])
    write_tsv(
        tmp_path / "cell_count_correlations.tsv",
        ("drug", "cell_count", "response", "n_models"),
        [("D", "trt", "adjusted_L", 0)],
    )
    table, short = coverage(tmp_path, rows, labels, panel)
    assert table.splitlines() == [
        "| All 2 treatments | 4 | 1 | 2 | 1 | 0 |",
        "| 1 eligible parent | 2 | 0 | 1 | 1 | 0 |",
    ]
    assert short == "D (1), E (0)"
    with pytest.raises(ValueError, match="fixed panel"):
        coverage(tmp_path, rows[:-1], labels, panel)
    with pytest.raises(ValueError, match="duplicate"):
        coverage(tmp_path, [*rows, rows[0]], labels, panel)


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
        "A\t20\tnan\nB\t19\t\n",
    ):
        b.write_text("drug\tmodels\trho\n" + text)
        with pytest.raises(ValueError):
            compare_table(a, b)


def test_original_tag_identifies_the_registered_commit():
    root = Path(__file__).resolve().parents[1]
    revision = subprocess.check_output(
        ["git", "rev-parse", "refs/tags/preregistration-original^{commit}"], cwd=root, text=True
    )
    assert revision.strip() == REGISTRATION


@pytest.mark.parametrize(
    ("name", "message"),
    [
        ("PREREGISTRATION.md", "Preregistration differs"),
        ("config/de_methods.tsv", "Frozen cohort configuration mismatch"),
        ("results/exploratory/METHOD.md", "Exploratory protocol mismatch"),
        ("results/exploratory/FOLLOWUP.md", "Exploratory protocol mismatch"),
        ("results/exploratory/inputs/dependencies.tsv", "Exploratory input mismatch"),
    ],
)
def test_change_to_frozen_record_stops_replay(tmp_path, monkeypatch, name, message):
    root = Path(__file__).resolve().parents[1]
    record = root / name
    read = Path.read_bytes
    monkeypatch.setattr(Path, "read_bytes", lambda path: read(path) + (b"\n" if path == record else b""))
    with pytest.raises(ValueError, match=message):
        frozen_inputs(root, tmp_path)


def test_histogram_keeps_rank_ties_together_across_roundoff():
    null = np.array([-0.125, -0.0625, 0, 0, 0.0625, 0.125])
    for direction in (-np.inf, np.inf):
        values = np.nextafter(null, direction)
        original = values.copy()
        counts, edges = permutation_histogram(values, bins=4)
        np.testing.assert_array_equal(counts, [1, 1, 2, 2])
        np.testing.assert_array_equal(edges, [-0.125, -0.0625, 0, 0.0625, 0.125])
        np.testing.assert_array_equal(values, original)


def test_figure_comparison_checks_pixels_and_resolution(tmp_path):
    a, b = tmp_path / "saved.png", tmp_path / "new.png"
    fig = Image.new("RGBA", (40, 20), "white")
    fig.save(a, dpi=(600, 600), compress_level=0)
    fig.save(b, dpi=(600, 600), compress_level=9)
    assert a.read_bytes() != b.read_bytes()
    compare_figure(a, b)
    fig.save(b, dpi=(300, 300))
    with pytest.raises(ValueError, match="Figure mismatch"):
        compare_figure(a, b)
    fig.putpixel((1, 1), (0, 0, 0, 255))
    fig.save(b, dpi=(600, 600))
    with pytest.raises(ValueError, match="Figure mismatch"):
        compare_figure(a, b)


def test_report_links_reach_local_outputs_and_sections():
    root = Path(__file__).resolve().parents[1]
    pages = [
        "README.md",
        "PREREGISTRATION.en.md",
        "scripts/README.md",
        "results/exploratory/README.md",
        "results/exploratory/METHOD.en.md",
        "results/exploratory/FOLLOWUP.en.md",
    ]
    for name in pages:
        page = root / name
        for link in re.findall(r"\]\(([^)]+)\)", page.read_text(encoding="utf-8")):
            url = urlsplit(link)
            if url.scheme:
                continue
            target = page.parent / url.path if url.path else page
            assert target.exists(), link
            if url.fragment:
                titles = re.findall(r"^#+ (.+)$", target.read_text(encoding="utf-8"), re.MULTILINE)
                assert url.fragment in {s.lower().replace(" ", "-") for s in titles}, link


def test_frozen_cohort_replays_without_local_data(tmp_path):
    root = Path(__file__).resolve().parents[1]
    frozen_inputs(root, tmp_path)
    with pytest.MonkeyPatch.context() as patch:
        original = Path.is_dir
        patch.setattr(Path, "is_dir", lambda path: False if path == root / "data/raw" else original(path))
        assert replay(root, tmp_path) == 9
    assert not (tmp_path / "data/raw").exists()
