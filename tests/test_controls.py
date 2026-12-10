import numpy as np
import pytest

from controls import control_test
from permutations import permutations, permutation_result
from fixtures.synthetic import write_fixture
from profiles import build_profiles
from controls import build_controls


def test_exact_multiset_and_invalid_denominator():
    exact, draws = permutations(np.array([1, 1, 2, 3, 4]), np.array(["a", "a", "a", "b", "b"]))
    orders = list(map(tuple, draws))
    assert exact and len(set(orders)) == len(orders) == 6 and (1, 1, 2, 3, 4) in orders
    p = permutation_result(2, [2, 1, None, 3] * 10, True)
    assert p["valid"] == 30 and p["exceedances"] == 20 and p["p"] == pytest.approx(2 / 3)
    assert permutation_result(2, [2, 1, None], False)["p"] == pytest.approx(2 / 3)
    assert control_test([], {}, {})["status"] == "indeterminate"


def test_registered_control_fixture(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_fixture(tmp_path)
    build_profiles()
    r = build_controls()
    assert (r["same_pairs"], r["other_pairs"], r["same_classes"]) == (75, 150, 3)
    assert r["difference"] == pytest.approx(1)
    assert (r["attempted"], r["valid"], r["p"], r["status"]) == (9999, 9999, 0.0022, "pass")


def test_invalid_cross_plate_assignments_are_excluded_from_exact_tail():
    from itertools import permutations, product

    labels = dict(zip("abcdef", "ABCABC", strict=True))
    plates = {d: 1 if d < "d" else 2 for d in labels}
    scores = [("a", "d", 20, 1.0), ("b", "e", 20, 0.8), ("c", "f", 20, 0.7), ("a", "e", 20, -0.2)]
    r = control_test(scores, plates, labels)
    null = []
    for x, y in product(permutations("ABC"), repeat=2):
        mapping = dict(zip("abcdef", x + y, strict=True))
        same = [v for a, b, _, v in scores if mapping[a] == mapping[b]]
        diff = [v for a, b, _, v in scores if mapping[a] != mapping[b]]
        families = {mapping[a] for a, b, _, v in scores if mapping[a] == mapping[b]}
        if len(families) >= 2 and diff:
            null.append(np.median(same) - np.median(diff))
    assert r["attempted"] == 36 and r["valid"] == len(null) < 36
    assert r["p"] == pytest.approx(sum(v >= r["difference"] - 1e-12 for v in null) / len(null))
