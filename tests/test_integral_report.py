"""nn_corpora.integral_report on mock records (no EXFOR values)."""
import numpy as np

from nn_corpora import integral_report as R


def rec(sub, x, y, norm=0.05, target="Xx-1"):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    return {"EXFORAccessionNumber": sub, "target": target, "exfor": {"author": "Mock", "year": "2000"},
            "data": {"x": x.tolist(), "y": y.tolist(), "y_err": (0.01 * y).tolist(),
                     "systematic_normalization_error": norm}}


def test_matched_is_one_to_one_with_repeated_energies():
    a = rec("A0000002", [1.0, 1.0, 2.0], [1, 2, 3])
    b = rec("B0000002", [1.0, 1.0], [1, 2])
    ia, ib = R.matched(a, b)
    assert ia.tolist() == [0, 1] and ib.tolist() == [0, 1]


def test_identical_values_are_a_duplicate():
    x = np.linspace(5, 50, 20)
    a, b = rec("A0000002", x, 3 / np.sqrt(x)), rec("B0000002", x, 3 / np.sqrt(x))
    c = rec("C0000002", x, 3.3 / np.sqrt(x))
    dup = R.duplicates([a, b, c])
    assert [(d["a"], d["b"]) for d in dup] == [("A0000002", "B0000002")]


def test_outlier_needs_overlap_and_exceeds_normalisations():
    x = np.linspace(5, 50, 40)
    sets = [rec(f"{k}0000002", x, 3 / np.sqrt(x)) for k in "ABC"]
    sets.append(rec("D0000002", x[10:30], 1.5 * 3 / np.sqrt(x[10:30])))  # 50 % high over part of the range
    sets.append(rec("E0000002", [500.0, 600.0, 700.0], [1, 1, 1]))  # no overlap: not compared
    out = {o["set"]: o for o in R.outliers(sets)}
    assert out["D0000002"]["flag"] and abs(out["D0000002"]["median_ratio"] - 1.5) < 0.02
    assert not out["A0000002"]["flag"]
    assert "E0000002" not in out


def test_local_ratio_uses_only_the_common_range():
    a = rec("A0000002", np.linspace(1, 10, 10), np.ones(10))
    b = rec("B0000002", np.linspace(5, 20, 100), 2 * np.ones(100))
    x, r = R.local_ratio(a, b)
    assert x.min() >= 5 and x.max() <= 10 and np.allclose(r, 0.5)


def test_single_point_sets_can_be_duplicates():
    # review bug 4 (E2174002 = E2350003): one common energy is enough when a set has one point
    a, b = rec("A0000002", [40.0], [0.75]), rec("B0000002", [40.0], [0.75])
    c = rec("C0000002", [40.0], [0.80])
    dup = R.duplicates([a, b, c])
    assert [(d["a"], d["b"]) for d in dup] == [("A0000002", "B0000002")]


def test_one_point_inside_a_dense_set_is_not_a_duplicate():
    x = np.linspace(5, 50, 20)
    dense, single = rec("A0000002", x, 3 / np.sqrt(x)), rec("B0000002", [x[3]], [3 / np.sqrt(x[3])])
    assert R.duplicates([dense, single]) == []
