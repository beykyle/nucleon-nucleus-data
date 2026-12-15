"""nn_corpora.composition on mock records (no EXFOR values)."""
import pytest

from nn_corpora import composition as C
from nn_corpora import decisions as D
from nn_corpora.serialize import parse_target_symbol


def rec(kind, isotopes, target="Xx-0"):
    return {"EXFORAccessionNumber": "M0000002", "target": target,
            "composition": {"kind": kind, "isotopes": isotopes, "note": ""}}


def test_symbols_round_trip():
    assert parse_target_symbol("Ca-48") == (48, 20) and parse_target_symbol("Pb-0") == (0, 82)


def test_natural_weights_sum_to_one_and_threshold_is_recorded():
    r = rec("natural", [[1, 50, 0.6], [2, 50, 0.35], [3, 50, 0.05]], "Sn-0")
    w = C.weights(r)
    assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0) and not w.dropped and w.dropped_fraction == 0
    w = C.weights(r, min_fraction=0.1)
    assert [a for a, *_ in w.isotopes] == [1, 2] and w.dropped_fraction == pytest.approx(0.05)
    assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0)
    assert w.isotopes[0][2] == pytest.approx(0.6 / 0.95) and "min_fraction" in w.note


def test_library_default_keeps_every_isotope_and_calibration_cut_is_1_percent():
    """Kyle 12-12: isotopes below 1 % atom fraction are left out of the calibration's weights, the rest scaled to 1
    and the amount recorded."""
    import inspect

    assert inspect.signature(C.weights).parameters["min_fraction"].default == 0.0
    assert D.CALIBRATION_MIN_FRACTION == 0.01
    cut = {}
    for sym, Z in (("Ni", 28), ("Sn", 50), ("S", 16), ("Ca", 20)):
        w = C.weights(rec("natural", C.natural_abundances(Z), f"{sym}-0"), min_fraction=D.CALIBRATION_MIN_FRACTION)
        cut[sym] = {a for a, *_ in w.dropped}
        assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0)
        assert w.dropped_fraction > 0 and w.dropped_fraction == pytest.approx(sum(f for *_, f in w.dropped))
    assert 64 in cut["Ni"] and 112 in cut["Sn"] and 33 in cut["S"] and 42 in cut["Ca"]


def test_partial_listing_is_not_renormalised():
    """review B item 2: a partial listing raises, or is filled explicitly and recorded."""
    r = rec("isotopic", [[48, 20, 0.923], [40, 20, 0.07]], "Ca-48")
    with pytest.raises(C.CompositionIncomplete):
        C.weights(r)
    w = C.weights(r, remainder="natural")
    assert w.filled_fraction == pytest.approx(0.007) and {a for a, *_ in w.filled} == {42, 43, 44, 46}
    assert dict((a, f) for a, _, f in w.isotopes)[48] == pytest.approx(0.923)  # not scaled up
    assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0) and "filled" in w.note


def test_fractions_above_one_raise_and_rounding_is_noted():
    with pytest.raises(C.CompositionInvalid):
        C.weights(rec("enriched", [[206, 82, 0.8838], [207, 82, 0.924]], "Pb-206"))
    w = C.weights(rec("isotopic", [[124, 50, 0.9343], [120, 50, 0.0672]], "Sn-124"))  # sums to 1.0015
    assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0) and "rounding" in w.note


def test_unknown_composition_raises_and_bare_isotope_is_weight_one():
    with pytest.raises(C.CompositionUnknown):
        C.weights(rec("unknown", [[120, 50, None]], "Sn-120"))
    assert C.weights(rec("isotopic", [[12, 6, None]], "C-12")).isotopes == [(12, 6, 1.0)]
    assert C.weights({"target": "Pb-208"}).isotopes == [(208, 82, 1.0)]
