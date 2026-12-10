"""nn_corpora.composition on mock records (no EXFOR values)."""
import pytest

from nn_corpora import composition as C
from nn_corpora.serialize import parse_target_symbol


def rec(kind, isotopes, target="Xx-0"):
    return {"EXFORAccessionNumber": "M0000002", "target": target,
            "composition": {"kind": kind, "isotopes": isotopes, "note": ""}}


def test_symbols_round_trip():
    assert parse_target_symbol("Ca-48") == (48, 20) and parse_target_symbol("Pb-0") == (0, 82)


def test_natural_weights_sum_to_one_and_threshold_renormalises():
    r = rec("natural", [[1, 50, 0.6], [2, 50, 0.35], [3, 50, 0.05]], "Sn-0")
    w = C.weights(r)
    assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0) and not w.dropped
    w = C.weights(r, min_fraction=0.1)
    assert [a for a, *_ in w.isotopes] == [1, 2] and w.dropped_fraction == pytest.approx(0.05)
    assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0)
    assert w.isotopes[0][2] == pytest.approx(0.6 / 0.95)


def test_enriched_fractions_not_summing_to_one_are_renormalised_and_noted():
    w = C.weights(rec("isotopic", [[48, 20, 0.9], [40, 20, 0.05]], "Ca-48"))
    assert w.isotopes[0][2] == pytest.approx(0.9 / 0.95) and "renormalised" in w.note


def test_unknown_composition_raises_and_bare_isotope_is_weight_one():
    with pytest.raises(C.CompositionUnknown):
        C.weights(rec("unknown", [[120, 50, None]], "Sn-120"))
    assert C.weights(rec("isotopic", [[12, 6, None]], "C-12")).isotopes == [(12, 6, 1.0)]
    assert C.weights({"target": "Pb-208"}).isotopes == [(208, 82, 1.0)]
