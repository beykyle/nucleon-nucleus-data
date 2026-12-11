"""Kyle 12-11: the domain rule for "deformed" is a rotor, R4/2 = E(4+)/E(2+) >= ~3, from an evaluated level table
(external/rotor_table.csv, RIPL-3 via Nook 7a911c5; nn_corpora.rotor), not B(E2)-beta2."""
import json
from pathlib import Path

import pytest

from nn_corpora import elm_integral as D
from nn_corpora import integral_curate as ic
from nn_corpora import rotor, spec

DATA = Path(spec.REPO_ROOT) / "data"


def test_table_values_and_source():
    assert "RIPL-3" in rotor.source() and "7a911c52ab" in rotor.source()
    assert rotor.r42((152, 62)) == pytest.approx(3.009, abs=1e-3)
    assert rotor.r42((208, 82)) == pytest.approx(1.058, abs=1e-3)
    assert rotor.table()[(208, 82)]["E2_MeV"] == pytest.approx(4.0855, abs=1e-4)
    assert rotor.r42((235, 92)) is None  # odd-A


def test_abundances_match_the_corpora():
    for Z in (6, 8, 10, 12, 14, 16, 18, 20, 28, 38, 40, 42, 50, 56, 62, 82, 90, 92):
        assert rotor.natural_abundances(Z) == ic.natural_abundances(Z)


def test_every_elm_family_isotope_has_an_r42():
    targets = set(spec.BETA2_BY_TARGET) | set(spec.ELM_LIGHT_TARGETS) | set(D.HOLDOUT_TARGETS)
    for Z in {z for _, z in targets}:
        targets |= {(A, z) for A, z, _ in ic.natural_abundances(Z)}
    for A, Z in targets:
        if not (A % 2 or Z % 2):
            assert rotor.r42((A, Z)) is not None, (A, Z)


def test_elm_targets_and_their_natural_elements_are_not_rotors():
    for t in spec.elm_targets():
        assert not rotor.is_rotor(t), rotor.reason(t)
        assert not rotor.is_rotor((0, t[1])) or t[1] == 62, rotor.reason((0, t[1]))
    for Z in (28, 42):  # natNi and natMo stay in elm (Kyle 12-11)
        assert not rotor.is_rotor((0, Z)) and rotor.rotor_fraction(Z) == 0.0
    assert max(rotor.r42(t) for t in spec.elm_targets()) < 2.4


def test_the_deformed_targets_are_rotors():
    for t in ((152, 62), (154, 62), (232, 90), (238, 92), (0, 62), (0, 90), (0, 92)):
        assert rotor.is_rotor(t), rotor.reason(t)
    for t in D.HOLDOUT_TARGETS:
        assert rotor.is_rotor(t)
    assert rotor.rotor_fraction(62) == pytest.approx(0.495, abs=0.005)


def test_routing_follows_the_rule():
    assert D.DEFORMED_BY_ROTOR_RULE and D.ROTOR_RULE_CORPORA == ("elm",)
    assert set(D.DEFORMED_TARGETS) == {(0, 62)} and "R4/2" in D.DEFORMED_TARGETS[(0, 62)]
    # elm_light is not ruled (light nuclei "deformed or not", Kyle 11-10): 12C and 24Mg are rotors by R4/2
    assert rotor.is_rotor((12, 6)) and rotor.is_rotor((24, 12))
    assert not any(D.corpus_of(t) == "elm_light" for t in D.DEFORMED_TARGETS)
    # the beta2 target cut is not changed by the rule (open for Kyle): 42Ca, 44Ca, 148Sm are not rotors
    from nn_corpora import elm_evaluation

    for t in ((42, 20), (44, 20), (148, 62)):
        assert not rotor.is_rotor(t)
    assert (42, 20) not in spec.elm_targets() and (44, 20) not in spec.elm_targets()
    assert (148, 62) in elm_evaluation.EXCLUDED_TARGETS


def test_written_data_hold_no_rotor_in_elm():
    for f in (DATA / "elm" / "neutron_total").glob("*.json"):
        for r in json.loads(f.read_text()):
            sym, A = r["target"].split("-")
            Z = next(z for z in range(1, 100) if ic._symbol(z) == sym)
            assert not rotor.is_rotor((int(A), Z)), (f.name, r["EXFORAccessionNumber"])
    sm = json.loads((DATA / "elm_test" / "neutron_total" / "Sm_0.json").read_text())
    assert sm and all(r["out_of_domain"] == "deformed" and "R4/2" in r["out_of_domain_reason"] for r in sm)
