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
    # Kyle 12-11: the rotor rule REPLACES the beta2 cut: 42Ca, 44Ca, 148Sm (not rotors) are ELM targets
    from nn_corpora import elm_evaluation

    assert spec.ELM_DOMAIN_RULE == "rotor"
    for t in ((42, 20), (44, 20), (148, 62)):
        assert not rotor.is_rotor(t) and t in spec.elm_targets() and D.query_targets()[t] == "elm"
    assert not elm_evaluation.EXCLUDED_TARGETS
    assert set(spec.elm_targets()) == set(spec.BETA2_BY_TARGET)  # no candidate is a rotor
    assert spec.ELM_EX_IAS[(42, 20)] == 0.0 and spec.ELM_EX_IAS[(44, 20)] == 2.779
    assert {(42, 20), (44, 20)} <= set(spec.elm_pn_targets())


def test_beta2_rule_switch_restores_the_cut(monkeypatch):
    monkeypatch.setattr(spec, "ELM_DOMAIN_RULE", "beta2")
    assert (42, 20) not in spec.elm_targets() and (44, 20) not in spec.elm_targets()


def test_rotor_flag_in_elm_light_and_dicello_flags():
    """Kyle 12-11: 12C and 24Mg stay in elm_light, flagged rotor_R42 (rule not applied there); Dicello 40Ca flags."""
    for t in ((12, 6), (0, 6), (24, 12)):
        f = [x for x in D.extra_flags("X0000002", t, "elm_light") if x.startswith("rotor_R42")]
        assert len(f) == 1 and ("alpha-cluster" in f[0] if t[1] == 6 else "deformed" in f[0])
    assert not D.extra_flags("X0000002", (16, 8), "elm_light") and not D.extra_flags("X0000002", (40, 20), "elm")
    for s in ("O0253017", "O0341003"):
        fl = D.extra_flags(s, (40, 20), "elm")
        assert any(x.startswith("compound_elastic_check") for x in fl)
        assert any(x.startswith("low_E_sharp_surface") for x in fl)
    assert any("ERR-3" in x for x in D.extra_flags("O0253017", (40, 20), "elm"))
    assert not [f for f in D.extra_flags("O0341002", (0, 6), "elm_light") if not f.startswith("rotor_R42")]  # 12C: no Dicello flag
    assert D.NATCA_AT_40CA_VALUE and D.E_LOW_TABLE[(0, 20)][0] == 2.56


def test_written_data_hold_no_rotor_in_elm():
    for f in (DATA / "elm" / "neutron_total").glob("*.json"):
        for r in json.loads(f.read_text()):
            sym, A = r["target"].split("-")
            Z = next(z for z in range(1, 100) if ic._symbol(z) == sym)
            assert not rotor.is_rotor((int(A), Z)), (f.name, r["EXFORAccessionNumber"])
    sm = json.loads((DATA / "elm_test" / "neutron_total" / "Sm_0.json").read_text())
    assert sm and all(r["out_of_domain"] == "deformed" and "R4/2" in r["out_of_domain_reason"] for r in sm)
    for c, sec, stem, sub, flag in (("elm_light", "neutron_total", "C_0", None, "rotor_R42"),
                                    ("elm", "elastic_diff_xs", "Ca_40", "O0253017", "compound_elastic_check"),
                                    ("elm", "proton_reaction", "Ca_40", "O0341003", "low_E_sharp_surface")):
        recs = json.loads((DATA / c / sec / f"{stem}.json").read_text())
        recs = [r for r in recs if sub is None or r["EXFORAccessionNumber"] == sub]
        assert recs and all(any(f.startswith(flag) for f in r["curation"]["flags"]) for r in recs)


def test_new_targets_curation_1211():
    """Kyle 12-11 (rotor rule round): E1667 keeps the 2008 author tables; C0132008 recorded for D-6; 148Sm 40302010 a
    reviewed exclusion; 44Ca E_low from the averaging method; Bane O0440002/004 reader-only, dropped."""
    from nn_corpora import author_errors, elm

    assert set(elm.SUBENTRY_DROPS) == {"E1667015", "E1667016", "E1667017"} and not hasattr(elm, "MEASUREMENT_DROPS")
    assert any(r[1] == "C0132008" and r[3] == "add_candidate" and r[4] == 0.0 for r in D.PN_HIGH_ENERGY)
    assert D.ISOTOPE_CODED["40302010"]["action"] == "exclude"
    assert D.E_LOW_TABLE[(44, 20)][0] == 2.94
    assert {"O0440002", "O0440004"} <= author_errors.DROP_FLAGGED


def test_new_targets_written_1211():
    def subs(c, sec, stem):
        p = DATA / c / sec / f"{stem}.json"
        return {r["EXFORAccessionNumber"] for r in json.loads(p.read_text())} if p.exists() else set()

    assert "E1667012" in subs("elm", "charge_exchange", "Ca_42") and "E1667015" not in subs("elm", "charge_exchange", "Ca_42")
    assert "E1667013" in subs("elm", "charge_exchange", "Ca_44")
    assert subs("elm", "charge_exchange", "Ca_48") >= {"E1667014"} and "E1667017" not in subs("elm", "charge_exchange", "Ca_48")
    for t in ("Ca_42", "Ca_44", "Sm_148"):
        assert subs("elm", "elastic_diff_xs", t) and subs("elm", "elastic_diff_xs_direct", t)
    assert not {"O0440002", "O0440004"} & (subs("elm", "elastic_diff_xs", "Ca_42") | subs("elm", "elastic_diff_xs", "Ca_44"))
