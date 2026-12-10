"""The written integral sectors carry the stage-4 selection decisions (nn_corpora.elm_integral), and every decision
key still matches a record (EXFOR renumbering would otherwise silently disable it)."""
import json

import numpy as np
import pytest

from nn_corpora import elm_integral as D
from nn_corpora import spec

INTEGRAL = ("neutron_total", "proton_reaction", "proton_reaction_inverse", D.HOLDOUT_SECTOR)


def records(sectors=INTEGRAL, corpora=spec.ELM_CORPORA):
    for c in corpora:
        for s in sectors:
            for path in sorted((spec.DATA_DIR / c / s).glob("*.json")):
                for r in json.loads(path.read_text()):
                    yield path, r


pytestmark = pytest.mark.skipif(not (spec.DATA_DIR / "elm" / D.HOLDOUT_SECTOR).is_dir(),
                                reason="integral sectors not built")


def test_every_record_has_a_selection_block():
    for path, r in records():
        sel = r["selection"]
        assert sel["default_use"] in (True, False, "holdout_only"), path
        if sel["default_use"] is not True:
            assert sel["reasons"], (path, r["EXFORAccessionNumber"])
        if r["composition"]["kind"] == "unknown" and D.EXCLUDE_UNKNOWN_COMPOSITION:
            assert sel["default_use"] is False


def test_flagged_keys_match_records_and_carry_the_flag():
    seen = {}
    for _, r in records():
        seen[r["EXFORAccessionNumber"]] = r
    for key, why in D.FLAGGED.items():
        assert key in seen, key
        assert why in seen[key]["selection"]["flags"]


def test_12c_evaluation_set():
    recs = {r["EXFORAccessionNumber"]: r for p, r in records(("neutron_total",), ("elm_light",))
            if p.stem == "C_12"}
    for sub in D.EVAL_12C_MEMBERS:
        assert recs[sub]["selection"]["evaluation_sets"][D.EVAL_12C]["status"] == "member", sub
    for sub, (rng, _) in D.EVAL_12C_SET_ASIDE.items():
        st = recs[sub]["selection"]["evaluation_sets"][D.EVAL_12C]
        if sub in D.EVAL_12C_MEMBERS:  # review B item 10: a member with a set-aside range (Larson 1980 above 70 MeV)
            assert st["status"] == "member" and st["set_aside_e_range_MeV"] == list(rng), sub
        else:
            assert st["status"] == "set_aside", sub
    # no non-member status starts with "member"; the Kellie / Perey + Clement alternatives are labelled
    for r in recs.values():
        st = r["selection"]["evaluation_sets"][D.EVAL_12C]
        assert st["status"] in ("member", "set_aside", "not_selected")
    for group, alt in D.EVAL_12C_ALTERNATIVES.items():
        for option, subs in alt["options"].items():
            for sub in subs:
                st = recs[sub]["selection"]["evaluation_sets"][D.EVAL_12C]
                assert (st["alternative_group"], st["alternative"]) == (group, option)
    # the cyclotron rule is the pre-1980 data (coordinator 12-10): Franz 1988, Gordon 1983 not caught
    for sub in ("22117003", "12839003"):
        assert recs[sub]["selection"]["evaluation_sets"][D.EVAL_12C]["status"] == "not_selected", sub
    assert recs["22117003"]["exfor"]["year"] == "1988"
    rules = [r for r in recs.values()
             if r["selection"]["evaluation_sets"][D.EVAL_12C]["reason"] in D.EVAL_12C_RULES.values()]
    assert len(rules) >= 5  # the single-point 14 MeV and 40-190 MeV cyclotron groups are found
    # no record is both a member and set aside, and none outside 12C carries the set
    for p, r in records(("neutron_total",)):
        if p.stem != "C_12":
            assert D.EVAL_12C not in r["selection"]["evaluation_sets"]


def test_actinide_holdout():
    recs = list(records((D.HOLDOUT_SECTOR,), ("elm",)))
    assert {p.stem for p, _ in recs} == {"Th_232", "U_238"}
    subs = {r["EXFORAccessionNumber"] for _, r in recs}
    assert set(D.HOLDOUT_REFERENCE.values()) <= subs and {"13753029", "13753030"} <= subs
    assert not {s for s in subs if s.startswith("14825") and s not in D.HOLDOUT_REFERENCE.values()}  # no Np, 235U
    for _, r in recs:
        x = np.asarray(r["data"]["x"])
        assert x.min() >= D.HOLDOUT_E_MIN and x.max() <= D.E_MAX
        assert r["selection"]["default_use"] == "holdout_only"
        # review B item 12: the neutron_total region keys
        assert {"low_energy_limit_MeV", "smooth_min_MeV", "limit_reason", "limit_details"} <= set(r["regions"])
    assert not set(D.HOLDOUT_EXCLUDED) & subs
    # never in the training sectors
    for _, r in records(("neutron_total",), ("elm",)):
        assert r["target"] not in ("Th-232", "U-238", "Th-0", "U-0")


def test_angular_selection_keys_match_records():
    """The D-7 angular list (applied at the snapshot) points at records that exist (adds: EXFOR subentries)."""
    from nn_corpora import errors

    have = set()
    for c in spec.ELM_CORPORA:
        for s in ("elastic_diff_xs", "charge_exchange"):
            for path in (spec.DATA_DIR / c / s).glob("*.json"):
                for r in json.loads(path.read_text()):
                    have.add((s, r["EXFORAccessionNumber"], r.get("energy")))
    for sector, sub, energy, action, why in D.ANGULAR_SELECTION:
        assert why
        if action == "add_holdout":
            assert any(k[1] == sub for k in errors.entry_data_sets(sub[:5])), sub
            continue
        assert any(s == sector and r == sub and (energy is None or abs(e - energy) < 1e-6)
                   for s, r, e in have), (sector, sub, energy)


def test_known_compositions_are_used_and_weights_resolve():
    """Kyle 12-10: every known mixture default_use True; only unknown compositions excluded. Every used record's
    weights resolve with the calibration settings (partial listings filled, recorded; never > 1)."""
    from nn_corpora import composition as C

    for path, r in records(("neutron_total", "proton_reaction")):
        kind = r["composition"]["kind"]
        if kind == "unknown":
            assert r["selection"]["default_use"] is False
            continue
        if r["selection"]["default_use"] is True:
            w = C.weights(r, min_fraction=D.CALIBRATION_MIN_FRACTION, remainder=D.CALIBRATION_REMAINDER)
            assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0), (path, r["EXFORAccessionNumber"])
        if kind in ("natural", "enriched"):  # never excluded for their composition
            assert not any(x.startswith(("natural element", "enriched <")) for x in r["selection"]["reasons"]), \
                (path, r["EXFORAccessionNumber"])


def test_pn_high_energy_records_match_exfor():
    """D-6: every recorded high-energy (p,n) subentry exists; the IAS E-EXC is a value of its table."""
    from nn_corpora import errors

    for sector, sub, energy, action, ex, why in D.PN_HIGH_ENERGY:
        assert why and action in ("add_candidate", "add_holdout", "needs_paper")
        (ds,) = [v for k, v in errors.entry_data_sets(sub[:5]).items() if k[1] == sub]
        labels = list(ds.labels)
        en = labels.index("EN")
        assert all(abs(r[en] - energy) < 1 for r in ds.data), sub
        if ex is not None:
            col = next(i for i, l in enumerate(labels) if l in ("E-EXC", "E-LVL"))
            assert any(abs(r[col] - ex) < 1e-6 for r in ds.data), sub


def test_16o_28si_evaluation_sets_and_pruitt_water_components():
    """Kyle 12-10: 16O / 28Si evaluation labels as for 12C; Pruitt water samples carry the entry and water terms."""
    for spec_ in D.EVAL_SETS.values():
        stem = {(16, 8): "O_16", (28, 14): "Si_28"}[spec_["target"]]
        recs = {r["EXFORAccessionNumber"]: r for p, r in records(("neutron_total",), ("elm_light",)) if p.stem == stem}
        for sub in spec_["members"]:
            assert recs[sub]["selection"]["evaluation_sets"][spec_["name"]]["status"] == "member", sub
        for sub in spec_["set_aside"]:
            assert recs[sub]["selection"]["evaluation_sets"][spec_["name"]]["status"] == "set_aside", sub
        for sub, note in spec_["flags"].items():
            assert note in recs[sub]["selection"]["flags"]
    for p, r in records(("neutron_total",)):
        comps = r["normalization_components"]
        assert r["data"]["systematic_normalization_error"] == pytest.approx(
            float(np.sqrt(sum(c["fraction"] ** 2 for c in comps))))
        if r["EXFORAccessionNumber"] in D.NORM_COMPONENTS:
            assert [c["group"] for c in comps] == ["14661", "14661/water"]
            assert comps[1]["fraction"] == D.WATER_TERM and r["selection"]["default_use"] is True
        elif r["EXFORAccessionNumber"].startswith("14661"):  # water term pending Kyle: entry term only
            assert [c["group"] for c in comps] == ["14661"]


def test_pruitt_energy_systematic_and_run_configuration():
    """Pruitt 2020 (12-10): energy-dependent systematic above 100 MeV in y_err_sys_point; run configuration metadata."""
    e0, e1, f1, _ = D.ENERGY_SYSTEMATIC["14661"]
    seen = 0
    for p, r in records(("neutron_total",)):
        if not r["EXFORAccessionNumber"].startswith("14661"):
            continue
        seen += 1
        x, y = np.asarray(r["data"]["x"]), np.abs(np.asarray(r["data"]["y"]))
        sp, ey = np.asarray(r["data"]["y_err_sys_point"], float), np.asarray(r["data"]["y_err"], float)
        hi = x >= e1 - 5
        want = f1 * np.clip((x - e0) / (e1 - e0), 0, None) * y
        assert np.all(sp[hi] >= want[hi] * (1 - 1e-9)) and np.all(ey >= want * (1 - 1e-9))
        assert r["energy_dependent_systematic"]["fraction_at_E1"] == f1
        if r["EXFORAccessionNumber"] in D.RUN_CONFIGURATION:
            assert r["run_configuration"]["group"] == D.RUN_CONFIGURATION[r["EXFORAccessionNumber"]]["group"]
    assert seen >= 8
