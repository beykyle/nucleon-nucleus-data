"""The ELM calibration evaluation (src/nn_corpora/elm_evaluation.py) and the data it produced in data/elm."""
import copy
import json

import numpy as np
import pytest

from periodictable import elements

from nn_corpora import author_errors, elm_evaluation, spec
from nn_corpora.chain import chain_of, payload_points
from nn_corpora.serialize import Record

ELM = spec.DATA_DIR / "elm"


def _payload(y, e, notes=None):
    return {"EXFORAccessionNumber": "X0000002", "data": {"x": list(range(len(y))), "y": list(y), "y_err": list(e)},
            "notes": list(notes or [])}


def test_floor_raises_only_small_errors_and_keeps_the_originals():
    p = elm_evaluation.evaluate(_payload([1.0, 2.0, 4.0], [0.001, 0.1, 0.5]), "elastic_diff_xs", (208, 82))
    assert p["data"]["y_err"] == pytest.approx([0.02, 0.1, 0.5])
    assert p["data"]["y_err_before_floor"] == pytest.approx([0.001, 0.1, 0.5])
    assert elm_evaluation.MARK in p["notes"]


def test_no_floor_on_analysing_powers():
    p = elm_evaluation.evaluate(_payload([0.1, -0.2], [0.0001, 0.0001]), "elastic_ay", (208, 82))
    assert p["data"]["y_err"] == [0.0001, 0.0001] and "y_err_before_floor" not in p["data"]


def test_steps_recorded_in_the_chain():
    p = elm_evaluation.evaluate(_payload([1.0, 2.0], [0.001, 0.1]), "elastic_diff_xs", (40, 20))
    assert p["chain"] == [{"op": "error_floor", "reason": "ELM calibration evaluation", "frac": 0.02, "idx": "0",
                           "before": [0.001]}]
    again = elm_evaluation.evaluate(copy.deepcopy(p), "elastic_diff_xs", (40, 20))
    assert again == p  # never twice (MARK)
    q = elm_evaluation.evaluate(_payload([0.1], [0.5]), "elastic_diff_xs", (40, 20))
    assert "chain" not in q and elm_evaluation.MARK in q["notes"]  # nothing changed: no step


def test_excluded_targets_dropped(monkeypatch):
    """The mechanism (148Sm was excluded under the old beta2 cut; the rotor rule, Kyle 12-11, excludes none)."""
    assert not elm_evaluation.EXCLUDED_TARGETS
    monkeypatch.setitem(elm_evaluation.EXCLUDED_TARGETS, (148, 62), "test")
    r = [Record(target=(148, 62), payload=_payload([1.0], [0.1])), Record(target=(208, 82), payload=_payload([1.0], [0.1]))]
    out = elm_evaluation.apply(r, "elm", "elastic_diff_xs")
    assert [x.target for x in out] == [(208, 82)]
    assert elm_evaluation.apply(r[:1], "kduq_evaluated", "elastic_diff_xs")  # other corpora untouched


def test_revert_restores_the_published_errors():
    p = elm_evaluation.evaluate(_payload([1.0, 2.0], [0.001, 0.1]), "elastic_diff_xs", (40, 20))
    r = elm_evaluation.revert(p)
    assert r["data"]["y_err"] == [0.001, 0.1] and elm_evaluation.MARK not in r["notes"]
    assert r["chain"] == [] and "y_err_before_floor" not in r["data"]


def _d0049008(x, y, e):
    p = _payload(y, e)
    p.update(EXFORAccessionNumber="D0049008", energy=23.0, ex_energy=0.229)
    p["data"]["x"] = list(x)
    return p


def test_d0049008_triplet_points_and_allowance():
    """26Mg IAS at 23 MeV (DATA_CHECK_pn.md section 1; Kyle 2026-12-01): 18.28 and 26.1 deg removed; 30 % in
    quadrature at every remaining angle."""
    x = [10.45, 18.28, 26.1, 33.89, 57.13, 64.8]
    y = [1.0, 1.0, 1.0, 2.0, 1.0, 1.0]
    e = [0.18, 0.06, 0.2, 0.34, 0.07, 0.05]
    p = elm_evaluation.evaluate(_d0049008(x, y, e), "charge_exchange", (26, 12))
    d = p["data"]
    assert d["x"] == [10.45, 33.89, 57.13, 64.8]
    assert d["y_err_before_added_error"] == pytest.approx([0.18, 0.34, 0.07, 0.05])
    assert d["y_err"] == pytest.approx([np.hypot(0.18, 0.3), np.hypot(0.34, 0.6), np.hypot(0.07, 0.3),
                                        np.hypot(0.05, 0.3)])
    assert any("removed 2 point(s)" in n for n in p["notes"]) and any("added error 30 %" in n for n in p["notes"])
    assert [s["op"] for s in p["chain"]] == ["drop", "error_add"] and p["chain"][0]["removed"] == "1-2"
    # other final states / energies of the subentry untouched
    q = _d0049008(x, y, e)
    q["ex_energy"] = 0.418
    assert elm_evaluation.evaluate(q, "charge_exchange", (26, 12))["data"]["x"] == x
    with pytest.raises(ValueError):  # a listed point that is gone is an error, not a silent no-op
        elm_evaluation.evaluate(_d0049008([10.45, 33.89, 41.67], [1.0] * 3, [0.1] * 3), "charge_exchange", (26, 12))


def test_new_drops_have_reasons():
    for sub in ("O0287004", "O0287010", "C0622002", "14662004"):
        assert author_errors.drop_reason(sub, "elm")
    assert author_errors.drop_reason("O0287011", "elm") is None  # the tabulated Van Oers data stay
    assert author_errors.drop_reason("14662005", "elm") is None  # Pruitt 17 MeV stays


def test_rapaport_total_uncertainty():
    """10817 elastic: y_err at least the authors' 5-15 % total, rising with angle."""
    n = 0
    for path, rec in _elm_records():
        if path.parent.name == "elastic_diff_xs" and rec["EXFORAccessionNumber"].startswith("10817"):
            x, y, e = (np.asarray(rec["data"][k]) for k in ("x", "y", "y_err"))
            rel = e / y
            assert rel[np.argmin(x)] >= 0.05 - 1e-9 and rel[np.argmax(x)] >= 0.15 - 1e-9
            n += 1
    assert n > 0


def _elm_records():
    for path in ELM.glob("*/*.json"):
        if path.parent.name.startswith("_"):
            continue
        for rec in json.loads(path.read_text()):
            yield path, rec


def test_elm_data_carry_the_evaluation():
    """Every ELM record has been through the evaluation; no excluded target or dropped entry remains."""
    n = 0
    for path, rec in _elm_records():
        if path.parent.name.endswith("_direct"):
            continue
        n += 1
        assert elm_evaluation.MARK in rec.get("notes", []), path
        assert not any(path.stem == f"{elements[Z].symbol}_{A}" for A, Z in elm_evaluation.EXCLUDED_TARGETS), path
        assert not str(rec["EXFORAccessionNumber"]).startswith("C0622"), path
        assert elm_evaluation.excluded_record(rec) is None, (path, rec["EXFORAccessionNumber"], rec.get("energy"))
        if path.parent.name in elm_evaluation.FLOOR_SECTORS:
            y, e = np.abs(rec["data"]["y"]), np.asarray(rec["data"]["y_err"])
            assert np.all(e >= elm_evaluation.REL_ERR_FLOOR * y * (1 - 1e-9)), (path, rec["EXFORAccessionNumber"])
    assert n > 0


def test_integral_normalisations_and_systematics():
    """Angle-integrated data carry the authors' normalisations and Pruitt's per-point ERR-SYS."""
    seen = set()
    for path, rec in _elm_records():
        if path.parent.name not in ("neutron_total", "proton_reaction"):
            continue
        sub, d = rec["EXFORAccessionNumber"], rec["data"]
        for key in (sub, sub[:5]):
            if key in author_errors.NORM:
                # the integral curation's own value where it adds to the authors' (13569018: + 0.1 % unfolding)
                from nn_corpora import elm_integral as D

                want = D.AUTHOR_NORM[sub][0] if sub in D.AUTHOR_NORM else author_errors.NORM[key][0]
                if sub in D.COMPOSITION_NORM:  # an added composition term (13569012, Kyle 12-10)
                    want = float(np.hypot(want, D.COMPOSITION_NORM[sub][0]))
                assert d["systematic_normalization_error"] == pytest.approx(want), sub
                seen.add(key)
                break
        if sub[:5] in author_errors.SYS_COLUMN:
            e = np.asarray(d.get("y_err_before_floor", d["y_err"])) / np.abs(d["y"])
            assert np.all(e > 0.004), sub  # ERR-S (+) ERR-SYS, ERR-SYS alone ~0.5 %
            seen.add(sub[:5])
    assert {"13569010", "13569018", "D0356006", "O0341", "O0081", "14661"} <= seen


def test_shared_row_pointers_restored():
    """Greenlees et al., PRC 3, 1231 (1971), p + 64Ni/90Zr/120Sn at 9.7 MeV (O0393005/007/008): sigma (pointer 1) and
    Ay (pointer 2) share the DATA rows, Ay on every other row and sigma blank on one row. Before the interleaved-pointer
    fix the blank cells (NaN value, zero error) dropped the set whole; now each set keeps exactly its own rows."""
    counts = {}
    for path, rec in _elm_records():
        sub = str(rec["EXFORAccessionNumber"])
        if sub in ("O0393005", "O0393007", "O0393008"):
            counts[(path.parent.name, sub)] = len(rec["data"]["x"])
            assert np.all(np.isfinite(rec["data"]["y"])) and np.all(np.asarray(rec["data"]["y_err"]) > 0)
    assert counts == {(s, sub): n for sub, (nxs, nay) in {"O0393005": (58, 28), "O0393007": (57, 42),
                                                          "O0393008": (33, 28)}.items()
                      for s, n in (("elastic_diff_xs", nxs), ("elastic_diff_xs_direct", nxs), ("elastic_ay", nay))}


def _before_floor(rec):
    """(x, y, y_err) of a record before its ELM error floor: its chain undone from the end through the error_floor
    step (in the _direct sectors also the compound-elastic subtraction after it: y is then the measured one)."""
    chain, p = chain_of(rec), payload_points(rec)
    for step in reversed(chain):
        p = step.undo(p)
        if step.op == "error_floor":
            break
    return p.x, p.y, p.y_err


def test_o0393007_misprinted_errors_corrected():
    """Greenlees et al., PRC 3, 1231 (1971), p + 90Zr at 9.7 MeV (O0393007): EXFOR's ERR-T at 88.0 and 90.5 deg is
    0.15 and 0.14 mb/sr (0.17 %), a decimal slip for 1.5 and 1.4 mb/sr (elm.UNCERTAINTY_PATCHES, PI 2026-12-01). The
    published (pre-floor) errors carry the correction in both sectors, so a corpus that reverts the 2 % floor (sm3)
    gets 1.7 %, not 0.17 %; every other point keeps EXFOR's relative error (1.3-2.1 %)."""
    fixed = {88.0: 1.5 / 89.4, 90.5: 1.4 / 81.2}
    seen = set()
    for path, rec in _elm_records():
        if str(rec["EXFORAccessionNumber"]) != "O0393007" or path.parent.name == "elastic_ay":
            continue
        x, y, e = _before_floor(rec)
        rel = e / np.abs(y)
        for theta, r in fixed.items():
            i = int(np.argmin(np.abs(x - theta)))
            assert abs(x[i] - theta) < 0.06 and rel[i] == pytest.approx(r, rel=1e-6), (path, theta, rel[i])
        assert np.all((rel > 0.0125) & (rel < 0.021)), path
        assert sum("decimal slip" in n for n in rec["notes"]) == 2
        seen.add(path.parent.name)
    assert seen == {"elastic_diff_xs", "elastic_diff_xs_direct"}


def test_o0393005_transcription_slip_corrected():
    """Greenlees et al., PRC 3, 1231 (1971), p + 64Ni at 9.69 MeV (O0393005): EXFOR's 286 mb/sr at 50.7 deg is read
    as 186 mb/sr (elm.POINT_FIXES; PI 2026-12-01), with a 10 % error (elm.UNCERTAINTY_PATCHES), in both sectors; the
    point now lies between its neighbours."""
    seen = set()
    for path, rec in _elm_records():
        if str(rec["EXFORAccessionNumber"]) != "O0393005" or path.parent.name == "elastic_ay":
            continue
        x, y, e = _before_floor(rec)
        i = int(np.argmin(np.abs(x - 50.7)))
        assert abs(x[i] - 50.7) < 0.06
        assert y[i - 1] > y[i] > y[i + 1], (path, y[i - 1: i + 2])
        assert e[i] / abs(y[i]) == pytest.approx(0.10, rel=1e-6)
        assert sum("186 mb/sr" in n for n in rec["notes"]) == 2
        seen.add(path.parent.name)
    assert seen == {"elastic_diff_xs", "elastic_diff_xs_direct"}
