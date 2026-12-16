"""The ELM calibration evaluation (src/nn_corpora/elm_evaluation.py) and the data it produced in data/elm."""
import copy
import json

import numpy as np
import pytest

from pathlib import Path

from nn_corpora import author_errors, decisions, elm_evaluation, spec, windows
from nn_corpora.chain import chain_of, errors_before_added_error, payload_points, pre_floor_errors
from nn_corpora.serialize import record_files

ELM = spec.DATA_DIR / "elm"
#: the window table of the unit tests (a fixture, not spec/windows.csv)
TABLE = windows.load(Path(__file__).parent / "fixtures" / "windows.csv")


def _payload(y, e, notes=None):
    return {"EXFORAccessionNumber": "X0000002", "corpus": "elm", "projectile": "neutron", "energy": 50.0,
            "data": {"x": list(range(len(y))), "y": list(y), "y_err": list(e)}, "notes": list(notes or [])}


def test_floor_raises_only_small_errors_and_keeps_the_originals():
    p = elm_evaluation.evaluate(_payload([1.0, 2.0, 4.0], [0.001, 0.1, 0.5]), "elastic_diff_xs", (208, 82), table=TABLE)
    assert p["data"]["y_err"] == pytest.approx([0.02, 0.1, 0.5])
    assert pre_floor_errors(p) == pytest.approx([0.001, 0.1, 0.5])
    assert p["evaluations"] == [elm_evaluation.MARK] and p["notes"] == []  # schema v2: no floor note


def test_no_floor_on_analysing_powers():
    p = elm_evaluation.evaluate(_payload([0.1, -0.2], [0.0001, 0.0001]), "elastic_ay", (208, 82), table=TABLE)
    assert p["data"]["y_err"] == [0.0001, 0.0001] and "chain" not in p


def test_steps_recorded_in_the_chain():
    p = elm_evaluation.evaluate(_payload([1.0, 2.0], [0.001, 0.1]), "elastic_diff_xs", (40, 20), table=TABLE)
    assert p["chain"] == [{"op": "error_floor", "reason": elm_evaluation.FLOOR_REASON, "frac": 0.02, "idx": "0",
                           "before": [0.001]}]
    again = elm_evaluation.evaluate(copy.deepcopy(p), "elastic_diff_xs", (40, 20), table=TABLE)
    assert again == p  # never twice (MARK)
    q = elm_evaluation.evaluate(_payload([0.1], [0.5]), "elastic_diff_xs", (40, 20), table=TABLE)
    assert "chain" not in q and elm_evaluation.MARK in q["evaluations"]  # nothing changed: no step


def test_revert_restores_the_published_errors():
    p = elm_evaluation.evaluate(_payload([1.0, 2.0], [0.001, 0.1]), "elastic_diff_xs", (40, 20), table=TABLE)
    r = elm_evaluation.revert(p)
    assert r["data"]["y_err"] == [0.001, 0.1] and "evaluations" not in r
    assert r["chain"] == []


def _d0049008(x, y, e):
    p = _payload(y, e)
    p.update(EXFORAccessionNumber="D0049008", energy=23.0, ex_energy=0.229, corpus="elm_light", projectile="proton")
    p["data"]["x"] = list(x)
    return p


def test_d0049008_triplet_points_and_allowance():
    """26Mg IAS at 23 MeV (DATA_CHECK_pn.md section 1; Kyle 2026-12-01): 18.28 and 26.1 deg removed; 30 % in
    quadrature at every remaining angle."""
    x = [10.45, 18.28, 26.1, 33.89, 57.13, 64.8]
    y = [1.0, 1.0, 1.0, 2.0, 1.0, 1.0]
    e = [0.18, 0.06, 0.2, 0.34, 0.07, 0.05]
    p = elm_evaluation.evaluate(_d0049008(x, y, e), "charge_exchange", (26, 12), table=TABLE)
    d = p["data"]
    assert d["x"] == [10.45, 33.89, 57.13, 64.8]
    assert errors_before_added_error(p) == pytest.approx([0.18, 0.34, 0.07, 0.05])
    assert d["y_err"] == pytest.approx([np.hypot(0.18, 0.3), np.hypot(0.34, 0.6), np.hypot(0.07, 0.3),
                                        np.hypot(0.05, 0.3)])
    assert [s["op"] for s in p["chain"]] == ["drop", "error_add"] and p["chain"][0]["removed"] == "1-2"
    # other final states / energies of the subentry untouched
    q = _d0049008(x, y, e)
    q["ex_energy"] = 0.418
    assert elm_evaluation.evaluate(q, "charge_exchange", (26, 12), table=TABLE)["data"]["x"] == x
    with pytest.raises(ValueError):  # a listed point that is gone is an error, not a silent no-op
        elm_evaluation.evaluate(_d0049008([10.45, 33.89, 41.67], [1.0] * 3, [0.1] * 3), "charge_exchange", (26, 12),
                                table=TABLE)


def test_new_drops_have_reasons():
    for sub in ("C0622002", "14662004"):
        assert decisions.drop_reason(sub, "elm")
    # the digitised Van Oers copies give way to the tables (elm_curate.drop_duplicate_records)
    doc = json.loads((ELM / "excluded.json").read_text())
    dup = {e["subentry"] for e in doc["sectors"]["elastic_diff_xs"]["excluded"]
           if e["chain"][-1].get("register") == "elm_curate.drop_duplicate_records"}
    assert {"O0287004", "O0287010"} <= dup
    assert decisions.drop_reason("O0287011", "elm") is None  # the tabulated Van Oers data stay
    assert decisions.drop_reason("14662005", "elm") is None  # Pruitt 17 MeV stays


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
    for path in record_files(ELM.glob("*/*.json")):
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
        assert elm_evaluation.MARK in rec.get("evaluations", []), path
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
                from nn_corpora import decisions as D

                want = D.AUTHOR_NORM[sub][0] if sub in D.AUTHOR_NORM else author_errors.NORM[key][0]
                if sub in D.COMPOSITION_NORM:  # an added composition term (13569012, Kyle 12-10)
                    want = float(np.hypot(want, D.COMPOSITION_NORM[sub][0]))
                assert d["systematic_normalization_error"] == pytest.approx(want), sub
                seen.add(key)
                break
        if sub[:5] in author_errors.SYS_COLUMN:
            e = pre_floor_errors(rec) / np.abs(d["y"])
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


def _angular(energy, projectile="neutron", corpus="elm_light", **kw):
    return {"EXFORAccessionNumber": "X0000002", "corpus": corpus, "projectile": projectile, "energy": energy,
            "data": {"x": [10.0, 20.0], "y": [1.0, 0.5], "y_err": [0.1, 0.05]}, **kw}


def test_angular_window_status_n_and_p():
    """dsigma/dOmega, its _direct copy and A_y, neutrons and protons, and the (p,n) to the IAS with the proton row:
    lo <= E < hi of W_ang outside its band excluded, the reason naming the window and the row's evidence; inside the
    band W_ang_check a mark (window, range, reason, evidence)."""
    st = elm_evaluation.window_status
    for sector in windows.ANGULAR_SECTORS:
        assert st(_angular(1.5), sector, (12, 6), table=TABLE) is None  # 12C(n): below the band 2.0-12.2
        status, why = st(_angular(2.0), sector, (12, 6), table=TABLE)
        assert status == "excluded" and "2-12.2 MeV of 12C(n)" in why and "evidence/windows.md#c12-n" in why
        assert st(_angular(12.2), sector, (12, 6), table=TABLE) is None
        assert st(_angular(9.0, "proton"), sector, (12, 6), table=TABLE)[0] == "excluded"
        kind, band = st(_angular(14.0, "proton"), sector, (12, 6), table=TABLE)
        assert kind == "band" and band["window"] == "ang" and band["range_MeV"] == [10.24, 20.48]
        assert "band 10.24-20.48 MeV" in band["reason"] and band["evidence"].startswith("evidence/windows.md#")
        assert st(_angular(20.48, "proton"), sector, (12, 6), table=TABLE) is None
    assert st(_angular(3.0), "neutron_total", (12, 6), table=TABLE) is None
    nat = st(_angular(3.0, natural_target=True), "elastic_diff_xs", (12, 6), table=TABLE)
    assert "natC(n)" in nat[1]  # a natural sample uses its element's row
    with pytest.raises(windows.MissingRow):
        st(_angular(3.0), "elastic_diff_xs", (14, 6), table=TABLE)
    from test_reason_hygiene import offending

    assert offending(why) is None and offending(nat[1]) is None and offending(band["reason"]) is None


def test_window_status_on_the_selection():
    """Inside the clear part: excluded with the reason; inside the band: the status untouched and the mark added."""
    q = elm_evaluation.evaluate(_angular(3.0), "elastic_diff_xs", (12, 6), table=TABLE)
    (why,) = q["selection"]["reasons"]
    assert q["selection"]["default_use"] is False and "angular window" in why
    q = elm_evaluation.evaluate(_angular(14.0, "proton"), "elastic_ay", (12, 6), table=TABLE)
    assert q["selection"]["window_band"]["range_MeV"] == [10.24, 20.48] and "default_use" not in q["selection"]
    excl = _angular(14.0, "proton", selection={"default_use": False, "reasons": ["other"], "flags": []})
    q = elm_evaluation.evaluate(excl, "elastic_diff_xs", (12, 6), table=TABLE)
    assert q["selection"]["default_use"] is False and q["selection"]["reasons"] == ["other"]
    assert q["selection"]["window_band"]["range_MeV"] == [10.24, 20.48]
    excl = _angular(3.0, selection={"default_use": False, "reasons": ["other"], "flags": []})
    q = elm_evaluation.evaluate(excl, "elastic_diff_xs", (12, 6), table=TABLE)
    assert q["selection"]["reasons"][0] == "other" and len(q["selection"]["reasons"]) == 2


def _sector_records(root, sector):
    for path in record_files((root / sector).glob("*.json")):
        for rec in json.loads(path.read_text()):
            yield path, rec


@pytest.mark.skipif(not windows.TABLE.exists(), reason="spec/windows.csv is not on this branch")
@pytest.mark.parametrize("corpus", ["elm", "elm_light"])
def test_window_status_in_data(corpus):
    """Every angular record inside its window's clear part is excluded with the reason; inside its band it carries the
    mark."""
    from nn_corpora import serialize

    root = spec.DATA_DIR / corpus
    n = 0
    for sector in windows.ANGULAR_SECTORS:
        for path, rec in _sector_records(root, sector):
            ws = elm_evaluation.window_status(rec, sector, serialize.parse_target_symbol(rec["target"]))
            cur = rec["curation"]
            if ws is None:
                continue
            n += 1
            kind, what = ws
            if kind == "excluded":
                assert cur["status"] == "excluded" and what in cur["reasons"], path
            else:
                assert cur.get("window_band") == what, path
    assert n > 0


@pytest.mark.parametrize("corpus", ["elm", "elm_light"])
def test_direct_copies_inherit_the_parent_curation(corpus):
    """Each _direct record is its parent's copy: the same curation status and reasons, selection and point drops."""
    root = spec.DATA_DIR / corpus
    for parent_sector in ("elastic_diff_xs", "proton_reaction"):
        parents = {}
        for path, rec in _sector_records(root, parent_sector):
            key = (path.stem, rec["EXFORAccessionNumber"], rec.get("pointer"), rec.get("run"), rec.get("energy"),
                   rec.get("ex_energy"), rec["projectile"])
            parents.setdefault(key, []).append(rec)
        n = 0
        for path, rec in _sector_records(root, parent_sector + "_direct"):
            key = (path.stem, rec["EXFORAccessionNumber"], rec.get("pointer"), rec.get("run"), rec.get("energy"),
                   rec.get("ex_energy"), rec["projectile"])
            matches = [p for p in parents.get(key, []) if p["data"]["x"] == rec["data"]["x"]]
            assert matches, (path, key)
            p = matches[0]
            assert rec["curation"]["status"] == p["curation"]["status"], (path, key)
            assert rec["curation"]["reasons"] == p["curation"]["reasons"], (path, key)
            assert rec.get("selection") == p.get("selection"), (path, key)
            assert rec.get("regions") == p.get("regions"), (path, key)
            assert [s for s in rec["chain"] if s["op"] != "add_model"] == p["chain"], (path, key)
            n += 1
        assert n > 0, parent_sector
