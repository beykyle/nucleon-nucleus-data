"""The ELM-family record schema (Kyle 12-10 design: nnd curates and annotates, calibrations split; docs/RECORD_SCHEMA.md)
and the review-F switches (EXFOR errors, SPSDD, Clark frames, unresolved value frames)."""
from __future__ import annotations

import json
import os

import pytest

from nn_corpora import annotate, decisions as D, spec, x4text
from nn_corpora.serialize import record_files


# -- unit ----------------------------------------------------------------------------------------------------------------

def _rec(sub="A0001002", energy=None, x=(1.0, 20.0, 50.0), **kw):
    return {"EXFORAccessionNumber": sub, "data": {"x": list(x)}, **({"energy": energy} if energy else {}), **kw}


def test_block_status_group_stratum_and_core():
    b = annotate.block(_rec(), "neutron_total", (208, 82))
    assert b["status"] == "use" and b["reasons"] == [] and not b["core"]
    assert b["group"] == "A0001"
    assert b["stratum"] == {"sector": "neutron_total", "a_tier": "heavy", "energy_bands": {"0-10": 1, "10-30": 1,
                                                                                          "30-80": 1},
                            "energy_band_majority": "0-10"}
    b = annotate.block(_rec("13735002", norm_group="13735/x", selection={"default_use": False, "reasons": ["r"],
                                                                           "flags": ["f"]}),
                       "neutron_total_direct", (12, 6))
    assert b["status"] == "excluded" and b["reasons"] == ["r"] and b["flags"] == ["f"]
    assert b["core"] and "ORELA" in b["core_reason"] and b["group"] == "13735"  # the entry, not the norm group
    assert not annotate.block(_rec("13735002"), "neutron_total", (208, 82), D.TEST_CORPUS)["core"]  # never in elm_test
    assert b["stratum"]["sector"] == "neutron_total" and b["stratum"]["a_tier"] == "12C"
    b = annotate.block(_rec(energy=45.0, x=(10, 20)), "elastic_diff_xs", (96, 40))
    assert b["stratum"]["energy_bands"] == {"30-80": 2} and b["stratum"]["a_tier"] == "Zr-Sn"
    assert annotate.a_tier(88, 38) == "Ni-Sr" and annotate.a_tier(0, 40) == "Zr-Sn"
    with pytest.raises(ValueError, match="only True / False"):
        annotate.block(_rec(selection={"default_use": "holdout_only"}), "neutron_total", (90, 40))


def test_window_band_marks_keep_the_status():
    """Two statuses; the window band is a mark, not a status: an angular record's ``window_band`` moves from the
    selection to ``curation.window_band``, an integral record's ``band_e_range_MeV`` stays in the selection; a written
    mark survives re-annotation."""
    band = {"window": "ang", "range_MeV": [10.24, 20.48], "reason": "r", "evidence": "evidence/windows.md#c"}
    p = _rec(selection={"window_band": band})
    p["curation"] = annotate.block(p, "elastic_diff_xs", (12, 6))
    annotate.slim_selection(p)
    assert p["curation"]["status"] == "use" and p["curation"]["window_band"] == band and "selection" not in p
    assert annotate.block(p, "elastic_diff_xs", (12, 6))["window_band"] == band  # idempotent
    assert "window_band" not in annotate.block(_rec(), "elastic_diff_xs", (12, 6))
    p = _rec(selection={"default_use": True, "reasons": ["remark"], "band_e_range_MeV": [10.24, 20.48]})
    p["curation"] = annotate.block(p, "proton_reaction", (12, 6))
    annotate.slim_selection(p)
    assert p["curation"]["status"] == "use" and annotate.default_use(p)
    assert p["selection"] == {"band_e_range_MeV": [10.24, 20.48], "reasons": ["remark"]}


def test_core_list_has_reasons_and_covers_the_anchors_and_evaluation_members():
    assert all(why for why in D.CORE.values()) and all(len(k) == 8 for k in D.CORE)  # review G: subentry keys
    for k in ("14269003", "13735002", "13569010", *D.EVAL_12C_MEMBERS):
        assert D.core_reason(k), k
    assert D.core_reason("14269002") is None and D.core_reason("14269004") is None  # natC, natCa: not core
    assert "only 40Ca sigma_tot above 80 MeV" in D.core_reason("13569010")
    for spec_ in D.EVAL_SETS.values():
        assert all(D.core_reason(s) for s in spec_["members"])
    assert all(why for why in D.CORE_PROPOSED.values()) and not set(D.CORE_PROPOSED) & set(D.CORE)


def test_out_of_domain_reasons_and_switches(monkeypatch):
    assert set(D.OUT_OF_DOMAIN) == set(D.OUT_OF_DOMAIN_TO_TEST) == {"deformed", "inverse-kinematics", "odd-A"}
    assert "not yet" in D.OUT_OF_DOMAIN["odd-A"] and "natural Sm" in D.OUT_OF_DOMAIN["deformed"]
    assert D.route("deformed", "elm") == ("elm_test", "deformed") and D.route(None, "elm") == ("elm", None)
    monkeypatch.setitem(D.OUT_OF_DOMAIN_TO_TEST, "deformed", False)
    assert D.route("deformed", "elm") == ("elm", None)


def test_spsdd_status_parser():
    assert x4text.spsdd_in(["(SCSRS)", "(SPSDD,11286003)"]) == (True, "11286003")
    assert x4text.spsdd_in(["(TABLE) Data received (SPSDD,20302008) Final data set"]) == (True, "20302008")
    assert x4text.spsdd_in(["(SPSDD)"]) == (True, None)
    assert x4text.spsdd_in(["(SCSRS)", "(DEP,11286003)"]) == (False, None)


def test_exfor_error_drop_t0108009():
    assert "104 MeV" in D.drop_reason("T0108009", "elm") and D.drop_reason("T0152006", "sm3") is None


def test_preliminary_data_are_dropped_with_a_self_contained_reason():
    """Kyle 12-15: preliminary data whose final data are not in EXFOR are excluded by decision (41752002, 10342002,
    10342003); the reason says so, and the reproduction corpora keep them."""
    for sub in ("41752002", "10342002", "10342003"):
        assert D.drop_rule(sub, "elm") == ("decisions.PRELIMINARY", sub,
                                           "preliminary data; the final data are not in EXFOR")
        assert D.drop_reason(sub, "kduq") is None
    assert D.preliminary_reason("12345002") == "preliminary data; the final data are in EXFOR 12345002"


@pytest.mark.skipif(not os.environ.get("X43I_DATAPATH"), reason="needs the EXFOR database (X43I_DATAPATH)")
@pytest.mark.parametrize("sub", sorted(D.SPSDD_KNOWN))
def test_spsdd_rule_drops_each_known_case(sub):
    by, _ = D.SPSDD_KNOWN[sub]
    assert x4text.superseded(sub) == (True, by)
    assert "SPSDD" in D.drop_reason(sub, "elm_light") and D.drop_reason(sub, "kduq") is None
    if by:
        assert not x4text.superseded(by)[0]


@pytest.mark.skipif(not os.environ.get("X43I_DATAPATH"), reason="needs the EXFOR database (X43I_DATAPATH)")
def test_every_in_use_set_with_status_prelm_is_registered():
    """A set EXFOR codes STATUS (PRELM) is in decisions.PRELIMINARY (excluded, or registered with its final data) once
    it is in use: new preliminary sets are not missed."""
    assert x4text.prelm_in(["(PRELM) Preliminary data"]) and not x4text.prelm_in(["(TABLE) Table 2"])
    assert x4text.preliminary("10342002")                  # STATUS (PRELM) in the entry's 001
    in_use = sorted({str(r["EXFORAccessionNumber"])[:8] for _, _, r in records()
                     if (r.get("curation") or {}).get("status", "use") == "use"})
    assert in_use
    missing = [s for s in in_use if x4text.preliminary(s) and s not in D.PRELIMINARY]
    assert not missing, f"STATUS (PRELM) in use but not in decisions.PRELIMINARY: {missing}"


# -- written data --------------------------------------------------------------------------------------------------------

def records(corpora=spec.ELM_CORPORA):
    for c in corpora:
        for path in record_files((spec.DATA_DIR / c).glob("*/*.json")):
            for r in json.loads(path.read_text()):
                yield c, path, r


def test_every_elm_family_record_has_the_curation_block():
    n = 0
    for c, path, r in records():
        n += 1
        cur = r["curation"]
        sub = r["EXFORAccessionNumber"]
        assert cur["status"] in ("use", "excluded"), (path, sub)
        assert (cur["status"] == "excluded") == bool(cur["reasons"]), (path, sub)
        # schema v2: the selection block keeps only what curation does not hold
        assert not {"default_use", "flags", "window_band"} & set(r.get("selection", {})), (path, sub)
        assert not (cur["status"] == "excluded" and r.get("selection", {}).get("reasons")), (path, sub)
        want = None if c == D.TEST_CORPUS else D.core_reason(sub)
        assert cur["core"] is (want is not None) and cur["core_reason"] == want
        assert cur["group"] == sub[:5]
        st = cur["stratum"]
        assert st["sector"] == path.parent.name.removesuffix("_direct") and st["a_tier"] and st["energy_bands"]
        assert sum(st["energy_bands"].values()) == len(r["data"]["x"])
        assert "holdout" not in json.dumps(r.get("selection", {})).lower().replace("hold-out reference", "")
    assert n > 10000


def test_elm_test_holds_exactly_the_out_of_domain_data():
    for c, path, r in records():
        if c == D.TEST_CORPUS:
            assert r["corpus"] == c and r["out_of_domain"] in D.OUT_OF_DOMAIN, path
            assert r["out_of_domain_reason"] == D.OUT_OF_DOMAIN[r["out_of_domain"]]
        else:
            assert "out_of_domain" not in r and r["sector"] != "proton_reaction_inverse", (path, r["EXFORAccessionNumber"])
    for c in ("elm", "elm_light"):
        assert not (spec.DATA_DIR / c / "neutron_total_holdout").exists()
        assert not (spec.DATA_DIR / c / "proton_reaction_inverse").exists()
    secs = {p.name for p in (spec.DATA_DIR / D.TEST_CORPUS).iterdir() if p.is_dir()}
    assert {"neutron_total", "proton_reaction_inverse"} <= secs
    readme = (spec.DATA_DIR / D.TEST_CORPUS / "README.md").read_text()
    assert all(k in readme for k in D.OUT_OF_DOMAIN)


def test_review_f_drops_in_the_written_data():
    subs = {}
    for c, path, r in records(spec.ELM_CORPORA + ("sm3",)):
        subs.setdefault(r["EXFORAccessionNumber"], set()).add(c)
    assert "T0108009" not in subs and "elm" in subs["T0152006"]
    assert not set(D.SPSDD_KNOWN) & set(subs)
    for sub, (by, in_corpus) in D.SPSDD_KNOWN.items():
        if by:
            assert (by in subs) is in_corpus, sub
    assert not (spec.REPO_ROOT / "docs" / "split" / "split_manifest.json").exists()


def test_clark_sets_are_not_converted_twice_and_unresolved_frames_are_flagged():
    clark = 0
    for c, path, r in records():
        sub, notes = r["EXFORAccessionNumber"], r["notes"] if isinstance(r["notes"], list) else [r["notes"]]
        if sub.startswith("O0287") and sub[:8] in ("O0287011", "O0287013", "O0287014", "O0287015", "O0287017"):
            clark += 1
            frames = [s for s in r["chain"] if s["op"] == "frame"]
            assert [s.get("kind") for s in frames] == ["relabel"], sub  # angles taken as CM: relabelled, not converted
        if any("inconsistent coding" in n for n in notes):
            assert r["value_frame_unresolved"].startswith("value frame unresolved"), (path, sub)
            assert any(f.startswith("value_frame_unresolved") for f in r["curation"]["flags"]), (path, sub)
    assert clark >= 5


def test_derived_and_other_corpora_carry_no_curation_block():
    for c in ("sm3", "kduq", "kduq_evaluated_direct", "test"):
        for path in record_files((spec.DATA_DIR / c).glob("*/*.json")):
            assert not any("curation" in r for r in json.loads(path.read_text())), path


def test_deformed_switch_end_to_end(monkeypatch):
    """Review G (4): with OUT_OF_DOMAIN_TO_TEST["deformed"] off, the actinide records route to elm (D.route in
    integral_curate._record) and the elm neutron_total build (scripts/build.py) writes them (deformed_in_domain); on, nothing goes there
    (and no query runs). curate_holdout is stubbed: its query is the slow part, its routing is D.route."""
    import importlib.util
    from types import SimpleNamespace

    from nn_corpora import integral_curate as ic, serialize

    called = []

    def fake_holdout():
        called.append(1)
        corpus, ood = D.route("deformed", "elm")
        p = {"corpus": corpus, "sector": "neutron_total", **({"out_of_domain": ood} if ood else {})}
        return SimpleNamespace(records=[serialize.Record((232, 90), p)], bibtex={"14825": "@x"})

    monkeypatch.setattr(ic, "curate_holdout", fake_holdout)
    assert ic.deformed_in_domain() == ([], {}) and not called
    monkeypatch.setitem(D.OUT_OF_DOMAIN_TO_TEST, "deformed", False)
    recs, bib = ic.deformed_in_domain()
    assert [r.payload["corpus"] for r in recs] == ["elm"] and bib and "out_of_domain" not in recs[0].payload
    import inspect

    spec_ = importlib.util.spec_from_file_location("build", spec.REPO_ROOT / "scripts" / "build.py")
    build = importlib.util.module_from_spec(spec_)
    spec_.loader.exec_module(build)
    assert "ic.deformed_in_domain()" in inspect.getsource(build._integral)
    assert 'payload["corpus"] == D.TEST_CORPUS' in inspect.getsource(build._elm_test_neutron_total)


def test_review_g_fixes_in_the_written_data():
    from nn_corpora import elm_light

    subs = {}
    for c, path, r in records():
        subs.setdefault(r["EXFORAccessionNumber"], []).append((c, path, r))
    for sup in ("22544002", "22160005"):  # superseding sets restored (review G 1)
        assert sup not in elm_light.MANUAL_DROPS and any(c == "elm_light" for c, _, _ in subs[sup]), sup
    for c, path, r in subs["O0287011"]:  # the EXFOR-flagged point removed (review G 5)
        assert not any(abs(x - 63.92) < 0.06 for x in r["data"]["x"])
        assert any("EXFOR FLAG 1" in s.get("reason", "") for s in r["chain"] if s["op"] == "drop")
    (h,) = [r for c, p, r in subs["10896002"] if p.parent.name == "neutron_total"]
    assert h["sample_thickness"]["atoms_per_b"] == 0.0989 and "METHOD" in h["sample_thickness"]["source"]
    assert D.FLAGGED["10896002"] in h["curation"]["flags"]
    for c, path, r in records((D.TEST_CORPUS,)):
        assert r["curation"]["core"] is False


def test_core_adopted_1210():
    """Kyle 12-10: adopted core subentries carry their reason; 13569012 is not core; the 48Ca-only reasons hold."""
    for e, (subs, why) in D._CORE_ADOPTED.items():
        for s in subs.split():
            assert D.core_reason(s) and s[:5] == e
    assert D.core_reason("13569012") is None and D.core_reason("O0239014") is None  # 48Ca dsigma: not in the reason
    assert "only 48Ca A_y at 10-30 MeV" in D.core_reason("O0239015")


def test_core_is_a_curated_list_with_pruitt_1211():
    """Kyle 12-11: core is a best-judgement list (no automatic threshold; a unique-coverage scan only lists candidates);
    Pruitt 14661 is core, every used subentry in elm / elm_light, each with its reason."""
    import inspect
    from pathlib import Path

    from nn_corpora import spec

    assert "No automatic threshold" in D.CORE_CRITERIA
    assert "core_scan" not in inspect.getsource(annotate)  # annotate reads CORE only
    want = {"14661002", "14661003", "14661004", "14661006", "14661008", "14661009", "14661010", "14661014",
            "14661015"}
    assert set(D.PRUITT_CORE_SUBENTRIES) == want
    for s in want:
        assert D.core_reason(s), s
    for s in ("14661006", "14661004", "14661003", "14661009"):
        assert "Pruitt" in D.core_reason(s) and "unique coverage" in D.core_reason(s)
    assert "evaluation member" in D.core_reason("14661014")  # already core as a 12C member: that reason kept
