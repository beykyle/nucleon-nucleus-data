"""The ELM-family record schema (Kyle 12-10 design: nnd curates and annotates, calibrations split; docs/RECORD_SCHEMA.md)
and the review-F switches (EXFOR errors, SPSDD, Clark frames, unresolved value frames)."""
from __future__ import annotations

import json
import os

import pytest

from nn_corpora import annotate, elm_integral as D, spec, x4text


# -- unit ----------------------------------------------------------------------------------------------------------------

def _rec(sub="A0001002", energy=None, x=(1.0, 20.0, 50.0), **kw):
    return {"EXFORAccessionNumber": sub, "data": {"x": list(x)}, **({"energy": energy} if energy else {}), **kw}


def test_block_status_group_stratum_and_core():
    b = annotate.block(_rec(), "neutron_total", (208, 82))
    assert b["status"] == "use" and b["reasons"] == [] and not b["core"]
    assert (b["group"], b["group_kind"]) == ("A0001", "entry")
    assert b["stratum"] == {"sector": "neutron_total", "a_tier": "heavy", "energy_bands": {"0-10": 1, "10-30": 1,
                                                                                          "30-80": 1},
                            "energy_band_majority": "0-10"}
    b = annotate.block(_rec("13735002", norm_group="13735", selection={"default_use": False, "reasons": ["r"],
                                                                         "flags": ["f"]}),
                       "neutron_total_direct", (12, 6))
    assert b["status"] == "excluded" and b["reasons"] == ["r"] and b["flags"] == ["f"]
    assert b["core"] and "ORELA" in b["core_reason"] and b["group_kind"] == "norm_group"
    assert b["stratum"]["sector"] == "neutron_total" and b["stratum"]["a_tier"] == "12C"
    b = annotate.block(_rec(energy=45.0, x=(10, 20)), "elastic_diff_xs", (96, 40))
    assert b["stratum"]["energy_bands"] == {"30-80": 2} and b["stratum"]["a_tier"] == "Zr-Sn"
    assert annotate.a_tier(88, 38) == "Ni-Sr" and annotate.a_tier(0, 40) == "Zr-Sn"
    with pytest.raises(ValueError, match="only True / False"):
        annotate.block(_rec(selection={"default_use": "holdout_only"}), "neutron_total", (90, 40))


def test_core_list_has_reasons_and_covers_the_anchors_and_evaluation_members():
    assert all(why for why in D.CORE.values()) and all(len(k) in (5, 8) for k in D.CORE)
    for k in ("14269", "13735", "13569010", *D.EVAL_12C_MEMBERS):
        assert D.core_reason(k + ("002" if len(k) == 5 else "")), k
    for spec_ in D.EVAL_SETS.values():
        assert all(D.core_reason(s) for s in spec_["members"])
    assert all(why for why in D.CORE_PROPOSED.values()) and not set(D.CORE_PROPOSED) & set(D.CORE)


def test_out_of_domain_reasons_and_switches():
    assert set(D.OUT_OF_DOMAIN) == set(D.OUT_OF_DOMAIN_TO_TEST) == {"deformed", "inverse-kinematics", "odd-A"}
    assert "not yet" in D.OUT_OF_DOMAIN["odd-A"]


def test_spsdd_status_parser():
    assert x4text.spsdd_in(["(SCSRS)", "(SPSDD,11286003)"]) == (True, "11286003")
    assert x4text.spsdd_in(["(TABLE) Data received (SPSDD,20302008) Final data set"]) == (True, "20302008")
    assert x4text.spsdd_in(["(SPSDD)"]) == (True, None)
    assert x4text.spsdd_in(["(SCSRS)", "(DEP,11286003)"]) == (False, None)


def test_exfor_error_drop_t0108009():
    assert "104 MeV" in D.drop_reason("T0108009", "elm") and D.drop_reason("T0152006", "sm3") is None


@pytest.mark.skipif(not os.environ.get("X43I_DATAPATH"), reason="needs the EXFOR database (X43I_DATAPATH)")
@pytest.mark.parametrize("sub", sorted(D.SPSDD_KNOWN))
def test_spsdd_rule_drops_each_known_case(sub):
    by, _ = D.SPSDD_KNOWN[sub]
    assert x4text.superseded(sub) == (True, by)
    assert "SPSDD" in D.drop_reason(sub, "elm_light") and D.drop_reason(sub, "kduq") is None
    if by:
        assert not x4text.superseded(by)[0]


# -- written data --------------------------------------------------------------------------------------------------------

def records(corpora=spec.ELM_CORPORA):
    for c in corpora:
        for path in sorted((spec.DATA_DIR / c).glob("*/*.json")):
            for r in json.loads(path.read_text()):
                yield c, path, r


built = pytest.mark.skipif(not (spec.DATA_DIR / D.TEST_CORPUS).is_dir(), reason="elm_test not built")


@built
def test_every_elm_family_record_has_the_curation_block():
    n = 0
    for c, path, r in records():
        n += 1
        cur = r["curation"]
        sub = r["EXFORAccessionNumber"]
        assert cur["status"] in ("use", "excluded"), (path, sub)
        assert (cur["status"] == "excluded") == bool(cur["reasons"]), (path, sub)
        if "selection" in r:
            assert r["selection"]["default_use"] in (True, False), (path, sub)
            assert (cur["status"] == "use") is r["selection"]["default_use"], (path, sub)
        assert cur["core"] is (D.core_reason(sub) is not None) and cur["core_reason"] == D.core_reason(sub)
        assert cur["group"] == (r.get("norm_group") or sub[:5])
        st = cur["stratum"]
        assert st["sector"] == path.parent.name.removesuffix("_direct") and st["a_tier"] and st["energy_bands"]
        assert sum(st["energy_bands"].values()) == len(r["data"]["x"])
        assert "holdout" not in json.dumps(r.get("selection", {})).lower().replace("hold-out reference", "")
    assert n > 10000


@built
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


@built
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


@built
def test_clark_sets_are_not_converted_twice_and_unresolved_frames_are_flagged():
    clark = 0
    for c, path, r in records():
        sub, notes = r["EXFORAccessionNumber"], r["notes"] if isinstance(r["notes"], list) else [r["notes"]]
        if sub.startswith("O0287") and sub[:8] in ("O0287011", "O0287013", "O0287014", "O0287015", "O0287017"):
            clark += 1
            assert any("angles taken as CM although EXFOR codes them lab" in n for n in notes), sub
            assert not any("Jacobian" in n or "converted scattering angles" in n for n in notes), sub
        if any("inconsistent coding" in n for n in notes):
            assert r["value_frame_unresolved"].startswith("value frame unresolved"), (path, sub)
            assert any(f.startswith("value_frame_unresolved") for f in r["curation"]["flags"]), (path, sub)
    assert clark >= 5


@built
def test_derived_and_other_corpora_carry_no_curation_block():
    for c in ("sm3", "kduq", "kduq_evaluated_direct", "test"):
        for path in sorted((spec.DATA_DIR / c).glob("*/*.json")):
            assert not any("curation" in r for r in json.loads(path.read_text())), path
