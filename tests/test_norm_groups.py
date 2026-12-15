"""Shared normalisation of the angular records (nn_corpora.norm_groups) on mock records (no EXFOR)."""
import json
import math

import pytest

from nn_corpora import norm_groups as NG

U = NG.Unit


def test_subentries_of_one_entry_with_one_reference_and_kind_share_a_group():
    units = [U("11111002", "xs", 0.05, "J,PR,1,2,1970", "Pb-208"), U("11111003", "xs", 0.10, "J,PR,1,2,1970", "Pb-208"),
             U("11111004", "xs", 0.05, "J,NP,3,4,1972", "Pb-208"), U("11111005", "ay", 0.05, "J,PR,1,2,1970", "Pb-208"),
             U("22222002", "xs", 0.07, "", "Pb-208")]
    g = NG.assign(units, overrides={})
    assert g[("11111002", "xs")] == ("11111/xs/Pb-208", [{"group": "11111/xs/Pb-208", "fraction": 0.05, "kind": "scale",
                                                    "reason": g[("11111002", "xs")][1][0]["reason"]}])
    name, comps = g[("11111003", "xs")]
    assert name == "11111/xs/Pb-208" and [c["group"] for c in comps] == ["11111/xs/Pb-208", "11111003"]
    assert math.hypot(*(c["fraction"] for c in comps)) == pytest.approx(0.10)       # its own total
    assert comps[1]["fraction"] == pytest.approx(math.sqrt(0.10 ** 2 - 0.05 ** 2))
    assert g[("11111004", "xs")][0] == "11111004"                                     # another reference: alone
    assert g[("11111005", "ay")][0] == "11111005"                                     # A_y apart
    assert g[("22222002", "xs")] == ("22222002", [{"group": "22222002", "fraction": 0.07, "kind": "scale",
                                                    "reason": "the subentry's normalisation"}])


def test_names_where_references_split_a_kind_and_a_subentry_has_both_kinds():
    units = [U("33333002", "xs", 0.05, "A", "C-12"), U("33333003", "xs", 0.05, "A", "C-12"),
             U("33333004", "xs", 0.05, "B", "C-12"), U("33333005", "xs", 0.05, "B", "C-12"),
             U("44444002", "xs", 0.05, "R"), U("44444002", "ay", 0.03, "R")]
    g = NG.assign(units, overrides={})
    assert g[("33333002", "xs")][0] == "33333/xs/C-12/33333002" and g[("33333005", "xs")][0] == "33333/xs/C-12/33333004"
    assert g[("44444002", "xs")][0] == "44444002/xs" and g[("44444002", "ay")][0] == "44444002/ay"


def test_overrides_go_either_way():
    units = [U("55555002", "xs", 0.05, "A"), U("55555003", "xs", 0.05, "A"), U("66666002", "xs", 0.04, "C")]
    ov = {"55555003": ("55555003", "a separate run"), "66666002": ("55555/joined", "one beam time"),
          "55555002": ("55555/joined", "one beam time")}
    g = NG.assign(units, overrides=ov)
    assert g[("55555003", "xs")][0] == "55555003" and g[("55555003", "xs")][1][0]["reason"] == "a separate run"
    assert g[("55555002", "xs")][0] == g[("66666002", "xs")][0] == "55555/joined"
    assert g[("66666002", "xs")][1] == [{"group": "55555/joined", "fraction": 0.04, "reason": "one beam time",
                                         "kind": "scale"}]


def _rec(sub, E, norm, sector):
    return {"EXFORAccessionNumber": sub, "energy": E, "sector": sector, "projectile": "proton", "target": "C-12",
            "data": {"x": [10.0, 20.0], "y": [1.0, 2.0], "y_err": [0.1, 0.2], "systematic_normalization_error": norm},
            "chain": [{"op": "read", "args": {"subentry": sub}}]}


def test_apply_writes_every_parent_angular_record_and_leaves_the_direct_copies(tmp_path):
    """The ``*_direct`` copies are written from their parents afterwards (talys_compound.py apply copies the record);
    a stale copy without its parent does not stop the pass."""
    def put(sector, recs):
        d = tmp_path / "elm" / sector
        d.mkdir(parents=True, exist_ok=True)
        (d / "C_12.json").write_text(json.dumps(recs))
    put("elastic_diff_xs", [_rec("77777002", 10.0, 0.05, "elastic_diff_xs"),
                            _rec("77777002", 12.0, 0.05, "elastic_diff_xs")])
    put("charge_exchange", [_rec("77777003", 30.0, 0.08, "charge_exchange")])
    put("elastic_ay", [_rec("77777004", 10.0, 0.03, "elastic_ay")])
    put("elastic_diff_xs_direct", [_rec("77777002", 10.0, 0.05, "elastic_diff_xs_direct"),
                                   _rec("99999002", 10.0, 0.05, "elastic_diff_xs_direct")])
    put("neutron_total", [{**_rec("77777009", None, 0.05, "neutron_total"), "norm_group": "77777"}])
    counts = NG.apply(tmp_path, "elm", ref=lambda entry, sub: "J,PR,1,2,1970", overrides={})
    got = {(p.parent.name, r["EXFORAccessionNumber"], r["energy"]): r
           for p in tmp_path.glob("elm/*/*.json") for r in json.loads(p.read_text())}
    xs = got[("elastic_diff_xs", "77777002", 10.0)]
    assert xs["norm_group"] == "77777/xs/C-12" == got[("charge_exchange", "77777003", 30.0)]["norm_group"]
    assert got[("elastic_diff_xs", "77777002", 12.0)]["normalization_components"] == xs["normalization_components"]
    assert "norm_group" not in got[("elastic_diff_xs_direct", "77777002", 10.0)]
    pn = got[("charge_exchange", "77777003", 30.0)]["normalization_components"]
    assert [c["group"] for c in pn] == ["77777/xs/C-12", "77777003"] and pn[0]["fraction"] == 0.05
    assert got[("elastic_ay", "77777004", 10.0)]["norm_group"] == "77777004"
    assert "normalization_components" not in got[("neutron_total", "77777009", None)]   # integral: not touched
    assert counts["groups at entry level"] == 1 and counts["groups at subentry level"] == 1
    assert counts["records elastic_diff_xs"] == 2 and "records elastic_diff_xs_direct" not in counts


def test_targets_of_one_entry_are_separate_groups():
    """Kyle 12-14: an entry's subentries share a group only on one target as written (a natural sample by its
    element row): same reference and kind on two targets are two groups."""
    units = [U("88888002", "xs", 0.05, "A", "Pb-208"), U("88888003", "xs", 0.05, "A", "Pb-208"),
             U("88888004", "xs", 0.05, "A", "Ca-40"), U("88888005", "xs", 0.05, "A", "Ca-0"),
             U("88888006", "xs", 0.05, "A", "Ca-0")]
    g = NG.assign(units, overrides={})
    assert g[("88888002", "xs")][0] == g[("88888003", "xs")][0] == "88888/xs/Pb-208"
    assert g[("88888004", "xs")][0] == "88888004"
    assert g[("88888005", "xs")][0] == g[("88888006", "xs")][0] == "88888/xs/Ca-0"
