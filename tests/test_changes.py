"""The change gate (nn_corpora.review.changes, scripts/system_changes.py) on two small builds."""
from __future__ import annotations

import copy
import importlib.util
import json
from pathlib import Path

import pytest

from nn_corpora import windows
from nn_corpora.review import changes as CH

ROOT = Path(__file__).resolve().parents[1]
WINDOWS_HEAD = ",".join(windows.COLUMNS)


def _rec(sub, E, x=(10.0, 20.0, 30.0), y=(3.0, 2.0, 1.0), err=(0.3, 0.2, 0.1), status="use", proj="neutron"):
    return {"EXFORAccessionNumber": sub, "energy": E, "projectile": proj, "type": "ECS", "target": "C-12",
            "notes": ["a note"], "data": {"x": list(x), "y": list(y), "y_err": list(err),
                                          "systematic_normalization_error": 0.05},
            "curation": {"status": status, "reasons": [] if status == "use" else ["why"]},
            "chain": [{"op": "read", "args": {"subentry": sub}}]}


def _write(root: Path, recs, excluded=(), windows=None):
    d = root / "data" / "elm" / "elastic_diff_xs"
    d.mkdir(parents=True)
    (d / "C_12.json").write_text(json.dumps(recs))
    (root / "data" / "elm" / "excluded.json").write_text(json.dumps(
        {"corpus": "elm", "sectors": {"elastic_diff_xs": {"read": 0, "written": len(recs), "excluded_count": 0,
                                                          "excluded": list(excluded)}}}))
    if windows is not None:
        (root / "spec").mkdir()
        (root / "spec" / "windows.csv").write_text(WINDOWS_HEAD + "\n" + "\n".join(windows) + "\n")
    return root


def _excl(sub, reason, stage="curate"):
    return {"subentry": sub, "entry": sub[:5], "target": "C_12", "projectile": "neutron", "energy": 5.0,
            "chain": [{"op": "exclude", "stage": stage, "reason": reason}]}


@pytest.fixture()
def builds(tmp_path):
    base = [_rec("10174002", 3.0), _rec("22847002", 96.0), _rec("99999002", 12.0), _rec("20391003", 8.0),
            _rec("88888002", 14.0)]
    new = copy.deepcopy(base)
    new[0]["curation"] = {"status": "excluded", "reasons": ["inside the window's excluded band"]}   # window
    new[1]["data"]["y_err"] = [0.4, 0.2, 0.1]                                                         # error column
    new[2]["data"]["y"] = [3.3, 2.0, 1.0]                                                             # unexplained
    d = new[3]["data"]
    d["x"], d["y"], d["y_err"] = d["x"][::-1], d["y"][::-1], d["y_err"][::-1]                         # stable sort
    new[4]["notes"] = ["a clearer note"]                                                              # text only
    new.append(_rec("13532002", 20.0))                                                                # new data
    b = _write(tmp_path / "b", base, [_excl("12345002", "no uncertainty")])
    n = _write(tmp_path / "n", new, [_excl("12345002", "no uncertainty given in EXFOR", stage="read")],
               ["elm,C_12,n,2.0-12.2,2.0-10.24,,,,data,evidence/windows.md#c12-n,resonances below 2 MeV"])
    return b, n


def test_the_gate_reads_windows_with_the_one_loader(tmp_path):
    """The gate reads a build's table with nn_corpora.windows (checked); no table: no rows."""
    good = tmp_path / "good.csv"
    good.write_text(WINDOWS_HEAD + "\nelm,C_12,n,2.0-12.2,2.0-10.24,,,,data,evidence/windows.md#c12-n,resonances\n")
    row = CH.read_windows(good)[("elm", "C_12", "n")]
    assert isinstance(row, windows.Windows) and row.int_ == ((2.0, 10.24),)
    bad = tmp_path / "bad.csv"
    bad.write_text(WINDOWS_HEAD + "\nelm,C_12,n,5-2,,,,,data,evidence/windows.md#c12-n,resonances\n")
    with pytest.raises(windows.TableError):
        CH.read_windows(bad)
    assert CH.read_windows(tmp_path / "none.csv") == {}


#: the allow file of the fixture builds (the round's is nnd_round/gate_allow.json)
ALLOW = {"finite-error exclusion": ["12345002"], "new data": ["13532002", "D0292002@14.2"],
         "stable sort": ["20391003"], "error column": ["22847002"], "S7 restore": []}


def test_every_change_is_categorised_or_flagged(builds):
    b, n = builds
    base, new = CH.load_build(b / "data"), CH.load_build(n / "data")
    keys = CH.make_keys(base, new, ALLOW)
    assert keys.systems["window"] == {("elm", "C_12", "n")} and not keys.systems["window band"]
    got = {(c.kind, c.sub): (c.aspects, set(c.categories.values())) for c in CH.compare(base, new, keys)}
    assert got[("record", "10174002")] == ({"to_excluded", "text"}, {"window", "text-only"})
    assert got[("record", "22847002")] == ({"errors"}, {"error column"})
    assert got[("record", "20391003")] == ({"order"}, {"stable sort"})
    assert got[("record", "88888002")] == ({"text"}, {"text-only"})
    assert got[("record", "13532002")] == ({"added"}, {"new data"})
    assert got[("exclusion", "12345002")] == ({"excl_changed"}, {"finite-error exclusion"})
    changes = CH.compare(base, new, keys)
    assert {c.sub: c.uncategorised for c in changes if c.uncategorised} == {"99999002": {"values"}}
    assert CH.unused_keys(keys, changes) == ["new data: D0292002@14.2"]


def test_keys_come_only_from_the_allow_file(builds):
    b, n = builds
    base, new = CH.load_build(b / "data"), CH.load_build(n / "data")
    keys = CH.make_keys(base, new, {})
    keys.systems["window"] = set()
    got = {c.sub: c for c in CH.compare(base, new, keys)}
    assert got["22847002"].uncategorised == {"errors"}
    assert got["12345002"].uncategorised == {"excl_changed"}      # no derivation from the data's reasons
    with pytest.raises(KeyError):
        CH.make_keys(base, new, {"text-only": ["12345002"]})


def test_data_set_keys():
    k = CH.DataSetKey.parse("10685003#1")
    assert k.matches("10685003", "1", (None,)) and k.matches("10685003", "", (None,))   # pointer not recorded
    assert not k.matches("10685003", "2", (None,))
    e = CH.DataSetKey.parse("D0292002@14.2")
    assert e.matches("D0292002", "", (14.2,)) and e.matches("D0292002", "", (5.4, 14.2))
    assert not e.matches("D0292002", "", (8.6,))
    with pytest.raises(ValueError):
        CH.DataSetKey.parse("1234")


def _script():
    spec = importlib.util.spec_from_file_location("system_changes", ROOT / "scripts" / "system_changes.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_script_checks_and_writes_a_log_only(builds, tmp_path, capsys):
    b, n = builds
    sc = _script()
    allow = tmp_path / "allow.json"
    allow.write_text(json.dumps(ALLOW))
    assert sc.main(["--base", str(b), "--new", str(n / "data"), "--allow", str(allow), "--check"]) == 1
    assert "uncategorised: 1" in capsys.readouterr().out
    log = tmp_path / "logs" / "changes.md"
    assert sc.main(["--base", str(b), "--new", str(n / "data"), "--allow", str(allow), "--out", str(log)]) == 0
    assert "| elm C_12 (n) |" in log.read_text()
    with pytest.raises(SystemExit, match="a log"):
        sc.main(["--base", str(b), "--allow", str(allow), "--out", str(ROOT / "data" / "changes.md")])


def _sector(root: Path, sector: str, stem_: str, recs):
    d = root / "data" / "elm" / sector
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{stem_}.json").write_text(json.dumps(recs))


def test_window_bands_and_the_rule_sectors(tmp_path):
    """No status check: a band mark falls under window band (systems with a band); a status change into excluded
    under window, also in the (p,n) / proton_reaction sectors of a system whose row did not change; a record leaving
    excluded is not a window change."""
    row = "elm,C_12,n,floor-12.2,floor-10.24,8-12.2,8-10.24,,data,evidence/windows.md#c12-n,resonances"
    prow = "elm,C_14,p,floor-12,floor-12,,,,data,evidence/windows.md#c14-p,resonances"
    base = [_rec("10174002", 3.0), _rec("10174003", 9.0), _rec("10174004", 4.0, status="excluded")]
    new = copy.deepcopy(base)
    new[1]["curation"]["window_band"] = {"window": "ang", "range_MeV": [8.0, 12.2], "reason": "between the edges",
                                         "evidence": "structure fades"}
    new[2]["curation"] = {"status": "use", "reasons": []}
    b = _write(tmp_path / "b", base, windows=[row, prow])
    n = _write(tmp_path / "n", new, windows=[row, prow])
    pn = {**_rec("30000002", 7.2, proj="proton"), "target": "C-14"}
    pr = {**_rec("30000003", 7.2, proj="proton"), "target": "C-14"}
    for root, st in ((b, "use"), (n, "excluded")):
        for sector, r in (("charge_exchange", pn), ("proton_reaction_direct", pr)):
            r = copy.deepcopy(r)
            r["curation"]["status"] = st
            _sector(root, sector, "C_14", [r])
    base_b, new_b = CH.load_build(b / "data"), CH.load_build(n / "data")
    keys = CH.make_keys(base_b, new_b, {})
    assert not keys.systems["window"] and keys.systems["window band"] == {("elm", "C_12", "n")}
    got = {c.sub: c for c in CH.compare(base_b, new_b, keys)}
    assert got["10174003"].categories == {"band": "window band", "text": "text-only"}
    assert got["10174004"].uncategorised == {"status"}                       # out of excluded: not a window change
    for sub in ("30000002", "30000003"):                                       # (p,n) to the IAS, row unchanged
        assert got[sub].categories["to_excluded"] == "window" and not got[sub].uncategorised
    assert "10174002" not in got


def test_window_changes_are_checked_against_the_new_table(tmp_path):
    """A status change into excluded, an exclusion entry, an integral point removal or a band mark outside what the
    new table's windows give comes out uncategorised; inside, it falls under window / window band."""
    row = "elm,C_12,n,floor-12.2,floor-10.24,8-12.2,5-10.24,,data,evidence/windows.md#c12-n,resonances"
    base = [_rec("10174002", 3.0), _rec("10174005", 14.0), _rec("10174006", 9.0), _rec("10174007", 4.0)]
    new = copy.deepcopy(base)
    for r in new[:2]:
        r["curation"]["status"] = "excluded"                                   # 3 MeV inside W_ang; 14 MeV outside
    new[2]["curation"]["window_band"] = {"window": "ang", "range_MeV": [8.0, 12.2], "reason": "r", "evidence": "e"}
    new[3]["curation"]["window_band"] = {"window": "ang", "range_MeV": [8.0, 12.2], "reason": "r", "evidence": "e"}
    b = _write(tmp_path / "b", base, windows=[row])
    n = _write(tmp_path / "n", new, [_excl("12345002", "window"), {**_excl("12345003", "window"), "energy": 13.0}],
               windows=[row])
    tot = {**_rec("40000002", None, x=(1.0, 4.0, 7.0, 15.0), y=(1, 1, 1, 1), err=(0.1,) * 4), "type": "SIG"}
    cut = copy.deepcopy(tot)
    for k in ("x", "y", "y_err"):
        cut["data"][k] = cut["data"][k][2:]          # 1 and 4 MeV removed: inside W_int, below the band
    bad = copy.deepcopy(tot)
    bad["EXFORAccessionNumber"] = "40000003"
    worse = copy.deepcopy(bad)
    for k in ("x", "y", "y_err"):
        worse["data"][k] = worse["data"][k][:3]      # 15 MeV removed: outside W_int
    _sector(b, "neutron_total", "C_12", [tot, bad])
    _sector(n, "neutron_total", "C_12", [cut, worse])
    base_b, new_b = CH.load_build(b / "data"), CH.load_build(n / "data")
    keys = CH.make_keys(base_b, new_b, {})
    keys.systems["window"] = {("elm", "C_12", "n")}       # the row is the same in both: say it changed
    got = {(c.kind, c.sub): c for c in CH.compare(base_b, new_b, keys)}
    assert got[("record", "10174002")].categories["to_excluded"] == "window"
    assert got[("record", "10174005")].uncategorised == {"to_excluded"}          # outside the window
    assert got[("record", "10174006")].categories["band"] == "window band"
    assert got[("record", "10174007")].uncategorised == {"band"}                 # 4 MeV: not in the band
    assert got[("exclusion", "12345002")].categories["excl_added"] == "window"   # 5 MeV
    assert got[("exclusion", "12345003")].uncategorised == {"excl_added"}        # 13 MeV: outside the window
    assert got[("record", "40000002")].categories["points"] == "window"
    assert got[("record", "40000003")].uncategorised == {"points"}
