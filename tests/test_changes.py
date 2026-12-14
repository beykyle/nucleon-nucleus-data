"""The change gate (nn_corpora.review.changes, scripts/system_changes.py) on two small builds."""
from __future__ import annotations

import copy
import importlib.util
import json
from pathlib import Path

import pytest

from nn_corpora.review import changes as CH

ROOT = Path(__file__).resolve().parents[1]
WINDOWS_HEAD = ",".join(CH.WINDOW_COLUMNS)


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
               ["elm,C_12,n,2.0-12.2,2.0-10.24,,,,data,c12-n,resonances below 2 MeV"])
    return b, n


def test_parse_bands_and_targets():
    assert CH.parse_bands("floor-10.24;12-20") == [(None, 10.24), (12.0, 20.0)]
    assert CH.parse_bands("") == []
    with pytest.raises(ValueError):
        CH.parse_bands("5-2")
    assert [CH.stem(t) for t in ("C_12", "12C", "natC", "C-12", "Pb208")] == ["C_12", "C_12", "C_0", "C_12", "Pb_208"]
    assert CH.format_bands([(None, 10.24), (12.0, 20.0)]) == "floor-10.24;12-20"


#: the allow file of the fixture builds (the round's is nnd_round/gate_allow.json)
ALLOW = {"finite-error exclusion": ["12345002"], "new data": ["13532002", "D0292002@14.2"],
         "stable sort": ["20391003"], "error column": ["22847002"], "S7 restore": []}


def test_every_change_is_categorised_or_flagged(builds):
    b, n = builds
    base, new = CH.load_build(b / "data"), CH.load_build(n / "data")
    keys = CH.make_keys(base, new, ALLOW)
    assert keys.systems["window"] == {("elm", "C_12", "n")} and not keys.systems["check group"]
    got = {(c.kind, c.sub): (c.aspects, set(c.categories.values())) for c in CH.compare(base, new, keys)}
    assert got[("record", "10174002")] == ({"status", "text"}, {"window", "text-only"})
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
