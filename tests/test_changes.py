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
    under window in every system with a row, the (p,n) / proton_reaction sectors included; a record leaving excluded
    is not a window change."""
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
    pr = {**_rec("30000003", None, x=(7.0, 8.0, 9.0), proj="proton"), "target": "C-14"}
    for root, st in ((b, "use"), (n, "excluded")):
        for sector, r in (("charge_exchange", pn), ("proton_reaction_direct", pr)):
            r = copy.deepcopy(r)
            r["curation"]["status"] = st
            _sector(root, sector, "C_14", [r])
    base_b, new_b = CH.load_build(b / "data"), CH.load_build(n / "data")
    keys = CH.make_keys(base_b, new_b, {})
    assert keys.systems["window"] == {("elm", "C_12", "n"), ("elm", "C_14", "p")}
    assert keys.systems["window band"] == {("elm", "C_12", "n")}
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
        cut["data"][k] = cut["data"][k][1:]          # 1 MeV removed: below the write cut (2.5 MeV)
    bad = copy.deepcopy(tot)
    bad["EXFORAccessionNumber"] = "40000003"
    worse = copy.deepcopy(bad)
    for k in ("x", "y", "y_err"):
        worse["data"][k] = worse["data"][k][:3]      # 15 MeV removed: outside W_int
    _sector(b, "neutron_total", "C_12", [tot, bad])
    _sector(n, "neutron_total", "C_12", [cut, worse])
    base_b, new_b = CH.load_build(b / "data"), CH.load_build(n / "data")
    keys = CH.make_keys(base_b, new_b, {})
    got = {(c.kind, c.sub): c for c in CH.compare(base_b, new_b, keys)}
    assert got[("record", "10174002")].categories["to_excluded"] == "window"
    assert got[("record", "10174005")].uncategorised == {"to_excluded"}          # outside the window
    assert got[("record", "10174006")].categories["band"] == "window band"
    assert got[("record", "10174007")].uncategorised == {"band"}                 # 4 MeV: not in the band
    assert got[("exclusion", "12345002")].uncategorised == {"excl_added"}        # angular: the window sets status
    assert got[("exclusion", "12345003")].uncategorised == {"excl_added"}
    assert got[("record", "40000002")].categories["points"] == "window"
    assert got[("record", "40000003")].uncategorised == {"points"}


# --------------------------------------------------------------------------------------------------------------------
# the review's probes (H1, H2): per-point arrays, FLAG notes, a base without a table, data-bearing strings
# --------------------------------------------------------------------------------------------------------------------

C12_ROW = "elm,C_12,n,2.0-12.2,2.0-10.24,,,,data,evidence/windows.md#c12-n,resonances"
O16_ROW = "elm,O_16,n,floor-12.2,floor-12.2,10.24-12.2,10.24-12.2,,data,evidence/windows.md#n-o,resonances"


def _sigtot(sub, x, aux=True):
    n = len(x)
    r = {**_rec(sub, None, x=x, y=[1.0] * n, err=[0.1] * n), "type": "SIG", "target": "C-0"}
    if aux:
        r["data"].update(x_err=[0.01 * v for v in x], energy_resolution=[0.02 * v for v in x],
                         y_err_stat=[0.05] * n)
    return r


def _keep(rec, keep):
    out = copy.deepcopy(rec)
    n = len(rec["data"]["x"])
    for k, v in out["data"].items():
        if isinstance(v, list) and len(v) == n:
            out["data"][k] = [u for u, kk in zip(v, keep) if kk]
    return out


def _probe(tmp_path, base_recs, new_recs, sector="neutron_total", stem="C_12", rows=(C12_ROW,), base_table=False,
           base_excl=(), new_excl=(), allow=None):
    """Compare two builds holding ``base_recs`` / ``new_recs`` in one sector; the base without a window table
    (as c6a8748) unless ``base_table``."""
    b, n = tmp_path / "b", tmp_path / "n"
    for root, recs, excl, table in ((b, base_recs, base_excl, rows if base_table else None),
                                    (n, new_recs, new_excl, rows)):
        _write(root, [], excl, list(table) if table is not None else None)
        if excl:
            doc = json.loads((root / "data" / "elm" / "excluded.json").read_text())
            doc["sectors"] = {sector: {"excluded": list(excl)}}
            (root / "data" / "elm" / "excluded.json").write_text(json.dumps(doc))
        _sector(root, sector, stem, recs)
    base_b, new_b = CH.load_build(b / "data"), CH.load_build(n / "data")
    keys = CH.make_keys(base_b, new_b, allow or {})
    return {(c.kind, c.sub): c for c in CH.compare(base_b, new_b, keys)}, keys


def test_per_point_arrays_follow_the_points(tmp_path):
    """A natC sigma_tot record losing its 2-10.24 MeV points (the 12C W_int firm part) takes its x_err,
    energy_resolution and y_err_stat entries with them: one aspect, points, under window. A changed value at a
    kept point is values / errors."""
    x = [0.5, 1.0, 3.0, 6.0, 9.0, 11.0, 20.0]
    a = _sigtot("40000002", x)
    b = _keep(a, [v < 2.0 or v >= 10.24 for v in x])
    c = copy.deepcopy(b)
    c["EXFORAccessionNumber"] = "40000003"
    c["data"]["energy_resolution"][-1] *= 2
    c["data"]["y_err_stat"][0] = 0.07
    a3 = copy.deepcopy(a)
    a3["EXFORAccessionNumber"] = "40000003"
    got, _ = _probe(tmp_path, [a, a3], [b, c])
    assert got[("record", "40000002")].aspects == {"points"}
    assert got[("record", "40000002")].categories == {"points": "window"}
    assert got[("record", "40000003")].aspects == {"points", "values", "errors"}
    assert got[("record", "40000003")].uncategorised == {"values", "errors"}


def test_flag_is_data_flag_and_its_notes(tmp_path):
    """A FLAG column and its notes added: aspect flag, under FLAG for an allowed subentry, else uncategorised. A
    record with a FLAG array losing points to the window: points only."""
    a = _sigtot("D0049023", [0.5, 3.0, 20.0], aux=False)
    b = copy.deepcopy(a)
    b["data"]["flag"] = [1.0, 1.0, 2.0]
    b["flag_notes"] = {"1": "Measurement 1", "2": "Measurement 2"}
    c = copy.deepcopy(a)
    c["EXFORAccessionNumber"] = "D0049024"
    c["data"]["flag"] = [1.0, 1.0, 2.0]
    d = _keep(c, [True, False, True])
    got, _ = _probe(tmp_path, [a, c], [b, d], allow={"FLAG": ["D0049023"]})
    assert got[("record", "D0049023")].aspects == {"flag"}
    assert got[("record", "D0049023")].categories == {"flag": "FLAG"}
    assert got[("record", "D0049024")].categories == {"points": "window"}
    got, _ = _probe(tmp_path / "2", [a], [b])
    assert got[("record", "D0049023")].uncategorised == {"flag"}


def test_a_base_without_a_table_passes_nothing_by_itself(tmp_path):
    """c6a8748 has no spec/windows.csv: the window systems are the new rows, and each change is judged by the new
    row's rule. Angular records are never added or removed by the window; chain, selection and data-bearing strings
    of an unaffected record are uncategorised."""
    a = _rec("10174002", 30.0)
    got, keys = _probe(tmp_path, [a], [], sector="elastic_diff_xs")
    assert keys.systems["window"] == {("elm", "C_12", "n")}
    assert got[("record", "10174002")].uncategorised == {"removed"}
    got, _ = _probe(tmp_path / "2", [], [a], sector="elastic_diff_xs")
    assert got[("record", "10174002")].uncategorised == {"added"}
    b = copy.deepcopy(a)
    b["chain"][0]["args"]["floor"] = 0.05
    b["y_units"] = "mb/sr"
    b["curation"]["flags"] = ["rotor_R42: 2.996"]
    c = copy.deepcopy(b)
    c["EXFORAccessionNumber"] = "10174003"
    a2 = {**copy.deepcopy(a), "EXFORAccessionNumber": "10174003", "curation": {**a["curation"], "flags": ["x: y"]}}
    got, _ = _probe(tmp_path / "3", [a, a2], [b, c], sector="elastic_diff_xs")
    assert got[("record", "10174002")].uncategorised == {"chain", "other", "selection"}
    assert got[("record", "10174003")].uncategorised == {"chain", "other", "selection"}
    d = copy.deepcopy(a)
    d["curation"] = {"status": "excluded", "reasons": ["x"]}
    got, _ = _probe(tmp_path / "4", [a], [d], sector="elastic_diff_xs")
    assert got[("record", "10174002")].uncategorised == {"to_excluded"}       # 30 MeV: outside W_ang


def test_text_is_free_text_only(tmp_path):
    a = _rec("10174002", 30.0)
    b = copy.deepcopy(a)
    b["notes"] = ["another note"]
    b["chain"][0]["reason"] = "a reason"
    got, _ = _probe(tmp_path, [a], [b], sector="elastic_diff_xs")
    assert got[("record", "10174002")].categories == {"text": "text-only", "chain": "uncategorised"}
    for key, val in (("y_units", "mb/sr"), ("x_units", "deg"), ("projectile", "proton"), ("target", "C-13"),
                     ("value_frame", "lab")):
        c = {**copy.deepcopy(a), key: val}
        got, _ = _probe(tmp_path / key, [a], [c], sector="elastic_diff_xs")
        (ch,) = got.values()
        assert "text" not in ch.aspects and ch.uncategorised, (key, ch.aspects)
    c = copy.deepcopy(a)
    c["curation"]["flags"] = ["isotope_coded_no_stated_composition: natural (a source)"]
    a2 = copy.deepcopy(a)
    a2["curation"]["flags"] = ["isotope_coded_no_stated_composition: natural (another source)"]
    got, _ = _probe(tmp_path / "flags", [a2], [c], sector="elastic_diff_xs")
    assert got[("record", "10174002")].categories == {"text": "text-only"}   # same flag, its text edited


def test_integral_window_changes_follow_the_new_row(tmp_path):
    """Integral records: added only inside W_int and at or above the write cut; removed, excluded or left out only
    as the row makes it; selection only as the row's fields; an entry removed only if the set is written."""
    from nn_corpora import windows as W

    rows = (O16_ROW,)
    table = tmp_path / "windows.csv"
    table.write_text(WINDOWS_HEAD + "\n" + O16_ROW + "\n")
    w = W.parse(table).rows[("elm", "O_16", "n")]
    assert (w.write_from, w.use_from) == (5.12, 10.24)
    low = {**_sigtot("50000002", [5.2, 6.0, 8.6], aux=False), "target": "O-16"}           # all below use_from 10.24
    excl = copy.deepcopy(low)
    excl["curation"] = {"status": "excluded", "reasons": ["not used below 10.24 MeV"]}
    high = {**_sigtot("50000003", [20.0, 30.0], aux=False), "target": "O-16"}
    mixed = {**_sigtot("50000004", [6.0, 11.0, 20.0], aux=False), "target": "O-16"}
    mixed_x = copy.deepcopy(mixed)
    mixed_x["curation"] = {"status": "excluded", "reasons": ["x"]}
    got, _ = _probe(tmp_path, [low, mixed], [excl, mixed_x, high], stem="O_16", rows=rows)
    assert got[("record", "50000002")].categories["to_excluded"] == "window"
    assert got[("record", "50000004")].uncategorised == {"to_excluded"}           # 11, 20 MeV in use
    assert got[("record", "50000003")].uncategorised == {"added"}                 # nothing inside W_int
    gone = {**_sigtot("50000005", [1.0, 2.0], aux=False), "target": "O-16"}       # below the cut, 5.12 MeV
    kept = {**_sigtot("50000006", [3.0, 7.0], aux=False), "target": "O-16"}       # 7 MeV: written
    e_ok = {"subentry": "50000005", "target": "O-16", "projectile": "neutron",
            "chain": [{"op": "exclude", "stage": "curate", "reason": "every point below 5.12 MeV (written from ...)"}]}
    e_bad = {**e_ok, "subentry": "50000007", "chain": [{"op": "exclude", "stage": "curate", "reason": "other"}]}
    e_back = {**e_ok, "subentry": "50000008"}
    back = {**_sigtot("50000008", [6.5, 11.0], aux=False), "target": "O-16"}
    got, _ = _probe(tmp_path / "2", [gone, kept], [back], stem="O_16", rows=rows, base_excl=[e_back],
                    new_excl=[e_ok, e_bad])
    assert got[("record", "50000005")].categories == {"removed": "window"}
    assert got[("record", "50000006")].uncategorised == {"removed"}
    assert got[("exclusion", "50000005")].categories == {"excl_added": "window"}
    assert got[("exclusion", "50000007")].uncategorised == {"excl_added"}
    assert got[("exclusion", "50000008")].categories == {"excl_removed": "window"}
    assert got[("record", "50000008")].categories == {"added": "window"}
    a = {**_sigtot("50000009", [11.0, 20.0], aux=False), "target": "O-16",
         "regions": {"low_energy_limit_MeV": 4.5}, "selection": {"default_use_e_range_MeV": [4.5, None]}}
    b = copy.deepcopy(a)
    b["regions"] = {"windows": w.to_json(), "write_from_MeV": w.write_from}
    b["selection"] = {"default_use_e_range_MeV": [10.24, None]}
    c = copy.deepcopy(b)
    c["EXFORAccessionNumber"] = "50000010"
    c["selection"] = {"default_use_e_range_MeV": [50.0, None]}
    a2 = {**copy.deepcopy(a), "EXFORAccessionNumber": "50000010"}
    got, _ = _probe(tmp_path / "3", [a, a2], [b, c], stem="O_16", rows=rows)
    assert got[("record", "50000009")].categories.get("selection") == "window"
    assert got[("record", "50000010")].uncategorised == {"selection"}


def test_the_write_cut_a_record_states_is_the_rows_or_its_own_chains(tmp_path):
    """regions.write_from_MeV: the row's write cut, or a higher cut the record's own chain makes (the hold-out starts
    at 10 MeV with a window step of its own); any other value is uncategorised."""
    row = "elm_test,Th_232,n,floor-10,floor-10,,,,default,evidence/windows.md#elm-test,deformed actinide"
    table = tmp_path / "windows.csv"
    table.write_text(WINDOWS_HEAD + "\n" + row + "\n")
    from nn_corpora import windows as W

    w = W.parse(table).rows[("elm_test", "Th_232", "n")]
    a = {**_sigtot("10047094", [10.1, 20.0], aux=False), "target": "Th-232",
         "regions": {"low_energy_limit_MeV": 10.0, "smooth_min_MeV": 10.0}}
    a["chain"].append({"op": "window", "lo": 10.0, "hi": 300.0, "removed": [0], "reason": "the hold-out start"})
    b = copy.deepcopy(a)
    b["regions"] = {"windows": w.to_json(), "write_from_MeV": 10.0, "smooth_min_MeV": 10.0}
    c = copy.deepcopy(b)
    c["EXFORAccessionNumber"] = "10047095"
    c["regions"]["write_from_MeV"] = 7.0
    a2 = {**copy.deepcopy(a), "EXFORAccessionNumber": "10047095"}
    b_root, n_root = tmp_path / "b", tmp_path / "n"
    for root, recs, tab in ((b_root, [a, a2], None), (n_root, [b, c], [row])):
        d = root / "data" / "elm_test" / "neutron_total"
        d.mkdir(parents=True)
        (d / "Th_232.json").write_text(json.dumps(recs))
        if tab:
            (root / "spec").mkdir()
            (root / "spec" / "windows.csv").write_text(WINDOWS_HEAD + "\n" + "\n".join(tab) + "\n")
    base_b, new_b = CH.load_build(b_root / "data"), CH.load_build(n_root / "data")
    got = {c.sub: c for c in CH.compare(base_b, new_b, CH.make_keys(base_b, new_b, {}))}
    assert got["10047094"].categories.get("selection") == "window"
    assert got["10047095"].uncategorised == {"selection"}


def test_what_follows_the_points_follows_them(tmp_path):
    """The dry run's natCa / natC sigma_tot records: the window removes points; the record's strata, the energies of
    its self-shielding shape mode, its default-use remark and the corpus's smooth_min_MeV change with them: window.
    The same shape change with the points unchanged is uncategorised."""
    from nn_corpora import windows as W

    table = tmp_path / "windows.csv"
    table.write_text(WINDOWS_HEAD + "\n" + O16_ROW + "\n")
    w = W.parse(table).rows[("elm", "O_16", "n")]
    shape = {"group": "g/self_shielding", "kind": "shape", "reason": "r", "E_MeV": [1.0, 6.0, 11.0],
             "fraction_profile": [0.05, 0.03, 0.02], "fraction": 0.05}
    a = {**_sigtot("60000002", [1.0, 6.0, 11.0], aux=False), "target": "O-16",
         "normalization_components": [shape],
         "regions": {"low_energy_limit_MeV": 4.5, "limit_details": {"floor_MeV": 0.01}},
         "selection": {"default_use_e_range_MeV": [4.5, None], "reasons": ["old"]}}
    a["curation"]["stratum"] = {"energy_bands": {"0-10": 2, "10-30": 1}}
    b = _keep(a, [False, True, True])
    b["normalization_components"] = [{**shape, "E_MeV": [6.0, 11.0], "fraction_profile": [0.03, 0.02],
                                      "fraction": 0.03}]
    b["regions"] = {"windows": w.to_json(), "write_from_MeV": w.write_from, "smooth_min_MeV": 3.0}
    b["selection"] = {"default_use_e_range_MeV": [10.24, None]}
    b["curation"]["stratum"] = {"energy_bands": {"0-10": 1, "10-30": 1}}
    c = copy.deepcopy(a)
    c["EXFORAccessionNumber"] = "60000003"
    c["normalization_components"] = [{**shape, "fraction": 0.09}]
    a2 = {**copy.deepcopy(a), "EXFORAccessionNumber": "60000003"}
    got, _ = _probe(tmp_path / "p", [a, a2], [b, c], stem="O_16", rows=(O16_ROW,))
    g = got[("record", "60000002")]
    assert g.aspects >= {"points", "shape", "selection"} and not g.uncategorised, g.categories
    assert got[("record", "60000003")].uncategorised == {"shape"}


def test_a_drop_step_of_the_row_is_a_window_change(tmp_path):
    """12C(n) 10338002: every kept point below 2 MeV, its band-drop step now the row's firm part 2-10.24 MeV (it
    removed raw points only): window. A drop step of another band is not."""
    a = _sigtot("10338002", [0.5, 1.0, 1.9], aux=False)
    a["chain"].append({"op": "drop", "kind": "band", "band": [2.08, 4.5], "removed": [3], "reason": "old band"})
    b = copy.deepcopy(a)
    b["chain"][-1].update(band=[2.0, 10.24], reason="inside the integral window")
    c = copy.deepcopy(a)
    c["EXFORAccessionNumber"] = "10338003"
    c["chain"][-1].update(band=[3.0, 5.0])
    a2 = {**copy.deepcopy(a), "EXFORAccessionNumber": "10338003"}
    got, _ = _probe(tmp_path, [a, a2], [b, c])
    assert got[("record", "10338002")].categories == {"chain": "window", "text": "text-only"}
    assert got[("record", "10338003")].uncategorised == {"chain"}


def test_newly_readable_entries(tmp_path):
    """Entries the base could not read and exfor_tools 1.4 reads (allow file: entries): their new records are
    excluded (in use needs a new-data key), their new exclusions give a reason not of the read stage, and the read
    failure or a regrouped exclusion (same reason, same entry) goes. Not for an entry outside the list, nor for one
    the base read."""
    fail = lambda sub, why: {**_excl(sub, f"the entry does not parse (exfor_tools): {sub[:5]}: ({sub!r}, {why})",  # noqa: E731
                                     stage="read"), "energy": None}
    grouped = lambda sub, Es: {"subentry": sub, "entry": sub[:5], "target": "C_12", "projectile": "neutron",  # noqa: E731
                               "energies": Es, "count": len(Es),
                               "chain": [{"op": "exclude", "stage": "convert", "reason": "only 3 angles"}]}
    register = {"entry": "E0120", "target": "C_12", "projectile": "neutron", "quantity": "dXS/dRuth",
                "chain": [{"op": "exclude", "reason": "no uncertainties", "register": "elm_light.X", "key": "E0120"}]}
    base_ex = [fail("14452009", "ValueError('could not broadcast')"), register, grouped("C0848002", [1.0, 2.0]),
               fail("C0848003", "ValueError('could not broadcast')"), fail("77777002", "ValueError('Ambiguous')")]
    new_ex = [_excl("14452004", "no uncertainty given in EXFOR"),
              _excl("14452005", "the entry does not parse (exfor_tools): 14452", stage="read"),
              {**register, "subentry": "E0120002", "energy": 51.93}, grouped("C0848002", [1.0])]
    new = [_rec("14452002", 9.0, status="excluded"), _rec("14452003", 9.0), _rec("77777002", 9.0, status="excluded"),
           _rec("66666002", 9.0, status="excluded"), _rec("C0848003", 1.5, status="excluded")]
    b, n = _write(tmp_path / "b", [], base_ex), _write(tmp_path / "n", new, new_ex)
    base, nw = CH.load_build(b / "data"), CH.load_build(n / "data")
    allow = {CH.NEWLY_READABLE: ["14452", "E0120", "C0848", "66666"]}
    got = {(c.kind, c.sub, c.energies): c for c in CH.compare(base, nw, CH.make_keys(base, nw, allow))}
    cats = {(k, s): set(c.categories.values()) for (k, s, _), c in got.items()}
    newly = {CH.NEWLY_READABLE}
    assert cats[("record", "14452002")] == newly and cats[("record", "C0848003")] == newly
    assert cats[("exclusion", "14452009")] == cats[("exclusion", "14452004")] == newly
    assert cats[("exclusion", "E0120")] == cats[("exclusion", "E0120002")] == newly
    assert got[("exclusion", "C0848002", (1.0, 2.0))].categories == {"excl_removed": CH.NEWLY_READABLE}
    assert got[("exclusion", "C0848002", (1.0,))].categories == {"excl_added": CH.NEWLY_READABLE}
    assert cats[("exclusion", "C0848003")] == newly
    for k in [("record", "14452003"), ("exclusion", "14452005"), ("record", "77777002"), ("record", "66666002")]:
        assert cats[k] == {CH.UNCATEGORISED}, k
    with pytest.raises(ValueError):
        CH.make_keys(base, nw, {CH.NEWLY_READABLE: ["14452002"]})


def _ang(sub, E, norm=0.05, sector="elastic_diff_xs"):
    r = _rec(sub, E)
    r["sector"], r["data"]["systematic_normalization_error"] = sector, norm
    return r


def test_normalisation_groups_are_checked_against_the_rule(tmp_path):
    """Angular records gain norm_group / normalization_components: accepted when every record of a subentry carries
    the same, a lone subentry is its own group with its normalisation, and a shared group's component is its members'
    smallest normalisation with each member's remainder in quadrature. Anything else is uncategorised."""
    from nn_corpora import norm_groups as NG

    base = [_ang("11111002", 10.0), _ang("11111002", 12.0), _ang("11111003", 10.0, 0.10), _ang("22222002", 10.0),
            _ang("33333002", 10.0), _ang("33333003", 10.0)]
    new = copy.deepcopy(base)
    rule = NG.assign([NG.Unit("11111002", "xs", 0.05, "A", "C-12"), NG.Unit("11111003", "xs", 0.10, "A", "C-12"),
                      NG.Unit("22222002", "xs", 0.05, "B", "C-12"), NG.Unit("33333002", "xs", 0.05, "C", "C-12"),
                      NG.Unit("33333003", "xs", 0.05, "C", "C-12")], overrides={})
    for r in new:
        r["norm_group"], comps = rule[(r["EXFORAccessionNumber"], "xs")]
        r["normalization_components"] = copy.deepcopy(comps)
    new[3]["normalization_components"][0]["fraction"] = 0.04          # not its normalisation
    new[5]["norm_group"] = new[5]["normalization_components"][0]["group"] = "33333003"   # breaks its group apart
    b, n = _write(tmp_path / "b", base), _write(tmp_path / "n", new)
    bb, nb = CH.load_build(b / "data"), CH.load_build(n / "data")
    got = {(c.sub, c.energy): c for c in CH.compare(bb, nb, CH.make_keys(bb, nb, {}))}
    for k in [("11111002", 10.0), ("11111002", 12.0), ("11111003", 10.0)]:
        assert got[k].aspects == {"norm_groups", "text"} and got[k].categories["norm_groups"] == CH.NORM_GROUPS, k
    assert got[("22222002", 10.0)].uncategorised == {"norm_groups"}
    assert got[("33333002", 10.0)].uncategorised == {"norm_groups"}   # its group now has one member, named otherwise
    assert got[("33333003", 10.0)].categories["norm_groups"] == CH.NORM_GROUPS   # alone, named for itself


def test_a_shared_group_spans_one_target(tmp_path):
    """Kyle 12-14: a shared angular group named for one target holds only that target's subentries."""
    base = [_ang("11111002", 10.0), {**_ang("11111003", 10.0), "target": "Ca-40"}]
    new = copy.deepcopy(base)
    for r in new:
        r["norm_group"] = "11111/xs/C-12"
        r["normalization_components"] = [{"group": "11111/xs/C-12", "fraction": 0.05, "reason": "x", "kind": "scale"}]
    b, n = _write(tmp_path / "b", base), _write(tmp_path / "n", new)
    bb, nb = CH.load_build(b / "data"), CH.load_build(n / "data")
    assert all(c.uncategorised == {"norm_groups"} for c in CH.compare(bb, nb, CH.make_keys(bb, nb, {})))


def test_flag_split_keeps_the_points(tmp_path):
    """Kyle 12-15: a subentry the flag table splits is written as its runs (``run``): the base record goes, the runs
    come, with the same rows (less whole repeated rows the split removed); exclusions of runs come and the parent's
    goes. A split that loses or changes a point, a run of a subentry the table does not split, or a run record with
    nothing to replace, is uncategorised."""
    def run(rec, r, idx, dup=0):
        out = copy.deepcopy(rec)
        d = out["data"]
        d["x"], d["y"], d["y_err"] = ([d[k][i] for i in idx] for k in ("x", "y", "y_err"))
        out["run"] = r
        out["chain"] = out["chain"] + [{"op": "split", "run": r, "removed": "0"}] + (
            [{"op": "drop", "kind": "duplicate", "removed": "1"}] if dup else [])
        return out
    a, b, c = _rec("10277005", 1.0), _rec("12944002", 22.0), _rec("13194002", 20.0)
    a["data"]["x"].append(30.0), a["data"]["y"].append(1.0), a["data"]["y_err"].append(0.1)   # a repeated row
    new = [run(a, "1", [0, 1]), run(a, "2", [2], dup=1),
           run(b, "1", [0]),                                       # 12944002 loses two points
           run(c, "1", [0, 1, 2]), run(_rec("55555002", 9.0), "1", [0, 1, 2])]
    base_ex = [{**_excl("13194002", "only 2 angles"), "energy": 21.0}]
    new_ex = [{**_excl("13194002", "only 2 angles"), "energy": 21.0, "run": "1"},
              {**_excl("13194002", "only 2 angles"), "energy": 21.0, "run": "2"}]
    bb, nb = _write(tmp_path / "b", [a, b, c], base_ex), _write(tmp_path / "n", new, new_ex)
    (nb / "spec").mkdir()
    (nb / "spec" / "flags.csv").write_text("subentry,flag,kind,reason\n" + "".join(
        f"{s},{k},run,series {k}\n" for s in ("10277005", "12944002", "13194002") for k in (1, 2)))
    base, nw = CH.load_build(bb / "data"), CH.load_build(nb / "data")
    keys = CH.make_keys(base, nw, {})
    got = {(c.kind, c.sub, CH.FLAG_SPLIT in c.categories.values(), tuple(sorted(c.uncategorised))): 1
           for c in CH.compare(base, nw, keys)}
    assert ("record", "10277005", True, ()) in got and ("record", "13194002", True, ()) in got
    assert ("exclusion", "13194002", True, ()) in got and not any(k[1] == "13194002" and k[3] for k in got)
    assert ("record", "12944002", False, ("added",)) in got and ("record", "12944002", False, ("removed",)) in got
    assert ("record", "55555002", False, ("added",)) in got
    assert not any(k[1] == "10277005" and k[3] for k in got)
    with pytest.raises(KeyError):
        CH.make_keys(base, nw, {CH.FLAG_SPLIT: ["10277005"]})


def test_preliminary_data_leave_by_their_key(tmp_path):
    """Kyle 12-15: a preliminary set (allow file: its subentry) leaves the records and gains an exclusion entry;
    nothing else about it, and no other set, passes under the category."""
    base = [_rec("41752002", 14.1), _rec("41752003", 14.1)]
    new_ex = [{**_excl("41752002", "preliminary data; the final data are not in EXFOR"), "energy": 14.1}]
    bb, nb = _write(tmp_path / "b", base), _write(tmp_path / "n", base[1:], new_ex)
    base_b, new_b = CH.load_build(bb / "data"), CH.load_build(nb / "data")
    got = {(c.kind, c.sub): c for c in CH.compare(base_b, new_b, CH.make_keys(base_b, new_b,
                                                                            {"preliminary data": ["41752002"]}))}
    assert got[("record", "41752002")].categories == {"removed": "preliminary data"}
    assert got[("exclusion", "41752002")].categories == {"excl_added": "preliminary data"}
    assert ("record", "41752003") not in got


def test_changes_as_json_for_the_review_items(tmp_path):
    """``to_json`` (``system_changes.py --json``): every change with its system, data set, aspects and categories, the
    input of the review items' gate producer."""
    base = [_rec("41752002", 14.1), _rec("41752003", 14.1)]
    new_ex = [{**_excl("41752002", "preliminary data; the final data are not in EXFOR"), "energy": 14.1}]
    bb, nb = _write(tmp_path / "b", base), _write(tmp_path / "n", base[1:], new_ex)
    base_b, new_b = CH.load_build(bb / "data"), CH.load_build(nb / "data")
    changes = CH.compare(base_b, new_b, CH.make_keys(base_b, new_b, {"preliminary data": ["41752002"]}))
    doc = json.loads(json.dumps(CH.to_json(changes, "B", "N")))
    assert doc["base"] == "B" and doc["new"] == "N" and len(doc["changes"]) == len(changes)
    rec = next(c for c in doc["changes"] if c["kind"] == "record")
    assert rec["sub"] == "41752002" and rec["categories"] == {"removed": "preliminary data"}
    assert rec["aspects"] == ["removed"] and len(rec["system"]) == 3
