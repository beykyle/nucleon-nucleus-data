"""The window table loader (nn_corpora.windows): format, import checks, lookup, and coverage of the data."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from nn_corpora import decisions as D
from nn_corpora import spec, windows as W
from nn_corpora.serialize import record_files

FIXTURE = Path(__file__).parent / "fixtures" / "windows.csv"
HEAD = ",".join(W.COLUMNS)
TAIL = "data,evidence/windows.md#x,a reason"


def _table(tmp_path, *rows, header=HEAD):
    p = tmp_path / "windows.csv"
    p.write_text("\n".join([header, *rows]) + "\n")
    return W.parse(p)


def test_fixture_parses_and_looks_up():
    t = W.load(FIXTURE)
    c = t.lookup("elm_light", (12, 6), "n")
    assert c.ang == ((2.0, 12.2),) and c.int_ == ((2.0, 10.24),) and c.source == "data"
    assert t.lookup("elm_light", "C_12", "neutron") is c
    assert t.lookup("elm_light", (12, 6), "n", natural=True).target == "C_0"
    o = t.lookup("elm_light", (16, 8), "n")
    assert o.ang == ((D.E_FLOOR_MEV, 12.2),) and o.int_check == ((10.24, 12.2),)
    assert W.lookup("elm", (48, 20), "p", table=t).ang == ()
    with pytest.raises(W.MissingRow, match=r"\(elm, Ca_42, n\)"):
        t.lookup("elm", (42, 20), "n")


def test_target_keys_are_data_file_stems():
    assert W.target_key((12, 6)) == "C_12" and W.target_key((0, 20)) == "Ca_0" and W.target_key("Pb_208") == "Pb_208"


def test_in_window_is_lo_inclusive_hi_exclusive():
    bands = ((2.0, 10.24),)
    assert W.in_bands(2.0, bands) and W.in_bands(10.2399, bands)
    assert not W.in_bands(10.24, bands) and not W.in_bands(1.99, bands)
    assert W.in_bands(1e-4, ((D.E_FLOOR_MEV, 1.0),))  # a band from the floor holds everything below its top


def test_angular_status_band_inside_window():
    w = W.load(FIXTURE).lookup("elm_light", (12, 6), "p")
    win, band = (D.E_FLOOR_MEV, 20.48), (10.24, 20.48)
    assert [w.angular_status(e) for e in (1.0, 10.24, 19.0, 20.48, 30.0)] == \
        [("excluded", win), ("band", band), ("band", band), None, None]


def test_integral_write_cut_and_use_start():
    t = W.load(FIXTURE)
    pb = t.lookup("elm", (208, 82), "n")
    assert pb.write_from == pytest.approx(0.64) and pb.use_from == 1.28 and pb.drop_bands == ()
    ca48 = t.lookup("elm", (48, 20), "n")  # guard row
    assert ca48.write_from == 1.84 and ca48.use_from == 3.0
    o = t.lookup("elm_light", (16, 8), "n")  # firm edge = the band's lower edge: the band is used and marked
    assert o.write_from == pytest.approx(5.12) and o.use_from == 10.24
    c = t.lookup("elm_light", (12, 6), "n")  # a band above the floor is not written
    assert c.write_from == D.E_FLOOR_MEV and c.use_from is None and c.drop_bands == ((2.0, 10.24),)
    sn = t.lookup("elm", (0, 50), "n")
    assert sn.write_from == D.E_FLOOR_MEV  # max(floor, 0.02 / 2)
    assert t.lookup("elm", (40, 20), "p").write_from == D.E_FLOOR_MEV
    assert t.lookup("elm_light", (40, 18), "n").edges() == [1.28, 2.56]


def test_write_cut_switch(monkeypatch):
    monkeypatch.setattr(D, "WINDOW_WRITE_CUT", False)
    t = W.load(FIXTURE)
    assert t.lookup("elm", (208, 82), "n").write_from == D.E_FLOOR_MEV
    assert t.lookup("elm", (208, 82), "n").use_from == 1.28
    assert t.lookup("elm_light", (12, 6), "n").drop_bands == ()


def test_regions_json_has_windows_and_one_reason():
    j = W.load(FIXTURE).lookup("elm_light", (40, 18), "n").to_json()
    assert j == {"ang": [[D.E_FLOOR_MEV, 5.12]], "int": [[D.E_FLOOR_MEV, 2.56]], "ang_check": [[2.56, 5.12]],
                 "int_check": [[1.28, 2.56]],
                 "reason": "fluctuation near the threshold (evidence/windows.md#ar-n)"}


def test_fmt_round_trip():
    assert W.fmt(((D.E_FLOOR_MEV, 10.24),)) == "floor-10.24" and W.fmt(((2.0, 12.2), (14.0, 15.0))) == "2-12.2;14-15"
    assert W.fmt(()) == "none"


@pytest.mark.parametrize("row, match", [
    ("elm,C_12,n,floor-5,floor-6,,,,", "W_int floor-6 not inside W_ang"),
    ("elm,C_12,p,floor-5,floor-4,,,,", "proton row needs"),
    ("elm,C_12,p,floor-5,floor-5,2-5,,,", "proton row needs"),
    ("elm,C_12,n,floor-5,floor-5,1-4,,,", "W_ang_check band 1-4 not inside a band of its window ending"),
    ("elm,C_12,n,floor-5,floor-5,,1-6,,", "W_int_check band 1-6"),
    ("elm,C_12,n,5-2,,,,,", "empty or reversed"),
    ("elm,C_12,n,floor-5;4-6,,,,,", "not ascending and non-overlapping"),
    ("elm,C_12,n,1-2;floor-5,,,,,", "'floor' only as the first band"),
    ("elm,C_12,n,0.001-5,,,,,", "below the floor"),
    ("elm,C_12,n,abc,,,,,", "is not lo-hi"),
    ("elm,C_12,n,2-8,2-8,,4-8,,", "not supported"),
    ("elm,C_12,n,2-8,2-8,,,1.0,", "write_from_MeV needs a W_int band starting at the floor"),
    ("elm,C_12,n,floor-8,floor-8,,,9,", "not between the floor and the band's firm edge"),
    ("elm,C_12,n,floor-8,floor-8,,,x,", "is not a number"),
    ("kduq,C_12,n,,,,,,", "corpus 'kduq'"),
    ("elm,C_nat,n,,,,,,", "not a data/ file stem"),
    ("elm,Xx_12,n,,,,,,", "not an element"),
    ("elm,C_12,d,,,,,,", "projectile 'd'"),
])
def test_import_checks(tmp_path, row, match):
    with pytest.raises(W.TableError, match=match):
        _table(tmp_path, f"{row}{TAIL}")


@pytest.mark.parametrize("tail, match", [
    ("guess,evidence/windows.md#x,r", "source 'guess'"),
    ("data,evidence/e_low.md#x,r", "is not an anchor"),
    ("data,evidence/windows.md#,r", "is not an anchor"),
    ("data,evidence/windows.md#x,", "no reason"),
])
def test_source_evidence_reason_checked(tmp_path, tail, match):
    with pytest.raises(W.TableError, match=match):
        _table(tmp_path, f"elm,C_12,n,,,,,,{tail}")


def test_header_columns_and_duplicates(tmp_path):
    with pytest.raises(W.TableError, match="header"):
        _table(tmp_path, f"elm,C_12,n,,,,,,{TAIL}", header=HEAD.replace("W_ang,W_int", "W_int,W_ang"))
    with pytest.raises(W.TableError, match="columns"):
        _table(tmp_path, "elm,C_12,n,,,")
    with pytest.raises(W.TableError, match="second row"):
        _table(tmp_path, f"elm,C_12,n,,,,,,{TAIL}", f"elm,C_12,n,floor-1,,,,,{TAIL}")


def _systems(corpus: str) -> set[tuple[str, str, str]]:
    """(corpus, target key, projectile) of every system with data: each data/ file's records by projectile, and the
    natural element's row (A = 0) where a natural-sample record is written as an isotope (its windows are the
    element's)."""
    out = set()
    for path in record_files((spec.DATA_DIR / corpus).glob("*/*.json")):
        if path.name in ("excluded.json", "manifest.json"):
            continue
        for rec in json.loads(path.read_text()):
            proj = rec["projectile"][0]
            out.add((corpus, path.stem, proj))
            if rec.get("natural_target"):
                out.add((corpus, path.stem.split("_")[0] + "_0", proj))
    return out


@pytest.mark.skipif(not W.TABLE.exists(), reason="spec/windows.csv is not on this branch")
@pytest.mark.parametrize("corpus", spec.ELM_CORPORA)
def test_table_covers_every_system_with_data(corpus):
    """No computed fallback: every system with data in a windowed sector has a row."""
    t = W.load()
    missing = sorted(k for k in _systems(corpus) if k not in t.rows)
    assert not missing, missing


def test_review_window_edges_match_the_table():
    from nn_corpora.review import common

    w = W.load(FIXTURE).lookup("elm_light", (16, 8), "n")
    assert common.window_edges({"regions": {"windows": w.to_json()}}) == w.edges() == [10.24, 12.2]
    assert common.window_edges({}) == []


def test_o16_reason_states_the_evidence():
    """natO / 16O(n): the reason states what the evidence gives (n-o): the averages fail at 8.6-10.24 MeV (5.6 %) and
    are marginal only in the band 10.24-12.2 MeV."""
    t = W.load()
    for stem in ("O_0", "O_16"):
        w = t.rows[("elm_light", stem, "n")]
        assert w.int_check == ((10.24, 12.2),)
        assert "5.6 % at 8.6-10.24 MeV" in w.reason and "the band 10.24-12.2 MeV marginally" in w.reason
        assert "8.6 to 12.2" not in w.reason
