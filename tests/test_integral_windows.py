"""The integral window (nn_corpora.integral_curate with nn_corpora.windows) on mock sets and a fixture table: the
write cut, bands not written, the default-use start, the band's mark, the refresh switch."""
from pathlib import Path

import numpy as np
import pytest

from nn_corpora import annotate, decisions as D
from nn_corpora import integral_curate as ic
from nn_corpora import windows

TABLE = windows.load(Path(__file__).parent / "fixtures" / "windows.csv")


def _set(target, x, sector="neutron_total"):
    x = np.asarray(x, float)
    s = ic.IntegralSet(sector, "X0000", "X0000002", "", target, "N,TOT", ("SIG",), x=x, x_err=np.zeros(x.size),
                       y=np.ones(x.size))
    s.y_err, s.norm_err, s.file_target = np.full(x.size, 0.1), 0.05, target
    s.composition = {"kind": "isotopic", "isotopes": [[target[0], target[1], 1.0]]}
    return s


def _curate(s):
    r = ic.IntegralResult(s.sector, sets=[s], windows=TABLE, ledger=False)
    ic.to_records(r)
    ic.apply_selection(r.records)
    return r


def test_floor_anchored_window_written_from_half_its_edge_used_from_its_top():
    r = _curate(_set((208, 82), [0.005, 0.1, 0.7, 1.0, 2.0, 5.0]))
    (rec,) = r.records
    p = rec.payload
    assert p["data"]["x"] == [0.7, 1.0, 2.0, 5.0]
    (w,) = [s for s in p["chain"] if s["op"] == "window"]
    assert w["lo"] == pytest.approx(0.64) and "evidence/windows.md#pb208-n" in w["reason"]
    assert p["regions"] == {"windows": TABLE.lookup("elm", (208, 82), "n").to_json(), "write_from_MeV": 0.64,
                            "smooth_min_MeV": 3.0}
    assert p["selection"]["default_use_e_range_MeV"] == [1.28, None] and p["selection"]["default_use"] is True
    from test_reason_hygiene import offending

    assert offending(w["reason"]) is None and all(offending(t) is None for t in p["selection"]["reasons"])


def test_guard_row_and_band_above_the_floor():
    (rec,) = _curate(_set((48, 20), [1.0, 2.0, 4.0])).records
    assert rec.payload["data"]["x"] == [2.0, 4.0] and rec.payload["selection"]["default_use_e_range_MeV"][0] == 3.0
    (rec,) = _curate(_set((12, 6), [0.5, 2.0, 5.0, 10.24, 20.0])).records
    p = rec.payload
    assert p["data"]["x"] == [0.5, 10.24, 20.0]
    (d,) = [s for s in p["chain"] if s["op"] == "drop"]
    assert d["kind"] == "band" and d["band"] == [2.0, 10.24]
    assert "default_use_e_range_MeV" not in p["selection"]


def test_every_point_cut_leaves_the_set_out():
    s = _set((12, 6), [2.5, 3.0])
    r = ic.IntegralResult("neutron_total", sets=[s], windows=TABLE, ledger=False)
    ic.to_records(r)
    assert not r.records and "every point inside 2-10.24 MeV" in r.dropped[0]


def test_band_points_used_and_marked():
    """16O(n): W_int floor-12.2 with band 10.24-12.2: written from 5.12, used from 10.24 (the band's points are used);
    a record with points in the band carries it, the status stays use."""
    (rec,) = _curate(_set((16, 8), [4.0, 6.0, 10.5, 11.0])).records
    p = rec.payload
    assert p["data"]["x"] == [6.0, 10.5, 11.0] and p["regions"]["write_from_MeV"] == pytest.approx(5.12)
    assert p["selection"]["default_use_e_range_MeV"][0] == 10.24 and p["selection"]["default_use"] is True
    assert p["selection"]["band_e_range_MeV"] == [10.24, 12.2]
    p["curation"] = annotate.block(p, "neutron_total", (16, 8), "elm_light")
    assert p["curation"]["status"] == "use"
    (rec,) = _curate(_set((16, 8), [6.0, 13.0])).records
    assert "band_e_range_MeV" not in rec.payload["selection"]


def test_proton_reaction_window():
    (rec,) = _curate(_set((12, 6), [3.0, 6.0, 15.0, 30.0], sector="proton_reaction")).records
    p = rec.payload
    assert p["data"]["x"] == [6.0, 15.0, 30.0] and p["selection"]["default_use_e_range_MeV"][0] == 10.24
    assert p["selection"]["band_e_range_MeV"] == [10.24, 20.48]
    assert "smooth_min_MeV" not in p["regions"]


def test_missing_row_raises():
    with pytest.raises(windows.MissingRow):
        _curate(_set((42, 20), [1.0, 2.0]))


def test_refresh_switch_writes_everything(monkeypatch):
    monkeypatch.setattr(D, "WINDOW_WRITE_CUT", False)
    (rec,) = _curate(_set((208, 82), [0.005, 0.1, 2.0])).records
    assert rec.payload["data"]["x"] == [0.1, 2.0]  # only the floor
    assert rec.payload["selection"]["default_use_e_range_MeV"] == [1.28, None]
    (rec,) = _curate(_set((12, 6), [0.5, 3.0])).records
    assert rec.payload["data"]["x"] == [0.5, 3.0]


def test_no_point_in_use_leaves_the_record_excluded():
    """Every point between the write cut and the firm edge (natO 11093008 at 5.12-8.59 MeV): status excluded, with
    the window's reason; a record with points on both sides is used, its reason names the cut."""
    (rec,) = _curate(_set((16, 8), [5.2, 6.0, 8.59])).records
    p = rec.payload
    assert p["selection"]["default_use"] is False
    assert p["selection"]["reasons"][-1].startswith("every point below 10.24 MeV: inside the integral window")
    p["curation"] = annotate.block(p, "neutron_total", (16, 8), "elm_light")
    assert p["curation"]["status"] == "excluded"
    (rec,) = _curate(_set((16, 8), [6.0, 11.0])).records
    assert rec.payload["selection"]["default_use"] is True
    assert any(t.startswith("not used below 10.24 MeV") for t in rec.payload["selection"]["reasons"])


def test_the_window_reason_only_where_points_lie_below_it():
    """A record whose points all lie at or above the default-use start carries no "not used below" remark."""
    (rec,) = _curate(_set((16, 8), [12.0, 20.0])).records
    assert not any("not used below" in t for t in rec.payload["selection"]["reasons"])
    (rec,) = _curate(_set((12, 6), [30.0, 60.0], sector="proton_reaction")).records
    assert not any("not used below" in t for t in rec.payload["selection"]["reasons"])


def test_the_write_cut_reason_names_where_the_data_are_used_from():
    """natO-like rows: written from 5.12, one factor-2 bin below the firm edge 10.24 (not the window's top 12.2)."""
    (rec,) = _curate(_set((16, 8), [4.0, 6.0, 11.0])).records
    (w,) = [s for s in rec.payload["chain"] if s["op"] == "window"]
    assert w["reason"].startswith("written from 5.12 MeV, one factor-2 bin below 10.24 MeV, where the data are used")
