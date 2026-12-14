"""The integral window (nn_corpora.integral_curate with nn_corpora.windows) on mock sets and a fixture table: the
write cut, bands not written, the default-use start, the check band and the check status, the refresh switch."""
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


def test_check_band_marked_and_check_status():
    """16O(n): W_int floor-12.2 with check 10.24-12.2: written from 5.12, used from 12.2; a record with points only in
    the check band (and below) is status check, one with used points above it stays in use."""
    (rec,) = _curate(_set((16, 8), [4.0, 6.0, 10.5, 11.0])).records
    p = rec.payload
    assert p["data"]["x"] == [6.0, 10.5, 11.0] and p["regions"]["write_from_MeV"] == pytest.approx(5.12)
    assert p["selection"]["check_e_range_MeV"] == [10.24, 12.2] and p["selection"]["check_reasons"]
    p["curation"] = annotate.block(p, "neutron_total", (16, 8), "elm_light")
    assert p["curation"]["status"] == "check" and "check band 10.24-12.2 MeV" in p["curation"]["reasons"][0]
    assert annotate.check_points(p).tolist() == [False, True, True]
    (rec,) = _curate(_set((16, 8), [10.5, 13.0])).records
    assert rec.payload["selection"]["check_e_range_MeV"] == [10.24, 12.2]
    assert "check_reasons" not in rec.payload["selection"]
    assert annotate.block(rec.payload, "neutron_total", (16, 8), "elm_light")["status"] == "use"


def test_proton_reaction_window():
    (rec,) = _curate(_set((12, 6), [3.0, 6.0, 15.0, 30.0], sector="proton_reaction")).records
    p = rec.payload
    assert p["data"]["x"] == [6.0, 15.0, 30.0] and p["selection"]["default_use_e_range_MeV"][0] == 20.48
    assert p["selection"]["check_e_range_MeV"] == [10.24, 20.48] and "check_reasons" not in p["selection"]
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
