"""EXFOR's FLAG in the integral sectors (nn_corpora.integral_curate): read, carried through cuts, sorts and pointer
averages, written as data.flag (null where a point has none) with flag_notes."""
from pathlib import Path

import numpy as np

from nn_corpora import decisions as D
from nn_corpora import integral_curate as ic
from nn_corpora import windows

TABLE = windows.load(Path(__file__).parent / "fixtures" / "windows.csv")
from nn_corpora.chain import Drop


def _set(flag, pointer="", x=(3.0, 1.0, 2.0)):
    s = ic.IntegralSet("proton_reaction", "X0000", "X0000002", pointer, (40, 20), "P,R", ("SIG",),
                       x=np.array(x), x_err=np.zeros(3), y=np.array([1.0, 1.1, 1.2]), flag=flag)
    s.y_err, s.norm_err, s.file_target = np.full(3, 0.1), 0.05, (40, 20)
    s.composition = {"kind": "isotopic", "isotopes": [[40, 20, 1.0]]}
    return s


def test_flag_follows_cuts_and_sorts_and_is_written():
    s = _set(np.array([1.0, np.nan, 2.0]))
    s.flag_notes = {1.0: "Measurement 1.", 2.0: "Measurement 2."}
    assert s.points().aligned["flag"] is s.flag
    s.cut(np.array([True, True, False]), Drop(removed=[2], kind="point", reason="test"))
    np.testing.assert_array_equal(s.flag, [1.0, np.nan])
    assert ic._window(s, ic.IntegralResult("proton_reaction", windows=TABLE)) is None  # sorts by x
    np.testing.assert_array_equal(s.x, [1.0, 3.0])
    np.testing.assert_array_equal(s.flag, [np.nan, 1.0])
    p = ic._record(s).payload
    assert p["data"]["flag"] == [None, 1.0]
    assert p["flag_notes"] == {"1": "Measurement 1.", "2": "Measurement 2."}


def test_no_flag_column_no_field():
    p = ic._record(_set(None)).payload
    assert "flag" not in p["data"] and "flag_notes" not in p


def test_pointer_average_has_no_flag(monkeypatch):
    monkeypatch.setitem(D.POINTER_AVERAGE, "X0000002", "two samples in one run")
    a, b = _set(np.array([1.0, 1.0, 1.0]), "1", x=(1.0, 2.0, 3.0)), _set(None, "2", x=(1.0, 2.0, 3.0))
    a.flag_notes = {1.0: "sample A"}
    r = ic.IntegralResult("proton_reaction", sets=[a, b], ledger=False)
    ic.average_pointers(r)
    (s,) = r.sets
    assert s.flag is None and s.flag_notes == {}     # every value null: no flag, no notes
    p = ic._record(s).payload
    assert "flag" not in p["data"] and "flag_notes" not in p
