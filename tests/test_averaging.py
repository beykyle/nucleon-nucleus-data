"""nn_corpora.averaging reproduces the stage-4 averaging diagnostic (elm calibrations/diagnostics_s4/averaging,
scripts/analysis.py and levels.py) to 1e-10 on the same inputs; plus self-contained checks of the kernel."""
from __future__ import annotations

import importlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

from nn_corpora import averaging as AV
from nn_corpora import chain

#: the elm repository's calibrations/diagnostics_s4/averaging (tests against it skip when NN_AVERAGING_DIAG is unset)
DIAG = Path(os.environ.get("NN_AVERAGING_DIAG", "/nonexistent"))
DATA = Path(__file__).resolve().parents[1] / "data"
RTOL = 1e-10


def test_kernel_rows_normalised_and_truncated():
    x = np.linspace(1.0, 3.0, 201)
    I = AV.width(0.05)
    rows = AV.kernel_rows(x, AV.half_spacing(x), np.array([2.0]), I)
    idx, w = rows[0]
    assert np.isclose(w.sum(), 1.0)
    assert np.all(np.abs(x[idx] - 2.0) <= 3 * 0.1 + 1e-12)
    # a constant averages to itself; a line averages to its value at E for a symmetric window
    assert np.isclose(AV.apply_rows(rows, np.ones_like(x))[0], 1.0)
    assert np.isclose(AV.apply_rows(rows, x)[0], 2.0, rtol=1e-3)  # grid-edge asymmetry of the cut


def test_trimmed_grid_windows_inside():
    I = AV.width(0.05)
    g = AV.trimmed_grid(1.0, 10.0, I)
    assert g.size > 0
    assert np.all(g - 3 * I(g) >= 1.0 - 1e-12) and np.all(g + 3 * I(g) <= 10.0 + 1e-12)
    assert np.allclose(np.diff(g), 2 * I(g[:-1]))


def test_envelope_takes_the_larger():
    b = [dict(e_lo=1.0, e_hi=2.0, n=4, fluct=0.03, sd=0.01, stat=0.01)]
    law = dict(a=0.0, b=1.0, c=0.02)
    assert np.isclose(AV.envelope(b, law, [1.5])[0], 0.04)
    assert np.isclose(AV.envelope(b, law, [5.0])[0], 0.02)
    assert np.isnan(AV.envelope(b, None, [5.0])[0])


@pytest.fixture(scope="module")
def diag():
    if not (DIAG / "scripts" / "analysis.py").exists() or not (DIAG / "out" / "kd03_fine.npz").exists():
        pytest.skip("averaging diagnostic not available")
    sys.path.insert(0, str(DIAG / "scripts"))
    try:
        return importlib.import_module("analysis")
    finally:
        sys.path.remove(str(DIAG / "scripts"))


def _rec(diag, path, acc):
    """The diagnostic's loader (load_group) for one record of this repo's data."""
    for r in json.loads((DATA / path).read_text()):
        if r["EXFORAccessionNumber"] == acc:
            d = r["data"]
            x, y = np.asarray(d["x"], float), np.asarray(d["y"], float)
            e = np.asarray(chain.pre_floor_errors(r), float)
            m = np.isfinite(x) & np.isfinite(y) & np.isfinite(e) & (x > 0) & (x <= diag.EMAX)
            o = np.argsort(x[m], kind="stable")
            return dict(acc=acc, x=x[m][o], y=y[m][o], e=e[m][o], ws=diag.iso_weights(r))
    raise KeyError(acc)


CASES = [("elm/neutron_total/Pb_208.json", "13732002"), ("elm/neutron_total/Ca_40.json", "10047102"),
         ("elm/neutron_total/Sn_0.json", "14194002")]


def _close(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    assert a.shape == b.shape
    np.testing.assert_allclose(a, b, rtol=RTOL, atol=0, equal_nan=True)


@pytest.mark.parametrize("path,acc", CASES)
def test_port_matches_diagnostic(diag, path, acc):
    try:
        rec = _rec(diag, path, acc)
    except KeyError:
        pytest.skip(f"{acc} not in {path}")
    Dm = diag.d_mix(rec["ws"])
    for I_diag, I_port in ((diag.width_fn(Dm, 0.05, 5), AV.width(0.05, 5, (diag.EK, Dm))),
                           (diag.width_fn(Dm, 0.10, 10), AV.width(0.10, 10, (diag.EK, Dm)))):
        g = rec["x"][[10, len(rec["x"]) // 2, -10]]
        _close(I_diag(g), I_port(g))
        grid, A, sA, M, n = diag.averages(rec, I_diag)
        av = AV.averages(rec["x"], rec["y"], rec["e"], I_port, diag.kd_at(rec["ws"], rec["x"]))
        assert grid.size >= 1
        for a, b in ((grid, av.E), (A, av.A), (sA, av.sA), (M, av.M), (n, av.n)):
            _close(a, b)
        fd = diag.fluct_set(rec, I_diag)
        fp = AV.fluct_set(rec["x"], rec["y"], rec["e"], I_port, lambda x: diag.kd_at(rec["ws"], x))
        for k in ("E", "r", "s", "rho", "A", "M"):
            _close(fd[k], fp[k])
        bd = diag.bins_from(fd["E"], fd["r"], fd["s"], fd["rho"])
        bp = AV.bins(fp["E"], fp["r"], fp["s"], fp["rho"])
        for x, y in zip(bd, bp):
            for k in ("n", "fluct", "sd", "stat"):
                _close(x[k], y[k])
        ld, lp = diag.smooth_law(bd), AV.smooth_law(bp)
        assert (ld is None) == (lp is None)
        if ld:
            for k in ("a", "b", "c"):
                _close(ld[k], lp[k])


@pytest.mark.parametrize("Z,A", [(82, 208), (20, 40), (50, 120)])
def test_spacing_matches_diagnostic(diag, Z, A):
    import levels  # the diagnostic's, imported by analysis

    sd = diag.spacing(Z, A)
    sp = AV.Spacing(Z, A, diag.EK, diag.kd[f"T_{Z}_{A}"], talys=str(levels.TALYS), d0=levels.d0_table())
    _close(sd.D, sp.D)
    assert sd.Sn == pytest.approx(sp.Sn, rel=RTOL)


def test_averages_do_not_cross_edges():
    """With edges, the set is split (lo <= x < edge) and no kernel row or average window crosses an edge."""
    I = AV.width()
    x = np.linspace(0.5, 20.0, 4000)
    y = 1.0 + 0.1 * np.sin(x)
    e = np.full(x.size, 0.01)
    edges = [2.56, 5.12, 10.24]
    av = AV.averages(x, y, e, I, edges=edges)
    assert av.E.size > 10 and av.E.size == av.A.size == len(av.rows)
    lo_edges = [x[0], *edges]
    hi_edges = [*edges, np.inf]
    for E, (idx, w) in zip(av.E, av.rows):
        k = np.searchsorted(edges, E, side="right")
        assert (x[idx] >= lo_edges[k]).all() and (x[idx] < hi_edges[k]).all(), E
        assert lo_edges[k] <= E - 3 * I(np.array([E]))[0] and E + 3 * I(np.array([E]))[0] <= min(hi_edges[k], x[-1])
    whole = AV.averages(x, y, e, I)
    assert any(any(x[idx].min() < v <= x[idx].max() for v in edges) for idx, _ in whole.rows)  # without: crosses
    np.testing.assert_allclose(AV.averages(x, y, e, I, edges=[]).A, whole.A)
    with pytest.raises(ValueError):
        AV.averages(x, y, e, I, grid=whole.E, edges=edges)


def test_trimmed_grid_needs_a_positive_start():
    with pytest.raises(ValueError, match="must be > 0"):
        AV.trimmed_grid(0.0, 10.0, AV.width())
