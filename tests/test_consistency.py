"""review.consistency on synthetic data with known σ_ν, σ_δ, an injected set offset, drift and point outliers."""
from __future__ import annotations

import numpy as np
import pytest

from nn_corpora import averaging as AV
from nn_corpora.review import consistency as CS

pytest.importorskip("scipy")

SIG_NU, SIG_DELTA = 0.03, 0.02


def synthetic(seed=1, outlier=True, drifting=True, ntargets=3, nsets=25, nnodes=40):
    """Observations at nodes 1-100 MeV: log r = m_j + n_k + d_kj + eps; set 0 offset by 6 σ_ν, set 1 drifting by
    +4 % per factor 2 in energy (both optional)."""
    rng = np.random.default_rng(seed)
    E = np.geomspace(1.0, 100.0, nnodes)
    cols = {k: [] for k in ("target", "node", "E", "set", "y", "s", "thin", "neff")}
    k = 0
    for t in range(ntargets):
        m = 0.05 * np.sin(np.log(E)) + 0.02 * t
        for _ in range(nsets):
            a = rng.integers(0, nnodes - 12)
            j = np.arange(a, min(nnodes, a + rng.integers(10, 30)))
            s = rng.uniform(0.005, 0.02, j.size)
            nu = rng.normal(0, SIG_NU)
            if outlier and k == 0:
                nu = 6 * SIG_NU
            y = m[j] + nu + rng.normal(0, SIG_DELTA, j.size) + rng.normal(0, s)
            if drifting and k == 1:
                y = y + 0.04 * (np.log2(E[j]) - np.log2(E[j]).mean())
            for c, v in zip(cols, (np.full(j.size, t), j + t * nnodes, E[j], np.full(j.size, k), y, s,
                                   np.ones(j.size, bool), np.ones(j.size))):
                cols[c].append(v)
            k += 1
    return CS.Obs(*(np.concatenate(cols[c]) for c in cols)), k


@pytest.fixture(scope="module")
def injected():
    o, n = synthetic()
    return o, n, CS.fit(o)


def test_fit_recovers_sigmas():
    o, _ = synthetic(seed=2, outlier=False, drifting=False)
    F = CS.fit(o)
    assert F.ci95_nu[0] <= SIG_NU <= F.ci95_nu[1]
    for lo_hi in F.ci95_delta:
        assert lo_hi[0] <= SIG_DELTA <= lo_hi[1]
    assert F.ci_nu[0] <= F.sig_nu <= F.ci_nu[1]


def test_set_offset_flagged(injected):
    o, n, F = injected
    nu, err = F.nu_of(0)
    assert abs(nu - 6 * SIG_NU) < 3 * err
    flagged = [k for k in range(n) if F.nu_of(k) and abs(F.nu_of(k)[0]) / F.sig_nu > CS.Z_SET]
    assert flagged == [0]


def test_drift_flagged(injected):
    o, n, F = injected
    dr = {d.set: d for d in CS.drift(o, F, n)}
    assert dr[1].flagged
    assert abs(dr[1].slope - 0.04) < 3 * dr[1].slope_err
    assert [k for k, d in dr.items() if d.flagged] == [1]


def test_clean_data_not_flagged():
    o, n = synthetic(seed=3, outlier=False, drifting=False)
    F = CS.fit(o, intervals=False)
    assert not [k for k in range(n) if F.nu_of(k) and abs(F.nu_of(k)[0]) / F.sig_nu > CS.Z_SET]
    assert not [d for d in CS.drift(o, F, n) if d.flagged]
    assert not [c for c in CS.cell_outliers(o, F, n) if abs(c.z) > CS.Z_CELL + 1]


def test_common_shift_goes_into_m():
    """Every set of target 0 shifted by +10 %: the node means move, the sets' n̂ do not."""
    o, n = synthetic(seed=4, outlier=False, drifting=False)
    F0 = CS.fit(o, intervals=False)
    y = o.y + np.where(o.target == 0, 0.10, 0.0)
    F1 = CS.fit(CS.Obs(o.target, o.node, o.E, o.set, y, o.s, o.thin, o.neff), intervals=False)
    assert np.allclose(F1.nu, F0.nu, atol=0.005)
    t0 = np.isin(F1.nodes, np.unique(o.node[o.target == 0]))
    assert np.allclose(F1.m[t0] - F0.m[t0], 0.10, atol=0.005)


def test_chi2_and_tau_by_hand():
    y = np.array([0.10, 0.13, 0.02, 0.05, 0.08])
    s = np.array([0.01, 0.02, 0.01, 0.02, 0.03])
    node = np.array([0, 0, 1, 1, 1])
    st = np.array([0, 1, 0, 1, 2])
    chi2 = 0.0
    for j in (0, 1):
        m = node == j
        w = 1 / s[m] ** 2
        mean = np.sum(w * y[m]) / w.sum()
        chi2 += np.sum((y[m] - mean) ** 2 * w)
    c, dof = CS.gls_chi2(y, s, node, st)
    assert dof == 3 and np.isclose(c, chi2, rtol=1e-12)
    # one node, two sets: closed forms with normalisations and with τ
    y2, s2, eta = np.array([0.0, 0.1]), np.array([0.02, 0.03]), np.array([0.04, 0.05])
    c, _ = CS.gls_chi2(y2, s2, [0, 0], [0, 1], eta)
    assert np.isclose(c, 0.01 / (s2 @ s2 + eta @ eta))
    t = CS.tau(y2, s2, [0, 0], [0, 1])
    assert np.isclose(t, np.sqrt((0.01 - s2 @ s2) / 2), rtol=1e-4)


def test_grid_reproduces_averaging():
    rng = np.random.default_rng(0)
    x = np.sort(rng.uniform(2.0, 30.0, 800))
    K = 5.0 + 0.1 * x
    y = K * (1 + 0.02 * rng.normal(size=x.size))
    e = 0.02 * y
    I = AV.width()
    grid = CS.target_grid(1.5, 40.0, I)
    a = CS.set_averages(x, y, e, K, np.ones(x.size, bool), [], grid, I)
    inside = grid[(grid - 3 * I(grid) >= x[0]) & (grid + 3 * I(grid) <= x[-1])]
    ref = AV.averages(x, y, e, I, model=K, grid=inside)
    assert np.array_equal(a.E, inside)
    assert np.allclose(a.A, ref.A, rtol=1e-10, atol=0) and np.allclose(a.M, ref.M, rtol=1e-10, atol=0)
    assert np.allclose(a.r, ref.A / ref.M, rtol=1e-10) and np.allclose(a.s, ref.sA / ref.A, rtol=1e-10)
    # an edge splits the set: no average's window crosses it
    b = CS.set_averages(x, y, e, K, np.ones(x.size, bool), [10.0], grid, I)
    assert not np.any((b.E - 3 * I(b.E) < 10.0) & (b.E + 3 * I(b.E) > 10.0))


def test_thinned_correlation_small():
    r1, r2 = CS.thin_correlation(AV.width())
    assert 0.2 < r1 < 0.6 and 0 < r2 < 0.1


def _raw_sets(seed=2):
    rng = np.random.default_rng(seed)
    sets = []
    for k, (lo, hi, n, nu) in enumerate([(2, 60, 900, 0.0), (3, 40, 500, 0.02), (5, 80, 400, -0.02),
                                         (2.5, 50, 300, 0.01)]):
        x = np.geomspace(lo, hi, n)
        K = 5.0 + 0.05 * x
        e = 0.01 * K
        y = K * (1 + nu) * (1 + rng.normal(0, 0.01, n))
        if k == 0:
            y[-3:] *= 1.25                      # three points at the end of set 0, inside the others' range
        sets.append(CS.SetData("X_0", f"set{k}", f"set{k}", {}, x, y, e, K, np.ones(n, bool), np.zeros(n, bool),
                               [], 0.05, "default", "", "stat", ""))
    return sets


def test_point_outliers_found():
    sets = _raw_sets()
    A = CS.analyse_sets(sets, {"X_0": AV.width()}, intervals=False)
    hits = {(p.set, p.i) for p in A.point_z}
    n0 = sets[0].x.size
    assert {(0, n0 - 3), (0, n0 - 2), (0, n0 - 1)} <= hits
    assert len(hits) <= 3 + 2


def test_gradient_matches_finite_differences():
    o, _ = synthetic(seed=5, ntargets=1, nsets=8, nnodes=20)
    o = o.take(CS.multi(o))
    M = CS._Model(o)
    p = np.log(np.r_[0.025, np.full(M.bins.size, 0.015)])
    _, g = M.grad(p)
    h = 1e-5
    num = np.array([(M(p + h * np.eye(p.size)[i]) - M(p - h * np.eye(p.size)[i])) / (2 * h) for i in range(p.size)])
    assert np.allclose(g, num, rtol=1e-4, atol=1e-6)


def test_resolution_columns_parsed():
    from nn_corpora.review import resolution as RS

    def f(*xs):
        return "".join(f"{x:<11}" for x in xs)

    lines = ("BIB", "ENDBIB", f"{'COMMON':<11}{1:>11}{3:>11}",
             f("ANG-ERR"), f("ADEG"), f("0.5"),
             f"{'DATA':<11}{3:>11}{2:>11}", f("EN", "EN-RSL-FW", "DATA"), f("MEV", "KEV", "B"),
             f("2.0", "40.", "5.1"), f("4.0", "80.", "5.0"))
    secs = RS.sections(lines)
    assert [s[0] for s in secs] == ["COMMON", "DATA"]
    assert secs[1][1] == ["EN", "EN-RSL-FW", "DATA"] and secs[1][3][1] == [4.0, 80.0, 5.0]
    assert RS._describe("EN-RSL-FW") == ("energy", "resolution", "FW", "lab")
    assert RS._describe("ANG-ERR") == ("angle", "uncertainty", "not stated", "not stated")
    assert RS._float("1.5+3") == 1500.0
