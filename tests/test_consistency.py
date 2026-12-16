"""review.consistency on synthetic data with known σ_ν, σ_β, σ_δ, injected offsets, drift, gross cells and point
outliers. The coverage test is slow: it runs with CONSISTENCY_COVERAGE_REPS set (the number of replicates)."""
from __future__ import annotations

import os

import numpy as np
import pytest

from nn_corpora import averaging as AV
from nn_corpora.review import consistency as CS

pytest.importorskip("scipy")

SIG_NU, SIG_DELTA = 0.03, 0.02


def synthetic(seed=1, outliers=(), drift=None, ntargets=3, nsets=25, nnodes=40, sig_beta=0.0, rho=0.0,
              E=(1.0, 100.0), sig_nu=SIG_NU, sig_delta=SIG_DELTA, gross=None):
    """Observations at nodes in E: log r = m_j + ν_k + β_k x + d_kj + ε; ``outliers`` {set: offset}, ``drift``
    (set, slope per factor 2), d AR(1) with lag-1 correlation ``rho`` along each set, ``gross`` (set, factor) on the
    set's averages in one factor-2 bin (the bin of its middle node)."""
    rng = np.random.default_rng(seed)
    E = np.geomspace(E[0], E[1], nnodes)
    cols = {k: [] for k in ("target", "node", "E", "set", "y", "s", "thin", "neff")}
    k = 0
    for t in range(ntargets):
        m = 0.05 * np.sin(np.log(E)) + 0.02 * t
        for _ in range(nsets):
            a = rng.integers(0, max(nnodes - 12, 1))
            j = np.arange(a, min(nnodes, a + rng.integers(10, 30)))
            s = rng.uniform(0.005, 0.02, j.size)
            nu = dict(outliers).get(k, rng.normal(0, sig_nu))
            x = np.log2(E[j]) - np.log2(E[j]).mean()
            z = rng.normal(size=j.size)
            d = np.empty(j.size)
            d[0] = z[0]
            for i in range(1, j.size):
                d[i] = rho * d[i - 1] + np.sqrt(1 - rho ** 2) * z[i]
            y = m[j] + nu + rng.normal(0, sig_beta) * x + sig_delta * d + rng.normal(0, s)
            if drift and k == drift[0]:
                y = y + drift[1] * x
            if gross and k == gross[0]:
                b = CS.ebin(E[j])
                y = y + np.where(b == b[j.size // 2], np.log(gross[1]), 0.0)
            for c, v in zip(cols, (np.full(j.size, t), j + t * nnodes, E[j], np.full(j.size, k), y, s,
                                   np.ones(j.size, bool), np.ones(j.size))):
                cols[c].append(v)
            k += 1
    return CS.Obs(*(np.concatenate(cols[c]) for c in cols)), k


def _loo_all(o):
    F = CS.fit(o)
    return F, CS.loo_fits(o, F), np.arange(o.set.max() + 1)


def test_fit_recovers_sigmas():
    o, _ = synthetic(seed=2)
    F = CS.fit(o, intervals=True)
    lo, hi = F.ci["nu"]["profile95"]
    assert lo <= SIG_NU <= hi
    for b in F.bins:
        lo, hi = F.ci[f"delta{b}"]["profile95"]
        assert lo <= SIG_DELTA <= hi


def test_profile_bounds_are_roots():
    """At the reported bounds the profile -2 log L is up by 1 (68 %) and 3.84 (95 %)."""
    o, _ = synthetic(seed=6, ntargets=1, nsets=12, nnodes=24)
    q = CS.fit_obs(o)
    M = CS._Model(q)
    p, fmin = CS._minimise(M, np.full(M.np, np.log(0.02)))
    for i in (0, 2):
        for lev, (lo, hi) in zip((1.0, 3.84), CS._profile(M, p, fmin, i)):
            for v in (lo, hi):
                if 0 < v < np.inf:
                    pp = p.copy()
                    pp[i] = np.log(v)
                    _, f = CS._minimise(M, pp, {i: np.log(v)}, restart=True)
                    assert abs(f - fmin - lev) < 0.02


@pytest.mark.skipif(not os.environ.get("CONSISTENCY_COVERAGE_REPS"), reason="slow: set CONSISTENCY_COVERAGE_REPS")
def test_profile_coverage():
    """68 % profile intervals of σ_ν and σ_δ cover the truth in about 68 % of replicates (binomial ± 2.5σ)."""
    n = int(os.environ["CONSISTENCY_COVERAGE_REPS"])
    hit = np.zeros(2)
    for r in range(n):
        o, _ = synthetic(seed=1000 + r, ntargets=2, nsets=10, nnodes=16, E=(5.2, 10.1))
        q = CS.fit_obs(o)
        M = CS._Model(q, slope=False)
        p, fmin = CS._minimise(M, np.full(M.np, np.log(0.02)))
        for j, (i, truth) in enumerate(((0, SIG_NU), (1, SIG_DELTA))):
            lo, hi = CS._profile(M, p, fmin, i, levels=(1.0,))[0]
            hit[j] += lo <= truth <= hi
    cov = hit / n
    print(f"coverage over {n} replicates: σ_ν {cov[0]:.3f}, σ_δ {cov[1]:.3f}")
    band = 2.5 * np.sqrt(0.68 * 0.32 / n)
    assert np.all(np.abs(cov - 0.68) < band + 0.02)


def test_offset_set_apart_by_robust_fit():
    o, n = synthetic(seed=1, outliers={0: 6 * SIG_NU})
    F, flagged = CS.robust(o)
    assert flagged[0][0] == 0                     # first; with 75 groups about 0.2 flags at |z| > 3 by chance
    assert all(abs(z) < 3.6 for *_, z in flagged[1:])
    assert abs(flagged[0][1] - 6 * SIG_NU) < 3 * flagged[0][2]


def test_heavy_tailed_offsets():
    """Two sets 10 % off: the robust fit sets both apart and σ_ν comes back to the truth; the plain fit inflates."""
    o, n = synthetic(seed=7, outliers={0: 0.10, 30: -0.09}, sig_nu=0.01)
    F_all = CS.fit(o)
    F, flagged = CS.robust(o)
    assert sorted(g for g, *_ in flagged) == [0, 30]
    assert F_all.sig_nu > 0.015
    assert 0.006 < F.sig_nu < 0.015


def test_clean_data_not_flagged():
    o, n = synthetic(seed=3)
    F, flagged = CS.robust(o)
    assert not flagged
    loo = CS.loo_fits(o, F)
    sg = np.arange(n)
    assert not [c for c in CS.cell_outliers(o, F, loo, n, sg) if abs(c.z) > CS.Z_CELL + 1]


def test_slopes_and_correlated_delta():
    """Per-set slopes (σ_β = 2 % per factor 2) and AR(1) δ (ρ = 0.5): the slope model recovers σ_β and σ_ν; a set
    drifting by 8 % per factor 2 has a large slope z; the parametric bootstrap's 95 % range of σ_ν covers the truth."""
    o, n = synthetic(seed=8, sig_beta=0.02, rho=0.5, drift=(1, 0.08))
    F = CS.fit(o)
    assert 0.01 < F.sig_beta < 0.04
    assert 0.02 < F.sig_nu < 0.045
    loo = CS.loo_fits(o, F)
    sf = CS.set_fits(o, F, loo, list(range(n)), np.arange(n))
    assert sf[1].z_beta > 3 and abs(sf[1].beta - 0.08) < 4 * sf[1].beta_err
    CS.bootstrap(o, F, [], reps=40)
    lo, hi = F.ci["nu"]["boot95"]
    assert lo <= SIG_NU <= hi


def test_common_shift_goes_into_m():
    """Every set of target 0 shifted by +10 %: the node means move, the offsets do not."""
    o, n = synthetic(seed=4)
    F0 = CS.fit(o)
    o1 = o.copy()
    o1.y = o.y + np.where(o.target == 0, 0.10, 0.0)
    F1 = CS.fit(o1)
    assert np.allclose(F1.nu, F0.nu, atol=0.005)
    t0 = np.isin(F1.nodes, np.unique(o.node[o.target == 0]))
    assert np.allclose(F1.m[t0] - F0.m[t0], 0.10, atol=0.005)


def test_gross_cell_set_apart():
    """One set's averages in one bin doubled: the pre-clean sets apart that cell only, and σ_δ of the bin comes back."""
    o, n = synthetic(seed=9, gross=(5, 2.0))
    b5 = CS.ebin(o.E[o.set == 5])
    bad = int(b5[b5.size // 2])
    F_before = CS.fit(o)
    g = CS.gross_cells(o, n)
    assert [(k, b) for k, _, b in g] == [(5, bad)]
    F = CS.fit(o)
    j = list(F.bins).index(bad)
    assert F_before.sig_delta[j] > 2 * SIG_DELTA
    assert F.sig_delta[j] < 1.6 * SIG_DELTA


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
    b = CS.set_averages(x, y, e, K, np.ones(x.size, bool), [10.0], grid, I)
    assert not np.any((b.E - 3 * I(b.E) < 10.0) & (b.E + 3 * I(b.E) > 10.0))


def test_thinned_correlation_small():
    r1, r2 = CS.thin_correlation(AV.width())
    assert 0.2 < r1 < 0.6 and 0 < r2 < 0.1


def _raw_sets(seed=2, nsets=4, sig_nu=0.0, sig_delta=0.0, end_outliers=True, err=0.01):
    """Raw-point sets on one target: offsets ~ N(0, sig_nu), a smooth per-set fluctuation of rms sig_delta at the
    averaging scale (random values every 4I(E), linear in log E between them), point errors ``err``."""
    rng = np.random.default_rng(seed)
    I = AV.width()
    sets = []
    spans = [(2, 60, 900), (3, 40, 500), (5, 80, 400), (2.5, 50, 300), (2, 70, 600), (4, 60, 500), (3, 50, 450),
             (2.2, 65, 700)]
    for k in range(nsets):
        lo, hi, n = spans[k % len(spans)]
        x = np.geomspace(lo, hi, n)
        K = 5.0 + 0.05 * x
        e = err * K
        nu = rng.normal(0, sig_nu) if sig_nu else [0.0, 0.02, -0.02, 0.01][k % 4]
        knots = [lo]
        while knots[-1] < hi:
            knots.append(knots[-1] + 4 * float(I(np.array([knots[-1]]))[0]))
        d = np.interp(np.log(x), np.log(knots), rng.normal(0, sig_delta, len(knots))) if sig_delta else 0.0
        y = K * np.exp(nu + d) * (1 + rng.normal(0, err, n))
        if end_outliers and k == 0:
            y[-3:] *= 1.25                      # three points at the end of set 0, inside the others' range
        sets.append(CS.SetData("X_0", f"set{k}", f"{k:08d} Set {2000 + k}", {}, x, y, e, K, np.ones(n, bool),
                               np.zeros(n, bool), [], 0.05, "default", "", "stat", ""))
    return sets


def test_point_outliers_found_as_one_range():
    sets = _raw_sets()
    A = CS.analyse_sets(sets, {"X_0": AV.width()}, intervals=False, boot_reps=0, null_reps=0)
    hits = {(p.set, p.i) for p in A.point_z}
    n0 = sets[0].x.size
    assert {(0, n0 - 3), (0, n0 - 2), (0, n0 - 1)} <= hits
    assert len(hits) <= 3 + 2
    r = [g for g in A.ranges if g.set == 0 and g.kind == "points"]
    assert len(r) == 1 and r[0].lo == sets[0].x[-3] and r[0].hi == sets[0].x[-1]


def test_raw_points_to_sigmas():
    """Raw points → averages → fit: σ_ν and σ_δ (set-level fluctuation at the averaging scale) come back."""
    sets = _raw_sets(seed=11, nsets=16, sig_nu=0.03, sig_delta=0.02, end_outliers=False)
    for k, sd in enumerate(sets):                 # two targets of eight sets: more groups for σ_ν
        if k >= 8:
            sets[k] = CS.replace(sd, target="Y_0")
    A = CS.analyse_sets(sets, {"X_0": AV.width(), "Y_0": AV.width()}, intervals=False, boot_reps=0, null_reps=0)
    assert 0.012 < A.fit_all.sig_nu < 0.06
    assert 0.012 < np.median(A.fit.sig_delta) < 0.03


def test_gradient_matches_finite_differences():
    o, _ = synthetic(seed=5, ntargets=1, nsets=8, nnodes=20, sig_beta=0.02)
    o = CS.fit_obs(o)
    extra = np.c_[np.where(o.set < 3, np.maximum(0, np.log2(o.E / 20)), 0.0)]
    for slope, ex in ((True, None), (False, None), (True, extra)):
        M = CS._Model(o, slope, ex)
        p = np.log(np.r_[0.025, [0.02] if slope else [], np.full(M.bins.size, 0.015)])
        _, g = M.grad(p)
        h = 1e-5
        num = np.array([(M(p + h * np.eye(p.size)[i]) - M(p - h * np.eye(p.size)[i])) / (2 * h)
                        for i in range(p.size)])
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


def test_lab_shape_recovered():
    """A shape 4 % per factor 2 above 60 MeV planted on five sets of every target: the family term recovers it and
    σ_δ of the top bins drops back."""
    o, n = synthetic(seed=13, E=(10.0, 250.0), nnodes=40, sig_delta=0.005)
    fam = np.where(np.arange(n) % 25 < 5, 0, -1)
    o.y = o.y + np.where(fam[o.set] == 0, 0.04 * np.maximum(0, np.log2(o.E / CS.SHAPE_E0)), 0.0)
    F0 = CS.fit(o)
    F1 = CS.fit(o, shape=(fam, ["lab"]))
    assert F1.shape_names == ["lab"]
    assert abs(F1.shape[0] - 0.04) < 3 * np.sqrt(F1.shape_cov[0, 0])
    top = F1.bins >= CS.ebin(np.array([164.0]))[0]
    assert np.all(F1.sig_delta[top] <= F0.sig_delta[top] + 1e-4)


def test_set_excess_recovers_scatter():
    """Raw points with 1 % errors and 2 % extra scatter about a smooth curve: excess ≈ 2 %; without it ≈ 0."""
    from types import SimpleNamespace

    rng = np.random.default_rng(14)
    x = np.geomspace(5.0, 200.0, 3000)
    K = 3.0 + np.sin(np.log(x))
    for extra, lo, hi in ((0.02, 0.016, 0.024), (0.0, 0.0, 0.004)):
        y = K * np.exp(rng.normal(0, 0.01, x.size) + rng.normal(0, extra, x.size) * (extra > 0))
        sd = SimpleNamespace(x=x, y=y, e=0.01 * y, K=K, used=np.ones(x.size, bool), smooth_min=0.0)
        ex = {e.bin: e for e in CS.set_excess(0, sd, AV.width())}
        assert lo <= ex[-1].excess <= hi


def test_null_chance_rates():
    """On data drawn from the fitted model the cell rules fire at about their nominal rates."""
    o, n = synthetic(seed=15, sig_beta=0.01)
    F = CS.fit(o)
    nl = CS.null_calibration(o, F, n, np.arange(n), reps=20)
    assert nl["ncells"] > 50
    assert nl["cells_z3"] < 0.02 * nl["ncells"] and nl["ranges"] >= nl["cells_z3"] * 0.5
