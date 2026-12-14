"""Energy averages of sigma_tot(n) with the B2 kernel, and their fluctuation uncertainty.

Ported once from the stage-4 averaging diagnostic (elm ``calibrations/diagnostics_s4/averaging``, ``scripts/analysis.py``
and ``scripts/levels.py``, revision 2; method in its ``REPORT.md``); the review plots use it and B2 reuses it, so it is
the single source. ``tests/test_averaging.py`` checks that its averages reproduce the diagnostic to 1e-10 on the same
inputs (the fluctuation estimate not: its reference must be two-sided, ``MIN_REF_SPAN``).

Width ``I(E) = max(f E, k D(E))`` (f = 0.05, k = 5; ``D`` the mean compound-resonance spacing, ``Spacing``).

Kernel ("B2 fold kernel"): the average at ``E_j`` takes the points with ``|x_i - E_j| <= 3 I_j`` with weights
``w_ji ∝ dx_i / ((x_i - E_j)^2 + I_j^2)`` (``dx_i`` half the distance to the neighbouring points of the same set),
normalised to sum 1 (``kernel_rows``). Data average ``A_j = sum_i w_ji y_i``, its error ``sqrt(sum_i w_ji^2 e_i^2)``;
the model average ``M_j`` is the same row applied to the model at the same ``x_i`` (``averages``). Averages lie on an
edge-trimmed grid spaced ``2 I(E)`` (``trimmed_grid``): every average's window inside the set. A row holds the points
in ``[E - 3I, E + 3I)`` (a point exactly at E + 3I is not in it). With ``edges`` (the system's window edges, ``windows.Windows.edges``) the
set is split there first (a piece holds lo <= x < edge) and each piece is averaged on its own, so no average and no
kernel row crosses an edge. Neighbouring averages overlap (spacing 2I, rows +-3I): their errors are correlated, so a
fluctuation envelope from independent-average scatter understates the spread somewhat.

Fluctuation (``fluct_set``, ``bins``, ``smooth_law``, ``envelope``): residuals ``r_j = A_j / R_j - 1`` against a
leave-one-out reference ``R_j = M_j S_j`` (``S_j`` an interval-weighted Lorentz average of y / model with
``I_ref = max(0.5 E, 4 I)`` over the points outside A_j's own window); per factor-2 energy bin
``fluct^2 = (<r^2> - <s^2>) / <1 + rho>``; a smooth law ``fluct^2 = a E^-b + c^2`` per target; the review uses the
conservative envelope ``max(law, binned + 1 sd)`` (the re-check of revision 2: the law alone under-fits).
"""
from __future__ import annotations

import csv
import os
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

F = 0.05            #: I(E) = max(F E, K D(E)) (REPORT.md recommendation)
K = 5.0
TRUNC = 3.0         #: kernel truncated at TRUNC * I
STEP = 2.0          #: averages spaced STEP * I(E)
EDGES = 0.01 * 2.0 ** np.arange(0, 15)   #: factor-2 bins of the fluctuation estimate (MeV)
#: the leave-one-out reference needs points spanning at least MIN_REF_SPAN * I(E) (the average's own half-width: one
#: independent average's worth of data) on each side of the average
MIN_REF_SPAN = 1.0

REPO = Path(__file__).resolve().parents[2]


# --------------------------------------------------------------------------------------------------------------------
# the kernel
# --------------------------------------------------------------------------------------------------------------------

def half_spacing(x) -> np.ndarray:
    """Energy interval each point represents: half the distance to each neighbour (sorted x)."""
    x = np.asarray(x, float)
    if x.size == 1:
        return np.ones(1)
    d = np.diff(x)
    return 0.5 * (np.concatenate([[d[0]], d]) + np.concatenate([d, [d[-1]]]))


def width(f: float = F, k: float = K, D=None):
    """I(E) = max(f E, k D(E)). ``D``: a callable D(E) (MeV), a pair (E grid, D grid) interpolated in log-log, or
    None (I = f E)."""
    if D is None:
        return lambda E: f * np.asarray(E, float)
    if not callable(D):
        Eg, Dg = (np.asarray(a, float) for a in D)
        D = _loglog(Eg, Dg)

    def I(E):
        E = np.asarray(E, float)
        return np.maximum(f * E, k * D(E))
    return I


def _loglog(Eg, Dg):
    return lambda E: np.exp(np.interp(np.log(E), np.log(Eg), np.log(Dg)))


def kernel_rows(x, dx, grid, I, trunc: float = TRUNC):
    """[(indices, weights)] one row per average energy in ``grid``: the points within ``trunc * I`` of it, weighted
    ``dx / ((x - E)^2 + I^2)`` and normalised to sum 1. ``x`` sorted."""
    rows = []
    for E, w in zip(grid, I(grid)):
        lo, hi = np.searchsorted(x, [E - trunc * w, E + trunc * w])
        idx = np.arange(lo, hi)
        wt = dx[idx] / ((x[idx] - E) ** 2 + w * w)
        rows.append((idx, wt / wt.sum() if wt.sum() > 0 else wt))
    return rows


def apply_rows(rows, v) -> np.ndarray:
    """The rows applied to values at the points (NaN for a row with fewer than 2 points)."""
    v = np.asarray(v, float)
    return np.array([np.dot(w, v[idx]) if idx.size >= 2 else np.nan for idx, w in rows])


def apply_err(rows, e) -> np.ndarray:
    """Uncorrelated errors propagated through the rows."""
    e = np.asarray(e, float)
    return np.array([np.sqrt(np.dot(w ** 2, e[idx] ** 2)) if idx.size >= 2 else np.nan for idx, w in rows])


def row_covariance(rows, e, n: int | None = None) -> np.ndarray:
    """Covariance of the averages from uncorrelated point errors: sum_i w_ji w_ki e_i^2."""
    e = np.asarray(e, float)
    W = np.zeros((len(rows), e.size if n is None else n))
    for j, (idx, w) in enumerate(rows):
        W[j, idx] = w
    return (W * e ** 2) @ W.T


def trimmed_grid(lo: float, hi: float, I, step: float = STEP, trunc: float = TRUNC) -> np.ndarray:
    """Energies spaced ``step * I(E)`` whose +-trunc*I window lies inside [lo, hi] (no one-sided averages). ``lo``
    must be > 0 (the grid grows multiplicatively from it)."""
    if not lo > 0:
        raise ValueError(f"trimmed_grid: lo = {lo!r} must be > 0")
    E = lo
    for _ in range(100000):
        if E - trunc * float(I(np.array([E]))[0]) >= lo:
            break
        E *= 1.002
    out = []
    while E + trunc * float(I(np.array([E]))[0]) <= hi:
        out.append(E)
        E += step * float(I(np.array([E]))[0])
    return np.array(out)


@dataclass
class Averages:
    E: np.ndarray       #: average energies (MeV)
    A: np.ndarray       #: data averages
    sA: np.ndarray      #: their statistical (propagated) errors
    M: np.ndarray       #: model averages with the same rows (NaN without a model)
    n: np.ndarray       #: points in each row
    rows: list          #: (indices, weights) per average


def averages(x, y, e, I, model=None, grid=None, edges=None) -> Averages:
    """Averages of one data set (x sorted ascending). ``model``: values at x (array) or a callable of x; ``grid``:
    the average energies (default ``trimmed_grid`` over the set); ``edges``: energies no average crosses (the set is
    split there, a piece holding lo <= x < edge, and each piece of at least 2 points averaged on its own grid; not
    with ``grid``)."""
    x, y, e = (np.asarray(a, float) for a in (x, y, e))
    if edges is not None:
        if grid is not None:
            raise ValueError("averages: edges and grid exclude each other")
        Kx = None if model is None else (model(x) if callable(model) else np.asarray(model, float))
        cuts = np.searchsorted(x, sorted(v for v in edges if x[0] < v <= x[-1]), side="left")
        bounds = [(a, b) for a, b in zip([0, *cuts], [*cuts, x.size]) if b - a >= 2]
        parts = [(a, averages(x[a:b], y[a:b], e[a:b], I, None if Kx is None else Kx[a:b])) for a, b in bounds]
        if not parts:
            z = np.array([])
            return Averages(z, z, z, z, np.array([], int), [])
        return Averages(*(np.concatenate([getattr(p, f) for _, p in parts]) for f in ("E", "A", "sA", "M", "n")),
                        [(idx + a, w) for a, p in parts for idx, w in p.rows])
    dx = half_spacing(x)
    if grid is None:
        grid = trimmed_grid(x[0], x[-1], I)
    grid = np.asarray(grid, float)
    if grid.size == 0:
        z = np.array([])
        return Averages(grid, z, z, z, np.array([], int), [])
    rows = kernel_rows(x, dx, grid, I)
    Kx = None if model is None else (model(x) if callable(model) else np.asarray(model, float))
    M = np.full(grid.shape, np.nan) if Kx is None else apply_rows(rows, Kx)
    n = np.array([idx.size for idx, _ in rows])
    return Averages(grid, apply_rows(rows, y), apply_err(rows, e), M, n, rows)


# --------------------------------------------------------------------------------------------------------------------
# fluctuation estimate
# --------------------------------------------------------------------------------------------------------------------

def loo_reference(x, y, e, Kx, grid, I, M, rows, trunc: float = TRUNC):
    """(R, relative error of S, rho) per average: R_j = M_j S_j, S_j the interval-weighted Lorentz average of y / K
    with I_ref = max(0.5 E, 4 I) over the points outside A_j's own window; rho_j = sum w'^2 / sum w^2 (the reference's
    share of white per-point fluctuation). The reference must be two-sided: at least 2 points on each side whose
    energies span at least ``MIN_REF_SPAN * I(E_j)`` on that side; otherwise (an average at a set's edge, where a few
    points at the very end of the data would stand for one side) R is NaN and the average is left out of the
    fluctuation estimate. The averages themselves do not depend on this."""
    x, y, e, Kx = (np.asarray(a, float) for a in (x, y, e, Kx))
    dx = half_spacing(x)
    q, qe = y / Kx, e / Kx
    S, sS, rho = (np.full(grid.shape, np.nan) for _ in range(3))
    for j, E in enumerate(grid):
        w0 = float(I(np.array([E]))[0])
        Ir = max(0.5 * E, 4 * w0)
        lo, hi = np.searchsorted(x, [E - trunc * Ir, E + trunc * Ir])
        idx = np.arange(lo, hi)
        idx = idx[np.abs(x[idx] - E) > trunc * w0]
        lo_x, hi_x = x[idx][x[idx] < E], x[idx][x[idx] > E]
        if idx.size < 5 or lo_x.size < 2 or hi_x.size < 2 or np.ptp(lo_x) < MIN_REF_SPAN * w0 \
                or np.ptp(hi_x) < MIN_REF_SPAN * w0:
            continue
        wt = dx[idx] / ((x[idx] - E) ** 2 + Ir * Ir)
        wt = wt / wt.sum()
        S[j] = np.dot(wt, q[idx])
        sS[j] = np.sqrt(np.dot(wt ** 2, qe[idx] ** 2)) / S[j]
        rho[j] = (wt ** 2).sum() / (rows[j][1] ** 2).sum()
    return M * S, sS, rho


def fluct_set(x, y, e, I, model, edges=None) -> dict:
    """Residuals of one set's averages about the leave-one-out reference: dict(E, r, s, rho, A, M) (finite only);
    ``edges``: as for ``averages``."""
    x, y, e = (np.asarray(a, float) for a in (x, y, e))
    Kx = model(x) if callable(model) else np.asarray(model, float)
    av = averages(x, y, e, I, Kx, edges=edges)
    if av.E.size == 0:
        return dict(E=[], r=[], s=[], rho=[])
    R, sS, rho = loo_reference(x, y, e, Kx, av.E, I, av.M, av.rows)
    ok = np.isfinite(av.A) & np.isfinite(R) & (R > 0)
    s_tot = np.sqrt((av.sA / R) ** 2 + sS ** 2)
    return dict(E=av.E[ok].tolist(), r=(av.A[ok] / R[ok] - 1).tolist(), s=s_tot[ok].tolist(), rho=rho[ok].tolist(),
                A=av.A[ok].tolist(), M=av.M[ok].tolist())


def bins(E, r, s, rho=None, edges=EDGES) -> list[dict]:
    """Per factor-2 bin: fluct^2 = (<r^2> - <s^2>) / <1 + rho> (exact for white per-point fluctuation), its sd (delta
    method), the number of averages and the rms statistical error."""
    E, r, s = map(np.asarray, (E, r, s))
    rho = np.zeros_like(E) if rho is None or len(rho) == 0 else np.asarray(rho)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (E >= lo) & (E < hi)
        nb = int(m.sum())
        if nb < 2:
            out.append(dict(e_lo=lo, e_hi=hi, n=nb, fluct=np.nan, sd=np.nan, stat=np.nan))
            continue
        r2, s2 = r[m] ** 2, s[m] ** 2
        c = 1.0 + rho[m].mean()
        f2 = (r2.mean() - s2.mean()) / c
        sd_f2 = r2.std(ddof=1) / np.sqrt(nb) / c
        fl = np.sqrt(max(f2, 0.0))
        sd = sd_f2 / (2 * fl) if fl > 0 else np.sqrt(sd_f2)
        out.append(dict(e_lo=lo, e_hi=hi, n=nb, fluct=float(fl), sd=float(sd), stat=float(np.sqrt(s2.mean()))))
    return out


def smooth_law(binned: list[dict]) -> dict | None:
    """fluct^2(E) = a E^-b + c^2 fitted to the bins with >= 2 averages at <= 20 MeV (None if fewer than 3 bins or the
    fit fails)."""
    from scipy.optimize import curve_fit

    b = [x for x in binned if x["n"] >= 2 and np.isfinite(x["fluct"]) and np.sqrt(x["e_lo"] * x["e_hi"]) <= 20]
    if len(b) < 3:
        return None
    E = np.array([np.sqrt(x["e_lo"] * x["e_hi"]) for x in b])
    f2 = np.array([x["fluct"] ** 2 for x in b])
    sd = np.array([max(2 * x["fluct"] * x["sd"], 1e-5) if np.isfinite(x["sd"]) else 1e-3 for x in b])

    def law(E, la, bexp, lc):
        return np.exp(la) * E ** (-bexp) + np.exp(lc)

    try:
        p, _ = curve_fit(law, E, f2, p0=[np.log(max(f2.max(), 1e-4)), 0.5, np.log(1e-4)], sigma=sd,
                         bounds=([-30, 0, -30], [5, 4, 0]), maxfev=20000)
    except Exception:
        return None
    return dict(a=float(np.exp(p[0])), b=float(p[1]), c=float(np.sqrt(np.exp(p[2]))))


def law_value(L: dict, E) -> np.ndarray:
    return np.sqrt(L["a"] * np.asarray(E, float) ** (-L["b"]) + L["c"] ** 2)


def envelope(binned: list[dict], law: dict | None, E) -> np.ndarray:
    """The conservative fluctuation at energies E: max(law, binned + 1 sd of the bin containing E); either alone where
    the other is missing; NaN where neither exists."""
    E = np.atleast_1d(np.asarray(E, float))
    out = np.full(E.shape, np.nan)
    for j, Ej in enumerate(E):
        vals = []
        for b in binned:
            if b["e_lo"] <= Ej < b["e_hi"] and np.isfinite(b["fluct"]):
                vals.append(b["fluct"] + (b["sd"] if np.isfinite(b["sd"]) else 0.0))
        if law is not None:
            vals.append(float(law_value(law, Ej)))
        if vals:
            out[j] = max(vals)
    return out


# --------------------------------------------------------------------------------------------------------------------
# D(E): mean spacing of the compound resonances (levels.py of the diagnostic)
# --------------------------------------------------------------------------------------------------------------------

MN_EXCESS = 8.0713181  # MeV


def talys_structure() -> Path:
    """TALYS's structure/ data (masses, levels, level densities) for D(E): ``$NN_TALYS_DIR/structure``, else
    ``external/talys/structure``. Raises FileNotFoundError when neither is there, so a missing TALYS tree is never
    mistaken for "no D(E)" (the averages would silently fall back to I = 0.05 E)."""
    base = Path(os.environ.get("NN_TALYS_DIR", REPO / "external" / "talys")) / "structure"
    if not (base / "masses").is_dir():
        raise FileNotFoundError(f"TALYS structure data not found at {base}: set NN_TALYS_DIR to a TALYS tree "
                                "(or check out the external/talys submodule); D(E) needs it")
    return base


def _sym(Z: int) -> str:
    from periodictable import elements

    return elements[Z].symbol


@lru_cache(None)
def d0_table(path: str | None = None) -> dict:
    """{(Z, A): (D0, dD0)} in MeV from external/resonance_limits.csv (RIPL-3)."""
    out = {}
    with open(path or REPO / "external" / "resonance_limits.csv") as fh:
        rows = [r for r in fh if not r.startswith("#")]
    for r in csv.DictReader(rows):
        if r["D0_eV"]:
            out[(int(r["Z"]), int(r["A"]))] = (float(r["D0_eV"]) * 1e-6, float(r["dD0_eV"] or "nan") * 1e-6)
    return out


@lru_cache(None)
def mass_excess(Z: int, A: int, talys: str | None = None) -> float:
    base = Path(talys) if talys else talys_structure()
    for line in open(base / "masses" / "ame2020" / f"{_sym(Z)}.mass"):
        p = line.split()
        if int(p[0]) == Z and int(p[1]) == A:
            return float(p[3])
    raise KeyError((Z, A))


def sn(Z: int, A: int, talys: str | None = None) -> float:
    """Neutron separation energy of the compound nucleus (Z, A+1)."""
    return mass_excess(Z, A, talys) + MN_EXCESS - mass_excess(Z, A + 1, talys)


@lru_cache(None)
def gs_spin(Z: int, A: int, talys: str | None = None):
    base = Path(talys) if talys else talys_structure()
    S = _sym(Z)
    lines = open(base / "levels" / "final" / f"{S}.lev").read().splitlines()
    for i, line in enumerate(lines):
        p = line.split()
        if len(p) >= 4 and p[0] == str(Z) and p[1] == str(A) and line.rstrip().endswith(f"{S}{A:03d}"):
            q = lines[i + 1].split()
            return float(q[2]), int(q[3])
    raise KeyError((Z, A))


@lru_cache(None)
def hfb_table(Z: int, Ac: int, talys: str | None = None):
    """(U, T, Js, rho_pos[J], rho_neg[J]) of the compound nucleus (Z, Ac) from TALYS hilaireD1M."""
    base = Path(talys) if talys else talys_structure()
    txt = open(base / "density" / "ground" / "hilaireD1M" / f"{_sym(Z)}.tab").read().splitlines()
    blocks = {}
    i = 0
    while i < len(txt):
        m = re.search(r"Z=\s*(\d+) A=\s*(\d+): (Positive|Negative)-[Pp]arity", txt[i])
        if m and int(m.group(1)) == Z and int(m.group(2)) == Ac:
            par = m.group(3)
            j = i + 1
            while not txt[j].lstrip().startswith("U[MeV]"):
                j += 1
            head = txt[j].split()
            Js = [int(h[2:].split("/")[0]) / 2 if "/" in h else float(h[2:]) for h in head[5:]]
            rows = []
            j += 1
            while j < len(txt):
                p = txt[j].split()
                try:
                    rows.append([float(v) for v in p])
                except ValueError:
                    break
                if not p:
                    break
                j += 1
            blocks[par] = (np.array([r for r in rows if r]), Js)
            i = j
        i += 1
    pos, Js = blocks["Positive"]
    neg, _ = blocks["Negative"]
    return pos[:, 0], pos[:, 1], np.array(Js), pos[:, 5:], neg[:, 5:]


def spin_dist(J, sig2):
    return (2 * J + 1) / (2 * sig2) * np.exp(-(J + 0.5) ** 2 / (2 * sig2))


class Spacing:
    """D(E) of the compound resonances a neutron of energy E excites on (Z, A); a model, uncertain by x2-3 (REPORT.md,
    section D(E)): rho(U) from integrating 1/T(U) of the TALYS HFB-D1M tables, normalised to RIPL-3 D0 (else the HFB
    absolute density), rigid-body spin cut-off, parities equiprobable, each J pi weighted by its KD03 transmission
    relative to the p = 4 norm over all J pi. ``E`` grid (MeV) and ``T_lj`` (NE, l, 2) [j = l+1/2, l-1/2] on it."""

    def __init__(self, Z, A, E, T_lj, talys: str | None = None, d0: dict | None = None):
        self.Z, self.A = Z, A
        self.Sn = sn(Z, A, talys)
        self.I, self.pi = gs_spin(Z, A, talys)
        U, Tcol, Js, rp, rn = hfb_table(Z, A + 1, talys)
        good = Tcol > 0
        self.U, self.T = U[good], Tcol[good]
        Ac = A + 1
        self.sig2 = lambda T: 0.0146 * Ac ** (5 / 3) * T
        Is = self.I
        Jsw = sorted({abs(Is - 0.5), Is + 0.5} - ({-0.5} if Is == 0 else set()))
        Jsw = [J for J in Jsw if J >= 0 and not (Is == 0 and J != 0.5)]
        self.Jsw = Jsw
        Tsn = np.interp(self.Sn, self.U, self.T)
        P = sum(spin_dist(J, self.sig2(Tsn)) for J in Jsw)
        d0v = (d0 if d0 is not None else d0_table()).get((Z, A))
        if d0v is not None:
            self.D0, self.dD0, self.src = d0v[0], d0v[1], "RIPL-3 D0"
        else:  # HFB absolute density of the s-wave states at S_n, geometric mean over S_n +- 1 MeV
            tab = rp if self.pi > 0 else rn
            m = (U >= self.Sn - 1) & (U <= self.Sn + 1)
            cols = [int(np.argmin(np.abs(Js - J))) for J in Jsw]
            vals = tab[m][:, cols].sum(axis=1)
            vals = vals[vals > 0]
            rs = float(np.exp(np.mean(np.log(vals)))) if vals.size else np.nan
            self.D0, self.dD0, self.src = 1.0 / rs, np.nan, "HFB-D1M absolute (no D0)"
        rho_sn = 2.0 / (self.D0 * P)
        self.rho_sn = rho_sn
        self.E = np.asarray(E, float)
        Ug = self.Sn + self.E
        uu = np.linspace(self.Sn, Ug.max(), 4000)
        inv = 1.0 / np.interp(uu, self.U, self.T)
        cum = np.concatenate([[0], np.cumsum(0.5 * (inv[1:] + inv[:-1]) * np.diff(uu))])
        lnr = np.log(rho_sn) + np.interp(Ug, uu, cum)
        Tg = np.interp(Ug, self.U, self.T)
        NE, L1, _ = T_lj.shape
        Jmax = self.I + L1 + 1
        Jvals = np.arange(0.5, Jmax, 1.0) if (2 * self.I) % 2 == 0 else np.arange(0.0, Jmax, 1.0)
        TJ = {+1: np.zeros((NE, Jvals.size)), -1: np.zeros((NE, Jvals.size))}
        for l in range(L1):
            par = self.pi * (-1) ** l
            for k, j in enumerate((l + 0.5, l - 0.5)):
                if j < 0:
                    continue
                t = T_lj[:, l, k]
                lo, hi = abs(self.I - j), self.I + j
                for iJ, J in enumerate(Jvals):
                    if lo - 1e-9 <= J <= hi + 1e-9:
                        TJ[par][:, iJ] += t
        Tall = np.concatenate([TJ[+1], TJ[-1]], axis=1)
        Tmax = (Tall ** 4).sum(axis=1) ** 0.25
        PJ = spin_dist(Jvals[None, :], self.sig2(Tg)[:, None])
        tau_p = np.minimum(1.0, TJ[+1] / Tmax[:, None])
        tau_n = np.minimum(1.0, TJ[-1] / Tmax[:, None])
        rho_eff = 0.5 * np.exp(lnr) * (PJ * (tau_p + tau_n)).sum(axis=1)
        self.D = 1.0 / rho_eff
        self.Ds = 1.0 / (0.5 * np.exp(lnr) * sum(spin_dist(J, self.sig2(Tg)) for J in Jsw))
        self.Tsn = Tsn
        if not np.all(np.isfinite(self.D)):   # analysis.spacing: no usable density, floor off
            self.D = np.where(np.isfinite(self.D), self.D, 1e-12)
            self.src += "; no usable density, floor off"

    def __call__(self, E):
        return np.exp(np.interp(np.log(E), np.log(self.E), np.log(self.D)))


def d_mix(weights, spacing_of) -> np.ndarray:
    """D of a mixed sample on the common grid: sum_i w_i^2 D_i (``weights`` [(A, Z, w)], ``spacing_of(Z, A)`` ->
    Spacing)."""
    return sum(f * f * spacing_of(z, a).D for a, z, f in weights)
