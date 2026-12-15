"""Data-driven error floors and consistency of the data sets of one sector (a review aid; nothing here changes data).

Every comparison is made on r = data / KD03 at the point's own energy: KD03 (``review.kd03``) only interpolates, so
that sets at nearby energies can be compared; the consensus comes from the data. The integral sectors (σ_tot, σ_R):

1. **Inputs** (``load_sets``): the used records (status use) of each target file; per point the uncorrelated error
   before the floor (``chain.pre_floor_errors``), the set's reported normalisation and its source (the ``Norm`` step's
   reason), its error role. Only the used range: outside W_int and inside the default-use range; the window-band
   points are kept apart (``band``).
2. **Grid** (``target_grid``, ``set_averages``): one grid per target spaced 2I(E) (``averaging.width`` with D(E) of
   the target), the B2 kernel; a set gives an average r̄_k(E_j) = A_j / M_j (data and KD03 averaged with the same
   row, ``averaging.averages``) with error s = sA / M only where E_j ± 3I lies inside one piece of its used data.
   Statistics use every second node (``thin``): neighbouring nodes share points, every second one shares only the
   kernel tails (``thin_correlation``).
3. **Consistency per cell** (``cell_chi2``, ``tau``): a cell is a target × factor-2 energy bin; χ² of the sets'
   log r̄ about one free mean per node, with the reported uncorrelated errors, and again with each set's reported
   normalisation as a fully correlated term across its nodes in the cell; p-value with n − J degrees of freedom; τ the
   extra relative spread (Paule-Mandel) that makes χ² equal its degrees of freedom.
4. **Hierarchical fit** (``fit``): log r̄_kj = m_j + n_k + d_kj + ε_kj, m_j free per node, n_k ~ N(0, σ_ν²) one per
   set (the normalisation scatter), d_kj ~ N(0, σ_δ,b²) independent per node with one σ_δ per factor-2 bin, ε the
   reported uncorrelated error; restricted maximum likelihood (m integrated with a flat prior), profile-likelihood
   intervals. n_k has mean zero: an offset common to every set of a target goes into m (a KD03 mismatch), not into the
   sets' n_k.
5. **Residuals, drift, outliers** (``loo``, ``drift``, ``cell_outliers``, ``point_outliers``): leave-one-out
   consensus of the other sets per node; per set a slope in log E and the lag-1 autocorrelation of its residuals;
   set level |n̂_k| / σ_ν > 3, cell level |z| > 3, point level |z| > 4.

Logs: r̄ and its error enter as log r̄ and s / r̄ (a relative error), so every σ is relative.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

from .. import averaging as AV

#: factor-2 energy bins (MeV): the fluctuation estimate's, extended to 328 MeV
EDGES = 0.01 * 2.0 ** np.arange(0, 16)
#: integral sectors: projectile for KD03
INTEGRAL = {"neutron_total": "neutron", "proton_reaction": "proton"}
#: thresholds
P_FLAG = 0.01
Z_SET = 3.0
Z_CELL = 3.0
Z_POINT = 4.0
Z_DRIFT = 3.0
Z_GROSS = 5.0       #: a set x bin cell this far from the others is set apart from the fit (and listed)
#: σ bounds of the fit (relative)
SIG_MIN, SIG_MAX = 1e-4, 1.0


def ebin(E) -> np.ndarray:
    """Index of the factor-2 bin of each energy (``EDGES``)."""
    return np.searchsorted(EDGES, np.asarray(E, float), side="right") - 1


def bin_label(b: int) -> str:
    return f"{EDGES[b]:.3g}–{EDGES[b + 1]:.3g}"


# --------------------------------------------------------------------------------------------------------------------
# inputs
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class SetData:
    """One used data set of a target (a record), its points in the sector's KD03 range."""
    target: str             #: file stem
    key: str                #: set key (subentry, pointer, run)
    label: str              #: "subentry author year"
    rec: dict
    x: np.ndarray
    y: np.ndarray
    e: np.ndarray           #: uncorrelated error before the floor
    K: np.ndarray           #: KD03 at x for the set's composition
    used: np.ndarray        #: in the used range (outside W_int, in the default-use range, not in a band)
    band: np.ndarray        #: in a window band
    edges: list             #: energies no average crosses
    norm: float             #: reported normalisation (fraction)
    norm_kind: str          #: "default", "EXFOR column", "EXFOR text", "paper"
    norm_text: str
    role: str               #: "stat", "total" or "other"
    other_sys: str          #: the other stated systematic components
    smooth_min: float = 0.0  #: regions.smooth_min_MeV: below it the system shows resonance structure


def norm_kind(text: str) -> str:
    t = text.lower()
    if t.startswith("default"):
        return "default"
    if "constant column" in t:
        return "EXFOR column"
    if "exfor err-analys" in t or "exfor data-err" in t or "exfor err-" in t:
        return "EXFOR text"
    return "paper" if t.startswith("author") else ("other" if t else "none")


def role_of(rec: dict) -> str:
    roles = set((rec.get("error_roles") or {}).values())
    return "total" if "total" in roles else ("stat" if "stat" in roles else "other")


def _other_sys(rec: dict) -> str:
    out = []
    for c in rec.get("normalization_components") or []:
        if c.get("kind") == "scale":
            continue
        f = c.get("fraction")
        out.append(f"{c.get('kind')} {100 * f:.1f} %: {c.get('reason', '')}" if f else f"{c.get('kind')}: "
                   f"{c.get('reason', '')}")
    return "; ".join(out)


def load_sets(data_dir, corpus: str, sector: str, compute: bool = True, warn=print) -> list[SetData]:
    """The used sets of every target file of a corpus's integral sector, with KD03 at their points (cache, or jitr if
    ``compute``). Points above KD03's grid are dropped (no extrapolation)."""
    from pathlib import Path

    from .. import chain as C
    from . import band as B
    from . import common as R
    from . import kd03
    from . import plots as P

    proj = INTEGRAL[sector]
    emax = float((kd03.E_TOTAL if proj == "neutron" else kd03.E_REACTION).max())
    out = []
    for f in sorted((Path(data_dir) / corpus / sector).glob("*.json"), key=lambda p: R.stem_order(p.stem)):
        for rec in R.load(f):
            if R.status(rec) != "use":
                continue
            x, y = (np.asarray(rec["data"][k], float) for k in ("x", "y"))
            e = np.asarray(C.pre_floor_errors(rec), float)
            ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(e) & (x > 0) & (y > 0) & (e > 0) & (x <= emax)
            o = np.argsort(x[ok], kind="stable")
            x, y, e = x[ok][o], y[ok][o], e[ok][o]
            if not x.size:
                continue
            try:
                ws = P._weights(rec)
            except Exception as exc:  # noqa: BLE001
                warn(f"{R.set_label(rec)}: composition unknown ({exc}); left out")
                continue
            kd = kd03.integral_mixture(proj, ws, compute=compute)
            if kd is None:
                warn(f"{R.set_label(rec)}: no KD03; left out")
                continue
            K = np.exp(np.interp(np.log(x), np.log(kd[0]), np.log(kd[1])))
            win = (rec.get("regions") or {}).get("windows") or {}
            lo, hi = (rec.get("selection") or {}).get("default_use_e_range_MeV") or (None, None)
            lo = 0.0 if lo is None else float(lo)
            hi = np.inf if hi is None else float(hi)
            band = P.in_bands(x, [tuple(b) for b in win.get("int_check") or []]) | P.in_bands(x, B.ranges(rec))
            used = ~P.in_bands(x, [tuple(b) for b in win.get("int") or []]) & ~band & (x >= lo) & (x <= hi)
            edges = sorted(set(R.window_edges(rec)) | {v for v in (lo, hi) if 0 < v < np.inf})
            text = C.norm_source(rec)
            out.append(SetData(f.stem, R.set_key(rec), R.set_label(rec), rec, x, y, e, K, used, band, edges,
                               float(rec["data"].get("systematic_normalization_error") or 0.0), norm_kind(text), text,
                               role_of(rec), _other_sys(rec),
                               float((rec.get("regions") or {}).get("smooth_min_MeV") or 0.0)))
    return out


def target_width(stem: str, compute: bool = True):
    """(I(E), note) of a target: max(0.05E, 5 D(E)) for the stem's isotope or natural mixture (``plots.width_for``)."""
    from . import common as R
    from . import plots as P

    A, Z = R.stem_AZ(stem)
    return P.width_for(P._natural_weights(A, Z), compute)


# --------------------------------------------------------------------------------------------------------------------
# grid and averages
# --------------------------------------------------------------------------------------------------------------------

def target_grid(lo: float, hi: float, I, step: float = AV.STEP) -> np.ndarray:
    """Nodes from ``lo`` spaced ``step * I(E)`` up to ``hi`` (one grid per target; a set uses the nodes whose window
    lies inside its data)."""
    out, E = [], float(lo)
    while E <= hi:
        out.append(E)
        E += step * float(I(np.array([E]))[0])
    return np.array(out)


def pieces(x, used, edges) -> list[np.ndarray]:
    """Index arrays of the used points between edges (a piece holds lo <= x < edge), each with at least 2 points."""
    idx = np.flatnonzero(used)
    if idx.size < 2:
        return []
    cut = np.searchsorted(np.asarray(edges, float), x[idx], side="right")
    out = []
    for c in np.unique(cut):
        p = idx[cut == c]
        if p.size >= 2:
            out.append(p)
    return out


@dataclass
class SetAverages:
    node: np.ndarray        #: node index on the target grid
    E: np.ndarray
    r: np.ndarray           #: r̄ = A / M
    s: np.ndarray           #: relative error sA / A
    neff: np.ndarray        #: 1 / sum w^2 of the row
    A: np.ndarray
    M: np.ndarray
    rows: list              #: (point indices into the set, weights)


def set_averages(x, y, e, K, used, edges, grid, I) -> SetAverages:
    """The set's averages at the grid nodes whose ±3I window lies inside one piece of its used data
    (``averaging.averages`` on that piece with those nodes)."""
    nodes, Es, A_, M_, sA_, ne, rows = [], [], [], [], [], [], []
    for p in pieces(x, used, edges):
        a, b = x[p[0]], x[p[-1]]
        w = AV.TRUNC * I(grid)
        j = np.flatnonzero((grid - w >= a) & (grid + w <= b))
        if not j.size:
            continue
        av = AV.averages(x[p], y[p], e[p], I, model=K[p], grid=grid[j])
        ok = np.isfinite(av.A) & (av.n >= 2)
        for jj, k in zip(j, range(j.size)):
            if not ok[k]:
                continue
            idx, wt = av.rows[k]
            nodes.append(jj)
            Es.append(grid[jj])
            A_.append(av.A[k])
            M_.append(av.M[k])
            sA_.append(av.sA[k])
            ne.append(1.0 / float(np.sum(wt ** 2)))
            rows.append((p[idx], wt))
    A_, M_, sA_ = map(np.asarray, (A_, M_, sA_))
    return SetAverages(np.asarray(nodes, int), np.asarray(Es), A_ / M_ if A_.size else A_,
                       sA_ / A_ if A_.size else A_, np.asarray(ne), A_, M_, rows)


def thin_correlation(I, E: float = 10.0, n: int = 4001) -> tuple[float, float]:
    """Correlation of the averages at neighbouring nodes and at every second node, for evenly spaced points with equal
    errors at energy E (the kernel's overlap)."""
    w = float(I(np.array([E]))[0])
    x = np.linspace(E - 8 * w, E + 8 * w, n)
    grid = E + AV.STEP * w * np.array([-1.0, 0.0, 1.0])
    rows = AV.kernel_rows(x, AV.half_spacing(x), grid, lambda g: np.full(np.shape(g), w))
    C = AV.row_covariance(rows, np.ones_like(x))
    d = np.sqrt(np.diag(C))
    return float(C[0, 1] / d[0] / d[1]), float(C[0, 2] / d[0] / d[2])


# --------------------------------------------------------------------------------------------------------------------
# observations (the table every statistic works on)
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Obs:
    """One average per row: target (int), node (global int, unique per target and node), E, set (int), y = log r̄,
    s (relative), thin (every second node), neff."""
    target: np.ndarray
    node: np.ndarray
    E: np.ndarray
    set: np.ndarray
    y: np.ndarray
    s: np.ndarray
    thin: np.ndarray
    neff: np.ndarray
    fit: np.ndarray | None = None     #: enters the fit and the consensus (False: a gross outlier cell, set apart)

    def __post_init__(self):
        if self.fit is None:
            self.fit = np.ones(self.y.shape, bool)

    def take(self, m) -> "Obs":
        return Obs(*(getattr(self, f)[m] for f in ("target", "node", "E", "set", "y", "s", "thin", "neff", "fit")))

    @property
    def n(self) -> int:
        return self.y.size


def multi(o: Obs) -> np.ndarray:
    """Mask of the observations at nodes with at least 2 sets."""
    _, inv, cnt = np.unique(o.node, return_inverse=True, return_counts=True)
    return cnt[inv] >= 2


# --------------------------------------------------------------------------------------------------------------------
# χ², p, τ per cell
# --------------------------------------------------------------------------------------------------------------------

def gls_chi2(y, s, node, set_, eta=None, tau=0.0) -> tuple[float, int]:
    """χ² of y about one free mean per node and its degrees of freedom (n - nodes); errors s (+ tau in quadrature)
    and, with ``eta`` (per observation: its set's normalisation), a fully correlated term eta per set."""
    y, s = np.asarray(y, float), np.asarray(s, float)
    _, nod = np.unique(node, return_inverse=True)
    C = np.diag(s ** 2 + tau ** 2)
    if eta is not None:
        same = np.equal.outer(set_, set_)
        C = C + same * np.outer(eta, eta)
    X = np.zeros((y.size, nod.max() + 1))
    X[np.arange(y.size), nod] = 1
    Ci = np.linalg.inv(C)
    m = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ y)
    r = y - X @ m
    return float(r @ Ci @ r), int(y.size - X.shape[1])


def tau(y, s, node, set_, eta=None) -> float:
    """Paule-Mandel extra spread: χ²(τ) = dof (0 if χ² is already below it)."""
    from scipy.optimize import brentq

    c0, dof = gls_chi2(y, s, node, set_, eta)
    if dof <= 0 or c0 <= dof:
        return 0.0
    f = lambda t: gls_chi2(y, s, node, set_, eta, t)[0] - dof  # noqa: E731
    hi = 0.01
    while f(hi) > 0 and hi < 10:
        hi *= 2
    return float(brentq(f, 0.0, hi, xtol=1e-6))


@dataclass
class Cell:
    target: int
    bin: int
    nsets: int
    nnodes: int
    dof: int
    chi2: float
    p: float
    chi2_norm: float
    p_norm: float
    tau: float
    tau_norm: float


def cells(o: Obs, norm_of_set) -> list[Cell]:
    """Per target × factor-2 bin with at least one node holding 2 or more sets: χ², p and τ on the thinned nodes,
    without and with the reported normalisations (``norm_of_set``: array by set index)."""
    from scipy.stats import chi2 as CHI2

    o = o.take(o.thin)
    o = o.take(multi(o))
    out = []
    b = ebin(o.E)
    for t in np.unique(o.target):
        for bb in np.unique(b[o.target == t]):
            m = (o.target == t) & (b == bb)
            q = o.take(m)
            eta = np.asarray(norm_of_set)[q.set]
            c, dof = gls_chi2(q.y, q.s, q.node, q.set)
            cn, _ = gls_chi2(q.y, q.s, q.node, q.set, eta)
            out.append(Cell(int(t), int(bb), len(set(q.set)), len(set(q.node)), dof, c, float(CHI2.sf(c, dof)), cn,
                            float(CHI2.sf(cn, dof)), tau(q.y, q.s, q.node, q.set),
                            tau(q.y, q.s, q.node, q.set, eta)))
    return out


# --------------------------------------------------------------------------------------------------------------------
# the hierarchical fit
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Fit:
    bins: np.ndarray            #: the factor-2 bins with a σ_δ
    sig_nu: float
    sig_delta: np.ndarray       #: per bin
    ci_nu: tuple                #: 68 % profile interval
    ci_delta: list
    ci95_nu: tuple
    ci95_delta: list
    sets: np.ndarray            #: set indices in the fit
    nu: np.ndarray              #: n̂_k (log; ≈ relative) of those sets
    nu_err: np.ndarray
    nodes: np.ndarray           #: node ids in the fit
    m: np.ndarray               #: m̂ per node
    m_err: np.ndarray
    nobs: int
    nll: float
    nobs_bin: np.ndarray = field(default_factory=lambda: np.array([]))

    def nu_of(self, k: int):
        """(n̂, error) of set k, or None if it is not in the fit."""
        i = np.flatnonzero(self.sets == k)
        return None if not i.size else (float(self.nu[i[0]]), float(self.nu_err[i[0]]))

    def delta_of(self, E) -> np.ndarray:
        """σ_δ at energies E (its bin's value; the nearest fitted bin outside)."""
        b = ebin(E)
        j = np.clip(np.searchsorted(self.bins, b), 0, len(self.bins) - 1)
        jm = np.clip(j - 1, 0, len(self.bins) - 1)
        pick = np.where(np.abs(self.bins[jm] - b) < np.abs(self.bins[j] - b), jm, j)
        return self.sig_delta[pick]


class _Model:
    """-2 log L_REML(σ_ν, σ_δ,b) of the observations (the fit's design and data, fixed)."""

    def __init__(self, o: Obs):
        from scipy import sparse

        self.y, self.s2 = o.y, o.s ** 2
        self.nodes, nod = np.unique(o.node, return_inverse=True)
        self.sets, st = np.unique(o.set, return_inverse=True)
        self.bins, self.bi = np.unique(ebin(o.E), return_inverse=True)
        J, S, n = self.nodes.size, self.sets.size, o.n
        rows = np.r_[np.arange(n), np.arange(n)]
        cols = np.r_[nod, J + st]
        self.A = sparse.csr_matrix((np.ones(2 * n), (rows, cols)), shape=(n, J + S))
        self.J, self.S = J, S
        self.nod, self.st = nod, J + st

    def grad(self, p) -> tuple[float, np.ndarray]:
        """(-2 log L, its gradient in p). With a = σ_ν², θ = H⁻¹b, q_i = a_iᵀH⁻¹a_i, e_i = y_i - a_iᵀθ:
        d/da = S/a - (tr H⁻¹_nn + θ_n·θ_n)/a², d/dD_i = 1/D_i - (q_i + e_i²)/D_i²."""
        from scipy.linalg import cho_factor, cho_solve

        val, H, b = self.parts(p)
        if not np.isfinite(val):
            return val, np.zeros_like(p)
        cf = cho_factor(H)
        Hi = cho_solve(cf, np.eye(H.shape[0]))
        th = Hi @ b
        a = np.exp(2 * p[0])
        Dv = np.exp(2 * p[1:])[self.bi] + self.s2
        n_ = slice(self.J, None)
        ga = self.S / a - (np.trace(Hi[n_, n_]) + th[n_] @ th[n_]) / a ** 2
        q = Hi[self.nod, self.nod] + Hi[self.st, self.st] + 2 * Hi[self.nod, self.st]
        e = self.y - th[self.nod] - th[self.st]
        gD = 1.0 / Dv - (q + e ** 2) / Dv ** 2
        gd = np.bincount(self.bi, gD, minlength=self.bins.size) * 2 * np.exp(2 * p[1:])
        return val, np.r_[2 * a * ga, gd]

    def parts(self, p):
        """(-2 log L, H, b) at log-σ parameters p = [log σ_ν, log σ_δ per bin]."""
        from scipy import sparse
        from scipy.linalg import cho_factor, cho_solve

        sn, sd = np.exp(p[0]), np.exp(p[1:])
        Dv = sd[self.bi] ** 2 + self.s2
        Di = 1.0 / Dv
        H = (self.A.T @ sparse.diags(Di) @ self.A).toarray()
        H[self.J:, self.J:] += np.eye(self.S) / sn ** 2
        b = self.A.T @ (Di * self.y)
        try:
            cf = cho_factor(H)
        except np.linalg.LinAlgError:
            return np.inf, H, b
        logdetH = 2 * np.log(np.diag(cf[0])).sum()
        val = np.log(Dv).sum() + self.S * np.log(sn ** 2) + logdetH + (Di * self.y ** 2).sum() - b @ cho_solve(cf, b)
        return float(val), H, b

    def __call__(self, p) -> float:
        return self.parts(p)[0]


def _minimise(f, p0, fixed: dict | None = None, restart: bool = True):
    """Minimise f (a ``_Model``: value and gradient) over log-σ parameters (bounded), some held at fixed values;
    returns (p, f(p))."""
    from scipy.optimize import minimize

    fixed = fixed or {}
    free = [i for i in range(len(p0)) if i not in fixed]

    def full(q):
        p = np.array(p0, float)
        p[free] = q
        for i, v in fixed.items():
            p[i] = v
        return p

    if not free:
        p = full([])
        return p, f(p)
    lo, hi = np.log(SIG_MIN), np.log(SIG_MAX)
    best = None
    starts = [np.asarray(p0, float)[free]] + ([np.full(len(free), np.log(0.02))] if restart else [])
    for start in starts:
        def fg(q):
            v, g = f.grad(full(q))
            return v, g[free]

        r = minimize(fg, start, jac=True, method="L-BFGS-B", bounds=[(lo, hi)] * len(free))
        if best is None or r.fun < best.fun:
            best = r
    return full(best.x), float(best.fun)


def _profile(f, p, fmin, i, levels=(1.0, 3.84), step: float = 0.15):
    """[(lo, hi) per level] of parameter i: where the profile -2 log L rises by the level (σ units; lo 0 at the lower
    bound, hi inf at the upper). A walk from the optimum in steps of ``step`` in log σ, each minimisation started
    from the last; the crossings interpolated linearly in log σ."""
    lo_b, hi_b = np.log(SIG_MIN), np.log(SIG_MAX)
    top = max(levels)
    side = {}
    for edge, sgn in ((lo_b, -1), (hi_b, 1)):
        q, vs, gs = np.array(p, float), [p[i]], [0.0]
        while gs[-1] <= top and vs[-1] != edge:
            v = vs[-1] + sgn * step
            v = max(v, edge) if sgn < 0 else min(v, edge)
            q[i] = v
            q, val = _minimise(f, q, {i: v}, restart=False)
            vs.append(v)
            gs.append(val - fmin)
        side[sgn] = (np.array(vs), np.array(gs))
    out = []
    for lev in levels:
        ends = []
        for sgn, inf in ((-1, 0.0), (1, np.inf)):
            vs, gs = side[sgn]
            k = np.flatnonzero(gs > lev)
            if not k.size:
                ends.append(inf)
                continue
            k = k[0]
            t = (lev - gs[k - 1]) / (gs[k] - gs[k - 1])
            ends.append(float(np.exp(vs[k - 1] + t * (vs[k] - vs[k - 1]))))
        out.append(tuple(ends))
    return out


def fit(o: Obs, intervals: bool = True) -> Fit:
    """REML fit of σ_ν and σ_δ per factor-2 bin on the thinned observations at nodes with 2 or more sets (an
    observation alone at its node carries no information on them). Sets left with no such node drop out."""
    from scipy.linalg import cho_factor, cho_solve

    o = o.take(o.thin & o.fit)
    o = o.take(multi(o))
    M = _Model(o)
    p0 = np.full(1 + M.bins.size, np.log(0.02))
    p, fmin = _minimise(M, p0)
    _, H, b = M.parts(p)
    cf = cho_factor(H)
    th = cho_solve(cf, b)
    cov = cho_solve(cf, np.eye(H.shape[0]))
    err = np.sqrt(np.diag(cov))
    prof = [_profile(M, p, fmin, i) if intervals else [(np.nan, np.nan)] * 2 for i in range(p.size)]
    ci, ci95 = [c[0] for c in prof], [c[1] for c in prof]
    J = M.J
    return Fit(M.bins, float(np.exp(p[0])), np.exp(p[1:]), ci[0], ci[1:], ci95[0], ci95[1:], M.sets, th[J:],
               err[J:], M.nodes, th[:J], err[:J], o.n, fmin, np.bincount(M.bi, minlength=M.bins.size))


# --------------------------------------------------------------------------------------------------------------------
# leave-one-out consensus, residuals, drift, outliers
# --------------------------------------------------------------------------------------------------------------------

def _nu_all(F: Fit, nsets: int):
    """(n̂, var) for every set index: the fit's, else 0 with variance σ_ν²."""
    nu, var = np.zeros(nsets), np.full(nsets, F.sig_nu ** 2)
    nu[F.sets], var[F.sets] = F.nu, F.nu_err ** 2
    return nu, var


def loo(o: Obs, F: Fit, nsets: int):
    """Per observation: the consensus of the other sets at its node, (μ̂_-k, var), from their y - n̂_l weighted by
    1 / (s² + σ_δ² + var n̂_l); NaN where the node has no other set."""
    nu, var = _nu_all(F, nsets)
    sd2 = F.delta_of(o.E) ** 2
    v = o.s ** 2 + sd2 + var[o.set]
    w = np.where(o.fit, 1.0 / v, 0.0)
    z = o.y - nu[o.set]
    _, nod = np.unique(o.node, return_inverse=True)
    W = np.bincount(nod, w)
    WZ = np.bincount(nod, w * z)
    Wo, WZo = W[nod] - w, WZ[nod] - w * z
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = np.where(Wo > 1e-12 * W[nod], WZo / Wo, np.nan)
        vm = np.where(Wo > 1e-12 * W[nod], 1.0 / Wo, np.nan)
    return mu, vm


def residuals(o: Obs, F: Fit, nsets: int):
    """Per observation (thinned nodes): d = y - μ̂_-k (the set's deviation from the others, its own n̂ not removed)
    and its variance s² + σ_δ² + var μ̂_-k."""
    mu, vm = loo(o, F, nsets)
    return o.y - mu, o.s ** 2 + F.delta_of(o.E) ** 2 + vm


@dataclass
class Drift:
    set: int
    n: int
    slope: float            #: per factor 2 in energy (relative)
    slope_err: float
    rho: float              #: lag-1 autocorrelation of the standardised residuals about the set's mean
    z_slope: float
    z_rho: float

    @property
    def flagged(self) -> bool:
        return abs(self.z_slope) > Z_DRIFT or self.z_rho > Z_DRIFT


def drift(o: Obs, F: Fit, nsets: int, min_nodes: int = 4) -> list[Drift]:
    """Per set with at least ``min_nodes`` thinned nodes shared with other sets: weighted slope of its residuals in
    log2 E, and the lag-1 autocorrelation of its standardised residuals about their weighted mean (z = ρ √n)."""
    q = o.take(o.thin)
    d, v = residuals(q, F, nsets)
    out = []
    for k in np.unique(q.set):
        m = (q.set == k) & np.isfinite(d)
        if m.sum() < min_nodes:
            continue
        x, dd, w = np.log2(q.E[m]), d[m], 1.0 / v[m]
        o_ = np.argsort(x)
        x, dd, w = x[o_], dd[o_], w[o_]
        X = np.c_[np.ones_like(x), x - np.average(x, weights=w)]
        Cb = np.linalg.inv(X.T @ (w[:, None] * X))
        beta = Cb @ X.T @ (w * dd)
        zz = (dd - np.average(dd, weights=w)) * np.sqrt(w)
        rho = float(np.sum(zz[1:] * zz[:-1]) / np.sum(zz ** 2)) if np.sum(zz ** 2) > 0 else 0.0
        se = float(np.sqrt(Cb[1, 1]))
        out.append(Drift(int(k), int(m.sum()), float(beta[1]), se, rho, float(beta[1] / se), rho * np.sqrt(m.sum())))
    return out


@dataclass
class CellZ:
    set: int
    target: int
    bin: int
    n: int
    dev: float              #: weighted mean of d - n̂_k over the cell's nodes (relative)
    err: float
    z: float


def cell_outliers(o: Obs, F: Fit, nsets: int) -> list[CellZ]:
    """Per set × target × factor-2 bin (thinned nodes shared with other sets): the set's mean deviation from the
    others' consensus after its own n̂_k, z against the fitted σ's."""
    q = o.take(o.thin)
    d, v = residuals(q, F, nsets)
    nu, var = _nu_all(F, nsets)
    b = ebin(q.E)
    out = []
    for k, t, bb in sorted(set(zip(q.set.tolist(), q.target.tolist(), b.tolist()))):
        m = (q.set == k) & (q.target == t) & (b == bb) & np.isfinite(d)
        if not m.any():
            continue
        w = 1.0 / v[m]
        dev = float(np.sum(w * (d[m] - nu[k])) / w.sum())
        err = float(np.sqrt(1.0 / w.sum() + var[k]))
        out.append(CellZ(int(k), int(t), int(bb), int(m.sum()), dev, err, dev / err))
    return out


def point_scatter(x, r, e_rel, I, min_points: int = 10) -> np.ndarray:
    """Per point: the excess relative scatter of a set's raw points about their own local average (leave-the-point-out
    kernel average of width I): robust (MAD) variance minus the median squared error over the set's other points
    within ±3I(E) (at least ``min_points``; else over its factor-2 bin), 0 if negative or too few points. Resonance
    structure narrower than I that the averages smooth, local so that a resonance region does not borrow the
    scatter of a smooth one."""
    out = np.zeros(x.size)
    if x.size < 3:
        return out
    rows = AV.kernel_rows(x, AV.half_spacing(x), x, I)
    loc = np.full(x.size, np.nan)
    for i, (idx, w) in enumerate(rows):
        k = idx != i
        if k.sum() >= 2 and w[k].sum() > 0:
            loc[i] = np.dot(w[k], r[idx[k]]) / w[k].sum()
    q = np.log(r / loc)
    ok = np.isfinite(q)

    def excess(m):
        mad = 1.4826 * np.median(np.abs(q[m] - np.median(q[m])))
        return np.sqrt(max(mad ** 2 - np.median(e_rel[m] ** 2), 0.0))

    b = ebin(x)
    per_bin = {bb: excess((b == bb) & ok) for bb in np.unique(b) if ((b == bb) & ok).sum() >= min_points}
    lo, hi = np.searchsorted(x, x - AV.TRUNC * I(x)), np.searchsorted(x, x + AV.TRUNC * I(x), side="right")
    for i in range(x.size):
        m = np.zeros(x.size, bool)
        m[lo[i]:hi[i]] = True
        m[i] = False
        m &= ok
        out[i] = excess(m) if m.sum() >= min_points else per_bin.get(b[i], 0.0)
    return out


def consensus_at(o: Obs, F: Fit, nsets: int, target: int, k: int, E) -> tuple[np.ndarray, np.ndarray]:
    """The others' consensus (log, var) at energies E on target ``target`` for set k: the leave-k-out node values
    (every node, not thinned), linear in log E between neighbouring nodes at most 2 grid steps apart; NaN elsewhere."""
    nu, var = _nu_all(F, nsets)
    q = o.take((o.target == target) & (o.set != k) & o.fit)
    E = np.asarray(E, float)
    if not q.n:
        return np.full(E.shape, np.nan), np.full(E.shape, np.nan)
    v = q.s ** 2 + F.delta_of(q.E) ** 2 + var[q.set]
    w = 1.0 / v
    nodes, nod = np.unique(q.node, return_inverse=True)
    W = np.bincount(nod, w)
    mu = np.bincount(nod, w * (q.y - nu[q.set])) / W
    En = np.bincount(nod, q.E) / np.bincount(nod)
    o_ = np.argsort(En)
    En, mu, vm, nodes = En[o_], mu[o_], 1.0 / W[o_], nodes[o_]
    lE = np.log(E)
    j = np.searchsorted(En, E)
    out, outv = np.full(E.shape, np.nan), np.full(E.shape, np.nan)
    for i, (jj, e) in enumerate(zip(j, E)):
        if jj < En.size and abs(En[jj] - e) < 1e-12 * e:
            out[i], outv[i] = mu[jj], vm[jj]
        elif 0 < jj < En.size and nodes[jj] - nodes[jj - 1] <= 2:
            t = (lE[i] - np.log(En[jj - 1])) / (np.log(En[jj]) - np.log(En[jj - 1]))
            out[i] = (1 - t) * mu[jj - 1] + t * mu[jj]
            outv[i] = (1 - t) * vm[jj - 1] + t * vm[jj]
    return out, outv


@dataclass
class PointZ:
    set: int
    i: int                  #: point index in the set
    E: float
    dev: float              #: log r - n̂_k - consensus (relative)
    err: float
    z: float
    band: bool
    structure: bool         #: below the set's smooth_min_MeV (resonance structure region)


def point_outliers(o: Obs, F: Fit, sets: list, targets: list, I_of: dict, use_band: bool = True) -> list[PointZ]:
    """Every used (and band) raw point against the others' consensus at its energy (``consensus_at``) after the set's
    n̂_k (0 with variance σ_ν² for a set outside the fit): z with its error, σ_δ, the set's own fine-structure scatter
    (``point_scatter``) and the consensus and n̂ variances. Points with |z| > ``Z_POINT``."""
    nu, var = _nu_all(F, len(sets))
    out = []
    for k, sd in enumerate(sets):
        m = sd.used | (sd.band if use_band else False)
        if not m.any():
            continue
        x, r, er = sd.x[m], sd.y[m] / sd.K[m], sd.e[m] / sd.y[m]
        idx = np.flatnonzero(m)
        t = targets.index(sd.target)
        mu, vm = consensus_at(o, F, len(sets), t, k, x)
        fl = point_scatter(x, r, er, I_of[sd.target])
        dev = np.log(r) - nu[k] - mu
        err = np.sqrt(er ** 2 + F.delta_of(x) ** 2 + fl ** 2 + vm + var[k])
        z = dev / err
        for j in np.flatnonzero(np.abs(z) > Z_POINT):
            out.append(PointZ(k, int(idx[j]), float(x[j]), float(dev[j]), float(err[j]), float(z[j]),
                              bool(sd.band[idx[j]]), bool(x[j] < sd.smooth_min)))
    return out


# --------------------------------------------------------------------------------------------------------------------
# a sector of a corpus
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Analysis:
    corpus: str
    sector: str
    sets: list
    targets: list
    I_of: dict
    I_note: dict
    grid: dict              #: target -> node energies
    avg: list               #: SetAverages per set
    obs: Obs
    fit: Fit
    cells: list
    drift: list
    cell_z: list
    point_z: list
    rho_thin: tuple         #: correlation of neighbouring / every-second averages
    warnings: list
    gross: list = field(default_factory=list)   #: (set, target, bin) cells set apart from the fit
    resolution: list = field(default_factory=list)   #: per set: (columns, text mentions), ``review.resolution``


def build_obs(sets, targets, avg, grid) -> Obs:
    """The observation table of the sets' averages (node ids unique per target; thin = even node index)."""
    off = {t: sum(len(grid[u]) for u in targets[:i]) for i, t in enumerate(targets)}
    cols = {k: [] for k in ("target", "node", "E", "set", "y", "s", "thin", "neff")}
    for k, (sd, a) in enumerate(zip(sets, avg)):
        if not a.node.size:
            continue
        t = targets.index(sd.target)
        cols["target"].append(np.full(a.node.size, t))
        cols["node"].append(a.node + off[sd.target])
        cols["E"].append(a.E)
        cols["set"].append(np.full(a.node.size, k))
        cols["y"].append(np.log(a.r))
        cols["s"].append(a.s)
        cols["thin"].append(a.node % 2 == 0)
        cols["neff"].append(a.neff)
    return Obs(*(np.concatenate(cols[k]) if cols[k] else np.array([]) for k in cols))


def analyse(data_dir, corpus: str, sector: str, compute: bool = True, intervals: bool = True) -> Analysis:
    if sector not in INTEGRAL:
        raise NotImplementedError(f"{sector}: only the integral sectors ({', '.join(INTEGRAL)}) so far")
    warnings: list = []
    sets = load_sets(data_dir, corpus, sector, compute, warnings.append)
    I_of, I_note = {}, {}
    for t in dict.fromkeys(sd.target for sd in sets):
        I_of[t], I_note[t] = target_width(t, compute)
    from . import resolution as RES

    A = analyse_sets(sets, I_of, I_note, corpus, sector, intervals, warnings)
    A.resolution = [RES.of_set(sd) for sd in sets]
    return A


def analyse_sets(sets: list, I_of: dict, I_note: dict | None = None, corpus: str = "", sector: str = "",
                 intervals: bool = True, warnings: list | None = None) -> Analysis:
    """Every statistic of a list of ``SetData`` with the targets' widths ``I_of``."""
    targets = list(dict.fromkeys(sd.target for sd in sets))
    grid = {}
    for t in targets:
        xs = np.concatenate([sd.x[sd.used] for sd in sets if sd.target == t] or [np.array([])])
        grid[t] = target_grid(xs.min(), xs.max(), I_of[t]) if xs.size else np.array([])
    avg = [set_averages(sd.x, sd.y, sd.e, sd.K, sd.used, sd.edges, grid[sd.target], I_of[sd.target]) for sd in sets]
    o = build_obs(sets, targets, avg, grid)
    gross = []
    for _ in range(20):                       # gross outlier cells (|z| > Z_GROSS) set apart one at a time, worst first
        F = fit(o, intervals=False)
        # σ_δ capped at 3x its median over the bins: a bin that a gross outlier inflates does not mask it
        Fr = replace(F, sig_delta=np.minimum(F.sig_delta, 3 * np.median(F.sig_delta)))
        bad = [c for c in cell_outliers(o, Fr, len(sets))
               if abs(c.z) > Z_GROSS and (c.set, c.target, c.bin) not in gross]
        if not bad:
            break
        c = max(bad, key=lambda c: abs(c.z))
        o.fit &= ~((o.set == c.set) & (o.target == c.target) & (ebin(o.E) == c.bin))
        gross.append((c.set, c.target, c.bin))
    F = fit(o, intervals)
    norms = np.array([sd.norm for sd in sets])
    return Analysis(corpus, sector, sets, targets, I_of, I_note or {}, grid, avg, o, F, cells(o, norms),
                    drift(o, F, len(sets)), cell_outliers(o, F, len(sets)),
                    point_outliers(o, F, sets, targets, I_of), thin_correlation(AV.width()), warnings or [], gross)
