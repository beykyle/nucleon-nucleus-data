"""Data-driven error floors and consistency of the data sets of one sector (a review aid; nothing here changes data).

Every comparison is made on r = data / KD03 at the point's own energy: KD03 (``review.kd03``) only interpolates, so
that sets at nearby energies can be compared; the consensus comes from the data. The integral sectors (σ_tot, σ_R):

1. **Inputs** (``load_sets``): the used records (status use) of each target file; per point the uncorrelated error
   before the floor (``chain.pre_floor_errors``), the set's reported normalisation and its source, its normalisation
   group (``norm_group``; its sets share one offset), its error role. Only the used range.
2. **Grid** (``target_grid``, ``set_averages``): one grid per target spaced 2I(E), the B2 kernel; a set gives an
   average r̄_k(E_j) with relative error s only where E_j ± 3I lies inside one piece of its used data. Statistics use
   every second node (``thin``): those averages share only the kernel tails (``thin_correlation``).
3. **Model** (``fit``): log r̄_kj = m_j + ν_g(k) + β_k x_kj + d_kj + ε_kj; m_j free per node (the consensus), ν_g ~
   N(0, σ_ν²) one per normalisation group, β_k ~ N(0, σ_β²) a slope per set in x = log2 E (centred on the set),
   d_kj ~ N(0, σ_δ,b²) per node with one σ_δ per factor-2 bin, ε the reported error. Restricted maximum likelihood
   (m integrated); profile-likelihood intervals by root finding (``_profile``) and delete-one-group jackknife
   intervals (``jackknife``). An offset common to every set of a target goes into m, not into the ν's.
4. **Cleaning** (documented, in this order): ``gross_cells`` sets apart set × bin cells with |z| > Z_GROSS (σ_δ capped
   at 3 × its median so that the cell it inflates does not hide it), worst first; ``robust`` then sets apart whole
   groups whose offset against the fit without them is beyond Z_SET (heavy-tailed offsets by exclusion), worst first.
   Both stay in the cell tests and are tested themselves.
5. **Tests**: per cell (target × bin) χ² under four error models (``cells``) and the one set whose removal unflags it;
   per set its offset, slope and residual autocorrelation against the consensus of the fit without its group
   (``set_fits``); per set × bin and per point z against that consensus after the set's offset and slope fitted
   outside the tested bin (``cell_outliers``, ``point_outliers``); change points (``knees``); flagged points, bins and
   knees joined into ranges (``ranges``).
6. **Keep lists** (``KYLE_KEEP``, ``propose_keep``, ``keep_sets``): the hand-picked sets and the same analysis on them.

Logs: r̄ and its error enter as log r̄ and s / r̄, so every σ is relative; deviations are shown as expm1(log).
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
Z_FEW = 3.0         #: a point of a set without averages (no offset of its own)
Z_DRIFT = 3.0
Z_GROSS = 5.0       #: pre-clean: a set x bin cell this far from the others is set apart from the fit (and listed)
DEV_LARGE = 0.10    #: a set x bin deviation this large (ratio − 1) is flagged already at |z| > 2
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
    group: str = ""          #: normalisation group (``common.colour_key``): its sets share one offset ν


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
                               float((rec.get("regions") or {}).get("smooth_min_MeV") or 0.0), R.colour_key(rec)))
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

_OBS = ("target", "node", "E", "set", "y", "s", "thin", "neff", "group", "x", "fit", "gross")


@dataclass
class Obs:
    """One average per row: target (int), node (global int, unique per target and node), E, set (int), y = log r̄,
    s (relative), thin (every second node), neff, group (normalisation group, int; default: the set), x = log2 E minus
    the set's mean log2 E over its averages (the slope's lever arm), fit (False: set apart from the fit and from every
    consensus)."""
    target: np.ndarray
    node: np.ndarray
    E: np.ndarray
    set: np.ndarray
    y: np.ndarray
    s: np.ndarray
    thin: np.ndarray
    neff: np.ndarray
    group: np.ndarray | None = None
    x: np.ndarray | None = None
    fit: np.ndarray | None = None
    gross: np.ndarray | None = None

    def __post_init__(self):
        if self.group is None:
            self.group = np.asarray(self.set).copy()
        if self.x is None:
            lx = np.log2(np.asarray(self.E, float))
            c = {k: lx[self.set == k].mean() for k in np.unique(self.set)}
            self.x = lx - np.array([c[k] for k in self.set]) if lx.size else lx
        if self.fit is None:
            self.fit = np.ones(np.shape(self.y), bool)
        if self.gross is None:
            self.gross = np.zeros(np.shape(self.y), bool)

    def take(self, m) -> "Obs":
        return Obs(*(getattr(self, f)[m] for f in _OBS))

    def copy(self) -> "Obs":
        return Obs(*(getattr(self, f).copy() for f in _OBS))

    @property
    def n(self) -> int:
        return self.y.size


def multi(o: Obs) -> np.ndarray:
    """Mask of the observations at nodes with at least 2 normalisation groups."""
    key = np.unique(np.c_[o.node, o.group], axis=0) if o.n else np.zeros((0, 2), int)
    nodes, cnt = np.unique(key[:, 0], return_counts=True)
    ok = dict(zip(nodes.tolist(), (cnt >= 2).tolist()))
    return np.array([ok[n] for n in o.node.tolist()], bool)


# --------------------------------------------------------------------------------------------------------------------
# χ², p, τ per cell
# --------------------------------------------------------------------------------------------------------------------

def gls_chi2(y, s, node, set_, eta=None, tau=0.0, C_extra=None) -> tuple[float, int]:
    """χ² of y about one free mean per node and its degrees of freedom (n - nodes); errors s (+ tau in quadrature, a
    number or one per observation), with ``eta`` (per observation: its set's normalisation) a fully correlated term
    per set, and ``C_extra`` (a matrix) added."""
    y, s = np.asarray(y, float), np.asarray(s, float)
    _, nod = np.unique(node, return_inverse=True)
    C = np.diag(s ** 2 + np.asarray(tau, float) ** 2)
    if eta is not None:
        C = C + np.equal.outer(set_, set_) * np.outer(eta, eta)
    if C_extra is not None:
        C = C + C_extra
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


#: the cell tests, from the weakest error model to the fitted one
CELL_MODELS = ("unc", "norm", "norm_delta", "model")
CELL_MODEL_TEXT = {"unc": "reported uncorrelated errors only",
                   "norm": "with the reported normalisations",
                   "norm_delta": "reported normalisations + σ_δ",
                   "model": "fitted model (σ_δ, σ_ν per group, σ_β slope per set)"}


@dataclass
class Cell:
    target: int
    bin: int
    nsets: int
    nnodes: int
    dof: int
    chi2: dict              #: per CELL_MODELS
    p: dict
    tau: float              #: Paule-Mandel extra spread, uncorrelated errors only
    tau_norm: float
    drop: dict = field(default_factory=dict)   #: model -> (set, p without it): the one set whose removal unflags it

    @property
    def p_unc(self):
        return self.p["unc"]


def _cell_cov(q: Obs, F, which: str, norms) -> np.ndarray | None:
    """Extra covariance of a cell's observations for the test ``which`` (beyond the reported uncorrelated s)."""
    n = q.n
    C = np.zeros((n, n))
    if which in ("norm", "norm_delta"):
        eta = np.asarray(norms)[q.set]
        C += np.equal.outer(q.group, q.group) * np.outer(eta, eta)
    if which in ("norm_delta", "model"):
        C += np.diag(F.delta_of(q.E) ** 2)
    if which == "model":
        C += np.equal.outer(q.group, q.group) * F.sig_nu ** 2
        C += np.equal.outer(q.set, q.set) * np.outer(q.x, q.x) * F.sig_beta ** 2
    return C


def cells(o: Obs, F, norms) -> list[Cell]:
    """Per target × factor-2 bin with at least one node holding 2 or more groups: χ² and p under each error model
    (``CELL_MODELS``; thinned nodes, every used set, the flagged ones included), τ; for a cell flagged (p < P_FLAG)
    the single set, if any, whose removal brings p above P_FLAG (the largest such p)."""
    from scipy.stats import chi2 as CHI2

    o = o.take(o.thin)
    o = o.take(multi(o))
    out = []
    b = ebin(o.E)

    def test(q, which):
        c, dof = gls_chi2(q.y, q.s, q.node, q.set, C_extra=_cell_cov(q, F, which, norms))
        return c, dof, float(CHI2.sf(c, dof)) if dof > 0 else np.nan

    for t in np.unique(o.target):
        for bb in np.unique(b[o.target == t]):
            q = o.take((o.target == t) & (b == bb))
            chi, p = {}, {}
            for w in CELL_MODELS:
                chi[w], dof, p[w] = test(q, w)
            eta = np.asarray(norms)[q.set]
            cl = Cell(int(t), int(bb), len(set(q.set)), len(set(q.node)), dof, chi, p, tau(q.y, q.s, q.node, q.set),
                      tau(q.y, q.s, q.node, q.set, eta))
            for w in CELL_MODELS:
                if not p[w] < P_FLAG:
                    continue
                best = None
                for k in np.unique(q.set):
                    r = q.take(q.set != k)
                    r = r.take(multi(r))
                    if not r.n or len(set(r.node)) >= r.n:
                        continue
                    pk = test(r, w)[2]
                    if pk >= P_FLAG and (best is None or pk > best[1]):
                        best = (int(k), pk)
                if best:
                    cl.drop[w] = best
            out.append(cl)
    return out


# --------------------------------------------------------------------------------------------------------------------
# the hierarchical fit
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Fit:
    bins: np.ndarray            #: the factor-2 bins with a σ_δ
    sig_nu: float
    sig_beta: float             #: scatter of the per-set slopes (per factor 2 in energy); 0 without slopes
    sig_delta: np.ndarray       #: per bin
    groups: np.ndarray          #: group ids in the fit
    nu: np.ndarray              #: ν̂ per group (log)
    nu_err: np.ndarray
    sets: np.ndarray            #: set ids in the fit
    set_group: np.ndarray       #: their groups
    beta: np.ndarray            #: β̂ per set (log per factor 2)
    beta_err: np.ndarray
    nodes: np.ndarray           #: node ids in the fit
    m: np.ndarray               #: m̂ per node
    m_err: np.ndarray
    nobs: int
    nll: float
    nobs_bin: np.ndarray
    slope: bool = True
    ci: dict = field(default_factory=dict)     #: param name -> {"profile68", "profile95", "jack68", "jack95"}

    def names(self) -> list[str]:
        return ["nu"] + (["beta"] if self.slope else []) + [f"delta{b}" for b in self.bins]

    def values(self) -> np.ndarray:
        return np.r_[self.sig_nu, [self.sig_beta] if self.slope else [], self.sig_delta]

    def nu_of(self, k: int):
        """(ν̂, error) of set k's group, or None if the set is not in the fit."""
        i = np.flatnonzero(self.sets == k)
        if not i.size:
            return None
        g = np.flatnonzero(self.groups == self.set_group[i[0]])[0]
        return float(self.nu[g]), float(self.nu_err[g])

    def beta_of(self, k: int):
        i = np.flatnonzero(self.sets == k)
        return None if not i.size else (float(self.beta[i[0]]), float(self.beta_err[i[0]]))

    def delta_of(self, E) -> np.ndarray:
        """σ_δ at energies E (its bin's value; the nearest fitted bin outside)."""
        b = ebin(E)
        j = np.clip(np.searchsorted(self.bins, b), 0, len(self.bins) - 1)
        jm = np.clip(j - 1, 0, len(self.bins) - 1)
        pick = np.where(np.abs(self.bins[jm] - b) < np.abs(self.bins[j] - b), jm, j)
        return self.sig_delta[pick]


class _Model:
    """-2 log L_REML(σ_ν, σ_β, σ_δ,b) of the observations: y = m_node + ν_group + β_set x + d + ε, m flat (integrated),
    ν ~ N(0, σ_ν²), β ~ N(0, σ_β²) (if ``slope``), d ~ N(0, σ_δ,b²), ε ~ N(0, s²). Parameters p = log σ's."""

    def __init__(self, o: Obs, slope: bool = True):
        self.y, self.s2, self.x = o.y, o.s ** 2, o.x
        self.nodes, nod = np.unique(o.node, return_inverse=True)
        self.groups, gr = np.unique(o.group, return_inverse=True)
        self.sets, st = np.unique(o.set, return_inverse=True)
        self.set_group = np.array([o.group[o.set == k][0] for k in self.sets])
        self.bins, self.bi = np.unique(ebin(o.E), return_inverse=True)
        self.slope = slope
        J, G, S = self.nodes.size, self.groups.size, (self.sets.size if slope else 0)
        self.J, self.G, self.S = J, G, S
        self.c_n, self.c_g, self.c_s = nod, J + gr, J + G + st
        n = o.n
        self.A = np.zeros((n, J + G + S))
        self.A[np.arange(n), nod] = 1
        self.A[np.arange(n), J + gr] = 1
        if slope:
            self.A[np.arange(n), J + G + st] = self.x
        self.np = 1 + int(slope) + self.bins.size

    def _split(self, p):
        a_nu = np.exp(2 * p[0])
        a_b = np.exp(2 * p[1]) if self.slope else None
        sd2 = np.exp(2 * p[1 + int(self.slope):])
        return a_nu, a_b, sd2

    def parts(self, p):
        """(-2 log L, H, b, D) at p."""
        from scipy.linalg import cho_factor, cho_solve

        a_nu, a_b, sd2 = self._split(p)
        D = sd2[self.bi] + self.s2
        H = self.A.T @ (self.A / D[:, None])
        H[self.J:self.J + self.G, self.J:self.J + self.G] += np.eye(self.G) / a_nu
        if self.slope:
            H[self.J + self.G:, self.J + self.G:] += np.eye(self.S) / a_b
        b = self.A.T @ (self.y / D)
        try:
            cf = cho_factor(H)
        except np.linalg.LinAlgError:
            return np.inf, H, b, D
        val = (np.log(D).sum() + self.G * np.log(a_nu) + (self.S * np.log(a_b) if self.slope else 0.0)
               + 2 * np.log(np.diag(cf[0])).sum() + (self.y ** 2 / D).sum() - b @ cho_solve(cf, b))
        return float(val), H, b, D

    def __call__(self, p) -> float:
        return self.parts(p)[0]

    def grad(self, p):
        """(-2 log L, gradient). With θ = H⁻¹b: for a random-effect block of variance a and size K,
        d/da = K/a - (tr H⁻¹_blk + θ_blk·θ_blk)/a²; d/dD_i = 1/D_i - (q_i + e_i²)/D_i², q_i = a_iᵀH⁻¹a_i,
        e_i = y_i - a_iᵀθ."""
        from scipy.linalg import cho_factor, cho_solve

        val, H, b, D = self.parts(p)
        if not np.isfinite(val):
            return val, np.zeros_like(p)
        Hi = cho_solve(cho_factor(H), np.eye(H.shape[0]))
        th = Hi @ b
        a_nu, a_b, sd2 = self._split(p)
        g_ = slice(self.J, self.J + self.G)
        out = [2 * a_nu * (self.G / a_nu - (np.trace(Hi[g_, g_]) + th[g_] @ th[g_]) / a_nu ** 2)]
        if self.slope:
            s_ = slice(self.J + self.G, None)
            out.append(2 * a_b * (self.S / a_b - (np.trace(Hi[s_, s_]) + th[s_] @ th[s_]) / a_b ** 2))
        n_, g, s = self.c_n, self.c_g, self.c_s
        q = Hi[n_, n_] + Hi[g, g] + 2 * Hi[n_, g]
        if self.slope:
            x = self.x
            q = q + x ** 2 * Hi[s, s] + 2 * x * Hi[n_, s] + 2 * x * Hi[g, s]
        e = self.y - self.A @ th
        gD = 1.0 / D - (q + e ** 2) / D ** 2
        out += list(np.bincount(self.bi, gD, minlength=self.bins.size) * 2 * sd2)
        return val, np.array(out)


def _minimise(f, p0, fixed: dict | None = None, restart: bool = True):
    """Minimise f (a ``_Model``) over log-σ parameters (bounded), some held fixed; returns (p, f(p))."""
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

        r = minimize(fg, start, jac=True, method="L-BFGS-B", bounds=[(lo, hi)] * len(free),
                     options=dict(ftol=1e-13, gtol=1e-8, maxiter=2000))
        if best is None or r.fun < best.fun:
            best = r
    return full(best.x), float(best.fun)


def _profile(f, p, fmin, i, levels=(1.0, 3.84)):
    """[(lo, hi) per level] of parameter i (σ units): the roots of profile(v) - level, profile(v) = min over the other
    parameters of -2 log L at log σ_i = v, minus the minimum (brentq, each minimisation started from the optimum).
    lo = 0 where the profile stays below the level down to SIG_MIN (an upper limit), hi = inf likewise at SIG_MAX."""
    from scipy.optimize import brentq

    lo_b, hi_b = np.log(SIG_MIN), np.log(SIG_MAX)
    memo = {}

    def prof(v):
        if v not in memo:
            q = np.array(p, float)
            q[i] = v
            memo[v] = _minimise(f, q, {i: v}, restart=False)[1] - fmin
        return memo[v]

    out = []
    for lev in levels:
        ends = []
        for edge, inf in ((lo_b, 0.0), (hi_b, np.inf)):
            if abs(p[i] - edge) < 1e-6 or prof(edge) < lev:
                ends.append(inf)
                continue
            a, b = sorted((edge, p[i]))
            ends.append(float(np.exp(brentq(lambda v: prof(v) - lev, a, b, xtol=1e-4))))
        out.append(tuple(ends))
    return out


def fit_obs(o: Obs) -> Obs:
    """The observations a fit uses: thinned, not set apart, at nodes with 2 or more groups."""
    q = o.take(o.thin & o.fit)
    return q.take(multi(q))


def fit(o: Obs, intervals=False, slope: bool = True) -> Fit:
    """REML fit on ``fit_obs(o)``. ``intervals``: True (every parameter) or a list of parameter indices for profile
    intervals (68 %, 95 %)."""
    from scipy.linalg import cho_factor, cho_solve

    q = fit_obs(o)
    M = _Model(q, slope)
    p, fmin = _minimise(M, np.full(M.np, np.log(0.02)))
    _, H, b, _ = M.parts(p)
    cf = cho_factor(H)
    th = cho_solve(cf, b)
    err = np.sqrt(np.diag(cho_solve(cf, np.eye(H.shape[0]))))
    J, G = M.J, M.G
    F = Fit(M.bins, float(np.exp(p[0])), float(np.exp(p[1])) if slope else 0.0, np.exp(p[1 + int(slope):]),
            M.groups, th[J:J + G], err[J:J + G], M.sets, M.set_group,
            th[J + G:] if slope else np.zeros(M.sets.size), err[J + G:] if slope else np.zeros(M.sets.size),
            M.nodes, th[:J], err[:J], q.n, fmin, np.bincount(M.bi, minlength=M.bins.size), slope)
    idx = range(p.size) if intervals is True else (intervals or [])
    names = F.names()
    for i in idx:
        c68, c95 = _profile(M, p, fmin, i)
        F.ci.setdefault(names[i], {}).update(profile68=c68, profile95=c95)
    return F


def jackknife(F: Fit, loo: dict) -> None:
    """Delete-one-group jackknife intervals into ``F.ci`` ("jack68", "jack95": value ± 1 and 1.96 standard errors,
    SE² = (G − 1)/G Σ (θ_-g − θ̄)² over the leave-one-group-out fits; clipped at 0). The block resampling over
    groups: a group's offset, slope and any correlated δ leave together. (A bootstrap with replacement duplicates
    groups, and a duplicate agrees with its copy at every node, which biases σ_δ low in a crossed design.)"""
    names = F.names()
    for i, name in enumerate(names):
        v = np.array([Fg.values()[i] for Fg in loo.values() if Fg.names() == names])
        if v.size < 3:
            continue
        se = float(np.sqrt((v.size - 1) / v.size * np.sum((v - v.mean()) ** 2)))
        th = F.values()[i]
        F.ci.setdefault(name, {}).update(jack68=(max(th - se, 0.0), th + se), jack95=(max(th - 1.96 * se, 0.0),
                                                                                       th + 1.96 * se), jack_n=int(v.size))


# --------------------------------------------------------------------------------------------------------------------
# consensus, set offsets against it, residuals
# --------------------------------------------------------------------------------------------------------------------

def _pred(F: Fit, sets, x):
    """(ν̂ + β̂ x, its variance) per observation of fitted sets (diagonal errors)."""
    i = np.searchsorted(F.sets, sets)
    g = np.searchsorted(F.groups, F.set_group[i])
    return F.nu[g] + F.beta[i] * x, F.nu_err[g] ** 2 + (x * F.beta_err[i]) ** 2


def consensus(o: Obs, F: Fit, exclude_group=None):
    """Per node (every node, not thinned): the consensus of the fitted sets of ``F`` (not set apart, not in group
    ``exclude_group``), the weighted mean of y - ν̂ - β̂x with weights 1 / (s² + σ_δ² + var ν̂ + x² var β̂).
    Returns {node: (μ, var, E)}."""
    m = o.fit & np.isin(o.set, F.sets)
    if exclude_group is not None:
        m &= o.group != exclude_group
    q = o.take(m)
    if not q.n:
        return {}
    pr, pv = _pred(F, q.set, q.x)
    w = 1.0 / (q.s ** 2 + F.delta_of(q.E) ** 2 + pv)
    nodes, nod = np.unique(q.node, return_inverse=True)
    W = np.bincount(nod, w)
    mu = np.bincount(nod, w * (q.y - pr)) / W
    En = np.bincount(nod, q.E) / np.bincount(nod)
    return {int(n): (float(a), float(1.0 / b), float(e)) for n, a, b, e in zip(nodes, mu, W, En)}


def consensus_at(cons: dict, node_ids, E):
    """The consensus (log, var) at energies E from ``cons`` (``consensus``) restricted to ``node_ids`` (one target's
    grid): its value at a node, else linear in log E between neighbouring nodes at most 2 grid steps apart; NaN
    elsewhere."""
    E = np.asarray(E, float)
    ids = sorted(n for n in node_ids if n in cons)
    out, outv = np.full(E.shape, np.nan), np.full(E.shape, np.nan)
    if not ids:
        return out, outv
    En = np.array([cons[n][2] for n in ids])
    mu = np.array([cons[n][0] for n in ids])
    vm = np.array([cons[n][1] for n in ids])
    nid = np.array(ids)
    j = np.searchsorted(En, E)
    for i, (jj, e) in enumerate(zip(j, E)):
        if jj < En.size and abs(En[jj] - e) < 1e-9 * e:
            out[i], outv[i] = mu[jj], vm[jj]
        elif 0 < jj < En.size and nid[jj] - nid[jj - 1] <= 2:
            t = (np.log(e) - np.log(En[jj - 1])) / (np.log(En[jj]) - np.log(En[jj - 1]))
            out[i] = (1 - t) * mu[jj - 1] + t * mu[jj]
            outv[i] = (1 - t) * vm[jj - 1] + t * vm[jj]
    return out, outv


@dataclass
class Offset:
    """A group's offset ν and its sets' slopes β against a consensus that leaves the group out."""
    nu: float
    nu_err: float
    beta: dict              #: set -> (β, error)
    cov: np.ndarray
    cols: list              #: "nu", then set ids
    n: int                  #: observations used

    def pred(self, k, x):
        """(ν + β_k x, variance)."""
        if "nu" not in self.cols:
            return np.zeros(np.shape(x)), np.zeros(np.shape(x))
        a = self.cols.index("nu")
        if k in self.cols:
            b = self.cols.index(k)
            v = self.cov[a, a] + x ** 2 * self.cov[b, b] + 2 * x * self.cov[a, b]
            return self.nu + self.beta[k][0] * x, v
        return np.full(np.shape(x), self.nu), np.full(np.shape(x), self.cov[a, a])


def group_offset(o: Obs, F: Fit, cons: dict, g, mask=None, prior_nu: float | None = None) -> Offset:
    """ν (flat prior, or N(0, prior_nu²)) and the slopes β_k (prior N(0, σ_β²)) of group g's sets from their thinned
    averages (``mask``: a subset) against the consensus ``cons`` that leaves g out; weights 1 / (s² + σ_δ² + var μ).
    No averages against a consensus: ν = 0 ± σ_ν (or prior_nu), no slopes."""
    m = (o.group == g) & o.thin & ~o.gross
    if mask is not None:
        m &= mask
    q = o.take(m)
    mu = np.array([cons.get(int(n), (np.nan, np.nan, 0))[0] for n in q.node])
    vm = np.array([cons.get(int(n), (np.nan, np.nan, 0))[1] for n in q.node])
    ok = np.isfinite(mu)
    q, mu, vm = q.take(ok), mu[ok], vm[ok]
    pn = F.sig_nu if prior_nu is None else prior_nu
    if not q.n:
        return Offset(0.0, pn, {}, np.array([[pn ** 2]]), ["nu"], 0)
    sets = [int(k) for k in np.unique(q.set)] if F.slope else []
    X = np.zeros((q.n, 1 + len(sets)))
    X[:, 0] = 1
    for c, k in enumerate(sets):
        X[q.set == k, 1 + c] = q.x[q.set == k]
    w = 1.0 / (q.s ** 2 + F.delta_of(q.E) ** 2 + vm)
    P = np.zeros((X.shape[1], X.shape[1]))
    if prior_nu is not None:
        P[0, 0] = 1.0 / prior_nu ** 2
    for c in range(len(sets)):
        P[1 + c, 1 + c] = 1.0 / max(F.sig_beta, SIG_MIN) ** 2
    Hm = X.T @ (w[:, None] * X) + P
    cov = np.linalg.inv(Hm)
    th = cov @ X.T @ (w * (q.y - mu))
    return Offset(float(th[0]), float(np.sqrt(cov[0, 0])),
                  {k: (float(th[1 + c]), float(np.sqrt(cov[1 + c, 1 + c]))) for c, k in enumerate(sets)}, cov,
                  ["nu"] + sets, q.n)


# --------------------------------------------------------------------------------------------------------------------
# robust fit: heavy-tailed offsets by exclusion
# --------------------------------------------------------------------------------------------------------------------

def loo_fits(o: Obs, F: Fit, slope: bool = True) -> dict:
    """{group: the fit without it} for every group of F."""
    out = {}
    for g in F.groups:
        oo = o.copy()
        oo.fit &= oo.group != g
        try:
            out[int(g)] = fit(oo, slope=slope)
        except Exception:  # noqa: BLE001
            pass
    return out


def robust(o: Obs, slope: bool = True, z: float = None, max_iter: int = 15):
    """Heavy-tailed offsets by exclusion: fit; for the groups with |ν̂| > 2σ_ν refit without each and take its offset
    against that fit's consensus (``group_offset``, flat prior); the worst with |ν| / √(σ_ν² + err²) > z (default
    ``Z_SET``) is set apart (o.fit False for the whole group); repeat. Returns (F, [(group, ν, err, z)])."""
    z = Z_SET if z is None else z
    flagged = []
    for _ in range(max_iter):
        F = fit(o, slope=slope)
        cand = F.groups[np.abs(F.nu) > 2 * F.sig_nu]
        worst = None
        for g in cand:
            oo = o.copy()
            oo.fit &= oo.group != g
            Fg = fit(oo, slope=slope)
            off = group_offset(o, Fg, consensus(o, Fg), g)
            zz = off.nu / np.sqrt(Fg.sig_nu ** 2 + off.nu_err ** 2)
            if abs(zz) > z and (worst is None or abs(zz) > abs(worst[3])):
                worst = (int(g), off.nu, off.nu_err, float(zz))
        if worst is None:
            return F, flagged
        o.fit &= o.group != worst[0]
        flagged.append(worst)
    return fit(o, slope=slope), flagged


# --------------------------------------------------------------------------------------------------------------------
# gross cells (pre-clean)
# --------------------------------------------------------------------------------------------------------------------

def gross_cells(o: Obs, nsets: int, z_gross: float = None, cap: float = 3.0, slope: bool = True) -> list:
    """Pre-clean, before the robust fit: a set × target × bin cell whose mean deviation from the others' consensus
    (after the set's own ν̂, β̂ from the current fit) has |z| > ``Z_GROSS``, with σ_δ capped at ``cap`` × its median
    over the bins (so that a bin a gross cell inflates does not hide it), is set apart (o.fit False); the worst first,
    refitting after each, until none is left. Returns [(set, target, bin)]."""
    z_gross = Z_GROSS if z_gross is None else z_gross
    out = []
    for _ in range(30):
        F = fit(o, slope=slope)
        Fr = replace(F, sig_delta=np.minimum(F.sig_delta, cap * np.median(F.sig_delta)))
        cons = consensus(o, Fr)
        q = o.take(o.thin & o.fit & np.isin(o.set, F.sets))
        pr, pv = _pred(Fr, q.set, q.x)
        best = None
        b = ebin(q.E)
        for k, t, bb in set(zip(q.set.tolist(), q.target.tolist(), b.tolist())):
            m = (q.set == k) & (q.target == t) & (b == bb)
            # the others' consensus at the cell's nodes: remove this set's own contribution
            r, v = [], []
            for i in np.flatnonzero(m):
                c = _others(o, Fr, q, i, cons)
                if c is None:
                    continue
                r.append(q.y[i] - pr[i] - c[0])
                v.append(q.s[i] ** 2 + Fr.delta_of(q.E[i:i + 1])[0] ** 2 + c[1])
            if not r:
                continue
            w = 1.0 / np.array(v)
            dev = float(np.sum(w * np.array(r)) / w.sum())
            zz = dev / np.sqrt(1.0 / w.sum() + pv[m].mean())
            if abs(zz) > z_gross and (best is None or abs(zz) > abs(best[3])):
                best = (k, t, bb, zz)
        if best is None:
            return out
        k, t, bb, _ = best
        cell = (o.set == k) & (o.target == t) & (ebin(o.E) == bb)
        o.fit &= ~cell
        o.gross |= cell
        out.append((int(k), int(t), int(bb)))
    return out


def _others(o: Obs, F: Fit, q: Obs, i: int, cons: dict):
    """The consensus at observation i of q without its own set's contribution (from ``consensus`` and its weight)."""
    n = int(q.node[i])
    if n not in cons:
        return None
    mu, vm, _ = cons[n]
    pr, pv = _pred(F, q.set[i:i + 1], q.x[i:i + 1])
    w_i = 1.0 / (q.s[i] ** 2 + F.delta_of(q.E[i:i + 1])[0] ** 2 + pv[0])
    W = 1.0 / vm
    if W - w_i <= 1e-9 * W:
        return None
    mu_o = (mu * W - w_i * (q.y[i] - pr[0])) / (W - w_i)
    return mu_o, 1.0 / (W - w_i)


# --------------------------------------------------------------------------------------------------------------------
# outliers against the leave-one-group-out consensus
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class SetFit:
    """A set's offset and slope against the consensus of the fit without its group (the robust fit for sets outside
    it), and the residuals it leaves."""
    set: int
    group: int
    in_fit: bool
    nu: float               #: flat prior (log)
    nu_err: float
    beta: float             #: per factor 2 (log), prior N(0, σ_β²)
    beta_err: float
    n: int                  #: thinned averages against a consensus
    rho: float              #: lag-1 autocorrelation of the standardised residuals after ν + βx
    z_rho: float
    z_beta: float


@dataclass
class CellZ:
    set: int
    target: int
    bin: int
    n: int
    dev: float              #: log; the set's mean deviation from the others in the bin after ν, β fitted outside it
    err: float
    z: float


@dataclass
class PointZ:
    set: int
    i: int                  #: point index in the set
    E: float
    dev: float              #: log r - (ν + βx) - consensus
    err: float
    z: float
    band: bool
    structure: bool         #: below the set's smooth_min_MeV (resonance structure region)


@dataclass
class Knee:
    set: int
    E: float                #: where the departure starts
    side: str               #: "above" or "below"
    dev_end: float          #: log departure at the set's end, beyond its offset
    dchi2: float
    lo: float               #: the departing range (MeV)
    hi: float


@dataclass
class Range:
    set: int
    target: int
    lo: float
    hi: float
    kind: str               #: "points", "bins", "knee"
    dev: float              #: log
    z: float                #: max |z| (points, bins) or √Δχ² (knee)
    n: int
    note: str = ""


def ref_fit(k: int, F: Fit, loo: dict, set_group) -> Fit:
    """The fit whose consensus leaves set k's group out: its leave-one-group-out fit if the group is in F, else F."""
    return loo.get(int(set_group[k]), F)


def set_fits(o: Obs, F: Fit, loo: dict, sets: list, set_group) -> list[SetFit]:
    out = []
    for k in range(len(sets)):
        g = int(set_group[k])
        Fr = ref_fit(k, F, loo, set_group)
        cons = consensus(o, Fr, exclude_group=g)
        off = group_offset(o, Fr, cons, g, mask=(o.set == k))
        q = o.take((o.set == k) & o.thin & ~o.gross)
        mu = np.array([cons.get(int(n), (np.nan, np.nan, 0))[0] for n in q.node])
        vm = np.array([cons.get(int(n), (np.nan, np.nan, 0))[1] for n in q.node])
        ok = np.isfinite(mu)
        if not ok.any():
            out.append(SetFit(k, g, bool(np.isin(k, F.sets)), np.nan, np.nan, np.nan, np.nan, 0, np.nan, np.nan,
                              np.nan))
            continue
        q, mu, vm = q.take(ok), mu[ok], vm[ok]
        pr, _ = off.pred(k, q.x)
        r = (q.y - mu - pr) / np.sqrt(q.s ** 2 + Fr.delta_of(q.E) ** 2 + vm)
        r = r[np.argsort(q.E)]
        rho = float(np.sum(r[1:] * r[:-1]) / np.sum(r ** 2)) if r.size > 2 and np.sum(r ** 2) > 0 else np.nan
        b, be = off.beta.get(k, (0.0, np.nan))
        out.append(SetFit(k, g, bool(np.isin(k, F.sets)), off.nu, off.nu_err, b, be, int(q.n), rho,
                          rho * np.sqrt(r.size) if np.isfinite(rho) else np.nan, b / be if be > 0 else np.nan))
    return out


def cell_outliers(o: Obs, F: Fit, loo: dict, nsets: int, set_group) -> list[CellZ]:
    """Per set × target × bin: the set's mean deviation from the consensus of the fit without its group, after its
    ν and β fitted to its averages outside the bin (priors σ_ν, σ_β: a set with no other bin is tested against
    ν = 0 ± σ_ν); z with the averages' errors, σ_δ, the consensus error and the offset's error."""
    out = []
    for k in range(nsets):
        q = o.take((o.set == k) & o.thin)
        if not q.n:
            continue
        g = int(set_group[k])
        Fr = ref_fit(k, F, loo, set_group)
        cons = consensus(o, Fr, exclude_group=g)
        b = ebin(q.E)
        for t in np.unique(q.target):
            for bb in np.unique(b[q.target == t]):
                m = (q.target == t) & (b == bb)
                mu = np.array([cons.get(int(n), (np.nan, np.nan, 0))[0] for n in q.node[m]])
                vm = np.array([cons.get(int(n), (np.nan, np.nan, 0))[1] for n in q.node[m]])
                ok = np.isfinite(mu)
                if not ok.any():
                    continue
                off = group_offset(o, Fr, cons, g, mask=(o.set == k) & ~((o.target == t) & (ebin(o.E) == bb)),
                                   prior_nu=Fr.sig_nu)
                x = q.x[m][ok]
                pr, pv = off.pred(k, x)
                w = 1.0 / (q.s[m][ok] ** 2 + Fr.delta_of(q.E[m][ok]) ** 2 + vm[ok])
                r = q.y[m][ok] - mu[ok] - pr
                dev = float(np.sum(w * r) / w.sum())
                err = float(np.sqrt(1.0 / w.sum() + np.sum(w * pv) / w.sum()))
                out.append(CellZ(k, int(t), int(bb), int(ok.sum()), dev, err, dev / err))
    return out


def point_scatter(x, r, e_rel, I, min_points: int = 10, exclude=None) -> np.ndarray:
    """Per point: the excess relative scatter of a set's raw points about their own local average (kernel average of
    width I leaving the point, and the ``exclude`` points, out): robust (MAD) variance minus the median squared error
    over the set's other points within ±3I(E) (at least ``min_points``, else over its factor-2 bin), 0 if negative.
    Resonance structure narrower than I that the averages smooth; local, so that a resonance region does not borrow
    a smooth region's scatter, and blind to the excluded (candidate outlier) points."""
    out = np.zeros(x.size)
    if x.size < 3:
        return out
    ex = np.zeros(x.size, bool) if exclude is None else np.asarray(exclude, bool)
    rows = AV.kernel_rows(x, AV.half_spacing(x), x, I)
    loc = np.full(x.size, np.nan)
    for i, (idx, w) in enumerate(rows):
        k = (idx != i) & ~ex[idx]
        if k.sum() >= 2 and w[k].sum() > 0:
            loc[i] = np.dot(w[k], r[idx[k]]) / w[k].sum()
    q = np.log(r / loc)
    ok = np.isfinite(q) & ~ex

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


def point_outliers(o: Obs, F: Fit, loo: dict, sets: list, targets: list, I_of: dict, set_group, centers,
                   use_band: bool = True, z_flag: float = None, scatter: dict | None = None):
    """Every used (and band) raw point against the consensus of the fit without its group, at its energy, after the
    set's ν + βx fitted outside the point's bin (priors σ_ν, σ_β): z with its error, σ_δ, the set's own fine-structure
    scatter (``point_scatter``, recomputed blind to the candidates |z| > 3 of a first pass), the consensus and offset
    errors. Returns (flagged points |z| > z_flag, {set: all z}, {set: scatter}, tested count)."""
    z_flag = Z_POINT if z_flag is None else z_flag
    out, allz, fls, ntest = [], {}, {}, 0
    for k, sd in enumerate(sets):
        m = sd.used | (sd.band if use_band else False)
        if not m.any():
            continue
        x, r, er = sd.x[m], sd.y[m] / sd.K[m], sd.e[m] / sd.y[m]
        idx = np.flatnonzero(m)
        t = targets.index(sd.target)
        g = int(set_group[k])
        Fr = ref_fit(k, F, loo, set_group)
        cons = consensus(o, Fr, exclude_group=g)
        nids = np.unique(o.node[o.target == t]).tolist()
        mu, vm = consensus_at(cons, nids, x)
        lx = np.log2(x) - centers[k]
        pr, pv = np.zeros(x.size), np.zeros(x.size)
        b = ebin(x)
        for bb in np.unique(b):
            off = group_offset(o, Fr, cons, g, mask=(o.set == k) & ~((o.target == t) & (ebin(o.E) == bb)),
                               prior_nu=Fr.sig_nu)
            mm = b == bb
            pr[mm], pv[mm] = off.pred(k, lx[mm])
        dev = np.log(r) - pr - mu
        z = None
        ex = None
        for _ in range(2):
            fl = point_scatter(x, r, er, I_of[sd.target], exclude=ex)
            err = np.sqrt(er ** 2 + Fr.delta_of(x) ** 2 + fl ** 2 + vm + pv)
            z = dev / err
            ex = np.abs(np.nan_to_num(z)) > 3
        fls[k] = (idx, fl)
        allz[k] = (idx, x, dev, err, z)
        ntest += int(np.isfinite(z).sum())
        for j in np.flatnonzero(np.abs(np.nan_to_num(z)) > z_flag):
            out.append(PointZ(k, int(idx[j]), float(x[j]), float(dev[j]), float(err[j]), float(z[j]),
                              bool(sd.band[idx[j]]), bool(x[j] < sd.smooth_min)))
    return out, allz, fls, ntest


def knees(o: Obs, F: Fit, loo: dict, nsets: int, set_group, min_nodes: int = 6, min_side: int = 2,
          dchi2_min: float = 25.0, dev_min: float = 0.02) -> list[Knee]:
    """Change points: per set with ≥ ``min_nodes`` thinned averages against the consensus of the fit without its
    group, the residual r = y - μ against a constant (the offset) and against a hinge c + Δ·max(0, x - x_c) (a
    departure above x_c) or c + Δ·max(0, x_c - x) (below), x_c scanned over its nodes with ≥ ``min_side`` nodes
    departing; weights 1 / (s² + σ_δ² + var μ). A knee: Δχ² > ``dchi2_min`` (scan included: about 5σ) and a departure
    at the end above ``dev_min``."""
    out = []
    for k in range(nsets):
        q = o.take((o.set == k) & o.thin & ~o.gross)
        if q.n < min_nodes:
            continue
        g = int(set_group[k])
        Fr = ref_fit(k, F, loo, set_group)
        cons = consensus(o, Fr, exclude_group=g)
        mu = np.array([cons.get(int(n), (np.nan, np.nan, 0))[0] for n in q.node])
        vm = np.array([cons.get(int(n), (np.nan, np.nan, 0))[1] for n in q.node])
        ok = np.isfinite(mu)
        if ok.sum() < min_nodes:
            continue
        o_ = np.argsort(q.E[ok])
        E = q.E[ok][o_]
        x = np.log2(E)
        r = (q.y[ok] - mu[ok])[o_]
        w = 1.0 / (q.s[ok] ** 2 + Fr.delta_of(q.E[ok]) ** 2 + vm[ok])[o_]
        c0 = np.sum(w * r) / w.sum()
        chi0 = np.sum(w * (r - c0) ** 2)
        best = None
        for j in range(1, x.size - 1):
            for side in ("above", "below"):
                h = np.maximum(0, x - x[j]) if side == "above" else np.maximum(0, x[j] - x)
                if (h > 0).sum() < min_side or (h == 0).sum() < 2:
                    continue
                X = np.c_[np.ones_like(x), h]
                th = np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (w * r))
                chi = np.sum(w * (r - X @ th) ** 2)
                if best is None or chi0 - chi > best[0]:
                    best = (chi0 - chi, j, side, th[1] * h.max())
        if best and best[0] > dchi2_min and abs(best[3]) > dev_min:
            d, j, side, dev = best
            lo, hi = (E[j], E[-1]) if side == "above" else (E[0], E[j])
            out.append(Knee(k, float(E[j]), side, float(dev), float(d), float(lo), float(hi)))
    return out


def ranges(sets, targets, cell_z, point_z_all, knee_list, z_cell=None, z_point=None, z_join: float = 2.0) -> list:
    """Flagged ranges per set: a flagged point (|z| > ``Z_POINT``) with its neighbours (in the set's order) of the same
    sign and |z| > ``z_join``; a flagged set × bin cell (|z| > ``Z_CELL``) with adjacent bins of the same sign and
    |z| > z_join; each knee's departing range."""
    z_cell = Z_CELL if z_cell is None else z_cell
    z_point = Z_POINT if z_point is None else z_point
    out = []
    for k, (idx, x, dev, err, z) in point_z_all.items():
        zz = np.nan_to_num(z)
        done = np.zeros(z.size, bool)
        for j in np.flatnonzero(np.abs(zz) > z_point):
            if done[j]:
                continue
            s = np.sign(zz[j])
            a = j
            while a > 0 and np.sign(zz[a - 1]) == s and abs(zz[a - 1]) > z_join:
                a -= 1
            b = j
            while b < z.size - 1 and np.sign(zz[b + 1]) == s and abs(zz[b + 1]) > z_join:
                b += 1
            done[a:b + 1] = True
            w = 1.0 / err[a:b + 1] ** 2
            out.append(Range(k, targets.index(sets[k].target), float(x[a]), float(x[b]), "points",
                             float(np.sum(w * dev[a:b + 1]) / w.sum()), float(np.max(np.abs(zz[a:b + 1]))), b - a + 1,
                             "below smooth_min_MeV" if x[b] < sets[k].smooth_min else ""))
    by = {}
    for c in cell_z:
        by.setdefault((c.set, c.target), {})[c.bin] = c
    for (k, t), cb in by.items():
        done = set()
        for b0, c in sorted(cb.items()):
            big = abs(c.z) > z_cell or (abs(c.z) > z_join and abs(np.expm1(c.dev)) > DEV_LARGE)
            if not big or b0 in done:
                continue
            s = np.sign(c.z)
            a = b0
            while a - 1 in cb and np.sign(cb[a - 1].z) == s and abs(cb[a - 1].z) > z_join:
                a -= 1
            b = b0
            while b + 1 in cb and np.sign(cb[b + 1].z) == s and abs(cb[b + 1].z) > z_join:
                b += 1
            cs = [cb[i] for i in range(a, b + 1)]
            done |= set(range(a, b + 1))
            w = np.array([1 / c_.err ** 2 for c_ in cs])
            out.append(Range(k, t, float(EDGES[a]), float(EDGES[b + 1]), "bins",
                             float(np.sum(w * [c_.dev for c_ in cs]) / w.sum()), float(max(abs(c_.z) for c_ in cs)),
                             sum(c_.n for c_ in cs)))
    for kn in knee_list:
        out.append(Range(kn.set, targets.index(sets[kn.set].target), kn.lo, kn.hi, "knee", kn.dev_end,
                         float(np.sqrt(kn.dchi2)), 0, f"departs {kn.side} {kn.E:.3g} MeV"))
    return sorted(out, key=lambda r: (r.target, sets[r.set].key, r.lo))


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
    fit: Fit                #: the robust fit (flagged groups and gross cells set apart)
    set_group: np.ndarray   #: group id per set
    centers: np.ndarray     #: per set: the mean log2 E of its averages (the slope's origin)
    gross: list             #: (set, target, bin) set apart by the pre-clean
    flagged_groups: list    #: (group, ν, err, z) set apart by the robust loop
    fit_all: Fit            #: the fit with every group (after the pre-clean only)
    loo: dict               #: group -> fit without it
    loo_range: dict         #: param name -> (min, max, group at min, group at max)
    per_target: dict        #: target -> Fit of that target alone (profile interval on σ_ν)
    fit_noslope: Fit        #: the robust set without slopes (for comparison)
    cells: list
    set_fit: list           #: SetFit per set
    cell_z: list
    point_z: list
    point_all: dict
    scatter: dict           #: set -> (point indices, excess scatter)
    n_points_tested: int
    knees: list
    ranges: list
    rho_thin: tuple
    warnings: list
    resolution: list = field(default_factory=list)
    keep: dict = field(default_factory=dict)    #: target -> keep list (labels) and whose choice
    keep_analysis: "Analysis | None" = None
    cover: dict = field(default_factory=dict)   #: set -> its used energy ranges (``coverage``)

    def group_of(self, k):
        return int(self.set_group[k])


def build_obs(sets, targets, avg, grid, set_group) -> tuple[Obs, np.ndarray]:
    """The observation table of the sets' averages (node ids unique per target; thin = even node index) and the sets'
    slope origins (mean log2 E of their averages; of their used points if they have none)."""
    off = {t: sum(len(grid[u]) for u in targets[:i]) for i, t in enumerate(targets)}
    cols = {k: [] for k in ("target", "node", "E", "set", "y", "s", "thin", "neff", "group", "x")}
    centers = np.zeros(len(sets))
    for k, (sd, a) in enumerate(zip(sets, avg)):
        u = sd.x[sd.used] if sd.used.any() else sd.x
        centers[k] = np.log2(a.E).mean() if a.E.size else (np.log2(u).mean() if u.size else 0.0)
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
        cols["group"].append(np.full(a.node.size, set_group[k]))
        cols["x"].append(np.log2(a.E) - centers[k])
    return Obs(*(np.concatenate(cols[k]) if cols[k] else np.array([]) for k in cols)), centers


def analyse(data_dir, corpus: str, sector: str, compute: bool = True, intervals: bool = True,
            keep: bool = False) -> Analysis:
    """The full analysis; with ``keep`` also the analysis of the keep sets (``KYLE_KEEP``, and proposals for the
    other targets, ``propose_keep``) alone (``keep_sets``)."""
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
    if keep:
        A.keep = {t: ([s for s, _ in v], "Kyle 12-15") for t, v in KYLE_KEEP.items() if t in A.targets}
        for t, v in propose_keep(A).items():
            A.keep.setdefault(t, (v, "proposed"))
        sub = keep_sets(A)
        A.keep_analysis = analyse_sets(sub, {t: I_of[t] for t in {sd.target for sd in sub}}, I_note, corpus, sector,
                                       intervals, [])
    return A


def analyse_sets(sets: list, I_of: dict, I_note: dict | None = None, corpus: str = "", sector: str = "",
                 intervals: bool = True, warnings: list | None = None, slope: bool = True) -> Analysis:
    """Every statistic of a list of ``SetData`` with the targets' widths ``I_of``: pre-clean (``gross_cells``),
    robust fit (``robust``), profile intervals, leave-one-group-out fits and their jackknife intervals, per-target fits, the
    cell tests, the set fits, cell and point outliers, knees and the flagged ranges."""
    targets = list(dict.fromkeys(sd.target for sd in sets))
    gkeys = list(dict.fromkeys((sd.target, sd.group or sd.key) for sd in sets))
    set_group = np.array([gkeys.index((sd.target, sd.group or sd.key)) for sd in sets])
    grid = {}
    for t in targets:
        xs = np.concatenate([sd.x[sd.used] for sd in sets if sd.target == t] or [np.array([])])
        grid[t] = target_grid(xs.min(), xs.max(), I_of[t]) if xs.size else np.array([])
    avg = [set_averages(sd.x, sd.y, sd.e, sd.K, sd.used, sd.edges, grid[sd.target], I_of[sd.target]) for sd in sets]
    o, centers = build_obs(sets, targets, avg, grid, set_group)
    gross = gross_cells(o, len(sets), slope=slope)
    F_all = fit(o, slope=slope)
    F, flagged = robust(o, slope=slope)
    if intervals:
        F = fit(o, intervals=True, slope=slope)
    loo = loo_fits(o, F, slope=slope)
    jackknife(F, loo)
    rng = {}
    for i, name in enumerate(F.names()):
        vals = [(Fg.values()[i] if name in Fg.names() and len(Fg.values()) == len(F.values()) else np.nan, g)
                for g, Fg in loo.items()]
        vals = [v for v in vals if np.isfinite(v[0])]
        if vals:
            lo, hi = min(vals), max(vals)
            rng[name] = (lo[0], hi[0], lo[1], hi[1])
    per_t = {}
    for t in np.unique(fit_obs(o).target):
        oo = o.copy()
        oo.fit &= oo.target == t
        try:
            per_t[int(t)] = fit(oo, intervals=[0], slope=slope)
        except Exception as exc:  # noqa: BLE001
            (warnings if warnings is not None else []).append(f"per-target fit {targets[t]}: {exc}")
    Fn = fit(o, slope=False)
    norms = np.array([sd.norm for sd in sets])
    cl = cells(o, F, norms)
    sf = set_fits(o, F, loo, sets, set_group)
    cz = cell_outliers(o, F, loo, len(sets), set_group)
    pz, pall, fls, ntest = point_outliers(o, F, loo, sets, targets, I_of, set_group, centers)
    kn = knees(o, F, loo, len(sets), set_group)
    rg = ranges(sets, targets, cz, pall, kn)
    A = Analysis(corpus, sector, sets, targets, I_of, I_note or {}, grid, avg, o, F, set_group, centers, gross,
                    flagged, F_all, loo, rng, per_t, Fn, cl, sf, cz, pz, pall, fls, ntest, kn, rg,
                    thin_correlation(AV.width()), warnings or [])
    A.cover = {k: coverage(sd, I_of[sd.target]) for k, sd in enumerate(sets)}
    return A


# --------------------------------------------------------------------------------------------------------------------
# keep lists (hand-picked sets)
# --------------------------------------------------------------------------------------------------------------------

#: Kyle's hand-picked σ_tot sets (12-15): subentry -> points dropped from the high-energy end
KYLE_KEEP = {
    "Pb_0": (("13753028", 0), ("14661015", 0), ("10069002", 0), ("12882015", 0)),
    "Pb_208": (("13732002", 0), ("13569018", 0), ("13735002", 3)),
}


def _sub(sd) -> str:
    return sd.label.split()[0]


def _year(sd) -> int:
    try:
        return int(sd.label.split()[-1])
    except ValueError:
        return 0


def coverage(sd, I) -> list[tuple[float, float]]:
    """The set's used energy ranges: its used points joined where the gap is below 6I(E)."""
    x = sd.x[sd.used]
    if not x.size:
        return []
    out = [[x[0], x[0]]]
    for a in x[1:]:
        if a - out[-1][1] <= 2 * AV.TRUNC * float(I(np.array([a]))[0]):
            out[-1][1] = a
        else:
            out.append([a, a])
    return [tuple(v) for v in out]


def _union_len(rs) -> float:
    """Total log2 length of a union of ranges."""
    rs = sorted((np.log2(a), np.log2(b)) for a, b in rs if b > a)
    tot, cur = 0.0, None
    for a, b in rs:
        if cur is None or a > cur[1]:
            if cur:
                tot += cur[1] - cur[0]
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    return tot + (cur[1] - cur[0] if cur else 0.0)


def propose_keep(A: Analysis, max_sets: int = 4, min_year: int = 1970, nu_max: float = 2.0) -> dict:
    """A keep list per target without Kyle's: candidates are sets in the robust fit, from ``min_year`` on, with no
    flagged range, |ν̂| < ``nu_max`` σ_ν against the others; greedily the one adding the most log-energy coverage of
    the target's used range (ties: more points per factor 2 in energy, the resolution proxy), until nothing is added
    or ``max_sets``. Returns {target: [subentries]}."""
    F = A.fit
    flagged = {r.set for r in A.ranges if not r.note.startswith("below")}
    out = {}
    for t in A.targets:
        if t in KYLE_KEEP:
            continue
        cand = []
        for k, sd in enumerate(A.sets):
            s = A.set_fit[k]
            if sd.target != t or not s.in_fit or k in flagged or _year(sd) < min_year or not np.isfinite(s.nu):
                continue
            if abs(s.nu) > nu_max * F.sig_nu:
                continue
            cov = A.cover[k]
            dens = sd.used.sum() / max(_union_len(cov), 0.1)
            cand.append((k, cov, dens))
        chosen, have = [], []
        while cand and len(chosen) < max_sets:
            gain = [(_union_len(have + c[1]) - _union_len(have), c[2], c) for c in cand]
            g, _, best = max(gain, key=lambda v: (round(v[0], 2), v[1]))
            if g < 0.05:
                break
            chosen.append(best[0])
            have += best[1]
            cand.remove(best)
        if chosen:
            out[t] = [_sub(A.sets[k]) for k in chosen]
    return out


def keep_sets(A: Analysis) -> list:
    """Copies of the kept sets (``A.keep``; Kyle's list with points dropped from the high-energy end)."""
    out = []
    for t, (subs, _) in A.keep.items():
        drop = dict(KYLE_KEEP.get(t, ()))
        for sd in A.sets:
            if sd.target != t or _sub(sd) not in subs:
                continue
            n = drop.get(_sub(sd), 0)
            used = sd.used.copy()
            if n:
                used[np.flatnonzero(used)[-n:]] = False
            out.append(replace(sd, used=used))
    return out


def residual_series(A: Analysis, k: int):
    """Set k's thinned averages against the consensus of the fit without its group, after its own offset and slope
    (``set_fits``): (E, deviation (log), error with σ_δ and the consensus error, set apart from the fit)."""
    sf = A.set_fit[k]
    g = A.group_of(k)
    Fr = ref_fit(k, A.fit, A.loo, A.set_group)
    cons = consensus(A.obs, Fr, exclude_group=g)
    q = A.obs.take((A.obs.set == k) & A.obs.thin)
    mu = np.array([cons.get(int(n), (np.nan, np.nan, 0))[0] for n in q.node])
    vm = np.array([cons.get(int(n), (np.nan, np.nan, 0))[1] for n in q.node])
    ok = np.isfinite(mu)
    if not ok.any() or not np.isfinite(sf.nu):
        return np.array([]), np.array([]), np.array([]), np.array([], bool)
    q, mu, vm = q.take(ok), mu[ok], vm[ok]
    dev = q.y - mu - sf.nu - (sf.beta if np.isfinite(sf.beta) else 0.0) * q.x
    return q.E, dev, np.sqrt(q.s ** 2 + Fr.delta_of(q.E) ** 2 + vm), ~q.fit
