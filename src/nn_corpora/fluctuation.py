"""Resonance / fluctuation uncertainty of energy-averaged neutron total cross sections.

An optical model gives the energy-averaged cross section. Below a few MeV (light nuclei: ~10 MeV) a measured
sigma_tot fluctuates about that average -- isolated or overlapping resonances, Ericson fluctuations -- and averaging
the data over an interval I (a Lorentzian of half-width I, as the calibrations do) leaves a residual fluctuation that
depends on I, on the level density and on the experiment's own resolution. That residual is what a likelihood needs
as an extra, energy-dependent uncertainty (stage-4 item G), generalising the fixed 2 % ``fluct`` term of the vb
sigma_tot variant. Since I is the calibration's choice, nothing is stored: this module estimates the fluctuation for
a given I(E) from the curated records (design note ``docs/ELM_INTEGRAL_CURATION_DESIGN.md`` section 4.1; Kyle 12-09:
curate low energies, smooth the resonances and attach an uncertainty, do not drop them).

Method, per data set (sets are never mixed: resolution and normalisation differ):

1. averages ``A_j`` at independent energies ``E_j`` spaced by ``2 I(E_j)``: a Lorentzian of half-width ``I(E_j)``,
   truncated at ``truncate * I`` (full-range Lorentz weights have heavy tails, which made a spurious +2-3 % facility
   step in the 12C review), each point weighted by its energy spacing so dense stretches do not dominate;
2. a smooth reference ``R(E_j)``: a leave-one-out local quadratic fit in ln E of the neighbouring averages within
   ``reference * I`` (or a callable, e.g. a model);
3. in logarithmic energy bins, the relative scatter of ``A_j / R_j - 1`` beyond the propagated statistical error of
   the averages: ``fluct = sqrt(max(0, <r^2> - <s^2>))``, with the number of averages.

``boundary`` proposes where isolated resonances stop (the resolved / unresolved limit): where even a 5 %-of-E average
leaves more than 25 % fluctuation; for review, nothing is cut here. ``point_scatter`` gives the unaveraged scatter.

All functions are deterministic and work on plain arrays or on corpus records (``payload["data"]``).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Iterable

import numpy as np

Width = Callable[[np.ndarray], np.ndarray]


def relative_width(c: float) -> Width:
    """I(E) = c E: an averaging width proportional to the energy (a fixed width means nothing at keV energies)."""
    return lambda E: c * np.asarray(E, dtype=float)


def _width(width, E):
    if callable(width):
        return np.asarray(width(E), dtype=float)
    return np.full_like(np.asarray(E, dtype=float), float(width))


def _spacing(x: np.ndarray) -> np.ndarray:
    """Energy interval each point represents (half the distance to each neighbour)."""
    if x.size == 1:
        return np.ones(1)
    d = np.diff(x)
    left = np.concatenate([[d[0]], d])
    right = np.concatenate([d, [d[-1]]])
    return 0.5 * (left + right)


def lorentz_average(x, y, y_err, at, width, truncate: float = 3.0, min_points: int = 2):
    """(average, its statistical error, points used) of ``y(x)`` at energies ``at`` with a Lorentzian of half-width
    ``width`` (number or callable of E), truncated at ``truncate`` widths. Points are weighted by their energy spacing;
    the error propagates ``y_err`` as independent. NaN where fewer than ``min_points`` points fall in the window."""
    x, y, e = (np.asarray(a, dtype=float) for a in (x, y, y_err))
    order = np.argsort(x, kind="stable")
    x, y, e = x[order], y[order], e[order]
    dx = _spacing(x)
    at = np.atleast_1d(np.asarray(at, dtype=float))
    w_at = _width(width, at)
    avg, err, n = np.full(at.shape, np.nan), np.full(at.shape, np.nan), np.zeros(at.shape, int)
    for j, (E, I) in enumerate(zip(at, w_at)):
        lo, hi = np.searchsorted(x, [E - truncate * I, E + truncate * I])
        if hi - lo < min_points:
            n[j] = hi - lo
            continue
        sl = slice(lo, hi)
        w = dx[sl] / ((x[sl] - E) ** 2 + I ** 2)
        s = w.sum()
        if not s > 0:  # coincident energies: no spacing to weight by
            w = 1.0 / ((x[sl] - E) ** 2 + I ** 2)
            s = w.sum()
        avg[j] = float(np.dot(w, y[sl]) / s)
        err[j] = float(np.sqrt(np.dot(w ** 2, e[sl] ** 2)) / s)
        n[j] = hi - lo
    return avg, err, n


def local_reference(E: np.ndarray, A: np.ndarray, I: np.ndarray, factor: float, min_points: int = 5) -> np.ndarray:
    """Smooth reference at each E_j: a leave-one-out local quadratic fit in ln E of the other averages within
    +-factor * I(E_j) (tricube weights). A wide average instead would carry the curvature of sigma(E) as a spurious
    fluctuation; leaving E_j out keeps its own fluctuation from being fitted away."""
    E, A = np.asarray(E, float), np.asarray(A, float)
    lnE = np.log(E)
    R = np.full(E.shape, np.nan)
    good = np.isfinite(A)
    for j in range(E.size):
        h = np.log1p(factor * I[j] / E[j])
        m = good & (np.abs(lnE - lnE[j]) <= h)
        m[j] = False
        if m.sum() < min_points:
            continue
        u = (lnE[m] - lnE[j]) / h
        w = (1 - np.abs(u) ** 3) ** 3
        deg = 2 if m.sum() >= 6 else 1
        c = np.polyfit(lnE[m] - lnE[j], A[m], deg, w=np.sqrt(w))
        R[j] = c[-1]
    return R


def independent_grid(lo: float, hi: float, width, step: float = 2.0) -> np.ndarray:
    """Energies from lo to hi spaced by ``step * I(E)``, so neighbouring averages barely overlap."""
    out, E = [], float(lo)
    while E <= hi:
        out.append(E)
        I = float(_width(width, np.array([E]))[0])
        if I <= 0:
            raise ValueError("averaging width must be positive")
        E += step * I
    return np.asarray(out)


def log_bins(lo: float, hi: float, factor: float = 2.0) -> np.ndarray:
    n = max(1, int(np.ceil(np.log(hi / lo) / np.log(factor))))
    return lo * factor ** np.arange(n + 1)


@dataclass
class Bin:
    e_lo: float
    e_hi: float
    n_averages: int
    #: relative scatter of the averages about the reference beyond their statistical error
    fluct: float
    #: mean relative statistical error of the averages
    stat: float
    #: rms relative scatter (fluct and stat together)
    rms: float


@dataclass
class SetEstimate:
    label: str
    bins: list[Bin] = field(default_factory=list)
    #: median energy resolution (half width, MeV) over the bin, relative to I, where the set states one
    resolution_over_width: float | None = None

    def at(self, E) -> np.ndarray:
        """The fluctuation interpolated in log E between bin centres (flat to the outer bin edges; NaN beyond)."""
        E = np.atleast_1d(np.asarray(E, dtype=float))
        good = [b for b in self.bins if np.isfinite(b.fluct)]
        out = np.full(E.shape, np.nan)
        if not good:
            return out
        c = np.array([np.sqrt(b.e_lo * b.e_hi) for b in good])
        f = np.array([b.fluct for b in good])
        inside = (E >= good[0].e_lo) & (E <= good[-1].e_hi)
        out[inside] = np.interp(np.log(E[inside]), np.log(c), f)
        return out


def _as_arrays(s):
    """(label, x, y, y_err, resolution or None) from a tuple or a corpus record."""
    if isinstance(s, dict):
        d = s["data"]
        res = d.get("energy_resolution")
        return (f"{s.get('EXFORAccessionNumber', '?')}", np.asarray(d["x"], float), np.asarray(d["y"], float),
                np.asarray(d.get("y_err_stat") or d["y_err"], float),
                None if res is None else np.asarray(res, float))
    label, x, y, e, *rest = s
    res = rest[0] if rest else None
    return label, np.asarray(x, float), np.asarray(y, float), np.asarray(e, float), \
        (None if res is None else np.asarray(res, float))


def estimate_set(s, width, reference: float | Callable = 10.0, truncate: float = 3.0, bin_factor: float = 2.0,
                 e_range: tuple[float, float] | None = None, min_averages: int = 3) -> SetEstimate:
    """The fluctuation of one data set averaged with half-width ``width`` (a number or I(E)).

    ``reference``: a factor m (the smooth reference is a local quadratic fit in ln E of the other averages within
    +-m I, ``local_reference``) or a callable R(E).
    """
    label, x, y, e, res = _as_arrays(s)
    keep = np.isfinite(x) & np.isfinite(y) & (x > 0)
    if e_range is not None:
        keep &= (x >= e_range[0]) & (x <= e_range[1])
    x, y, e = x[keep], y[keep], e[keep]
    res = None if res is None else res[keep]
    out = SetEstimate(label)
    if x.size < 3:
        return out
    order = np.argsort(x, kind="stable")
    x, y, e = x[order], y[order], e[order]
    grid = independent_grid(x[0], x[-1], width)
    A, sA, _ = lorentz_average(x, y, e, grid, width, truncate)
    if callable(reference):
        R = np.asarray(reference(grid), dtype=float)
    else:
        R = local_reference(grid, A, _width(width, grid), float(reference))
    ok = np.isfinite(A) & np.isfinite(R) & (R > 0)
    grid, A, sA, R = grid[ok], A[ok], sA[ok], R[ok]
    if grid.size == 0:
        return out
    r, s = A / R - 1.0, sA / R
    edges = log_bins(grid[0], grid[-1] * (1 + 1e-9), bin_factor)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (grid >= lo) & (grid < hi)
        n = int(m.sum())
        if n < min_averages:
            out.bins.append(Bin(float(lo), float(hi), n, np.nan, np.nan, np.nan))
            continue
        ms_r, ms_s = float(np.mean(r[m] ** 2)), float(np.mean(s[m] ** 2))
        out.bins.append(Bin(float(lo), float(hi), n, float(np.sqrt(max(0.0, ms_r - ms_s))), float(np.sqrt(ms_s)),
                            float(np.sqrt(ms_r))))
    if res is not None and np.any(np.isfinite(res)):
        I = _width(width, x)
        q = res / I
        out.resolution_over_width = float(np.nanmedian(q)) if np.any(np.isfinite(q)) else None
    return out


def estimate(sets: Iterable, width, **kwargs) -> list[SetEstimate]:
    """``estimate_set`` for each set (tuples ``(label, x, y, y_err[, resolution])`` or corpus records)."""
    return [estimate_set(s, width, **kwargs) for s in sets]


def pooled(estimates: Iterable[SetEstimate], edges) -> list[Bin]:
    """Per-target summary: in each bin, the fluctuation of the sets weighted by their number of averages (the sets
    are not merged; each was estimated on its own scale)."""
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        num, den, stat, rms = 0.0, 0, 0.0, 0.0
        for est in estimates:
            for b in est.bins:
                c = np.sqrt(b.e_lo * b.e_hi)
                if lo <= c < hi and np.isfinite(b.fluct):
                    num += b.n_averages * b.fluct ** 2
                    stat += b.n_averages * b.stat ** 2
                    rms += b.n_averages * b.rms ** 2
                    den += b.n_averages
        out.append(Bin(float(lo), float(hi), den,
                       float(np.sqrt(num / den)) if den else np.nan,
                       float(np.sqrt(stat / den)) if den else np.nan,
                       float(np.sqrt(rms / den)) if den else np.nan))
    return out


def point_scatter(s, width, reference: float = 5.0, truncate: float = 3.0, bin_factor: float = 1.5,
                  min_points: int = 8) -> list[Bin]:
    """Relative scatter of the *unaveraged* points about the reference (m I average), beyond their statistical
    errors, in log bins: large where isolated resonances dominate (transmission dips)."""
    label, x, y, e, _ = _as_arrays(s)
    keep = np.isfinite(x) & np.isfinite(y) & (x > 0)
    x, y, e = x[keep], y[keep], e[keep]
    if x.size < min_points:
        return []
    order = np.argsort(x, kind="stable")
    x, y, e = x[order], y[order], e[order]
    R, _, _ = lorentz_average(x, y, e, x, lambda E: reference * _width(width, E), truncate)
    ok = np.isfinite(R) & (R > 0)
    x, y, e, R = x[ok], y[ok], e[ok], R[ok]
    out = []
    if x.size < min_points:
        return out
    edges = log_bins(x[0], x[-1] * (1 + 1e-9), bin_factor)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (x >= lo) & (x < hi)
        n = int(m.sum())
        if n < min_points:
            out.append(Bin(float(lo), float(hi), n, np.nan, np.nan, np.nan))
            continue
        r, s = y[m] / R[m] - 1.0, e[m] / R[m]
        ms_r, ms_s = float(np.mean(r ** 2)), float(np.mean(s ** 2))
        out.append(Bin(float(lo), float(hi), n, float(np.sqrt(max(0.0, ms_r - ms_s))), float(np.sqrt(ms_s)),
                       float(np.sqrt(ms_r))))
    return out


def boundary(sets: Iterable, width=relative_width(0.05), threshold: float = 0.25, min_points: int = 30,
             min_averages: int = 4) -> tuple[float | None, str]:
    """Proposed resolved-resonance upper limit (MeV) for one target: the upper edge of the highest log bin, over the
    sets with at least ``min_points`` points, where even the average with half-width ``width`` (default 5 % of E)
    still fluctuates about the smooth local reference by more than ``threshold`` (default 25 %) beyond statistics.
    Below it the structure is isolated resonances that this averaging does not smooth; above it the residual
    fluctuation is an uncertainty, not a reason to drop data (Kyle 12-09). None if no bin exceeds the threshold.
    Returned with the evidence as text, for review; nothing is applied here."""
    worst: tuple[float, float, str] | None = None
    for s in sets:
        label, x, *_ = _as_arrays(s)
        if x.size < min_points:
            continue
        for b in estimate_set(s, width, min_averages=min_averages).bins:
            if np.isfinite(b.fluct) and b.fluct > threshold and (worst is None or b.e_hi > worst[0]):
                worst = (b.e_hi, b.fluct, label)
    if worst is None:
        return None, f"no bin above {threshold:.0%} after averaging"
    return worst[0], (f"{worst[2]}: {worst[1]:.0%} residual fluctuation of the 5 %-of-E Lorentz average, beyond "
                      f"statistics, up to {worst[0]:.3g} MeV (threshold {threshold:.0%})")
