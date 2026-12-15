"""The consistency report of one sector of a corpus (``review.consistency``): figures and one HTML page.

Figures follow the review's rules: plain titles, axes with units, legends inside the figure; data in front with error
bars = y_err (averages: the propagated pre-floor y_err); unused data open; sets named "subentry author year";
colours fixed per target (``common.Palette``: one colour per normalisation group). Every deviation is shown as a
ratio minus one (expm1 of the log deviation).
"""
from __future__ import annotations

import json
import textwrap
from pathlib import Path

import numpy as np
from scipy.stats import norm as _N

from .. import decisions as D
from .. import elm_evaluation as EV
from . import common as R
from . import consistency as CS
from .page import CSS, esc

FLOOR = EV.REL_ERR_FLOOR
NORM = D.DEFAULT_NORM
QUANTITY = {"neutron_total": "σ_tot(n)", "proton_reaction": "σ_R(p)"}
ROLE_STYLE = {"stat": dict(color="#1f77b4"), "total": dict(color="#d62728"), "other": dict(color="#7f7f7f")}
P_POINT = 2 * _N.sf(CS.Z_POINT)
P_CELLZ = 2 * _N.sf(CS.Z_CELL)
P_FEW = 2 * _N.sf(CS.Z_FEW)


def _pct(v, d=1) -> str:
    return "–" if v is None or not np.isfinite(v) else f"{100 * v:.{d}f} %"


def _dev(v, d=1) -> str:
    """A log deviation as a signed ratio minus one."""
    return "–" if v is None or not np.isfinite(v) else f"{100 * np.expm1(v):+.{d}f} %"


def _deve(v, e, d=1) -> str:
    """A log deviation and its error as ratio − 1 ± error (the error scaled by the ratio)."""
    if v is None or not np.isfinite(v):
        return "–"
    return f"{100 * np.expm1(v):+.{d}f} ± {100 * e * np.exp(v):.{d}f} %"


def _ci(ci, d=1) -> str:
    """An interval in %; a lower bound at 0 reads as an upper limit."""
    if ci is None:
        return "–"
    lo, hi = ci
    if not np.isfinite(lo):
        return "–"
    if lo <= CS.SIG_MIN * 1.01 or lo == 0:
        return f"&lt; {100 * hi:.{d}f} %" if np.isfinite(hi) else "unconstrained"
    if not np.isfinite(hi):
        return f"&gt; {100 * lo:.{d}f} %"
    return f"[{100 * lo:.{d}f}, {100 * hi:.{d}f}] %"


def _ci_of(F, name, kind):
    return (F.ci.get(name) or {}).get(kind)


def _lname(A, g) -> str:
    """Labels of a group's sets."""
    return ", ".join(sd.label for k, sd in enumerate(A.sets) if A.group_of(k) == g)


# --------------------------------------------------------------------------------------------------------------------
# numbers
# --------------------------------------------------------------------------------------------------------------------

def scatter_by_bin(A: CS.Analysis) -> dict:
    """Per factor-2 bin: the measured per-point excess scatter about the set's own local average (median and 75 %
    over the used points of sets in the fit, ``consistency.point_scatter``) and the number of points."""
    E, fl = [], []
    for k, (idx, f) in A.scatter.items():
        if not A.set_fit[k].in_fit:
            continue
        sd = A.sets[k]
        u = sd.used[idx]
        E.append(sd.x[idx][u])
        fl.append(f[u])
    E, fl = (np.concatenate(v) if v else np.array([]) for v in (E, fl))
    b = CS.ebin(E)
    return {int(bb): (float(np.median(fl[b == bb])), float(np.percentile(fl[b == bb], 75)), int((b == bb).sum()))
            for bb in np.unique(b)}


def summary(A: CS.Analysis) -> dict:
    """The headline numbers (also written as JSON next to the page)."""
    F = A.fit
    pts = [(sd, sd.used) for sd in A.sets]
    e_rel = np.concatenate([sd.e[m] / sd.y[m] for sd, m in pts])
    raised = e_rel < FLOOR
    nused = sum(1 for sd, m in pts if m.any())
    with_avg = [k for k, sd in enumerate(A.sets) if sd.used.any() and A.avg[k].E.size]
    in_fit = [k for k in range(len(A.sets)) if A.set_fit[k].in_fit]
    pts_fit = int(sum(A.sets[k].used.sum() for k in in_fit))
    ne = A.obs.neff
    sc = scatter_by_bin(A)
    bins = []
    for j, b in enumerate(F.bins):
        name = f"delta{b}"
        m = CS.ebin(A.obs.E) == b
        nef = float(np.median(ne[m])) if m.any() else np.nan
        lr = A.loo_range.get(name)
        bins.append(dict(bin=CS.bin_label(b), n_obs=int(F.nobs_bin[j]), sig_delta=float(F.sig_delta[j]),
                         profile68=_ci_of(F, name, "profile68"), profile95=_ci_of(F, name, "profile95"),
                         jack68=_ci_of(F, name, "jack68"), jack95=_ci_of(F, name, "jack95"),
                         loo=None if lr is None else [lr[0], lr[1], _lname(A, lr[2]), _lname(A, lr[3])],
                         median_neff=nef, floor_on_averages=FLOOR / np.sqrt(nef),
                         point_scatter_median=sc.get(int(b), (np.nan,) * 3)[0],
                         point_scatter_75=sc.get(int(b), (np.nan,) * 3)[1],
                         point_scatter_n=sc.get(int(b), (0, 0, 0))[2]))
    cnt = {w: sum(c.p[w] < CS.P_FLAG for c in A.cells) for w in CS.CELL_MODELS}
    cnt_drop = {w: sum(c.p[w] < CS.P_FLAG and w in c.drop for c in A.cells) for w in CS.CELL_MODELS}
    nz = len(A.cell_z)
    few = few_point(A)
    lr = A.loo_range.get("nu")
    return dict(
        corpus=A.corpus, sector=A.sector, sets=len(A.sets), sets_with_used_points=nused,
        sets_with_averages=len(with_avg), sets_in_fit=len(in_fit), points_used=int(e_rel.size),
        points_of_sets_in_fit=pts_fit, groups_in_fit=int(F.groups.size), observations_in_fit=int(F.nobs),
        sig_nu=F.sig_nu, sig_nu_profile68=_ci_of(F, "nu", "profile68"), sig_nu_profile95=_ci_of(F, "nu", "profile95"),
        sig_nu_jack68=_ci_of(F, "nu", "jack68"), sig_nu_jack95=_ci_of(F, "nu", "jack95"),
        sig_nu_loo=None if lr is None else [lr[0], lr[1], _lname(A, lr[2]), _lname(A, lr[3])],
        sig_nu_all_groups=A.fit_all.sig_nu, sig_beta=F.sig_beta, sig_beta_profile68=_ci_of(F, "beta", "profile68"),
        sig_beta_jack68=_ci_of(F, "beta", "jack68"),
        sig_nu_per_target={A.targets[t]: [Ft.sig_nu, _ci_of(Ft, "nu", "profile68"), int(Ft.groups.size)]
                           for t, Ft in A.per_target.items()},
        sig_delta_noslope=dict(zip([CS.bin_label(b) for b in A.fit_noslope.bins], A.fit_noslope.sig_delta.tolist())),
        bins=bins,
        fraction_points_raised=float(raised.mean()) if e_rel.size else np.nan,
        floor_on_averages_median=float(np.median(FLOOR / np.sqrt(ne))) if ne.size else np.nan,
        cells=len(A.cells), cells_flagged=cnt, cells_flagged_unflagged_by_one_drop=cnt_drop,
        cells_expected_by_chance=len(A.cells) * CS.P_FLAG,
        flagged_groups=[[_lname(A, g), float(nu), float(e), float(z)] for g, nu, e, z in A.flagged_groups],
        groups_tested=int(A.fit_all.groups.size), groups_expected_by_chance=A.fit_all.groups.size * P_CELLZ,
        gross=[[A.sets[k].label, A.targets[t], CS.bin_label(b)] for k, t, b in A.gross],
        cell_z_tested=nz, cell_z_flagged=sum(abs(c.z) > CS.Z_CELL for c in A.cell_z), cell_z_expected=nz * P_CELLZ,
        points_tested=A.n_points_tested, points_flagged=len(A.point_z),
        points_flagged_smooth=sum(not p.structure for p in A.point_z), points_expected=A.n_points_tested * P_POINT,
        few_point_sets=few["sets"], few_point_points=few["n"], few_point_flagged=len(few["flagged"]),
        few_point_expected=few["n"] * P_FEW,
        ranges=[[A.sets[r.set].label, A.targets[r.target], r.kind, r.lo, r.hi, float(np.expm1(r.dev)), r.z, r.note]
                for r in A.ranges],
        thin_correlation=list(A.rho_thin),
        rho_after_slope_median=float(np.nanmedian([s.rho for s in A.set_fit if s.n >= 4])),
        keep={t: [v[0], v[1]] for t, v in A.keep.items()},
        keep_summary=None if A.keep_analysis is None else keep_numbers(A.keep_analysis))


def keep_numbers(K: CS.Analysis) -> dict:
    F = K.fit
    return dict(sets=len(K.sets), sets_in_fit=sum(s.in_fit for s in K.set_fit), sig_nu=F.sig_nu,
                sig_nu_profile68=_ci_of(F, "nu", "profile68"), sig_nu_jack68=_ci_of(F, "nu", "jack68"),
                sig_beta=F.sig_beta,
                bins={CS.bin_label(b): [float(s), _ci_of(F, f"delta{b}", "profile68"), _ci_of(F, f"delta{b}", "jack68"),
                                        int(n)] for b, s, n in zip(F.bins, F.sig_delta, F.nobs_bin)},
                cells=len(K.cells), cells_flagged={w: sum(c.p[w] < CS.P_FLAG for c in K.cells)
                                                   for w in CS.CELL_MODELS},
                flagged_groups=[_lname(K, g) for g, *_ in K.flagged_groups],
                ranges=[[K.sets[r.set].label, r.kind, r.lo, r.hi, float(np.expm1(r.dev))] for r in K.ranges
                        if not r.note.startswith("below")])




def pairs(A: CS.Analysis, t: str, subs, dev_min: float = 0.03, z_min: float = 3.0) -> list:
    """Pairwise disagreements of the keep sets of a target: per factor-2 bin the mean log ratio of two sets'
    averages at their common thinned nodes, with their reported errors only (no σ_δ, no offsets). Rows where the
    ratio is off by more than ``dev_min`` at |z| > ``z_min``: (set a, set b, bin, log ratio, error, z, nodes)."""
    o = A.obs.take(A.obs.thin)
    ks = [k for k, sd in enumerate(A.sets) if sd.target == t and CS._sub(sd) in subs and (o.set == k).any()]
    out = []
    for i, a in enumerate(ks):
        for b in ks[i + 1:]:
            na, nb = o.take(o.set == a), o.take(o.set == b)
            common = np.intersect1d(na.node, nb.node)
            if not common.size:
                continue
            ia = np.searchsorted(na.node, common, sorter=np.argsort(na.node))
            ib = np.searchsorted(nb.node, common, sorter=np.argsort(nb.node))
            ia, ib = np.argsort(na.node)[ia], np.argsort(nb.node)[ib]
            r = na.y[ia] - nb.y[ib]
            w = 1.0 / (na.s[ia] ** 2 + nb.s[ib] ** 2)
            bb = CS.ebin(na.E[ia])
            for c in np.unique(bb):
                m = bb == c
                d = float(np.sum(w[m] * r[m]) / w[m].sum())
                e = float(np.sqrt(1.0 / w[m].sum()))
                if abs(np.expm1(d)) > dev_min and abs(d / e) > z_min:
                    out.append((a, b, int(c), d, e, d / e, int(m.sum())))
    return out


def few_point(A: CS.Analysis) -> dict:
    """The sets without an average in the fit (few points, or no overlap): each point's z against the consensus with
    the fitted σ's (offset 0 ± σ_ν). Flagged: |z| > ``Z_FEW``."""
    sets, n, flagged = 0, 0, []
    for k, (idx, x, dev, err, z) in A.point_all.items():
        if A.set_fit[k].in_fit or A.set_fit[k].n:
            continue
        ok = np.isfinite(z)
        if not ok.any():
            continue
        sets += 1
        n += int(ok.sum())
        for j in np.flatnonzero(np.abs(np.nan_to_num(z)) > CS.Z_FEW):
            flagged.append((k, float(x[j]), float(dev[j]), float(err[j]), float(z[j])))
    return dict(sets=sets, n=n, flagged=flagged)


def node_mu(A: CS.Analysis, t: int):
    """(E, μ̂, err) of the robust fit's node means on target t (relative to KD03, as ratios)."""
    o = A.obs
    E = np.array([o.E[o.node == n][0] for n in A.fit.nodes])
    tt = np.array([o.target[o.node == n][0] for n in A.fit.nodes])
    m = tt == t
    return E[m], np.exp(A.fit.m[m]), A.fit.m_err[m]


# --------------------------------------------------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------------------------------------------------

def _bins_with(E) -> list[int]:
    return sorted(set(CS.ebin(E).tolist()))


def _panel_grid(n, ncol=4, w=4.2, h=3.2):
    import matplotlib.pyplot as plt

    nrow = -(-n // ncol)
    fig, axs = plt.subplots(nrow, ncol, figsize=(w * ncol, h * nrow + 0.8), squeeze=False)
    for ax in axs.flat[n:]:
        ax.set_visible(False)
    return fig, axs.flat


def fig_point_errors(A: CS.Analysis):
    """Histograms of the used points' relative uncorrelated errors per factor-2 bin, by point and by set, per role."""
    E = np.concatenate([sd.x[sd.used] for sd in A.sets])
    rel = np.concatenate([sd.e[sd.used] / sd.y[sd.used] for sd in A.sets])
    role = np.concatenate([np.full(sd.used.sum(), sd.role) for sd in A.sets])
    wset = np.concatenate([np.full(sd.used.sum(), 1.0 / max(sd.used.sum(), 1)) for sd in A.sets])
    bins = _bins_with(E)
    fig, axs = _panel_grid(len(bins))
    h = np.geomspace(1e-4, 1.0, 41)
    b = CS.ebin(E)
    for ax, bb in zip(axs, bins):
        m = b == bb
        for r in ("stat", "total", "other"):
            q = m & (role == r)
            if not q.any():
                continue
            ax.hist(rel[q], h, histtype="step", lw=1.6, **ROLE_STYLE[r], label=f"{r}, by point ({q.sum()})")
            ax.hist(rel[q], h, weights=wset[q] * q.sum() / wset[q].sum(), histtype="step", lw=1.2, ls="--",
                    **ROLE_STYLE[r], label=f"{r}, by set (scaled)")
        ax.axvline(FLOOR, color="k", lw=1)
        ax.text(0.02, 0.97, f"{np.mean(rel[m] < FLOOR):.0%} of {m.sum()} points\nbelow the 2 % floor",
                transform=ax.transAxes, va="top", fontsize=8)
        ax.set_xscale("log")
        ax.set_title(f"{CS.bin_label(bb)} MeV", fontsize=10)
        ax.set_xlabel("relative error before the floor")
        ax.set_ylabel("points")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.6)
        ax.legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(0.0, 0.86), frameon=False)
    fig.suptitle(f"{A.corpus} {QUANTITY[A.sector]}: per-point relative uncorrelated errors of the used points, per "
                 "energy bin (black line: the 2 % floor)")
    fig.tight_layout()
    return fig


def fig_average_errors(A: CS.Analysis):
    """Histograms of the averages' relative errors per bin, and of the 2 % floor's effective value on them."""
    o = A.obs
    role = np.array([A.sets[k].role for k in o.set])
    bins = _bins_with(o.E)
    fig, axs = _panel_grid(len(bins))
    h = np.geomspace(1e-4, 1.0, 41)
    b = CS.ebin(o.E)
    for ax, bb in zip(axs, bins):
        m = b == bb
        for r in ("stat", "total", "other"):
            q = m & (role == r)
            if q.any():
                ax.hist(o.s[q], h, histtype="step", lw=1.6, **ROLE_STYLE[r], label=f"{r} ({q.sum()} averages)")
        ax.hist(FLOOR / np.sqrt(o.neff[m]), h, histtype="stepfilled", color="0.8", zorder=0,
                label="2 % floor on these averages\n(2 % / √N_eff)")
        ax.axvline(FLOOR, color="k", lw=1)
        ax.set_xscale("log")
        ax.set_title(f"{CS.bin_label(bb)} MeV", fontsize=10)
        ax.set_xlabel("relative error of the average")
        ax.set_ylabel("averages")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.6)
        ax.legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(0.0, 0.86), frameon=False)
    fig.suptitle(f"{A.corpus} {QUANTITY[A.sector]}: relative errors of the I(E) averages (pre-floor errors "
                 "propagated), per energy bin (black line: 2 %)")
    fig.tight_layout()
    return fig


def fig_map(A: CS.Analysis):
    """Target × energy-bin cells coloured by p under each error model."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap

    bins = sorted({c.bin for c in A.cells})
    ts = sorted({c.target for c in A.cells})
    order = ("model", "norm_delta", "norm", "unc")
    fig, axs = plt.subplots(2, 2, figsize=(2 * (2.5 + 0.9 * len(bins)), 2 * (1.6 + 0.75 * len(ts))), squeeze=False,
                            layout="constrained")
    bounds = [0, 1e-6, 1e-4, 1e-2, 0.05, 1.0]
    cmap = ListedColormap(["#67000d", "#cb181d", "#fc9272", "#fee0d2", "#f7f7f7"])
    nrm = BoundaryNorm(bounds, cmap.N)
    im = None
    for ax, which in zip(axs.flat, order):
        Z = np.full((len(ts), len(bins)), np.nan)
        for c in A.cells:
            i, j = ts.index(c.target), bins.index(c.bin)
            p = c.p[which]
            Z[i, j] = max(p, 1e-300) if np.isfinite(p) else np.nan
            txt = f"{c.nsets}" + (f"\n−{A.sets[c.drop[which][0]].label.split()[0]}" if which in c.drop else "")
            ax.text(j, i, txt, ha="center", va="center", fontsize=6, color="white" if p < 1e-4 else "black")
        im = ax.imshow(np.ma.masked_invalid(Z), cmap=cmap, norm=nrm, aspect="auto")
        ax.set_xticks(range(len(bins)), [CS.bin_label(b) for b in bins], rotation=30, ha="right", fontsize=7)
        ax.set_yticks(range(len(ts)), [R.stem_plain(A.targets[t]) for t in ts], fontsize=8)
        ax.set_xlabel("energy bin (MeV)", fontsize=8)
        ax.set_facecolor("0.85")
        n = sum(c.p[which] < CS.P_FLAG for c in A.cells)
        ax.set_title(f"{CS.CELL_MODEL_TEXT[which]}: {n} of {len(A.cells)} with p < {CS.P_FLAG}", fontsize=9)
    cb = fig.colorbar(im, ax=axs.ravel().tolist(), ticks=bounds, fraction=0.03)
    cb.ax.set_yticklabels(["0", "1e-6", "1e-4", "0.01", "0.05", "1"])
    cb.set_label("p-value of χ² (grey: no cell)")
    fig.suptitle(f"{A.corpus} {QUANTITY[A.sector]}: consistency per target and energy bin under four error models "
                 "(numbers: sets; −subentry: the one set whose removal brings p above 0.01)", fontsize=10)
    return fig


def fig_floors(A: CS.Analysis):
    """σ_δ per bin with profile and jackknife intervals and leave-one-group-out ranges, σ_ν, the measured per-point
    excess scatter, against the 2 % per-point floor and the 5 % default normalisation."""
    import matplotlib.pyplot as plt

    F, S = A.fit, summary(A)
    Ec = np.array([np.sqrt(CS.EDGES[b] * CS.EDGES[b + 1]) for b in F.bins])
    fig, ax = plt.subplots(figsize=(12, 7), layout="constrained")
    for i, (e, b) in enumerate(zip(Ec, S["bins"])):
        p, bt, lo = b["profile68"], b["jack68"], b["loo"]
        lab = i == 0
        if p:
            ax.plot([e / 1.04] * 2, [max(p[0], 1.2e-4), min(p[1], 1)], color="C0", lw=4,
                    label="σ_δ 68 % profile-likelihood interval" if lab else None)
        if bt:
            ax.plot([e * 1.04] * 2, [max(bt[0], 1.2e-4), min(bt[1], 1)], color="C2", lw=4,
                    label="σ_δ ± 1 SE, delete-one-group jackknife" if lab else None)
        if lo:
            ax.plot([e * 1.12] * 2, [max(lo[0], 1.2e-4), max(lo[1], 1.2e-4)], color="0.4", lw=1.5, marker="_", ms=8,
                    label="σ_δ range leaving one group out" if lab else None)
        ax.plot(e, max(b["sig_delta"], 1.2e-4), "o", color="C0", ms=7,
                label="σ_δ: scatter of a set's I(E) averages beyond their errors (set level, at the averaging "
                      "resolution; not a per-point floor)" if lab else None)
        if np.isfinite(b["point_scatter_median"]):
            ax.plot(e, max(b["point_scatter_median"], 1.2e-4), "s", mfc="white", mec="C3", ms=8, mew=1.5,
                    label="per-point excess scatter about the set's own local average (median; zero drawn at the bottom)" if lab else None)
            ax.plot(e, max(b["point_scatter_75"], 1.2e-4), "^", mfc="white", mec="C3", ms=7, mew=1.2,
                    label="per-point excess scatter (75th percentile)" if lab else None)
        ax.annotate(f"{b['n_obs']}", (e, 1.3e-4), ha="center", fontsize=7, color="0.4")
    p = S["sig_nu_profile68"]
    if p:
        ax.axhspan(max(p[0], 1e-4), p[1], color="C1", alpha=0.2, lw=0)
    ax.axhline(F.sig_nu, color="C1", lw=2, label=f"σ_ν: normalisation scatter between groups, robust "
               f"{_pct(F.sig_nu)} (band: 68 % profile)")
    ax.axhline(A.fit_all.sig_nu, color="C1", lw=1, ls=":", label=f"σ_ν with every group {_pct(A.fit_all.sig_nu)}")
    ax.axhline(NORM, color="C1", ls="--", lw=1.5, label="default normalisation 5 %")
    ax.axhline(FLOOR, color="k", ls="--", lw=1.5, label="current per-point floor 2 %")
    fa = np.array([b["floor_on_averages"] for b in S["bins"]])
    ax.plot(Ec, fa, "k_", ms=18, mew=2, label="2 % per-point floor on a median average (2 % / √N_eff)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 3)
    ax.set_xlabel("lab energy (MeV)")
    ax.set_ylabel("relative uncertainty")
    ax.set_title(f"{A.corpus} {QUANTITY[A.sector]}: data-driven scatter per factor-2 energy bin (grey numbers: "
                 "averages in the fit)")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.5, loc="upper left", ncol=2)
    return fig


def _palette(A: CS.Analysis, t: str):
    return R.Palette({A.sector: [sd.rec for sd in A.sets if sd.target == t]})


def fig_nu(A: CS.Analysis):
    """Per target: each set's offset ν̂ against the consensus of the fit without its group (ratio − 1), its
    reported normalisation as a grey bar; groups set apart in red."""
    import matplotlib.pyplot as plt

    F = A.fit
    flagged = {g for g, *_ in A.flagged_groups}
    by = {t: [k for k, s in enumerate(A.set_fit) if A.sets[k].target == t and s.n and np.isfinite(s.nu)]
          for t in A.targets}
    by = {t: sorted(ks, key=lambda k: A.sets[k].x[A.sets[k].used].min()) for t, ks in by.items() if ks}
    fig, axs = plt.subplots(len(by), 1, figsize=(16, 3.6 * len(by) + 1), squeeze=False, layout="constrained")
    for ax, (t, ks) in zip(axs[:, 0], by.items()):
        pal = _palette(A, t)
        for i, k in enumerate(ks):
            sd, s = A.sets[k], A.set_fit[k]
            ax.bar(i, 200 * sd.norm, bottom=-100 * sd.norm, width=0.6, color="0.92", zorder=0)
            ax.plot([i - 0.3, i + 0.3], [100 * sd.norm] * 2, color="0.45", lw=1)
            ax.plot([i - 0.3, i + 0.3], [-100 * sd.norm] * 2, color="0.45", lw=1)
            out = A.group_of(k) in flagged
            ax.errorbar(i, 100 * np.expm1(s.nu), 100 * s.nu_err * np.exp(s.nu), marker="o",
                        color="#c00000" if out else pal.of(sd.rec), mfc="white" if out else pal.of(sd.rec), ms=6,
                        capsize=2, zorder=3)
        ax.axhspan(-100 * CS.Z_SET * F.sig_nu, 100 * CS.Z_SET * F.sig_nu, color="C1", alpha=0.08, lw=0)
        ax.axhline(0, color="0.5", lw=0.8)
        ax.set_xticks(range(len(ks)), [A.sets[k].label for k in ks], rotation=35, ha="right", fontsize=7)
        ax.set_xlim(-0.6, len(ks) - 0.4)
        ax.set_ylabel("ν̂ (%)")
        ti = A.targets.index(t)
        st = A.per_target.get(ti)
        ax.set_title(f"{R.stem_plain(t)}: offsets against the others (fit without the set's group); grey bars: "
                     f"reported normalisation ±; orange band ± {CS.Z_SET:g} σ_ν; red open: set apart"
                     + (f"; σ_ν of this target alone {_pct(st.sig_nu)}" if st else ""), fontsize=9)
        ax.grid(alpha=0.25, axis="y")
    fig.suptitle(f"{A.corpus} {QUANTITY[A.sector]}: data-driven normalisation offsets per set (robust σ_ν = "
                 f"{_pct(F.sig_nu)}), sets by lowest used energy")
    return fig


def _windows(A: CS.Analysis, t: str):
    """The target's window and band ranges [(lo, hi, label)], merged over its sets."""
    from . import band as B

    out = set()
    for sd in A.sets:
        if sd.target != t:
            continue
        win = (sd.rec.get("regions") or {}).get("windows") or {}
        for lo, hi in win.get("int") or []:
            out.add((float(lo), float(hi), "W_int (not used)"))
        for lo, hi in win.get("int_check") or []:
            out.add((float(lo), float(hi), "int_check band"))
        try:
            for lo, hi in B.ranges(sd.rec):
                out.add((float(lo), float(hi), "window band"))
        except Exception:  # noqa: BLE001
            pass
    return sorted(out)


def fig_target(A: CS.Analysis, t: str):
    """One target: r = σ / σ_KD03 of every used set, its averages, the robust consensus, point outliers ringed,
    flagged ranges and window bands as labelled bars; below, each set's residual from the others' consensus after
    its own offset and slope."""
    import matplotlib.pyplot as plt

    ti = A.targets.index(t)
    ks = [k for k, sd in enumerate(A.sets) if sd.target == t]
    pal = _palette(A, t)
    ncol = max(1, -(-(len(ks) + 7) // 30))
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(17 + 3.6 * ncol, 12), sharex=True, layout="constrained",
                                  gridspec_kw=dict(height_ratios=(3, 2)))
    flagged = {g for g, *_ in A.flagged_groups}
    order = sorted(ks, key=lambda k: -A.sets[k].x.size)
    res = {}
    for z, k in enumerate(order):
        sd, av = A.sets[k], A.avg[k]
        col = pal.of(sd.rec)
        r, er = sd.y / sd.K, sd.e / sd.K
        many = sd.x.size > 300
        u = sd.used
        lab = f"{sd.label} ({u.sum()} of {sd.x.size} pt used)" + (" [set apart]" if A.group_of(k) in flagged else "")
        ax.errorbar(sd.x[u], r[u], er[u], ls="none", marker="o", ms=1.5 if many else 4, lw=0.4 if many else 0.8,
                    color=col, mfc=col, mec=col, zorder=3 + z * 0.01, label=lab)
        if (~u).any():
            ax.plot(sd.x[~u], r[~u], ls="none", marker="o", ms=4.5, mfc="white", mec=col, mew=0.9, alpha=1.0,
                    zorder=4 + z * 0.01)
        if av.E.size:
            out = np.isin(CS.ebin(av.E), [b for kk, _, b in A.gross if kk == k]) | (A.group_of(k) in flagged)
            for mm, face in ((~out, col), (out, "white")):
                if mm.any():
                    ax.errorbar(av.E[mm], av.r[mm], (av.r * av.s)[mm], ls="none", marker="D", ms=5, mfc=face, mec="k",
                                mew=0.6, color=col, lw=1.2, zorder=20)
        E, dv, de, apart = CS.residual_series(A, k)
        if E.size:
            res[k] = (E, dv, de, apart, col)
    E, mu, mue = node_mu(A, ti)
    if E.size:
        ax.plot(E, mu, color="k", lw=2, marker="_", ms=10, zorder=25, label="consensus μ̂ at the nodes (robust fit)")
    for p in A.point_z:
        sd = A.sets[p.set]
        if sd.target == t:
            ax.plot(sd.x[p.i], sd.y[p.i] / sd.K[p.i], ls="none", marker="o", ms=13, mfc="none", mec="red", mew=1.6,
                    zorder=30)
    ax.plot([], [], ls="none", marker="o", ms=10, mfc="none", mec="red", mew=1.6,
            label=f"point outlier (|z| > {CS.Z_POINT:g})")
    ax.plot([], [], ls="none", marker="o", ms=5, mfc="white", mec="0.3", label="not used (W_int, band, default-use range)")
    ax.plot([], [], ls="none", marker="D", mfc="0.6", mec="k", label="I(E) average of a set")
    ax.plot([], [], ls="none", marker="D", mfc="white", mec="k", label="average set apart from the fit")
    ax.axhline(1, color="0.6", lw=0.8)
    ax.set_xscale("log")
    ax.set_ylabel("σ / σ_KD03")
    xs = np.concatenate([A.sets[k].x for k in ks])
    ax.set_xlim(xs.min() / 1.3, xs.max() * 1.3)
    rr = np.concatenate([A.sets[k].y[A.sets[k].used] / A.sets[k].K[A.sets[k].used] for k in ks] or [np.ones(1)])
    lo, hi = np.percentile(rr, [0.2, 99.5]) if rr.size else (0.9, 1.1)
    lo, hi = min(lo, 0.9) - 0.03, max(hi, 1.1) + 0.03
    # labelled bars above the data: window bands, then flagged ranges
    wins = _windows(A, t)
    rgs = [g for g in A.ranges if g.target == ti and not g.note.startswith("below")]
    by_set = {}
    for g in rgs:
        by_set.setdefault(g.set, []).append(g)
    kinds = sorted({lab for *_, lab in wins})
    rows = len(kinds) + len(by_set)
    step = (hi - lo) * 0.03
    top = hi + step * (rows + 1)
    for i, kind in enumerate(kinds):
        y = hi + step * (i + 1)
        segs = [(a, b) for a, b, lab in wins if lab == kind]
        for a, b in segs:
            ax.plot([a, b], [y, y], color="0.35", lw=3, solid_capstyle="butt", zorder=40)
        ax.text(max(b for _, b in segs) * 1.03, y, kind, fontsize=6.5, va="center", color="0.25", zorder=40)
    for i, (k, gs) in enumerate(sorted(by_set.items(), key=lambda v: min(g.lo for g in v[1]))):
        y = hi + step * (len(kinds) + i + 1)
        for g in gs:
            a, b = (g.lo / 1.01, g.hi * 1.01) if g.hi > g.lo else (g.lo / 1.02, g.hi * 1.02)
            ax.plot([a, b], [y, y], color="#c00000", lw=3, solid_capstyle="butt", zorder=40)
        big = max(gs, key=lambda g: abs(g.dev))
        right = max(g.hi for g in gs) < xs.max() / 6
        ax.text(max(g.hi for g in gs) * 1.03 if right else min(g.lo for g in gs) / 1.03, y,
                f"{A.sets[k].label}: {len(gs)} range{'s' * (len(gs) > 1)}, largest {_dev(big.dev)} ({big.kind})",
                ha="left" if right else "right", fontsize=6.5, va="center", color="#c00000", zorder=40)
    if rows:
        ax.axhline(hi, color="0.7", lw=0.6)
    ax.set_ylim(lo, top + step)
    ax.grid(alpha=0.25, which="both")
    ax.set_title(f"{A.corpus}: {QUANTITY[A.sector]} on {R.stem_label(t)} relative to KD03 (error bars: y_err / KD03; "
                 f"averages: propagated); bars above the data: grey window bands, red flagged ranges per set (smooth region)\n"
                 f"{A.I_note.get(t) or 'I(E) = max(0.05E, 5D(E))'}", fontsize=10)
    ax.legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(1.005, 1.0), frameon=False, ncol=ncol,
              title="subentry author year (used points)", title_fontsize=7)
    # residuals; y range from the sets kept in the fit, the others clipped and named
    keep_v = np.concatenate([100 * np.expm1(v[1][~v[3]]) for k, v in res.items() if A.group_of(k) not in flagged]
                            or [np.zeros(1)])
    yl = max(3.0, 1.3 * float(np.percentile(np.abs(keep_v), 98))) if keep_v.size else 10.0
    clipped = []
    for k, (E, dv, de, apart, col) in res.items():
        y = 100 * np.expm1(dv)
        ye = 100 * de * np.exp(dv)
        if np.any(np.abs(y) > yl):
            clipped.append(A.sets[k].label.split()[0])
        yc = np.clip(y, -yl * 0.98, yl * 0.98)
        ax2.errorbar(E, yc, ye, ls="-", lw=0.8, marker="D", ms=5, color=col, mfc=col, mec="k", mew=0.5, capsize=2)
        c = np.abs(y) > yl
        if c.any():
            ax2.plot(E[c], yc[c], ls="none", marker="^" if y[c].mean() > 0 else "v", ms=9, color=col, mec="k")
    xu = np.concatenate([A.sets[k].x[A.sets[k].used] for k in ks] or [xs])
    Ef = np.geomspace(xu.min(), xu.max(), 200)
    sdl = A.fit.delta_of(Ef)
    ax2.fill_between(Ef, -100 * sdl, 100 * sdl, color="0.85", lw=0, label="± σ_δ (robust fit)")
    ax2.axhline(0, color="0.5", lw=0.8)
    ax2.set_ylim(-yl, yl)
    ax2.set_ylabel("ratio to the others − 1 (%)")
    ax2.set_xlabel("lab energy (MeV)")
    ax2.set_title("each set's averages (every second node) against the consensus of the fit without its group, after "
                  "its own offset and slope; error bars: its error ⊕ σ_δ ⊕ the consensus error"
                  + (f"\nclipped at ± {yl:.0f} % (triangles): {', '.join(clipped)}" if clipped else ""), fontsize=9)
    ax2.grid(alpha=0.25, which="both")
    ax2.legend(fontsize=8, loc="upper left")
    return fig


def fig_coverage(A: CS.Analysis, t: str):
    """Energy coverage of the target's used sets (bars), the keep list in colour, and the energies the keep list
    leaves uncovered (red, bottom row)."""
    import matplotlib.pyplot as plt

    ks = [k for k, sd in enumerate(A.sets) if sd.target == t and A.cover.get(k)]
    keep = set(A.keep.get(t, ([], ""))[0])
    ks = sorted(ks, key=lambda k: (CS._sub(A.sets[k]) not in keep, A.cover[k][0][0]))
    pal = _palette(A, t)
    flagged = {g for g, *_ in A.flagged_groups}
    fl_sets = {g.set for g in A.ranges if not g.note.startswith("below")}
    fig, ax = plt.subplots(figsize=(13, 1.2 + 0.22 * (len(ks) + 2)), layout="constrained")
    kept_cov = []
    for i, k in enumerate(ks):
        sd = A.sets[k]
        kp = CS._sub(sd) in keep
        for a, b in A.cover[k]:
            ax.plot([a, max(b, a * 1.01)], [i, i], lw=6 if kp else 3, solid_capstyle="butt",
                    color=pal.of(sd.rec) if kp else "0.7")
            if kp:
                kept_cov.append((a, max(b, a * 1.01)))
        mark = (" [set apart]" if A.group_of(k) in flagged else "") + (" [flagged range]" if k in fl_sets else "")
        ax.text(1.0, i, f" {sd.label}{mark}", transform=ax.get_yaxis_transform(), fontsize=7, va="center",
                color="k" if kp else "0.4")
    allc = sorted(v for k in ks for v in A.cover[k])
    lo, hi = (min(a for a, _ in allc), max(b for _, b in allc)) if allc else (1, 2)
    gaps = _gaps(kept_cov, lo, hi)
    y = len(ks)
    for a, b in gaps:
        ax.plot([a, b], [y, y], lw=6, color="#c00000", solid_capstyle="butt")
    ax.text(1.0, y, " not covered by the keep list", transform=ax.get_yaxis_transform(), fontsize=7, va="center",
            color="#c00000")
    ax.set_xscale("log")
    ax.set_yticks([])
    ax.set_ylim(len(ks) + 0.8, -0.8)
    ax.set_xlabel("lab energy (MeV)")
    who = A.keep.get(t, ([], ""))[1]
    ax.set_title(f"{R.stem_plain(t)}: used energy ranges per set; thick coloured: keep list ({who or 'none'})",
                 fontsize=10)
    ax.grid(alpha=0.25, which="both", axis="x")
    return fig


def _gaps(rs, lo, hi):
    """The parts of [lo, hi] not covered by the ranges rs."""
    out, cur = [], lo
    for a, b in sorted(rs):
        if a > cur * 1.001:
            out.append((cur, a))
        cur = max(cur, b)
    if cur < hi / 1.001:
        out.append((cur, hi))
    return out


def _num(v, quantity) -> str:
    if not np.isfinite(v):
        return "–"
    if quantity == "angle":
        return f"{v:.2g}°"
    return f"{1e3 * v:.3g} keV" if v < 1 else f"{v:.3g} MeV"


def fig_resolution(A: CS.Analysis):
    """Per factor-2 bin: ΔE/E of the reported energy columns (rows in the sets' used ranges), resolution and
    uncertainty apart, and the number of used sets with points in the bin that report no energy column."""
    E_all = np.concatenate([sd.x[sd.used] for sd in A.sets])
    bins = _bins_with(E_all)
    fig, axs = _panel_grid(len(bins))
    h = np.geomspace(1e-5, 1.0, 41)
    style = {"resolution": dict(color="#1f77b4"), "uncertainty": dict(color="#d62728")}
    for ax, bb in zip(axs, bins):
        nsets = nothing = 0
        vals = {"resolution": [], "uncertainty": []}
        for sd, (items, _) in zip(A.sets, A.resolution):
            if not (CS.ebin(sd.x[sd.used]) == bb).any():
                continue
            nsets += 1
            en = [i for i in items if i.quantity == "energy"]
            if not en:
                nothing += 1
            for i in en:
                rel = i.rel if i.E.size else np.full(1, i.rel_med)
                Ei = i.E if i.E.size else np.full(1, np.median(sd.x[sd.used]))
                vals[i.kind] += list(rel[(CS.ebin(Ei) == bb) & np.isfinite(rel) & (rel > 0)])
        for k, v in vals.items():
            if v:
                ax.hist(v, h, histtype="step", lw=1.6, **style[k], label=f"{k} ({len(v)} rows)")
        ax.text(0.02, 0.97, f"{nothing} of {nsets} sets\nreport no energy column", transform=ax.transAxes, va="top",
                fontsize=8)
        ax.set_xscale("log")
        ax.set_title(f"{CS.bin_label(bb)} MeV", fontsize=10)
        ax.set_xlim(1e-5, 1)
        ax.set_xlabel("ΔE / E (as reported: FW or HW per label)")
        ax.set_ylabel("rows")
        ax.set_ylim(0, max(ax.get_ylim()[1], 1) * 1.6)
        if any(vals.values()):
            ax.legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(0.0, 0.86), frameon=False)
    fig.suptitle(f"{A.corpus} {QUANTITY[A.sector]}: reported incident-energy resolution and uncertainty "
                 "(EXFOR columns), per energy bin")
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------------------------------------------------
# the page
# --------------------------------------------------------------------------------------------------------------------

def _table(head, rows, cls="") -> str:
    h = "".join(f"<th>{esc(x)}</th>" for x in head)
    b = "".join("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in rows)
    return f"<table class='{cls}'><tr>{h}</tr>{b}</table>"


def _sigma_rows(F: CS.Fit, A: CS.Analysis | None, S: dict | None = None):
    """Rows: parameter, value, 68 % profile, 68 % jackknife, 95 % profile, leave-one-group-out range."""
    rows = []
    names = F.names()
    for i, (name, v) in enumerate(zip(names, F.values())):
        lab = ("σ_ν (normalisation, between groups)" if name == "nu" else
               "σ_β (slope per factor 2, between sets)" if name == "beta" else
               f"σ_δ {CS.bin_label(int(name[5:]))} MeV ({int(F.nobs_bin[i - 1 - int(F.slope)])} averages)")
        lr = A.loo_range.get(name) if A is not None else None
        lo = "–" if lr is None else (f"{_pct(lr[0], 2)} (without {esc(_lname(A, lr[2]))}) – {_pct(lr[1], 2)} "
                                     f"(without {esc(_lname(A, lr[3]))})")
        extra = []
        if S is not None and name.startswith("delta"):
            b = next(x for x in S["bins"] if x["bin"] == CS.bin_label(int(name[5:])))
            extra = [_pct(b["point_scatter_median"], 2) + " / " + _pct(b["point_scatter_75"], 2)]
        rows.append([lab, f"<b>{_pct(v, 2)}</b>", _ci(_ci_of(F, name, "profile68"), 2),
                     _ci(_ci_of(F, name, "jack68"), 2), _ci(_ci_of(F, name, "profile95"), 2),
                     f"<span class=small>{lo}</span>"] + extra)
    return rows


def write(A: CS.Analysis, out: Path) -> Path:
    """Figures under ``out/<corpus>/<sector>/`` and the page ``out/<corpus>/<sector>.html``; the summary as JSON."""
    import matplotlib.pyplot as plt

    out = Path(out)
    fdir = out / A.corpus / A.sector
    fdir.mkdir(parents=True, exist_ok=True)
    rel = f"{A.sector}/"

    def save(fig, name):
        fig.savefig(fdir / name, dpi=110)
        plt.close(fig)
        return f"<img class=fig src='{rel}{name}'>"

    S = summary(A)
    (fdir / "summary.json").write_text(json.dumps(S, indent=1, default=float))
    F = A.fit
    q = QUANTITY[A.sector]
    tfig = {t: f"target_{t}.png" for t in A.targets}
    tl = lambda t: f"<a href='#{t}'>{R.stem_plain(t)}</a>"  # noqa: E731
    h = [f"<!DOCTYPE html><html><head><meta charset=utf-8><title>{esc(A.corpus)} {esc(q)}: floors and "
         f"consistency</title><style>{CSS}</style></head><body>",
         f"<h1>{esc(A.corpus)} {esc(q)}: error floors and consistency of the data sets</h1>",
         "<p class=muted>A review aid computed from the curated data; nothing in the data changes. Floors and cuts "
         "are decided afterwards. Deviations and offsets are ratios minus one.</p>"]

    # 0 headline
    h.append("<h2>0. Headline</h2><ul>")
    cf, ce = S["cells_flagged"], S["cells_flagged_unflagged_by_one_drop"]
    lr = S["sig_nu_loo"]
    pt = ", ".join(f"{R.stem_plain(t)} {_pct(v[0])} ({v[2]} groups)" for t, v in S["sig_nu_per_target"].items())
    for li in (
        f"<b>Coverage.</b> {S['sets_with_used_points']} sets have used points; {S['sets_with_averages']} give at "
        f"least one I(E) average (the others have too few points or too short a range); <b>{S['sets_in_fit']} "
        f"sets in {S['groups_in_fit']} normalisation groups</b> share averages with another group and enter the fit "
        f"({S['observations_in_fit']} thinned averages; {S['points_of_sets_in_fit']} of {S['points_used']} used "
        f"points). The fit says nothing about the other sets' offsets; their points are checked one by one against "
        f"the consensus (section 7, {S['few_point_sets']} sets).",
        f"<b>Normalisation.</b> Robust σ_ν = <b>{_pct(F.sig_nu)}</b> (68 % profile {_ci(S['sig_nu_profile68'])}, "
        f"jackknife over groups {_ci(S['sig_nu_jack68'])}; leaving one group out "
        + ("–" if lr is None else f"{_pct(lr[0])} – {_pct(lr[1])}") + f") after setting apart "
        f"{len(S['flagged_groups'])} group(s) whose offsets are beyond {CS.Z_SET:g}σ: "
        + ("; ".join(f"{esc(n)} {_deve(v, e)}" for n, v, e, _ in S["flagged_groups"]) or "none")
        + f". With every group σ_ν = {_pct(S['sig_nu_all_groups'])}. Per target: {pt}. So: most groups agree within "
        f"about {_pct(F.sig_nu)} (per target {min(v[0] for v in S['sig_nu_per_target'].values()) * 100:.1f}–"
        f"{max(v[0] for v in S['sig_nu_per_target'].values()) * 100:.1f} %), plus the few set apart.",
        f"<b>Energy dependence.</b> σ_β = {_pct(F.sig_beta, 2)} per factor 2 in energy between sets (68 % "
        f"{_ci(S['sig_beta_profile68'], 2)}); after each set's slope the median lag-1 autocorrelation of its "
        f"residuals is {S['rho_after_slope_median']:.2f}.",
        "<b>σ_δ</b> (section 5) is the scatter of a set's I(E) averages beyond their reported errors and its offset "
        "and slope: set level, at the averaging resolution, not a per-point floor. The measured per-point excess "
        "scatter about each set's own local average is the per-point number (section 5).",
        f"<b>Cells</b> ({S['cells']} target × bin; about {S['cells_expected_by_chance']:.1f} below p = 0.01 by "
        f"chance): <b>{cf['model']}</b> flagged under the fitted model ({ce['model']} of them unflagged by dropping "
        f"one set), <b>{cf['norm_delta']}</b> under reported normalisations + σ_δ ({ce['norm_delta']} by one drop). "
        f"For context: {cf['norm']} with the reported normalisations only, {cf['unc']} with the uncorrelated errors "
        "only; the last mostly reflects the small pre-floor errors.",
        f"<b>Outliers</b> (found vs expected by chance): set × bin cells {S['cell_z_flagged']} vs "
        f"{S['cell_z_expected']:.1f}; points {S['points_flagged']} vs {S['points_expected']:.1f} "
        f"({S['points_flagged_smooth']} in the smooth region); few-point sets' points {S['few_point_flagged']} vs "
        f"{S['few_point_expected']:.1f}. Flagged ranges per set: section 7.",
    ):
        h.append(f"<li>{li}</li>")
    h.append("</ul>")

    # 1 current floors
    h.append("<h2>1. Current floors and what they mean</h2>")
    h.append(f"<p>Per point: the uncorrelated error is raised to {FLOOR:.0%} of the value "
             f"(<code>elm_evaluation.REL_ERR_FLOOR</code>). Per set: a normalisation of {NORM:.0%} where none is "
             f"reported (<code>decisions.DEFAULT_NORM</code>). On an average of N_eff points the point floor becomes "
             f"{FLOOR:.0%}/√N_eff: median <b>{_pct(S['floor_on_averages_median'], 2)}</b> over this sector's averages. "
             f"The floor raises <b>{_pct(S['fraction_points_raised'])}</b> of the {S['points_used']} used points.</p>")
    rows = []
    for k, sd in enumerate(A.sets):
        u = sd.used
        if not u.any():
            continue
        av = A.avg[k]
        rows.append([esc(sd.label), R.stem_plain(sd.target), sd.role, str(u.sum()),
                     _pct(np.median(sd.e[u] / sd.y[u]), 2), _pct(np.mean(sd.e[u] / sd.y[u] < FLOOR), 0),
                     str(av.E.size), f"{np.median(av.neff):.0f}" if av.E.size else "–",
                     _pct(np.median(av.s), 2) if av.E.size else "–"])
    h.append("<details><summary>per set: points, errors, averages</summary>"
             + _table(["set", "target", "role", "used points", "median rel. error", "points below 2 %",
                       "averages", "median N_eff", "median error of its averages"], rows) + "</details>")

    # 2 error distributions
    h.append("<h2>2. Uncorrelated point-by-point errors</h2>")
    h.append("<p>Relative errors before the floor of the used points, per factor-2 energy bin, by role (stat: "
             "counting statistics; total: the authors' combined per-point error). By set: each set's points weighted "
             "1/n. Below: the same for the averages, with the floor's effective value on them.</p>")
    h.append(save(fig_point_errors(A), "errors_points.png"))
    h.append(save(fig_average_errors(A), "errors_averages.png"))

    # 3 systematics table
    h.append("<h2>3. Reported systematics and the data-driven offsets</h2>")
    h.append(f"<p>ν̂: the set's offset against the consensus of the fit without its normalisation group (flat prior; "
             f"a group's sets share one ν in the fit, here each set's own against the others). Red: its group is set "
             f"apart (|ν| / √(σ_ν² + err²) &gt; {CS.Z_SET:g}); bold: |ν̂| above the reported normalisation. Sets "
             "without ν̂ share no average with another group.</p>")
    flagged = {g for g, *_ in A.flagged_groups}
    rows = []
    for k, sd in enumerate(A.sets):
        s = A.set_fit[k]
        if not sd.used.any():
            continue
        nus = _deve(s.nu, s.nu_err) if s.n else "–"
        if s.n and A.group_of(k) in flagged:
            nus = f"<b style='color:#c00'>{nus}</b>"
        elif s.n and abs(np.expm1(s.nu)) > sd.norm:
            nus = f"<b>{nus}</b>"
        rows.append([esc(sd.label), R.stem_plain(sd.target), esc(sd.group), _pct(sd.norm), esc(sd.norm_kind),
                     f"<span class=small>{esc(textwrap.shorten(sd.norm_text, 120))}</span>",
                     f"<span class=small>{esc(textwrap.shorten(sd.other_sys, 140))}</span>", nus,
                     "" if not s.n or not sd.norm else f"{np.expm1(s.nu) / sd.norm:+.2f}"])
    h.append(_table(["set", "target", "norm. group", "reported normalisation", "source", "source text",
                     "other stated systematics", "ν̂ (data)", "ν̂ / reported"], rows))
    h.append(save(fig_nu(A), "nu.png"))

    # 4 consistency map
    h.append("<h2>4. Consistency per target and energy bin</h2>")
    h.append(f"<p>A cell is a target × factor-2 energy bin; χ² of every used set's log r̄ (every second node, nodes "
             f"with 2 or more groups) about one free mean per node, dof = averages − nodes, under four error models: "
             f"the fitted model (reported errors, σ_δ, σ_ν fully correlated within a group, σ_β slope within a set), "
             f"reported normalisations + σ_δ, reported normalisations only, reported uncorrelated errors only. With "
             f"{S['cells']} cells about {S['cells_expected_by_chance']:.1f} fall below p = {CS.P_FLAG} by chance. For "
             "each flagged cell: the one set whose removal brings p above 0.01, if there is one.</p>")
    h.append(save(fig_map(A), "map.png"))
    rows = []
    for c in sorted(A.cells, key=lambda c: c.p["model"]):
        if not any(c.p[w] < CS.P_FLAG for w in ("model", "norm_delta")):
            continue
        rows.append([tl(A.targets[c.target]), CS.bin_label(c.bin), str(c.nsets), str(c.dof)]
                    + [f"{c.p[w]:.1e}" + (f" (without {esc(A.sets[c.drop[w][0]].label)}: {c.drop[w][1]:.2f})"
                                          if w in c.drop else "") for w in ("model", "norm_delta", "norm", "unc")]
                    + [_pct(c.tau)])
    h.append("<p>Cells flagged under the fitted model or reported normalisations + σ_δ:</p>" + _table(
        ["target", "bin (MeV)", "sets", "dof", "p fitted model", "p norm. + σ_δ", "p norm.", "p uncorrelated",
         "τ (uncorrelated)"], rows))

    # 5 floors
    h.append("<h2>5. Data-driven scatter</h2>")
    h.append(f"<p>Model: log r̄_kj = m_j + ν_g(k) + β_k x_kj + d_kj + ε_kj; m_j free per node (the consensus), ν_g ~ "
             f"N(0, σ_ν²) per normalisation group, β_k ~ N(0, σ_β²) a slope per set in x = log2 E (centred on the "
             f"set), d_kj ~ N(0, σ_δ²) per node with one σ_δ per factor-2 bin, ε the reported error. Restricted "
             f"maximum likelihood over {F.nobs} averages of {F.sets.size} sets in {F.groups.size} groups at "
             f"{F.nodes.size} nodes, after the pre-clean and the robust exclusion (section 7). Intervals: profile "
             f"likelihood (roots of Δ(−2 log L) = 1 and 3.84) and the delete-one-group jackknife (value ± 1 SE "
             f"over {F.groups.size} leave-one-group-out fits), which keeps any correlation within a group together; a "
             "bootstrap with replacement would duplicate groups, and a duplicate agrees with its copy at every node, "
             "which biases σ_δ low. A lower bound at zero reads as an upper limit. The last column: "
             "the measured excess scatter of the raw points about their own set's local average (median / 75 % over "
             "the points of sets in the fit), the honest estimate of an uncorrelated per-point floor.</p>")
    h.append(_table(["parameter", "value", "68 % profile", "68 % jackknife (± 1 SE)", "95 % profile",
                     "leaving one group out (min – max)", "per-point excess scatter (median / 75 %)"],
                    [r + ([""] if len(r) == 6 else []) for r in _sigma_rows(F, A, S)]))
    h.append(save(fig_floors(A), "floors.png"))
    rows = [[R.stem_plain(A.targets[t]), str(Ft.groups.size), _pct(Ft.sig_nu), _ci(_ci_of(Ft, "nu", "profile68"))]
            for t, Ft in A.per_target.items()]
    h.append("<p>σ_ν per target (each target fitted alone, its own σ_δ's):</p>"
             + _table(["target", "groups", "σ_ν", "68 % profile"], rows))
    Fn = A.fit_noslope
    h.append("<p>Without the per-set slopes σ_δ would be: " + ", ".join(
        f"{CS.bin_label(b)} {_pct(s, 2)}" for b, s in zip(Fn.bins, Fn.sig_delta)) + f" (σ_ν {_pct(Fn.sig_nu)}).</p>")
    rows = []
    for ti, t in enumerate(A.targets):
        E, mu, mue = node_mu(A, ti)
        if not E.size:
            continue
        b = CS.ebin(E)
        rows.append([R.stem_plain(t)] + [
            (f"{100 * (np.average(mu[b == bb], weights=1 / mue[b == bb] ** 2) - 1):+.1f} %" if (b == bb).any()
             else "") for bb in F.bins])
    h.append("<p>The consensus relative to KD03 (μ̂ − 1, weighted mean of the node means per bin): an offset common "
             "to every set of a target lands here, not in the offsets.</p>"
             + _table(["target"] + [CS.bin_label(b) for b in F.bins], rows))

    # 6 energy dependence and the targets
    h.append("<h2>6. Energy-dependent systematics and the targets</h2>")
    h.append(f"<p>Per set against the consensus of the fit without its group: its slope β̂ per factor 2 in energy "
             f"(prior N(0, σ_β²)), and the lag-1 autocorrelation ρ of its residuals after offset and slope (z = ρ√n). "
             f"Knees: a hinge (a departure starting at some energy, above or below) against a constant, Δχ² &gt; 25 "
             f"and a departure above 2 % at the end. Bold: |β̂ / error| or z_ρ above {CS.Z_DRIFT:g}.</p>")
    rows = []
    for s in sorted([s for s in A.set_fit if s.n >= 4], key=lambda s: -np.nan_to_num(abs(s.z_beta))):
        fl = abs(np.nan_to_num(s.z_beta)) > CS.Z_DRIFT or np.nan_to_num(s.z_rho) > CS.Z_DRIFT
        sd = A.sets[s.set]
        kn = [kk for kk in A.knees if kk.set == s.set]
        rows.append([("<b>" if fl else "") + esc(sd.label) + ("</b>" if fl else ""), tl(sd.target), str(s.n),
                     _deve(s.beta, s.beta_err, 2), f"{s.z_beta:+.1f}", f"{s.rho:+.2f}", f"{s.z_rho:+.1f}",
                     "; ".join(f"{kk.side} {kk.E:.3g} MeV: {_dev(kk.dev_end)} at the end (Δχ² {kk.dchi2:.0f})"
                               for kk in kn)])
    h.append("<details><summary>slopes, autocorrelation and knees per set</summary>"
             + _table(["set", "target", "averages", "slope per factor 2", "z slope", "ρ after slope", "z ρ", "knee"],
                      rows) + "</details>")
    for t in A.targets:
        h.append(f"<h3 id='{t}'>{R.stem_plain(t)}</h3>" + save(fig_target(A, t), tfig[t]))

    # 7 outliers
    h.append("<h2>7. Outliers</h2>")
    h.append(f"<p><b>Cleaning, in order.</b> (1) Pre-clean: a set × bin cell whose mean deviation from the others has "
             f"|z| &gt; {CS.Z_GROSS:g} with σ_δ capped at 3 × its median over the bins (so that a bin a gross cell "
             f"inflates does not hide it) is set apart from the fit, the worst first, refitting after each. (2) Robust "
             f"exclusion (heavy-tailed offsets): a group whose offset against the fit without it has |ν| / √(σ_ν² + "
             f"err²) &gt; {CS.Z_SET:g} is set apart, the worst first, refitting after each. Both stay in the cell "
             f"tests and are tested below like every other set. {S['groups_tested']} groups tested: about "
             f"{S['groups_expected_by_chance']:.1f} beyond {CS.Z_SET:g}σ by chance.</p>")
    rows = [[esc(n), _deve(v, e), f"{z:+.1f}"] for n, v, e, z in S["flagged_groups"]]
    h.append("<h3>Groups set apart (robust)</h3>" + _table(["sets of the group", "offset against the others", "z"],
                                                           rows))
    if A.gross:
        rows = [[esc(A.sets[k].label), tl(A.targets[t]), CS.bin_label(b)] + next(
            ([str(c.n), _deve(c.dev, c.err), f"{c.z:+.1f}"] for c in A.cell_z if (c.set, c.target, c.bin) == (k, t, b)),
            ["", "", ""]) for k, t, b in A.gross]
        h.append("<h3>Cells set apart (pre-clean)</h3>" + _table(["set", "target", "bin (MeV)", "averages",
                                                                  "deviation", "z"], rows))
    h.append(f"<h3>Flagged ranges ({len(A.ranges)})</h3><p class=small>Points: a point with |z| &gt; "
             f"{CS.Z_POINT:g} joined with its neighbours of the same sign and |z| &gt; 2. Bins: a set × bin cell with "
             f"|z| &gt; {CS.Z_CELL:g} joined with adjacent bins of the same sign and |z| &gt; 2. Knee: the departing "
             "range of a change point. z of points and bins: against the consensus of the fit without the set's group, "
             "after the set's offset and slope fitted outside the tested bin; for points the error includes the set's "
             "own local fine-structure scatter, measured without the candidate points.</p>")
    rows = [[esc(A.sets[g.set].label), tl(A.targets[g.target]), g.kind, f"{g.lo:.4g} – {g.hi:.4g}", str(g.n or ""),
             _dev(g.dev), f"{g.z:.1f}", esc(g.note)] for g in A.ranges]
    h.append(_table(["set", "target", "kind", "energies (MeV)", "averages / points", "deviation", "max |z| or √Δχ²",
                     "note"], rows))
    cz = sorted([c for c in A.cell_z if abs(c.z) > CS.Z_CELL], key=lambda c: -abs(c.z))
    rows = [[esc(A.sets[c.set].label), tl(A.targets[c.target]), CS.bin_label(c.bin), str(c.n), _deve(c.dev, c.err),
             f"{c.z:+.1f}"] for c in cz]
    h.append(f"<details><summary>set × bin cells with |z| &gt; {CS.Z_CELL:g}: {len(cz)} of {len(A.cell_z)} "
             f"(about {S['cell_z_expected']:.1f} by chance)</summary>"
             + _table(["set", "target", "bin (MeV)", "averages", "deviation", "z"], rows) + "</details>")

    def point_rows(ps):
        return [[esc(A.sets[p.set].label), tl(A.sets[p.set].target), f"{p.E:.4g}", _deve(p.dev, p.err), f"{p.z:+.1f}",
                 "band" if p.band else ""] for p in ps]

    pz = sorted(A.point_z, key=lambda p: (A.sets[p.set].target, A.sets[p.set].key, p.E))
    smooth = [p for p in pz if not p.structure]
    struct = [p for p in pz if p.structure]
    head = ["set", "target", "E (MeV)", "deviation", "z", ""]
    h.append(f"<details><summary>points with |z| &gt; {CS.Z_POINT:g}: {len(smooth)} in the smooth region, "
             f"{len(struct)} below smooth_min_MeV, of {S['points_tested']} tested (about {S['points_expected']:.1f} by "
             f"chance)</summary>" + _table(head, point_rows(smooth))
             + "<p>Resonance-structure region:</p>" + _table(head, point_rows(struct)) + "</details>")
    few = few_point(A)
    rows = [[esc(A.sets[k].label), tl(A.sets[k].target), f"{x:.4g}", _deve(d, e), f"{z:+.1f}"]
            for k, x, d, e, z in sorted(few["flagged"], key=lambda v: -abs(v[4]))]
    h.append(f"<h3>Sets without an average in the fit</h3><p>{few['sets']} sets, {few['n']} points: each point "
             f"against the consensus at its energy with the fitted σ's (offset 0 ± σ_ν, σ_δ, the set's own local "
             f"scatter where it has enough points). |z| &gt; {CS.Z_FEW:g}: {len(few['flagged'])} (about "
             f"{few['n'] * P_FEW:.1f} by chance).</p>" + _table(["set", "target", "E (MeV)", "deviation", "z"], rows))

    # 8 keep lists
    h.append("<h2>8. Keep lists (hand-picked sets)</h2>")
    h.append("<p>Kyle's choices (12-15) where marked; elsewhere a proposal by stated criteria: sets in the robust fit, "
             "from 1970 on, with no flagged range, |ν̂| &lt; 2 σ_ν against the others; greedily the set that adds the "
             "most of the target's used energy range (log scale; ties: more points per factor 2 in energy, a "
             "resolution proxy), at most four. Offsets against the consensus of the fit without the set's group "
             "(the robust fit: the groups set apart are not in it).</p>")
    for t in A.targets:
        if not any(sd.target == t and sd.used.any() for sd in A.sets):
            continue
        subs, who = A.keep.get(t, ([], ""))
        rows = []
        for k, sd in enumerate(A.sets):
            if sd.target != t or not sd.used.any():
                continue
            s = A.set_fit[k]
            cov = ", ".join(f"{a:.3g}–{b:.3g}" for a, b in A.cover.get(k, []))
            rg = "; ".join(f"{g.kind} {g.lo:.3g}–{g.hi:.3g} {_dev(g.dev)}" for g in A.ranges if g.set == k)
            kp = CS._sub(sd) in subs
            rows.append([("<b>" if kp else "") + esc(sd.label) + ("</b>" if kp else ""), "keep" if kp else "",
                         cov, str(sd.used.sum()), _deve(s.nu, s.nu_err) if s.n else "–",
                         _deve(s.beta, s.beta_err, 2) if s.n else "–", esc(rg)])
        rows.sort(key=lambda r: r[1] != "keep")
        h.append(f"<h3>{R.stem_plain(t)}: keep list {'(' + who + ')' if who else '(none)'}</h3>"
                 + _table(["set", "", "used energies (MeV)", "points", "ν̂ against the others", "slope per factor 2",
                           "flagged ranges"], rows) + save(fig_coverage(A, t), f"coverage_{t}.png"))
        pr = pairs(A, t, subs)
        if pr:
            h.append("<p>Keep sets that disagree with each other (common nodes, reported errors only; ratio of the "
                     "first to the second off by more than 3 % at |z| &gt; 3):</p>" + _table(
                         ["set", "against", "bin (MeV)", "nodes", "ratio − 1", "z"],
                         [[esc(A.sets[a].label), esc(A.sets[b].label), CS.bin_label(c), str(n), _deve(d, e), f"{z:+.1f}"]
                          for a, b, c, d, e, z, n in pr]))
    K = A.keep_analysis
    if K is not None:
        KS = S["keep_summary"]
        h.append(f"<h3>The analysis with the keep sets only</h3><p>{KS['sets']} sets, {KS['sets_in_fit']} in the fit. "
                 f"Cells flagged: fitted model {KS['cells_flagged']['model']}, norm. + σ_δ "
                 f"{KS['cells_flagged']['norm_delta']}, norm. {KS['cells_flagged']['norm']}, uncorrelated "
                 f"{KS['cells_flagged']['unc']} of {KS['cells']}. Groups set apart: "
                 f"{esc('; '.join(KS['flagged_groups']) or 'none')}. Flagged ranges: "
                 + esc("; ".join(f"{a} {b} {c:.3g}–{d:.3g} {100 * e:+.1f} %" for a, b, c, d, e in KS["ranges"])
                       or "none") + ".</p>")
        h.append(_table(["parameter", "value", "68 % profile", "68 % jackknife (± 1 SE)", "95 % profile",
                         "leaving one group out (min – max)"], _sigma_rows(K.fit, K)))

    # 9 energy and angle uncertainties
    h.append("<h2>9. Reported energy and angle uncertainties</h2>")
    h.append("<p>For B2's resolution and shift nuisances: the EXFOR columns of each used set (its own COMMON and "
             "DATA, the entry's 001 COMMON) named EN-RSL*, EN-RES*, EN-ERR*, E-ERR*, ANG-ERR*, ANG-RSL*, over its used "
             "energy range, and the BIB sentences that mention energy or angle resolution or uncertainty (not parsed "
             "into numbers). Kind: resolution (RSL, RES) or uncertainty (ERR); width as the label states it.</p>")
    if A.resolution:
        h.append(save(fig_resolution(A), "energy_resolution.png"))
        rows = []
        for sd, (items, texts) in zip(A.sets, A.resolution):
            if not sd.used.any():
                continue
            cols = "<br>".join(
                f"{esc(i.label)} ({i.quantity} {i.kind}, width {i.width}, {i.frame}; {esc(i.source)}): "
                + (f"{_num(i.abs_med, i.quantity)}" + (f" [{_num(i.abs_lo, i.quantity)}–{_num(i.abs_hi, i.quantity)}]"
                                                       if i.abs_hi > i.abs_lo else ""))
                + (f", ΔE/E {_pct(i.rel_med, 2)}" if np.isfinite(i.rel_med) else "") for i in items) or "–"
            txt = "<br>".join(esc(t) for t in texts) or "–"
            rows.append([esc(sd.label), R.stem_plain(sd.target), cols, f"<span class=small>{txt}</span>"])
        none = sum(1 for sd, (items, texts) in zip(A.sets, A.resolution) if sd.used.any() and not items and not texts)
        h.append(f"<p>{none} of {S['sets_with_used_points']} used sets report neither a column nor a sentence.</p>"
                 + _table(["set", "target", "columns (median [range])", "BIB text"], rows))

    # 10 method
    r1, r2 = A.rho_thin
    h.append("<h2>10. Method and caveats</h2><ul>")
    for li in (
        "Every comparison is on r = σ / σ_KD03 at the point's own energy and the set's composition: KD03 only "
        "interpolates between sets at nearby energies; the consensus comes from the data. Points above KD03's grid "
        "(250 MeV) are left out.",
        "One grid per target spaced 2I(E) (I = max(0.05E, 5D(E))), the B2 kernel; a set gives an average only where "
        "E ± 3I lies inside one piece of its used data. Natural and isotopic targets are separate.",
        f"Neighbouring averages share points (correlation ≈ {r1:.2f}); the statistics use every second node "
        f"(≈ {r2:.2f}).",
        "Offsets are per normalisation group (``norm_group``; sets of one group share one ν); slopes per set.",
        "σ_δ is set-level scatter of the averages (width I) beyond their errors, offset and slope; it includes the "
        "residual Ericson / resonance fluctuation of the averages and any correlated structure narrower than a set's "
        "range. The per-point excess scatter is measured separately on the raw points.",
        "Residual correlation along a set beyond its slope (ρ above) still narrows the profile intervals; the block "
        "jackknife over groups does not assume it away.",
        "Every z of a set is against the consensus of the fit without its group; its own offset and slope are fitted "
        "outside the tested bin.",
        "The error roles mix: 'total' errors may hold systematic parts the authors also count in a normalisation.",
    ):
        h.append(f"<li>{li}</li>")
    h.append("</ul>")
    for t, n in A.I_note.items():
        if n:
            h.append(f"<p class=small>{esc(R.stem_plain(t))}: {esc(n)}</p>")
    for w in A.warnings:
        h.append(f"<p class=small>{esc(w)}</p>")
    h.append("</body></html>")
    page = out / A.corpus / f"{A.sector}.html"
    page.write_text("\n".join(h))
    return page
