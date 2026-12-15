"""The consistency report of one sector of a corpus (``review.consistency``): figures and one HTML page.

Figures follow the review's rules: plain titles, axes with units, legends inside the figure; data in front with error
bars = y_err (averages: the propagated pre-floor y_err); unused data open; sets named "subentry author year";
colours fixed per target (``common.Palette``: one colour per normalisation group).
"""
from __future__ import annotations

import json
import textwrap
from pathlib import Path

import numpy as np

from .. import decisions as D
from .. import elm_evaluation as EV
from . import common as R
from . import consistency as CS
from .page import CSS, esc

FLOOR = EV.REL_ERR_FLOOR
NORM = D.DEFAULT_NORM
QUANTITY = {"neutron_total": "σ_tot(n)", "proton_reaction": "σ_R(p)"}
ROLE_STYLE = {"stat": dict(color="#1f77b4"), "total": dict(color="#d62728"), "other": dict(color="#7f7f7f")}


def _pct(v, d=1) -> str:
    return "–" if v is None or not np.isfinite(v) else f"{100 * v:.{d}f} %"


def _ci(ci, d=1) -> str:
    lo, hi = ci
    if not np.isfinite(hi):
        return f"[{100 * lo:.{d}f}, ∞) %"
    return f"[{100 * lo:.{d}f}, {100 * hi:.{d}f}] %"


# --------------------------------------------------------------------------------------------------------------------
# numbers
# --------------------------------------------------------------------------------------------------------------------

def summary(A: CS.Analysis) -> dict:
    """The headline numbers (also written as JSON next to the page)."""
    F = A.fit
    pts = [(sd, sd.used) for sd in A.sets]
    e_rel = np.concatenate([sd.e[m] / sd.y[m] for sd, m in pts])
    raised = e_rel < FLOOR
    half = [sd.key for sd, m in pts if m.any() and np.mean(sd.e[m] / sd.y[m] < FLOOR) >= 0.5]
    any_ = [sd.key for sd, m in pts if m.any() and np.any(sd.e[m] / sd.y[m] < FLOOR)]
    nused = sum(1 for sd, m in pts if m.any())
    ne = A.obs.neff
    bins = []
    for b, s, c, c9, n in zip(F.bins, F.sig_delta, F.ci_delta, F.ci95_delta, F.nobs_bin):
        m = CS.ebin(A.obs.E) == b
        nef = float(np.median(ne[m])) if m.any() else np.nan
        bins.append(dict(bin=CS.bin_label(b), n_obs=int(n), sig_delta=float(s), ci68=list(map(float, c)),
                         ci95=list(map(float, c9)), median_neff=nef, floor_on_averages=FLOOR / np.sqrt(nef),
                         implied_point_floor=float(s * np.sqrt(nef))))
    return dict(
        corpus=A.corpus, sector=A.sector, sets=len(A.sets), sets_with_used_points=nused,
        sets_in_fit=int(F.sets.size), observations_in_fit=int(F.nobs),
        sig_nu=F.sig_nu, sig_nu_ci68=list(F.ci_nu), sig_nu_ci95=list(F.ci95_nu), bins=bins,
        points_used=int(e_rel.size), fraction_points_raised=float(raised.mean()) if e_rel.size else np.nan,
        sets_any_point_raised=len(any_), sets_half_points_raised=len(half),
        floor_on_averages_median=float(np.median(FLOOR / np.sqrt(ne))) if ne.size else np.nan,
        floor_on_averages_iqr=[float(v) for v in np.percentile(FLOOR / np.sqrt(ne), [25, 75])] if ne.size else [],
        cells=len(A.cells), cells_flagged=sum(c.p < CS.P_FLAG for c in A.cells),
        cells_flagged_with_norm=sum(c.p_norm < CS.P_FLAG for c in A.cells),
        set_outliers=[A.sets[k].label for k in set_outliers(A)],
        cell_outliers=len([c for c in A.cell_z if abs(c.z) > CS.Z_CELL]),
        point_outliers=len(A.point_z), drift_flagged=[A.sets[d.set].label for d in A.drift if d.flagged],
        thin_correlation=list(A.rho_thin))


def set_outliers(A: CS.Analysis) -> list[int]:
    return [int(k) for k, nu in zip(A.fit.sets, A.fit.nu) if abs(nu) / A.fit.sig_nu > CS.Z_SET]


def node_mu(A: CS.Analysis, t: int):
    """(E, μ̂, err) of the fit's node means on target t (relative to KD03, as ratios)."""
    o = A.obs
    E = np.array([o.E[o.node == n][0] for n in A.fit.nodes])
    tt = np.array([o.target[o.node == n][0] for n in A.fit.nodes])
    m = tt == t
    return E[m], np.exp(A.fit.m[m]), A.fit.m_err[m]


# --------------------------------------------------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------------------------------------------------

def _bins_with(E) -> list[int]:
    b = CS.ebin(E)
    return sorted(set(b.tolist()))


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
        frac = np.mean(rel[m] < FLOOR)
        ax.text(0.02, 0.97, f"{frac:.0%} of {m.sum()} points\nbelow the 2 % floor", transform=ax.transAxes,
                va="top", fontsize=8)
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
    """Target × energy-bin cells coloured by p, without (top) and with (bottom) the reported normalisations."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap

    bins = sorted({c.bin for c in A.cells})
    ts = sorted({c.target for c in A.cells})
    fig, axs = plt.subplots(2, 1, figsize=(3.5 + 1.1 * len(bins), 2.2 + 1.1 * len(ts)), squeeze=False,
                            layout="constrained")
    bounds = [0, 1e-6, 1e-4, 1e-2, 0.05, 1.0]
    cmap = ListedColormap(["#67000d", "#cb181d", "#fc9272", "#fee0d2", "#f7f7f7"])
    norm = BoundaryNorm(bounds, cmap.N)
    for ax, which in zip(axs[:, 0], ("p", "p_norm")):
        Z = np.full((len(ts), len(bins)), np.nan)
        for c in A.cells:
            i, j = ts.index(c.target), bins.index(c.bin)
            p = getattr(c, which)
            Z[i, j] = max(p, 1e-300)
            t = c.tau if which == "p" else c.tau_norm
            ax.text(j, i, f"{c.nsets} sets\nτ {100 * t:.1f} %", ha="center", va="center", fontsize=7,
                    color="white" if p < 1e-4 else "black")
        im = ax.imshow(np.ma.masked_invalid(Z), cmap=cmap, norm=norm, aspect="auto")
        ax.set_xticks(range(len(bins)), [CS.bin_label(b) for b in bins], rotation=30, ha="right", fontsize=8)
        ax.set_yticks(range(len(ts)), [R.stem_plain(A.targets[t]) for t in ts])
        ax.set_xlabel("energy bin (MeV)")
        ax.set_facecolor("0.85")
        ax.set_title("reported uncorrelated errors only" if which == "p" else
                     "with the reported normalisations (fully correlated within each set)", fontsize=10)
    cb = fig.colorbar(im, ax=axs[:, 0].tolist(), ticks=bounds, fraction=0.03)
    cb.ax.set_yticklabels(["0", "1e-6", "1e-4", "0.01", "0.05", "1"])
    cb.set_label("p-value of χ² (grey: no cell)")
    fig.suptitle(f"{A.corpus} {QUANTITY[A.sector]}: consistency of the sets per target and energy bin "
                 "(τ: extra relative spread for χ² = dof)", fontsize=11)
    return fig


def fig_floors(A: CS.Analysis):
    """σ_δ per bin and σ_ν with their intervals, against the 2 % per-point floor, its effect on averages and the 5 %
    default normalisation."""
    import matplotlib.pyplot as plt

    F, S = A.fit, summary(A)
    Ec = np.array([np.sqrt(CS.EDGES[b] * CS.EDGES[b + 1]) for b in F.bins])
    fig, ax = plt.subplots(figsize=(11, 6))
    lo68 = np.array([c[0] for c in F.ci_delta])
    hi68 = np.array([min(c[1], 1) for c in F.ci_delta])
    lo95 = np.array([c[0] for c in F.ci95_delta])
    hi95 = np.array([min(c[1], 1) for c in F.ci95_delta])
    ax.errorbar(Ec, F.sig_delta, [F.sig_delta - lo95, hi95 - F.sig_delta], ls="none", color="C0", lw=1, capsize=3,
                zorder=5)
    ax.errorbar(Ec, F.sig_delta, [F.sig_delta - lo68, hi68 - F.sig_delta], ls="none", marker="o", color="C0", lw=3,
                ms=7, zorder=6, label="σ_δ: data-driven floor on the averages (68 % thick, 95 % thin)")
    ax.axhspan(F.ci_nu[0], F.ci_nu[1], color="C1", alpha=0.25, lw=0)
    ax.axhline(F.sig_nu, color="C1", lw=2, label=f"σ_ν: normalisation scatter {_pct(F.sig_nu)} "
               f"(68 % {_ci(F.ci_nu)})")
    ax.axhline(NORM, color="C1", ls="--", lw=1.5, label="default normalisation 5 %")
    ax.axhline(FLOOR, color="k", ls="--", lw=1.5, label="per-point floor 2 %")
    fa = np.array([b["floor_on_averages"] for b in S["bins"]])
    ip = np.array([b["implied_point_floor"] for b in S["bins"]])
    ax.plot(Ec, fa, "k_", ms=18, mew=2, label="2 % floor on a median average (2 % / √N_eff)")
    ax.plot(Ec, ip, ls="none", marker="s", mfc="white", mec="C0", ms=7,
            label="per-point floor that gives σ_δ on a median average (σ_δ √N_eff)")
    for e, b in zip(Ec, S["bins"]):
        ax.annotate(f"{b['n_obs']}", (e, 1.3e-4), ha="center", fontsize=7, color="0.4")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 3)
    ax.set_xlabel("lab energy (MeV)")
    ax.set_ylabel("relative uncertainty")
    ax.set_title(f"{A.corpus} {QUANTITY[A.sector]}: data-driven floors per factor-2 energy bin "
                 "(grey numbers: averages in the fit)")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=8, loc="upper center", ncol=2)
    fig.tight_layout()
    return fig


def _palette(A: CS.Analysis, t: str):
    return R.Palette({A.sector: [sd.rec for sd in A.sets if sd.target == t]})


def fig_nu(A: CS.Analysis):
    """Per target: each set's n̂ (data-driven normalisation offset) with its error, its reported normalisation as a
    grey bar."""
    import matplotlib.pyplot as plt

    F = A.fit
    by = {t: [k for k in F.sets if A.sets[k].target == t] for t in A.targets}
    by = {t: sorted(ks, key=lambda k: A.sets[k].x[A.sets[k].used].min()) for t, ks in by.items() if ks}
    fig, axs = plt.subplots(len(by), 1, figsize=(16, 3.6 * len(by) + 1), squeeze=False, layout="constrained")
    for ax, (t, ks) in zip(axs[:, 0], by.items()):
        pal = _palette(A, t)
        for i, k in enumerate(ks):
            sd = A.sets[k]
            nu, err = F.nu_of(k)
            ax.bar(i, 200 * sd.norm, bottom=-100 * sd.norm, width=0.6, color="0.92", zorder=0)
            ax.errorbar(i, 100 * nu, 100 * err, marker="o", color=pal.of(sd.rec), ms=6, capsize=2, zorder=3)
        ax.axhspan(-100 * CS.Z_SET * F.sig_nu, 100 * CS.Z_SET * F.sig_nu, color="C1", alpha=0.08, lw=0)
        ax.axhline(0, color="0.5", lw=0.8)
        for i, k in enumerate(ks):                       # reported normalisation (percent units)
            ax.plot([i - 0.3, i + 0.3], [100 * A.sets[k].norm] * 2, color="0.45", lw=1)
            ax.plot([i - 0.3, i + 0.3], [-100 * A.sets[k].norm] * 2, color="0.45", lw=1)
        ax.set_xticks(range(len(ks)), [A.sets[k].label for k in ks], rotation=35, ha="right", fontsize=7)
        ax.set_xlim(-0.6, len(ks) - 0.4)
        ax.set_ylabel("n̂ (%)")
        ax.set_title(f"{R.stem_plain(t)}: set offsets n̂ (points) and reported normalisation ± (grey bars); "
                     f"orange band: ± {CS.Z_SET:g} σ_ν", fontsize=10)
        ax.grid(alpha=0.25, axis="y")
    fig.suptitle(f"{A.corpus} {QUANTITY[A.sector]}: data-driven normalisation offsets per set "
                 f"(σ_ν = {_pct(F.sig_nu)}), sets by lowest used energy")
    return fig


def fig_target(A: CS.Analysis, t: str):
    """One target: r = σ / σ_KD03 of every used set (raw points small, filled where used, open elsewhere), its
    averages (diamonds), the node consensus μ̂ (black), point outliers ringed; below, each set's residual from the
    others' consensus after its own n̂ (thinned nodes) with ± σ_δ."""
    import matplotlib.pyplot as plt

    ti = A.targets.index(t)
    ks = [k for k, sd in enumerate(A.sets) if sd.target == t]
    pal = _palette(A, t)
    ncol = max(1, -(-(len(ks) + 5) // 30))        # legend columns: at most 30 rows
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(17 + 3.6 * ncol, 11), sharex=True, layout="constrained",
                                  gridspec_kw=dict(height_ratios=(3, 2)))
    o = A.obs
    q = o.take(o.thin)
    d, v = CS.residuals(q, A.fit, len(A.sets))
    nu_all, _ = CS._nu_all(A.fit, len(A.sets))
    order = sorted(ks, key=lambda k: -A.sets[k].x.size)
    for z, k in enumerate(order):
        sd, av = A.sets[k], A.avg[k]
        col = pal.of(sd.rec)
        r, er = sd.y / sd.K, sd.e / sd.K
        many = sd.x.size > 300
        u = sd.used
        lab = f"{sd.label} ({u.sum()} of {sd.x.size} pt used)"
        ax.errorbar(sd.x[u], r[u], er[u], ls="none", marker="o", ms=1.5 if many else 4, lw=0.4 if many else 0.8,
                    color=col, mfc=col, mec=col, zorder=3 + z * 0.01, label=lab)
        if (~u).any():
            ax.errorbar(sd.x[~u], r[~u], er[~u], ls="none", marker="o", ms=1.5 if many else 4, lw=0.3, color=col,
                        mfc="white", mec=col, alpha=0.6, zorder=2)
        if av.E.size:
            out = np.isin(CS.ebin(av.E), [b for kk, _, b in A.gross if kk == k])     # set apart from the fit
            for mm, face in ((~out, col), (out, "white")):
                if mm.any():
                    ax.errorbar(av.E[mm], av.r[mm], (av.r * av.s)[mm], ls="none", marker="D", ms=5, mfc=face, mec="k",
                                mew=0.6, color=col, lw=1.2, zorder=20)
        m = (q.set == k) & np.isfinite(d)
        if m.any():
            ax2.errorbar(q.E[m], 100 * (d[m] - nu_all[k]), 100 * np.sqrt(v[m]), ls="-", lw=0.8, marker="D", ms=5,
                         color=col, mfc=col, mec="k", mew=0.5, capsize=2)
    E, mu, mue = node_mu(A, ti)
    if E.size:
        ax.plot(E, mu, color="k", lw=2, marker="_", ms=10, zorder=25, label="consensus μ̂ at the nodes (fit)")
    for p in A.point_z:
        sd = A.sets[p.set]
        if sd.target != t:
            continue
        ax.plot(sd.x[p.i], sd.y[p.i] / sd.K[p.i], ls="none", marker="o", ms=13, mfc="none", mec="red", mew=1.6,
                zorder=30)
    ax.plot([], [], ls="none", marker="o", ms=10, mfc="none", mec="red", mew=1.6,
            label=f"point outlier (|z| > {CS.Z_POINT:g})")
    ax.plot([], [], ls="none", marker="o", mfc="white", mec="0.3", label="not used (W_int, band, default-use range)")
    ax.plot([], [], ls="none", marker="D", mfc="0.6", mec="k", label="I(E) average of a set")
    if any(t_ == ti for _, t_, _ in A.gross):
        ax.plot([], [], ls="none", marker="D", mfc="white", mec="k",
                label=f"average set apart from the fit (cell |z| > {CS.Z_GROSS:g})")
    ax.axhline(1, color="0.6", lw=0.8)
    ax.set_xscale("log")
    ax.set_ylabel("σ / σ_KD03")
    xs = np.concatenate([A.sets[k].x for k in ks])
    ax.set_xlim(xs.min() / 1.3, xs.max() * 1.3)
    rr = np.concatenate([A.sets[k].y[A.sets[k].used] / A.sets[k].K[A.sets[k].used] for k in ks] or [np.ones(1)])
    if rr.size:
        lo, hi = np.percentile(rr, [0.5, 99.5])
        ax.set_ylim(min(lo, 0.9) - 0.03, max(hi, 1.1) + 0.03)
    ax.grid(alpha=0.25, which="both")
    ax.set_title(f"{A.corpus}: {QUANTITY[A.sector]} on {R.stem_label(t)} relative to KD03 (error bars: y_err / KD03; "
                 f"averages: propagated)\n{A.I_note.get(t) or 'I(E) = max(0.05E, 5D(E))'}", fontsize=10)
    ax.legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(1.005, 1.0), frameon=False, ncol=ncol,
              title="subentry author year (used points)", title_fontsize=7)
    xu = np.concatenate([A.sets[k].x[A.sets[k].used] for k in ks] or [xs])
    Ef = np.geomspace(xu.min(), xu.max(), 200)
    sdl = A.fit.delta_of(Ef)
    ax2.fill_between(Ef, -100 * sdl, 100 * sdl, color="0.85", lw=0, label="± σ_δ (fit)")
    ax2.axhline(0, color="0.5", lw=0.8)
    ax2.set_ylabel("residual − n̂ (%)")
    ax2.set_xlabel("lab energy (MeV)")
    ax2.set_title("each set's averages (every second node) minus the other sets' consensus and its own offset n̂; "
                  "error bars: its error ⊕ σ_δ ⊕ the consensus error", fontsize=10)
    ax2.grid(alpha=0.25, which="both")
    ax2.legend(fontsize=8, loc="upper left")
    ylim = np.nanpercentile(np.abs(100 * (d - nu_all[q.set]))[(q.target == ti) & np.isfinite(d)], 99) \
        if ((q.target == ti) & np.isfinite(d)).any() else 10
    ax2.set_ylim(-max(ylim * 1.3, 3), max(ylim * 1.3, 3))
    return fig


def _num(v, quantity) -> str:
    if not np.isfinite(v):
        return "–"
    if quantity == "angle":
        return f"{v:.2g}°"
    return f"{1e3 * v:.3g} keV" if v < 1 else f"{v:.3g} MeV"


def fig_resolution(A: CS.Analysis):
    """Per factor-2 bin: ΔE/E of the reported energy columns (rows in the sets' used ranges), resolution and
    uncertainty apart, and the number of used sets with points in the bin that report no energy column."""
    import matplotlib.pyplot as plt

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
    h = [f"<!DOCTYPE html><html><head><meta charset=utf-8><title>{esc(A.corpus)} {esc(q)}: floors and "
         f"consistency</title><style>{CSS}</style></head><body>",
         f"<h1>{esc(A.corpus)} {esc(q)}: error floors and consistency of the data sets</h1>",
         "<p class=muted>A review aid computed from the curated data; nothing in the data changes. Floors and cuts "
         "are decided afterwards.</p>"]

    # 1 current floors
    h.append("<h2>1. Current floors and what they mean</h2>")
    h.append(f"<p>Per point: the uncorrelated error is raised to {FLOOR:.0%} of the value "
             f"(<code>elm_evaluation.REL_ERR_FLOOR</code>). Per set: a normalisation of {NORM:.0%} where none is "
             f"reported (<code>decisions.DEFAULT_NORM</code>). On an average of N_eff points (N_eff = 1/Σw², the "
             f"kernel's effective number of points) the point floor becomes {FLOOR:.0%}/√N_eff: over this sector's "
             f"averages the median is <b>{_pct(S['floor_on_averages_median'], 2)}</b> (quartiles "
             f"{', '.join(_pct(v, 2) for v in S['floor_on_averages_iqr'])}). The floor raises "
             f"<b>{_pct(S['fraction_points_raised'])}</b> of the {S['points_used']} used points; "
             f"{S['sets_any_point_raised']} of {S['sets_with_used_points']} sets have a point raised, "
             f"{S['sets_half_points_raised']} have half or more raised.</p>")
    rows = []
    for k, sd in enumerate(A.sets):
        u = sd.used
        if not u.any():
            continue
        av = A.avg[k]
        rows.append([esc(sd.label), R.stem_plain(sd.target), sd.role, str(u.sum()),
                     _pct(np.median(sd.e[u] / sd.y[u]), 2), _pct(np.mean(sd.e[u] / sd.y[u] < FLOOR), 0),
                     str(av.E.size), f"{np.median(av.neff):.0f}" if av.E.size else "–",
                     _pct(np.median(FLOOR / np.sqrt(av.neff)), 2) if av.E.size else "–",
                     _pct(np.median(av.s), 2) if av.E.size else "–"])
    h.append("<details><summary>per set: points, errors, averages and the floor's effect</summary>"
             + _table(["set", "target", "role", "used points", "median rel. error", "points below 2 %",
                       "averages", "median N_eff", "2 % / √N_eff", "median error of its averages"], rows)
             + "</details>")

    # 2 error distributions
    h.append("<h2>2. Uncorrelated point-by-point errors</h2>")
    h.append("<p>Relative errors before the floor of the used points (outside W_int, inside the default-use range, "
             "not in a window band), per factor-2 energy bin, by role (stat: counting statistics; total: the authors' "
             "combined per-point error). By set: each set's points weighted 1/n, scaled to the number of points. "
             "Below: the same for the averages, with the floor's effective value on them.</p>")
    h.append(save(fig_point_errors(A), "errors_points.png"))
    h.append(save(fig_average_errors(A), "errors_averages.png"))

    # 3 systematics table
    h.append("<h2>3. Reported systematics and the data-driven offsets</h2>")
    h.append("<p>n̂: the set's offset from the consensus (hierarchical fit, section 5; ≈ relative). Pull: n̂ / "
             "reported normalisation. Bold: |n̂| above the reported normalisation; red: |n̂| / σ_ν > 3 (a "
             "set-level outlier). Sets without n̂ share no node with another set.</p>")
    rows = []
    for k, sd in enumerate(A.sets):
        nu = F.nu_of(k)
        pull = "" if nu is None or not sd.norm else f"{nu[0] / sd.norm:+.2f}"
        nus = "–" if nu is None else f"{100 * nu[0]:+.1f} ± {100 * nu[1]:.1f} %"
        if nu is not None and abs(nu[0]) / F.sig_nu > CS.Z_SET:
            nus = f"<b style='color:#c00'>{nus}</b>"
        elif nu is not None and abs(nu[0]) > sd.norm:
            nus = f"<b>{nus}</b>"
        rows.append([esc(sd.label), R.stem_plain(sd.target), _pct(sd.norm), esc(sd.norm_kind),
                     f"<span class=small>{esc(textwrap.shorten(sd.norm_text, 140))}</span>",
                     f"<span class=small>{esc(textwrap.shorten(sd.other_sys, 160))}</span>", nus, pull])
    h.append(_table(["set", "target", "reported normalisation", "source", "source text", "other stated systematics",
                     "n̂ (data)", "pull"], rows))
    h.append(save(fig_nu(A), "nu.png"))

    # 4 consistency map
    h.append("<h2>4. Consistency per target and energy bin</h2>")
    nfl, nfn = S["cells_flagged"], S["cells_flagged_with_norm"]
    h.append(f"<p>A cell is a target × factor-2 energy bin; χ² of the sets' log r̄ about one free mean per node "
             f"(every second node, nodes with 2 or more sets), dof = averages − nodes. {S['cells']} cells tested; "
             f"<b>{nfl}</b> have p &lt; {CS.P_FLAG} with the reported uncorrelated errors only, <b>{nfn}</b> with the "
             f"reported normalisations added (each fully correlated across its set's nodes). With {S['cells']} "
             f"cells, about {S['cells'] * CS.P_FLAG:.1f} would fall below p = {CS.P_FLAG} by chance. τ: the extra "
             "relative spread per average that brings χ² to its dof (Paule-Mandel).</p>")
    h.append(save(fig_map(A), "map.png"))
    rows = [[R.stem_plain(A.targets[c.target]), CS.bin_label(c.bin), str(c.nsets), str(c.nnodes), str(c.dof),
             f"{c.chi2:.1f}", f"{c.p:.1e}", _pct(c.tau), f"{c.chi2_norm:.1f}", f"{c.p_norm:.1e}", _pct(c.tau_norm)]
            for c in sorted(A.cells, key=lambda c: c.p) if c.p < CS.P_FLAG or c.p_norm < CS.P_FLAG]
    h.append("<p>Cells with p &lt; 0.01 (either way):</p>" + _table(
        ["target", "bin (MeV)", "sets", "nodes", "dof", "χ²", "p", "τ", "χ² with norm.", "p with norm.",
         "τ with norm."], rows))

    # 5 floors
    h.append("<h2>5. Data-driven floors</h2>")
    h.append(f"<p>Model: log r̄_kj = m_j + n_k + d_kj + ε_kj; m_j free per node (the consensus), n_k ~ N(0, σ_ν²) "
             f"per set, d_kj ~ N(0, σ_δ²) per node with one σ_δ per factor-2 bin (the uncorrelated, energy-dependent "
             f"part of the averages beyond their reported errors: unrecognised systematics and residual resonance "
             f"fluctuation), ε the reported error. Restricted maximum likelihood over {F.nobs} averages of "
             f"{F.sets.size} sets at {F.nodes.size} nodes; profile-likelihood intervals.</p>")
    h.append(f"<p><b>σ_ν = {_pct(F.sig_nu)}</b> (68 % {_ci(F.ci_nu)}, 95 % {_ci(F.ci95_nu)}) against the 5 % "
             "default normalisation.</p>")
    rows = [[b["bin"], str(b["n_obs"]), _pct(b["sig_delta"], 2), _ci(b["ci68"], 2), _ci(b["ci95"], 2),
             f"{b['median_neff']:.0f}", _pct(b["floor_on_averages"], 2), _pct(b["implied_point_floor"], 1)]
            for b in S["bins"]]
    h.append(_table(["bin (MeV)", "averages", "σ_δ", "68 %", "95 %", "median N_eff", "2 % floor on a median "
                     "average", "per-point floor giving σ_δ (σ_δ √N_eff)"], rows))
    h.append(save(fig_floors(A), "floors.png"))
    up_nu = F.ci_nu[1]
    h.append("<p><b>Proposed rule</b> (for Kyle's decision): normalisation floor = the upper 68 % bound of σ_ν "
             f"rounded up to 0.5 % ({np.ceil(up_nu * 200) / 2:.1f} %), applied where no normalisation is reported "
             "and as a minimum where one is; average floor per bin = the upper 68 % bound of σ_δ rounded up to "
             "0.5 %, applied to the averages B2 fits rather than to the raw points.</p>")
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
             "to every set of a target lands here, not in the sets' n̂.</p>"
             + _table(["target"] + [CS.bin_label(b) for b in F.bins], rows))

    # 6 drift
    h.append("<h2>6. Energy-dependent systematics</h2>")
    h.append(f"<p>Per set with ≥ 4 thinned nodes shared with other sets: the slope of its residuals from the others' "
             f"consensus per factor 2 in energy, and the lag-1 autocorrelation ρ of its standardised residuals (z = "
             f"ρ √n; white residuals give ρ ≈ 0). Flagged: |slope| / error &gt; {CS.Z_DRIFT:g} or z_ρ &gt; "
             f"{CS.Z_DRIFT:g}. A flagged set suggests a per-set scale and slope in log E (priors: σ_ν and the slope "
             "scatter below) for a later Bayesian treatment; nothing is decided here.</p>")
    dr = sorted(A.drift, key=lambda d: -max(abs(d.z_slope), d.z_rho))
    sl = np.array([d.slope for d in A.drift])
    sle = np.array([d.slope_err for d in A.drift])
    if sl.size > 2:
        excess = np.sqrt(max(np.var(sl) - np.mean(sle ** 2), 0))
        h.append(f"<p>Slope scatter over {sl.size} sets: rms {_pct(np.sqrt(np.mean(sl ** 2)))} per factor 2, "
                 f"{_pct(excess)} beyond the slopes' errors.</p>")
    rows = [[("<b>" if d.flagged else "") + esc(A.sets[d.set].label) + ("</b>" if d.flagged else ""),
             f"<a href='{rel}{tfig[A.sets[d.set].target]}'>{R.stem_plain(A.sets[d.set].target)}</a>", str(d.n),
             f"{100 * d.slope:+.2f} ± {100 * d.slope_err:.2f} %", f"{d.z_slope:+.1f}", f"{d.rho:+.2f}",
             f"{d.z_rho:+.1f}"] for d in dr]
    h.append(_table(["set", "target", "nodes", "slope per factor 2", "z slope", "ρ", "z ρ"], rows))
    for t in A.targets:
        h.append(f"<h3 id='{t}'>{R.stem_plain(t)}</h3>" + save(fig_target(A, t), tfig[t]))

    # 7 outliers
    h.append("<h2>7. Outliers</h2>")
    so = set_outliers(A)
    rows = [[esc(A.sets[k].label), f"<a href='#{A.sets[k].target}'>{R.stem_plain(A.sets[k].target)}</a>",
             f"{100 * F.nu_of(k)[0]:+.1f} ± {100 * F.nu_of(k)[1]:.1f} %", f"{F.nu_of(k)[0] / F.sig_nu:+.1f}",
             _pct(A.sets[k].norm)] for k in so]
    h.append(f"<h3>Sets: |n̂| / σ_ν &gt; {CS.Z_SET:g}</h3>" + _table(["set", "target", "n̂", "n̂ / σ_ν",
                                                                    "reported normalisation"], rows))
    cz = sorted([c for c in A.cell_z if abs(c.z) > CS.Z_CELL], key=lambda c: -abs(c.z))
    rows = [[esc(A.sets[c.set].label), f"<a href='#{A.targets[c.target]}'>{R.stem_plain(A.targets[c.target])}</a>",
             CS.bin_label(c.bin), str(c.n), f"{100 * c.dev:+.1f} ± {100 * c.err:.1f} %", f"{c.z:+.1f}"] for c in cz]
    h.append(f"<h3>Cells: a set's mean deviation in one energy bin, after its own n̂, |z| &gt; {CS.Z_CELL:g} "
             f"({len(cz)} of {len(A.cell_z)} set × bin cells)</h3>" + _table(
                 ["set", "target", "bin (MeV)", "nodes", "deviation", "z"], rows))
    if A.gross:
        rows = [[esc(A.sets[k].label), f"<a href='#{A.targets[t]}'>{R.stem_plain(A.targets[t])}</a>",
                 CS.bin_label(b)] + next(([str(c.n), f"{100 * c.dev:+.1f} ± {100 * c.err:.1f} %", f"{c.z:+.1f}"]
                                          for c in A.cell_z if (c.set, c.target, c.bin) == (k, t, b)), ["", "", ""])
                for k, t, b in A.gross]
        h.append(f"<p>Set apart from the fit (|z| &gt; {CS.Z_GROSS:g}, iterated; they stay in the χ² cells and are "
                 "drawn open in the target figures):</p>" + _table(["set", "target", "bin (MeV)", "nodes", "deviation",
                                                                   "z"], rows))

    def point_rows(ps):
        return [[esc(A.sets[p.set].label),
                 f"<a href='#{A.sets[p.set].target}'>{R.stem_plain(A.sets[p.set].target)}</a>", f"{p.E:.4g}",
                 f"{100 * p.dev:+.1f} ± {100 * p.err:.1f} %", f"{p.z:+.1f}", "band" if p.band else ""] for p in ps]

    pz = sorted(A.point_z, key=lambda p: (A.sets[p.set].target, A.sets[p.set].key, p.E))
    smooth = [p for p in pz if not p.structure]
    struct = [p for p in pz if p.structure]
    head = ["set", "target", "E (MeV)", "deviation", "z", ""]
    h.append(f"<h3>Points: |z| &gt; {CS.Z_POINT:g} against the others' consensus ({len(smooth)} in the smooth "
             f"region, {len(struct)} below the system's smooth_min_MeV)</h3>"
             "<p class=small>z = (log r − n̂_k − consensus) / (error ⊕ σ_δ ⊕ the set's own fine-structure scatter "
             "about its local average within ±3I ⊕ the consensus and n̂ errors). The consensus exists only where "
             "another set has averages within 2 grid steps. Below smooth_min_MeV (resonance structure) single "
             "resonances exceed the robust scatter: listed apart.</p>" + _table(head, point_rows(smooth))
             + f"<details><summary>{len(struct)} points in the resonance-structure region</summary>"
             + _table(head, point_rows(struct)) + "</details>")

    # 8 energy and angle uncertainties
    h.append("<h2>8. Reported energy and angle uncertainties</h2>")
    h.append("<p>For B2's resolution and shift nuisances: the EXFOR columns of each used set (its own COMMON and "
             "DATA, the entry's 001 COMMON) named EN-RSL*, EN-RES*, EN-ERR*, E-ERR*, ANG-ERR*, ANG-RSL*, over its used "
             "energy range, and the BIB sentences that mention energy or angle resolution or uncertainty "
             "(ERR-ANALYS, INC-SOURCE, METHOD, FACILITY, DETECTOR, ...; not parsed into numbers). Kind: resolution "
             "(RSL, RES) or uncertainty (ERR); width as the label states it (plain EN-RSL: not stated, the curation "
             "halves it).</p>")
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

    # 9 method
    r1, r2 = A.rho_thin
    h.append("<h2>9. Method and caveats</h2><ul>")
    for li in (
        "Every comparison is on r = σ / σ_KD03 at the point's own energy and the set's composition: KD03 only "
        "interpolates between sets at nearby energies; the consensus comes from the data. Points above KD03's grid "
        "(250 MeV) are left out. For targets outside KD03's fit range (A &lt; 24) the ratio still removes the shape.",
        "One grid per target spaced 2I(E) (I = max(0.05E, 5D(E)), D for the target's isotope or natural mixture), "
        "the B2 kernel; a set gives an average only where E ± 3I lies inside one piece of its used data (pieces "
        "end at the window edges). Natural and isotopic targets are separate.",
        f"Neighbouring averages share points (correlation ≈ {r1:.2f} for evenly spaced points); the statistics use "
        f"every second node, whose averages share only the kernel tails (correlation ≈ {r2:.2f}).",
        "χ² and the fit work on log r̄ with relative errors; σ_ν, σ_δ and n̂ are relative.",
        "σ_δ is a floor on the averages (width I), not on raw points; it includes the residual Ericson / "
        "resonance fluctuation of the averages, largest at the lowest energies. The column σ_δ √N_eff converts it "
        "to the per-point floor that would give it on a median average.",
        "n_k is one per data set (record). Sets of one experiment share a normalisation group; the fit treats them "
        "as independent, which can understate σ_ν where one group dominates.",
        f"Look-elsewhere: {S['cells']} cells, {len(A.cell_z)} set × bin cells and every used point are tested; "
        "the thresholds (p &lt; 0.01, |z| &gt; 3, |z| &gt; 4) are per test.",
        "Leave-one-out consensus: the other sets' node values, each after its own n̂ (estimated with all data, the "
        "tested set included), weighted by error ⊕ σ_δ ⊕ the n̂ error.",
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
