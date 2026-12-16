"""The window evidence figure of a system, drawn from the build under review (``Dossier.windows_html``).

The evidence is ``scripts/windows_evidence.py``'s (``evidence``), run on the build's ``data/``:

- neutrons: the system's sigma_tot sets and its fluctuation pool's (up to ``MAX_SETS``, largest first; their I(E)
  averages as lines) over the windows, and below, the fluctuation beyond statistics per bin of the pool (estimators A,
  KD03 reference, and C, self-template spline; widths I = max(0.05E, 5D) and 0.01E; factor-2 and quarter-octave bins)
  against the threshold X;
- protons: the energies of the angular data sets (one row per subentry), and below, the TALYS compound-elastic fraction
  per bin with the sigma_R points.

Marker key: filled = used, half-filled = in a window band (status use, marked), open = excluded or not used.
"""
from __future__ import annotations

import importlib.util
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

from .. import decisions as D
from . import common as R
from . import plots as P

MAX_SETS = 10
ANGULAR = ("elastic_diff_xs", "elastic_ay", "charge_exchange")
FILL = {"use": dict(fillstyle="full"), "band": dict(fillstyle="left"), "out": dict(mfc="white")}
#: the top of the proton figure (MeV)
P_XHI = 60.0


def proton_angular(ctx, corpus: str, stem: str, emax: float) -> list[dict]:
    """The proton angular records of a system up to ``emax`` (the rows of the proton figure)."""
    return [r for sec in ANGULAR for r in ctx.records(corpus, stem).get(sec, [])
            if not str(r.get("projectile", "")).startswith("n") and float(r["energy"]) <= emax]


@lru_cache(None)
def evidence_module(data: str):
    """``scripts/windows_evidence.py`` of this checkout, reading ``data`` (the build under review)."""
    path = R.REPO / "scripts" / "windows_evidence.py"
    spec = importlib.util.spec_from_file_location(f"_windows_evidence_{abs(hash(data))}", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    mod.DATA = Path(data)
    return mod


def _klass(E, rec, window, band) -> str:
    if R.status(rec) != "use":
        return "out"
    if any(lo <= E < hi for lo, hi in band):
        return "band"
    return "out" if P.in_bands(np.array([E]), window)[0] else "use"


def _key_handles(ax) -> None:
    for lab, kw in (("filled: used", {}), ("half-filled: in the window band (status use, marked)", FILL["band"]),
                    ("open: excluded or not used", FILL["out"])):
        ax.plot([], [], ls="none", marker="o", color="0.3", ms=5, label=lab, **kw)


def _neutron(ax, ax2, WE, ev, ctx, corpus, stem, row):
    recs = list(ctx.records(corpus, stem).get("neutron_total", []))
    seen = {r["EXFORAccessionNumber"] for r in recs}
    for f in ev.get("pool") or []:
        c, s = f.split("/")
        for r in ctx.records(c, s).get("neutron_total", []):
            if r["EXFORAccessionNumber"] not in seen and R.status(r) == "use":
                recs.append(r)
                seen.add(r["EXFORAccessionNumber"])
    recs = sorted([r for r in recs if len(r["data"]["x"])], key=lambda r: -len(r["data"]["x"]))
    top = max([hi for _, hi in row.ang] + [0.1])
    xmin = min([float(np.min(r["data"]["x"])) for r in recs] or [0.01])
    xlo = max(0.008, 0.6 * min(xmin, min([lo for lo, _ in row.ang if lo > D.E_FLOOR_MEV] or [xmin])))
    xhi = min(40.0, max(4 * top, 20.0))
    pal = R.Palette({"neutron_total": recs})
    ally = []
    for k, rec in enumerate(recs[:MAX_SETS]):
        c = pal.of(rec)
        x, y, e = R.arrays(rec)
        m = x <= xhi
        x, y, e = x[m], y[m], e[m]
        cls = np.array([_klass(E, rec, row.int_, row.int_check) for E in x])
        ax.plot([], [], "o", color=c, ms=4, label=R.set_label(rec) + ("" if R.status(rec) == "use" else
                                                                       f" ({R.status(rec)})"))
        for kind, z in (("out", 4), ("band", 5), ("use", 5)):
            mm = cls == kind
            if mm.any():
                ax.errorbar(x[mm], y[mm], e[mm], fmt="o", ms=2.5, color=c, lw=0.5, zorder=z, **FILL[kind])
        ally.append(y)
        if R.status(rec) == "use":
            av = P.sigma_tot_averages(rec, None, compute=False, row=row)
            if av.get("A") is not None and av["E"].size:
                ok = av["E"] <= xhi
                ax.plot(av["E"][ok], av["A"][ok], "-", color=c, lw=1.4, alpha=0.9, zorder=3,
                        label="lines: averages, I = max(0.05E, 5D)" if k == 0 else None)
    if len(recs) > MAX_SETS:
        ax.plot([], [], " ", label=f"{len(recs) - MAX_SETS} smaller sets not drawn")
    ax.set_xscale("log")
    ax.set_xlim(xlo, xhi)
    if ally:
        lim = P.robust_ylim(np.concatenate(ally), q=(0.5, 99.8))
        if lim is not None:
            ax.set_ylim(max(0.0, lim[0]), lim[1])
    ax.set_ylabel(r"$\sigma_{\rm tot}$ (b)")
    ax.set_title(f"{corpus}: {R.stem_plain(stem)}(n), total cross section and the energy windows")
    fl = ev.get("fluct")
    if fl:
        p = ev["estimator"]
        o = "C" if p == "A" else "A"
        styles = [(p, "int", "f2", "k", "o", "-"), (p, "int", "q4", "k", "o", ":"),
                  (p, "ang", "f2", "tab:red", "s", "-"), (p, "ang", "q4", "tab:red", "s", ":"),
                  (o, "int", "f2", "0.5", "o", "--"), (o, "ang", "f2", "lightcoral", "s", "--")]
        for est, wn, g, col, mk, ls in styles:
            bb = [b for b in fl[est][wn][g] if b["n"] >= WE.NMIN and b["fluct"] is not None]
            if not bb:
                continue
            ax2.errorbar([np.sqrt(b["e_lo"] * b["e_hi"]) for b in bb], [100 * b["fluct"] for b in bb],
                         [100 * (b["sd"] or 0) for b in bb], fmt=mk, ls=ls, color=col, ms=4 if g == "f2" else 3, lw=1,
                         mfc=col if est == p else "white",
                         label=f"estimator {est}, I = {'max(0.05E, 5D)' if wn == 'int' else '0.01E'}, "
                               f"{'factor-2' if g == 'f2' else 'quarter-octave'} bins")
        ax2.axhline(100 * WE.X, color="k", lw=0.8, ls="-.", label=f"threshold X = {100 * WE.X:g} %")
        ax2.set_ylim(0, 30)
        ax2.text(0.01, 0.95, "primary: estimator " + ("A, KD03 reference" if p == "A" else "C, self-template spline")
                 + f"; pool: {', '.join(ev['pool'])}", transform=ax2.transAxes, va="top", fontsize=8)
    else:
        ax2.text(0.5, 0.5, "no dense σ_tot set: no fluctuation estimate", transform=ax2.transAxes, ha="center")
    ax2.set_ylabel("fluctuation beyond statistics (%)")
    return xlo, xhi


def _proton(ax, ax2, ev, ctx, corpus, stem, row):
    xlo, xhi = 0.3, P_XHI
    recs = ctx.records(corpus, stem)
    ang = proton_angular(ctx, corpus, stem, xhi)
    sig = recs.get("proton_reaction", [])
    subs = sorted({r["EXFORAccessionNumber"] for r in ang},
                  key=lambda s: min(float(a["energy"]) for a in ang if a["EXFORAccessionNumber"] == s))
    pal = R.Palette({"elastic_diff_xs": ang})
    for i, s in enumerate(subs):
        rr = [a for a in ang if a["EXFORAccessionNumber"] == s]
        c = pal.of(rr[0])
        E = np.array([float(a["energy"]) for a in rr])
        cls = np.array([_klass(float(a["energy"]), a, row.ang, row.ang_check) for a in rr])
        for kind in ("out", "band", "use"):
            mm = cls == kind
            if mm.any():
                ax.plot(E[mm], np.full(mm.sum(), i), "o", color=c, ms=4.5, zorder=5, **FILL[kind])
    ax.set_yticks(range(len(subs)), [R.set_label(next(a for a in ang if a["EXFORAccessionNumber"] == s))
                                     for s in subs], fontsize=6 if len(subs) > 30 else 7)
    ax.set_xscale("log")
    ax.set_xlim(xlo, xhi)
    ax.set_ylabel("angular data set (subentry author year)")
    ax.set_title(f"{corpus}: {R.stem_plain(stem)}(p), energies of the angular data and the energy windows")
    ce = ev.get("ce", {})
    for g, col, mk in (("f2", "k", "o"), ("q4", "tab:blue", "s")):
        cc = ce.get(g, [])
        if cc:
            ax2.plot([np.sqrt(c["e_lo"] * c["e_hi"]) for c in cc], [c["median"] for c in cc], mk + "-", color=col,
                     ms=4, label=f"TALYS compound-elastic fraction, median per "
                                 f"{'factor-2' if g == 'f2' else 'quarter-octave'} bin")
    ax2.axhline(0.1, color="0.4", ls=":", lw=0.8, label="reference level 0.1 (supporting evidence, not a criterion)")
    ax2.set_ylabel("compound-elastic fraction Σ|CE| / Σ|σ|")
    ax2.set_ylim(0, 0.6)
    if sig:
        ax3 = ax2.twinx()
        for k, r in enumerate(sig):
            x, y, e = R.arrays(r)
            cls = np.array([_klass(E, r, row.int_, row.int_check) for E in x])
            for kind in ("out", "band", "use"):
                mm = cls == kind
                if mm.any():
                    ax3.errorbar(x[mm], y[mm], e[mm], fmt="^", ms=3.5, color="tab:green", lw=0.5, **FILL[kind],
                                 label=r"$\sigma_{\rm R}$(p) points (right axis)" if k == 0 and kind == "use" else None)
        ax3.set_ylabel(r"$\sigma_{\rm R}$(p) (b)", color="tab:green")
        ax3.legend(fontsize=7, loc="upper right")
    return xlo, xhi


def figure(ctx, corpus: str, stem: str, proj: str, row):
    """The window evidence figure of one row (``windows.Windows``) of the build ``ctx``, or None where the row has no
    window or the evidence cannot be computed (the reason printed)."""
    import matplotlib.pyplot as plt

    if row is None or not (row.ang or row.int_):
        return None
    WE = evidence_module(str(Path(ctx.data).resolve()))
    try:
        ev = WE.evidence([(corpus, stem, proj)])["/".join((corpus, stem, proj))]
    except Exception as exc:  # noqa: BLE001 - the figure is review evidence; the page says it is missing
        print(f"window evidence {corpus}/{stem}/{proj}: {type(exc).__name__}: {str(exc)[:200]}")
        return None
    n = len({r["EXFORAccessionNumber"] for r in proton_angular(ctx, corpus, stem, P_XHI)}) if proj == "p" else 0
    top = max(3.0, 0.13 * n)                     # one readable row per angular subentry
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(15, 3.6 + top + 2.4), sharex=True,
                                  gridspec_kw=dict(height_ratios=[top, 2.4]))
    if proj == "n":
        xlo, xhi = _neutron(ax, ax2, WE, ev, ctx, corpus, stem, row)
    else:
        xlo, xhi = _proton(ax, ax2, ev, ctx, corpus, stem, row)
    for a in (ax, ax2):
        a.set_xlim(xlo, xhi)
        P.draw_windows(a, row, xlo, xhi, label=a is ax)
        a.grid(alpha=0.25, which="both")
    _key_handles(ax)
    ax2.set_xlabel("lab energy (MeV)")
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.005, 1.0), frameon=False,
              title=f"{P.window_title(row)}", title_fontsize=7)
    h2 = ax2.get_legend_handles_labels()
    if h2[0]:
        ax2.legend(fontsize=7, frameon=False, **(dict(loc="upper left") if proj == "p" else
                                                 dict(loc="upper left", bbox_to_anchor=(1.005, 1.0))))
    fig.tight_layout()
    return fig
