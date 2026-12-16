"""Figures of the curated data (they read only the curated JSON; ``trace`` covers EXFOR -> JSON).

- ``differential_figures``: dsigma/dOmega, sigma/sigma_R, A_y and (p,n) per target and observable. Energy slots
  (sets within ``SLOT_MEV`` of the slot's lowest energy share one), at most ``SLOTS_PER_FIGURE`` a figure, the lowest
  energy on top, offset by decades (cross sections) or additively (ratio, A_y); KD03 behind each slot at its energy.
- ``integral_figure``: sigma_tot(n) or sigma_R(p) of one target, every set, one panel per energy decade, KD03 behind.
- ``sigma_tot_figure``: one sigma_tot set: its points in grey, the excluded ranges shaded with their reasons, and the
  I(E) = max(0.05E, 5D) averages (``nn_corpora.averaging``) with experimental and fluctuation-envelope errors, each
  average marked with ±I (its width) and ±3I (the points it takes).
  The averaging convention is ``AVERAGING_NOTE``.
- ``correlation_figure``: the correlation of a system's sigma_tot points implied by their correlated terms
  (``systematics.correlation``).

σ/σ_R is on a log scale (multiplicative offsets) where it spans decades (``is_log``); integral panels and sigma_tot
figures take their y range from the 1st to 99th percentile of the points (``robust_ylim``), naming the points outside.

Rules (Kyle): plain titles, axes with units and legends inside the figure; data drawn as reported (error bars are the
record's y_err) in front of model curves; excluded / out-of-domain sets drawn with open markers and labelled so, data
in a window band (``band``) half-filled, the bands a labelled bar;
legends name sets by subentry, first author and year; colour = normalisation group (``common.Palette``: the same
colour means a shared normalisation, fixed across a target's figures); marker = subentry; the runs of a split
subentry (``run``) share their subentry's marker and colour, the unflagged run filled and the others in lighter fills
(``run_fill``); ``badges`` puts a row number on the sets that have review items (``review.page``).
"""
from __future__ import annotations

import textwrap
from dataclasses import dataclass

import numpy as np

from . import band as B
from . import kd03
from .common import (Palette, arrays, energy_of, is_open, observable, set_key, set_label, status, stem_AZ,
                     stem_label, window_edges)

SLOT_MEV = 1.0
#: at most this many sets share a slot: where energies are dense (light nuclei below a few MeV: a set every few keV)
#: a 1 MeV slot would hold hundreds; the slot then closes early and the next energies start a new one
MAX_PER_SLOT = 6
SLOTS_PER_FIGURE = 10
MARKERS = ("o", "s", "^", "v", "D", "<", ">", "p", "h", "*")
#: a repeated colour (``Palette.variant`` 1, 2, ...): its error bars' line style, and its marker in integral figures
VARIANT_LS = ("-", (0, (4, 2)), (0, (1, 1.5)))
VARIANT_MARKER = ("o", "s", "^")
VARIANT_MARKER_FEW = ("D", "P", "X")
KD_STYLE = dict(color="0.55", lw=1.2, zorder=1)
OBS_TITLE = {"dsdo": "elastic dσ/dΩ", "ratio": "elastic σ/σ_R", "ay": "elastic A_y", "pn": "(p,n) IAS dσ/dΩ"}
OBS_YLABEL = {"dsdo": r"d$\sigma$/d$\Omega$ (b/sr), × offset", "pn": r"d$\sigma$/d$\Omega$ (b/sr), × offset",
              "ratio": r"$\sigma/\sigma_{\rm R}$ + offset", "ay": r"$A_y$ + offset"}
LOG_OBS = ("dsdo", "pn")


# --------------------------------------------------------------------------------------------------------------------
# grouping (pure; unit-tested)
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Slot:
    records: list
    E: float          #: the slot's energy (mean of its sets' energies; KD03 is drawn there)
    lo: float
    hi: float

    @property
    def label(self) -> str:
        return f"{self.lo:g} MeV" if self.hi - self.lo < 1e-9 else f"{self.lo:g}–{self.hi:g} MeV"


def energy_slots(records, tol: float = SLOT_MEV, max_per_slot: int = MAX_PER_SLOT) -> list[Slot]:
    """Records sorted by energy into slots: a slot holds the sets within ``tol`` MeV of its lowest energy, at most
    ``max_per_slot`` of them."""
    recs = sorted(records, key=lambda r: (energy_of(r) or 0.0, set_key(r)))
    slots: list[list] = []
    for r in recs:
        e = energy_of(r) or 0.0
        if slots and e - (energy_of(slots[-1][0]) or 0.0) <= tol + 1e-9 and len(slots[-1]) < max_per_slot:
            slots[-1].append(r)
        else:
            slots.append([r])
    out = []
    for s in slots:
        es = [energy_of(r) or 0.0 for r in s]
        out.append(Slot(s, float(np.mean(es)), min(es), max(es)))
    return out


def pages(slots: list[Slot], per: int = SLOTS_PER_FIGURE) -> list[list[Slot]]:
    """Slots split into figures of at most ``per``, as evenly as possible (lowest energies first)."""
    n = len(slots)
    if n == 0:
        return []
    k = -(-n // per)
    size = -(-n // k)
    return [slots[i:i + size] for i in range(0, n, size)]


#: σ/σ_R is drawn on a log scale (multiplicative offsets) where it spans more than this factor on a figure (5th to
#: 95th percentile): at higher energies, where it falls by decades at large angles
RATIO_LOG_SPAN = 20.0


def is_log(obs: str, slots: list[Slot]) -> bool:
    """Log y scale: cross sections always, σ/σ_R where its values span more than ``RATIO_LOG_SPAN``."""
    if obs in LOG_OBS:
        return True
    if obs != "ratio":
        return False
    ys = np.concatenate([arrays(r)[1] for s in slots for r in s.records] or [np.array([])])
    ys = ys[ys > 0]
    if ys.size < 2 or ys.size < sum(arrays(r)[1].size for s in slots for r in s.records):
        return False
    lo, hi = np.percentile(ys, [5, 95])
    return hi / lo > RATIO_LOG_SPAN


def offsets(obs: str, slots: list[Slot], log: bool | None = None) -> list[float]:
    """Offset of each slot, top (lowest energy, index 0) first: a factor 10^(-d k) on a log scale (cross sections, and
    σ/σ_R where ``is_log``; d decades, chosen so neighbouring slots barely overlap), an additive shift -k Δ for ratios
    and A_y."""
    n = len(slots)
    if is_log(obs, slots) if log is None else log:
        d = decade_step(slots)
        return [10.0 ** (-d * k) for k in range(n)]
    step = additive_step(obs, slots)
    return [-step * k for k in range(n)]


def decade_step(slots: list[Slot]) -> int:
    """Decades between slots: the median log10 span of the slots' values rounded up, between 1 and 3."""
    spans = []
    for s in slots:
        ys = np.concatenate([arrays(r)[1] for r in s.records])
        ys = ys[ys > 0]
        if ys.size:
            spans.append(np.log10(ys.max() / ys.min()))
    if not spans:
        return 1
    return int(np.clip(np.ceil(np.median(spans) - 0.25), 1, 3))


def additive_step(obs: str, slots: list[Slot]) -> float:
    """Shift between slots: the largest value range of a slot rounded up to 0.5 (at least 1 for ratios, 2 for A_y's
    [-1, 1])."""
    if obs == "ay":
        return 2.0
    rng = 0.0
    for s in slots:
        ys = np.concatenate([arrays(r)[1] for r in s.records])
        if ys.size:
            rng = max(rng, float(np.nanmax(ys) - min(0.0, np.nanmin(ys))))
    return float(max(1.0, np.ceil(rng * 2 * 0.8) / 2))


def baseline(obs: str) -> float | None:
    return {"ratio": 1.0, "ay": 0.0}.get(obs)


# --------------------------------------------------------------------------------------------------------------------
# differential
# --------------------------------------------------------------------------------------------------------------------

def _projectile(rec) -> str:
    return str(rec.get("projectile", "neutron"))


def differential_groups(records_by_sector: dict) -> dict[tuple[str, str], list[dict]]:
    """{(observable, projectile): records} of the angular sectors (the *_direct copies are left out: the same sets
    with the TALYS compound elastic subtracted)."""
    out: dict = {}
    for sec in ("elastic_diff_xs", "elastic_ay", "charge_exchange"):
        for r in records_by_sector.get(sec, []):
            out.setdefault((observable(r), _projectile(r)), []).append(r)
    return out


def slot_markers(records) -> list[str]:
    """The marker of each record of a slot: one per subentry (and pointer), the runs of one subentry (``run``)
    sharing it (they differ in fill, ``run_fill``)."""
    first: dict = {}
    for r in records:
        first.setdefault((r["EXFORAccessionNumber"], r.get("pointer")), len(first))
    return [MARKERS[first[(r["EXFORAccessionNumber"], r.get("pointer"))] % len(MARKERS)] for r in records]


#: how much white the face of a flagged run's markers takes (run 1, 2, 3, then again)
RUN_TINTS = (0.5, 0.72, 0.3)


def run_fill(rec: dict) -> float:
    """The white share of a record's marker face: 0 for a set that is not split and the unflagged run ("main"), else
    ``RUN_TINTS`` by the run's number."""
    run = rec.get("run")
    if not run or run == "main":
        return 0.0
    try:
        k = int(float(run))
    except ValueError:
        k = 1
    return RUN_TINTS[(k - 1) % len(RUN_TINTS)]


def _tint(colour, white: float):
    from matplotlib.colors import to_rgb

    c = np.asarray(to_rgb(colour))
    return tuple(c + (1 - c) * white)


#: the edge of a marker in a window band (with the half fill)
BAND_EDGE = dict(mec="k", mew=0.9)
#: a window band's points in an integral figure are this much larger than the set's other points (readable among
#: thousands)
BAND_SCALE = 1.8


def _marker_kw(rec, colour, marker):
    """Open: excluded / out of domain; half-filled with a black edge: an angular record in a window band; a lighter
    face: a flagged run of a split subentry (``run_fill``); filled: the rest."""
    if is_open(rec):
        return dict(marker=marker, mfc="white", mec=colour, color=colour)
    if B.angular_band(rec):
        return dict(marker=marker, mfc=colour, color=colour, fillstyle="bottom", mfcalt="white", **BAND_EDGE)
    w = run_fill(rec)
    if w:
        return dict(marker=marker, mfc=_tint(colour, w), mec=colour, color=colour, mew=1.2)
    return dict(marker=marker, mfc=colour, mec=colour, color=colour)


#: the legend title of the curated figures: what colour, marker and fill say
CODING = ("colour: normalisation group (past 32 groups the colours repeat with dashed / dotted error bars); "
          "marker: subentry; lighter fill: a flagged run of a split subentry; open: excluded / out of domain; "
          "half-filled, black edge: in a window band (the labelled bar or bracket); [n]: row n of the table has notes")


def _style_errorbar(eb, variant: int) -> None:
    """Dashed / dotted error bars for a repeated colour."""
    if variant:
        for lc in eb[2]:
            lc.set_linestyle(VARIANT_LS[min(variant, len(VARIANT_LS) - 1)])


def badge(ax, x, y, n: int, colour, offset=(-9, 7)) -> None:
    """A row number at (x, y), boxed in the set's colour."""
    ax.annotate(str(n), (x, y), xytext=offset, textcoords="offset points", fontsize=7, fontweight="bold",
                ha="center", va="center", color="k", zorder=50, annotation_clip=True,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=colour, lw=1.0, alpha=0.9))


def _legend_label(rec, with_energy=True, badges=None) -> str:
    n = (badges or {}).get(set_key(rec))
    lab = (f"[{n}] " if n else "") + set_label(rec)
    if with_energy and energy_of(rec) is not None:
        lab += f", {energy_of(rec):g} MeV"
    st = status(rec)
    return lab + ("" if st == "use" else f" ({st})")


def w_ang_label(rows) -> str:
    """"W_ang (angular data not used) floor-2.56 MeV (40Ca(n))", one entry per window row a group uses (a natural
    sample's records use the element's row)."""
    from .. import windows

    if not rows:
        return "no window row"
    return "W_ang (angular data not used): " + "; ".join(
        (f"{windows.fmt(w.ang)} MeV" if w.ang else "none") + f" ({w.label} row)" for w in rows)


def _energies_of_a_subentry(records) -> dict[int, int]:
    """{id(record): rank} of the records of a slot whose subentry is there at more than one energy (rank 0, 1, ... by
    energy; the marker grows with it and the energy is written at the record's last point)."""
    by: dict = {}
    for r in records:
        by.setdefault((r["EXFORAccessionNumber"], r.get("pointer")), set()).add(energy_of(r))
    out = {}
    for r in records:
        es = sorted(e for e in by[(r["EXFORAccessionNumber"], r.get("pointer"))] if e is not None)
        if len(es) > 1 and energy_of(r) is not None:
            out[id(r)] = es.index(energy_of(r))
    return out


#: a subentry at more energies than this in one slot gets one range label instead of one label per energy (stacked
#: per-energy labels at the right edge overlap even for two or three energies; the marker size tells them apart)
MAX_ENERGY_LABELS = 1


def energy_labels(records) -> dict[int, str]:
    """{id(record): text} for the subentries of a slot at several energies: each energy at its record (up to
    ``MAX_ENERGY_LABELS``), else one label "lo–hi MeV (n energies)" at the highest-energy record."""
    by: dict = {}
    for r in records:
        if energy_of(r) is not None:
            by.setdefault((r["EXFORAccessionNumber"], r.get("pointer")), []).append(r)
    out = {}
    for recs in by.values():
        es = sorted({energy_of(r) for r in recs})
        if len(es) < 2:
            continue
        if len(es) <= MAX_ENERGY_LABELS:
            out.update({id(r): f"{energy_of(r):g}" for r in recs})
        else:
            top = max(recs, key=energy_of)
            out[id(top)] = f"{es[0]:g}–{es[-1]:g} MeV ({len(es)} energies)"
    return out


def differential_figures(stem: str, obs: str, projectile: str, records: list[dict], palette: Palette,
                         corpus: str = "", kd: bool = True, compute_kd: bool = True, rows=None, badges=None):
    """Yield (figure, slots) for one target, observable and projectile; ``rows``: the window rows the records use
    (their W_ang is named in the title); ``badges``: {set key: row number} drawn at each such set's first point."""
    import matplotlib.pyplot as plt

    A, Z = stem_AZ(stem)
    slots = energy_slots(records)
    pgs = pages(slots)
    for ip, page in enumerate(pgs):
        log = is_log(obs, page)
        offs = offsets(obs, page, log)
        nleg = sum(len(s.records) for s in page)
        pal = palette
        fig, ax = plt.subplots(figsize=(15, 4 + 1.05 * len(page)))
        kd_drawn = False
        for s, off in zip(page, offs):
            # KD03 behind, at the slot's energy
            if kd and obs in kd03.QUANTITY and A > 0:
                y = kd03.angular(obs, projectile, A, Z, s.E, compute=compute_kd)
                if y is not None:
                    yy = y * off if log else y + off
                    ax.plot(kd03.THETA, yy, **KD_STYLE, label=None if kd_drawn else f"{kd03.label(A)} at each group's energy")
                    kd_drawn = True
            b = baseline(obs)
            if b is not None:
                ax.axhline(b * off if log else b + off, color="0.85", lw=0.7, zorder=0)
            marks = slot_markers(s.records)
            several = _energies_of_a_subentry(s.records)
            elabels = energy_labels(s.records)
            nlab = 0                                  # range labels of the slot so far: stacked upwards
            nb = 0
            band_y = []
            for k, r in enumerate(s.records):
                x, y, e = arrays(r)
                mk = marks[k]
                col = pal.of(r)
                yy, ee = (y * off, e * off) if log else (y + off, e)
                ms = 4 + min(several.get(id(r), 0), 4)
                eb = ax.errorbar(x, yy, ee, ls="none", ms=ms, lw=0.8, capsize=0, zorder=3 + k,
                                 label=_legend_label(r, badges=badges), **_marker_kw(r, col, mk))
                _style_errorbar(eb, pal.variant(r))
                if id(r) in elabels and x.size:       # one subentry at several energies: named (or its range)
                    rng = elabels[id(r)].endswith("energies)")     # a range: above the first point, clear of
                    i = int(np.argmin(x) if rng else np.argmax(x))  # the slot label at the right end
                    xyt = (-4, 9 + 8 * nlab) if rng else (3, 3 + 6 * (several.get(id(r), 0) % 2))
                    nlab += bool(rng)
                    ax.annotate(elabels[id(r)], (x[i], yy[i]), xytext=xyt,
                                textcoords="offset points", fontsize=6, color=col, zorder=40)
                if B.angular_band(r) and not is_open(r) and x.size:
                    band_y += [np.nanmin(yy), np.nanmax(yy)]
                n = (badges or {}).get(set_key(r))
                if n and x.size:
                    i = int(np.argmin(x))
                    badge(ax, x[i], yy[i], n, col, offset=(-9 - 18 * (nb % 3), 7))     # staggered within a slot
                    nb += 1
            if band_y:                                # the slot holds data in a window band: a labelled bracket
                band_bracket(ax, min(band_y), max(band_y), log)
            # slot label at the right end of the slot's data
            xs = np.concatenate([arrays(r)[0] for r in s.records])
            ys = np.concatenate([arrays(r)[1] for r in s.records])
            xr = float(np.nanmax(xs))
            yr = float(np.nanmedian(ys[xs >= np.nanpercentile(xs, 80)]))
            tag = (f"×10$^{{{int(round(np.log10(off)))}}}$" if log else
                   (f"{off:+g}" if off else "+0"))
            ax.annotate(f"{s.label} ({tag})", (xr, yr * off if log else yr + off),
                        xytext=(6, 0), textcoords="offset points", fontsize=8, va="center", color="0.2")
        if log:
            ax.set_yscale("log")
        ax.set_xlabel(r"$\theta_{\rm cm}$ (deg)")
        ax.set_ylabel(r"$\sigma/\sigma_{\rm R}$ × offset" if log and obs == "ratio" else OBS_YLABEL[obs])
        ax.set_xlim(0, 195)
        part = f", part {ip + 1} of {len(pgs)}" if len(pgs) > 1 else ""
        ax.set_title(f"{corpus}: {projectile} {OBS_TITLE[obs]} on {stem_label(stem)}, "
                     f"{page[0].lo:g}–{page[-1].hi:g} MeV{part} (lowest energy on top)"
                     + (f"\n{w_ang_label(rows)}" if rows is not None else ""))
        ncol = 1 if nleg <= 28 else 2
        ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0), ncol=ncol, frameon=False,
                  title="subentry author year, E\n" + textwrap.fill(CODING, 52), title_fontsize=7)
        fig.tight_layout()
        yield fig, page


# --------------------------------------------------------------------------------------------------------------------
# integral
# --------------------------------------------------------------------------------------------------------------------

def _natural_weights(A: int, Z: int):
    """[(A, Z, w)]: the isotope, or the natural element's isotopes >= 1 % renormalised (composition table)."""
    if A > 0:
        return [(A, Z, 1.0)]
    from ..composition import natural_abundances

    out = [(int(a), int(z), float(w)) for a, z, w in natural_abundances(Z) if w >= 0.01]
    s = sum(w for _, _, w in out)
    return [(a, z, w / s) for a, z, w in out]


def kd_integral(stem: str, projectile: str, compute: bool = True):
    """(E, KD03 sigma) for a target stem (natural: the natural-abundance mixture of isotopes >= 1 %)."""
    A, Z = stem_AZ(stem)
    try:
        w = _natural_weights(A, Z)
    except Exception:  # noqa: BLE001
        return None
    return kd03.integral_mixture(projectile, w, compute=compute)


def decades(x) -> list[tuple[float, float]]:
    """The energy decades [10^k, 10^(k+1)) that hold points of ``x`` (positive values), lowest first."""
    x = np.asarray(x, float)
    x = x[x > 0]
    return [(10.0 ** k, 10.0 ** (k + 1)) for k in np.unique(np.floor(np.log10(x)).astype(int))] if x.size else []


#: ``robust_ylim`` leaves out values further than this many scaled MADs from the median before taking percentiles
ROBUST_MADS = 8.0


def robust_ylim(y, log: bool = False, q=(1.0, 99.0), pad: float = 0.08) -> tuple[float, float] | None:
    """y limits from the ``q`` percentiles of the values within ``ROBUST_MADS`` scaled median absolute deviations of
    their median (a few wild points among a few dozen would set a percentile), padded by ``pad`` of the range (of the
    decades on a log scale); None without finite values."""
    y = np.asarray(y, float)
    y = y[np.isfinite(y) & ((y > 0) if log else True)]
    if not y.size:
        return None
    v = np.log(y) if log else y
    med = np.median(v)
    mad = 1.4826 * np.median(np.abs(v - med))
    if mad > 0:
        y = y[np.abs(v - med) <= ROBUST_MADS * mad]
    lo, hi = np.percentile(y, q)
    if log:
        f = (hi / lo) ** pad if hi > lo else 1.3
        return lo / f, hi * f
    d = (hi - lo) or (abs(hi) * 0.1 or 1.0)
    return lo - pad * d, hi + pad * d


def _outside_note(ax, y, lim) -> None:
    """Name the points outside a robust y range in the panel's corner."""
    y = np.asarray(y, float)
    n = int(np.sum((y < lim[0]) | (y > lim[1])))
    if n:
        ax.text(0.995, 0.01, f"{n} point{'s' if n > 1 else ''} outside the y range (1st–99th percentile)",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color="0.35", zorder=60)


def _integral_set(ax, r, k, palette, row, badges, sel):
    """One set's points ``sel`` in an integral panel (``integral_figure``)."""
    x, y, e = (v[sel] for v in arrays(r))
    if not x.size:
        return
    col, var = palette.of(r), palette.variant(r)
    nall = arrays(r)[0].size
    many, few = nall > 300, nall <= 5
    mk = (VARIANT_MARKER_FEW if few else VARIANT_MARKER)[min(var, 2)]
    ms = 2.5 if many else (7 if few else 4)
    # a used set's points: filled where in use, open inside W_int's clear part (not used, like excluded data),
    # half-filled with a black edge and larger in a window band
    inb = in_bands(x, B.ranges(r)) if not is_open(r) else np.zeros(x.shape, bool)
    off = (in_bands(x, row.int_) & ~inb) if (row is not None and not is_open(r)) else np.zeros(x.shape, bool)
    used = ~(inb | off)
    kw = _marker_kw(r, col, mk) if used.any() else dict(marker=mk, mfc="white", mec=col, color=col)
    if kw.get("fillstyle") == "bottom":      # the band is marked per point below, not on the whole set
        kw = dict(marker=mk, mfc=col, mec=col, color=col)
    eb = ax.errorbar(x, y, e, ls="none", ms=ms, lw=0.5 if many else 0.8, elinewidth=0.4 if many else 0.8,
                     zorder=3 + k, label=_legend_label(r, False, badges) + f" ({nall} pt)",
                     markevery=None if used.all() or not used.any() else used, **kw)
    _style_errorbar(eb, var)
    if off.any() and used.any():
        ax.plot(x[off], y[off], ls="none", ms=ms, zorder=3 + k, marker=mk, color=col, mfc="white", mec=col)
    if inb.any():
        ax.plot(x[inb], y[inb], ls="none", ms=ms * BAND_SCALE, zorder=30 + k, marker=mk, color=col, mfc=col,
                fillstyle="bottom", mfcalt="white", **BAND_EDGE)
    n = (badges or {}).get(set_key(r))
    xa = arrays(r)[0]
    mid = int(np.argsort(xa)[xa.size // 2])
    if n and sel[mid]:
        badge(ax, xa[mid], arrays(r)[1][mid], n, col, offset=(0, 12))


#: the context records of an integral figure (another file's sets, e.g. natC on the 12C page): grey, behind
CONTEXT_STYLE = dict(ls="none", marker="o", ms=2.2, color="0.72", mfc="0.72", mec="0.72", zorder=1)


def integral_figure(stem: str, sector: str, records: list[dict], palette: Palette, corpus: str = "",
                    kd: bool = True, compute_kd: bool = True, row=None, badges=None, context=None,
                    context_label: str = ""):
    """sigma_tot(n) or sigma_R(p) of one target, every set, KD03 behind, and the system's windows (``row``), one panel
    per energy decade (``decades``) with its y range from the 1st to 99th percentile of its points (``robust_ylim``);
    ``badges``: {set key: row number} drawn at each such set's middle point; ``context``: records of another file
    drawn grey behind (``context_label`` in the legend). One legend, right of the top panel."""
    import matplotlib.pyplot as plt

    proj = "neutron" if sector == "neutron_total" else "proton"
    q = r"$\sigma_{\rm tot}$" if proj == "neutron" else r"$\sigma_{\rm R}$"
    # large sets first (underneath), small ones on top with larger markers so single points stay visible; the runs of
    # one subentry drawn together, ordered by the subentry's largest record
    size: dict = {}
    for r in records:
        size[r["EXFORAccessionNumber"]] = max(size.get(r["EXFORAccessionNumber"], 0), len(r["data"]["x"]))
    order = [r for r in sorted(records, key=lambda r: (-size[r["EXFORAccessionNumber"]], r["EXFORAccessionNumber"],
                                                        set_key(r))) if arrays(r)[0].size]
    context = [r for r in (context or []) if arrays(r)[0].size]
    xs = np.concatenate([arrays(r)[0] for r in order]) if order else np.array([])
    panels = decades(xs) or [(1.0, 10.0)]
    fig, axs = plt.subplots(len(panels), 1, figsize=(22, 1.6 + 4.6 * len(panels)), squeeze=False)
    kdc = kd_integral(stem, proj, compute_kd) if kd and xs.size else None
    A, _ = stem_AZ(stem)
    handles: dict = {}
    for ip, (ax, (lo, hi)) in enumerate(zip(axs[:, 0], panels)):
        ax.set_xscale("log")
        xlo, xhi = lo / 1.04, hi * 1.04
        if xs.size:                                  # the decade, or the part of it the data reach
            xlo, xhi = max(xlo, xs[xs > 0].min() / 1.04), min(xhi, xs.max() * 1.04)
        ax.set_xlim(xlo, xhi)
        shown = []
        for r in context:
            x, y, _ = arrays(r)
            m = (x >= xlo) & (x < xhi)
            if m.any():
                ax.plot(x[m], y[m], **CONTEXT_STYLE, label=context_label or "context")
        for k, r in enumerate(order):
            x, y, _ = arrays(r)
            sel = (x >= xlo) & (x < xhi)
            if sel.any():
                _integral_set(ax, r, k, palette, row, badges, sel)
                shown.append(y[(x >= lo) & (x < hi)])
        if kdc is not None:
            E, sg = kdc
            m = (E >= xlo) & (E <= xhi)
            if m.any():
                ax.plot(E[m], sg[m], **{**KD_STYLE, "lw": 1.8},
                        label=kd03.label(A) if A else "KD03, natural-abundance mixture")
        if row is not None:
            draw_windows(ax, row, xlo, xhi, integral=True)
        yy = np.concatenate(shown) if shown else np.array([])
        lim = robust_ylim(yy)
        if lim is not None:
            ax.set_ylim(*lim)
            _outside_note(ax, yy, lim)
        ax.set_ylabel(f"{q} (b)")
        ax.grid(alpha=0.25, which="both")
        ax.set_title(f"{lo:g}–{hi:g} MeV", fontsize=10, loc="right")
        for h, lab in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(lab, h)
        ax.set_xlabel("lab energy (MeV)")
    axs[0, 0].set_title(f"{corpus}: {q} ({'n' if proj == 'neutron' else 'p'}) on {stem_label(stem)}, "
                        f"{len(records)} data set{'s' if len(records) != 1 else ''}, one panel per energy decade "
                        "(open markers: excluded / out of "
                        "domain, or not used: inside W_int; half-filled, black edge, larger: points in a window band)"
                        + (f"\n{window_title(row, True)}" if row is not None else ""), loc="left", fontsize=11)
    axs[0, 0].legend(list(handles.values()), list(handles), fontsize=7, loc="upper left", bbox_to_anchor=(1.005, 1.0),
                     frameon=False, ncol=1 if len(handles) <= 4 + 12 * len(panels) else 2,
                     title="subentry author year (points)\n" + textwrap.fill(CODING, 52), title_fontsize=7)
    fig.tight_layout()
    return fig


def excluded_ranges(rec: dict) -> list[tuple[float | None, float | None, str]]:
    """(lo, hi, reason) of the energy ranges the record itself leaves out (None: open end): its chain's window trims,
    or the whole set when its status is not use. The system's windows are drawn from the window table
    (``draw_windows``); the record's own band ranges are ``band.ranges``."""
    from .. import chain as C

    out = []
    for s in C.chain_of(rec):
        if isinstance(s, C.Window) and s.removed and s.units == "MeV":
            if s.lo is not None:
                out.append((None, float(s.lo), f"trimmed (window ≥ {s.lo:g} MeV): " + _short(s.reason)))
            if s.hi is not None:
                out.append((float(s.hi), None, f"trimmed (window ≤ {s.hi:g} MeV): " + _short(s.reason)))
    if status(rec) != "use":
        why = "; ".join((rec.get("curation") or {}).get("reasons") or [rec.get("out_of_domain_reason", "")])
        out.append((None, None, f"whole set {status(rec)}: " + _short(why)))
    return out


# --------------------------------------------------------------------------------------------------------------------
# windows (spec/windows.csv): W_int shaded orange, the rest of W_ang yellow, window bands a labelled bar
# --------------------------------------------------------------------------------------------------------------------

WINDOW_STYLE = {
    "W_int": dict(color="#f6b26b", alpha=0.35, lw=0, zorder=0),
    "W_ang": dict(color="#ffe599", alpha=0.45, lw=0, zorder=0),
}
#: a window band: a double-headed bar across the band at the top of the axes, labelled with its range
BAND_BAR = dict(color="0.2", lw=1.6)
WINDOW_LABEL = {"W_int": "W_int: integral data not used (resonance window)",
                "W_ang": "rest of W_ang: angular data not used",
                "band": "window band (between the clear-structure and outer edges; status use)"}


def band_bar(ax, lo: float, hi: float, text: str, level: int = 0, label=None) -> None:
    """A window band drawn as a double-headed bar from lo to hi near the top of the axes (``level`` stacks bars
    downwards), with ``text`` on it; ``label`` names it in the legend."""
    from matplotlib.transforms import blended_transform_factory

    tr = blended_transform_factory(ax.transData, ax.transAxes)
    y = 0.965 - 0.075 * level
    ax.annotate("", xy=(hi, y), xytext=(lo, y), xycoords=tr, textcoords=tr, zorder=60,
                arrowprops=dict(arrowstyle="<|-|>", mutation_scale=9, shrinkA=0, shrinkB=0, **BAND_BAR))
    mid = np.sqrt(lo * hi) if ax.get_xscale() == "log" and lo > 0 else 0.5 * (lo + hi)
    ax.text(mid, y - 0.012, text, transform=tr, ha="center", va="top", fontsize=8, color=BAND_BAR["color"],
            zorder=60, bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    if label:
        ax.plot([], [], marker="$↔$", ms=12, ls="none", color=BAND_BAR["color"], label=label)


def band_bracket(ax, lo: float, hi: float, log: bool) -> None:
    """The data of a slot in a window band (angular figures): a bracket from lo to hi at the left edge, labelled."""
    from matplotlib.transforms import blended_transform_factory

    tr = blended_transform_factory(ax.transAxes, ax.transData)
    if log and lo > 0:
        pad = (hi / lo) ** 0.08 if hi > lo else 1.2
        a, b = lo / pad, hi * pad
    else:
        pad = 0.05 * max(hi - lo, 0.2)
        a, b = lo - pad, hi + pad
    ax.annotate("", xy=(0.006, b), xytext=(0.006, a), xycoords=tr, textcoords=tr, zorder=60,
                arrowprops=dict(arrowstyle="|-|", mutation_scale=4, shrinkA=0, shrinkB=0, **BAND_BAR))
    ax.text(0.012, np.sqrt(a * b) if log and a > 0 else 0.5 * (a + b), "window band", transform=tr, rotation=90,
            ha="left", va="center", fontsize=7, color=BAND_BAR["color"], zorder=60)


def _minus(bands, cuts):
    """The parts of ``bands`` outside every band of ``cuts`` (bands (lo, hi))."""
    out = []
    for lo, hi in bands:
        pieces = [(lo, hi)]
        for clo, chi in cuts:
            nxt = []
            for a, b in pieces:
                if chi <= a or clo >= b:
                    nxt.append((a, b))
                    continue
                if a < clo:
                    nxt.append((a, clo))
                if chi < b:
                    nxt.append((chi, b))
            pieces = nxt
        out += [(a, b) for a, b in pieces if b > a]
    return out


def window_spans(row, integral: bool = False) -> list[tuple[float, float, str]]:
    """(lo, hi, kind) of a window row (``windows.Windows``): kind "W_int", "W_ang" (the part of W_ang outside W_int)
    or "band" (the window bands of either window: the ``*_check`` columns). A band from the floor starts at
    ``decisions.E_FLOOR_MEV``; ``draw_windows`` draws it from the axis edge. ``integral``: W_int and its bands only
    (W_ang says nothing about integral data)."""
    if row is None:
        return []
    out = [(lo, hi, "W_int") for lo, hi in row.int_]
    if integral:
        return out + [(lo, hi, "band") for lo, hi in sorted(set(row.int_check))]
    out += [(lo, hi, "W_ang") for lo, hi in _minus(row.ang, row.int_)]
    out += [(lo, hi, "band") for lo, hi in sorted(set(row.int_check) | set(row.ang_check))]
    return out


def in_bands(E, bands) -> np.ndarray:
    """``windows.in_bands`` on an array: lo <= E < hi for some band; a band from the floor holds every energy below
    its top."""
    from .. import decisions as D

    E = np.asarray(E, float)
    m = np.zeros(E.shape, bool)
    for lo, hi in bands:
        m |= ((E >= lo) if lo > D.E_FLOOR_MEV else True) & (E < hi)
    return m


def draw_windows(ax, row, xlo: float, xhi: float, label: bool = True, integral: bool = False) -> None:
    """Shade a window row's W_int (orange) and the rest of its W_ang (yellow), and mark each window band by a labelled
    bar (``band_bar``); each kind labelled once in the legend. Call it after the x scale is set."""
    from .. import decisions as D

    seen = set()
    nb = 0
    for lo, hi, kind in window_spans(row, integral):
        a, b = (xlo if lo <= D.E_FLOOR_MEV else max(lo, xlo)), min(hi, xhi)
        if b <= a:
            continue
        lab = WINDOW_LABEL[kind] if label and kind not in seen else None
        seen.add(kind)
        if kind == "band":
            band_bar(ax, a, b, f"window band {lo:g}–{hi:g} MeV", level=nb, label=lab)
            nb += 1
        else:
            ax.axvspan(a, b, label=lab, **WINDOW_STYLE[kind])


def window_title(row, integral: bool = False) -> str:
    """One line with the row's windows, for figure titles and the dossier (``integral``: W_int and its band only)."""
    if row is None:
        return "no window row"
    from .. import windows

    if integral:
        band = f"; W_int band {windows.fmt(row.int_check)}" if row.int_check else ""
        return f"W_int {windows.fmt(row.int_)} MeV{band}"
    s = f"W_ang {windows.fmt(row.ang)}, W_int {windows.fmt(row.int_)} MeV"
    chk = [f"{n} band {windows.fmt(b)}" for n, b in (("W_ang", row.ang_check), ("W_int", row.int_check)) if b]
    return s + ("; " + ", ".join(chk) if chk else "")


#: what the averages are and what their error bars understate (printed with every sigma_tot figure and dossier section)
AVERAGING_NOTE = (
    "Each average uses the points in [E-3I, E+3I) (lower edge included, upper excluded), Lorentzian weights truncated "
    "there, energy-interval weighted, on a grid spaced 2I and trimmed so that every window lies inside its piece of "
    "the data (the data between two window or window-band edges: no average straddles an edge). "
    "Neighbouring windows overlap, so the averages are correlated; the fluctuation bins treat them as independent, so "
    "the binned sd, and with it the envelope max(law, binned + 1 sd), is understated.")


def _short(text: str, n: int = 90) -> str:
    text = " ".join(str(text).split())
    return text if len(text) <= n else text[:n - 1] + "…"


@dataclass
class TargetFluct:
    """The fluctuation estimate of one target's sigma_tot sets (pooled, as the averaging diagnostic groups them)."""
    bins: list
    law: dict | None
    note: str = ""


def _weights(rec):
    from .. import composition
    from .. import decisions as D

    return [(a, z, f) for a, z, f in composition.weights(rec, min_fraction=D.CALIBRATION_MIN_FRACTION, remainder="natural").isotopes]


def _kd_at(ws, x, compute):
    k = kd03.integral_mixture("neutron", ws, compute=compute)
    if k is None:
        return None
    E, s = k
    return np.exp(np.interp(np.log(x), np.log(E), np.log(s)))


_SPACINGS: dict = {}


def spacing_of(Z, A, compute=True):
    from .. import averaging as AV

    if (Z, A) not in _SPACINGS:
        t = kd03.transmission(A, Z, compute=compute)
        _SPACINGS[(Z, A)] = None if t is None else AV.Spacing(Z, A, t[0], t[1])
    return _SPACINGS[(Z, A)]


#: the D(E) fallbacks taken since the last ``WARNINGS.clear()`` (the dossier prints them under its sigma_tot figures)
WARNINGS: list[str] = []


def width_for(ws, compute=True):
    """(I(E), note): max(0.05E, 5 D_mix(E)). A missing TALYS structure tree raises first, whatever else is missing
    (``averaging.talys_structure``); where D cannot be computed for a nuclide (no KD03 transmission: no cache and
    ``compute`` off, or no jitr; no structure data for it) the width falls back to 0.05E with a WARNING note, also
    appended to ``WARNINGS``."""
    from .. import averaging as AV

    AV.talys_structure()
    try:
        sps = [spacing_of(z, a, compute) for a, z, _ in ws]
        if any(s is None for s in sps):
            raise LookupError("no KD03 transmission")
        D = sum(f * f * s.D for (a, z, f), s in zip(ws, sps))
        return AV.width(AV.F, AV.K, (kd03.E_T, D)), ""
    except FileNotFoundError:
        raise
    except Exception as exc:  # noqa: BLE001
        return AV.width(AV.F, AV.K, None), _warn(
            f"WARNING: D(E) unavailable for {', '.join(f'Z={z} A={a}' for a, z, _ in ws)} "
            f"({type(exc).__name__}: {str(exc)[:80]}): I = 0.05E")


def _warn(note: str) -> str:
    WARNINGS.append(note)
    return note


def _set_arrays(rec, emax=None):
    from .. import chain as C

    d = rec["data"]
    x = np.asarray(d["x"], float)
    y = np.asarray(d["y"], float)
    e = np.asarray(C.pre_floor_errors(rec), float)
    m = np.isfinite(x) & np.isfinite(y) & np.isfinite(e) & (x > 0)
    if emax is not None:
        m &= x <= emax
    o = np.argsort(x[m], kind="stable")
    return x[m][o], y[m][o], e[m][o]


def target_fluct(records: list[dict], compute=True, min_points: int = 100, emax: float = 30.0) -> TargetFluct:
    """Pooled fluctuation bins and smooth law over the target's used sets with >= 100 points at <= 30 MeV
    (the diagnostic's loader), KD03 the smooth template."""
    from .. import averaging as AV

    E, r, s, rho = [], [], [], []
    used = 0
    for rec in records:
        if status(rec) != "use":
            continue
        x, y, e = _set_arrays(rec, emax)
        if x.size < min_points:
            continue
        try:
            ws = _weights(rec)
        except Exception:  # noqa: BLE001
            continue
        K = _kd_at(ws, x, compute)
        if K is None:
            return TargetFluct([], None, "no KD03: fluctuation not estimated")
        I, _ = width_for(ws, compute)
        fs = AV.fluct_set(x, y, e, I, K)
        E += fs["E"]; r += fs["r"]; s += fs["s"]; rho += fs["rho"]  # noqa: E702
        used += 1
    if not used:
        return TargetFluct([], None, "no used set with >= 100 points: fluctuation not estimated")
    b = AV.bins(E, r, s, rho)
    return TargetFluct(b, AV.smooth_law(b), f"pooled over {used} set(s)")


def sigma_tot_averages(rec: dict, tf: TargetFluct | None, compute=True, row=None):
    """dict(E, A, stat, fluct, total, used, band, I_note, n, I) of one set's averages (``averaging.averages`` with
    ``edges``: no average crosses an edge of the integral window or its band: the record's ``regions.windows``
    (``common.window_edges``) and the row's (``windows.Windows.edges``; without a row, the record's default-use
    range and band ranges). ``used``: the average lies above W_int (outside every W_int band; without
    a row, in the default-use range) and the set is used. ``band``: it lies in a window band (W_int's band, or the record's own
    ``band.ranges``) and the set is used; the run decides whether those are training, check or hold-out."""
    from .. import averaging as AV

    x, y, e = _set_arrays(rec)
    rng = (rec.get("selection") or {}).get("default_use_e_range_MeV") or [None, None]
    own = B.ranges(rec)
    edges = set(window_edges(rec))
    if row is not None:
        edges |= set(row.edges())
    else:
        edges |= {v for v in [*rng, *(e for b in own for e in b)] if v is not None}
    try:
        ws = _weights(rec)
    except Exception:  # noqa: BLE001
        ws = None
    I, note = width_for(ws, compute) if ws else (AV.width(), _warn(
        f"WARNING: composition unknown for {set_label(rec)}: I = 0.05E"))
    av = AV.averages(x, y, e, I, edges=sorted(edges))
    if av.E.size == 0:
        return dict(E=av.E, edges=sorted(edges), I=I, I_note=note)
    ok = np.isfinite(av.A)
    Ej, A, sA = av.E[ok], av.A[ok], av.sA[ok]
    bands = [*row.int_check] if row is not None else own
    band = in_bands(Ej, bands) & (status(rec) == "use")
    if row is not None:
        used = ~in_bands(Ej, row.int_) & ~band
    else:
        used = in_bands(Ej, [(rng[0], np.inf if rng[1] is None else rng[1])]) & ~band
    used &= status(rec) == "use"
    if tf is not None and (tf.bins or tf.law):
        fl = AV.envelope(tf.bins, tf.law, Ej)
    else:
        fl = np.full(Ej.shape, np.nan)
    fabs = np.nan_to_num(fl) * A
    return dict(E=Ej, A=A, stat=sA, fluct=fl, total=np.hypot(sA, fabs), used=used, band=band, I_note=note,
                n=av.n[ok], I=I, edges=sorted(edges))


def pieces_without_averages(x, edges, E) -> list[tuple[float, float]]:
    """The pieces of a set between window edges (at least 2 points) that hold no average: narrower than an average's
    window [E-3I, E+3I) anywhere inside them (no one-sided averages)."""
    x = np.sort(np.asarray(x, float))
    if x.size < 2:
        return []
    cuts = [v for v in sorted(edges) if x[0] < v <= x[-1]]
    out = []
    for lo, hi in zip([x[0], *cuts], [*cuts, x[-1]]):
        inside = x[(x >= lo) & ((x < hi) if hi < x[-1] else (x <= hi))]
        if inside.size >= 2 and not np.any((np.asarray(E) >= inside[0]) & (np.asarray(E) <= inside[-1])):
            out.append((float(inside[0]), float(inside[-1])))
    return out


def sigma_tot_figure(rec: dict, stem: str, colour, tf: TargetFluct | None = None, corpus: str = "", compute=True,
                     row=None):
    """One sigma_tot set: its points, the system's integral window (``row``: W_int orange, its window
    bands a labelled bar), the ranges the record itself leaves out, and the averages per piece between the window edges
    (filled: outside W_int, of a used set; half-filled: in a window band; open: the others)."""
    import matplotlib.pyplot as plt

    x, y, e = arrays(rec)
    fig, ax = plt.subplots(figsize=(16, 6.5))
    ax.errorbar(x, y, e, ls="none", marker="o", ms=2, color="0.6", mfc="0.6", mec="0.6", lw=0.4, zorder=2,
                label=f"curated points ({x.size}; error bars: y_err)")
    xlo, xhi = (x[x > 0].min() / 1.6, x.max() * 1.6) if (x > 0).any() else (1e-2, 1e2)
    ax.set_xscale("log")
    ax.set_xlim(xlo, xhi)
    draw_windows(ax, row, xlo, xhi, integral=True)
    nb = len([s for s in window_spans(row, True) if s[2] == "band"])
    for k, (lo, hi) in enumerate(B.ranges(rec)):
        band_bar(ax, max(lo, xlo), min(hi, xhi), f"this set's window-band range {lo:g}–{hi:g} MeV", level=nb + k,
                 label="this set's window-band range" if k == 0 else None)
    shades = ["#f4cccc", "#d9ead3", "#cfe2f3", "#d9d2e9", "#ead1dc"]
    for k, (lo, hi, why) in enumerate(excluded_ranges(rec)):
        a, b = (xlo if lo is None else lo), (xhi if hi is None else hi)
        if b <= xlo or a >= xhi or b <= a:
            continue
        ax.axvspan(max(a, xlo), min(b, xhi), color=shades[k % len(shades)], alpha=0.45, zorder=0, lw=0,
                   label=textwrap.fill(_short(why, 240), 80))
    av = sigma_tot_averages(rec, tf, compute, row)
    if av is not None:
        for lo, hi in pieces_without_averages(x, av["edges"], av["E"]):
            Ic = float(av["I"](np.array([np.sqrt(lo * hi)]))[0])
            ax.annotate(f"no average: {lo:.3g}–{hi:.3g} MeV is narrower\nthan an average's ±3I(E) (I ≈ {Ic:.2g} MeV)",
                        (np.sqrt(lo * hi), 0.04), xycoords=("data", "axes fraction"), ha="center", fontsize=8,
                        color="0.25", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.6", alpha=0.9), zorder=8)
    if av is not None and av["E"].size:
        fill = {"training": dict(mfc=colour), "band": dict(mfc=colour, fillstyle="bottom", mfcalt="white"),
                "other": dict(mfc="white")}
        groups = (("training", av["used"], "outside W_int (used)"),
                  ("band", av["band"], "in a window band"),
                  ("other", ~av["used"] & ~av["band"], "in W_int below its band, or set not used"))
        Iw = np.asarray(av["I"](av["E"]), float)
        ax.errorbar(av["E"], av["A"], xerr=3 * Iw, fmt="none", ecolor=colour, elinewidth=0.7, alpha=0.45, capsize=2.5,
                    zorder=4, label="±3I(E): the points each average takes, [E-3I, E+3I)")
        ax.errorbar(av["E"], av["A"], xerr=Iw, fmt="none", ecolor="k", elinewidth=3.0, alpha=0.6, capsize=0,
                    zorder=4, label="±I(E): the averaging width (Lorentzian half-width)")
        for kind, m, lab in groups:
            if not m.any():
                continue
            mk = dict(marker="D", ms=5, color=colour, mec=colour, **fill[kind])
            ax.errorbar(av["E"][m], av["A"][m], av["total"][m], ls="none", lw=1.0, capsize=2, zorder=5,
                        label=f"I(E) averages, {lab}: experimental ⊕ fluctuation envelope", **mk)
            ax.errorbar(av["E"][m], av["A"][m], av["stat"][m], ls="none", lw=2.6, capsize=0, zorder=6,
                        label="  experimental (pre-floor y_err propagated)", **mk)
    lim = robust_ylim(y)
    if lim is not None:
        ax.set_ylim(*lim)
        _outside_note(ax, y, lim)
    ax.set_xlabel("lab energy (MeV)")
    ax.set_ylabel(r"$\sigma_{\rm tot}$ (b)")
    st = status(rec)
    note = []
    if av is not None and av["I_note"]:
        note.append(av["I_note"])
    if tf is not None and tf.note:
        note.append("fluctuation: " + tf.note)
    title = (f"{corpus}: σ_tot(n) on {stem_label(stem)}, {set_label(rec)} ({st}); {window_title(row, True)}\n"
             f"averages I(E) = max(0.05E, 5D) over [E-3I, E+3I), per piece between window edges, edge-trimmed; "
             f"neighbouring averages correlated")
    warn = [n for n in note if "WARNING" in n]
    ax.set_title(title + ("\n" + textwrap.shorten("; ".join(warn), 200) if warn else ""), fontsize=10,
                 color="C3" if warn else "k")
    if note:
        ax.text(0.01, 0.02, "; ".join(note), transform=ax.transAxes, fontsize=8, color="0.3")
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.005, 1.0), frameon=False)
    ax.grid(alpha=0.25, which="both")
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------------------------------------------------
# the correlation of a system's sigma_tot points
# --------------------------------------------------------------------------------------------------------------------

def correlation_figure(stem: str, records: list[dict], corpus: str = "", row=None):
    """The correlation of the used sigma_tot records' points in use (outside W_int's clear part) implied by their
    correlated terms (``systematics.correlation``: one point per record per third of a decade, y_err on the
    diagonal); records separated by lines and named on the y axis. None without a used point."""
    import matplotlib.pyplot as plt

    from . import systematics as S

    recs = sorted([r for r in records if status(r) == "use"], key=lambda r: (energy_of(r) or 0.0, set_key(r)))

    def used(r):
        x = arrays(r)[0]
        if row is None:
            return np.ones(x.shape, bool)
        return ~in_bands(x, row.int_) | in_bands(x, row.int_check)

    cor = S.correlation(recs, used)
    n = cor["E"].size
    if not n:
        return None
    size = min(18.0, 6.0 + 0.03 * n)
    fig, ax = plt.subplots(figsize=(size + 3.5, size))
    im = ax.imshow(cor["C"], cmap="viridis", vmin=0.0, vmax=1.0, interpolation="nearest", origin="upper")
    ticks, labels = [], []
    for rec, a, b in cor["blocks"]:
        ax.axhline(a - 0.5, color="w", lw=0.6)
        ax.axvline(a - 0.5, color="w", lw=0.6)
        E = cor["E"][a:b]
        ticks.append(0.5 * (a + b - 1))
        labels.append(f"{set_label(rec)} ({E.min():.3g}–{E.max():.3g} MeV)")
    ax.set_yticks(ticks, labels, fontsize=7 if len(ticks) < 40 else 5)
    ax.set_xticks(ticks, [str(i + 1) for i in range(len(ticks))], fontsize=7 if len(ticks) < 40 else 5)
    ax.set_xlabel("record (numbered as on the y axis), points in energy order")
    ax.set_ylabel("record (subentry author year, energy range), points in energy order")
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("correlation of the two points")
    ax.set_title(f"{corpus}: σ_tot(n) on {stem_label(stem)}, correlation of the points in use implied by the "
                 f"correlated terms\n(one point per record per third of a decade; diagonal: y_err; {n} points, "
                 f"{len(ticks)} used records)", fontsize=10)
    fig.tight_layout()
    return fig
