"""Figures of the curated data (they read only the curated JSON; ``trace`` covers EXFOR -> JSON).

- ``differential_figures``: dsigma/dOmega, sigma/sigma_R, A_y and (p,n) per target and observable. Energy slots
  (sets within ``SLOT_MEV`` of the slot's lowest energy share one), at most ``SLOTS_PER_FIGURE`` a figure, the lowest
  energy on top, offset by decades (cross sections) or additively (ratio, A_y); KD03 behind each slot at its energy.
- ``integral_figure``: sigma_tot(n) or sigma_R(p) of one target, every set on one wide log-energy axis, KD03 behind.
- ``sector_overview``: every target of a sector, one small panel each.
- ``sigma_tot_figure``: one sigma_tot set: its points in grey, the excluded ranges shaded with their reasons, and the
  I(E) = max(0.05E, 5D) averages (``nn_corpora.averaging``) with experimental and fluctuation-envelope errors.
  The averaging convention is ``AVERAGING_NOTE``.

Rules (Kyle): plain titles, axes with units and legends inside the figure; data drawn as reported (error bars are the
record's y_err) in front of model curves; excluded / out-of-domain sets drawn with open markers and labelled so;
legends name sets by subentry, first author and year; colours fixed per data set across a target's figures
(``common.Palette``).
"""
from __future__ import annotations

import textwrap
from dataclasses import dataclass

import numpy as np

from . import kd03
from .common import (Palette, arrays, energy_of, is_open, observable, set_key, set_label, status, stem_AZ,
                     stem_label)

SLOT_MEV = 1.0
#: at most this many sets share a slot: where energies are dense (light nuclei below a few MeV: a set every few keV)
#: a 1 MeV slot would hold hundreds; the slot then closes early and the next energies start a new one
MAX_PER_SLOT = 6
SLOTS_PER_FIGURE = 10
MARKERS = ("o", "s", "^", "v", "D", "<", ">", "p", "h", "*")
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


def offsets(obs: str, slots: list[Slot]) -> list[float]:
    """Offset of each slot, top (lowest energy, index 0) first: a factor 10^(-d k) for cross sections (d decades,
    chosen so neighbouring slots barely overlap), an additive shift -k Δ for ratios and A_y."""
    n = len(slots)
    if obs in LOG_OBS:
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


def _marker_kw(rec, colour, marker):
    if is_open(rec):
        return dict(marker=marker, mfc="white", mec=colour, color=colour)
    return dict(marker=marker, mfc=colour, mec=colour, color=colour)


def _legend_label(rec, with_energy=True) -> str:
    lab = set_label(rec)
    if with_energy and energy_of(rec) is not None:
        lab += f", {energy_of(rec):g} MeV"
    st = status(rec)
    return lab + ("" if st == "use" else f" ({st})")


def differential_figures(stem: str, obs: str, projectile: str, records: list[dict], palette: Palette,
                         corpus: str = "", kd: bool = True, compute_kd: bool = True):
    """Yield (figure, slots) for one target, observable and projectile."""
    import matplotlib.pyplot as plt

    A, Z = stem_AZ(stem)
    slots = energy_slots(records)
    pgs = pages(slots)
    for ip, page in enumerate(pgs):
        offs = offsets(obs, page)
        nleg = sum(len(s.records) for s in page)
        fig, ax = plt.subplots(figsize=(15, 4 + 1.05 * len(page)))
        kd_drawn = False
        for s, off in zip(page, offs):
            # KD03 behind, at the slot's energy
            if kd and obs in kd03.QUANTITY and A > 0:
                y = kd03.angular(obs, projectile, A, Z, s.E, compute=compute_kd)
                if y is not None:
                    yy = y * off if obs in LOG_OBS else y + off
                    ax.plot(kd03.THETA, yy, **KD_STYLE, label=None if kd_drawn else f"{kd03.label(A)} at each group's energy")
                    kd_drawn = True
            b = baseline(obs)
            if b is not None:
                ax.axhline(b + off, color="0.85", lw=0.7, zorder=0)
            subs = {}
            for k, r in enumerate(s.records):
                x, y, e = arrays(r)
                key = set_key(r)
                subs[key] = subs.get(key, -1) + 1
                mk = MARKERS[(k) % len(MARKERS)]
                col = palette.of(r)
                yy, ee = (y * off, e * off) if obs in LOG_OBS else (y + off, e)
                ax.errorbar(x, yy, ee, ls="none", ms=4, lw=0.8, capsize=0, zorder=3 + k,
                            label=_legend_label(r), **_marker_kw(r, col, mk))
            # slot label at the right end of the slot's data
            xs = np.concatenate([arrays(r)[0] for r in s.records])
            ys = np.concatenate([arrays(r)[1] for r in s.records])
            xr = float(np.nanmax(xs))
            yr = float(np.nanmedian(ys[xs >= np.nanpercentile(xs, 80)]))
            tag = (f"×10$^{{{int(round(np.log10(off)))}}}$" if obs in LOG_OBS else
                   (f"{off:+g}" if off else "+0"))
            ax.annotate(f"{s.label} ({tag})", (xr, yr * off if obs in LOG_OBS else yr + off),
                        xytext=(6, 0), textcoords="offset points", fontsize=8, va="center", color="0.2")
        if obs in LOG_OBS:
            ax.set_yscale("log")
        ax.set_xlabel(r"$\theta_{\rm cm}$ (deg)")
        ax.set_ylabel(OBS_YLABEL[obs])
        ax.set_xlim(0, 195)
        part = f", part {ip + 1} of {len(pgs)}" if len(pgs) > 1 else ""
        ax.set_title(f"{corpus}: {projectile} {OBS_TITLE[obs]} on {stem_label(stem)}, "
                     f"{page[0].lo:g}–{page[-1].hi:g} MeV{part} (lowest energy on top)")
        ncol = 1 if nleg <= 28 else 2
        ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0), ncol=ncol, frameon=False,
                  title="subentry author year, E (open: excluded / out of domain)", title_fontsize=7)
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


def integral_figure(stem: str, sector: str, records: list[dict], palette: Palette, corpus: str = "",
                    kd: bool = True, compute_kd: bool = True):
    import matplotlib.pyplot as plt

    proj = "neutron" if sector == "neutron_total" else "proton"
    q = r"$\sigma_{\rm tot}$" if proj == "neutron" else r"$\sigma_{\rm R}$"
    fig, ax = plt.subplots(figsize=(22, 8))
    xmin, xmax = np.inf, 0.0
    # large sets first (underneath), small ones on top with larger markers so single points stay visible
    for k, r in enumerate(sorted(records, key=lambda r: (-len(r["data"]["x"]), set_key(r)))):
        x, y, e = arrays(r)
        if x.size == 0:
            continue
        xmin, xmax = min(xmin, x[x > 0].min() if (x > 0).any() else xmin), max(xmax, x.max())
        col = palette.of(r)
        many, few = x.size > 300, x.size <= 5
        ax.errorbar(x, y, e, ls="none", ms=2.5 if many else (7 if few else 4), lw=0.5 if many else 0.8,
                    elinewidth=0.4 if many else 0.8, zorder=3 + k, label=_legend_label(r, False) + f" [{x.size} pt]",
                    **_marker_kw(r, col, "D" if few else "o"))
    if kd and np.isfinite(xmin):
        A, _ = stem_AZ(stem)
        k = kd_integral(stem, proj, compute_kd)
        if k is not None:
            E, s = k
            m = (E >= xmin / 1.5) & (E <= xmax * 1.5)
            lab = kd03.label(A) if A else "KD03, natural-abundance mixture"
            ax.plot(E[m], s[m], **{**KD_STYLE, "lw": 1.8}, label=lab)
    ax.set_xscale("log")
    ax.set_xlabel("lab energy (MeV)")
    ax.set_ylabel(f"{q} (b)")
    ax.set_title(f"{corpus}: {q} ({'n' if proj == 'neutron' else 'p'}) on {stem_label(stem)}, {len(records)} data sets "
                 f"(open markers: excluded / out of domain)")
    ax.grid(alpha=0.25, which="both")
    n = len(records)
    ax.legend(fontsize=7 if n <= 40 else 6, loc="upper left", bbox_to_anchor=(1.005, 1.0), frameon=False,
              ncol=1 if n <= 40 else 2, title="subentry author year", title_fontsize=7)
    fig.tight_layout()
    return fig


def sector_overview(corpus: str, sector: str, by_stem: dict[str, list[dict]], kd: bool = True,
                    compute_kd: bool = False):
    """Every target of a sector, one panel each (sets coloured by each target's own palette)."""
    import matplotlib.pyplot as plt

    from .common import stem_order

    stems = sorted(by_stem, key=stem_order)
    n = len(stems)
    nc = min(6, n)
    nr = -(-n // nc)
    fig, axs = plt.subplots(nr, nc, figsize=(4.2 * nc, 3.3 * nr), squeeze=False)
    proj = "neutron" if sector == "neutron_total" else "proton"
    for ax, stem in zip(axs.ravel(), stems):
        recs = by_stem[stem]
        pal = Palette({sector: recs})
        lo, hi = np.inf, 0
        for r in recs:
            x, y, e = arrays(r)
            if x.size == 0:
                continue
            lo, hi = min(lo, x.min()), max(hi, x.max())
            ax.errorbar(x, y, e, ls="none", ms=1.5 if x.size > 50 else 4, lw=0.3 if x.size > 50 else 0.8, zorder=3,
                        **_marker_kw(r, pal.of(r), "o"))
        if kd and np.isfinite(lo):
            k = kd_integral(stem, proj, compute_kd)
            if k is not None:
                E, s = k
                m = (E >= max(lo, 1e-3) / 1.5) & (E <= hi * 1.5)
                ax.plot(E[m], s[m], **KD_STYLE)
        if np.isfinite(lo) and lo > 0 and hi / lo > 3:
            ax.set_xscale("log")
        ax.set_title(f"{stem_label(stem)} ({len(recs)} set{'s' if len(recs) != 1 else ''})", fontsize=9)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.2, which="both")
    for ax in axs.ravel()[n:]:
        ax.set_visible(False)
    for ax in axs[-1]:
        ax.set_xlabel("lab energy (MeV)", fontsize=8)
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$\sigma$ (b)", fontsize=8)
    q = "σ_tot(n)" if proj == "neutron" else "σ_R(p)"
    fig.suptitle(f"{corpus} {sector}: {q}, every target (grey: KD03; open markers: excluded / out of domain)",
                 fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / fig.get_size_inches()[1]))
    return fig


# --------------------------------------------------------------------------------------------------------------------
# sigma_tot per subentry: excluded ranges and the energy averages
# --------------------------------------------------------------------------------------------------------------------

def excluded_ranges(rec: dict) -> list[tuple[float | None, float | None, str]]:
    """(lo, hi, reason) of the energy ranges the curation keeps out of default use (None: open end)."""
    from .. import chain as C

    out = []
    reg = rec.get("regions") or {}
    det = reg.get("limit_details") or {}
    if det.get("floor_MeV") is not None:
        out.append((None, float(det["floor_MeV"]), f"below the {det['floor_MeV']:g} MeV floor (not written)"))
    sel = rec.get("selection") or {}
    rng = sel.get("default_use_e_range_MeV")
    if rng:
        lo, hi = rng
        why = det.get("default_use_reason") or "; ".join(sel.get("reasons") or []) or "default-use range"
        if lo is not None:
            elow = det.get("E_low_MeV")
            tag = f"below default use (E_low = {elow:g} MeV)" if elow is not None else f"below default use ({lo:g} MeV)"
            out.append((None, float(lo), tag + ": " + _short(why)))
        if hi is not None:
            out.append((float(hi), None, f"above default use ({hi:g} MeV): " + _short(why)))
    band = reg.get("excluded_band_MeV")
    if band:
        out.append((float(band[0]), float(band[1]), "excluded band: " + _short(reg.get("excluded_band_reason", ""))))
    for s in C.chain_of(rec):
        if isinstance(s, C.Window) and s.removed and s.units == "MeV":
            if s.lo is not None:
                out.append((None, float(s.lo), f"trimmed (window ≥ {s.lo:g} MeV): " + _short(s.reason)))
            if s.hi is not None:
                out.append((float(s.hi), None, f"trimmed (window ≤ {s.hi:g} MeV): " + _short(s.reason)))
    if status(rec) != "use":
        out.append((None, None, f"whole set {status(rec)}: " + _short("; ".join((rec.get("curation") or {}).get("reasons") or [rec.get("out_of_domain_reason", "")]))))
    return out


#: what the averages are and what their error bars understate (printed with every sigma_tot figure and dossier section)
AVERAGING_NOTE = (
    "Each average uses the points in [E-3I, E+3I) (lower edge included, upper excluded), Lorentzian weights truncated "
    "there, energy-interval weighted, on a grid spaced 2I and trimmed so that every window lies inside the data. "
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

    return [(a, z, f) for a, z, f in composition.weights(rec, min_fraction=0.01, remainder="natural").isotopes]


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


def sigma_tot_averages(rec: dict, tf: TargetFluct | None, compute=True):
    """dict(E, A, stat, fluct, total, I_note, n) of one set's averages over its default-use range (all its points if
    it is not used)."""
    from .. import averaging as AV

    x, y, e = _set_arrays(rec)
    if status(rec) == "use":
        rng = (rec.get("selection") or {}).get("default_use_e_range_MeV")
        if rng:
            m = np.ones(x.size, bool)
            if rng[0] is not None:
                m &= x >= rng[0]
            if rng[1] is not None:
                m &= x <= rng[1]
            x, y, e = x[m], y[m], e[m]
    if x.size < 3:
        return None
    try:
        ws = _weights(rec)
    except Exception:  # noqa: BLE001
        ws = None
    I, note = width_for(ws, compute) if ws else (AV.width(), _warn(
        f"WARNING: composition unknown for {set_label(rec)}: I = 0.05E"))
    av = AV.averages(x, y, e, I)
    ok = np.isfinite(av.A)
    Ej, A, sA = av.E[ok], av.A[ok], av.sA[ok]
    if tf is not None and (tf.bins or tf.law):
        fl = AV.envelope(tf.bins, tf.law, Ej)
    else:
        fl = np.full(Ej.shape, np.nan)
    fabs = np.nan_to_num(fl) * A
    return dict(E=Ej, A=A, stat=sA, fluct=fl, total=np.hypot(sA, fabs), I_note=note, n=av.n[ok], I=I)


def sigma_tot_figure(rec: dict, stem: str, colour, tf: TargetFluct | None = None, corpus: str = "", compute=True):
    import matplotlib.pyplot as plt

    x, y, e = arrays(rec)
    fig, ax = plt.subplots(figsize=(16, 6.5))
    ax.errorbar(x, y, e, ls="none", marker="o", ms=2, color="0.6", mfc="0.6", mec="0.6", lw=0.4, zorder=2,
                label=f"curated points ({x.size}; error bars: y_err)")
    xlo, xhi = (x[x > 0].min() / 1.6, x.max() * 1.6) if (x > 0).any() else (1e-2, 1e2)
    shades = ["#f4cccc", "#fce5cd", "#d9ead3", "#cfe2f3", "#d9d2e9", "#ead1dc"]
    for k, (lo, hi, why) in enumerate(excluded_ranges(rec)):
        a, b = (xlo if lo is None else lo), (xhi if hi is None else hi)
        if b <= xlo or a >= xhi or b <= a:
            continue
        ax.axvspan(max(a, xlo), min(b, xhi), color=shades[k % len(shades)], alpha=0.55, zorder=0, lw=0,
                   label=textwrap.fill(_short(why, 240), 80))
    av = sigma_tot_averages(rec, tf, compute)
    if av is not None and av["E"].size:
        ax.errorbar(av["E"], av["A"], av["total"], ls="none", marker="D", ms=5, color=colour, lw=1.0, capsize=2,
                    zorder=5, label="I(E) averages: experimental ⊕ fluctuation envelope")
        ax.errorbar(av["E"], av["A"], av["stat"], ls="none", marker="D", ms=5, color=colour, lw=2.6, capsize=0,
                    zorder=6, label="  experimental (pre-floor y_err propagated)")
    ax.set_xscale("log")
    ax.set_xlim(xlo, xhi)
    ax.set_xlabel("lab energy (MeV)")
    ax.set_ylabel(r"$\sigma_{\rm tot}$ (b)")
    st = status(rec)
    note = []
    if av is not None and av["I_note"]:
        note.append(av["I_note"])
    if tf is not None and tf.note:
        note.append("fluctuation: " + tf.note)
    title = (f"{corpus}: σ_tot(n) on {stem_label(stem)}, {set_label(rec)} ({st}); averages I(E) = max(0.05E, 5D) "
             f"over [E-3I, E+3I), edge-trimmed; neighbouring averages correlated")
    warn = [n for n in note if "WARNING" in n]
    ax.set_title(title + ("\n" + textwrap.shorten("; ".join(warn), 200) if warn else ""), fontsize=10,
                 color="C3" if warn else "k")
    if note:
        ax.text(0.01, 0.02, "; ".join(note), transform=ax.transAxes, fontsize=8, color="0.3")
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.005, 1.0), frameon=False)
    ax.grid(alpha=0.25, which="both")
    fig.tight_layout()
    return fig
