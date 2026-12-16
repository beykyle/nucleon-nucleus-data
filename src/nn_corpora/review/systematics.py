"""Correlated systematics of the angle-integrated records, for the review: the profile u(E) of each term of a
record's ``normalization_components``, the records that share a term's group, the correlation of the points they
imply, and the common page ``systematics.html`` that states and justifies each kind of term with worked examples from
the build (``write_page``).

The model (docs/METHODS.md, "Normalisation components and shape terms"): y_true = y (1 + sum_m c_m u_m(E)), one
coefficient c_m per group, shared by every record of the group, c_m ~ N(0, 1) (class A self-shielding: N(1, 1), the
prior mean only shifts). Relative to the values, the covariance of points i and j is
delta_ij (y_err_i / y_i)^2 + sum_m u_m(E_i) u_m(E_j), over the groups m both records belong to.
"""
from __future__ import annotations

import html
import json
from functools import lru_cache
from pathlib import Path

import numpy as np

from .. import decisions as D
from . import common as R

#: the self-shielding profiles are tabulated on factor-1.25 energy bins (``integral_curate.self_shielding``): a point
#: takes the value of the bin that holds it (the nearest grid point in log E), 0 outside the bins and above the last
#: s(E) step
TAB_BIN_RATIO = 1.25
#: energies (MeV) at which the worked examples evaluate the terms
EXAMPLE_E = (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 20.0, 50.0, 100.0, 200.0, 300.0)
#: points per decade of energy in the correlation figure (one point of each record per bin)
CORR_PER_DECADE = 3


def esc(s) -> str:
    return html.escape(str(s), quote=True)


# --------------------------------------------------------------------------------------------------------------------
# the terms of a record
# --------------------------------------------------------------------------------------------------------------------

def components(rec: dict) -> list[dict]:
    """The record's correlated terms: its ``normalization_components``, else one scale term of its
    ``systematic_normalization_error`` (group: its normalisation group, ``common.colour_key``)."""
    comps = rec.get("normalization_components")
    if comps:
        return list(comps)
    f = float((rec.get("data") or {}).get("systematic_normalization_error") or 0.0)
    return [{"group": R.colour_key(rec), "fraction": f, "kind": "scale", "reason": "the set's normalisation"}] if f else []


def drift_b(E, E0: float, E_ref: float) -> np.ndarray:
    """b(E) = (E - E0) / (E_ref - E0) above E0, 0 below."""
    E = np.asarray(E, float)
    return np.where(E > E0, (E - E0) / (E_ref - E0), 0.0)


def _tabulated(grid, values, E) -> np.ndarray:
    E = np.atleast_1d(np.asarray(E, float))
    g, v = np.asarray(grid or [], float), np.asarray(values or [], float)
    if not g.size:
        return np.zeros(E.shape)
    k = np.abs(np.log(np.clip(E, 1e-12, None))[:, None] - np.log(g)[None, :]).argmin(axis=1)
    half = np.sqrt(TAB_BIN_RATIO)
    inside = (E >= g[0] / half) & (E < g[-1] * half) & (E < D.SELF_SHIELDING_EDGES[-1])
    return np.where(inside, v[k], 0.0)


def profile(comp: dict, E) -> np.ndarray:
    """u(E) of one term (a fraction of the value): a scale term its fraction; ``linear above E0`` the fraction (the
    amplitude a) times b(E); ``step below E_max`` the fraction below E_max; ``tabulated`` its ``fraction_profile``."""
    E = np.atleast_1d(np.asarray(E, float))
    f = float(comp.get("fraction") or 0.0)
    if comp.get("kind", "scale") == "scale":
        return np.full(E.shape, f)
    form = comp.get("form")
    if form == "linear above E0":
        return f * drift_b(E, float(comp["E0_MeV"]), float(comp["E_ref_MeV"]))
    if form == "step below E_max":
        return np.where(E < float(comp["E_max_MeV"]), f, 0.0)
    if form == "tabulated":
        return _tabulated(comp.get("E_MeV"), comp.get("fraction_profile"), E)
    raise ValueError(f"unknown shape form {form!r} of group {comp.get('group')!r}")


def prior_mean(comp: dict, E) -> np.ndarray:
    """The term's prior mean shift (a fraction; class A self-shielding), else 0."""
    if comp.get("prior_mean_profile"):
        return _tabulated(comp.get("E_MeV"), comp["prior_mean_profile"], E)
    return np.zeros(np.atleast_1d(np.asarray(E, float)).shape)


def form_of(comp: dict) -> str:
    return "scale" if comp.get("kind", "scale") == "scale" else str(comp.get("form", ""))


def size(comp: dict) -> str:
    """The term's size in words: "5 %", "a = 6.79 % at 300 MeV, linear above 50 MeV", ..."""
    f = 100 * float(comp.get("fraction") or 0.0)
    form = form_of(comp)
    if form == "scale":
        return f"{f:.3g} %"
    if form == "linear above E0":
        return f"a = {f:.3g} % at {comp['E_ref_MeV']:g} MeV, linear above {comp['E0_MeV']:g} MeV"
    if form == "step below E_max":
        return f"{f:.3g} % below {comp['E_max_MeV']:g} MeV"
    E = comp.get("E_MeV") or []
    rng = f", {min(E):.3g}–{max(E):.3g} MeV" if E else ""
    return f"up to {f:.3g} %{rng}" + (", signed (prior mean = 1 σ)" if comp.get("prior_mean_profile") else "")


def mode_of(comp: dict) -> str:
    """The term's mode: normalisation, high_energy_drift, self_shielding_class, self_shielding_tau, low_energy_step."""
    if comp.get("mode"):
        return comp["mode"]
    return {"scale": "normalisation", "step below E_max": "low_energy_step"}.get(form_of(comp), form_of(comp))


# --------------------------------------------------------------------------------------------------------------------
# the records of a group
# --------------------------------------------------------------------------------------------------------------------

@lru_cache(None)
def _members(data: str, corpus: str, sector: str) -> dict:
    out: dict = {}
    for p in sorted((Path(data) / corpus / sector).glob("*.json")):
        for r in R.load(p):
            for c in components(r):
                out.setdefault(c["group"], []).append((p.stem, R.set_key(r)))
    return out


def members(data: Path, corpus: str, sector: str) -> dict[str, list[tuple[str, str]]]:
    """{group: [(target stem, set key)]}: every record of the corpus's sector in each group of its terms."""
    return _members(str(Path(data).resolve()), corpus, sector)


def others(data: Path, corpus: str, sector: str, group: str, stem: str, key: str) -> list[str]:
    """The other records of a group, "set key (stem)"."""
    return [f"{k} ({s})" for s, k in members(data, corpus, sector).get(group, []) if (s, k) != (stem, key)]


# --------------------------------------------------------------------------------------------------------------------
# the correlation of a system's points
# --------------------------------------------------------------------------------------------------------------------

def pick_points(x, per_decade: int = CORR_PER_DECADE) -> np.ndarray:
    """Indices of one point per log-energy bin (``per_decade`` bins a decade, on a fixed grid): the point nearest the
    bin's centre in log E."""
    x = np.asarray(x, float)
    ok = np.flatnonzero(x > 0)
    if not ok.size:
        return ok
    lx = np.log10(x[ok]) * per_decade
    b = np.floor(lx)
    out = []
    for k in np.unique(b):
        m = np.flatnonzero(b == k)
        out.append(ok[m[np.argmin(np.abs(lx[m] - (k + 0.5)))]])
    return np.asarray(out, int)


def correlation(records: list[dict], used=None, per_decade: int = CORR_PER_DECADE) -> dict:
    """The correlation of the records' points implied by their terms and y_err: one point per record and log-energy
    bin (``pick_points``) among the points ``used(rec)`` marks (default all). Returns dict(C (correlation), V (relative
    covariance), E, blocks [(record, start, stop)])."""
    E, rel, blocks, comps = [], [], [], []
    for rec in records:
        x, y, e = R.arrays(rec)
        m = np.ones(x.shape, bool) if used is None else np.asarray(used(rec), bool)
        idx = np.flatnonzero(m)
        idx = idx[pick_points(x[idx], per_decade)] if idx.size else idx
        idx = idx[np.argsort(x[idx])]
        if not idx.size:
            continue
        blocks.append((rec, len(E), len(E) + idx.size))
        E += list(x[idx])
        rel += list(e[idx] / np.abs(y[idx]))
        comps.append((rec, idx))
    n = len(E)
    V = np.diag(np.square(rel)) if n else np.zeros((0, 0))
    u: dict = {}
    for (rec, start, stop), (_, idx) in zip(blocks, comps):
        x = R.arrays(rec)[0]
        for c in components(rec):
            col = u.setdefault(c["group"], np.zeros(n))
            col[start:stop] = profile(c, x[idx])
    for col in u.values():
        V += np.outer(col, col)
    d = np.sqrt(np.diag(V)) if n else np.zeros(0)
    C = V / np.outer(d, d) if n else V
    return dict(C=C, V=V, E=np.asarray(E), blocks=blocks)


# --------------------------------------------------------------------------------------------------------------------
# the common page
# --------------------------------------------------------------------------------------------------------------------

def modes_file(data: Path, corpus: str) -> dict:
    p = Path(data) / corpus / "systematic_modes.json"
    return json.loads(p.read_text()) if p.exists() else {}


def _sigma_tot(data: Path):
    """(corpus, stem, record) of every sigma_tot record of the build."""
    from .items import CORPORA

    for corpus in CORPORA:
        for p in sorted((Path(data) / corpus / "neutron_total").glob("*.json")):
            for r in R.load(p):
                yield corpus, p.stem, r


def examples(data: Path) -> dict[str, tuple[str, str, dict]]:
    """The worked examples: a Pruitt 2020 record (EXFOR 14661) with a drift term, a Finlay 1993 record (13569) with
    implausible point errors, a natNi record with self-shielding (with the tau mode where one has it), and a record
    with a low-energy step term; {name: (corpus, stem, record)} for those the build has."""
    out: dict = {}
    nat_ni = []
    for corpus, stem, r in _sigma_tot(data):
        sub = str(r["EXFORAccessionNumber"])
        modes = {mode_of(c) for c in components(r)}
        if "pruitt" not in out and sub.startswith("14661") and "high_energy_drift" in modes:
            out["pruitt"] = (corpus, stem, r)
        if "finlay" not in out and sub.startswith("13569") and r.get("implausible_point_errors"):
            out["finlay"] = (corpus, stem, r)
        if stem == "Ni_0" and "self_shielding_class" in modes:
            nat_ni.append((("self_shielding_tau" not in modes), sub, (corpus, stem, r)))
        if "step" not in out and "low_energy_step" in modes:
            out["step"] = (corpus, stem, r)
    if nat_ni:
        out["natNi"] = sorted(nat_ni, key=lambda t: t[:2])[0][2]
    return out


def _pct(v: float) -> str:
    return f"{100 * v:.3g} %"


def example_table(rec: dict) -> str:
    """The record's terms evaluated at its first energy and at ``EXAMPLE_E`` inside its energy range (so the
    self-shielding steps below 6.5 MeV show): u(E) per term, the prior mean of a signed
    term, the systematic total sqrt(sum u^2) and the point error y_err / y nearest each energy."""
    x, y, e = R.arrays(rec)
    Es = sorted({round(float(x.min()), 3)} | {E for E in EXAMPLE_E if x.min() < E <= x.max()}) if x.size else []
    if not Es:
        return ""
    head = "<tr><th>term (group)</th><th>form</th>" + "".join(f"<th>{E:g} MeV</th>" for E in Es) + "</tr>"
    rows, tot = [], np.zeros(len(Es))
    for c in components(rec):
        u = profile(c, Es)
        tot += u ** 2
        rows.append(f"<tr><td>{esc(c['group'])}</td><td>{esc(form_of(c))}</td>"
                    + "".join(f"<td>{_pct(v)}</td>" for v in u) + "</tr>")
        if c.get("prior_mean_profile"):
            rows.append(f"<tr><td class=muted>prior mean of {esc(c['group'])}</td><td></td>"
                        + "".join(f"<td>+{_pct(v)}</td>" for v in prior_mean(c, Es)) + "</tr>")
    near = [int(np.argmin(np.abs(np.log(x / E)))) for E in Es]
    rows.append("<tr><td><b>all correlated terms, sqrt(Σ u²)</b></td><td></td>"
                + "".join(f"<td><b>{_pct(np.sqrt(v))}</b></td>" for v in tot) + "</tr>")
    rows.append("<tr><td>y_err / y of the nearest point (uncorrelated)</td><td></td>"
                + "".join(f"<td>{_pct(e[i] / abs(y[i]))} <span class=muted>({x[i]:.3g})</span></td>" for i in near)
                + "</tr>")
    return "<table>" + head + "".join(rows) + "</table>"


def _drift_rows(modes: dict) -> tuple[list[tuple], float]:
    """(bin rows (E_lo, E_hi, b at the centre, midpoint deficit d), a) of the drift prior's derivation."""
    m = modes["modes"]["high_energy_drift"]
    E0, Er = float(m["E0_MeV"]), float(m["E_ref_MeV"])
    rows = []
    for b in m["prior"]["overlap_table"]:
        lo, hi = b["E_MeV"]
        rows.append((lo, hi, float(drift_b(0.5 * (lo + hi), E0, Er)), 0.5 * sum(b["deficit"])))
    bb = np.array([r[2] for r in rows])
    dd = np.array([r[3] for r in rows])
    return rows, float((dd * bb).sum() / (bb ** 2).sum() / np.sqrt(2))


def drift_figure(modes: dict):
    """The overlap table's deficits against energy and the drift fitted to them, sqrt(2) a b(E)."""
    import matplotlib.pyplot as plt

    m = modes["modes"]["high_energy_drift"]
    E0, Er = float(m["E0_MeV"]), float(m["E_ref_MeV"])
    rows, a = _drift_rows(modes)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    E = np.linspace(0, Er, 301)
    ax.plot(E, 100 * np.sqrt(2) * a * drift_b(E, E0, Er), color="0.3", lw=1.5, zorder=1,
            label=f"√2 a b(E), a = {100 * a:.2f} % (the rms difference of two setups)")
    for k, b in enumerate(m["prior"]["overlap_table"]):
        lo, hi = b["E_MeV"]
        d0, d1 = b["deficit"]
        ax.errorbar(0.5 * (lo + hi), 100 * 0.5 * (d0 + d1), xerr=0.5 * (hi - lo), yerr=50 * (d1 - d0), fmt="o",
                    color="C0", ms=6, capsize=3, zorder=3,
                    label="Pruitt 2020 overlap table: deficit range per bin (midpoint)" if k == 0 else None)
    ax.axvline(E0, color="0.6", ls=":", lw=1)
    ax.text(E0, 0.2, f" E0 = {E0:g} MeV", fontsize=8, color="0.3")
    ax.set_xlabel("neutron energy (MeV)")
    ax.set_ylabel("deficit of one approach against the other (%)")
    ax.set_title("High-energy drift: the overlap table and the fitted amplitude")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def shielding_figure(modes: dict):
    """s(E) of each self-shielding class (the bias per unit optical depth)."""
    import matplotlib.pyplot as plt

    m = modes["modes"]["self_shielding_class"]
    edges = [0.0] + list(m["s_edges_MeV"])
    fig, ax = plt.subplots(figsize=(8, 4.2))
    rows = [(f"class {k}", v) for k, v in m["class_s"].items()]
    rows += [(f"class A, Z = {z} (element values)", v) for z, v in (m.get("element_s") or {}).items()]
    E = np.concatenate([[0.01], np.repeat(edges[1:], 2), [20.0]])
    for k, (lab, s) in enumerate(rows):
        vals = np.concatenate([np.repeat(s, 2), [0.0, 0.0]])
        ax.plot(E, 100 * vals, color=f"C{k}", lw=2, ls="-" if "Z" not in lab else "--", label=lab)
    ax.set_xscale("log")
    ax.set_xlim(0.01, 20)
    ax.set_xlabel("neutron energy (MeV)")
    ax.set_ylabel("s(E): bias per unit optical depth (%)")
    ax.set_title("Self-shielding: s(E) per class")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    return fig


def _members_html(groups: dict, limit: int = 12) -> str:
    out = []
    for g, d in groups.items():
        recs = d.get("records", []) if isinstance(d, dict) else list(d)
        setup = d.get("setup", "") if isinstance(d, dict) else ""
        shown = ", ".join(recs[:limit]) + (f", … ({len(recs)} records)" if len(recs) > limit else "")
        out.append(f"<tr><td>{esc(g)}</td><td>{esc(setup)}</td><td>{len(recs)}</td><td class=small>{esc(shown)}</td></tr>")
    return ("<table><tr><th>group</th><th>setup</th><th>records</th><th>which</th></tr>" + "".join(out) + "</table>"
            if out else "")


def _save(fig, path: Path) -> None:
    import matplotlib.pyplot as plt

    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=90, bbox_inches="tight")
    plt.close(fig)


PAGE_CSS = """
body { font-family: system-ui, sans-serif; margin: 1.5em; max-width: 1300px; color: #222; line-height: 1.4; }
h2 { border-bottom: 2px solid #ddd; margin-top: 1.6em; }
table { border-collapse: collapse; margin: 0.6em 0; font-size: 13px; }
th, td { border: 1px solid #ccc; padding: 3px 6px; vertical-align: top; text-align: left; }
th { background: #f2f2f2; } .muted { color: #777; } .small { font-size: 12px; }
pre.f { background: #f7f7f7; padding: 0.5em 0.8em; border-left: 3px solid #bbb; }
img.fig { max-width: 100%; border: 1px solid #ddd; margin: 0.4em 0; }
"""


def write_page(data: Path, out: Path) -> Path:
    """``out/systematics.html``: every correlated systematic of the sigma_tot records, its formula, its prior and why,
    with worked examples from the build (``examples``); figures under ``out/systematics/``."""
    from . import trace as T

    data, out = Path(data), Path(out)
    fdir = out / "systematics"
    corpora = [c for c in ("elm", "elm_light", "elm_test") if modes_file(data, c)]
    modes = modes_file(data, corpora[0]) if corpora else {}
    ex = examples(data)
    M = modes.get("modes", {})
    h = [f"<!DOCTYPE html><html><head><meta charset=utf-8><title>Correlated systematics</title><style>{PAGE_CSS}"
         "</style></head><body><p><a href='index.html'>index</a></p><h1>Correlated systematics of the σ_tot records</h1>",
         "<p>Every σ_tot record lists its correlated terms in <code>normalization_components</code>; each mode is defined "
         "once per corpus in <code>data/&lt;corpus&gt;/systematic_modes.json</code> "
         f"({', '.join(esc(c) for c in corpora) or 'none in this build'}). docs/METHODS.md, \"Normalisation components "
         "and shape terms\", is the reference; this page shows the same with numbers from the build.</p>",
         "<h2>The model</h2><pre class=f>y_true(E) = y(E) · (1 + Σ_m c_m u_m(E))\n"
         "c_m ~ N(0, 1), one coefficient per group m, shared by every record of the group (class A self-shielding: "
         "N(1, 1))\nu_m(E) = the term's fraction (scale) or its profile (shape)\n\n"
         "relative covariance of two points i, j:  V_ij = δ_ij (y_err_i / y_i)² + Σ_m u_m(E_i) u_m(E_j)\n"
         "(the sum over the groups both records belong to)</pre>"
         "<p>The calibration marginalises the coefficients analytically. A shape term is never added to y_err: it "
         "correlates every point of every record of its group. The diagonal y_err includes the ELM per-point floor, "
         f"y_err ≥ {100 * _floor():.0f} % of y on cross sections. Each system page shows the correlation this implies "
         "between its records' points.</p>"]

    # 1 sample normalisation
    nm = M.get("normalisation", {})
    h.append("<h2 id=normalisation>1. Sample normalisation (scale)</h2>"
             f"<p>{esc(nm.get('definition', 'one scale term per physical sample'))}. A record's own statement sets it "
             f"(authors, ERR-ANALYS, EXFOR's constant columns in quadrature); without one it is "
             f"{100 * float(nm.get('default_fraction', 0.05)):.0f} %. Why per sample: target thickness (atoms/b) is "
             "the dominant scale of a transmission measurement, and runs with one sample share it, while two samples "
             "of one experiment do not. There is no facility-wide scale term; a measured split of a normalisation "
             "into separately correlated parts is listed as separate scale terms "
             "(<code>decisions.NORM_COMPONENTS</code>).</p><pre class=f>u(E) = f (constant)</pre>")
    shared = {}
    for corpus in corpora:
        for g, recs in members(data, corpus, "neutron_total").items():
            if "/sample/" in g and len(recs) > 1:
                shared[f"{corpus}: {g}"] = {"records": [f"{k} ({s})" for s, k in recs]}
    if shared:
        h.append("<p>Samples shared by several records in this build:</p>" + _members_html(shared))

    # 2 drift
    dr = M.get("high_energy_drift")
    if dr:
        rows, a = _drift_rows(modes)
        E0, Er = float(dr["E0_MeV"]), float(dr["E_ref_MeV"])
        scale = float(dr["prior"]["amplitude"]["scale"])
        _save(drift_figure(modes), fdir / "drift.png")
        h.append(
            "<h2 id=drift>2. High-energy drift (shape, linear above E0)</h2>"
            f"<p>{esc(dr.get('evidence', ''))}.</p>"
            f"<pre class=f>u_g(E) = a · b(E),  b(E) = (E − {E0:g}) / ({Er:g} − {E0:g}) for E &gt; {E0:g} MeV, 0 below;"
            f"  b({Er:g} MeV) = 1\nc_g ~ N(0, 1), i.e. the drift of setup g is c_g a b(E) ~ N(0, (a b(E))²)\n"
            f"a: half-normal prior of scale {scale:g} (the record's fraction is this scale)</pre>"
            "<p>Why this a: two independent setups differ by √2 a b(E) (rms). The least-squares fit of √2 a b to the "
            "overlap table's midpoint deficits d at the bin centres b gives</p>"
            "<pre class=f>a = Σ d·b / Σ b² / √2</pre>"
            "<table><tr><th>bin (MeV)</th><th>b at the centre</th><th>deficit d (midpoint)</th><th>d·b</th>"
            "<th>b²</th></tr>"
            + "".join(f"<tr><td>{lo:g}–{hi:g}</td><td>{b:.2f}</td><td>{_pct(d)}</td><td>{d * b:.4f}</td>"
                      f"<td>{b * b:.2f}</td></tr>" for lo, hi, b, d in rows)
            + f"<tr><td><b>sum</b></td><td></td><td></td><td><b>{sum(d * b for *_, b, d in rows):.4f}</b></td>"
            f"<td><b>{sum(b * b for *_, b, d in rows):.2f}</b></td></tr></table>"
            f"<p>a = {sum(d * b for *_, b, d in rows):.4f} / {sum(b * b for *_, b, d in rows):.2f} / √2 = "
            f"<b>{a:.4f}</b> (the records carry {scale:g}).</p>"
            "<img class=fig src='systematics/drift.png'>"
            f"<p>One coefficient per detector setup or run configuration ({esc(dr.get('group_key', ''))}). Pruitt 2020 C "
            "(14661014) and Pb (14661015) are in the Ni and Rh configuration as a best guess: the paper does not state "
            "their configuration, and their EXFOR energy grid (first energy 2.50475 MeV, resolution 0.0081 MeV) is the "
            "Ni and Rh sets' (the Sn and O sets start at 3.00567 MeV, 0.0113 MeV).</p>"
            + _members_html(dr.get("groups", {})))

    # 3 self-shielding
    ss = M.get("self_shielding_class")
    if ss:
        _save(shielding_figure(modes), fdir / "self_shielding.png")
        edges = ss["s_edges_MeV"]
        cols = [f"below {edges[0]:g} MeV"] + [f"{a:g}–{b:g} MeV" for a, b in zip(edges[:-1], edges[1:])]
        trs = "".join(f"<tr><td>{esc(k)}</td>" + "".join(f"<td>{v:g}</td>" for v in s) + f"<td>{esc(ss['prior'].get(k, ''))}</td></tr>"
                      for k, s in ss["class_s"].items())
        trs += "".join(f"<tr><td>A, Z = {esc(z)}</td>" + "".join(f"<td>{v:g}</td>" for v in s) + "<td>element values of class A</td></tr>"
                       for z, s in (ss.get("element_s") or {}).items())
        h.append(
            "<h2 id=self_shielding>3. Resonance self-shielding (shape, tabulated)</h2>"
            "<p>A transmission sample of optical depth τ = n σ̄ (n atoms/b) measures σ_eff = −ln⟨T⟩ / n, below ⟨σ⟩ "
            "where σ fluctuates within the resolution. The bias is τ(E) s(E), s the bias per unit optical depth, a step "
            "function of E per class of nucleus (from thin / thick sample pairs of one experiment and Perey's "
            f"self-shielding analysis: {esc(ss.get('evidence', ''))}).</p>"
            "<table><tr><th>class</th>" + "".join(f"<th>{esc(c)}</th>" for c in cols) + "<th>prior</th></tr>" + trs + "</table>"
            f"<pre class=f>{esc(ss.get('definition', ''))}\ncap: each term at most {100 * float(ss.get('cap', 0.3)):.0f} %</pre>"
            "<p>Class A (near closed shells, few broad resonances) is signed: shielding only lowers the measured cross "
            "section, so its fraction_profile and prior_mean_profile are both τ s / 2: c_A ~ N(1, 1) puts the centre "
            "at +τ s / 2 with 1 σ τ s / 2. Classes B and C are zero-mean with 1 σ τ s. A natural sample takes one term "
            "per class present, weighted by the atom fraction w of the class. One coefficient per class, shared by "
            "every σ_tot record of the class (groups below).</p><img class=fig src='systematics/self_shielding.png'>"
            + _members_html(ss.get("groups", {})))
    tau = M.get("self_shielding_tau")
    if tau:
        widen = float(np.sqrt(D.SELF_SHIELDING_TAU_WIDEN ** 2 - 1.0))
        h.append(
            "<h2 id=tau>4. Unknown sample thickness: the τ mode (shape, per record)</h2>"
            f"<p>Where the sample thickness is not stated, τ = ln 2 is assumed (about 50 % transmission). The record "
            f"then gets a mode of its own, <code>{esc(tau.get('group_key', ''))}</code>, of √({D.SELF_SHIELDING_TAU_WIDEN:g}² − 1) = "
            f"{widen:.3f} times its class terms, so that its self-shielding term and this one together are "
            f"{D.SELF_SHIELDING_TAU_WIDEN:g} times the class term: √(1 + {widen:.3f}²) = {D.SELF_SHIELDING_TAU_WIDEN:g}.</p>"
            f"<pre class=f>u_τ(E) = √({D.SELF_SHIELDING_TAU_WIDEN:g}² − 1) · Σ_k u_k(E),  c ~ N(0, 1), one per record</pre>"
            f"<p>{len(tau.get('records', []))} records of {esc(corpora[0])} have one.</p>")
    # 5 low-energy steps
    steps = [(c, s, r, comp) for c, s, r in _sigma_tot(data) for comp in components(r)
             if form_of(comp) == "step below E_max"]
    h.append("<h2 id=step>5. Low-energy step terms (shape, step below E_max)</h2>"
             "<p>Where two sets disagree below some energy and the cause is not identified, the set named gets a "
             "zero-mean term of its own, constant below E_max (<code>decisions.LOW_E_SET_SYSTEMATIC</code>), so a fit "
             "can let the two disagree there without moving the rest of either set.</p>"
             "<pre class=f>u(E) = f for E &lt; E_max, 0 above;  c ~ N(0, 1), one per record</pre>")
    if steps:
        h.append("<table><tr><th>record</th><th>system</th><th>size</th><th>reason</th></tr>" + "".join(
            f"<tr><td>{esc(R.set_label(r))}</td><td>{esc(c)}/{esc(s)}</td><td>{esc(size(comp))}</td>"
            f"<td class=small>{esc(comp.get('reason', ''))}</td></tr>" for c, s, r, comp in steps) + "</table>")
    else:
        h.append("<p>None in this build.</p>")
    # 6 implausible point errors
    imp = [(c, s, r) for c, s, r in _sigma_tot(data) if r.get("implausible_point_errors")]
    h.append("<h2 id=implausible>6. Implausible point errors</h2>"
             "<p>Not a correlated term: where a set's reported per-point errors are implausibly small over an energy "
             "range (<code>decisions.IMPLAUSIBLE_POINT_ERRORS</code>), the record keeps its values and errors, names the "
             "range and reason in <code>implausible_point_errors</code>, and its points there take the per-point floor "
             "(the diagonal of V). The consistency report's error statistics leave these points out.</p>")
    if imp:
        rows = []
        for c, s, r in imp:
            ipe = r["implausible_point_errors"]
            lo, hi = ipe.get("e_range_MeV") or [None, None]
            x, y, e = R.arrays(r)
            from .. import chain as C

            pre = np.asarray(C.pre_floor_errors(r), float)
            m = ((x >= lo) if lo is not None else True) & ((x <= hi) if hi is not None else True)
            stat = (f"median y_err / y there: reported {_pct(np.median(pre[m] / np.abs(y[m])))}, curated "
                    f"{_pct(np.median(e[m] / np.abs(y[m])))} ({int(np.sum(m))} points)") if np.any(m) else ""
            rng = e_range(lo, hi)
            rows.append(f"<tr><td>{esc(R.set_label(r))}</td><td>{esc(c)}/{esc(s)}</td><td>{esc(rng)}</td>"
                        f"<td>{esc(stat)}</td><td class=small>{esc(ipe.get('reason', ''))}</td></tr>")
        h.append("<table><tr><th>record</th><th>system</th><th>range</th><th>errors</th><th>reason</th></tr>"
                 + "".join(rows) + "</table>")

    # 7 worked examples
    h.append("<h2 id=examples>7. Worked examples from this build</h2><p>Each record's terms evaluated at a few "
             "energies inside its range (u(E) as a percentage of the value), their quadrature sum, and the point's "
             "own y_err / y for comparison; the figure is the record's profiles (also on its trace page).</p>")
    titles = {"pruitt": "Pruitt 2020 (LANSCE/WNR): scale and drift",
              "finlay": "Finlay 1993: scale, drift and implausible point errors",
              "natNi": "natNi: self-shielding of class A (signed) and, without a stated thickness, the τ mode",
              "step": "a low-energy step term"}
    for name in ("pruitt", "finlay", "natNi", "step"):
        if name not in ex:
            continue
        corpus, stem, rec = ex[name]
        png = f"example_{name}.png"
        _save(T.terms_figure(rec), fdir / png)
        h.append(f"<h3>{esc(titles[name])}: {esc(R.set_label(rec))} ({esc(corpus)}/{esc(stem)})</h3>"
                 + worked_text(rec) + example_table(rec) + f"<img class=fig src='systematics/{png}'>")
    h.append("</body></html>")
    page = out / "systematics.html"
    page.parent.mkdir(parents=True, exist_ok=True)
    page.write_text("\n".join(h))
    return page


def _floor() -> float:
    from .. import elm_evaluation as EV

    return float(EV.REL_ERR_FLOOR)


def worked_text(rec: dict) -> str:
    """The arithmetic of each shape term of a record at one energy: the drift at 200 MeV, the self-shielding terms at
    their first tabulated energy."""
    out = []
    for c in components(rec):
        form = form_of(c)
        f = float(c.get("fraction") or 0.0)
        if form == "linear above E0":
            E0, Er = float(c["E0_MeV"]), float(c["E_ref_MeV"])
            E = 200.0
            b = float(drift_b(E, E0, Er))
            out.append(f"drift ({c['group']}): b({E:g} MeV) = ({E:g} − {E0:g}) / ({Er:g} − {E0:g}) = {b:.2f}; "
                       f"u = a b = {f:g} × {b:.2f} = {_pct(f * b)}")
        elif c.get("mode") == "self_shielding_class" and c.get("E_MeV"):
            E = float(c["E_MeV"][0])
            u = float(c["fraction_profile"][0])
            steps, edges = c["s_steps"], c["s_edges_MeV"]
            s = next((v for v, hi in zip(steps, edges) if E < hi), 0.0)
            w = float(c.get("class_weight", 1.0))
            signed = bool(c.get("prior_mean_profile"))
            tau = u * (2 if signed else 1) / (w * s) if w * s else float("nan")
            n = c.get("thickness_atoms_per_b")
            src = (f"τ = n σ̄ with n = {n:g} atoms/b and σ̄ = {tau / n:.3g} b (the median σ_tot of the record in the "
                   f"factor-1.25 bin) = {tau:.3g}") if n else f"thickness not stated: τ = ln 2 = {tau:.3f}"
            out.append(f"self-shielding class {c['class']} at {E:.3g} MeV: s = {s:g} (below {next((hi for hi in edges if E < hi), edges[-1]):g} MeV), "
                       f"w = {w:g}, {src}; u = w τ s{' / 2' if signed else ''} = {_pct(u)}"
                       + (f", prior mean +{_pct(u)}" if signed else ""))
        elif c.get("mode") == "self_shielding_tau" and c.get("E_MeV"):
            cls = sum(float(profile(k, [c["E_MeV"][0]])[0]) for k in components(rec)
                      if k.get("mode") == "self_shielding_class")
            u = float(c["fraction_profile"][0])
            out.append(f"τ mode at {float(c['E_MeV'][0]):.3g} MeV: u_τ = √({D.SELF_SHIELDING_TAU_WIDEN:g}² − 1) × "
                       f"{_pct(cls)} = {_pct(u)}")
        elif form == "step below E_max":
            out.append(f"step ({c['group']}): u = {_pct(f)} below {c['E_max_MeV']:g} MeV, 0 above")
        elif form == "scale":
            out.append(f"scale ({c['group']}): u = {_pct(f)} at every energy; {c.get('reason', '')}")
    ipe = rec.get("implausible_point_errors")
    if ipe:
        lo, hi = ipe.get("e_range_MeV") or [None, None]
        out.append(f"implausible point errors {e_range(lo, hi)}: "
                   f"the points there take the {100 * _floor():.0f} % floor")
    return "<ul class=small>" + "".join(f"<li>{esc(t)}</li>" for t in out) + "</ul>" if out else ""


def e_range(lo, hi) -> str:
    """"below 50 MeV", "above 2 MeV", "1-5 MeV" (None: open)."""
    if lo is None and hi is None:
        return "at every energy"
    if lo is None:
        return f"below {hi:g} MeV"
    if hi is None:
        return f"above {lo:g} MeV"
    return f"{lo:g}–{hi:g} MeV"
