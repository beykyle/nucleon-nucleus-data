"""Evidence for the energy windows of ``spec/windows.csv``, and the table's import checks.

Outside the build: nothing in ``src/`` imports this script, and the build reads only the table. The table's values
are frozen; this script shows where each one comes from (``evidence/windows.md``) and checks that it still does.

Per system (corpus, target file, projectile) with data in elm, elm_light or elm_test:

* sigma_tot fluctuation (neutrons). The target's used sigma_tot sets with >= 100 points at <= 30 MeV are averaged
  with the B2 kernel (``nn_corpora.averaging``) at two widths, I_int = max(0.05 E, 5 D(E)) (the width of the
  angle-integrated averages) and I_ang = 0.01 E (the energy spread of an angular distribution). The relative
  residuals of the averages about a leave-one-out reference give the fluctuation beyond statistics per bin
  (``averaging.bins``), on factor-2 bins and on quarter-octave bins. Two smooth references:
  estimator A, the KD03 sigma_tot (targets with A >= 24), and estimator C, a least-squares cubic spline of the
  target's own pooled sigma_tot in ln E with one knot per factor 2 (A < 24, where KD03's shape does not fit).
  The other estimator is shown alongside.
* walk: from the top bin below 20 MeV downward, every bin with >= 3 averages must fluctuate <= X = 5 %; the edge is
  the lower edge of the last bin that passes (the upper edge of the top bin if it fails). The edge is borderline
  when the failing bin is within one standard deviation of X (fluct - sd <= X) in the primary estimator, or, for
  A >= 24 only, in estimator C (C passing is the special case). For A < 24 estimator A is not consulted: KD03's
  misfit biases it upward there. A borderline edge: the wider edge is the window's top and the band down to the
  narrow edge (where the walk stops if that bin passed) is its check band.
* quarter-octave edge (``q4_edge``): the walk on quarter-octave bins, from the top down to the factor-2 walk's
  deciding bin, stopped only by a bin that fails by more than one standard deviation (for A >= 24 in estimator C as
  well); the factor-2 edge where none does. ``--check`` judges each window against both edges and its check band;
  a window on neither edge, a check band other than the walk's, or a quarter-octave edge other than the table's is
  reported and must be listed, by kind, under "Departures from the walk" in evidence/windows.md.
* TALYS compound-elastic fraction (supporting evidence only): per angular record of the ``elastic_diff_xs_direct``
  sector, sum |CE| / sum |measured| over its angles; the median per bin, over the records the system's windows apply
  to (natural-sample records coded in an isotope's file count for the natural element, not the isotope).

Pools: in elm_light a natural element and its most abundant isotope use one identical pool, the sets of both files
(their windows are the same); any other light isotope without dense sets of its own uses that pool too (a proxy for
both windows: the light windows are the element's). In elm an isotope uses its own sets; where it has none and is at
least 5 % of the natural element, the natural element's sets are a proxy for W_ang only: its W_int stays the limit
computed from its own evaluated resonance range, since another composition's sigma_tot does not say where the
isotope's own sigma_tot averages are usable. ``--check`` does not judge such a W_int.

Usage (from the repository root; KD03 from ``NN_REVIEW_CACHE``, D(E) from ``NN_TALYS_DIR``)::

    python scripts/windows_evidence.py --validate              # the table's import checks only (fast)
    python scripts/windows_evidence.py --json OUT.json         # the evidence of every system
    python scripts/windows_evidence.py --check [--json OUT]    # import checks + the evidence's proposal vs the table
    python scripts/windows_evidence.py --systems elm_light/C_0/n ...   # a subset
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import warnings
from pathlib import Path

import numpy as np
from nn_corpora.serialize import record_files

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "spec" / "windows.csv"
EVIDENCE_MD = ROOT / "evidence" / "windows.md"
DATA = ROOT / "data"
CORPORA = ("elm", "elm_light", "elm_test")
COLUMNS = ["corpus", "target", "projectile", "W_ang", "W_int", "W_ang_check", "W_int_check", "write_from_MeV",
           "source", "evidence", "reason"]
SOURCES = ("data", "model", "default", "data end")
#: the systems with no usable low-energy average, written from the I <= 0.3 E guard (MeV)
GUARD_ROWS = {("elm", "Ca_48"): 1.84, ("elm", "Sr_88"): 0.12, ("elm", "Sm_144"): 0.013}

X = 0.05            #: fluctuation threshold
TOP = 20.0          #: the walk starts at the top bin below this energy (MeV)
NMIN = 3            #: a bin enters the walk with at least this many averages
MIN_POINTS = 100    #: a sigma_tot set enters the pool with this many points at <= EMAX
EMAX = 30.0
LIGHT_A = 24        #: estimator C below this mass number, A from it
#: a heavy isotope without dense sigma_tot of its own borrows the natural element's when it is at least this share
#: of it (a light isotope always does: the light windows are shared by the element)
PROXY_MIN_SHARE = 0.05
LIGHT_P_DEFAULT = 10.24     #: the light-proton window top where no dense data decide it (MeV)
F2 = 0.01 * 2.0 ** np.arange(0, 15)                  #: factor-2 bin edges (MeV), as averaging.EDGES
Q4 = 0.01 * 2.0 ** (np.arange(0, 57) / 4)            #: quarter-octave bin edges (MeV)
GRIDS = {"f2": F2, "q4": Q4}
#: data edges inside a pool's sets (MeV): each set is split there before averaging. 12C: no 13C level between the
#: neutron threshold and the 2.078 MeV resonance, so sigma_tot below 2.0 MeV is smooth and is averaged on its own
CUTS = {"C": (2.0,)}
SECTORS_ANG = ("elastic_diff_xs", "elastic_ay")
SECTORS_INT = {"n": "neutron_total", "p": "proton_reaction"}


# ---------------------------------------------------------------------------------------------------------------
# systems and the table
# ---------------------------------------------------------------------------------------------------------------

def _proj(rec) -> str:
    return "p" if str(rec.get("projectile", "neutron")).startswith("p") else "n"


def _load(path: Path) -> list[dict]:
    return json.loads(path.read_text()) if path.exists() else []


def systems(data: Path = DATA) -> list[tuple[str, str, str]]:
    """(corpus, target, projectile) of every system with data: each file's records by projectile, and the natural
    element's row (0, Z) where a natural-sample record is coded as an isotope (its windows are the natural
    element's)."""
    out = set()
    for corpus in CORPORA:
        for f in record_files((data / corpus).glob("*/*.json")):
            if f.name in ("excluded.json", "manifest.json"):
                continue
            for rec in _load(f):
                out.add((corpus, f.stem, _proj(rec)))
                if rec.get("natural_target"):
                    out.add((corpus, f.stem.split("_")[0] + "_0", _proj(rec)))
    return sorted(out)


def parse_window(text: str) -> list[tuple[float, float]]:
    """'floor-5.12; 2.0-12.2' -> [(0.0, 5.12), (2.0, 12.2)] (lo 0.0 = the floor); '' -> []."""
    out = []
    for part in filter(None, (p.strip() for p in (text or "").split(";"))):
        lo, hi = part.split("-")
        out.append((0.0 if lo == "floor" else float(lo), float(hi)))
    return out


def format_window(bands) -> str:
    return "; ".join(f"{'floor' if lo == 0 else f'{lo:g}'}-{hi:g}" for lo, hi in bands)


def read_table(path: Path = TABLE) -> list[dict]:
    with open(path, newline="") as fh:
        r = csv.DictReader(fh)
        if r.fieldnames != COLUMNS:
            raise ValueError(f"{path.name}: columns {r.fieldnames}, expected {COLUMNS}")
        rows = list(r)
    bad = [i + 2 for i, row in enumerate(rows) if None in row or None in row.values()]
    if bad:
        raise ValueError(f"{path.name}: wrong number of fields on line(s) {bad} (quote a comma in a reason)")
    return rows


def _anchors(md: Path) -> set[str]:
    """GitHub's anchors of a markdown file's headings (as tests/test_docs.py computes them)."""
    out = set()
    for m in re.finditer(r"(?m)^#+\s+(.+?)\s*$", md.read_text()):
        out.add(re.sub(r"[^\w\- ]", "", m.group(1).strip().lower()).replace(" ", "-"))
    return out


#: a reason stands on its own: no dates, labels, register names, paths or people
_UNSELFCONTAINED = re.compile(r"\b20\d\d-\d\d-\d\d\b|(?<![\d.])[01]?\d-[0-3]\d(?![\d.])(?! ?(?:MeV|keV|%))|/"
                              r"|\b[A-Z]+_[A-Z][A-Z0-9_]+\b"
                              r"|\bKyle\b|\breview\b|\bdecision\b")


def validate(rows: list[dict], expected: list[tuple[str, str, str]] | None = None) -> list[str]:
    """The table's import checks: one row per system with data (and no other), windows well formed (edges
    ascending, bands non-overlapping), n: W_int inside W_ang, p: W_int == W_ang (check bands too), each check band
    inside its window and ending at the window's top edge, write_from only on the guard rows, a known source, an
    existing evidence anchor, a self-contained reason."""
    errs = []
    keys = [(r["corpus"], r["target"], r["projectile"]) for r in rows]
    dup = {k for k in keys if keys.count(k) > 1}
    errs += [f"duplicate row {k}" for k in sorted(dup)]
    if expected is not None:
        errs += [f"system with data and no row: {k}" for k in sorted(set(expected) - set(keys))]
        errs += [f"row without data: {k}" for k in sorted(set(keys) - set(expected))]
    anchors = _anchors(EVIDENCE_MD) if EVIDENCE_MD.exists() else set()

    def inside(b, W):
        return any(lo <= b[0] and b[1] <= hi for lo, hi in W)

    for r, k in zip(rows, keys):
        tag = "/".join(k)
        if k[2] not in ("n", "p"):
            errs.append(f"{tag}: projectile {k[2]!r}")
        W = {}
        for col in ("W_ang", "W_int", "W_ang_check", "W_int_check"):
            try:
                W[col] = parse_window(r[col])
            except ValueError:
                errs.append(f"{tag}: {col} {r[col]!r} is not 'lo-hi[; lo-hi]'")
                W[col] = []
                continue
            bands = W[col]
            if any(not lo < hi for lo, hi in bands):
                errs.append(f"{tag}: {col} {r[col]!r}: an edge not ascending")
            if any(b[0] < a[1] for a, b in zip(bands, bands[1:])):
                errs.append(f"{tag}: {col} {r[col]!r}: bands overlap or are out of order")
        if k[2] == "n":
            if any(not inside(b, W["W_ang"]) for b in W["W_int"]):
                errs.append(f"{tag}: W_int {r['W_int']!r} not inside W_ang {r['W_ang']!r}")
        elif (W["W_int"], W["W_int_check"]) != (W["W_ang"], W["W_ang_check"]):
            errs.append(f"{tag}: proton W_int / check differ from W_ang / check")
        for w, c in (("W_ang", "W_ang_check"), ("W_int", "W_int_check")):
            for b in W[c]:
                if not any(lo <= b[0] and b[1] == hi for lo, hi in W[w]):
                    errs.append(f"{tag}: {c} {b} not inside {w} {r[w]!r} ending at its top edge")
        g = GUARD_ROWS.get(k[:2])
        if r["write_from_MeV"]:
            if g is None or float(r["write_from_MeV"]) != g:
                errs.append(f"{tag}: write_from_MeV {r['write_from_MeV']} (guard rows only: {GUARD_ROWS})")
        elif g is not None and k[2] == "n":
            errs.append(f"{tag}: guard row without write_from_MeV {g}")
        if r["source"] not in SOURCES:
            errs.append(f"{tag}: source {r['source']!r} not in {SOURCES}")
        if (W["W_ang"] or W["W_int"]) and not r["evidence"]:
            errs.append(f"{tag}: a window without evidence")
        if r["evidence"]:
            path, _, anchor = r["evidence"].partition("#")
            if path != "evidence/windows.md" or anchor not in anchors:
                errs.append(f"{tag}: evidence {r['evidence']!r} is not an anchor of evidence/windows.md")
        if not r["reason"] or _UNSELFCONTAINED.search(r["reason"]):
            errs.append(f"{tag}: reason {r['reason']!r} is empty or not self-contained")
    return errs


# ---------------------------------------------------------------------------------------------------------------
# sigma_tot fluctuation
# ---------------------------------------------------------------------------------------------------------------

def _symbol_A(stem: str) -> tuple[str, int]:
    sym, A = stem.split("_")
    return sym, int(A)


def mass_number(stem: str) -> int:
    """A of the file's target; a natural element's most abundant isotope."""
    from nn_corpora.composition import natural_abundances
    from nn_corpora.review.common import stem_AZ

    A, Z = stem_AZ(stem)
    return A if A else int(max(natural_abundances(Z), key=lambda r: r[2])[0])


def dense_sets(corpus: str, stem: str) -> list[tuple[dict, np.ndarray, np.ndarray, np.ndarray]]:
    """(record, x, y, y_err before the floor) of the used sigma_tot sets with >= MIN_POINTS points at <= EMAX."""
    from nn_corpora.review.common import status
    from nn_corpora.review.plots import _set_arrays

    out = []
    for rec in _load(DATA / corpus / "neutron_total" / f"{stem}.json"):
        if status(rec) != "use":
            continue
        x, y, e = _set_arrays(rec, EMAX)
        if x.size >= MIN_POINTS:
            out.append((rec, x, y, e))
    return out


def pool_of(corpus: str, stem: str) -> tuple[list[str], bool]:
    """(the sigma_tot files whose dense sets are the system's pool, proxy?); the rule is the module text's."""
    sym, A = _symbol_A(stem)
    nat = f"{sym}_0"
    if corpus == "elm_light":
        shared = [nat, f"{sym}_{mass_number(nat)}"]
        if A == 0 or A == mass_number(nat):
            return shared, False
        return ([stem], False) if dense_sets(corpus, stem) else (shared, True)
    if A == 0:
        return [nat], False
    if dense_sets(corpus, stem):
        return [stem], False
    from nn_corpora.composition import natural_abundances
    from nn_corpora.review.common import stem_AZ

    share = {int(a): float(w) for a, _, w in natural_abundances(stem_AZ(stem)[1])}.get(A, 0.0)
    return ([nat], True) if share >= PROXY_MIN_SHARE else ([], True)


def self_template(sets):
    """Estimator C's reference: a least-squares cubic spline in ln E of the pool's ln sigma_tot, one interior knot per
    factor 2 (the factor-2 edges at least 0.2 in ln E inside the data), fitted to 400 log-energy bin means."""
    from scipy.interpolate import LSQUnivariateSpline

    X_ = np.concatenate([s[1] for s in sets])
    Y_ = np.concatenate([s[2] for s in sets])
    o = np.argsort(X_)
    lx, ly = np.log(X_[o]), np.log(np.clip(Y_[o], 1e-6, None))
    edges = np.linspace(lx[0], lx[-1], 401)
    k = np.clip(np.digitize(lx, edges) - 1, 0, 399)
    keep = [j for j in range(400) if (k == j).any()]
    gx = np.array([lx[k == j].mean() for j in keep])
    gy = np.array([ly[k == j].mean() for j in keep])
    knots = [np.log(v) for v in F2 if gx[0] + 0.2 < np.log(v) < gx[-1] - 0.2]
    spl = LSQUnivariateSpline(gx, gy, knots, k=3)
    lo, hi = np.exp(gx[0]), np.exp(gx[-1])
    return lambda x: np.exp(spl(np.log(np.clip(x, lo, hi))))


def _pieces(sets, cuts):
    """Each set split at the data edges ``cuts`` (pieces with >= 20 points)."""
    out = []
    for rec, x, y, e in sets:
        c = [0.0, *cuts, np.inf]
        for lo, hi in zip(c[:-1], c[1:]):
            m = (x >= lo) & (x < hi)
            if m.sum() >= 20:
                out.append((rec, x[m], y[m], e[m]))
    return out


def fluctuation(sets, cuts=()) -> dict:
    """{estimator: {width: {grid: bins}}} pooled over the sets, plus per-set factor-2 bins at I_ang and the first
    edge-trimmed average at I_int; estimators A (KD03) and C (self-template), widths int and ang."""
    from nn_corpora import averaging as AV
    from nn_corpora.review.plots import _kd_at, _weights, width_for

    pieces = _pieces(sets, cuts)
    selfK = self_template(pieces)
    out: dict = {"notes": [], "first_average_MeV": None}
    firsts = []
    for est in ("A", "C"):
        out[est] = {}
        for wn in ("int", "ang"):
            acc = {"E": [], "r": [], "s": [], "rho": []}
            per = {}
            for rec, x, y, e in pieces:
                ws = _weights(rec)
                if wn == "int":
                    I, note = width_for(ws, compute=False)
                    if note and note not in out["notes"]:
                        out["notes"].append(note)
                else:
                    I = AV.width(0.01, AV.K, None)
                K = _kd_at(ws, x, False) if est == "A" else selfK(x)
                if K is None:
                    out["notes"].append(f"{rec['EXFORAccessionNumber']}: no cached KD03; left out of A")
                    continue
                fs = AV.fluct_set(x, y, e, I, K)
                for k in acc:
                    acc[k] += fs[k]
                if wn == "ang":
                    p = per.setdefault(rec["EXFORAccessionNumber"], {"E": [], "r": [], "s": [], "rho": []})
                    for k in p:
                        p[k] += fs[k]
                if est == "A" and wn == "int":
                    g = AV.trimmed_grid(x[0], x[-1], I)
                    if g.size:
                        firsts.append(float(g[0]))
            out[est][wn] = {gn: AV.bins(acc["E"], acc["r"], acc["s"], acc["rho"], edges=g)
                            for gn, g in GRIDS.items()}
            if wn == "ang":
                out[est]["ang_per_set"] = {k: [b for b in AV.bins(v["E"], v["r"], v["s"], v["rho"], edges=F2)
                                               if b["n"] >= 2] for k, v in per.items()}
    out["first_average_MeV"] = min(firsts) if firsts else None
    out["data_MeV"] = [float(min(s[1][0] for s in sets)), float(max(s[1][-1] for s in sets))]
    out["sets"] = sorted({s[0]["EXFORAccessionNumber"] for s in sets})
    return out


def walk(bins: list[dict], other: list[dict] | None = None) -> dict:
    """Top-down walk (see the module text): dict(edge, why, bin = the deciding failing bin or None, borderline,
    narrow = the edge if the deciding bin passed)."""
    pop = sorted((b for b in bins if b["n"] >= NMIN and np.isfinite(b["fluct"]) and b["e_lo"] < TOP),
                 key=lambda b: -b["e_lo"])
    if not pop:
        return dict(edge=None, why="no populated bin", bin=None, borderline=False, narrow=None)
    last = None
    for i, b in enumerate(pop):
        if b["fluct"] > X:
            edge = last if last is not None else b["e_hi"]
            ob = next((o for o in other or [] if o["e_lo"] == b["e_lo"] and o["n"] >= NMIN
                       and np.isfinite(o["fluct"])), None)
            border = (b["fluct"] - b["sd"] <= X) or (ob is not None and ob["fluct"] - ob["sd"] <= X)
            narrow = None
            if border:
                rest = walk(pop[i + 1:])
                narrow = b["e_lo"] if rest["edge"] is None else rest["edge"]
            return dict(edge=float(edge), why=f"fails at {b['e_lo']:.3g}-{b['e_hi']:.3g} MeV", bin=b,
                        other=ob, borderline=bool(border), narrow=None if narrow is None else float(narrow))
        last = b["e_lo"]
    return dict(edge=float(last), why="passes to the data start", bin=None, borderline=False, narrow=None)


# ---------------------------------------------------------------------------------------------------------------
# compound-elastic fraction
# ---------------------------------------------------------------------------------------------------------------

def ce_fraction(corpus: str, stem: str, projectile: str) -> dict:
    """{grid: [dict(e_lo, e_hi, median, n)]}: the TALYS compound-elastic fraction of the system's angular records
    (sum |CE| / sum |measured| over each record's angles, the measured value being the record's before the
    subtraction), median per bin. The system's records are those its windows apply to: an isotope's file without
    its natural-sample records; for a natural element, its own file and the natural-sample records of its isotopes'
    files."""
    sector = DATA / corpus / "elastic_diff_xs_direct"
    if stem.endswith("_0"):
        recs = _load(sector / f"{stem}.json") + [
            r for f in record_files(sector.glob(f"{stem.split('_')[0]}_*.json")) if f.stem != stem
            for r in _load(f) if r.get("natural_target")]
    else:
        recs = [r for r in _load(sector / f"{stem}.json") if not r.get("natural_target")]
    frac = []
    for rec in recs:
        if _proj(rec) != projectile:
            continue
        ce = [s for s in rec.get("chain", []) if s.get("op") == "add_model"]
        if not ce or ce[0].get("values") is None:
            continue
        v = np.asarray(ce[0]["values"], float)
        meas = np.asarray(rec["data"]["y"], float) + v
        if np.abs(meas).sum() > 0:
            frac.append((float(rec["energy"]), float(np.abs(v).sum() / np.abs(meas).sum())))
    out = {}
    for gn, g in GRIDS.items():
        rows = []
        for lo, hi in zip(g[:-1], g[1:]):
            f = [fr for E, fr in frac if lo <= E < hi]
            if f:
                rows.append(dict(e_lo=float(lo), e_hi=float(hi), median=float(np.median(f)), n=len(f)))
        out[gn] = rows
    return out


# ---------------------------------------------------------------------------------------------------------------
# per-system evidence and the proposal it gives
# ---------------------------------------------------------------------------------------------------------------

def evidence(keys) -> dict:
    """{'corpus/target/projectile': evidence}: the sigma_tot pool and its fluctuation and walks (neutrons), the CE
    fraction (every system with angular data)."""
    cache: dict = {}
    out = {}
    for corpus, stem, proj in keys:
        ev: dict = {"estimator": "C" if mass_number(stem) < LIGHT_A else "A"}
        if proj == "n" and corpus != "elm_test":
            files, proxy = pool_of(corpus, stem)
            ck = (corpus, tuple(files))
            if ck not in cache:
                sets = [s for f in files for s in dense_sets(corpus, f)]
                cache[ck] = fluctuation(sets, CUTS.get(stem.split("_")[0], ())) if sets else None
            fl = cache[ck]
            ev.update(pool=[f"{corpus}/{f}" for f in files], proxy=proxy, fluct=fl)
            if fl is not None:
                p, o = ev["estimator"], "C" if ev["estimator"] == "A" else "A"
                ev["walks"] = {f"{wn}_{gn}": walk(fl[p][wn][gn], fl[o][wn][gn] if p == "A" else None)
                               for wn in ("int", "ang") for gn in GRIDS}
                ev["walks_other"] = {f"{wn}_{gn}": walk(fl[o][wn][gn]) for wn in ("int", "ang") for gn in GRIDS}
        ev["ce"] = ce_fraction(corpus, stem, proj)
        out["/".join((corpus, stem, proj))] = ev
    return out


def _top(bands) -> float:
    return max((hi for _, hi in bands), default=0.0)


def _same(a: float, b: float) -> bool:
    """Equal edges, a grid edge and its rounded spelling (12.18 and 12.2) included."""
    return abs(a - b) <= 0.01 * max(a, b) + 1e-12


def q4_edge(w: dict, q4: list[dict], q4_other: list[dict] | None) -> float | None:
    """The quarter-octave edge: the walk on quarter-octave bins (>= 3 averages) from the top, in which a bin fails
    only by more than one standard deviation (fluct - sd > X), for A >= 24 in estimator C as well, stopped at the
    factor-2 walk's deciding bin: the lower edge of the last populated bin above the first such failure (its upper
    edge if no populated bin is above it); the factor-2 edge where no bin fails so. A marginal quarter-octave bin
    does not move an edge."""
    if w is None or w["edge"] is None:
        return None
    lo = w["bin"]["e_lo"] if w["bin"] is not None else w["edge"]

    def populated(b):
        return b is not None and b["n"] >= NMIN and np.isfinite(b["fluct"])

    last = None
    for b in sorted((b for b in q4 if b["e_lo"] >= lo - 1e-12 and b["e_lo"] < TOP and populated(b)),
                    key=lambda b: -b["e_lo"]):
        ob = next((o for o in q4_other or [] if o["e_lo"] == b["e_lo"]), None)
        if b["fluct"] - b["sd"] > X and (q4_other is None or (populated(ob) and ob["fluct"] - ob["sd"] > X)):
            return float(last if last is not None else b["e_hi"])
        last = b["e_lo"]
    return float(w["edge"])


def _judge(top: float, check, w: dict | None, q: float | None, floor_: float = 0.0) -> str:
    """Verdict on one window top and its check band against the factor-2 walk w and the quarter-octave edge q."""
    if w is None or w["edge"] is None:
        return "not decided by the evidence (no populated bin)"
    e, q = max(w["edge"], floor_), max(q, floor_)
    if w["bin"] is None:  # passes to the data start: nothing is seen below e
        if top <= e + 1e-12 and not check:
            return f"consistent (no structure down to the data, {e:g} MeV)"
        return f"differs (passes down to {e:g} MeV)"
    exp_check = [(w["narrow"], e)] if w["borderline"] and w["narrow"] and w["narrow"] < e and w["edge"] >= floor_ \
        else []
    if _same(top, e):
        if not (len(check) == len(exp_check) and all(_same(a[0], b[0]) for a, b in zip(check, exp_check))):
            return f"differs (check band: evidence {format_window(exp_check) or 'none'})"
        return "agrees" if _same(q, e) else f"q4 (factor-2 edge {e:g} agrees; quarter-octave edge {q:g})"
    if _same(top, q):
        return f"q4 (on the quarter-octave edge {q:g}; factor-2 edge {e:g}, check {format_window(exp_check) or 'none'})"
    return f"differs (evidence {e:g}, quarter-octave {q:g})"


def compare(rows: list[dict], ev: dict) -> list[tuple[str, str, str]]:
    """(system, column, verdict) of each window against the evidence: 'agrees' (the factor-2 edge, its check band,
    and the quarter-octave edge), 'consistent' (the walk passes to the data start, at or above the window's top, no
    check band), 'q4' (the table is on the quarter-octave edge, or the quarter-octave edge differs from the table's
    factor-2 edge), 'differs', 'not judged' or 'not decided'. Neutrons: W_int against the walks at I_int, W_ang against
    the walks at I_ang raised to W_int's top; light protons: the default floor-10.24; heavy protons and elm_test
    protons: no window. An elm isotope's W_int on a proxy pool is not judged (the module text)."""
    out = []
    for r in rows:
        key = "/".join((r["corpus"], r["target"], r["projectile"]))
        if key not in ev:
            continue
        W = {c: parse_window(r[c]) for c in ("W_ang", "W_int", "W_ang_check", "W_int_check")}
        if r["projectile"] == "p":
            exp = [(0.0, LIGHT_P_DEFAULT)] if r["corpus"] == "elm_light" else []
            for c in ("W_ang", "W_int"):
                out.append((key, c, "agrees" if W[c] == exp and not W[c + "_check"]
                            else f"differs (default {format_window(exp) or 'none'}, no check band)"))
            continue
        e = ev[key]
        walks = e.get("walks")
        if not walks:
            out.append((key, "*", "not decided by the evidence (no dense sigma_tot: carried over, model or default)"))
            continue
        p, o = e["estimator"], "C" if e["estimator"] == "A" else "A"
        q = {wn: q4_edge(walks[f"{wn}_f2"], e["fluct"][p][wn]["q4"], e["fluct"][o][wn]["q4"] if p == "A" else None)
             for wn in ("int", "ang")}
        if e.get("proxy") and r["corpus"] == "elm":
            out.append((key, "W_int", "not judged (proxy pool: W_int is the isotope's computed limit)"))
        else:
            out.append((key, "W_int", _judge(_top(W["W_int"]), W["W_int_check"], walks["int_f2"], q["int"])))
        out.append((key, "W_ang", _judge(_top(W["W_ang"]), W["W_ang_check"], walks["ang_f2"], q["ang"],
                                         _top(W["W_int"]))))
    return out


# ---------------------------------------------------------------------------------------------------------------

def _jsonable(o):
    if isinstance(o, dict):
        return {k: _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--validate", action="store_true", help="the table's import checks only")
    ap.add_argument("--check", action="store_true", help="import checks, then the evidence's proposal vs the table")
    ap.add_argument("--json", type=Path, help="write the evidence of every system here")
    ap.add_argument("--systems", nargs="*", help="corpus/target/projectile keys (default: every system)")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    keys = systems()
    rc = 0
    if a.validate or a.check:
        rows = read_table()
        errs = validate(rows, keys)
        print(f"{TABLE.relative_to(ROOT)}: {len(rows)} rows, {len(keys)} systems with data, "
              f"{len(errs)} import-check failures")
        for e in errs:
            print("  FAIL", e)
        rc = 1 if errs else 0
        if a.validate and not a.check:
            return rc
    if a.systems:
        keys = [tuple(k.split("/")) for k in a.systems]
    ev = evidence(keys)
    if a.json:
        a.json.write_text(json.dumps(_jsonable(ev), indent=1))
        print(f"wrote {a.json}")
    if a.check:
        res = compare(read_table(), ev)
        for key, col, v in res:
            print(f"  {key:28s} {col:6s} {v}")
        documented = _documented_differences()
        kinds = ("agrees", "consistent", "q4", "differs", "not judged", "not decided")
        n = {k: [x for x in res if x[2].startswith(k)] for k in kinds}
        undocumented = [x for k in ("differs", "q4") for x in n[k] if (x[0], x[1]) not in documented[k]]
        print(f"{len(res)} values: {len(n['agrees'])} agree, {len(n['consistent'])} consistent, "
              f"{len(n['q4'])} quarter-octave, {len(n['differs'])} differ, {len(n['not judged'])} not judged, "
              f"{len(n['not decided'])} not decided by the evidence; "
              f"{len(n['differs']) + len(n['q4']) - len(undocumented)} of the quarter-octave and differing values "
              f"listed under Departures from the walk in evidence/windows.md")
        for x in undocumented:
            print("  UNDOCUMENTED", *x)
        rc = rc or (1 if undocumented else 0)
    return rc


def _documented_differences() -> dict[str, set[tuple[str, str]]]:
    """{'differs' | 'q4': (system, column) pairs}: where the table departs from the factor-2 walk on purpose, or
    where the quarter-octave edge is not the table's. Each is listed in evidence/windows.md under 'Departures from the
    walk', in its subsection ('### Factor-2 walk' or '### Quarter-octave edges'), as `corpus/target/projectile`
    `column`."""
    text = EVIDENCE_MD.read_text() if EVIDENCE_MD.exists() else ""
    sec = text.split("## Departures from the walk", 1)[-1].split("\n## ", 1)[0] if "## Departures" in text else ""
    out = {}
    for kind, head in (("differs", "### Factor-2 walk"), ("q4", "### Quarter-octave edges")):
        sub = sec.split(head, 1)[1].split("\n### ", 1)[0] if head in sec else ""
        out[kind] = set(re.findall(r"`([\w]+/[\w]+/[np])`\s+`(W_\w+)`", sub))
    return out


if __name__ == "__main__":
    sys.exit(main())
