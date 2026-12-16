"""Trace: what the curation did to a data set, from EXFOR to the curated JSON, step by step.

    python -m nn_corpora.review.trace KEY [KEY ...] [--corpus elm] [--from canonical|raw] [--sector S] [--plot DIR]

KEY is an EXFOR subentry (``O0287011``), entry (``O0287``) or target file stem (``Pb_208``).

``--from canonical`` (default) starts after the unit, frame and Rutherford-ratio conversion (stages ``read`` and
``convert``; the default 5 % normalisation is a conversion), so every point is compared in the record's units and
frame, and used records with no later step are skipped. ``--from raw`` starts at the points as read from EXFOR and shows
every step (it needs the EXFOR database: run it under ``X43I_DATAPATH``).

For each record it prints its curation status and reasons, the chain (one compact line a step with its reason, the
code location of the step's class, and of the names the reason cites, e.g. ``decisions.POINTER_AVERAGE``) and, with
``--plot``, draws the canonical against the final points (removed points marked by the step that removed them) above
the per-step changes Δy/y and Δσ/σ (a normalisation change is listed in the Δσ/σ panel). A ``combine how=replace``
(another tabulation of the data set) keeps the ids of the points at the same x, so its value changes show as changes.

How the intermediate points are found. Each record's chain is a list of steps; the view before step i is the data set
with every step before i applied and, after it, only the conversions (read / convert stages: pointwise in x, so they
can be applied late). For the canonical start that view is exact with the JSON alone when every step from the first
reviewed one on is invertible (they store what they changed): the steps are undone from the record's points. A chain
with a ``drop``, ``window`` or ``combine`` there discards points the JSON does not hold, so the chain is replayed from
its Read (EXFOR). Without EXFOR such a record is traced from its last non-invertible step on (``Trace.note`` says so).
"""
from __future__ import annotations

import argparse
import inspect
import re
import sys
from dataclasses import dataclass, field, replace
from functools import lru_cache
from pathlib import Path

import numpy as np

from .. import chain as C
from . import systematics as S
from .common import DATA, REPO, load, observable, set_key, set_label, status, status_reasons, stem_label
from ..serialize import record_files

REVIEW_STAGES = ("curate", "evaluate", "model")
CONVERT_STAGES = ("read", "convert")
_ID = "_id"


# --------------------------------------------------------------------------------------------------------------------
# code locations
# --------------------------------------------------------------------------------------------------------------------

def _rel(path) -> str:
    try:
        return str(Path(path).resolve().relative_to(REPO))
    except ValueError:
        return str(path)


@lru_cache(None)
def class_location(op: str) -> str:
    """"src/nn_corpora/chain.py:212 (Scale)" for a step op."""
    cls = C.STEPS[op]
    line = inspect.getsourcelines(cls)[1]
    return f"{_rel(inspect.getsourcefile(cls))}:{line} ({cls.__name__})"


@lru_cache(None)
def reader_location(source: str) -> str:
    fn = C.READERS.get(source)
    if fn is None:
        return ""
    return f"{_rel(inspect.getsourcefile(fn))}:{inspect.getsourcelines(fn)[1]} ({fn.__name__})"


_MODULES = ("decisions", "elm_evaluation", "integral_curate", "elm_curate", "elm_light", "elm", "author_errors",
            "kinematics", "composition", "windows", "averaging", "munge", "overrides", "errors", "spec", "rotor", "serialize",
            "annotate", "corpus", "read", "x4text")
_CITED = re.compile(r"\b(" + "|".join(_MODULES) + r")\.([A-Za-z_][A-Za-z0-9_]*)")


@lru_cache(None)
def name_location(module: str, name: str) -> str | None:
    """Where ``nn_corpora.<module>.<name>`` is defined (assignment, def or class), or None."""
    path = REPO / "src" / "nn_corpora" / f"{module}.py"
    if not path.exists():
        return None
    pat = re.compile(rf"^(?:{re.escape(name)}\s*(?::[^=]*)?=|def {re.escape(name)}\b|class {re.escape(name)}\b)")
    for i, line in enumerate(path.read_text().splitlines(), 1):
        if pat.match(line):
            return f"{_rel(path)}:{i}"
    return None


def cited(text: str) -> list[str]:
    """Code locations of the ``module.NAME`` references in a reason."""
    out = []
    for mod, name in _CITED.findall(text or ""):
        loc = name_location(mod, name)
        if loc and f"{mod}.{name}" not in [o.split(" ")[0] for o in out]:
            out.append(f"{mod}.{name} {loc}")
    return out


# --------------------------------------------------------------------------------------------------------------------
# the trace of one record
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class StepTrace:
    index: int                      #: position in the chain
    step: C.Step
    before: C.Points                #: the view before the step (ids in aligned["_id"])
    after: C.Points

    @property
    def line(self) -> str:
        return self.step.describe()

    @property
    def short(self) -> str:
        return str(self.step)

    @property
    def location(self) -> str:
        return class_location(self.step.op)

    def removed(self) -> np.ndarray:
        """Ids of the points this step removed (for a replace-combine: the points it replaced at another x)."""
        return np.setdiff1d(ids(self.before), ids(self.after))

    def added(self) -> np.ndarray:
        """Ids of the points this step brought in (a replace-combine's points at an x the data set did not have)."""
        return np.setdiff1d(ids(self.after), ids(self.before))

    @property
    def replaces(self) -> bool:
        return isinstance(self.step, C.Combine) and self.step.how == "replace"

    def norm_change(self) -> tuple[float, float] | None:
        """(before, after) normalisation uncertainty (fraction) where the step changed it."""
        b, a = float(self.before.norm), float(self.after.norm)
        return None if np.isclose(a, b, rtol=1e-12, atol=0) else (b, a)

    def summary(self) -> list[str]:
        """What the step did to the points: removed, replaced, added, normalisation."""
        rem, add = self.removed(), self.added()
        out = []
        if self.replaces:
            kept = self.after.n - add.size
            out.append(f"step {self.index} replaced the {self.before.n} pt by {self.after.n} pt ({kept} at the same x; "
                       f"{rem.size} at an x the replacement does not have, {add.size} at a new x)")
        else:
            if rem.size:
                out.append(f"step {self.index} removed {rem.size} pt")
            if add.size:
                out.append(f"step {self.index} added {add.size} pt")
        nc = self.norm_change()
        if nc:
            out.append(f"step {self.index} normalisation {100 * nc[0]:.3g} % -> {100 * nc[1]:.3g} %")
        return out

    def changes(self):
        """(ids, x, dy/y, dsigma/sigma) at the points the step kept: relative changes of value and uncertainty."""
        bi, ai = ids(self.before), ids(self.after)
        common, ib, ia = np.intersect1d(bi, ai, return_indices=True)
        yb, ya = self.before.y[ib], self.after.y[ia]
        eb, ea = self.before.y_err[ib], self.after.y_err[ia]
        with np.errstate(divide="ignore", invalid="ignore"):
            dy = np.where(yb != 0, (ya - yb) / np.abs(yb), np.nan)
            de = np.where(eb != 0, (ea - eb) / eb, np.nan)
        return common, self.after.x[ia], dy, de

    def reason_label(self) -> str:
        s = self.step
        why = s.reason or str(s)
        return (why[:70] + "…") if len(why) > 71 else why


@dataclass
class Trace:
    record: dict
    path: Path | None
    mode: str                       #: "canonical" or "raw"
    method: str                     #: "json" (steps undone), "replay" (from the Read, EXFOR) or "partial"
    start: C.Points | None          #: canonical (or raw) points
    final: C.Points
    steps: list[StepTrace] = field(default_factory=list)
    note: str = ""

    @property
    def title(self) -> str:
        r = self.record
        e = r.get("energy")
        sec = self.path.parent.name if self.path else r.get("sector", "")
        tgt = self.path.stem if self.path else str(r.get("target", "")).replace("-", "_")
        return (f"{r.get('corpus', '')} {sec} {stem_label(tgt)}: {set_label(r)}"
                + (f", {e:g} MeV" if e is not None else ""))

    @property
    def status_line(self) -> str:
        """The record's curation status and its reasons (out of domain: elm_test)."""
        st = status(self.record)
        why = status_reasons(self.record)
        return st + (": " + "; ".join(why) if why else "")

    def text(self) -> list[str]:
        r = self.record
        chain = C.chain_of(r)
        sec = self.path.parent.name if self.path else r.get("sector", "")
        tgt = self.path.stem if self.path else r.get("target", "")
        e = r.get("energy")
        out = [f"{sec}/{tgt} {set_label(r)}" + (f" {e:g} MeV" if e is not None else "")
               + f" ({len(r['data']['x'])} pt; trace from {self.mode}, {self.method})"]
        out.append(f"    status: {self.status_line}")
        if chain and isinstance(chain[0], C.Read):
            rd = chain[0]
            out.append(f"    [read] {rd.describe()}    {reader_location(rd.source)}")
        shown = {t.index for t in self.steps}
        listed = set(_shown(chain, self.mode))
        for i, s in enumerate(chain):
            if i not in listed:
                continue
            untraced = "" if i in shown else "  (not traced: needs EXFOR)"
            out.append(f"  {i:2d} [{s.stage}] {s.describe()}{untraced}")
            out.append(f"       {class_location(s.op)}")
            for c in cited(s.reason):
                out.append(f"       cites {c}")
        for t in self.steps:
            out += [f"       {line}" for line in t.summary()]
        if self.note:
            out.append(f"    note: {self.note}")
        for c in S.components(r):
            out.append(f"    correlated term {c['group']}: {S.form_of(c)}, {S.size(c)}")
        return out


def ids(p: C.Points) -> np.ndarray:
    return np.asarray(p.aligned[_ID], dtype=int)


def _with_ids(p: C.Points, start: int = 0) -> C.Points:
    return replace(p, aligned={**p.aligned, _ID: np.arange(start, start + p.n)})


def _apply(step: C.Step, p: C.Points | None, next_id: list[int]) -> C.Points:
    """Apply a step keeping the point ids. A step that makes new points (Read, Combine) numbers them afresh, except a
    ``combine how=replace`` (another tabulation of the same data set): its points at the x of a point it replaces
    (one to one, to 1e-6 relative) keep that point's id, so the value change shows as a change, not a removal."""
    q = step.apply(p)
    if _ID in q.aligned and q.aligned[_ID].shape[0] == q.n:
        return q
    new = np.arange(next_id[0], next_id[0] + q.n)
    next_id[0] += q.n
    if isinstance(step, C.Combine) and step.how == "replace" and p is not None and _ID in p.aligned:
        old = ids(p)
        free = np.ones(p.n, bool)
        for k, x in enumerate(q.x):
            j = np.flatnonzero(free & np.isclose(p.x, x, rtol=1e-6, atol=1e-9))
            if j.size:
                new[k] = old[j[0]]
                free[j[0]] = False
    return replace(q, aligned={**q.aligned, _ID: new})


def _shown(chain: C.Chain, mode: str) -> list[int]:
    if mode == "raw":
        return [i for i in range(1, len(chain))]
    out = []
    for i, s in enumerate(chain):
        if s.stage in REVIEW_STAGES and not (i == 0 and isinstance(s, C.Combine)):
            out.append(i)
    return out


def _views_from_states(chain, states, mode, first):
    """View before step i (i >= first): states[i] with, for canonical traces, the later conversions applied."""
    views = {}
    for i in range(first, len(chain) + 1):
        q = states[i]
        if mode == "canonical":
            for s in chain[i:]:
                if s.stage in CONVERT_STAGES and not isinstance(s, (C.Read, C.Drop, C.Window, C.Combine)):
                    q = s.apply(q)
        views[i] = q
    return views


def _states_by_undo(record: dict, chain: C.Chain, first: int):
    """states[i] (points before step i) for i >= first, undoing from the record's points."""
    p = _with_ids(C.payload_points(record))
    states = {len(chain): p}
    for i in range(len(chain) - 1, first - 1, -1):
        p = chain[i].undo(p)
        states[i] = p
    return states


def _states_by_replay(chain: C.Chain, mode: str):
    """states[i] for every i, replaying from the Read (EXFOR). In canonical mode the read-stage steps that remove
    rows of another data set (pointers) are applied early, as part of reading."""
    next_id = [0]
    states = {0: None}
    p = None
    for i, s in enumerate(chain):
        p = _apply(s, p, next_id)
        states[i + 1] = p
    return states


def _canonical_drops(chain, views, first):
    """Read-stage drops after ``first`` (rows of other pointers) belong to the reading: apply them to the views
    before them, by id, so the canonical points are the data set's own."""
    for j, s in enumerate(chain):
        if j < first or not isinstance(s, (C.Drop, C.Window)) or s.stage not in CONVERT_STAGES:
            continue
        gone = np.setdiff1d(ids(views[j]), ids(views[j + 1]))
        for i in range(first, j + 1):
            keep = ~np.isin(ids(views[i]), gone)
            views[i] = views[i].take(keep)
    return views


def reproduces(replayed: C.Points, final: C.Points, rtol: float = 1e-9) -> bool:
    """Whether a replay gives the record's points: x, y and y_err (to ``rtol`` relative)."""
    return replayed.n == final.n and all(
        np.allclose(getattr(replayed, k), getattr(final, k), rtol=rtol, atol=0, equal_nan=True)
        for k in ("x", "y", "y_err"))


def trace_record(record: dict, mode: str = "canonical", path: Path | None = None, allow_replay: bool = True) -> Trace:
    """The trace of one record (``mode`` "canonical" or "raw")."""
    chain = C.chain_of(record)
    shown = _shown(chain, mode)
    final = _with_ids(C.payload_points(record))
    if not shown:
        return Trace(record, path, mode, "json", final, final, [], "no step after read / convert")
    first = shown[0]
    invertible = all(s.invertible for s in chain[first:])
    note = ""
    states = None
    method = "json"
    if mode == "canonical" and invertible:
        states = _states_by_undo(record, chain, first)
    elif allow_replay:
        try:
            states = _states_by_replay(chain, mode)
            method = "replay"
            # ids of the replay's final state are the ones to report against: the record's own points must agree
            fin = states[len(chain)]
            if not reproduces(fin, final):
                note = "replay does not reproduce the record's x, y and y_err (check_chain); shown as replayed"
        except Exception as exc:  # noqa: BLE001 - no EXFOR, or a reader failure: fall back
            note = f"replay failed ({type(exc).__name__}: {str(exc)[:120]})"
            states = None
    if states is None:
        last = max(i for i, s in enumerate(chain) if not s.invertible) if not invertible or mode == "raw" else first
        first = last + 1
        shown = [i for i in shown if i >= first]
        method = "partial"
        note = (note + "; " if note else "") + (
            f"points removed by step {last} ({chain[last].op}) are not in the JSON: traced from step {first} on "
            "(run with EXFOR for the full trace)")
        if not shown:
            return Trace(record, path, mode, method, final, final, [], note)
        states = _states_by_undo(record, chain, first)
    views = _views_from_states(chain, states, mode, first)
    if mode == "canonical" and method == "replay":
        views = _canonical_drops(chain, views, first)
    steps = [StepTrace(i, chain[i], views[i], views[i + 1]) for i in shown]
    return Trace(record, path, mode, method, views[first], views[len(chain)], steps, note)


# --------------------------------------------------------------------------------------------------------------------
# finding records
# --------------------------------------------------------------------------------------------------------------------

def find(keys, corpus: str = "elm", data: Path = DATA, sectors=None):
    """(path, record) for records matching subentries, entries or target stems."""
    keys = set(keys)
    for path in record_files((Path(data) / corpus).glob("*/*.json")):
        if sectors and path.parent.name not in sectors:
            continue
        stem_match = path.stem in keys
        for rec in load(path):
            sub = str(rec.get("EXFORAccessionNumber", ""))
            if stem_match or sub in keys or sub[:5] in keys:
                yield path, rec


def has_review_steps(record: dict) -> bool:
    """Whether the record has a step after read / convert (a Combine heading the chain is part of reading)."""
    return bool(_shown(C.chain_of(record), "canonical"))


def traces(keys, corpus="elm", mode="canonical", data: Path = DATA, sectors=None, allow_replay=True):
    """Traces of the matching records that have reviewed steps or a status other than use (all matching records
    with ``mode="raw"``)."""
    for path, rec in find(keys, corpus, data, sectors):
        if mode == "canonical" and not has_review_steps(rec) and status(rec) == "use":
            continue
        yield trace_record(rec, mode, path, allow_replay)


# --------------------------------------------------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------------------------------------------------

_MARKERS = ("x", "+", "1", "4", "*", "D")


def figure(t: Trace):
    """Canonical vs final points (removed points marked by the step that removed them), and below, per step, the
    relative change of the values (Δy/y) and of the uncertainties (Δσ/σ) at the points it kept (ids: a replaced point
    at the same x is kept), with any change of the normalisation uncertainty in the Δσ/σ legend. A panel no step
    changes is left out (a chain that only drops points has the top panel alone)."""
    import matplotlib.pyplot as plt
    from matplotlib import colormaps

    rec = t.record
    obs = observable(rec)
    changes = [(st, *st.changes()[1:]) for st in t.steps]
    moved = lambda v: np.abs(np.nan_to_num(v)) > 1e-12  # noqa: E731
    has_dy = any(moved(dy).any() for _, _, dy, _ in changes)
    has_de = any(moved(de).any() or st.norm_change() for st, _, _, de in changes)
    n = 1 + has_dy + has_de
    fig, axs = plt.subplots(n, 1, figsize=(11, 5.5 + 2.2 * (n - 1)), sharex=(t.mode == "canonical"), squeeze=False,
                            gridspec_kw=dict(height_ratios=[3] + [1.3] * (n - 1)))
    ax = axs[0, 0]
    ay = axs[1, 0] if has_dy else None
    ae = axs[-1, 0] if has_de else None
    lower = [a for a in (ay, ae) if a is not None]
    s, f = t.start, t.final
    start_label = "canonical (after units, frame, ratio)" if t.mode == "canonical" else "as read from EXFOR"
    if t.method == "partial":
        start_label = f"before step {t.steps[0].index} (earlier steps need EXFOR)" if t.steps else start_label
    ax.errorbar(s.x, s.y, s.y_err, fmt="o", mfc="none", mec="0.45", ecolor="0.6", ms=6, lw=0.8, zorder=2,
                label=start_label)
    ax.errorbar(f.x, f.y, f.y_err, fmt="o", color="k", ms=3, lw=0.8, zorder=3, label="final (curated JSON)")
    for k, st in enumerate(t.steps):
        rem = st.removed()
        if rem.size:
            m = np.isin(ids(st.before), rem)
            ax.plot(st.before.x[m], st.before.y[m], _MARKERS[k % len(_MARKERS)], color="C3", ms=9, mew=1.6, zorder=4,
                    label=f"{'replaced' if st.replaces else 'removed'} by step {st.index}: {st.reason_label()} "
                          f"({rem.size} pt)")
    xlab = {"integral": "lab energy (MeV)"}.get(obs, r"$\theta_{\rm cm}$ (deg)")
    ylab = {"dsdo": r"d$\sigma$/d$\Omega$ (b/sr)", "pn": r"d$\sigma$/d$\Omega$ (b/sr)",
            "ratio": r"$\sigma/\sigma_{\rm R}$", "ay": r"$A_y$", "integral": r"$\sigma$ (b)"}[obs]
    if t.mode == "raw":
        ylab += " (final units; the raw points are in EXFOR's)"
    ax.set_ylabel(ylab)
    if obs in ("dsdo", "pn") or (obs == "ratio" and np.nanmin(f.y) > 0 and np.nanmax(f.y) / np.nanmin(f.y) > 30):
        ax.set_yscale("log")
    if obs == "integral":
        for a in (ax, *lower):
            a.set_xscale("log")
    ax.set_title(t.title, fontsize=11)
    ax.legend(fontsize=8, loc="best")
    cmap = colormaps["tab10"]
    for k, (st, x, dy, de) in enumerate(changes):
        c = cmap(k % 10)
        lab = f"step {st.index}: {st.short}"
        my, me = moved(dy), moved(de)
        if my.any():
            ay.plot(x[my], dy[my], "o", color=c, ms=4, label=f"{lab} ({my.sum()} pt changed)")
        if me.any():
            ae.plot(x[me], de[me], "s", color=c, ms=4, label=f"{lab} ({me.sum()} pt changed)")
        nc = st.norm_change()
        if nc:
            ae.plot([], [], "s", color=c, ms=4,
                    label=f"{lab}: normalisation {100 * nc[0]:.3g} % -> {100 * nc[1]:.3g} %")
    for a, lab in ((ay, r"$\Delta y / y$ per step"), (ae, r"$\Delta\sigma / \sigma$ per step")):
        if a is None:
            continue
        a.axhline(0, color="0.6", lw=0.8)
        a.set_ylabel(lab)
        a.legend(fontsize=7, loc="best")
        if t.mode == "raw":
            a.set_yscale("symlog", linthresh=0.01)
    for a in (ax, *lower):
        a.set_xlabel("")
    axs[-1, 0].set_xlabel(xlab)
    if t.mode == "raw":
        for a in (ax, *lower):
            a.set_xlabel(xlab)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------------------------------------------------
# correlated error terms
# --------------------------------------------------------------------------------------------------------------------

def terms(rec: dict, data: Path, corpus: str, sector: str, stem: str) -> list[dict]:
    """The record's correlated error terms (``systematics.components``), each with group, kind, form, size, reason and
    the other records of the build in its group (``systematics.others``)."""
    key = set_key(rec)
    return [dict(group=c["group"], kind=c.get("kind", "scale"), form=S.form_of(c), size=S.size(c),
                 reason=c.get("reason", ""), shared=S.others(data, corpus, sector, c["group"], stem, key))
            for c in S.components(rec)]


def terms_figure(rec: dict):
    """The profiles u(E) of the record's correlated terms over its energy range (percent of the value; a scale term
    flat; a signed term's prior mean dashed), with the record's own y_err / y in grey for comparison."""
    import matplotlib.pyplot as plt

    x, y, e = (np.asarray(rec["data"][k], float) for k in ("x", "y", "y_err"))
    ok = x > 0
    lo, hi = (x[ok].min(), x[ok].max()) if ok.any() else (0.1, 300.0)
    E = np.geomspace(lo, hi, 600) if hi > lo else np.array([lo])
    fig, ax = plt.subplots(figsize=(9, 3.8))
    ax.plot(x[ok], 100 * e[ok] / np.abs(y[ok]), ".", ms=2, color="0.7", zorder=1,
            label="y_err / y of each point (uncorrelated)")
    for k, c in enumerate(S.components(rec)):
        col = f"C{k % 10}"
        ax.plot(E, 100 * S.profile(c, E), color=col, lw=2, zorder=3,
                label=f"{c['group']}: {S.form_of(c)}, {S.size(c)}")
        if c.get("prior_mean_profile"):
            ax.plot(E, 100 * S.prior_mean(c, E), color="k", lw=1.0, ls=(0, (4, 3)), zorder=4,
                    label=f"{c['group']}: prior mean shift (dashed black; equal to its 1σ)")
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

    ax.set_xscale("log")
    ax.xaxis.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0)))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("lab energy (MeV)")
    ax.set_ylabel("u(E): 1σ of the term (% of the value)")
    ax.set_title(f"Correlated error terms of {set_label(rec)}", fontsize=10)
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
    ax.grid(alpha=0.3, which="both")
    top = max([float(np.nanmax(100 * S.profile(c, E))) for c in S.components(rec)] + [1.0])
    ax.set_ylim(0, 1.25 * top)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------------------------------------------------
# command line
# --------------------------------------------------------------------------------------------------------------------

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("keys", nargs="+", help="subentry, entry or target stem (Pb_208)")
    ap.add_argument("--corpus", default="elm")
    ap.add_argument("--from", dest="mode", choices=("canonical", "raw"), default="canonical")
    ap.add_argument("--sector", action="append", help="limit to these sectors (repeatable)")
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--plot", type=Path, help="write one PNG per record here")
    ap.add_argument("--no-replay", action="store_true", help="JSON only (no EXFOR)")
    a = ap.parse_args(argv)
    shown = 0
    for t in traces(a.keys, a.corpus, a.mode, a.data, a.sector, not a.no_replay):
        shown += 1
        print("\n".join(t.text()))
        if a.plot:
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            a.plot.mkdir(parents=True, exist_ok=True)
            fig = figure(t)
            e = t.record.get("energy")
            name = f"{t.path.parent.name}_{t.path.stem}_{t.record['EXFORAccessionNumber']}" + (
                f"_{e:g}MeV" if e is not None else "") + ".png"
            fig.savefig(a.plot / name, dpi=110)
            plt.close(fig)
    print(f"{shown} record(s) traced" + (" (used records without a step after read / convert skipped)"
                                         if a.mode == "canonical" else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
