"""The per-system review page: one HTML dossier per system, written directly (no notebook), and the index.

``scripts/review.py`` writes them (``Dossier(...).write()``, ``index``). A dossier reads the build's curated JSON and
the review items (``items``), and shows, in this order:

1. the ``decide`` items of the system, each linked to its row;
2. the system's rules, stated once: its window rows (edges, band, reason, evidence, and the evidence figure drawn
   from this build, ``windows_fig``), the composition of its natural and composite samples after the calibration's
   cut (with the odd-A fraction), the normalisation groups in use with the colour each has in the figures, the
   correlated terms of its σ_tot records with the correlation they imply (``systematics``), and with
   ``consistency`` (the consistency report's directory) the σ_tot keep list and links to the report;
3. the curated figures: colour = normalisation group, marker = subentry, a lighter fill = a flagged run of a split
   subentry, open = excluded, half-filled = window band (a labelled bar), numbered badges on the data sets with
   ``decide`` or ``look`` items (the row numbers below), KD03 behind; an isotope that is most of its natural element
   shows the element's σ_tot and σ_R in grey (``context_stem``);
4. one row per data set, every subentry the build read for the system (in the corpus files, or left out in
   ``excluded.json``): identity, status and reason, what the chain did from EXFOR to the curated points, a link to
   its trace, its items with their levels, and an empty verdict cell;
5. the σ_tot averaging per set, each with its row's items.

The page states the final curation only (no comparison with an earlier build). Verdicts:
the system's ``<stem>_verdicts.csv`` (one row per data set) is filled in and merged into
``docs/curation/review_log.md`` (``merge_verdicts``).
"""
from __future__ import annotations

import csv
import html
import json
import os
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import chain as C
from .. import decisions as D
from . import band as B
from . import common as R
from . import items as I

ROUTINE = ("error_floor", "add_model")
#: sector order of the rows
ROW_SECTORS = ("elastic_diff_xs", "elastic_ay", "charge_exchange", "neutron_total", "proton_reaction",
               "proton_reaction_inverse")
#: traces drawn per data set (the rest: the CLI command on the trace page)
MAX_TRACES = 6
DPI = 90
LEVEL_COLOUR = {"decide": "#c0392b", "look": "#d68910", "info": "#7f8c8d"}


def esc(s) -> str:
    return html.escape(str(s), quote=True)


def slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s).strip("_")


# --------------------------------------------------------------------------------------------------------------------
# rows: one per data set
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Row:
    n: int
    sector: str
    key: str                    #: ``common.set_key`` (subentry[#pointer][ run R]) or the excluded entry's subentry
    records: list = field(default_factory=list)
    left_out: dict | None = None  #: the excluded.json entry (a data set the build read and did not write)
    items: list = field(default_factory=list)

    @property
    def rid(self) -> str:
        return f"row-{self.n}"

    @property
    def subentry(self) -> str:
        return self.key.split("#")[0].split(" ")[0][:8]

    @property
    def run(self) -> str:
        return self.key.split(" run ")[1] if " run " in self.key else ""

    @property
    def badged(self) -> bool:
        return any(it.level in ("decide", "look") for it in self.items)


def _row_order(sector: str, key: str):
    sec = ROW_SECTORS.index(sector) if sector in ROW_SECTORS else len(ROW_SECTORS)
    run = key.split(" run ")[1] if " run " in key else ""
    return (sec, key.split(" run ")[0], run not in ("", "main"), run)


def build_rows(records: dict[str, list[dict]], excluded: list[dict]) -> list[Row]:
    """The data sets of a system: the records of its corpus files grouped by (sector, set key) (``*_direct`` copies
    left out: the same sets with the TALYS step), then its entries of ``excluded.json``; numbered from 1."""
    groups: dict = {}
    for sec, recs in records.items():
        if sec.endswith("_direct"):
            continue
        for r in recs:
            groups.setdefault((sec, R.set_key(r)), []).append(r)
    rows = [Row(0, sec, key, sorted(recs, key=lambda r: R.energy_of(r) or 0.0))
            for (sec, key), recs in sorted(groups.items(), key=lambda kv: _row_order(*kv[0]))]
    for e in sorted(excluded, key=lambda e: _row_order(e["sector"], e["subentry"])):
        rows.append(Row(0, e["sector"], e["subentry"], [], e))
    for i, r in enumerate(rows, 1):
        r.n = i
    return rows


# --------------------------------------------------------------------------------------------------------------------
# what the chain did: EXFOR -> curated, per data set
# --------------------------------------------------------------------------------------------------------------------

def _short(text, n=220) -> str:
    text = " ".join(str(text).split())
    return text if len(text) <= n else text[:n - 1] + "…"


def composition_after_cut(rec: dict) -> list[tuple[int, float]] | None:
    """[(A, atom fraction)] of a natural or composite sample after the calibration's cut, or None (one isotope, or
    unknown)."""
    from .. import composition as Cm

    comp = rec.get("composition")
    try:
        if comp is not None:
            if comp.get("kind") == "unknown":
                return None
            iso = Cm.weights(rec, min_fraction=D.CALIBRATION_MIN_FRACTION, remainder="natural").isotopes
        elif rec.get("natural_target"):
            Z = R.stem_AZ(str(rec["target"]).replace("-", "_"))[1]
            nat = {"composition": {"kind": "natural", "isotopes": Cm.natural_abundances(Z)},
                   "EXFORAccessionNumber": rec.get("EXFORAccessionNumber")}
            iso = Cm.weights(nat, min_fraction=D.CALIBRATION_MIN_FRACTION).isotopes
        else:
            return None
    except Cm.CompositionUnknown:
        return None
    if len(iso) == 1 and (comp or {}).get("kind") == "isotopic":
        return None
    return [(int(a), float(f)) for a, _, f in iso]


def record_facts(rec: dict, direct: dict | None = None) -> list[str]:
    """What the chain and the record say about one record, EXFOR to curated (one line each; the read's error
    columns, units, frame, ratio, drops with reasons, error changes, normalisation, split, windows, TALYS CE)."""
    out = []
    if rec.get("error_roles"):
        out.append("error columns: " + ", ".join(f"{k} ({v})" for k, v in rec["error_roles"].items()))
    for s in C.chain_of(rec):
        if isinstance(s, C.Read):
            if s.reason:
                out.append(f"read: {_short(s.reason)}")
            continue
        if isinstance(s, C.ErrorFloor):
            out.append(f"{s} (routine ELM floor)")
            continue
        line = str(s)
        if isinstance(s, (C.Drop, C.Window, C.Split)) and not getattr(s, "removed", None):
            continue
        out.append(f"{line}" + (f": {_short(s.reason)}" if s.reason else ""))
    if rec.get("value_frame_unresolved"):
        out.append("value frame unresolved: " + _short(rec["value_frame_unresolved"]))
    for note in rec.get("notes") or []:
        out.append("note: " + _short(note))
    comp = composition_after_cut(rec)
    if comp:
        odd = sum(f for a, f in comp if a % 2)
        out.append("composition after the 1 % cut: " + ", ".join(f"{a} {f:.1%}" for a, f in comp)
                   + f" (odd-A {odd:.1%})")
    if rec.get("norm_group"):
        out.append(f"normalisation group {rec['norm_group']}: " + " ⊕ ".join(
            f"{c.get('group')} {100 * float(c.get('fraction') or 0):.3g} % {c.get('kind', '')}".strip()
            for c in rec.get("normalization_components") or []))
    if B.angular_band(rec):
        out.append("in a window band: " + _short(B.reason(rec)))
    elif B.ranges(rec):
        x = np.asarray(rec["data"]["x"], float)
        from .plots import in_bands
        out.append(f"{int(in_bands(x, B.ranges(rec)).sum())} points in the window band "
                   + ", ".join(f"{lo:g}–{hi:g} MeV" for lo, hi in B.ranges(rec)))
    sel = rec.get("selection") or {}
    if sel.get("default_use_e_range_MeV"):
        lo, hi = sel["default_use_e_range_MeV"]
        out.append("used " + " ".join(filter(None, (f"from {lo:g}" if lo is not None else "",
                                                    f"to {hi:g}" if hi is not None else ""))) + " MeV")
    if direct is not None:
        for s in C.chain_of(direct):
            if isinstance(s, C.AddModel):
                y = np.abs(np.asarray(rec["data"]["y"], float))
                v = np.abs(np.asarray(s.values, float))
                frac = v.sum() / y.sum() if y.size == v.size and y.sum() > 0 else float("nan")
                out.append(f"TALYS CE ({direct['sector']}): {s}; Σ|CE| / Σ|σ| = {frac:.2f}")
    return out


_FLOOR = re.compile(r"^error floor (.+?) \((\d+) pt raised\) \(routine ELM floor\)$")
_CE = re.compile(r"^(TALYS CE .*); Σ\|CE\| / Σ\|σ\| = (\S+)$")


def facts(rows_records: list[dict], directs: dict) -> list[str]:
    """The facts of a data set's records, each once, with "(k of N records)" where not all have it; the routine floor
    summed and the TALYS CE fraction as a range over the records."""
    n = len(rows_records)
    c: Counter = Counter()
    order: list = []
    floor: dict = {}
    ce: dict = {}
    for r in rows_records:
        for f in dict.fromkeys(record_facts(r, directs.get(_direct_key(r)))):
            m, k = _FLOOR.match(f), _CE.match(f)
            if m:
                f = f"error floor {m.group(1)} (routine ELM floor)"
                floor[f] = floor.get(f, 0) + int(m.group(2))
            elif k:
                f = k.group(1)
                ce.setdefault(f, []).append(float(k.group(2)))
            if f not in c:
                order.append(f)
            c[f] += 1
    out = []
    for f in order:
        text = f
        if f in floor:
            text = f.replace(" (routine ELM floor)", f" ({floor[f]} pt raised; routine ELM floor)")
        if f in ce:
            v = [x for x in ce[f] if np.isfinite(x)]
            text = f + (f"; Σ|CE| / Σ|σ| {min(v):.2f}" + (f"–{max(v):.2f}" if max(v) > min(v) else "") if v else "")
        out.append(text + ("" if c[f] == n else f" ({c[f]} of {n} records)"))
    return out


def _direct_key(r: dict):
    return (R.set_key(r), R.energy_of(r), r.get("type"))


def status_line(row: Row) -> tuple[str, list[str]]:
    """("use 3, excluded 1", [reasons])."""
    if row.left_out is not None:
        e = row.left_out
        return "left out of the corpus", [f"{e['stage']}" + (f" ({e['table']})" if e.get("table") else "")
                                          + f": {e['reason']}"]
    st = Counter(R.status(r) for r in row.records)
    why = list(dict.fromkeys(w for r in row.records for w in R.status_reasons(r)))
    return ", ".join(f"{k} {v}" for k, v in st.most_common()), why


def energies(row: Row) -> str:
    if row.left_out is not None:
        return str(row.left_out.get("E_MeV", ""))
    es = sorted({R.energy_of(r) for r in row.records if R.energy_of(r) is not None})
    if es:
        return ", ".join(f"{e:g}" for e in es) if len(es) <= 6 else f"{len(es)} energies {es[0]:g}–{es[-1]:g}"
    x = np.concatenate([np.asarray(r["data"]["x"], float) for r in row.records]) if row.records else np.array([])
    if not x.size:
        return ""
    return f"{x.min():.3g}" if np.isclose(x.min(), x.max()) else f"{x.min():.3g}–{x.max():.3g}"


# --------------------------------------------------------------------------------------------------------------------
# the dossier
# --------------------------------------------------------------------------------------------------------------------

CSS = """
body { font-family: system-ui, sans-serif; margin: 1.5em; max-width: 1900px; color: #222; }
h1 { margin-bottom: 0.2em; } h2 { border-bottom: 2px solid #ddd; margin-top: 1.6em; }
table { border-collapse: collapse; margin: 0.6em 0; font-size: 13px; }
th, td { border: 1px solid #ccc; padding: 3px 6px; vertical-align: top; text-align: left; }
th { background: #f2f2f2; position: sticky; top: 0; }
td.verdict { min-width: 9em; background: #fffdf0; }
.lv { display: inline-block; padding: 0 5px; border-radius: 3px; color: white; font-size: 11px; font-weight: bold; }
.badge { display: inline-block; min-width: 1.6em; text-align: center; border: 1.5px solid #444; border-radius: 5px;
         font-weight: bold; background: white; }
.sw { display: inline-block; width: 1.2em; height: 1.2em; border: 1px solid #555; vertical-align: middle; }
img.fig { max-width: 100%; border: 1px solid #ddd; margin: 0.4em 0; }
ul.facts { margin: 0; padding-left: 1.1em; } ul.items { margin: 0; padding-left: 1.1em; }
details > summary { cursor: pointer; } .muted { color: #777; } .small { font-size: 12px; }
tr.left td { background: #f7f7f7; }
"""


def lv(level: str) -> str:
    return f'<span class="lv" style="background:{LEVEL_COLOUR[level]}">{level}</span>'


def items_html(items: list[I.Item]) -> str:
    """decide and look items listed; info items collapsed under one line."""
    items = sorted(items, key=lambda i: I.LEVELS.index(i.level))
    shown = "".join(f"<li>{item_html(it)}</li>" for it in items if it.level != "info")
    info = [it for it in items if it.level == "info"]
    if info:
        shown += (f"<li><details><summary class=muted>{len(info)} info</summary><ul class=items>"
                  + "".join(f"<li>{item_html(it)}</li>" for it in info) + "</ul></details></li>")
    return f"<ul class=items>{shown}</ul>" if shown else ""


def item_html(it: I.Item, link: str = "") -> str:
    head = f"{lv(it.level)} <b>{esc(it.title)}</b>"
    if it.record or it.subentry:
        head += f' <span class="muted">({esc(it.record or it.subentry)})</span>'
    head += f' <span class="muted small">[{esc(it.kind)}; {esc(it.source)}]</span>' + link
    body = esc(it.text)
    if it.evidence:
        body += f'<br><span class="small muted">evidence: {esc(it.evidence)}</span>'
    return f"<details><summary>{head}</summary><div class=small>{body}</div></details>" if body else head


class Dossier:
    """One system's page. ``out``: the review directory (the page is ``out/<corpus>/<stem>.html``, its figures and
    traces under ``out/<corpus>/<stem>/``)."""

    def __init__(self, ctx: I.Context, corpus: str, stem: str, items: list[I.Item], out: Path,
                 levels=I.LEVELS, compute_kd: bool = True, traces: bool = True, sigma_tot: bool = True,
                 consistency: Path | None = None, window_figures: bool = True):
        from .. import windows as W

        self.ctx, self.corpus, self.stem, self.out = ctx, corpus, stem, Path(out)
        self.compute_kd, self.do_traces, self.do_sigma_tot = compute_kd, traces, sigma_tot
        self.consistency = Path(consistency) if consistency else None
        self.do_window_figures = window_figures
        self.records = ctx.records(corpus, stem)
        self.palette = R.Palette(self.records)
        self.items = [it for it in I.of_system(items, corpus, stem) if it.level in levels]
        self.rows = build_rows(self.records, ctx.excluded(corpus, stem))
        by_row, self.system_items = I.attach(self.items, [(r.rid, r.key, r.sector) for r in self.rows])
        for r in self.rows:
            r.items = [it for it in by_row[r.rid] if not self._routine(it, r)]
        self.table = W.load(ctx.windows_csv).rows if ctx.windows_csv.exists() else {}
        self.windows = {p: self.table[(corpus, stem, p)] for p in ("n", "p") if (corpus, stem, p) in self.table}
        self.directs = {}
        for sec, recs in self.records.items():
            if sec.endswith("_direct"):
                for r in recs:
                    self.directs[(sec.replace("_direct", ""),) + _direct_key(r)] = r
        self.dir = self.out / corpus / stem
        self.figs: dict[str, list[str]] = {}
        self.context_stem = context_stem(ctx, corpus, stem)

    def _routine(self, it: I.Item, row: Row) -> bool:
        """An info item that restates what the row's chain summary or status already shows (not repeated)."""
        if it.level != "info" or row.left_out is not None:
            return False
        shown = status_line(row)[1] + [f for r in row.records for f in record_facts(r)]
        return any(I.repeats(f"{it.title} {it.text}", f) for f in shown)

    # ------------------------------------------------------------------------------------------------------------
    @property
    def title(self) -> str:
        return f"{self.corpus}: {R.stem_plain(self.stem)} ({self.stem})"

    def badges(self, sector: str) -> dict[str, int]:
        return {r.key: r.n for r in self.rows if r.sector == sector and r.badged and r.left_out is None}

    def rows_of(self, it: I.Item) -> list[Row]:
        return [r for r in self.rows if it in r.items]

    def _save(self, fig, name: str) -> str:
        import matplotlib.pyplot as plt

        self.dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(self.dir / name, dpi=DPI, bbox_inches="tight")
        plt.close(fig)
        return f"{self.stem}/{name}"

    # ------------------------------------------------------------------------------------------------------------
    def make_figures(self) -> None:
        from . import plots as P

        figs = []
        groups = P.differential_groups(self.records)
        for (obs, proj), recs in sorted(groups.items()):
            sector = recs[0]["sector"]
            rows = self._window_rows(recs, {'neutron': 'n', 'proton': 'p'}.get(proj, proj))
            for k, (fig, _) in enumerate(P.differential_figures(
                    self.stem, obs, proj, recs, self.palette, self.corpus, compute_kd=self.compute_kd, rows=rows,
                    badges=self.badges(sector))):
                figs.append((f"{proj} {P.OBS_TITLE[obs]}", self._save(fig, f"fig_{obs}_{proj}_{k + 1}.png")))
        for sec in ("neutron_total", "proton_reaction", "proton_reaction_inverse"):
            if sec in self.records:
                ctx_recs = (self.ctx.records(self.corpus, self.context_stem).get(sec, [])
                            if self.context_stem else [])
                fig = P.integral_figure(self.stem, sec, self.records[sec], self.palette, self.corpus,
                                        compute_kd=self.compute_kd,
                                        row=self.windows.get("n" if sec == "neutron_total" else "p"),
                                        badges=self.badges(sec), context=ctx_recs,
                                        context_label=(f"{R.stem_plain(self.context_stem)} data (grey, context: "
                                                       f"its own page {self.context_stem})" if ctx_recs else ""))
                figs.append((sec, self._save(fig, f"fig_{sec}.png")))
        self.figs["curated"] = figs
        recs = self.records.get("neutron_total", [])
        fig = P.correlation_figure(self.stem, recs, self.corpus, self.windows.get("n")) if recs else None
        self.figs["correlation"] = [("σ_tot correlation", self._save(fig, "corr_neutron_total.png"))] if fig else []

    def _window_rows(self, records, proj):
        out = [self.windows[proj]] if proj in self.windows else []
        if any(r.get("natural_target") for r in records):
            nat = self.table.get((self.corpus, self.stem.split("_")[0] + "_0", proj))
            if nat is not None and nat not in out:
                out.append(nat)
        return out

    def make_sigma_tot(self) -> list[tuple[Row, str]]:
        from . import plots as P

        recs = self.records.get("neutron_total", [])
        if not recs or not self.do_sigma_tot:
            return []
        tf = P.target_fluct(recs, compute=self.compute_kd)
        out = []
        by_key = {r.key: r for r in self.rows if r.sector == "neutron_total"}
        for rec in sorted(recs, key=R.set_key):
            fig = P.sigma_tot_figure(rec, self.stem, self.palette.of(rec), tf, self.corpus, compute=self.compute_kd,
                                     row=self.windows.get("n"))
            row = by_key[R.set_key(rec)]
            out.append((row, self._save(fig, f"sigtot_{slug(R.set_key(rec))}.png")))
        return out

    def make_traces(self, row: Row) -> str:
        """The row's trace page (records with a step after conversion other than the routine floor and TALYS step,
        and the records of the angle-integrated sectors, each with its correlated error terms), or "" when it has
        none."""
        import matplotlib.pyplot as plt

        from . import trace as T

        integral = row.sector in R.INTEGRAL_SECTORS
        recs = [r for r in row.records
                if integral or any(s.stage in T.REVIEW_STAGES and s.op not in ROUTINE for s in C.chain_of(r))]
        if not recs or not self.do_traces:
            return ""
        tdir = self.dir / "trace"
        tdir.mkdir(parents=True, exist_ok=True)
        name = f"{slug(row.key)}_{row.sector}.html"
        parts = []
        for k, r in enumerate(recs[:MAX_TRACES]):
            t = T.trace_record(r, "canonical", self.ctx.data / self.corpus / row.sector / f"{self.stem}.json")
            img = ""
            if t.steps:
                fig = T.figure(t)
                png = f"{slug(row.key)}_{row.sector}_{k}.png"
                fig.savefig(tdir / png, dpi=DPI, bbox_inches="tight")
                plt.close(fig)
                img = f'<img class="fig" src="{esc(png)}">'
            title = re.sub(r"\$\^\{(\w+)\}\$", r"\1", re.sub(r"\$\^\{\\rm nat\}\$", "nat", t.title))
            parts.append(f"<h3>{esc(title)}</h3><pre class=small>{esc(chr(10).join(t.text()))}</pre>{img}"
                         + self.terms_html(r, row.sector, tdir, f"{slug(row.key)}_{row.sector}_{k}_terms.png",
                                           plot=integral))
        more = (f"<p>{len(recs) - MAX_TRACES} more records: <code>python -m nn_corpora.review.trace "
                f"{esc(row.subentry)} --corpus {self.corpus} --data {esc(self.ctx.data)} --plot DIR</code></p>"
                if len(recs) > MAX_TRACES else "")
        (tdir / name).write_text(
            f"<!DOCTYPE html><html><head><meta charset=utf-8><title>trace {esc(row.key)}</title><style>{CSS}</style>"
            f"</head><body><p><a href='../../{esc(self.stem)}.html#{row.rid}'>back to row {row.n}</a></p>"
            f"<h1>Trace of {esc(row.key)} ({esc(row.sector)}), row {row.n}</h1>"
            "<p>The canonical points (after units, frame and ratio) against the final ones, each step's changes below "
            "(nn_corpora.review.trace), and each record's correlated error terms (<a href='../../../systematics.html'>"
            "what each kind is</a>).</p>" + "".join(parts) + more + "</body></html>")
        return f"{self.stem}/trace/{name}"

    def terms_html(self, rec: dict, sector: str, tdir: Path, png: str, plot: bool = True) -> str:
        """The record's "Correlated error terms": per term its group, kind, form, size, reason and the other records
        of the build in its group; with ``plot`` the profiles u(E) (``trace.terms_figure``)."""
        from . import trace as T

        terms = T.terms(rec, self.ctx.data, self.corpus, sector, self.stem)
        if not terms:
            return "<h4>Correlated error terms</h4><p>None.</p>"
        rows = []
        for t in terms:
            sh = t["shared"]
            shared = ("<span class=muted>none (this record alone)</span>" if not sh else
                      f"<details><summary>{len(sh)} other record{'s' if len(sh) > 1 else ''}</summary>"
                      f"<span class=small>{esc(', '.join(sh))}</span></details>")
            rows.append(f"<tr><td>{esc(t['group'])}</td><td>{esc(t['kind'])}</td><td>{esc(t['form'])}</td>"
                        f"<td>{esc(t['size'])}</td><td class=small>{esc(_short(t['reason'], 400))}</td>"
                        f"<td>{shared}</td></tr>")
        img = ""
        if plot:
            import matplotlib.pyplot as plt

            fig = T.terms_figure(rec)
            fig.savefig(tdir / png, dpi=DPI, bbox_inches="tight")
            plt.close(fig)
            img = f'<img class="fig" src="{esc(png)}">'
        return ("<h4>Correlated error terms</h4><table><tr><th>group</th><th>kind</th><th>form</th><th>size</th>"
                "<th>reason</th><th>shared with</th></tr>" + "".join(rows) + "</table>" + img)

    # ------------------------------------------------------------------------------------------------------------
    def decisions_html(self) -> str:
        dec = [it for it in self.items if it.level == "decide"]
        if not dec:
            return "<p>No open decision for this system.</p>"
        out = ["<ol>"]
        for it in dec:
            rows = self.rows_of(it)
            link = (" → " + ", ".join(f'<a href="#{r.rid}"><span class="badge">{r.n}</span></a>' for r in rows)
                    if rows else ' → <a href="#rules">system</a>')
            out.append(f"<li>{item_html(it, link)}</li>")
        return "\n".join(out + ["</ol>"])

    def windows_html(self) -> str:
        from .. import windows as W
        from . import windows_fig as WF

        if not self.windows:
            return "<p>No row of spec/windows.csv for this system.</p>"
        out = ["<table><tr><th>projectile</th><th>W_ang (angular not used)</th><th>W_int (integral not used)</th>"
               "<th>W_ang band</th><th>W_int band</th><th>written from</th><th>used from</th><th>source</th>"
               "<th>reason</th><th>evidence</th></tr>"]
        for p, w in self.windows.items():
            out.append(f"<tr><td>{p}</td><td>{esc(W.fmt(w.ang) or 'none')}</td><td>{esc(W.fmt(w.int_) or 'none')}</td>"
                       f"<td>{esc(W.fmt(w.ang_check) or '–')}</td><td>{esc(W.fmt(w.int_check) or '–')}</td>"
                       f"<td>{w.write_from:g}</td><td>{'' if w.use_from is None else f'{w.use_from:g}'}</td>"
                       f"<td>{esc(w.source)}</td><td>{esc(w.reason)}</td><td>{esc(w.evidence)}</td></tr>")
        out.append("</table>")
        for p, w in self.windows.items():
            sec = evidence_section(self.ctx.build, w.evidence)
            if sec:
                out.append(f"<details><summary>evidence for {esc(w.label)}: {esc(w.evidence)}</summary>"
                           f"<pre class=small style='white-space:pre-wrap'>{esc(sec)}</pre></details>")
            fig = WF.figure(self.ctx, self.corpus, self.stem, p, w) if self.do_window_figures else None
            if fig is not None:
                out.append(f"<p><b>Window evidence figure, {esc(w.label)}</b> (drawn from this build)</p>"
                           f'<img class="fig" src="{esc(self._save(fig, f"window_{p}.png"))}">')
        return "\n".join(out)

    def composition_html(self) -> str:
        groups: dict = {}
        for r in self.rows:
            for rec in r.records:
                comp = composition_after_cut(rec)
                if comp is None:
                    continue
                kind = (rec.get("composition") or {}).get("kind", "natural")
                key = (kind, tuple((a, round(f, 4)) for a, f in comp))
                groups.setdefault(key, []).append(r.n)
        if not groups:
            return "<p>Every record is on one isotope.</p>"
        sym = self.stem.split("_")[0]
        out = [f"<table><tr><th>sample</th><th>isotopes after the {D.CALIBRATION_MIN_FRACTION:.0%} cut</th>"
               "<th>odd-A fraction</th><th>rows</th></tr>"]
        for (kind, comp), ns in sorted(groups.items(), key=lambda kv: -sum(f for a, f in kv[0][1] if a % 2)):
            odd = sum(f for a, f in comp if a % 2)
            out.append(f"<tr><td>{esc(kind)}</td><td>{esc(', '.join(f'{a}{sym} {f:.1%}' for a, f in comp))}</td>"
                       f"<td>{odd:.1%}</td><td>{_row_links(sorted(set(ns)))}</td></tr>")
        return "\n".join(out + ["</table>"])

    def norm_groups_html(self) -> str:
        members: dict = {}
        for r in self.rows:
            for rec in r.records:
                members.setdefault((self.palette._group.get(r.sector, r.sector), R.colour_key(rec)), []).append(r)
        from matplotlib.colors import to_hex

        leg = self.palette.legend()
        out = ["<p>More normalisation groups than the 32 colours: the colours repeat, the repeat drawn with dashed "
               "(second) or dotted (third) error bars and, in the σ figures, square or triangle markers.</p>"
               ] if any(v for *_, v in leg) else []
        out += ["<table><tr><th>colour</th><th>sectors</th><th>normalisation group</th><th>components</th>"
                "<th>subentries (rows)</th></tr>"]
        for g, k, col, var in leg:
            rows = list({r.n: r for r in members.get((g, k), [])}.values())
            if not rows:
                continue
            rec = rows[0].records[0]
            comps = " ⊕ ".join(f"{c.get('group')} {100 * float(c.get('fraction') or 0):.3g} % {c.get('kind', '')}"
                               for c in rec.get("normalization_components") or []) or \
                f"{100 * float(rec['data'].get('systematic_normalization_error') or 0):.3g} % (the set's own)"
            subs = sorted({r.subentry for r in rows})
            sw = (f'<span class="sw" style="background:{to_hex(col)}"></span>'
                  + ("" if not var else f" {('dashed', 'dotted')[min(var, 2) - 1]}"))
            out.append(f'<tr><td>{sw}</td><td>{esc(g)}</td>'
                       f"<td>{esc(k)}{' <b>(shared)</b>' if len(subs) > 1 else ''}</td><td>{esc(comps)}</td>"
                       f"<td>{esc(', '.join(subs))}: {_row_links([r.n for r in rows])}</td></tr>")
        return "\n".join(out + ["</table>"])

    def sigma_tot_terms_html(self) -> str:
        """The correlated terms of the system's σ_tot records, one row per group (the records of this system in it,
        and how many other records of the build share it), and the correlation figure."""
        from . import systematics as S

        recs = self.records.get("neutron_total", [])
        if not recs:
            return ""
        rows_of = {r.key: r.n for r in self.rows if r.sector == "neutron_total"}
        groups: dict = {}
        for rec in recs:
            for c in S.components(rec):
                g = groups.setdefault(c["group"], dict(mode=S.mode_of(c), form=S.form_of(c), sizes=[], rows=[]))
                g["sizes"].append(float(c.get("fraction") or 0.0))
                g["rows"].append(rows_of.get(R.set_key(rec)))
        members = S.members(self.ctx.data, self.corpus, "neutron_total")
        out = ["<h3 id=sigma-tot-terms>σ_tot: correlated terms</h3><p>Each term multiplies the data, y_true = y (1 + "
               "Σ c_m u_m(E)), one coefficient per group, shared by every record of the group in the corpus. What each "
               "kind is, its formula and why: <a href='../systematics.html'>correlated systematics</a>; each record's "
               "terms and profiles: its trace page.</p><table><tr><th>group</th><th>mode</th><th>form</th>"
               "<th>size (fraction or 1σ amplitude)</th><th>rows of this system</th><th>records of the corpus in the "
               "group</th></tr>"]
        for name, g in sorted(groups.items(), key=lambda kv: (kv[1]["mode"], kv[0])):
            lo, hi = min(g["sizes"]), max(g["sizes"])
            size = f"{100 * lo:.3g} %" if np.isclose(lo, hi) else f"{100 * lo:.3g}–{100 * hi:.3g} %"
            n_all = len(members.get(name, []))
            out.append(f"<tr><td>{esc(name)}</td><td>{esc(g['mode'])}</td><td>{esc(g['form'])}</td><td>{size}</td>"
                       f"<td>{_row_links(sorted({n for n in g['rows'] if n}))}</td><td>{n_all}"
                       + (f" ({n_all - len(g['rows'])} in other systems)" if n_all > len(g["rows"]) else "")
                       + "</td></tr>")
        out.append("</table>")
        for label, png in self.figs.get("correlation", []):
            out.append("<p><b>Correlation of the σ_tot points</b> implied by these terms with each point's y_err on "
                       "the diagonal: the used records' points outside W_int (window bands included), one point per "
                       f"record per third of a decade.</p><img class=fig src='{esc(png)}'>")
        return "\n".join(out)

    def _summary(self, sector: str) -> dict | None:
        if self.consistency is None:
            return None
        p = self.consistency / self.corpus / sector / "summary.json"
        return json.loads(p.read_text()) if p.exists() else None

    def _report(self, sector: str, anchor: str = "") -> str:
        page = self.consistency / self.corpus / f"{sector}.html"
        return os.path.relpath(page, self.out / self.corpus) + (f"#{anchor}" if anchor else "")

    def consistency_links(self) -> list[tuple[str, str]]:
        """(text, href) of the consistency report's section of this system, per sector it covers (``--consistency``):
        the target's section where the report has one, else the report."""
        out = []
        for sec in self.records:
            S = self._summary(sec)
            if S is None:
                continue
            d = self.consistency / self.corpus / sec
            covered = (d / f"target_{self.stem}.png").exists() or self.stem in (S.get("keep") or {})
            out.append((f"consistency report ({sec})", self._report(sec, self.stem if covered else "")))
        return out

    def keep_html(self) -> str:
        """The σ_tot keep list of the consistency report for this system (``summary.json`` ``keep``): the sets kept,
        linked to their rows, and the system's other used σ_tot sets."""
        S = self._summary("neutron_total")
        if S is None or "neutron_total" not in self.records:
            return ""
        keep = (S.get("keep") or {}).get(self.stem)
        link = f"<a href='{esc(self._report('neutron_total', f'keep-{self.stem}'))}'>consistency report</a>"
        if not keep:
            return f"<h3 id=keep>σ_tot keep list</h3><p>No keep list for this system in the {link}.</p>"
        subs, who = keep
        rows = [r for r in self.rows if r.sector == "neutron_total" and r.left_out is None]
        out = [f"<h3 id=keep>σ_tot keep list ({esc(who)})</h3><p>The hand-picked σ_tot sets of the {link} (its "
               "section 8 states the rule): every data set of a kept subentry, then the system's other σ_tot data "
               "sets.</p><table><tr><th>keep</th><th>subentry</th><th>author, year</th><th>rows</th><th>status</th>"
               "</tr>"]
        for kept in (True, False):
            for sub in (subs if kept else sorted({r.subentry for r in rows} - set(subs))):
                rs = [r for r in rows if r.subentry == sub]
                if not rs:
                    out.append(f"<tr><td>{'keep' if kept else ''}</td><td>{esc(sub)}</td><td colspan=3 class=muted>"
                               "not in this system's files</td></tr>")
                    continue
                a, y = R.author_year(rs[0].records[0])
                out.append(f"<tr><td>{'<b>keep</b>' if kept else ''}</td><td>{esc(sub)}</td><td>{esc(a)} {esc(y)}</td>"
                           f"<td>{_row_links([r.n for r in rs])}</td><td>{esc('; '.join(status_line(r)[0] for r in rs))}"
                           "</td></tr>")
        return "\n".join(out + ["</table>"])

    def rows_html(self, traces: dict[int, str]) -> str:
        out = ["<table><tr><th>#</th><th>sector</th><th>data set</th><th>author, year</th><th>E (MeV)</th>"
               "<th>pts</th><th>status and reason</th><th>EXFOR → curated</th><th>trace</th><th>items</th>"
               "<th>verdict</th></tr>"]
        for r in self.rows:
            st, why = status_line(r)
            if r.left_out is None:
                a, y = R.author_year(r.records[0])
                pts = sum(len(x["data"]["x"]) for x in r.records)
                fs = facts(r.records, {k[1:]: v for k, v in self.directs.items() if k[0] == r.sector})
            else:
                a, y, pts, fs = "", "", "", []
            badge = f'<span class="badge">{r.n}</span>' if r.badged else str(r.n)
            its = items_html(r.items)
            tr = f'<a href="{esc(traces[r.n])}">trace</a>' if traces.get(r.n) else '<span class="muted">–</span>'
            out.append(
                f'<tr id="{r.rid}"{" class=left" if r.left_out is not None else ""}><td>{badge}</td>'
                f"<td>{esc(r.sector)}</td><td><b>{esc(r.key)}</b></td><td>{esc(a)} {esc(y)}</td>"
                f"<td>{esc(energies(r))}</td><td>{pts}</td>"
                f"<td><b>{esc(st)}</b>" + ("<br>" + "<br>".join(esc(_short(w, 300)) for w in why) if why else "")
                + "</td><td><ul class=facts>" + "".join(f"<li>{esc(f)}</li>" for f in fs) + "</ul></td>"
                f"<td>{tr}</td><td>{its}</td><td class=verdict></td></tr>")
        return "\n".join(out + ["</table>"])

    # ------------------------------------------------------------------------------------------------------------
    def write(self) -> Path:
        import matplotlib

        matplotlib.use("Agg")
        self.make_figures()
        sig = self.make_sigma_tot()
        traces = {r.n: self.make_traces(r) for r in self.rows if r.left_out is None}
        c = I.level_counts(self.items)
        nrec = sum(len(v) for k, v in self.records.items() if not k.endswith("_direct"))
        nleft = sum(r.left_out is not None for r in self.rows)
        cons = self.consistency_links()
        ctx_link = (f" · context: <a href='{esc(self.context_stem)}.html'>{esc(R.stem_plain(self.context_stem))}</a>"
                    if self.context_stem else "")
        parts = [
            f"<!DOCTYPE html><html><head><meta charset=utf-8><title>{esc(self.title)}</title><style>{CSS}</style>"
            f"</head><body><p><a href='../index.html'>index</a> · <a href='../systematics.html'>correlated "
            f"systematics</a>" + "".join(f" · <a href='{esc(href)}'>{esc(text)}</a>" for text, href in cons)
            + ctx_link + f" · verdicts: <a href='{esc(self.stem)}_verdicts.csv'>{esc(self.stem)}_verdicts.csv</a></p>",
            f"<h1>{esc(self.title)}</h1>",
            f"<p>{nrec} records ("
            + ", ".join(f"{esc(s)} {len(v)}" for s, v in self.records.items() if not s.endswith("_direct"))
            + f") in {len(self.rows) - nleft} data sets, and {nleft} data sets the build read and left out; items: {c['decide']} decide, {c['look']} look, {c['info']} info. The page states the final "
            "curation of this build.</p>",
            "<h2>1. Decisions for this system</h2>", self.decisions_html(),
            '<h2 id="rules">2. The system\'s rules</h2>', "<h3>Windows</h3>", self.windows_html(),
            "<h3>Composition of the natural and composite samples</h3>", self.composition_html(),
            "<h3>Normalisation groups in use (the figures' colours)</h3>", self.norm_groups_html(),
            "<h3>Other notes on the system</h3>",
            items_html([it for it in self.system_items if it.level != "decide"]) or "<p>None.</p>",
            self.sigma_tot_terms_html(), self.keep_html(),
            "<h2>3. Curated data</h2><p>Colour: normalisation group (the table above); marker: subentry (one "
            "subentry at several energies in one group: larger markers for higher energies, each energy written at "
            "its last point); lighter fill: a flagged run of a split subentry; open: excluded; half-filled with a "
            "black edge: in a window band (the labelled bar or bracket); a numbered badge: the row below has decide or "
            "look items. KD03 (grey line) behind. σ_tot and σ_R: one panel per energy decade, the y range from the "
            "1st to 99th percentile of the panel's points"
            + (f"; grey points: {esc(R.stem_plain(self.context_stem))} data, context only (its own page: "
               f"<a href='{esc(self.context_stem)}.html'>{esc(self.context_stem)}</a>)" if self.context_stem else "")
            + ".</p>",
        ]
        for label, png in self.figs.get("curated", []):
            parts.append(f"<p><b>{esc(label)}</b></p><img class=fig src='{esc(png)}'>")
        parts += ["<h2>4. Data sets</h2><p>One row per data set the build read for this system (grey: left out of "
                  "the corpus, <code>excluded.json</code>). Verdicts: fill in the system's CSV.</p>",
                  self.rows_html(traces)]
        if sig:
            parts.append("<h2>5. σ_tot averaging per set</h2>")
            from .plots import AVERAGING_NOTE
            parts.append(f"<p class=small>{esc(AVERAGING_NOTE)}</p>")
            for row, png in sig:
                parts.append(f'<h3>row <a href="#{row.rid}">{row.n}</a>: {esc(row.key)}</h3>'
                             + items_html([it for it in row.items if it.level != "info"])
                             + f"<img class=fig src='{esc(png)}'>")
        parts.append("</body></html>")
        page = self.out / self.corpus / f"{self.stem}.html"
        page.parent.mkdir(parents=True, exist_ok=True)
        page.write_text("\n".join(parts))
        self.write_verdicts()
        return page

    def write_verdicts(self) -> Path:
        path = self.out / self.corpus / f"{self.stem}_verdicts.csv"
        with open(path, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(VERDICT_COLUMNS)
            for r in self.rows:
                c = I.level_counts(r.items)
                w.writerow([self.corpus, self.stem, r.n, r.sector, r.key, status_line(r)[0], c["decide"], c["look"],
                            c["info"], "", "", ""])
        return path


#: an isotope's page shows its natural element's σ_tot and σ_R in grey where the isotope is at least this share of the
#: natural element (natC on the 12C page): the natural data measure nearly the same cross section
CONTEXT_ABUNDANCE = 0.9


def context_stem(ctx: I.Context, corpus: str, stem: str) -> str | None:
    """The natural element's stem whose integral data an isotope's page shows as context (``CONTEXT_ABUNDANCE``), or
    None."""
    from ..composition import natural_abundances

    A, Z = R.stem_AZ(stem)
    nat = f"{stem.split('_')[0]}_0"
    if A == 0 or (corpus, nat) not in ctx.all_systems:
        return None
    share = {int(a): float(w) for a, _, w in natural_abundances(Z)}.get(A, 0.0)
    return nat if share >= CONTEXT_ABUNDANCE else None


def _row_links(ns) -> str:
    ns = list(ns)
    if len(ns) > 30:
        return f"{len(ns)} rows: " + ", ".join(f'<a href="#row-{n}">{n}</a>' for n in ns[:30]) + ", …"
    return ", ".join(f'<a href="#row-{n}">{n}</a>' for n in ns)


def evidence_section(build: Path, evidence: str) -> str:
    """The text of the evidence anchor ``evidence/windows.md#n-pb`` (its ``### n-pb`` section) in the build."""
    if "#" not in evidence:
        return ""
    path, anchor = evidence.split("#", 1)
    f = Path(build) / path
    if not f.exists():
        return ""
    lines = f.read_text().splitlines()
    out, on = [], False
    for line in lines:
        if line.startswith("#"):
            if on:
                break
            on = line.lstrip("#").strip() == anchor
            continue
        if on:
            out.append(line)
    return "\n".join(out).strip()


# --------------------------------------------------------------------------------------------------------------------
# the index
# --------------------------------------------------------------------------------------------------------------------

def index(ctx: I.Context, items: list[I.Item], out: Path) -> Path:
    """All systems of the build, heavy to light (elm, elm_light, elm_test; heavier targets first), with their item
    counts per level and a link to each dossier written so far."""
    out = Path(out)
    rows = []
    for corpus in I.CORPORA:
        stems = [s for c, s in ctx.all_systems if c == corpus]
        for stem in sorted(stems, key=lambda s: (-R.stem_AZ(s)[1], -R.stem_AZ(s)[0])):
            c = I.level_counts(I.of_system(items, corpus, stem))
            page = out / corpus / f"{stem}.html"
            name = esc(f"{R.stem_plain(stem)} ({stem})")
            link = f'<a href="{corpus}/{stem}.html">{name}</a>' if page.exists() else name
            rows.append(f"<tr><td>{corpus}</td><td>{link}</td>"
                        + "".join(f"<td>{c[lv_] or ''}</td>" for lv_ in I.LEVELS) + "</tr>")
    tot = I.counts(items)
    src = "".join(f"<tr><td>{esc(s)}</td>" + "".join(f"<td>{n.get(lv_, '')}</td>" for lv_ in I.LEVELS) + "</tr>"
                  for s, n in tot["by_source"].items())
    page = out / "index.html"
    page.parent.mkdir(parents=True, exist_ok=True)
    page.write_text(
        f"<!DOCTYPE html><html><head><meta charset=utf-8><title>Review index</title><style>{CSS}</style></head><body>"
        f"<h1>Review index</h1><p>Build: <code>{esc(ctx.build)}</code>. Items: <code>review_items.json</code> "
        "(levels: decide = open decision, look = worth a look, info = context). Systems heavy to light; a linked "
        "name has its dossier. The correlated systematics of the σ_tot records, their formulas and why: "
        "<a href='systematics.html'>systematics.html</a>.</p>"
        "<table><tr><th>corpus</th><th>system</th>" + "".join(f"<th>{lv(x)}</th>" for x in I.LEVELS) + "</tr>"
        + "".join(rows) + "</table><h2>Items per producer</h2><table><tr><th>producer</th>"
        + "".join(f"<th>{lv(x)}</th>" for x in I.LEVELS) + "</tr>" + src + "</table></body></html>")
    return page


# --------------------------------------------------------------------------------------------------------------------
# verdicts
# --------------------------------------------------------------------------------------------------------------------

VERDICT_COLUMNS = ("corpus", "system", "row", "sector", "data set", "status", "decide", "look", "info", "verdict",
                   "action", "note")
LOG_HEADING = "## Verdicts per data set"
LOG_TABLE_HEAD = "| corpus | system | data set | sector | verdict | action | note |"


def merge_verdicts(csvs, log: Path) -> int:
    """Merge the filled verdict CSVs into the review log's per-data-set table (the section ``LOG_HEADING``, added at
    the end if missing): one row per (corpus, system, data set, sector) with a verdict; a later row replaces an
    earlier one. Returns the number of CSV rows merged."""
    new = {}
    for p in csvs:
        with open(p, newline="") as f:
            for row in csv.DictReader(f):
                if (row.get("verdict") or "").strip():
                    key = (row["corpus"], row["system"], row["data set"], row["sector"])
                    new[key] = (row["verdict"].strip(), (row.get("action") or "").strip(),
                                (row.get("note") or "").strip())
    text = Path(log).read_text()
    start = text.find("\n" + LOG_HEADING + "\n")
    head, section, tail = text, "", ""
    if start >= 0:
        head = text[:start]
        nxt = text.find("\n## ", start + 1)
        section, tail = (text[start:nxt], text[nxt:]) if nxt >= 0 else (text[start:], "")
    old = {}
    for line in section.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if line.startswith("| ") and len(cells) == 7 and line != LOG_TABLE_HEAD:
            old[tuple(cells[:4])] = tuple(cells[4:])
    old.update(new)
    cell = lambda s: " ".join(str(s).split()).replace("|", "/")  # noqa: E731
    table = [LOG_TABLE_HEAD, "|---|---|---|---|---|---|---|"] + [
        "| " + " | ".join(cell(x) for x in (*k, *v)) + " |" for k, v in sorted(old.items())]
    section = (f"\n{LOG_HEADING}\n\nOne row per data set with a verdict, merged from the dossiers' verdict CSVs "
               "(`scripts/review.py --merge-verdicts`).\n\n" + "\n".join(table) + "\n")
    Path(log).write_text(head.rstrip("\n") + "\n" + section + tail)
    return len(new)
