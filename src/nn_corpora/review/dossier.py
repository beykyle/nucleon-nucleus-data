"""System dossiers: one notebook per corpus and system (file stem), for Kyle's review one system at a time.

``scripts/make_dossiers.py`` writes ``notebooks/review/<corpus>/<stem>.ipynb`` (unexecuted; the executed notebooks and
their HTML go to ``build/dossiers`` or ``NN_DOSSIER_OUT``, never into git). A dossier shows the final curation only
(no history of how it came to be). Each notebook calls the functions here:

1. ``inventory``: every data set of the system's corpus files with its status (use / excluded / out-of-domain),
   whether it lies in a window band, and reasons, and the data sets the build read but left out of the corpus for
   this system
   (``data/<corpus>/excluded.json``, ``common.excluded_entries``), each with the reason and decision table of its
   ``exclude`` step;
2. ``windows``: the system's rows of ``spec/windows.csv`` (W_ang, W_int, window bands, source, evidence, reason) and
   the data in a window band (``band``): angular records marked in a band, and the points of integral records inside
   their band ranges (status use; the run decides whether a band is training, check or hold-out);
3. the curated plots (``plots``): differential per observable, integral per sector with the windows drawn (W_int
   orange, the rest of W_ang yellow, window bands hatched; data in a band half-filled);
4. evaluation tables: steps after conversion, removed points, uncertainty components beyond EXFOR, composition,
   normalisation and shape components, flags and core;
5. the sigma_tot averaging plot of every sigma_tot set, the windows drawn and the averages taken per piece between
   window edges;
6. the trace of the records with a curation step (stage ``curate``).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .. import chain as C
from .. import decisions as D
from .. import windows as W
from . import band as B
from . import changes as CH
from . import common as R
from . import plots as P
from . import trace as T

#: steps that every set has (the tables list them; the evaluation table leaves them out)
ROUTINE = ("error_floor", "add_model")
#: the window table (``spec/windows.csv``)
WINDOWS = W.TABLE
MAX_TRACE_FIGURES = 40


def _pd():
    import pandas as pd

    pd.set_option("display.max_rows", 5000)
    pd.set_option("display.max_colwidth", 400)
    pd.set_option("display.width", 250)
    return pd


def _show(obj):
    try:
        from IPython.display import display

        display(obj)
    except Exception:  # noqa: BLE001
        print(obj)


def _md(text: str):
    try:
        from IPython.display import Markdown, display

        display(Markdown(text))
    except Exception:  # noqa: BLE001
        print(text)


class System:
    def __init__(self, corpus: str, stem: str, data=R.DATA, compute_kd: bool = True, windows=WINDOWS):
        self.corpus, self.stem, self.compute_kd, self.data = corpus, stem, compute_kd, Path(data)
        self.records = R.system_records(corpus, stem, data)
        self.palette = R.Palette(self.records)
        self.A, self.Z = R.stem_AZ(stem)
        self.table = W.load(windows).rows
        #: projectile ("n" / "p") -> the system's row of the window table
        self.windows = {p: self.table[(corpus, stem, p)] for p in ("n", "p") if (corpus, stem, p) in self.table}

    def rows_of(self, records, proj: str) -> list:
        """The window rows a group of records uses: the system's, and its element's ``_0`` row where a record was
        measured on a natural sample (``natural_target``)."""
        out = [self.windows[proj]] if proj in self.windows else []
        if any(r.get("natural_target") for r in records):
            nat = self.table.get((self.corpus, self.stem.split("_")[0] + "_0", proj))
            if nat is not None and nat not in out:
                out.append(nat)
        return out

    # ----------------------------------------------------------------------------------------------------------------
    def header(self):
        n = sum(len(v) for v in self.records.values())
        secs = ", ".join(f"{s} ({len(v)})" for s, v in self.records.items())
        wins = "; ".join(f"{p}: {P.window_title(r)}" for p, r in self.windows.items()) or "no window row"
        _md(f"# {self.corpus}: {R.stem_plain(self.stem)} ({self.stem})\n\n{n} records: {secs}.\n\nWindows: {wins}.\n\n"
            "Status: *use*, *excluded* (curation.status) or *out-of-domain* (elm_test); data of status use may lie in "
            "a *window band* (between a window's clear-structure edge and its outer edge). Figures read only the "
            "curated JSON; error bars are the record's y_err; open markers are sets not used, half-filled markers "
            "data in a window band; KD03 (grey) is a visual cue, drawn behind the data. Verdicts go in "
            "`docs/curation/review_log.md`.")

    # ----------------------------------------------------------------------------------------------------------------
    def inventory_table(self):
        pd = _pd()
        rows = []
        for sec, recs in self.records.items():
            for r in sorted(recs, key=lambda r: (R.set_key(r), R.energy_of(r) or 0)):
                x = np.asarray(r["data"]["x"], float)
                a, y = R.author_year(r)
                c = r.get("curation") or {}
                rows.append(dict(sector=sec, subentry=R.set_key(r), author=a, year=y,
                                 E_MeV=R.energy_of(r) if R.energy_of(r) is not None else
                                 (f"{x.min():.3g}-{x.max():.3g}" if x.size else ""),
                                 points=x.size, status=R.status(r), window_band=B.in_band(r),
                                 reasons=" | ".join(R.status_reasons(r)),
                                 core=bool(c.get("core")), flags=" | ".join(c.get("flags") or [])))
        return pd.DataFrame(rows)

    def inventory_summary(self):
        df = self.inventory_table()
        if df.empty:
            return df
        g = df.groupby(["sector", "subentry", "author", "year", "status", "window_band"], sort=False)
        out = g.agg(records=("points", "size"), points=("points", "sum"),
                    reasons=("reasons", lambda s: " | ".join(sorted({x for x in s if x}))[:600])).reset_index()
        return out

    def exclusions(self):
        """The data sets left out of the corpus for this system (``data/<corpus>/excluded.json``)."""
        return _pd().DataFrame(R.excluded_entries(self.corpus, self.stem))

    def inventory(self):
        _md("## 1. Inventory\n\nEvery data set in the system's corpus files (one row per set and status; per record "
            "below).")
        _show(self.inventory_summary())
        ex = self.exclusions()
        _md(f"**Left out of the corpus** ({len(ex)} entries of `data/{self.corpus}/excluded.json`: data sets the build "
            "read and did not write, with the stage, decision table and reason of their `exclude` step):")
        if len(ex):
            _show(ex)
        _md("Per record:")
        _show(self.inventory_table())

    # ----------------------------------------------------------------------------------------------------------------
    def window_table(self):
        """The system's rows of the window table, one per projectile."""
        rows = []
        for p, w in self.windows.items():
            rows.append(dict(projectile=p, W_ang=W.fmt(w.ang), W_int=W.fmt(w.int_), W_ang_check=W.fmt(w.ang_check),
                             W_int_check=W.fmt(w.int_check), write_from_MeV=w.write_from_MeV,
                             write_cut_MeV=w.write_from, source=w.source, evidence=w.evidence, reason=w.reason))
        return _pd().DataFrame(rows)

    def window_band(self):
        """The system's data in a window band: angular records marked in a band (the whole record), and the points of
        integral records inside their band ranges."""
        rows = []
        for sec, recs in self.records.items():
            if sec.endswith("_direct"):
                continue
            for r in recs:
                if not B.in_band(r):
                    continue
                x = np.asarray(r["data"]["x"], float)
                mark = B.angular_band(r)
                if mark:
                    what, pts = "record (angular)", x.size
                else:
                    what = "points in " + ", ".join(f"{lo:g}-{hi:g} MeV" for lo, hi in B.ranges(r))
                    pts = int(P.in_bands(x, B.ranges(r)).sum())
                rows.append(dict(sector=sec, subentry=R.set_key(r), E=R.energy_of(r), status=R.status(r), what=what,
                                 points=pts, band=B.reason(r), evidence=(mark or {}).get("evidence", "")))
        return _pd().DataFrame(rows)

    def windows_section(self):
        _md("## 2. Windows and window bands\n\nThe system's rows of `spec/windows.csv`: W_ang (energies where angular "
            "records are not used), W_int (where integral points are not used; for protons the same), the window "
            "bands (between a window's clear-structure edge and "
            "its outer edge; the data there keep status use, and the run decides whether a band is training, check or "
            "hold-out), where writing starts, and the source and evidence of the values. In the figures W_int is "
            "shaded orange, the rest of W_ang yellow, the window bands hatched, and data in a band half-filled.")
        wt = self.window_table()
        if len(wt):
            _show(wt)
        else:
            _md("No row for this system.")
        wb = self.window_band()
        _md(f"**Data in a window band** ({len(wb)} entries):")
        if len(wb):
            _show(wb)

    # ----------------------------------------------------------------------------------------------------------------
    def plots(self):
        import matplotlib.pyplot as plt

        _md("## 3. Curated data\n\nAngular records by energy slot (open markers: records not of status use; "
            "half-filled: records in a window band; each heading gives W_ang); the integral figures draw the windows.")
        groups = P.differential_groups(self.records)
        for (obs, proj), recs in sorted(groups.items()):
            rows = self.rows_of(recs, CH.projectile(proj))
            _md(f"### {proj} {P.OBS_TITLE[obs]} ({len(recs)} records); {P.w_ang_label(rows)}")
            for fig, _ in P.differential_figures(self.stem, obs, proj, recs, self.palette, self.corpus,
                                                 compute_kd=self.compute_kd, rows=rows):
                plt.show()
                plt.close(fig)
        for sec in ("neutron_total", "proton_reaction", "proton_reaction_inverse"):
            if sec in self.records:
                _md(f"### {sec} ({len(self.records[sec])} sets)")
                fig = P.integral_figure(self.stem, sec, self.records[sec], self.palette, self.corpus,
                                        compute_kd=self.compute_kd,
                                        row=self.windows.get("n" if sec == "neutron_total" else "p"))
                plt.show()
                plt.close(fig)
        others = [s for s in self.records if s.endswith("_direct")]
        if others:
            _md("The `*_direct` sectors (" + ", ".join(others) + ") hold the same sets with the TALYS compound elastic "
                "subtracted (elastic) or added (reaction); their model step is listed in section 4.")

    # ----------------------------------------------------------------------------------------------------------------
    def evaluation(self):
        pd = _pd()
        _md("## 4. Evaluation\n\n**Steps after conversion** (stages curate / evaluate / model; units, frame, ratio "
            "and the default normalisation are conversions and not listed):")
        steps, drops, comps, comp_rows, norm_rows = [], [], [], [], []
        for sec, recs in self.records.items():
            for r in recs:
                ch = C.chain_of(r)
                e = R.energy_of(r)
                base = dict(sector=sec, subentry=R.set_key(r), E=e)
                for i, s in enumerate(ch):
                    if s.stage in T.REVIEW_STAGES:
                        steps.append(dict(base, step=i, stage=s.stage, op=s.op, what=str(s), reason=s.reason[:300]))
                    if isinstance(s, (C.Drop, C.Window)) and s.removed:
                        drops.append(dict(base, step=i, stage=s.stage, op=s.op, removed=len(s.removed),
                                          what=str(s), reason=s.reason[:300]))
                    if isinstance(s, (C.ErrorAdd, C.ErrorSet, C.ErrorFloor, C.AddModel, C.Norm)) and \
                            s.stage in T.REVIEW_STAGES:
                        comps.append(dict(base, op=s.op, what=str(s), reason=s.reason[:200]))
                if r.get("composition"):
                    c = r["composition"]
                    comp_rows.append(dict(base, kind=c.get("kind"), isotopes=json.dumps(c.get("isotopes")),
                                          note=str(c.get("note", ""))[:300]))
                if r.get("normalization_components") or r.get("norm_group"):
                    for nc in r.get("normalization_components") or [{}]:
                        norm_rows.append(dict(base, norm_group=r.get("norm_group"), group=nc.get("group"),
                                              kind=nc.get("kind"), fraction=nc.get("fraction"), form=nc.get("form"),
                                              reason=str(nc.get("reason", ""))[:300],
                                              set_norm=r["data"].get("systematic_normalization_error")))
        st = pd.DataFrame(steps)
        if len(st):
            summ = st.groupby(["sector", "stage", "op", "what"], sort=False).size().reset_index(name="records")
            _md("Summary (one row per distinct step):")
            _show(summ)
            _md("Every step except the routine ELM floor and TALYS model steps:")
            _show(st[~st.op.isin(ROUTINE)])
        else:
            _md("None: no record of this system has a step after conversion.")
        _md(f"**Removed points** ({len(drops)} steps):")
        if drops:
            _show(pd.DataFrame(drops))
        _md("**Uncertainty components beyond EXFOR** (added / set / floor / model / normalisation steps; per set and "
            "step):")
        if comps:
            _show(pd.DataFrame(comps).groupby(["sector", "op", "what", "reason"], sort=False).size()
                  .reset_index(name="records"))
        if comp_rows:
            _md("**Composition** (integral sets):")
            _show(pd.DataFrame(comp_rows))
        if norm_rows:
            _md("**Normalisation and shape components** (`normalization_components`; scale = normalisation, shape = "
                "energy-dependent):")
            _show(pd.DataFrame(norm_rows))
        fl = [dict(sector=s, subentry=R.set_key(r), E=R.energy_of(r), flag=f) for s, v in self.records.items()
              for r in v for f in (r.get("curation") or {}).get("flags") or []]
        vf = [dict(sector=s, subentry=R.set_key(r), E=R.energy_of(r), flag=r["value_frame_unresolved"][:300])
              for s, v in self.records.items() for r in v if r.get("value_frame_unresolved")]
        _md(f"**Flags** ({len(fl)} curation flags, {len(vf)} value_frame_unresolved):")
        if fl or vf:
            _show(pd.DataFrame(fl + vf).drop_duplicates())
        core = [dict(sector=s, subentry=R.set_key(r), E=R.energy_of(r), core_reason=(r.get("curation") or {})
                     .get("core_reason")) for s, v in self.records.items() for r in v if (r.get("curation") or {})
                .get("core")]
        _md(f"**Core** ({len(core)} records):")
        if core:
            _show(pd.DataFrame(core).drop_duplicates(subset=["sector", "subentry"]))

    # ----------------------------------------------------------------------------------------------------------------
    def sigma_tot(self):
        import matplotlib.pyplot as plt

        recs = self.records.get("neutron_total", [])
        _md(f"## 5. σ_tot averaging, per set ({len(recs)} sets)\n\nGrey: the curated points. Shaded: W_int orange, the "
            "rest of W_ang yellow, window bands hatched, and the ranges a set itself leaves out, with reasons. Colour: "
            "averages with I(E) = max(0.05E, 5D(E)) (nn_corpora.averaging), taken per piece between the window and "
            "band edges; filled: outside W_int (used), half-filled: in a window band, open: the others; inner "
            "bar the "
            "experimental error (pre-floor y_err), outer bar with the fluctuation envelope max(law, binned + 1 sd) of "
            "the target's pooled estimate (KD03 template). " + P.AVERAGING_NOTE)
        if not recs:
            return
        P.WARNINGS.clear()
        tf = P.target_fluct(recs, compute=self.compute_kd)
        if tf.law:
            _md(f"Fluctuation law of the target: fluct² = {tf.law['a']:.3g} E^-{tf.law['b']:.2f} + "
                f"({100 * tf.law['c']:.2f} %)²; {tf.note}.")
        else:
            _md(f"Fluctuation: {tf.note or 'no smooth law (fewer than 3 populated bins)'}.")
        for r in sorted(recs, key=lambda r: R.set_key(r)):
            fig = P.sigma_tot_figure(r, self.stem, self.palette.of(r), tf, self.corpus, compute=self.compute_kd,
                                     row=self.windows.get("n"))
            plt.show()
            plt.close(fig)
        if P.WARNINGS:
            _md(f"**WARNING: these averages use I = 0.05E (no D(E), or the composition unknown)** "
                f"({len(P.WARNINGS)} times): " + "; ".join(sorted(set(P.WARNINGS))))

    # ----------------------------------------------------------------------------------------------------------------
    def trace_records(self) -> list[tuple[str, dict]]:
        """(sector, record) of the records with a curation step (stage ``curate``), the ``*_direct`` copies left out
        (the same sets with the model step)."""
        return [(sec, r) for sec, recs in self.records.items() if not sec.endswith("_direct") for r in recs
                if any(s.stage == "curate" for s in C.chain_of(r))]

    def traces(self, max_figures: int = MAX_TRACE_FIGURES):
        import matplotlib.pyplot as plt

        pd = _pd()
        recs = self.trace_records()
        _md(f"## 6. Traces of the curated records\n\n{len(recs)} records with a curation step (stage curate), "
            "traced from the canonical points (units, frame, ratio applied): the chain, then the canonical against "
            "the final points with the per-step changes" + (f"; the first {max_figures} drawn" if len(recs) >
                                                            max_figures else "") +
            f". Full traces: `python -m nn_corpora.review.trace <subentry> --corpus {self.corpus} --plot DIR`.")
        if recs:
            _show(pd.DataFrame([dict(sector=sec, subentry=R.set_key(r), E=R.energy_of(r), status=R.status(r),
                                     steps=" ; ".join(str(s) for s in C.chain_of(r) if s.stage == "curate"))
                                for sec, r in recs]))
        for sec, r in recs[:max_figures]:
            t = T.trace_record(r, "canonical", self.data / self.corpus / sec / f"{self.stem}.json")
            print("\n".join(t.text()))
            fig = T.figure(t)
            plt.show()
            plt.close(fig)

    # ----------------------------------------------------------------------------------------------------------------
    def odd_a(self):
        from . import odd_a as O

        rs = O.system_rows(self.corpus, self.stem, self.data)
        _md("## 7. Odd-A composition\n\nThe odd-A isotopes (target spin > 0) of the natural and composite samples, "
            f"from the calibration's weights (isotopes below {D.CALIBRATION_MIN_FRACTION:.0%} left out); rows of "
            f"{O.LOOK_AT:.0%} or more are marked 'look at'. The full list: `scripts/odd_a_review.py`.\n\n"
            + ("\n".join(O.table(rs)) + "\n\n" + "\n".join(f"- **{s}**: {O.SENSITIVITY.get(s, 'not assessed')}"
                                                         for s in sorted({r.sector for r in rs}))
               if rs else "No record of this system was measured on a natural or composite sample."))


# --------------------------------------------------------------------------------------------------------------------
# notebooks
# --------------------------------------------------------------------------------------------------------------------

def notebook(corpus: str, stem: str):
    """The unexecuted dossier notebook of one system (nbformat v4)."""
    import nbformat

    nb = nbformat.v4.new_notebook()
    code = nbformat.v4.new_code_cell
    nb.cells = [
        nbformat.v4.new_markdown_cell(f"Dossier of `{corpus}` / `{stem}`, generated by `scripts/make_dossiers.py`; "
                                      "run it in the review environment (`scripts/review_env.sh`)."),
        code("%matplotlib inline\nimport matplotlib\nmatplotlib.rcParams['figure.dpi'] = 80\n"
             "from nn_corpora.review.dossier import System\n"
             f"S = System({corpus!r}, {stem!r})\nS.header()"),
        code("S.inventory()"),
        code("S.windows_section()"),
        code("S.plots()"),
        code("S.evaluation()"),
        code("S.sigma_tot()"),
        code("S.traces()"),
        code("S.odd_a()"),
    ]
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    return nb


def overview_notebook(corpus: str):
    import nbformat

    nb = nbformat.v4.new_notebook()
    nb.cells = [
        nbformat.v4.new_markdown_cell(f"# {corpus}: sector overviews\n\nEvery target of each integral sector, one "
                                      "panel each (grey: KD03; open markers: excluded / out of domain)."),
        nbformat.v4.new_code_cell(
            "%matplotlib inline\nimport matplotlib.pyplot as plt\n"
            "from nn_corpora.review import common as R, plots as P\n"
            f"corpus = {corpus!r}\n"
            "for sec in ('neutron_total', 'proton_reaction', 'proton_reaction_inverse'):\n"
            "    by = {s: R.system_records(corpus, s).get(sec, []) for s in R.targets(corpus)}\n"
            "    by = {s: v for s, v in by.items() if v}\n"
            "    if by:\n"
            "        fig = P.sector_overview(corpus, sec, by)\n"
            "        plt.show(); plt.close(fig)"),
    ]
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    return nb
