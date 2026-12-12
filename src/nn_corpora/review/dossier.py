"""System dossiers: one notebook per corpus and system (file stem), for Kyle's review one system at a time.

``scripts/make_dossiers.py`` writes ``notebooks/review/<corpus>/<stem>.ipynb`` (unexecuted; the executed notebooks and
their HTML go to scratch, never into git). Each notebook calls the functions here:

1. ``inventory``: every data set of the system's corpus files with its status (use / excluded / out-of-domain) and
   reasons, and the record-level exclusions the build logs record (``docs/elm_integral/*_log.json``) and, for the
   angular sectors, the code tables of whole-entry / subentry exclusions that name one of the system's EXFOR entries;
2. the curated plots (``plots``): differential per observable, integral per sector;
3. evaluation tables: steps after conversion, removed points, uncertainty components beyond EXFOR, composition,
   normalisation and shape components, flags and core;
4. the sigma_tot averaging plot of every sigma_tot set;
5. the trace summary of the changed records (figures for those whose values or points changed beyond the ELM floor /
   TALYS model step).
"""
from __future__ import annotations

import json
from functools import lru_cache

import numpy as np

from .. import chain as C
from . import common as R
from . import plots as P
from . import trace as T

LOG_SECTORS = {"elm": ("neutron_total", "proton_reaction"), "elm_light": ("neutron_total", "proton_reaction"),
               "elm_test": ("elm_test_neutron_total", "proton_reaction_inverse")}
#: steps that the trace figures skip (every set has them; the tables list them)
ROUTINE = ("error_floor", "add_model")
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
    def __init__(self, corpus: str, stem: str, data=R.DATA, compute_kd: bool = True):
        self.corpus, self.stem, self.compute_kd = corpus, stem, compute_kd
        self.records = R.system_records(corpus, stem, data)
        self.palette = R.Palette(self.records)
        self.A, self.Z = R.stem_AZ(stem)

    # ----------------------------------------------------------------------------------------------------------------
    def header(self):
        n = sum(len(v) for v in self.records.values())
        secs = ", ".join(f"{s} ({len(v)})" for s, v in self.records.items())
        _md(f"# {self.corpus}: {R.stem_plain(self.stem)} ({self.stem})\n\n{n} records: {secs}.\n\n"
            "Status: *use*, *excluded* (curation.status) or *out-of-domain* (elm_test). Figures read only the curated "
            "JSON; error bars are the record's y_err; open markers are excluded or out-of-domain sets; KD03 (grey) is "
            "a visual cue, drawn behind the data. Verdicts go in `docs/curation/review_log.md`.")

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
                                 points=x.size, status=R.status(r), reasons=" | ".join(R.status_reasons(r)),
                                 core=bool(c.get("core")), flags=" | ".join(c.get("flags") or [])))
        return pd.DataFrame(rows)

    def inventory_summary(self):
        df = self.inventory_table()
        if df.empty:
            return df
        g = df.groupby(["sector", "subentry", "author", "year", "status"], sort=False)
        out = g.agg(records=("points", "size"), points=("points", "sum"),
                    reasons=("reasons", lambda s: " | ".join(sorted({x for x in s if x}))[:600])).reset_index()
        return out

    def log_exclusions(self):
        """Record-level exclusions in the build logs (integral sectors) naming this system."""
        pd = _pd()
        rows = []
        subs = {R.set_key(r).split("#")[0] for v in self.records.values() for r in v}
        for name in LOG_SECTORS.get(self.corpus, ()):
            p = R.REPO / "docs" / "elm_integral" / f"{name}_log.json"
            if not p.exists():
                continue
            log = json.loads(p.read_text())
            for kind, items in log.items():
                for it in items:
                    if isinstance(it, list):
                        if len(it) >= 2 and it[1] == self.stem:
                            rows.append(dict(log=name, kind=kind, subentry=it[0], reason=" ".join(map(str, it[2:]))))
                    else:
                        s = str(it)
                        if f"({self.stem})" in s or (kind == "repaired" and s.split(":")[0] in subs):
                            rows.append(dict(log=name, kind=kind, subentry=s.split(" ")[0].rstrip(":"), reason=s))
        return pd.DataFrame(rows)

    def code_exclusions(self):
        """Angular whole-entry / subentry / record exclusions in the code tables whose key names one of this system's
        EXFOR entries (the angular build writes no log; an excluded entry with no record here is not found this way)."""
        pd = _pd()
        entries = {R.set_key(r)[:5] for v in self.records.values() for r in v}
        rows = []
        for mod, name, key, why in _code_tables(self.corpus):
            k = key if isinstance(key, str) else str(key[0]) if isinstance(key, tuple) else str(key)
            if isinstance(key, tuple) and key and isinstance(key[0], tuple):   # ((A, Z), entry)
                if tuple(key[0]) != (self.A, self.Z):
                    continue
                k = str(key[1])
            if k[:5] in entries:
                rows.append(dict(table=f"{mod}.{name}", key=str(key), reason=str(why)[:400]))
        return pd.DataFrame(rows)

    def inventory(self):
        _md("## 1. Inventory\n\nEvery data set in the system's corpus files (one row per set and status; per record "
            "below).")
        _show(self.inventory_summary())
        le = self.log_exclusions()
        _md(f"**Build-log entries for this system** ({len(le)}; screened / excluded / dropped sets are not written; "
            "repaired and flagged ones are):")
        if len(le):
            _show(le)
        ce = self.code_exclusions()
        if len(ce):
            _md(f"**Code-table exclusions naming this system's EXFOR entries** ({len(ce)}):")
            _show(ce)
        _md("Per record:")
        _show(self.inventory_table())

    # ----------------------------------------------------------------------------------------------------------------
    def plots(self):
        import matplotlib.pyplot as plt

        _md("## 2. Curated data")
        groups = P.differential_groups(self.records)
        for (obs, proj), recs in sorted(groups.items()):
            _md(f"### {proj} {P.OBS_TITLE[obs]} ({len(recs)} records)")
            for fig, _ in P.differential_figures(self.stem, obs, proj, recs, self.palette, self.corpus,
                                                 compute_kd=self.compute_kd):
                plt.show()
                plt.close(fig)
        for sec in ("neutron_total", "proton_reaction", "proton_reaction_inverse"):
            if sec in self.records:
                _md(f"### {sec} ({len(self.records[sec])} sets)")
                fig = P.integral_figure(self.stem, sec, self.records[sec], self.palette, self.corpus,
                                        compute_kd=self.compute_kd)
                plt.show()
                plt.close(fig)
        others = [s for s in self.records if s.endswith("_direct")]
        if others:
            _md("The `*_direct` sectors (" + ", ".join(others) + ") hold the same sets with the TALYS compound elastic "
                "subtracted (elastic) or added (reaction); their model step is listed in section 3.")

    # ----------------------------------------------------------------------------------------------------------------
    def evaluation(self):
        pd = _pd()
        _md("## 3. Evaluation\n\n**Steps after conversion** (stages curate / evaluate / model; units, frame, ratio "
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
                                          rule=getattr(s, "rule", "") or str(s), reason=s.reason[:300]))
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
        _md(f"## 4. σ_tot averaging, per set ({len(recs)} sets)\n\nGrey: the curated points. Shaded: the ranges kept out "
            "of default use, with reasons. Colour: averages with I(E) = max(0.05E, 5D(E)) (nn_corpora.averaging; "
            "Lorentzian weights truncated at 3I, energy-interval weighted, edge-trimmed) over the default-use range, "
            "inner bar the experimental error (pre-floor y_err), outer bar with the fluctuation envelope max(law, "
            "binned + 1 sd) of the target's pooled estimate (KD03 template).")
        if not recs:
            return
        tf = P.target_fluct(recs, compute=self.compute_kd)
        if tf.law:
            _md(f"Fluctuation law of the target: fluct² = {tf.law['a']:.3g} E^-{tf.law['b']:.2f} + "
                f"({100 * tf.law['c']:.2f} %)²; {tf.note}.")
        else:
            _md(f"Fluctuation: {tf.note or 'no smooth law (fewer than 3 populated bins)'}.")
        for r in sorted(recs, key=lambda r: R.set_key(r)):
            fig = P.sigma_tot_figure(r, self.stem, self.palette.of(r), tf, self.corpus, compute=self.compute_kd)
            plt.show()
            plt.close(fig)

    # ----------------------------------------------------------------------------------------------------------------
    def traces(self, max_figures: int = MAX_TRACE_FIGURES):
        import matplotlib.pyplot as plt

        pd = _pd()
        _md("## 5. Trace summary\n\nRecords with a step after conversion, traced from the canonical points (units, "
            "frame, ratio applied). Figures for the records whose points were removed or whose values / uncertainties "
            "changed by a step other than the ELM floor and the TALYS model step (every set has those; see the table). "
            f"Full traces: `python -m nn_corpora.review.trace <subentry> --corpus {self.corpus} --plot DIR`.")
        rows, fig_recs = [], []
        for sec, recs in self.records.items():
            for r in recs:
                ch = C.chain_of(r)
                shown = T._shown(ch, "canonical")
                if not shown:
                    continue
                ops = [ch[i].op for i in shown]
                rows.append(dict(sector=sec, subentry=R.set_key(r), E=R.energy_of(r),
                                 steps=" ; ".join(str(ch[i]) for i in shown)))
                if not sec.endswith("_direct") and any(o not in ROUTINE for o in ops):
                    fig_recs.append((sec, r))
        _md(f"{len(rows)} changed records ({sum(len(v) for v in self.records.values()) - len(rows)} unchanged):")
        if rows:
            _show(pd.DataFrame(rows))
        _md(f"{len(fig_recs)} records with non-routine steps" + (
            f"; the first {max_figures} drawn" if len(fig_recs) > max_figures else "") + ":")
        for sec, r in fig_recs[:max_figures]:
            t = T.trace_record(r, "canonical", R.DATA / self.corpus / sec / f"{self.stem}.json")
            print("\n".join(t.text()))
            fig = T.figure(t)
            plt.show()
            plt.close(fig)


@lru_cache(None)
def _tables(corpus: str):
    from .. import decisions, elm, elm_evaluation, elm_light

    mods = [("elm", elm, ("EXCLUDED_NN", "EXCLUDED_PP_ABSOLUTE", "EXCLUDED_PP_RUTHERFORD", "EXCLUDED_PN",
                          "SUBENTRY_DROPS")),
            ("elm_evaluation", elm_evaluation, ("EXCLUDED_SUBENTRIES", "EXCLUDED_RECORDS")),
            ("decisions", decisions, ("EXFOR_ERRORS",))]
    if corpus == "elm_light":
        mods.append(("elm_light", elm_light, ("EXCLUDED_AY", "EXCLUDED_PN_BY_TARGET", "MANUAL_DROPS",
                                              "MANUAL_RECORD_DROPS", "READER_ONLY_DROPS", "LAB_FRAME_EXCLUDED")))
    out = []
    for mname, mod, names in mods:
        for n in names:
            t = getattr(mod, n, None)
            if isinstance(t, dict):
                out += [(mname, n, k, v) for k, v in t.items()]
            elif isinstance(t, (set, frozenset, list, tuple)):
                out += [(mname, n, k, "") for k in t]
    return tuple(out)


def _code_tables(corpus):
    return _tables(corpus)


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
        code("S.plots()"),
        code("S.evaluation()"),
        code("S.sigma_tot()"),
        code("S.traces()"),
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
