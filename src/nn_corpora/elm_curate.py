"""Curation of the ELM corpus.

The ELM corpus is a query rather than a table: every EXFOR data set for elastic
nucleon scattering, or (p,n) to the isobaric analog state, on a set of near-spherical
targets within an energy window. The decisions that turn that query into a corpus are
in :mod:`nn_corpora.elm`; this module applies them.

Output follows the same conventions as the other corpora, which means one departure
from the ELM notebooks: proton elastic data are stored as a ratio to Rutherford
throughout, so data sets EXFOR reports as absolute cross sections are divided by the
Rutherford cross section rather than kept in b/sr.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np

from exfor_tools import curate as exfor_curate
from exfor_tools.reaction import Reaction

from . import (author_errors, decisions, elm, errors, exclusions, flags, inelastic, munge, retrieve, serialize, spec,
               x4text)
from .chain import Chain, Combine, ErrorSet, Scale, apply_to_measurement, measurement_points, stamp


@dataclass
class ElmSectorResult:
    sector: str
    #: the corpus written (spec.ELM_CORPORA): where the data sets left out are recorded (nn_corpora.exclusions)
    corpus: str = "elm"
    data: dict = field(default_factory=dict)
    records: list[serialize.Record] = field(default_factory=list)
    excluded: list[str] = field(default_factory=list)
    repaired: list[str] = field(default_factory=list)
    dropped: list[str] = field(default_factory=list)
    #: EXFOR entry -> BibTeX entry, for the sector's bibliography
    bibtex: dict = field(default_factory=dict)

    @property
    def n_points(self) -> int:
        return sum(len(r.payload["data"]["x"]) for r in self.records)

    def read_sets(self, data: dict, projectile: str | None = None) -> int:
        """Count the data sets of a query as read (each measurement of a parsed entry, each entry that failed to
        parse as one) and record the entries exfor_tools could not parse at all; call once per query, after the
        read-stage repairs. Returns the count."""
        n = 0
        for target, multi in data.items():
            for quantity, entries in multi.data.items():
                n += sum(len(e.measurements) for e in entries.entries.values()) + len(entries.failed_parses)
            for entry_id, why in sorted(getattr(multi, "unparseable", {}).items()):
                exclusions.entry_level(self.corpus, self.sector, entry_id, f"exfor_tools cannot parse the entry ({why})",
                                       stage="read", target=target, projectile=projectile, read=True)
        exclusions.count(self.corpus, self.sector, read=n)
        return n

    def exclude(self, m, reason: str, *, target=None, projectile=None, **kw) -> None:
        """Record a measurement left out (``exclusions.exclude_measurement``)."""
        exclusions.exclude_measurement(self.corpus, self.sector, m, reason, target=target, projectile=projectile,
                                       **kw)

    def summary(self) -> str:
        lines = [
            f"{self.corpus}/{self.sector}",
            f"  targets                {len(self.data)}",
            f"  measurements           {len(self.records)}",
            f"  data points            {self.n_points}",
        ]
        for label, items in (("excluded", self.excluded), ("repaired", self.repaired),
                             ("dropped", self.dropped)):
            if items:
                lines.append(f"  {label}")
                lines.extend(f"    {i}" for i in items)
        if UNPARSEABLE_ENTRIES:
            lines.append("  left out of the query: exfor_tools cannot parse")
            lines.extend(f"    {k}: {v}" for k, v in sorted(UNPARSEABLE_ENTRIES.items()))
        return "\n".join(lines)


def query_elastic(projectile: tuple[int, int], quantities: tuple[str, ...],
                  targets, einc_range, min_num_pts: int, vocal: bool = False, split_quantities: bool = False) -> dict:
    """Query EXFOR for elastic scattering on every ELM target. ``split_quantities``: one exfor_tools query per
    quantity, merged, so that exfor_tools removes no absolute cross section duplicated by a ratio to Rutherford; the
    caller then applies ``drop_duplicate_records``."""
    settings = {
        "Einc_range": list(einc_range),
        # EXFOR writes some elastic data as scattering (SCT) against an excitation
        # column, so the elastic channel must be selected by excitation energy, not by
        # the reaction code alone. Where that column only bounds the excitation there is
        # nothing for the filter to select on; those data sets are kept, and flagged
        # with their bound by _flag_summed_scattering.
        "elastic_only": True,
        "filter_kwargs": {"min_num_pts": min_num_pts, "allow_cos": True,
                          "filter_lab_angle": False},
    }
    out = {}
    for target in targets:
        reaction = Reaction(target=target, projectile=projectile, process="el")
        parts = [_query_screened(reaction, [q], settings, vocal) for q in quantities] if split_quantities else [
            _query_screened(reaction, list(quantities), settings, vocal)]
        out[target] = parts[0]
        for p in parts[1:]:
            out[target].data.update(p.data)
            out[target].unparseable.update(p.unparseable)
        out[target].quantities = list(quantities)
    return out


#: entry -> error: entries exfor_tools cannot parse at all (its query raises for the whole reaction). With the fixed
#: x4i3 index (Kyle's fork, item K) entries that x4i3 used to reject reach exfor_tools; one that still fails there is
#: left out of the query (exfor_tools' ``disclude``) and listed here, instead of failing the sector
UNPARSEABLE_ENTRIES: dict[str, str] = {}


def _query_screened(reaction, quantities, settings, vocal):
    """MultiQuantityReactionData, retried without any entry whose parse raises (recorded in UNPARSEABLE_ENTRIES)."""
    import re

    disclude = set(settings.get("disclude", ()))
    found: dict[str, str] = {}
    while True:
        try:
            out = exfor_curate.MultiQuantityReactionData(reaction, quantities=quantities,
                                                         settings={**settings, "disclude": sorted(disclude)},
                                                         vocal=vocal)
            for entries in out.data.values():  # ExforEntry (reattempt_parse) does not take disclude
                entries.settings.pop("disclude", None)
                for entry in (*entries.entries.values(), *entries.failed_parses.values()):
                    stamp(entry, entries.settings, evaluated=True)
            out.settings = dict(settings)
            out.unparseable = found  # entries this query left out (ElmSectorResult.read_sets records them)
            return out
        except Exception as e:  # noqa: BLE001 - exfor_tools re-raises "Error while parsing Entry: <entry>"
            m = re.search(r"Error while parsing Entry: (\w+)", str(e))
            if m is None or m.group(1) in disclude:
                raise
            disclude.add(m.group(1))
            UNPARSEABLE_ENTRIES[m.group(1)] = found[m.group(1)] = f"{type(e.__cause__ or e).__name__}: {e.__cause__ or e}"


def query_pn(targets, einc_range, ias_window: float, vocal: bool = False, ex_ias: dict | None = None) -> dict:
    """Query EXFOR for (p,n) scattering to the isobaric analog state.

    The analog state is selected by a window on the residual excitation energy rather
    than by ``elastic_only``. Entries that report the excitation energy some other way
    -- via a Q value, a level number, an analog-state number -- fall outside the window
    and are re-added by hand in the notebook. ``ex_ias``: {(A, Z): Ex MeV}, default spec.ELM_EX_IAS.
    """
    data = {}
    for (A, Z) in targets:
        ex = (spec.ELM_EX_IAS if ex_ias is None else ex_ias)[(A, Z)]
        settings = {
            "Einc_range": list(einc_range),
            "Ex_range": [ex - ias_window, ex + ias_window],
            # analog-state angular distributions are sparse, so no minimum point count
            "filter_kwargs": {"min_num_pts": 1, "allow_cos": True,
                              "filter_lab_angle": False},
        }
        data[(A, Z)] = _query_screened(
            Reaction(target=(A, Z), projectile=(1, 1), product=(1, 0), residual=(A, Z + 1)),
            ["dXS/dA"], settings, vocal)
    return data


def readd_entry(data: dict, target: tuple[int, int], entry_id: str, result: ElmSectorResult,
                *, einc_range, ex_range=None, parsing_kwargs=None, reason: str = "") -> None:
    """Re-add an entry the excitation-energy window rejected, on explicit grounds.

    Some entries report the analog state differently from modern compilations, or do not
    report an excitation energy at all, and so fall outside the window even though the
    data are the analog-state transition.
    """
    from exfor_tools import ExforEntry

    A, Z = target
    reaction = Reaction(target=target, projectile=(1, 1), product=(1, 0), residual=(A, Z + 1))
    kwargs = {"Einc_range": list(einc_range)}
    if ex_range is not None:
        kwargs["Ex_range"] = list(ex_range)
    kwargs.update(parsing_kwargs=parsing_kwargs or {},
                  filter_kwargs={"min_num_pts": 1, "allow_cos": True, "filter_lab_angle": False})
    entry = ExforEntry(entry=entry_id, reaction=reaction, quantity="dXS/dA", **kwargs)
    stamp(entry, kwargs, evaluated=True)
    if not entry.measurements:
        result.dropped.append(f"{entry_id}: re-add produced no measurements")
        exclusions.entry_level(result.corpus, result.sector, entry_id, "re-added by hand, but no measurement within "
                               "the energy and excitation windows", stage="read", target=target, projectile="proton",
                               quantity="dXS/dA", read=True)
        return
    data[target].data["dXS/dA"].entries[entry_id] = entry
    result.repaired.append(f"{entry_id} re-added for {A}/{Z}: {reason}")


def repair_failed_parses(data: dict, quantities: tuple[str, ...], result: ElmSectorResult) -> None:
    """Re-parse entries that failed, naming the uncertainty columns explicitly.

    The recipes come from reading each entry's EXFOR ERR-ANALYS text, as recorded in
    the ELM notebooks.
    """
    for target, multi in data.items():
        for quantity in quantities:
            entries = multi.data[quantity]
            for entry_id in list(entries.failed_parses):
                recipe = elm.PARSE_RECIPES.get(entry_id)
                if recipe is None:
                    continue
                if reparse(entries, entry_id, recipe.parsing_kwargs):
                    result.repaired.append(f"{quantity} {entry_id} via {recipe.statistical}")


def reparse(entries, entry_id: str, parsing_kwargs: dict) -> bool:
    """``ReactionEntries.reattempt_parse`` of a failed entry with other parsing settings; whether it now parses (its
    data sets then start their chains with the new settings)."""
    entries.reattempt_parse(entry_id, parsing_kwargs)
    if entry_id not in entries.entries:
        return False
    stamp(entries.entries[entry_id], {**entries.settings, "parsing_kwargs": parsing_kwargs}, evaluated=True)
    return True


def exclude_entries(data: dict, quantity: str, excluded: dict[str, str], result: ElmSectorResult,
                    register: str = "", projectile: str | None = None) -> None:
    """Remove the entries ``excluded`` names (entry -> reason), recording each data set left out (``register``: the
    decision table the reasons come from), except the set that takes its uncertainties from another
    (``elm.UNCERTAINTY_TRANSPLANT``, applied before the exclusions: ``transplant_uncertainties``)."""
    for target, multi in data.items():
        entries = multi.data[quantity]
        for entry_id, reason in excluded.items():
            if _transplanted(target, quantity, entry_id):  # kept: its uncertainties come from the other set
                continue
            if entry_id in entries.entries:
                for m in entries.entries[entry_id].measurements:
                    result.exclude(m, reason, target=target, projectile=projectile, register=register, key=entry_id)
            elif entry_id in entries.failed_parses:
                exclusions.entry_level(result.corpus, result.sector, entry_id, reason, target=target,
                                       projectile=projectile, quantity=quantity, register=register, key=entry_id)
            for store in (entries.entries, entries.failed_parses):
                if entry_id in store:
                    del store[entry_id]
                    result.excluded.append(f"{quantity} {entry_id}: {reason}")


#: the angular cross-section quantities the duplicate rules compare (either kind may be the copy of the other)
XS_QUANTITIES = ("dXS/dA", "dXS/dRuth")


def _quantity(p: dict) -> str:
    """The EXFOR quantity a record was read as (its Read step), "" if it does not start with one."""
    first = (p.get("chain") or [{}])[0]
    return (first.get("args") or {}).get("quantity", "") if first.get("op") == "read" else ""


@lru_cache(maxsize=None)
def error_kind(sub: str, quantity: str) -> str:
    """"digitised" where a subentry's EXFOR data set has a reader (digitising) error column
    (``author_errors.classify``: ERR-DIG, or a column ERR-ANALYS calls the data-point reader uncertainty): read off a
    figure, whatever author error bars were read with it; "table" where it has author error columns and no reader
    column; "" otherwise, or where the data set is not found or not unique."""
    try:
        ds = author_errors._data_set(sub, quantity, ())
    except ValueError:
        return ""
    if ds is None:
        return ""
    reader, author, _ = author_errors.classify(sub, ds)
    return "digitised" if reader else "table" if author else ""


def drop_duplicate_records(result: ElmSectorResult) -> None:
    """The duplicate data sets of one EXFOR entry (same reaction, target and incident energy) among the records a
    sector writes, after ``finalize``, so a set is dropped only for a twin that is itself written. Queries made with
    ``split_quantities``, so that exfor_tools removes none itself:

    - a digitised copy: a record read off a figure (reader error columns, ``error_kind``), where the entry tabulates a
      record with author errors and no reader column at the same energy (either quantity), is dropped: the table is
      used;
    - an absolute cross section (dXS/dA) at an energy where the entry also gives the ratio to Rutherford (dXS/dRuth)
      is dropped: the ratio is used (exfor_tools' rule, ``curate.remove_duplicates``, by exact energy);
    - a digitised record whose values are a table of another entry (``_digitised_copies_across_entries``)."""
    groups: dict[tuple, list] = {}
    for r in result.records:
        p = r.payload
        if p.get("energy") is not None and _quantity(p) in XS_QUANTITIES:
            groups.setdefault((p["EXFORAccessionNumber"][:5], p.get("target"), p.get("projectile")), []).append(r)
    gone: dict[int, str] = {}
    for rs in groups.values():
        if len(rs) < 2:
            continue
        kind = {id(r): error_kind(r.payload["EXFORAccessionNumber"][:8], _quantity(r.payload)) for r in rs}
        tables = [r for r in rs if kind[id(r)] == "table"]
        t_e = np.array([float(r.payload["energy"]) for r in tables])
        for r in rs:
            if kind[id(r)] == "digitised" and tables:
                twin = np.flatnonzero(np.isclose(t_e, float(r.payload["energy"]), rtol=2e-3))
                if twin.size:
                    gone[id(r)] = (f"digitised copy of the tabulated {tables[twin[0]].payload['EXFORAccessionNumber']}"
                                   " (same experiment, target and energy); the table is used")
        ratio = {float(r.payload["energy"]): r for r in rs
                 if _quantity(r.payload) == "dXS/dRuth" and id(r) not in gone}
        for r in rs:
            E = float(r.payload["energy"])
            if _quantity(r.payload) == "dXS/dA" and id(r) not in gone and E in ratio:
                gone[id(r)] = (f"absolute cross section also given as the ratio to Rutherford in the same entry "
                               f"({ratio[E].payload['EXFORAccessionNumber']}); the ratio is used")
    _digitised_copies_across_entries(result.records, gone)
    keep = []
    for r in result.records:
        why = gone.get(id(r))
        if why is None:
            keep.append(r)
            continue
        p = r.payload
        result.dropped.append(f"{p['EXFORAccessionNumber']} at {float(p['energy']):g} MeV: {why}")
        exclusions.exclude_payload(result.corpus, result.sector, p, why, register="elm_curate.drop_duplicate_records",
                                   key=p["EXFORAccessionNumber"][:8])
    result.records = keep


#: a digitised record and a table of another entry are one measurement when the table has a point within this angle
#: (deg) of at least COPY_MIN_SHARED of the digitised points, and their values agree there to COPY_MAX_DEV (median)
COPY_ANGLE_TOL, COPY_MIN_SHARED, COPY_MAX_DEV = 0.5, 0.7, 0.03


def _digitised_copies_across_entries(records, gone: dict) -> None:
    """A digitised record (``error_kind``) whose data are a table of another EXFOR entry (same target, projectile and
    energy; the values agree point by point, ``COPY_*``): the table is used."""
    tables: dict[tuple, list] = {}
    for r in records:
        p = r.payload
        if id(r) not in gone and p.get("energy") is not None and _quantity(p) in XS_QUANTITIES \
                and error_kind(p["EXFORAccessionNumber"][:8], _quantity(p)) == "table":
            tables.setdefault((p.get("target"), p.get("projectile")), []).append(r)
    for r in records:
        p = r.payload
        if id(r) in gone or p.get("energy") is None or _quantity(p) not in XS_QUANTITIES \
                or error_kind(p["EXFORAccessionNumber"][:8], _quantity(p)) != "digitised":
            continue
        x, y = np.asarray(p["data"]["x"], float), np.asarray(p["data"]["y"], float)
        for t in tables.get((p.get("target"), p.get("projectile")), []):
            q = t.payload
            if q["EXFORAccessionNumber"][:5] == p["EXFORAccessionNumber"][:5] or q.get("y_units") != p.get("y_units") \
                    or not np.isclose(float(q["energy"]), float(p["energy"]), rtol=2e-3):
                continue
            tx, ty = np.asarray(q["data"]["x"], float), np.asarray(q["data"]["y"], float)
            j = np.abs(x[:, None] - tx[None, :]).argmin(axis=1)
            near = np.abs(tx[j] - x) <= COPY_ANGLE_TOL
            if near.mean() >= COPY_MIN_SHARED and np.median(np.abs(y[near] / ty[j][near] - 1)) <= COPY_MAX_DEV:
                gone[id(r)] = (f"digitised copy of the tabulated {q['EXFORAccessionNumber']} (another EXFOR entry: same "
                               f"target and energy, the values agree point by point); the table is used")
                break


def drop_subentries(data: dict, quantity: str, drops: dict[str, str], result: ElmSectorResult,
                    register: str = "", projectile: str | None = None) -> None:
    """Remove the measurements of the subentries in ``drops`` (subentry -> reason). An entry that failed only because
    of dropped subentries is returned to the parsed entries with its other measurements (exfor_tools files a whole entry
    as failed when one subentry fails)."""
    for target, multi in data.items():
        entries = multi.data[quantity]
        for entry_id in list(entries.failed_parses):
            ent = entries.failed_parses[entry_id]
            failed = set(getattr(ent, "failed_parses_by_subentry", {}) or {})
            if failed and failed <= set(drops) and getattr(ent, "measurements", None):
                # counted as one data set when read: now its measurements and its failed subentries
                exclusions.count(result.corpus, result.sector, read=len(ent.measurements) + len(failed) - 1)
                for sub in sorted(failed):
                    result.excluded.append(f"{quantity} {sub} ({target}): {drops[sub]} (did not parse)")
                    exclusions.exclude(result.corpus, result.sector, f"{drops[sub]} (did not parse)",
                                       register=register, key=sub, subentry=sub, entry=sub[:5],
                                       target=exclusions._target_label(target), projectile=projectile,
                                       quantity=quantity)
                ent.failed_parses_by_subentry = {}
                ent.failed_parses = {}
                entries.entries[entry_id] = ent
                del entries.failed_parses[entry_id]
        for entry_id, ent in list(entries.entries.items()):
            keep = [m for m in ent.measurements if m.subentry not in drops]
            for m in ent.measurements:
                if m.subentry in drops:
                    result.excluded.append(f"{quantity} {m.subentry} ({target}): {drops[m.subentry]}")
                    result.exclude(m, drops[m.subentry], target=target, projectile=projectile, register=register,
                                   key=m.subentry)
            ent.measurements = keep
            if not keep:
                del entries.entries[entry_id]


def apply_repairs(data: dict, result: ElmSectorResult) -> None:
    """Repair the data the ELM notebooks found wrong in EXFOR, as chain steps: points mistranscribed
    (``elm.POINT_FIXES``) and uncertainties EXFOR omits, from the publications (``elm.UNCERTAINTY_PATCHES``). ``data``
    is one projectile's {target: MultiQuantityReactionData}; a repair whose entry is not in it is skipped."""
    for fix in elm.POINT_FIXES:
        multi = data.get(fix.target)
        if multi is None or fix.quantity not in multi.data:
            continue
        entry = multi.data[fix.quantity].entries.get(fix.entry)
        if entry is None or len(entry.measurements) <= fix.measurement_index:
            continue
        measurement = entry.measurements[fix.measurement_index]
        apply_to_measurement(measurement, Scale(factor=fix.factor, idx=[fix.point_index],
                                                errors=fix.scale_uncertainty, reason=fix.note))
        munge.note(measurement, fix.note)
        result.repaired.append(f"{fix.entry} {fix.note}")

    for patch in elm.UNCERTAINTY_PATCHES:
        for multi in data.values():
            if patch.quantity not in multi.data:
                continue
            entry = multi.data[patch.quantity].entries.get(patch.entry)
            if entry is None:
                continue
            # index within the patched subentry, not within the entry: one entry can
            # carry several targets, and the patch belongs to exactly one of them
            matching = [m for m in entry.measurements if m.subentry == patch.subentry]
            if len(matching) <= patch.measurement_index:
                continue
            measurement = matching[patch.measurement_index]
            if patch.point_index is None:
                idx = np.flatnonzero(measurement.statistical_err <= 0)
                if not idx.size:
                    continue
            else:
                idx = np.array([patch.point_index])
            apply_to_measurement(measurement, ErrorSet(idx=idx.tolist(), values=patch.value, reason=patch.note,
                                                       before=measurement.statistical_err[idx].tolist()))
            munge.note(measurement, patch.note)
            result.repaired.append(f"{patch.subentry}: {patch.note}")


def _transplanted(target, quantity: str, entry_id: str) -> bool:
    t = elm.UNCERTAINTY_TRANSPLANT
    return (tuple(target), quantity, entry_id) == (tuple(t["target"]), t["quantity"], t["into"])


def transplant_uncertainties(data: dict, result: ElmSectorResult) -> None:
    """The 144Sm 65 MeV set that takes its uncertainties from the other (``elm.UNCERTAINTY_TRANSPLANT``): run before
    the entry exclusions, which keep it (``exclude_entries``)."""
    t = elm.UNCERTAINTY_TRANSPLANT
    multi = data.get(t["target"])
    if multi is None or t["quantity"] not in multi.data:
        return
    entries = multi.data[t["quantity"]].entries
    into, source = entries.get(t["into"]), entries.get(t["from"])
    if into is None or source is None:
        return
    m, err = into.measurements[0], source.measurements[0].statistical_err
    for other in source.measurements:
        result.exclude(other, f"the same data as {t['into']} at another normalisation: its uncertainties are taken "
                       f"into {t['into']}, which is kept", target=t["target"], register="elm.UNCERTAINTY_TRANSPLANT")
    apply_to_measurement(m, ErrorSet(idx=list(range(m.rows)), values=err.tolist(), from_subentry=str(t["from"]),
                                     before=m.statistical_err.tolist(), reason=t["note"]))
    munge.note(m, t["note"])
    del entries[t["from"]]
    result.repaired.append(f"{t['into']} uncertainties taken from {t['from']}")


def finalize(data: dict, sector: str, projectile: str, result: ElmSectorResult,
             default_norm_err: float = munge.DEFAULT_SYSTEMATIC_NORM_ERR,
             min_points: int = spec.ELM_MIN_NUM_PTS, corpus: str = "elm", min_distinct_angles: int = 0) -> None:
    """Munge and serialize every measurement of one sector of an ELM-family corpus (spec.ELM_CORPORA). A measurement
    whose EXFOR flags mark separate runs (``flags``) becomes one record per run (``split_runs``) once it has passed the
    minimum-angle rules (``min_points`` points, ``min_distinct_angles`` distinct angles) as a whole; each run must pass
    them too. An entry's energies above its energy cap are left out first (``cap_entry``)."""
    if corpus not in spec.ELM_CORPORA:
        raise ValueError(f"{corpus!r} is not an ELM-family corpus")
    for target, multi in data.items():
        for quantity, entries in multi.data.items():
            for entry_id, entry in sorted(entries.failed_parses.items()):
                why = getattr(entry, "failed_parses", None) or getattr(entry, "failed_parses_by_subentry", None)
                exclusions.entry_level(result.corpus, result.sector, entry_id,
                                       "the entry does not parse (exfor_tools)" + (f": {_short(why)}" if why else ""),
                                       stage="read", target=target, projectile=projectile, quantity=quantity,
                                       subentry=_failed_subentry(why))
            for entry_id, entry in entries.entries.items():
                citation = entry.meta.citation() if entry.meta is not None else ""
                merge_pointer_sets(entry, result)
                cap_entry(entry, entry_id, target, projectile, result)
                for parent in list(entry.measurements):
                    entry.measurements.remove(parent)
                    entry.measurements += split_runs(parent, result, min_points, min_distinct_angles)
                for measurement in list(entry.measurements):
                    proj = spec.PROJECTILES[projectile]
                    # ELM stores charged-projectile elastic data as a ratio to Rutherford, as the other corpora here
                    why = (decisions.drop_reason(str(measurement.subentry), corpus)
                           or munge.convert(measurement, target, proj, min_points=min_points,
                                            channel=channel_kwargs(sector, target, measurement),
                                            ratio=sector == "elastic_diff_xs" and proj[1] > 0,
                                            min_err=elm.MIN_STAT_ERR, default_norm_err=default_norm_err))
                    if why is not None:
                        result.dropped.append(f"{measurement.subentry}: {why}")
                        rule = decisions.drop_rule(str(measurement.subentry), corpus)
                        result.exclude(measurement, why, target=target, projectile=projectile,
                                       stage="curate" if rule else "convert",
                                       **({"register": rule[0], "key": rule[1]} if rule else {}))
                        entry.measurements.remove(measurement)
                        continue
                    # ELM queries EXFOR directly rather than row by row, so the
                    # quasi-elastic flag is applied here rather than in retrieve.
                    _flag_summed_scattering(measurement, entry_id)
                    rec = serialize.to_record(measurement, corpus=corpus, sector=sector, projectile=projectile,
                                              target=target, citation=citation)
                    author_errors.check_read(measurement)
                    author_errors.curate(rec.payload, getattr(measurement, "author_blank", None))
                    result.records.append(rec)
                # cite only entries that still contribute data
                if entry.measurements and entry_id not in result.bibtex:
                    try:
                        result.bibtex[entry_id] = entry.bibtex()
                    except Exception:  # noqa: BLE001 - a missing citation is not fatal
                        result.bibtex[entry_id] = None


def cap_entry(entry, entry_id: str, target, projectile: str, result: ElmSectorResult) -> None:
    """The soft energy cap of an angular entry (``decisions.energy_cap``): an entry with most of its data sets at or
    below ``decisions.E_CAP`` keeps them up to ``E_CAP_EXTENDED`` (the query's top), one with most above it keeps only
    those at or below E_CAP. The data sets above the cap are left out."""
    energies = [float(m.Einc) for m in entry.measurements]
    if not energies:
        return
    cap = decisions.energy_cap(energies)
    n = len(energies)
    why = decisions.energy_cap_reason(cap) + f" (EXFOR entry {entry_id}: {n} data set{'s' if n > 1 else ''})"
    above: dict[tuple, list] = {}  # data sets of one subentry and energy (unlabelled data columns) left out as one
    for m in [m for m in entry.measurements if float(m.Einc) > cap]:
        above.setdefault((str(m.subentry), float(m.Einc)), []).append(m)
        entry.measurements.remove(m)
    for (sub, E), ms in above.items():
        result.dropped.append(f"{sub} at {E:g} MeV: {why}")
        kw = {"count": len(ms)} if len(ms) > 1 else {}
        result.exclude(ms[0], why, target=target, projectile=projectile, register="decisions.E_CAP", key=entry_id, **kw)


def split_runs(m, result: ElmSectorResult, min_points: int = spec.ELM_MIN_NUM_PTS,
               min_distinct_angles: int = 0) -> list:
    """The measurement's runs (``flags.runs``): a copy per run, its chain the parent's and the run's steps, its
    ``run`` the run's label, whole repeated rows removed (``flags.duplicates``); [m] when its subentry is not split,
    it has no FLAG column, or it fails the minimum-angle rules as a whole (``min_points`` points,
    ``min_distinct_angles`` distinct angles; it is then left out as one data set)."""
    parts = flags.runs(str(m.subentry), getattr(m, "flag", None))
    if parts is None or decisions.drop_reason(str(m.subentry), result.corpus) or munge.is_too_sparse(m, min_points) \
            or len(set(np.round(np.asarray(m.x, dtype=float), 2))) < min_distinct_angles:
        return [m]
    out = []
    for run, steps in parts:
        part = copy.copy(m)
        part.chain = Chain(list(m.chain or []))
        part.notes = list(getattr(m, "notes", None) or [])
        for step in steps:
            apply_to_measurement(part, step)
        dup = flags.duplicates(measurement_points(part))
        if dup is not None:
            apply_to_measurement(part, dup)
        part.run = run
        out.append(part)
    exclusions.count(result.corpus, result.sector, split=len(out) - 1)
    result.repaired.append(f"{m.subentry} at {float(m.Einc):g} MeV: {len(out)} runs ("
                           + ", ".join(f"{p.run} {p.rows} pt" for p in out) + ")")
    return out


def _failed_subentry(why) -> str | None:
    """The subentry a failed parse names (exfor_tools reports ``{entry: (subentry, error)}``), if one."""
    if isinstance(why, dict):
        for v in why.values():
            if isinstance(v, tuple) and v and isinstance(v[0], str):
                return v[0]
    return None


def _short(why) -> str:
    """A failed parse's message, one line."""
    if isinstance(why, dict):
        why = "; ".join(f"{k}: {v}" for k, v in sorted(why.items()))
    return " ".join(str(why).split())[:200]


def _flag_summed_scattering(measurement, entry_id: str) -> None:
    """Record the excitation bound, and the ``inelastic_contamination`` flag (category A or B), of a measurement that
    is summed scattering."""
    data_set = retrieve.summed_scattering_set(entry_id, measurement.subentry)
    if data_set is None:
        return
    measurement.summed_excitation_max_mev = retrieve.summed_excitation_bound(data_set)
    flag = inelastic.flag(str(measurement.subentry), inelastic.target_of(data_set),
                          float(getattr(measurement, "Einc", 0.0)), "elm", data_set)
    measurement.inelastic_contamination = flag
    munge.note(measurement, inelastic.note(flag) + "; the corpus counts it as elastic, and it is kept on that basis")


def has_several_pointers(subentry: str) -> bool:
    """Whether the subentry's DATA table holds more than one data set (pointers 1, 2, ...)."""
    sub = str(subentry)
    return len({key[2].strip() for key in errors.data_sets_for(sub[:5], sub)}) > 1


#: value columns of an EXFOR data set (not limits, not errors)
_VALUE_LABELS = ("DATA", "DATA-CM")
#: largest angle difference (deg) at which a measurement row is the EXFOR row
POINTER_ANGLE_TOL = 0.05


def _row_angle(labels, units, row) -> float | None:
    for i, lab in enumerate(labels):
        if row[i] is None:
            continue
        if lab.startswith("ANG"):
            return float(row[i])
        if lab.startswith("COS"):
            return float(np.degrees(np.arccos(np.clip(row[i], -1.0, 1.0))))
    return None


def pointer_split_angles(subentry: str, energy: float | None) -> tuple[list[float], list[float]]:
    """(angles of rows another pointer fills and some pointer leaves blank, angles of rows no pointer fills), at one
    incident energy (rows of other energies ignored, where the table has an EN column), from the raw EXFOR table."""
    sub = str(subentry)
    sets = list(errors.data_sets_for(sub[:5], sub).values())
    split, empty = [], []
    if len(sets) < 2:
        return split, empty
    n = min(len(ds.data) for ds in sets)
    for r in range(n):
        ref = sets[0]
        row = ref.data[r]
        if energy is not None and "EN" in ref.labels:
            i = ref.labels.index("EN")
            scale = x4text.TO_MEV.get(str(ref.units[i]).upper())
            if row[i] is not None and scale is not None and \
                    abs(float(row[i]) * scale - float(energy)) > 1e-3 * max(1.0, abs(float(energy))):
                continue
        angle = _row_angle(ref.labels, ref.units, row)
        if angle is None:
            continue
        filled = [any(ds.data[r][i] is not None for i, lab in enumerate(ds.labels) if lab in _VALUE_LABELS)
                  for ds in sets]
        if any(filled) and not all(filled):
            split.append(angle)
        elif not any(filled):
            empty.append(angle)
    return split, empty


def drop_other_pointers_rows(measurement) -> int:
    """Remove the rows of a multi-pointer subentry that belong to another of its data sets (munge.drop_blank_rows).

    A row is removed only if its value is blank here and, in the raw EXFOR table, another pointer's value column is
    filled on that row (matched by angle, at the measurement's energy). A blank value that no pointer fills (e.g. an
    upper limit in DATA-MAX), and every blank in a single-pointer subentry (11319002 at 3.51 MeV), stay, so the
    uncertainty checks treat such sets as before.
    """
    y = np.asarray(measurement.y, dtype=float)
    if np.all(np.isfinite(y)) or not has_several_pointers(measurement.subentry):
        return 0
    split, empty = pointer_split_angles(measurement.subentry, getattr(measurement, "Einc", None))
    x = np.asarray(measurement.x, dtype=float)

    def near(a, angles):
        return any(abs(a - b) <= POINTER_ANGLE_TOL for b in angles)

    eligible = np.array([not np.isfinite(v) and near(a, split) and not near(a, empty) for a, v in zip(x, y)])
    return munge.drop_blank_rows(measurement, only=eligible)


def _level(measurement):
    ex = getattr(measurement, "Ex", None)
    return None if ex is None or not np.isfinite(float(ex)) else round(float(ex), 6)


def merge_pointer_sets(entry, result: ElmSectorResult) -> None:
    """Split a multi-pointer subentry's rows by data set, then merge sets that are one measurement (Kyle, 2026-12-01).

    Each measurement first loses the rows another pointer fills (``drop_other_pointers_rows``). Measurements of one
    subentry that lost such rows and agree in quantity, incident energy, final-state level, units and reported
    normalisation are the same observable split across pointers (E1667006, Jon et al. 26Mg(p,n) IAS at 35 MeV: "1st
    / 2nd data set" of one figure on interleaved angles): they become one record, sorted by angle, so they share one
    normalisation. Sets of different quantities sharing rows (Greenlees O0393: sigma and Ay) stay separate.
    """
    groups: dict[tuple, list] = {}
    for m in entry.measurements:
        if drop_other_pointers_rows(m):
            key = (str(m.subentry), m.quantity, round(float(m.Einc), 6), _level(m), m.x_units, m.y_units,
                   float(m.systematic_norm_err), float(m.systematic_offset_err))
            groups.setdefault(key, []).append(m)
    for key, ms in groups.items():
        if len(ms) < 2:
            continue
        first = ms[0]
        merged = Combine.merge([measurement_points(m) for m in ms])
        first.x, first.x_err, first.y, first.statistical_err = merged.x, merged.aligned["x_err"], merged.y, merged.y_err
        if "author_blank" in merged.aligned:
            first.author_blank = merged.aligned["author_blank"]
        if "flag" in merged.aligned:  # EXFOR's FLAG of each point, and what the flag values mean
            first.flag = merged.aligned["flag"]
            first.flag_notes = {k: v for m in ms for k, v in (getattr(m, "flag_notes", None) or {}).items()}
        first.rows = int(merged.n)
        first.chain = Chain([Combine(how="merge", inputs=[m.chain.to_json() for m in ms],
                                     reason="pointers of one subentry that are one measurement")])
        notes = []
        for m in ms:
            for n in (getattr(m, "notes", None) or []):
                if n not in notes and "blank value" not in n:
                    notes.append(n)
        first.notes = notes
        munge.note(first, f"merged {len(ms)} data sets (EXFOR pointers) of this subentry, each on the rows it fills, "
                          "into one record: same quantity, energy and level, one normalisation")
        for m in ms[1:]:
            entry.measurements.remove(m)
        exclusions.count(result.corpus, result.sector, combined=len(ms) - 1)
        result.repaired.append(f"{key[0]}: {len(ms)} pointer data sets at {key[2]:g} MeV merged into one record "
                               f"({first.rows} points)")


def channel_kwargs(sector: str, target: tuple[int, int], measurement) -> dict:
    """Final-state arguments of ``munge.to_cm_degrees``: elastic ({}), or for ``charge_exchange`` (p,n) to the analog
    state, the neutron, the residual (A, Z + 1) and the state's excitation energy (the measurement's own Ex, else
    ``spec.ELM_EX_IAS`` / ``spec.ELM_LIGHT_EX_IAS``)."""
    if sector != "charge_exchange":
        return {}
    A, Z = target
    ex = getattr(measurement, "Ex", None)
    if ex is None or not np.isfinite(float(ex)) or float(ex) <= 0:
        ex = {**spec.ELM_LIGHT_EX_IAS, **spec.ELM_EX_IAS}.get(tuple(target), 0.0)
    return {"ejectile": (1, 0), "residual": (A, Z + 1), "Ex": float(ex)}
