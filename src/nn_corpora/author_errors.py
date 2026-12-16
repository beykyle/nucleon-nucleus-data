"""Author-based uncertainties: our best evaluation of the experimental uncertainty of a corpus record.

The corpora come in two kinds. KDUQ, CHUQ and Test are static: they reproduce the published corpora as their
papers' rules curate them, and these corrections never touch them. ELM and sm3 are evaluated, and so are
``kduq_evaluated``, ``chuq_evaluated`` and ``test_evaluated``, the static corpora built a second time with the
corrections (``corpus.curate(..., evaluated=True)``), so a user can choose either. The evaluation uses the EXFOR entry
and the publication, and where the two disagree the publication wins.

No data point may rest on EXFOR's data-point reader (digitisation) uncertainty alone: that is the compilers' estimate
of how precisely they read a point off a published figure, not a measurement uncertainty. What each rule does, and the
publication behind it, is documented in ``docs/METHODS.md``; the quotes from the papers in
``evidence/author_uncertainty_sources.md``. Each part sits where it naturally fits:

1. Read (``read_rule``, ``read_errors``; applied by ``chain.stamp`` to the parsed data set, before any unit, frame
   or Rutherford conversion, and stored in the Read's ``errors`` argument so a replay repeats it). Which EXFOR error
   columns are the authors' and which the reader's is read from each subentry's ERR-ANALYS text (``classify``), not
   from the labels, which EXFOR has changed between releases. The per-point error is then built from the columns:
   ``COLUMN_AUTHOR`` (Fricke O0328, Prior O0484: reader (+) the authors' column, filled by interpolation in angle
   where blank), ``COLUMNS`` (reader (+) the authors' per-point columns, the normalisation from their common columns),
   ``PERCENT_ERR`` (a column in per cent labelled with the data's units), ``PER_PAPER`` (reader (+) the authors'
   column where EXFOR has one; the points where it is blank are marked for step 2), ``SYS_COLUMN`` (a per-point
   systematic column of an energy distribution, added in quadrature).
2. Curate (``curate``; applied to the record as it is built, ``elm_curate.finalize`` and ``corpus.curate``): the
   values the papers state, as ordinary chain steps indexed by point: the Doering thesis table (Combine replace),
   ``PER_PAPER`` (ErrorAdd at the points without an author column), ``TOTAL`` (ErrorSet where the authors' total is
   larger), ``NORM`` and ``NORM_AY`` (Norm).

Whole-record exclusions (no author source, duplicates, inconsistent or miscompiled sets) are decided with the other
record exclusions: ``decisions.drop_reason``.
"""

from __future__ import annotations

import csv
import re
from functools import lru_cache
from pathlib import Path

import numpy as np
from x4i3.exfor_column_parsing import X4ColumnParser

from . import spec, x4text
from .chain import Combine, ErrorAdd, ErrorSet, Norm, Read, apply_to_payload
from .errors import candidate_labels, data_sets_for

ROOT = Path(__file__).resolve().parents[2]
DOERING_CSV = ROOT / "external" / "doering_1974_table5.csv"
#: static (tabulated) corpus -> its evaluated copy, for those registered with one (``spec.TABULATED``)
EVALUATED = {name: f"{name}_evaluated" for name, c in spec.TABULATED.items() if c.evaluated_copy}
#: corpora the corrections cover; the static corpora never are
SCOPE = {*spec.ELM_CORPORA, "sm3", *EVALUATED.values()}

# -- 3. per-paper author uncertainties --------------------------------------------------------------------------------
# A rule maps (angles in deg, y, is_ay, target) -> the author uncertainty per point, absolute in the record's units.


def _rel(frac):
    return lambda th, y, ay, tgt: frac * np.abs(y)


def _abs(a):
    return lambda th, y, ay, tgt: np.full_like(y, a, dtype=float)


def _split(xs, ay):
    """A cross-section rule and an Ay rule."""
    return lambda th, y, is_ay, tgt: (ay if is_ay else xs)(th, y, is_ay, tgt)


def _ramp(lo, hi):
    """Relative error rising linearly in angle from lo (most forward point) to hi (most backward point)."""
    def f(th, y, ay, tgt):
        t = (th - th.min()) / max(th.max() - th.min(), 1e-9)
        return (lo + (hi - lo) * t) * np.abs(y)
    return f


def _step(theta, below, above):
    return lambda th, y, ay, tgt: np.where(th < theta, below, above) * np.abs(y)


def _with_angle(rel, dtheta):
    """A relative error (+) an angle uncertainty dtheta (deg) carried through the distribution, |dy/dtheta| dtheta
    (central differences in angle)."""
    def f(th, y, ay, tgt):
        o = np.argsort(th)
        slope = np.zeros_like(y, dtype=float)
        if th.size > 1:
            slope[o] = np.gradient(y[o], th[o])
        return np.hypot(rel * np.abs(y), np.abs(slope) * dtheta)
    return f


def _by_element(table, ay_rule):
    def f(th, y, is_ay, tgt):
        if is_ay:
            return ay_rule(th, y, is_ay, tgt)
        return table[re.search(r"[A-Za-z]+", tgt or "").group(0).capitalize()] * np.abs(y)
    return f


#: entry -> (rule, citation)
PER_PAPER = {
    "O0157": (_ramp(0.035, 0.10), "Devins et al., NP 35 (1962) 617, p.619: absolute errors ~3.5 % forward to ~10 % at extreme backward angles"),
    "O0124": (_rel(0.05), "Put et al., PLB 35 (1971) 311: fitted with 5 %, actual errors always smaller"),
    "O0169": (_split(_rel(0.02), _abs(0.02)), "Wassenaar et al., JPG 15 (1989) 181, p.5: minimal errors 2 % (sigma), 0.01 (Ay); Ay 0.02"),
    "O0239": (_split(_rel(0.02), _abs(0.02)), "Lombardi et al., NPA 188 (1972) 103: 2 % assigned (1 % statistical); Ay typical 0.02"),
    "O0246": (_rel(0.10), "Kruse et al., NPA 169 (1971) 177: 10 % assigned to each point"),
    "O0253": (_rel(0.02), "Dicello et al., PRC 4 (1971) 1130: relative error about 2 %"),
    "O0471": (_rel(0.06), "Burger & Heymann, NPA 243 (1975) 461, p.4: relative errors not more than 6 %"),
    "O0545": (_step(90.0, 0.01, 0.03), "Stautberg & Kraushaar, PR 151 (1966) 969, p.4: statistical < 1 % below 90 deg, < 3 % above"),
    "O0549": (_split(_rel(0.04), _abs(0.03)), "Sinha et al., NPA 183 (1972) 401, p.7: typically ~4 %; Ay +-0.03 forward"),
    "O0552": (_split(_rel(0.015), _abs(0.01)), "Rathmell & Haeberli, NPA 178 (1972) 458: relative 0.5-3 %; Ay 0.002-0.01"),
    "O0091": (_by_element({"Fe": 0.03, "Ni": 0.02}, _abs(0.02)), "Van Hall et al., NPA 291 (1977) 63: 3 % (Fe), 2 % (Ni) assigned; Ay 0.02 (figures)"),
    "O0300": (_rel(0.04), "Kwiatkowski & Wall, NPA 301 (1978) 349: total relative error about 4 %"),
    "O0456": (_rel(0.03), "Brussel & Williams, PR 114 (1959) 525: statistical accuracy about 3 %"),
    "F1100": (_step(30.0, 0.05, 0.03), "Kurepin, Madsen & Albek, Izv. 31 (1967) 195, as EXFOR's ERR-ANALYS "
              "quotes it (no ERR-S column): 5 % at 20 deg, 2-3 % beyond 30 deg"),
    # ELM-light papers (Kyle supplied them, 2026-11-11)
    "O1242": (_split(_rel(0.015), _abs(0.03)), "Guratzsch et al., NPA 129 (1969) 405, p.409 Table 1 (12C): mean "
              "relative error 1.5 % (statistics, background, dead time), polarisation 3 % (absolute 0.03); EXFOR files "
              "both as constant ERR-n columns"),
    "O1367": (_split(_rel(0.05), _abs(0.05)), "Wienhard, Clausnitzer & Hartmann, Z. Phys. 256 (1972) 457, p.460: "
              "5 % of sigma and 0.05 in A put into the phase-shift fit (no measured error stated; as Put, O0124)"),
    "F0996": (_step(45.0, 0.15, 0.05), "Hulubei et al., NP 39 (1962) 686, p.688: relative errors < 5 % except at "
              "small angles, up to 15 % (read as below 45 deg c.m.); absolute 10 %"),
    "O1104": (_split(_rel(0.02), lambda th, y, ay, tgt: np.maximum(0.02 * np.abs(y), 0.01)),
              "Petit et al., JPG 20 (1994) 1955: minimal error of 2 % assumed for cross section and analysing power"),
    "O0226": (_with_angle(0.005, 0.1), "Reich, Phillips & Russell, PR 104 (1956) 143, EXFOR O0226001 ERR-ANALYS and "
              "COMMON: ERR-1 geometry 0.5 % (+) ERR-3 angle 0.1 deg; ERR-2 current integration 3 %, ERR-4 detector "
              "efficiency 2 % and ERR-5 gas purity 1 % are the normalisation"),
}

#: entry -> the EXFOR column holding the authors' per-point errors, read as absolute in the data's units whatever its
#: unit label. Fricke et al., PR 156 (1967) 1207: the authors' bars ("relative probable errors which include
#: statistical errors and the uncertainty in background subtraction") are ERR-1, relabelled from ERR-T in 2023 and
#: labelled PER-CENT although the values are absolute.
COLUMN_AUTHOR = {"O0328": "ERR-1", "O0484": "ERR-S"}
#: entry -> what the COLUMN_AUTHOR column is (the per-record note)
COLUMN_AUTHOR_WHY = {
    "O0328": "the authors' errors, Fricke et al., PR 156 (1967) 1207; relabelled from ERR-T in 2023, absolute in data "
             "units",
    "O0484": "the authors' statistical bars, Prior et al., NPA 167 (1971) 143, p.145; DATA-ERR is the data-point "
             "reader uncertainty; ERR-S is blank where the bar is inside the symbol",
}

#: subentry or entry -> (the authors' per-point error columns, their normalisation columns, what ERR-ANALYS says).
#: The per-point error is EXFOR's reader error (+) the per-point columns; the normalisation is the normalisation
#: columns (constant) in quadrature, or the record's own if there are none. These are the entries where the
#: supplement's label preference (ERR-T > DATA-ERR > ERR-S > ERR-DIG) picks the wrong column or folds a normalisation
#: into the per-point error; ELM's curation (``elm.PARSE_RECIPES``) read most of them the same way.
COLUMNS = {
    "O0142": (["ERR-T"], ["ERR-1"], "ERR-T reported by the authors; ERR-1 normalisation (target thickness)"),
    "O0287002": (["DATA-ERR"], ["ERR-1"], "ERR-1 absolute uncertainty 8.3 % (calibration, target thickness)"),
    **{f"O0287{k:03d}": (["ERR-T"], [], "DATA-ERR is the data-point reader uncertainty; ERR-T the authors' error "
                                       "(< 3 %)") for k in range(4, 11)},
    "O0302": (["DATA-ERR1"], ["DATA-ERR2"], "DATA-ERR1 5 % for the relative, DATA-ERR2 7 % for the absolute cross sections"),
    "O0434008": (["ERR-S"], [], "DATA-ERR is the data-point reader uncertainty; ERR-S the authors' overall < 5 %"),
    "T0101": (["DATA-ERR"], ["DATA-ERR1"], "DATA-ERR total relative uncertainty; DATA-ERR1 total systematic 8-10 %"),
    "10633": (["DATA-ERR1"], ["DATA-ERR2"], "DATA-ERR1 relative uncertainties; DATA-ERR2 normalization error"),
    "12701": (["DATA-ERR1"], ["DATA-ERR2"], "DATA-ERR1 relative uncertainties; DATA-ERR2 normalization error"),
    "22987": (["ERR-T"], [], "ERR-T total (statistical, background subtraction, multiple scattering); ERR-S its "
                             "statistical part"),
    "22847002": (["ERR-T", "ERR-1"], ["ERR-2", "ERR-3"], "ERR-T (statistics and multiple-scattering corrections) (+) "
                 "ERR-1 (angle uncertainty) per point; ERR-2 and ERR-3 normalisation (3 % and 1 %)"),
    "E0243005": (["ERR-T"], [], "ERR-T is the total Delta P (relative (+) the normalisation at 47.5 deg), DATA-ERR its "
                                "relative part (Kato et al., NIM 169 (1980) 589, Table 2)"),
}
#: subentry -> (column, why): an error column EXFOR labels with the data's units but which holds per-cent values; the
#: per-point error is that column / 100 x |y|
PERCENT_ERR = {
    "C0826002": ("DATA-ERR", "Alarcon et al., PRC 31, 697 (1985), 34S(p,p) 29.8 MeV: DATA-ERR filed as MB/SR but the "
                 "values are per cent (14.5, 11.1, ..., 9.1 against 1867 ... 0.33 mb/sr; read as mb/sr the error "
                 "reaches 2700 % at 121 deg)"),
}
#: entry -> columns ERR-ANALYS (or their values) show to be a common uncertainty, not a per-point one
COMMON = {
    "D0289": ({"DATA-ERR1", "DATA-ERR"}, "DATA-ERR1 an undescribed constant 5 % (cross sections); DATA-ERR the "
              "polarimeter calibration (analysing powers)"),
    "O0090": ({"ERR-T"}, "an absolute error in the cross section of 10 %, including the efficiency"),
    "22987": ({"ERR-1"}, "the cross-section change from the angle uncertainty (target and chamber positions, about "
              "1 deg): an angle offset common to the data set"),
    "20220": ({"ERR-S"}, "a constant 10 %, the statistical goal of the n-gamma coincidence runs (Spaargaren & Jonker, "
              "NPA 161 (1971) 354, p.359), not an error of the elastic cross sections; ERR-T is their overall error "
              "(Table 1, p.362)"),
}


def columns_rule(subentry: str):
    return COLUMNS.get(subentry[:8]) or COLUMNS.get(subentry[:5])


def is_common(label: str, subentry: str) -> bool:
    """A column that is never a per-point uncertainty of the observable: a systematic (ERR-SYS), a monitor, beam
    polarisation or auxiliary-quantity (MISC) error, or one the tables above name as common for the entry."""
    if label == "ERR-SYS" or any(f in label for f in ("MONIT", "POL", "MISC")):
        return True
    return label in (columns_rule(subentry) or ((), (), ""))[1] or label in COMMON.get(subentry[:5], ((),))[0]

#: subentry -> (rule, citation): the authors' stated *total* per-point uncertainty where EXFOR carries only part of it
#: in its error column; y_err = max(EXFOR's error, the total). Rapaport et al., NPA 341 (1980) 56, Sn(n,n) 11 and
#: 24 MeV: ERR-ANALYS gives ERR-T 5-15 % (statistics, multiple scattering, inelastic and compound contributions,
#: angle, efficiency) but the data carry only DATA-ERR, the "absolute" part (geometry, yields, monitor), 3-6 %. The
#: range is read as rising with angle, as for Devins (O0157). Found comparing 124Sn(n,n) 11 MeV with Pruitt (14662004,
#: dropped as inconsistent), 2026-10-14.
TOTAL = {f"10817{k:03d}": (_ramp(0.05, 0.15), "Rapaport et al., NPA 341 (1980) 56, EXFOR ERR-ANALYS: total "
                                             "uncertainty (ERR-T) 5-15 %, not filed as a column; read as rising "
                                             "from 5 % forward to 15 % at the most backward angle")
         for k in range(6, 11)}

# -- 4. normalisation -----------------------------------------------------------------------------------------------

_FRICKE = "Fricke et al., PR 156, 1207 (1967): "
_FULMER = "Fulmer et al., PR 181, 1565 (1969): thickness 5 % (+) charge collection 10 %"
#: entry or subentry -> the authors' normalisation uncertainty (fraction) of the cross sections, applied where it
#: differs from the record's; never to analysing powers
NORM = {
    "O0178": (float(np.hypot(0.10, 0.05)), "Doering et al., PRC 12, 378 (1975): neutron-detection efficiency about "
              "10 % (+) target thickness, beam integration and neutron attenuation, less than 5 %"),
    "O0328": (float(np.hypot(0.02, 0.05)), _FRICKE + "ERR-2 current integration 2 % (+) ERR-3 target thickness 5 %"),
    "O0239": (0.10, "Lombardi et al., NPA 188, 103 (1972): 10 % (Rutherford normalisation at 4 MeV)"),
    "O0300": (0.08, "Kwiatkowski & Wall, NPA 301, 349 (1978): absolute accuracy better than 8 %"),
    **{s: (float(np.hypot(0.05, 0.10)), _FULMER) for s in ("O0211012", "O0211015", "O0211016", "O0211017")},
    "O1242": (0.07, "Guratzsch et al., NPA 129, 405 (1969): absolute-value error 7 % (thickness, enrichment, "
              "geometry, current), Table 1"),
    "F0996": (0.10, "Hulubei et al., NP 39, 686 (1962): accuracy of the absolute cross sections 10 %"),
    "D0049": (0.11, "Carlson et al., NPA 249 (1975) 29, p.36: error bars are relative only; absolute cross sections "
              "+-11 %"),
    "C0826002": (0.10, "Alarcon et al., PRC 31, 697 (1985): normalised to an optical-model value calculated at "
                 "15 deg (EXFOR MONITOR ... CALC), no absolute uncertainty given: 10 %"),
    "D0049035": (0.25, "Carlson et al., NPA 249 (1975) 29, p.36: absolute cross sections +-25 % for 208Pb"),
    "O0226": (float(np.sqrt(0.03 ** 2 + 0.02 ** 2 + 0.01 ** 2)), "Reich, Phillips & Russell, PR 104 (1956) 143, EXFOR "
              "O0226001: ERR-2 current integration 3 % (+) ERR-4 detector efficiency 2 % (+) ERR-5 gas purity 1 %"),
}
# angle-integrated (energy-distribution) records: neutron total and proton reaction cross sections
_FINLAY = "Finlay et al., PRC 47, 237 (1993), ERR-ANALYS: normalization uncertainty is "
_AUCE = "Auce et al., PRC 71, 064606 (2005): ERR-SYS (thickness and uniformity of the targets, 1-4 %) "
NORM.update({
    "13569010": (0.03, _FINLAY + "< 3 % (40Ca)"),
    "13569012": (0.03, _FINLAY + "< 3 % (90Zr)"),
    "13569018": (0.005, _FINLAY + "< 0.5 % (208Pb)"),
    "D0356003": (0.02, _AUCE + "2 % (40Ca)"),
    "D0356005": (0.02, _AUCE + "2 % (90Zr)"),
    "D0356006": (0.04, _AUCE + "4 % (208Pb)"),
    "O0341": (float(np.hypot(0.04, 0.02)), "Dicello & Igo, PRC 2, 488 (1970): ERR-1 elastic corrections 4 % "
              "(absolute) (+) ERR-2 average areal density 2 %"),
    "O0081": (0.05, "Menet et al., PRC 4, 1114 (1971), ERR-ANALYS: ERR-1 2 % for the thick targets, 5 % for the thin "
              "(which is which not given): 5 %"),
})
#: entry -> (EXFOR column, citation): a per-point systematic column of an energy distribution, added in quadrature
SYS_COLUMN = {
    "14661": ("ERR-SYS", "Pruitt et al., PRC 102, 034601 (2020): ERR-SYS systematic uncertainty per point"),
}

#: entry -> the authors' normalisation uncertainty of the analysing powers (fraction): a beam-polarisation scale.
#: Analysing powers of other entries keep their curated normalisation: the cross-section figures above (target
#: thickness, beam integration, efficiency) cancel in a ratio of counts.
NORM_AY = {
    "O0328": (0.018, _FRICKE + "beam polarisation (27.4 +- 0.5) %, including the uncertainty in P_C"),
    "O1367": (0.029, "Wienhard et al., Z. Phys. 256, 457 (1972): beam polarisation 69 % +- 2 %"),
    "O0484": (0.09, "Prior et al., NPA 167, 143 (1971): absolute beam-polarisation uncertainty < 0.05 at beam "
              "polarisations 0.4-0.7 (7-12 %)"),
}


# -- EXFOR error columns --------------------------------------------------------------------------------------------


def classify(subentry: str, ds) -> tuple[list[str], list[str], list[str]]:
    """(reader, author, systematic) uncertainty columns of an EXFOR data set.

    - reader: ERR-DIG, or any column ERR-ANALYS describes as a data-point reader / reading / digitisation error;
    - systematic: a numbered ERR-n column with the same value in every row (a common normalisation-type error),
      and the columns ``is_common`` names;
    - author: every other uncertainty column on the observable.
    """
    labels = list(ds.labels)
    desc = x4text.err_analys(subentry)
    forced = COLUMN_AUTHOR.get(subentry[:5])
    cands = candidate_labels(labels, ds.units)
    reader = [lab for lab in cands if x4text.is_reader(lab, desc)]
    systematic = [lab for lab in cands if lab not in reader and lab != forced and (
        is_common(lab, subentry)
        or (re.match(r"ERR-\d", lab) and len({r[labels.index(lab)] for r in ds.data}) == 1))]
    author = [lab for lab in cands if lab not in reader and lab not in systematic]
    return reader, author, systematic


def data_unit_factor(unit) -> float:
    """The factor x4i3 (``X4ColumnParser.getConversion``, which exfor_tools' parse uses) applies to a column in
    ``unit`` to reach the canonical units (B/SR, MB/SR, MICRO-B/SR -> barns/ster; NO-DIM -> no-dim); 1 if unknown."""
    return float(X4ColumnParser.getConversion(None, str(unit))[0])


def is_polarisation(ds) -> bool:
    """A polarisation data set (REACTION quantity POL/DA, e.g. ``POL/DA,,ANA``), not a cross section (DA, or DA,RTH:
    a ratio to Rutherford, dimensionless like an analysing power)."""
    try:
        return str(ds.reaction[0].quantity[0]).startswith("POL")
    except (AttributeError, IndexError, TypeError):
        return False


def _data_set(subentry: str, quantity: str, cols):
    """The x4i3 data set an exfor_tools measurement (``quantity``, error columns ``cols``) was parsed from: the
    subentry's data set of the measurement's kind (polarisation or not) holding those columns; None if none does."""
    blocks = data_sets_for(subentry[:5], subentry)
    found = [ds for ds in blocks.values() if is_polarisation(ds) == (quantity == "Ay") and set(cols) <= set(ds.labels)]
    if len({(tuple(ds.labels), tuple(map(str, ds.units))) for ds in found}) > 1:
        raise ValueError(f"{subentry}: data sets with different columns hold the measurement's errors")
    return found[0] if found else None


# -- 1. the Read --------------------------------------------------------------------------------------------------


def read_rule(m) -> dict | None:
    """The Read's error-column choice for an exfor_tools measurement of an evaluated corpus (``chain.stamp``), or None
    where the parse's own error stays. A JSON-able dict: the Read stores it (``args["errors"]``) and
    ``read_errors`` applies it, at the stamp and in a replay."""
    sub = str(m.subentry)[:8]
    entry = sub[:5]
    if not (sub in PERCENT_ERR or entry in COLUMN_AUTHOR or columns_rule(sub) or entry in PER_PAPER
            or entry in SYS_COLUMN):
        return None
    ds = _data_set(sub, m.quantity, getattr(m, "other_fields", None) or {})
    if ds is None:
        return None
    labels, units = list(ds.labels), [str(u).upper() for u in ds.units]
    unit = dict(zip(labels, units))
    reader, author, _ = classify(sub, ds)
    ay = is_polarisation(ds)
    if sub in PERCENT_ERR:
        label, why = PERCENT_ERR[sub]
        return {"rule": "per_cent", "column": label, "factor": data_unit_factor(unit[label]),
                "source": f"EXFOR {label} as per cent", "reason": why}
    if entry in COLUMN_AUTHOR:
        label = COLUMN_AUTHOR[entry]
        data_unit = next(u for lab, u in zip(labels, units) if lab.startswith("DATA") and "ERR" not in lab)
        return {"rule": "author_column", "reader": reader, "column": label, "ay": ay,
                # labelled PER-CENT, but absolute in the data's units: undo exfor_tools' per-cent conversion
                "absolute_factor": data_unit_factor(data_unit) if "PER-CENT" in unit[label] else None,
                "source": f"EXFOR reader (+) {label}", "reason": COLUMN_AUTHOR_WHY[entry]}
    if columns_rule(sub):
        per_point, norm_cols, why = columns_rule(sub)
        return {"rule": "columns", "reader": reader, "author": per_point, "norm": norm_cols,
                "source": "EXFOR " + " (+) ".join(reader + per_point), "reason": why}
    if entry in PER_PAPER:
        return {"rule": "per_paper", "reader": reader, "author": author,
                "source": "EXFOR reader (+) the authors' column where filled"}
    label, cite = SYS_COLUMN[entry]
    return {"rule": "add", "column": label, "source": f"the parse's error (+) EXFOR {label}", "reason": cite}


def _column(of: dict, label: str, n: int) -> np.ndarray:
    """An exfor_tools error column (absolute, canonical units; per-cent columns converted with the value), zero
    where blank."""
    v = of.get(label)
    return np.zeros(n) if v is None else np.abs(np.nan_to_num(np.asarray(v, dtype=float)))


def _fill(th, known):
    """Interpolate known values (NaN = unknown) linearly in angle; flat beyond the first and last known point."""
    ok = ~np.isnan(known)
    if not ok.any():
        raise ValueError("no known value to interpolate from")
    return np.interp(th, th[ok], known[ok])


def read_errors(rule: dict, x, y, y_err, norm: float, of: dict, subentry: str = ""):
    """(y_err, norm, blank) of the points as read (angles ``x``, values ``y`` and the parse's ``y_err`` and ``norm``,
    exfor_tools' error columns ``of``) under the Read's ``rule``; ``blank``: the points without an author column
    (``PER_PAPER``, for ``curate``), else None. Rows with a blank value (NaN), which the curation removes, are not
    checked."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    n, kind = y.size, rule["rule"]
    finite = np.isfinite(y)
    reader = np.max([_column(of, lab, n) for lab in rule.get("reader", [])] or [np.zeros(n)], axis=0)
    blank = None
    with np.errstate(divide="ignore", invalid="ignore"):
        if kind == "per_cent":
            pct = _column(of, rule["column"], n) / rule["factor"]
            if not (pct[finite] > 0).all():
                raise ValueError(f"{subentry}: no {rule['column']} at {list(x[finite & (pct <= 0)])} deg")
            y_err = pct / 100.0 * np.abs(y)
        elif kind == "author_column":
            col = _column(of, rule["column"], n)
            if rule["absolute_factor"] is not None:  # exfor_tools took it as per cent of the value
                col = col * 100.0 / np.abs(y) * rule["absolute_factor"]
            scale = 1.0 if rule["ay"] else np.abs(y)  # cross sections: relative, so blanks fill in proportion
            author = _fill(x, np.where(col > 0, col / scale, np.nan))
            y_err = np.hypot(reader / scale, author) * scale
        elif kind == "columns":
            author = np.sqrt(sum(_column(of, lab, n) ** 2 for lab in rule["author"]))
            if not (author[finite] > 0).all():
                raise ValueError(f"{subentry}: no {'+'.join(rule['author'])} at {list(x[finite & (author <= 0)])} deg")
            y_err = np.hypot(reader, author)
            if rule["norm"]:
                rel = [(_column(of, lab, n) / np.abs(y))[finite & (y != 0)] for lab in rule["norm"]]
                if any(np.ptp(r) > 1e-6 for r in rel):
                    raise ValueError(f"{subentry}: normalisation columns {rule['norm']} are not constant")
                norm = float(np.sqrt(sum(r[0] ** 2 for r in rel)))
        elif kind == "per_paper":
            cols = {lab: _column(of, lab, n) for lab in rule["author"]}
            for lab in [lab for lab in cols if lab.startswith("+") and "-" + lab[1:] in cols]:
                cols[lab[1:]] = (cols.pop(lab) + cols.pop("-" + lab[1:])) / 2  # asymmetric: the average
            author = np.max(list(cols.values()) or [np.zeros(n)], axis=0)
            blank = ~(author > 0)
            y_err = np.where(blank, reader, np.hypot(reader, author))
        elif kind == "add":
            y_err = np.hypot(np.asarray(y_err, dtype=float), _column(of, rule["column"], n))
        else:
            raise ValueError(f"unknown read rule {kind!r}")
    return y_err, norm, blank


def read(m) -> dict | None:
    """Apply the Read rule to an exfor_tools measurement as parsed (``chain.stamp``): its statistical_err, normalisation
    and the points without an author column (``m.author_blank``); the rule, or None."""
    rule = read_rule(m)
    if rule is None:
        return None
    y_err, norm, blank = read_errors(rule, m.x, m.y, m.statistical_err, float(m.systematic_norm_err),
                                     m.other_fields, str(m.subentry))
    m.statistical_err, m.systematic_norm_err = y_err, norm
    if blank is not None:
        m.author_blank = blank
    return rule


def check_read(m) -> None:
    """Raise the Read's failure (``chain.stamp``) of a data set the curation keeps."""
    if getattr(m, "read_failure", None):
        raise ValueError(m.read_failure)


# -- 2. curate: the papers' values, applied to the record as it is built --------------------------------------------


@lru_cache(maxsize=1)
def doering_table() -> dict[str, list[tuple[float, float, float]]]:
    """subentry -> [(c.m. angle deg, cross section mb/sr, relative error %)] from the thesis Table 5."""
    out = {}
    with open(DOERING_CSV) as f:
        for r in csv.DictReader(line for line in f if not line.startswith("#")):
            out.setdefault(r["exfor_subentry"], []).append(
                (float(r["theta_cm_deg"]), float(r["dsdo_mb_sr"]), float(r["err_pct"])))
    return {k: sorted(v) for k, v in out.items()}


def _norm(payload: dict, table: dict, keys) -> None:
    for key in keys:
        if key in table:
            val, why = table[key]
            before = float(payload["data"].get("systematic_normalization_error") or 0.0)
            if abs(before - val) > 1e-9:
                apply_to_payload(payload, Norm(to=val, before=before, reason=why))
            return


def curate(payload: dict, blank=None) -> None:
    """The papers' values as curate steps of a record of an evaluated corpus, as it is built (in place). ``blank``:
    the record's points without an EXFOR author column (``read``), where a ``PER_PAPER`` uncertainty is added."""
    sub = str(payload.get("EXFORAccessionNumber", ""))[:8]
    entry = sub[:5]
    if "deg" not in str(payload.get("x_units", "")).lower():  # energy distributions: the normalisation only
        _norm(payload, NORM, (sub, entry))
        return
    is_ay = payload.get("type") == "APower"
    if sub in doering_table():  # the thesis tabulation
        scale = 1e-3 if payload.get("y_units") == "b/sr" else 1.0
        table = Read(source="doering", args={"subentry": sub, "scale": scale})
        apply_to_payload(payload, Combine(how="replace", inputs=[[table.to_dict()]],
                                          reason="Doering thesis (MSU 1974) Table 5"))
    data = payload["data"]
    x, y = np.asarray(data["x"], dtype=float), np.asarray(data["y"], dtype=float)
    if blank is not None and len(blank) != x.size:
        raise ValueError(f"{sub}: {len(blank)} author marks for {x.size} points")
    if entry in PER_PAPER and blank is not None and np.any(blank):
        rule, cite = PER_PAPER[entry]
        idx = np.flatnonzero(blank)
        added = rule(x, y, is_ay, payload.get("target", ""))[idx]
        apply_to_payload(payload, ErrorAdd(idx=idx.tolist(), added=added.tolist(), stage="curate", reason=cite,
                                           before=np.asarray(data["y_err"], dtype=float)[idx].tolist()))
    if sub in TOTAL and not is_ay:  # the authors' total where EXFOR files only a part of it
        rule, cite = TOTAL[sub]
        total = rule(x, y, is_ay, payload.get("target", ""))
        cur = np.asarray(data["y_err"], dtype=float)
        if np.any(total > cur):
            idx = np.flatnonzero(total > cur)
            apply_to_payload(payload, ErrorSet(idx=idx.tolist(), values=total[idx].tolist(), before=cur[idx].tolist(),
                                               reason=f"the authors' total: {cite}"))
    # cross-section figures (target thickness, beam integration, efficiency) cancel in an analysing power, which has
    # its own scale (the beam polarisation)
    _norm(payload, NORM_AY if is_ay else NORM, (sub, entry))


def steps_of(payload: dict) -> list[dict]:
    """The record's author-error steps: its Read's error rule (as a dict with op "read") and the curate steps whose
    reason is a paper's (``curate``)."""
    reasons = {why for table in (PER_PAPER, TOTAL, NORM, NORM_AY) for _, why in table.values()}
    reasons.add("Doering thesis (MSU 1974) Table 5")
    items = payload.get("chain") or []
    out = [items[0]] if items and "errors" in (items[0].get("args") or {}) else []
    return out + [s for s in items if s.get("reason") in reasons]


# -- audit -----------------------------------------------------------------------------------------------------------


def audit_record(rec: dict) -> dict | None:
    """A record's points that rest on a reader error, found from its own chain, not by matching: the chain replayed
    with each EXFOR error column as the uncertainty (``chain.replay_columns``) puts every column at the record's
    points, in its units. None if no point rests on a reader error; only angular records read from EXFOR are
    audited (not the Doering table, not merged pointers).

    - reader-only: EXFOR has a reader error and no author error at the point, and neither the Read's error rule nor an
      author-error step made its error;
    - author unused: the record's error (before the floor and any model step) is below 95 % of EXFOR's largest author
      column there.
    """
    from .chain import pre_floor_errors, replay_columns, unruns

    if "deg" not in str(rec.get("x_units", "")).lower():
        return None
    cols = replay_columns(rec)
    if cols is None:
        return None
    pts, columns = cols
    sub = str(rec["EXFORAccessionNumber"])[:8]
    read = rec["chain"][0]
    ds = _data_set(sub, (read.get("args") or {}).get("quantity") or ("Ay" if rec.get("type") == "APower" else ""),
                   columns)
    if ds is None:
        return None
    if any(str(lab).startswith("COS") for lab in ds.labels):  # in cos theta: not audited
        return None
    reader_cols, author_cols, _ = classify(sub, ds)
    n = pts.n
    reader = np.max([columns[lab] for lab in reader_cols if lab in columns] or [np.zeros(n)], axis=0)
    authors = {lab: columns[lab] for lab in author_cols if lab in columns}
    for lab in [lab for lab in authors if lab.startswith("+") and "-" + lab[1:] in authors]:
        authors[lab[1:]] = (authors.pop(lab) + authors.pop("-" + lab[1:])) / 2  # asymmetric: the average, as read
    author = np.max(list(authors.values()) or [np.zeros(n)], axis=0)
    rule = (read.get("args") or {}).get("errors") or {}
    # the Read's rule makes every point's error from the authors' columns, except a PER_PAPER rule at its blank points
    fixed = np.full(n, bool(rule) and rule["rule"] != "per_paper")
    for s in steps_of(rec):
        if s["op"] in ("error_add", "error_set"):
            fixed[unruns(s["idx"]) if isinstance(s["idx"], str) else s["idx"]] = True
    left = (reader > 0) & ~(author > 0) & ~fixed
    # a PERCENT_ERR column is per cent of the value, not in the data's units: the Read's error is it by construction
    unused = (author > 0) & (pre_floor_errors(rec) < 0.95 * author) & (rule.get("rule") != "per_cent")
    if not left.any() and not unused.any():
        return None
    x = np.asarray(rec["data"]["x"], dtype=float)
    return dict(subentry=sub, energy=rec.get("energy"), n_points=n, n_reader_only=int(left.sum()),
                reader_only_angles=x[left].tolist(), author_unused_angles=x[unused].tolist(),
                reader_cols=reader_cols, author_cols=author_cols)
