"""Author-based uncertainties: our best evaluation of the experimental uncertainty of a corpus record.

The corpora come in two kinds. KDUQ, CHUQ and Test are static: they reproduce the published corpora as their
papers' rules curate them, and these corrections never touch them. ELM and sm3 are evaluated: every record passes
through ``correct`` before it is written. ``kduq_evaluated``, ``chuq_evaluated`` and ``test_evaluated`` are copies of
the static corpora with the same corrections (``scripts/apply_author_errors.py``), so a user can choose either. The
evaluation uses the EXFOR entry and the publication, and where the two disagree the publication wins.

No data point may rest on EXFOR's data-point reader (digitisation) uncertainty alone: that is the compilers' estimate
of how precisely they read a point off a published figure, not a measurement uncertainty. What each rule does, and the
publication behind it, is documented in ``docs/AUTHOR_UNCERTAINTIES.md``; the quotes from the papers in
``docs/AUTHOR_UNCERTAINTY_SOURCES.md``. In order, per record:

1. DROP: records with no usable author source of uncertainty (``DROP_FLAGGED``), and ELM's figure digitisations of
   Fulmer et al. that duplicate the authors' tables (``DROP_DUPLICATES``); sets inconsistent with independent data
   (``DROP_INCONSISTENT``) or with units misstated in EXFOR (``DROP_MISCOMPILED``).
2. TABLE: Doering (p,n) to the IAS (EXFOR O0178, digitised from a figure) is replaced by the thesis Table 5
   tabulation, values and errors (``external/doering_1974_table5.csv``). EXFOR points with no table row go with it.
3. AUTHOR: Fricke (O0328) has the authors' errors in a column EXFOR relabelled ERR-T -> ERR-1 in 2023
   (``COLUMN_AUTHOR``); the per-point error becomes EXFOR's reader error (+) that column, filled by interpolation in
   angle where it is blank. For the entries in ``COLUMNS``, whose error columns no label-based rule reads correctly,
   the per-point error is rebuilt from the columns ERR-ANALYS names: reader (+) the authors' per-point columns, and
   the normalisation from the authors' common column. For the entries in ``PER_PAPER``, the uncertainty the paper
   states is added in quadrature at every point whose EXFOR author-error columns are blank.
4. NORM: the authors' normalisation uncertainty where it differs from the record's: of the cross sections
   (``NORM``) or, separately, of the analysing powers (``NORM_AY``, e.g. a beam-polarisation uncertainty).

Which error columns are author or reader columns is read from each subentry's ERR-ANALYS text (``classify``), not
from the labels, which EXFOR has changed between releases. A corrected record carries ``MARK`` in its ``evaluations`` list
and is never corrected twice; each
correction is a step of the record's chain, and the corrections run once, in the evaluation stage
(``serialize.evaluate``).
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from x4i3.exfor_column_parsing import X4ColumnParser

from . import spec, x4text
from .chain import Combine, ErrorAdd, ErrorSet, Norm, Read, apply_to_payload, exfor_units_factor, mark
from .errors import candidate_labels, entry_data_sets

MARK = "author-errors v4"  # docs/AUTHOR_UNCERTAINTIES.md
ROOT = Path(__file__).resolve().parents[2]
DOERING_CSV = ROOT / "external" / "doering_1974_table5.csv"
#: static (tabulated) corpus -> its evaluated copy, for those registered with one (``spec.TABULATED``)
EVALUATED = {name: f"{name}_evaluated" for name, c in spec.TABULATED.items() if c.evaluated_copy}
#: corpora the corrections cover; the static corpora never are
SCOPE = {*spec.ELM_CORPORA, "sm3", *EVALUATED.values()}
#: largest angle difference (deg) at which a record point is the same point as an EXFOR row
ANGLE_TOL = 0.06
#: largest lab -> centre-of-mass angle shift (deg) accepted when matching records to EXFOR rows by position
FRAME_TOL = 8.0  # the relativistic lab -> CM map (12-10) moves p + 12C at 65 MeV by up to 5.2 deg

# -- 1. drops -------------------------------------------------------------------------------------------------------

#: subentries removed from every evaluated corpus: no author statement of the per-point uncertainty could be found
#: (no paper available, or the paper gives none), so the data would rest on the reader error alone.
DROP_FLAGGED = {
    "F1173002", "O0079006", "O0083016", "O0083019", "O0225146", "O0254009", "O0254010", "O0259002",
    "O0272002", "O0370002", "O0372013", "O0372014", "O0382002", "O0384002", "O0384003", "O0387002",
    "O0446002", "O0446003", "O0458004", "O0553004", "O0553006", "O0553010", "O0553014", "O0580002",
    "O1103004", "O1103006", "O1103012", "O1103014", "O1109002", "O1109004", "O1109005", "O1109006", "O1109008",
    "O1199008", "O1199009",
    # entering ELM with its 0 MeV window and 112Sn (2026-10-14); EXFOR only, the publications not checked
    "F1407013", "O1823002", "F0930002",
    # entering ELM with the rotor rule (Kyle 12-11): Bane et al., NPA 116, 580 (1968), 42Ca / 44Ca(p,p) at 22.85 MeV,
    # STATUS CURVE (CAJaD), DATA-ERR "data-point reader uncertainty"; EXFOR only, the publication not checked
    "O0440002", "O0440004",
}
#: Fulmer et al. 61.4 MeV elastic is in EXFOR twice: figure digitisations (STATUS CURVE, reader errors only) and the
#: authors' tables (O0211012/015/016/017). ELM carried both; the digitisations are removed, and only the tables kept.
#: Van Oers et al. 208Pb(p,p) 21-47.3 MeV is in EXFOR twice: figure digitisations with a flat 6 % reader error
#: (O0287004-010) and the tabulated data with per-point author errors from B. Clark's collection (O0287011-017, the
#: version sm3 uses). ELM carried both at all seven energies (found by the elm_lane data audit, 2026-10-14).
DROP_DUPLICATES = {"O0211004", "O0211007", "O0211008", "O0211009",
                   "O0287004", "O0287005", "O0287006", "O0287007", "O0287008", "O0287009", "O0287010"}
#: EXFOR entries (5 characters) or subentries (8) removed from every evaluated corpus as inconsistent -> reason
DROP_INCONSISTENT = {
    "14662004": ("dropped as inconsistent (2026-10-14): Pruitt, thesis (2019), 124Sn(n,n) 11 MeV lies 1.4-2.5x above "
                 "Rapaport et al. (10817010) at the same energy and 1.57x KD03 (median), while Pruitt's own 17 MeV set "
                 "(14662005) agrees with KD03 (0.95); neither TALYS compound elastic (0.003 mb) nor the 2+ inelastic "
                 "(2-5 mb/sr vs a 12-110 mb/sr excess) accounts for it; 10 % errors on both sets leave chi2 46/16"),
    "C0622": ("dropped as inconsistent (elm_lane data audit, 2026-10-14): Moyer, Finlay et al., NPA 352, 221 (1981) "
              "92Mo(p,p) 25-45 MeV quotes 0.1-0.7 % errors with no normalisation, departs 1.4-2.5x from both KD03 and "
              "the ELM-Lane prior centre away from forward angles, and is ~2x off D0295010 at 30 MeV"),
}

#: EXFOR entries (5 characters) or subentries (8) removed from every evaluated corpus because EXFOR misstates the
#: data's units -> reason
DROP_MISCOMPILED = {
    "F1127": ("dropped as miscompiled in EXFOR (elm_lane data audit, 2026-10-15): Guzhovskii et al., Izv. AN SSSR "
              "37, 1880 (1973), 118-124Sn(p,p) 6.5-7.5 MeV, sigma/sigma_Ruth tabulated as NO-DIM 1014, 985, ... "
              "below the Coulomb barrier, i.e. per mille: 1000x KD03 at every point (log offset -6.9)"),
}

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
}

#: entry -> the EXFOR column holding the authors' per-point errors, read as absolute in the data's units whatever its
#: unit label. Fricke et al., PR 156 (1967) 1207: the authors' bars ("relative probable errors which include
#: statistical errors and the uncertainty in background subtraction") are ERR-1, relabelled from ERR-T in 2023 and
#: labelled PER-CENT although the values are absolute.
COLUMN_AUTHOR = {"O0328": "ERR-1", "O0484": "ERR-S"}
#: entry -> what the COLUMN_AUTHOR column is (the per-record note)
COLUMN_AUTHOR_WHY = {
    "O0328": "the authors' errors; relabelled from ERR-T in 2023, absolute in data units",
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
    "E0243005": (["ERR-T"], [], "ERR-T is the total Delta P (relative (+) the normalisation at 47.5 deg), DATA-ERR its "
                                "relative part (Kato et al., NIM 169 (1980) 589, Table 2)"),
}
#: subentry -> (column, why): an error column EXFOR labels with the data's units but which holds per-cent values; the
#: per-point error is that column / 100 x |y|
PERCENT_ERR = {
    "C0826002": ("DATA-ERR", "Alarcon et al., PRC 31, 697 (1985), 34S(p,p) 29.8 MeV: DATA-ERR filed as MB/SR but the "
                 "values are per cent (14.5, 11.1, ..., 9.1 against 1867 ... 0.33 mb/sr; read as mb/sr the error "
                 "reaches 2700 % at 121 deg) (ELM-light review, 2026-11-11)"),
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

#: entry or subentry -> the authors' normalisation uncertainty (fraction) of the cross sections, applied where it
#: differs from the record's; never to analysing powers
NORM = {
    "O0178": (float(np.hypot(0.10, 0.05)), "Doering: neutron-detection efficiency about 10 % (+) target thickness, "
              "beam integration and neutron attenuation, less than 5 %"),
    "O0328": (float(np.hypot(0.02, 0.05)), "Fricke: ERR-2 current integration 2 % (+) ERR-3 target thickness 5 %"),
    "O0239": (0.10, "Lombardi: 10 % (Rutherford normalisation at 4 MeV)"),
    "O0300": (0.08, "Kwiatkowski & Wall: absolute accuracy better than 8 %"),
    "O0211012": (float(np.hypot(0.05, 0.10)), "Fulmer: thickness 5 % (+) charge collection 10 %"),
    "O0211015": (float(np.hypot(0.05, 0.10)), "Fulmer: thickness 5 % (+) charge collection 10 %"),
    "O0211016": (float(np.hypot(0.05, 0.10)), "Fulmer: thickness 5 % (+) charge collection 10 %"),
    "O0211017": (float(np.hypot(0.05, 0.10)), "Fulmer: thickness 5 % (+) charge collection 10 %"),
    "O1242": (0.07, "Guratzsch: absolute-value error 7 % (thickness, enrichment, geometry, current), Table 1"),
    "F0996": (0.10, "Hulubei: accuracy of the absolute cross sections 10 %"),
    "D0049": (0.11, "Carlson et al., NPA 249 (1975) 29, p.36: error bars are relative only; absolute cross sections "
              "+-11 %"),
    "C0826002": (0.10, "Alarcon et al., PRC 31, 697 (1985): normalised to an optical-model value calculated at "
                 "15 deg (EXFOR MONITOR ... CALC), no absolute uncertainty given: 10 % (ELM-light review, 2026-11-11)"),
    "D0049035": (0.25, "Carlson et al., NPA 249 (1975) 29, p.36: absolute cross sections +-25 % for 208Pb"),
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
    "O0328": (0.018, "Fricke: beam polarisation (27.4 +- 0.5) %, including the uncertainty in P_C"),
    "O1367": (0.029, "Wienhard: beam polarisation 69 % +- 2 %"),
    "O0484": (0.09, "Prior: absolute beam-polarisation uncertainty < 0.05 at beam polarisations 0.4-0.7 (7-12 %)"),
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
    cands = candidate_labels(labels)
    reader = [lab for lab in cands if x4text.is_reader(lab, desc)]
    systematic = [lab for lab in cands if lab not in reader and lab != forced and (
        is_common(lab, subentry)
        or (re.match(r"ERR-\d", lab) and len({r[labels.index(lab)] for r in ds.data}) == 1))]
    author = [lab for lab in cands if lab not in reader and lab not in systematic]
    return reader, author, systematic


@dataclass
class ExforPoints:
    """The rows of one EXFOR subentry at one energy; uncertainties absolute, in the units of ``data``."""

    angles: np.ndarray
    data: np.ndarray
    reader: np.ndarray  # the largest reader column (zero where blank)
    author: dict[str, np.ndarray]  # author columns (zero where blank)
    reader_cols: list[str]
    systematic: dict[str, np.ndarray] | None = None  # common (normalisation-type) columns
    #: EXFOR's DATA unit -> the canonical one exfor_tools reads (barns/ster, no-dim): x4i3's own conversion, which the
    #: record's chain does not hold (its Read starts from the converted values), e.g. 1e-3 for MB/SR
    to_canonical: float = 1.0

    @property
    def has_author(self) -> np.ndarray:
        return np.any([v > 0 for v in self.author.values()], axis=0) if self.author else np.zeros(len(self.angles), bool)


def _absolute(ds, label, rows, dat, as_absolute=False):
    i = list(ds.labels).index(label)
    vals = np.array([r[i] if r[i] is not None else 0.0 for r in rows], dtype=float)
    if "PER-CENT" in ds.units[i].upper() and not as_absolute:
        vals = vals / 100 * np.abs(dat)
    return vals


def _blocks(subentry: str) -> list:
    """The x4i3 data sets of a subentry; empty if the entry cannot be parsed."""
    try:
        return [d for k, d in entry_data_sets(subentry[:5]).items() if k[1] == subentry[:8]]
    except Exception:  # noqa: BLE001  (entries x4i3 cannot parse)
        return []


def data_unit_factor(unit) -> float:
    """The factor x4i3 (``X4ColumnParser.getConversion``, which exfor_tools' Read uses) applies to a DATA column in
    ``unit`` to reach the canonical units (B/SR, MB/SR, MICRO-B/SR -> barns/ster; NO-DIM -> no-dim); 1 if unknown."""
    return float(X4ColumnParser.getConversion(None, str(unit))[0])


def energy_column(ds) -> tuple[int | None, float]:
    """(index of the EN column or None, factor converting it to MeV)."""
    labels = list(ds.labels)
    if "EN" not in labels:
        return None, 1.0
    i = labels.index("EN")
    unit = str(ds.units[i]).upper()
    if unit not in x4text.TO_MEV:
        raise ValueError(f"EN in unknown unit {ds.units[i]!r}")
    return i, x4text.TO_MEV[unit]


def rows_at(ds, energy: float | None) -> list:
    """The data set's rows at ``energy`` in MeV: those at exactly that energy if any (to 1e-9 relative), else those
    within 0.1 %; all rows if None or the set has no EN column. Exact first: an excitation-function table can hold a
    neighbouring energy inside 0.1 % at the same angle (C0733003: 145 deg at 6.134 and at 6.14 MeV), which matched
    the record's angle first."""
    en, to_mev = energy_column(ds)
    if energy is None or en is None:
        return list(ds.data)
    tol = 1e-3
    if any(r[en] is not None and abs(r[en] * to_mev - energy) <= 1e-9 * max(1.0, energy) for r in ds.data):
        tol = 1e-9
    return [r for r in ds.data if r[en] is None or abs(r[en] * to_mev - energy) <= tol * max(1.0, energy)]


def is_polarisation(ds) -> bool:
    """A polarisation data set (REACTION quantity POL/DA, e.g. ``POL/DA,,ANA``), not a cross section (DA, or DA,RTH:
    a ratio to Rutherford, dimensionless like an analysing power)."""
    try:
        return str(ds.reaction[0].quantity[0]).startswith("POL")
    except (AttributeError, IndexError, TypeError):
        return False


def best_data_set(subentry: str, energy: float | None, x=None, is_ay: bool | None = None):
    """(x4i3 data set, its ``ExforPoints``) of an EXFOR subentry at ``energy`` (all rows if None), or None if it
    cannot be read or has no angle and data columns (e.g. given in cos(theta)). When the subentry holds several data
    sets, the one whose angles match ``x`` best; ``is_ay`` True keeps only polarisation (analysing-power) data
    sets, False only the others (``is_polarisation``)."""
    blocks = _blocks(subentry)
    best = None
    for ds in blocks:
        labels = list(ds.labels)
        ang = next((i for i, l in enumerate(labels) if l.startswith("ANG") and "ERR" not in l and "RSL" not in l
                    and l != "ANG-NRM"), None)
        dat = next((i for i, l in enumerate(labels) if l.startswith("DATA") and "ERR" not in l), None)
        if ang is None or dat is None:
            continue
        if is_ay is not None and is_polarisation(ds) != is_ay:
            continue
        rows = rows_at(ds, energy)
        angles = np.array([r[ang] for r in rows], dtype=float)
        data = np.array([r[dat] if r[dat] is not None else 0.0 for r in rows], dtype=float)
        reader_cols, author_cols, sys_cols = classify(subentry, ds)
        forced = COLUMN_AUTHOR.get(subentry[:5])
        # several reader columns are alternatives (e.g. O0124: one per figure the points were read from), not parts
        reader = np.max([_absolute(ds, lab, rows, data) for lab in reader_cols] or [np.zeros(len(rows))], axis=0)
        author = {lab: _absolute(ds, lab, rows, data, as_absolute=(lab == forced)) for lab in author_cols}
        for lab in [lab for lab in author if lab.startswith("+") and "-" + lab[1:] in author]:
            author[lab[1:]] = (author.pop(lab) + author.pop("-" + lab[1:])) / 2  # asymmetric: the average
        systematic = {lab: _absolute(ds, lab, rows, data) for lab in sys_cols}
        pts = ExforPoints(angles, data, reader, author, reader_cols, systematic, data_unit_factor(ds.units[dat]))
        score = 0 if x is None else int((match(x, angles) >= 0).sum())
        if best is None or score > best[0]:
            best = (score, ds, pts)
    return best[1:] if best else None


def exfor_points(subentry: str, energy: float | None, x=None, is_ay: bool | None = None) -> ExforPoints | None:
    """The rows of an EXFOR subentry at ``energy``, from ``best_data_set``; None if it cannot be read."""
    found = best_data_set(subentry, energy, x, is_ay)
    return found[1] if found else None


def match(x, ex_angles, y=None, ex_data=None) -> np.ndarray:
    """Index of the EXFOR row at each record angle, or -1.

    Rows match on angle (within ``ANGLE_TOL``). Where several EXFOR rows share an angle (22987002: 56Fe(n,n) at
    96 MeV has two rows at 33.6 deg, 40.2 and 36.9 mb/sr), each record point there takes its own row, by value
    (``y`` against ``ex_data``), then by order: as many points as rows pair by rank of value; fewer points take the
    row closest in value, EXFOR's scaled by the ratio at the nearest point matched without ambiguity. No row is
    taken twice; without values the rows go in order. Records of EXFOR data given in the laboratory frame carry
    centre-of-mass angles, which match no row; such a record is matched row by row instead, provided it has as many
    points as EXFOR, in the same order, and no angle moved by more than ``FRAME_TOL``.
    """
    x = np.asarray(x, dtype=float)
    ex_angles = np.asarray(ex_angles, dtype=float)
    out = np.full(len(x), -1)
    groups: dict[float, list[int]] = {}  # an angle EXFOR repeats -> the record points matched to it
    if len(ex_angles):
        for k, xi in enumerate(x):
            j = int(np.argmin(np.abs(ex_angles - xi)))
            if abs(ex_angles[j] - xi) < ANGLE_TOL:
                out[k] = j
                if np.sum(ex_angles == ex_angles[j]) > 1:
                    groups.setdefault(float(ex_angles[j]), []).append(k)
    valued = y is not None and ex_data is not None
    if valued:
        y, ex_data = np.asarray(y, dtype=float), np.asarray(ex_data, dtype=float)
    shared = [k for ks in groups.values() for k in ks]
    single = [k for k in range(len(x)) if out[k] >= 0 and k not in shared]
    for angle, ks in groups.items():
        rows = [int(j) for j in np.flatnonzero(ex_angles == angle)]
        if not valued:
            pairs = zip(ks, rows)
        elif len(ks) == len(rows):
            pairs = zip(sorted(ks, key=lambda k: (y[k], k)), sorted(rows, key=lambda j: (ex_data[j], j)))
        else:
            near = [k for k in single if ex_data[out[k]] != 0]
            pairs, taken = [], set()
            for k in ks:
                scale = 1.0
                if near:
                    n = min(near, key=lambda m: abs(x[m] - x[k]))
                    scale = y[n] / ex_data[out[n]]
                free = [j for j in rows if j not in taken]
                if free:  # more record points than rows at this angle: the rest keep the nearest row
                    j = min(free, key=lambda j: (abs(y[k] - scale * ex_data[j]), j))
                    pairs.append((k, j))
                    taken.add(j)
        for k, j in pairs:
            out[k] = j
    if (out < 0).any() and len(x) == len(ex_angles):
        order = np.argsort(ex_angles, kind="stable")
        if np.all(np.diff(x) > 0) and np.all(np.abs(x - ex_angles[order]) < FRAME_TOL):
            return order
    return out


def unit_factor(p: ExforPoints, idx, y, is_ay, payload: dict, x=None) -> tuple[np.ndarray, np.ndarray]:
    """(factor, consistent): EXFOR absolute uncertainties at rows ``idx`` times ``factor`` are in the units of the
    record ``payload`` (values ``y`` at its angles ``x``, default all its points); ``consistent`` marks the points
    whose value is EXFOR's.

    The factor is exact: EXFOR's DATA unit to the canonical one (``ExforPoints.to_canonical``, x4i3's conversion at
    the Read) times the record's chain (``chain.exfor_units_factor``: unit scales, the solid-angle Jacobian of
    lab-frame values, the ratio to Rutherford), at the record's angles. Point fixes (``elm.POINT_FIXES``, e.g.
    12701005 by 10) are not in it: such a value keeps EXFOR's absolute error, converted like its neighbours. A point
    is consistent where its value is within a factor 3 of EXFOR's value times the factor (analysing powers: absolute
    in both, factor 1, consistent where the values agree)."""
    y = np.asarray(y, dtype=float)
    ex = p.data[idx]
    if is_ay:
        return np.ones(len(y)), np.abs(y - ex) <= np.maximum(1e-3, 0.01 * np.abs(ex))
    factor = exfor_units_factor(payload, np.asarray(payload["data"]["x"] if x is None else x, dtype=float))
    if factor is None:
        raise ValueError(f"{payload.get('EXFORAccessionNumber')}: no EXFOR read in the chain to take the units from")
    factor = p.to_canonical * factor
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = np.abs(np.log(np.abs(y) / (np.abs(ex) * factor))) <= np.log(3.0)
    return factor, ok


def to_record(vals, p: ExforPoints, idx, y, is_ay, payload: dict) -> np.ndarray:
    """EXFOR absolute uncertainties at rows ``idx``, in the units of the record ``payload`` (``unit_factor``)."""
    return np.asarray(vals, dtype=float) * unit_factor(p, idx, y, is_ay, payload)[0]


def audit_record(rec: dict) -> dict | None:
    """A corpus record's points that rest on a reader error: None if there are none, ``{"error": ...}`` if its
    subentry cannot be read. Only angular distributions are audited; counts and angles are the record's.

    - reader-only: EXFOR has a reader error and no author error at the point;
    - author unused: EXFOR has one, but the record's error is less than 95 % of it (the curation took another
      column). Points whose value is not EXFOR's, or whose angle the record repeats, cannot be checked;
    - unmatched: record points at no EXFOR angle (e.g. the Doering table's own angles). They cannot be cleared, so
      when EXFOR has reader-only rows they count as reader-only.
    """
    if "deg" not in str(rec.get("x_units", "")).lower():
        return None
    sub = str(rec["EXFORAccessionNumber"])
    is_ay = rec.get("type") == "APower"
    x = np.asarray(rec["data"]["x"], dtype=float)
    p = exfor_points(sub, rec.get("energy"), x, is_ay)
    if p is None:
        if _blocks(sub):  # readable, but not in angle (e.g. cos theta)
            return None
        return dict(subentry=sub, error="EXFOR subentry not readable")
    idx = match(x, p.angles, rec["data"]["y"], p.data)
    hit = idx >= 0
    reader_rows = ~p.has_author if p.reader_cols else np.zeros(len(p.angles), bool)
    mask = np.zeros(len(x), bool)
    mask[hit] = reader_rows[idx[hit]]
    if reader_rows.any():
        mask |= ~hit
    unused = []
    if p.author and hit.all() and sub[:8] not in doering_table():
        y = np.asarray(rec["data"]["y"], dtype=float)
        factor, ok = unit_factor(p, idx, y, is_ay, rec)
        ok &= np.array([np.sum(x == v) == 1 for v in x])
        if sub[:8] in PERCENT_ERR:  # the column is per cent of the value (PERCENT_ERR), not in the data's units
            author = p.author[PERCENT_ERR[sub[:8]][0]][idx] / 100.0 * np.abs(y)
        else:
            author = np.max(list(p.author.values()), axis=0)[idx] * factor
        ye = np.asarray(rec["data"]["y_err"], dtype=float)
        unused = [float(x[k]) for k in np.flatnonzero(ok & (ye < 0.95 * author))]
    if not mask.any() and not unused:
        return None
    return dict(subentry=sub, energy=rec.get("energy"), n_points=len(x), n_reader_only=int(mask.sum()),
                reader_only_angles=[float(a) for a in x[mask]], unmatched_angles=[float(a) for a in x[~hit]],
                author_unused_angles=unused, reader_cols=p.reader_cols, author_cols=list(p.author),
                corrected=MARK in (rec.get("evaluations") or []))


def _fill(th, known):
    """Interpolate known values (NaN = unknown) linearly in angle; flat beyond the first and last known point."""
    ok = ~np.isnan(known)
    if not ok.any():
        raise ValueError("no known value to interpolate from")
    return np.interp(th, th[ok], known[ok])


# -- application ----------------------------------------------------------------------------------------------------


@lru_cache(maxsize=1)
def doering_table() -> dict[str, list[tuple[float, float, float]]]:
    """subentry -> [(c.m. angle deg, cross section mb/sr, relative error %)] from the thesis Table 5."""
    out = {}
    with open(DOERING_CSV) as f:
        for r in csv.DictReader(line for line in f if not line.startswith("#")):
            out.setdefault(r["exfor_subentry"], []).append(
                (float(r["theta_cm_deg"]), float(r["dsdo_mb_sr"]), float(r["err_pct"])))
    return {k: sorted(v) for k, v in out.items()}


def _set_errors(payload: dict, new, idx=None, **kw) -> None:
    """ErrorSet: the record's uncertainties at ``idx`` (default every point) become ``new`` there (``new`` given at
    every point)."""
    ye = np.asarray(payload["data"]["y_err"], dtype=float)
    idx = np.arange(ye.size) if idx is None else np.flatnonzero(idx)
    apply_to_payload(payload, ErrorSet(idx=idx.tolist(), values=np.asarray(new, dtype=float)[idx].tolist(),
                                       before=ye[idx].tolist(), stage="evaluate", **kw))


def _set_norm(payload: dict, val: float, why: str) -> None:
    before = float(payload["data"].get("systematic_normalization_error") or 0.0)
    apply_to_payload(payload, Norm(to=val, before=before, stage="evaluate", reason=why))


def _matched(sub, x, energy, is_ay=None, y=None):
    p = exfor_points(sub, energy, x, is_ay)
    if p is None:
        raise ValueError(f"{sub} at {energy} MeV: EXFOR subentry not readable")
    idx = match(x, p.angles, y, p.data)
    if (idx < 0).any():
        raise ValueError(f"{sub} at {energy} MeV: record angles {list(np.asarray(x)[idx < 0])} not found in EXFOR")
    return p, idx


def drop_reason(subentry: str, corpus: str) -> str | None:
    """Why a subentry is removed from a corpus (angular and integral sectors alike), or None if it is kept. First the
    review-F rules (``decisions.EXFOR_ERRORS``; EXFOR STATUS SPSDD in ``decisions.SPSDD_DROP_CORPORA``), then the
    reader-error cleaning (section 1)."""
    if corpus not in SCOPE:
        return None
    from . import decisions

    sub = str(subentry)[:8]
    if sub in decisions.EXFOR_ERRORS:
        return decisions.EXFOR_ERRORS[sub]
    if corpus in decisions.SPSDD_DROP_CORPORA:
        sup, by = x4text.superseded(sub)
        if sup:
            return ("superseded in EXFOR (STATUS SPSDD, "
                    + (f"superseded by {by}" if by else "the superseding subentry not named") + "): dropped (review F "
                    "item 3, decisions.SPSDD_DROP_CORPORA)")
    if subentry[:8] in DROP_FLAGGED:
        return ("dropped in reader-error cleaning: no author uncertainty source, data rest on the EXFOR reader "
                "error (docs/AUTHOR_UNCERTAINTIES.md, section 6)")
    if subentry[:8] in DROP_DUPLICATES:
        return ("dropped in reader-error cleaning: figure digitisation duplicating the authors' table "
                "(docs/AUTHOR_UNCERTAINTIES.md, section 6)")
    for key in (subentry[:8], subentry[:5]):
        if key in DROP_INCONSISTENT:
            return DROP_INCONSISTENT[key]
        if key in DROP_MISCOMPILED:
            return DROP_MISCOMPILED[key]
    return None


def _sys_column(subentry: str, label: str) -> tuple[np.ndarray, np.ndarray] | None:
    """(energy MeV, relative value) of an EXFOR column of an energy distribution, sorted by energy."""
    for ds in _blocks(subentry):
        labels = list(ds.labels)
        en, to_mev = energy_column(ds)
        if en is None or label not in labels or "DATA" not in labels:
            continue
        i, j = labels.index(label), labels.index("DATA")
        rows = [r for r in ds.data if r[en] is not None and r[j] and r[i] is not None]
        e = np.array([r[en] * to_mev for r in rows])
        rel = np.array([r[i] / 100 if "PER-CENT" in ds.units[i].upper() else r[i] / r[j] for r in rows])
        order = np.argsort(e)
        return e[order], rel[order]
    return None


def _correct_integral(payload: dict, sub: str, entry: str) -> dict:
    """3e. an energy distribution's per-point systematic column; 4. its normalisation."""
    data, changed = payload["data"], False
    if entry in SYS_COLUMN:
        label, cite = SYS_COLUMN[entry]
        col = _sys_column(sub, label)
        if col is None:
            raise LookupError(f"{sub}: no {label} column in EXFOR")
        x, y = np.asarray(data["x"], float), np.asarray(data["y"], float)
        rel = np.interp(x, *col)  # matched energies, or interpolated where the record was rebinned
        apply_to_payload(payload, ErrorAdd(idx=list(range(x.size)), added=(rel * np.abs(y)).tolist(),
                                           before=list(data["y_err"]), reason=f"EXFOR {label}: {cite}"))
        changed = True
    for key in (sub, entry):
        if key in NORM:
            val, why = NORM[key]
            if abs(float(data.get("systematic_normalization_error") or 0.0) - val) > 1e-9:
                _set_norm(payload, val, why)
                changed = True
            break
    if changed:
        mark(payload, MARK)
    return payload


def correct(payload: dict, corpus: str) -> dict | None:
    """The corrected payload, or None if the record is dropped. Applied once, in the evaluation stage
    (``serialize.evaluate``); each change is a step of the record's chain. A record already corrected (``MARK``), or
    an ELM record already through the ELM evaluation (which runs after this step), is returned unchanged."""
    marks = payload.get("evaluations") or []
    if corpus not in SCOPE or MARK in marks or "elm-evaluation v1" in marks:
        return payload
    sub = str(payload.get("EXFORAccessionNumber", ""))[:8]
    entry = sub[:5]
    if drop_reason(sub, corpus):
        return None
    if "deg" not in str(payload.get("x_units", "")).lower():  # energy distributions: sections 3e and 4 only
        if "normalization_components" in payload:
            # classified column by column by the integral curation (integral_curate.classify_errors, which holds
            # the rules of NORM / SYS_COLUMN for these sets): applying them again would count them twice
            return payload
        return _correct_integral(payload, sub, entry)
    data = payload["data"]
    x = np.asarray(data["x"], dtype=float)
    y = np.asarray(data["y"], dtype=float)
    ye = np.asarray(data["y_err"], dtype=float)
    is_ay = payload.get("type") == "APower"
    energy = payload.get("energy")
    changed = False

    if sub in doering_table():  # 2. the thesis tabulation
        scale = 1e-3 if payload.get("y_units") == "b/sr" else 1.0
        table = Read(source="doering", args={"subentry": sub, "scale": scale})
        apply_to_payload(payload, Combine(how="replace", inputs=[[table.to_dict()]], stage="evaluate",
                                          reason="Doering thesis (MSU 1974) Table 5"))
        changed = True
    elif sub in PERCENT_ERR:  # 3. an error column in per cent, labelled with the data's units
        label, why = PERCENT_ERR[sub]
        p, idx = _matched(sub, x, energy, is_ay, y)
        pct = p.author[label][idx]
        if not (pct > 0).all():
            raise ValueError(f"{sub} at {energy} MeV: no {label} at {list(x[pct <= 0])} deg")
        _set_errors(payload, pct / 100.0 * np.abs(y), source=f"EXFOR {label} as per cent", reason=why)
        changed = True
    elif entry in COLUMN_AUTHOR:  # 3a. the authors' column, filled where blank
        p, idx = _matched(sub, x, energy, is_ay, y)
        col = p.author[COLUMN_AUTHOR[entry]][idx]
        reader = p.reader[idx]
        if not is_ay:  # relative to the data, so the record's units do not matter
            ex_y = np.abs(p.data[idx])
            col, reader = col / ex_y, reader / ex_y
        known = np.where(col > 0, col, np.nan)
        author = _fill(x, known)
        new = np.hypot(reader, author) * (1.0 if is_ay else np.abs(y))
        _set_errors(payload, new, source=f"EXFOR reader (+) {COLUMN_AUTHOR[entry]}", reason=COLUMN_AUTHOR_WHY[entry])
        changed = True
    elif columns_rule(sub):  # 3b. the columns ERR-ANALYS names
        per_point, norm_cols, why = columns_rule(sub)
        p, idx = _matched(sub, x, energy, is_ay, y)
        author = np.sqrt(sum(p.author[lab][idx] ** 2 for lab in per_point))
        if not (author > 0).all():
            raise ValueError(f"{sub} at {energy} MeV: no {'+'.join(per_point)} at "
                             f"{list(x[author <= 0])} deg")
        new = to_record(np.hypot(p.reader[idx], author), p, idx, y, is_ay, payload)
        # a record already carrying these columns (to rounding, or from a source with slightly different values,
        # e.g. Test's 22987) is left as it is
        if not np.allclose(new, ye, rtol=0.05, atol=0):
            _set_errors(payload, new, source="EXFOR " + " (+) ".join(p.reader_cols + per_point), reason=why)
            changed = True
        if norm_cols:
            rel = [p.systematic[lab][idx] / np.abs(p.data[idx]) for lab in norm_cols]
            if any(np.ptp(r) > 1e-6 for r in rel):
                raise ValueError(f"{sub}: normalisation columns {norm_cols} are not constant")
            norm = float(np.sqrt(sum(r[0] ** 2 for r in rel)))
            if abs(float(data.get("systematic_normalization_error") or 0.0) - norm) > 1e-9:
                _set_norm(payload, norm, f"EXFOR {' (+) '.join(norm_cols)} (ERR-ANALYS: {why})")
                changed = True
    elif entry in PER_PAPER:  # 3c. the paper's statement where EXFOR has no author error
        rule, cite = PER_PAPER[entry]
        try:
            p, idx = _matched(sub, x, energy, is_ay, y)
        except ValueError:
            p = exfor_points(sub, energy, None, is_ay)
            if p is None or p.author:
                raise
            # record angles not EXFOR's (e.g. an excitation function at lab angles, unrolled to c.m. angular
            # distributions: Wienhard, O1367002) and no author column at all: the record's error is the reader's
            p, idx = None, None
        if p is None:
            blank, reader, exfor_author = np.ones(len(x), bool), ye.copy(), np.zeros(len(x))
        else:
            blank = ~p.has_author[idx]
            # EXFOR's reader error, not the record's y_err: the record may already hold an author error EXFOR files
            # as a constant ERR-n column (e.g. O0253 ERR-1 "relative uncertainties" 2 %), which would count twice
            reader = to_record(p.reader[idx], p, idx, y, is_ay, payload)
            # where EXFOR has the authors' error the record must carry it (the curation may have taken the reader's)
            exfor_author = to_record(np.max(list(p.author.values()) or [np.zeros(len(p.angles))], axis=0)[idx],
                                     p, idx, y, is_ay, payload)
        low = ~blank & (ye < 0.95 * exfor_author)
        new = ye.copy()
        if blank.any():
            author = rule(x, y, is_ay, payload.get("target", ""))
            new[blank] = np.hypot(reader[blank], author[blank])
            _set_errors(payload, new, blank, source="reader (+) the paper's author error", reason=cite)
        if low.any():
            new[low] = np.hypot(reader[low], exfor_author[low])
            _set_errors(payload, new, low, source="reader (+) EXFOR's author error")
        if blank.any() or low.any():
            changed = True

    if sub in TOTAL and not is_ay:  # 3d. the authors' total where EXFOR files only a part of it
        rule, cite = TOTAL[sub]
        total = rule(x, y, is_ay, payload.get("target", ""))
        cur = np.asarray(data["y_err"], dtype=float)
        if np.any(total > cur):
            _set_errors(payload, np.maximum(cur, total), total > cur, source="the authors' total", reason=cite)
            changed = True

    # 4. normalisation: cross-section figures (target thickness, beam integration, efficiency) cancel in an analysing
    # power, which has its own scale (the beam polarisation)
    norms = NORM_AY if is_ay else NORM
    for key in (sub, entry):
        if key in norms:
            val, why = norms[key]
            if abs(float(data.get("systematic_normalization_error") or 0.0) - val) > 1e-9:
                _set_norm(payload, val, why)
                changed = True
            break

    if changed:
        mark(payload, MARK)
    return payload


def apply(records, corpus: str, sector: str):
    """Correct a sector's records (serialize.Record) before writing; drops removed."""
    out = []
    for r in records:
        p = correct(r.payload, corpus)
        if p is not None:
            r.payload = p
            out.append(r)
    return out
