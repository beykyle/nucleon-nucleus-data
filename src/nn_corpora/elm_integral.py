"""ELM angle-integrated sectors: the curation decisions, as data, each with its reason.

sigma_tot(n) (``neutron_total``), sigma_R(p) on the target nucleus (``proton_reaction``) and sigma_R(p) measured in
inverse kinematics, a rare-isotope beam on a hydrogen target (``proton_reaction_inverse``), for the ELM (Z >= 20)
and ELM-light (Z <= 18) corpora. The route is the one of the other ELM sectors: an EXFOR query
(:mod:`nn_corpora.integral_curate`, re-exported by :mod:`nn_corpora.elm_curate`) plus the recorded judgements here,
applied in a readable order by the notebooks ``notebooks/elm/{neutron_total,proton_reaction,
proton_reaction_inverse}.ipynb``. Design and decisions: ``docs/ELM_INTEGRAL_CURATION_DESIGN.md`` (Kyle 12-09,
section 11); stage-4 plan ``elm/calibrations/consolidation/08_S4_DATA_PLAN.md`` item D-5.

Nothing here rescales a measured value. Every drop, flag, error role and normalisation has a reason string; the
curation reports each one it applies (``IntegralResult``), and a decision that matches nothing is reported as unused.
"""
from __future__ import annotations

import numpy as np

from . import spec

# ---------------------------------------------------------------------------
# Scope
# ---------------------------------------------------------------------------

SECTORS = ("neutron_total", "proton_reaction", "proton_reaction_inverse")
#: curated up to this lab energy (MeV; MeV per nucleon in inverse kinematics), decision 9
E_MAX = 300.0
#: the calibration windows stay at 200 MeV until the D-6 checks pass (decision 9); recorded, not applied here
CALIBRATION_E_MAX = 200.0

#: EXFOR index codes (projectile, reactions) of the forward sectors. P,TOT (widths, attenuation) is screened, not
#: curated: it is not a reaction cross section.
FORWARD_REACTIONS = {
    "neutron_total": ("N", ("N,TOT",)),
    "proton_reaction": ("P", ("P,NON", "P,R", "P,ABS", "P,INT", "P,TOT")),
}
#: reaction codes of a curated quantity (the rest are screened with a reason)
CURATED_PROCESSES = {"neutron_total": {"TOT"}, "proton_reaction": {"NON", "R", "ABS", "INT"},
                     "proton_reaction_inverse": {"NON", "R", "ABS", "INT"}}
#: EXFOR quantity codes taken: the measured cross section only (design section 6)
ACCEPTED_QUANTITIES = {("SIG",), ("SIG", "EXP")}
#: why the other quantity modifiers are not taken
QUANTITY_REASONS = {
    "AV": "an average over an energy interval or spectrum (SIG,AV), not the cross section at an energy",
    "RAW": "uncorrected (SIG,RAW: e.g. not corrected for self-shielding or resolution)",
    "SPA": "spectrum-averaged (SPA)",
    "MXW": "Maxwellian-averaged (MXW)",
    "CALC": "calculated (CALC), not measured",
    "DERIV": "derived (DERIV) from other measured quantities",
    "PAR": "partial (PAR): a channel, not the total/reaction cross section (e.g. F1089011 18O(p,non) is inelastic)",
    "TMP": "temperature-dependent (TMP)",
    "FIS": "fission-weighted (FIS)",
    "MSC": "miscellaneous (MSC) qualifier; the entry text gives a non-standard meaning",
    "RES": "resonance (RES) quantity",
    "FST": "fast-neutron (FST) average",
    "FCT": "multiplied by a factor (FCT)",
}

#: subentry -> reason: a quantity code outside ACCEPTED_QUANTITIES taken on an explicit decision
QUANTITY_EXCEPTIONS: dict[str, str] = {
    "E2616005": ("136Xe + p at 168 MeV/u (Sun et al., RIKEN), coded SIG,DERIV: sigma_R derived by the authors from "
                 "their measured isotope-production cross sections; included by Kyle's decision 1 (12-09)"),
}

#: the (beam nucleus) entries of the inverse-kinematics sector (decision 1): de Vismes (GANIL), RIKEN B/Be/C/Li/Ne/F
#: and 136Xe. Other inverse-kinematics data (TCC charge-changing, WID, D0643/E2012 at 800-900 MeV/u) are screened.
INVERSE_ENTRIES: dict[str, str] = {
    "O1011": "de Vismes et al., NPA 706, 295 (2002), GANIL: 9Li, 9-11Be, 21-24F, 23-26Ne, 25-29Na, 29-32Mg",
    "E2174": "K. Tanaka et al., PRL 104, 062701 (2010), RIKEN: 19,20,22C at 40 MeV/u",
    "E2350": "T. Yamaguchi et al., NPA 864, 1 (2011), RIKEN: 9Be, 19,20C at 40 MeV/u",
    "E2437": "T. Moriguchi et al., RIKEN: 11Li",
    "E2474": "T. Moriguchi et al., RIKEN: 14Be",
    "E2669": "T. Moriguchi et al., PRC 88, 024610 (2013), RIKEN/HIMAC: 17Ne",
    "E2707": "M. Tanaka et al., RIKEN/HIMAC: 13-15B",
    "E2710": "D. Nishimura et al., RIKEN/HIMAC: 11Be",
    "E2720": "H. Du et al., RIKEN/HIMAC: 15,16C",
    "E2794": "T. Moriguchi et al., PRC 110, 014607 (2024): 17F",
    "E2018": "R. Kanungo et al., RIKEN: 17B (coded ABS, read as an interaction cross section)",
    "E2616": "X.H. Sun et al., RIKEN: 136Xe at 168 MeV/u",
}
#: what an inverse-kinematics code measures (decision 1: sigma_I vs sigma_R flagged per set, never mixed silently).
#: NON / R: the reaction cross section; INT: the interaction cross section (removal of the beam nucleus, which
#: excludes inelastic excitation and so is below sigma_R at low energy); ABS: EXFOR "absorption", read here as an
#: interaction cross section for the one curated case (E2018, design section 3).
INVERSE_MEASURED = {"NON": "sigma_R", "R": "sigma_R", "INT": "sigma_I", "ABS": "sigma_I"}

# ---------------------------------------------------------------------------
# Exclusions (subentry or entry -> reason)
# ---------------------------------------------------------------------------

EXCLUDED: dict[str, str] = {
    **{f"13569{k:03d}": "Finlay et al., PRC 47, 237 (1993): EXFOR STATUS 'final values being withheld pending "
                        "renormalization of data'" for k in (6, 7, 15, 16)},
    "40585": ("Dyumin et al. (14.2 MeV, ten isotopes): EXFOR states the error source is not specified; dropped "
              "(Kyle 12-09, decision 12)"),
    "10377008": ("Perey et al. (1972), EXFOR 14-SI-OXI(N,TOT): a SiO2 sample filed as natural Si (used as 28Si in the "
                 "stage-1 light corpus); sigma/[sigma(Si) + 2 sigma(O)] = 1.009 over 6-28 MeV (light audit 12-09). "
                 "Dropped (D', Kyle 12-09); exfor_tools 5be41a9 no longer matches compound targets to the element"),
    "O0325005": ("19F sigma_R: EXFOR tabulates the teflon molecule (CF2), not fluorine (design N9); to be reported to "
                 "the NRDC"),
}
#: subentry -> (E_max MeV, reason): points above E_max removed (as elm_light.POINT_ENERGY_MAX)
POINT_ENERGY_MAX: dict[str, tuple[float, str]] = {
    "22184003": (5.0, "Moxon et al. (natC sigma_tot): EXFOR STATUS 'the cross section above 5 MeV are not thought to "
                      "be meaningful' (background, gamma flash); 1.5-3x the other 12C sets above 5 MeV"),
}

# ---------------------------------------------------------------------------
# Errors (design section 5; decisions 5, 6, 13)
# ---------------------------------------------------------------------------

#: default normalisation uncertainty where the authors state none (design section 5: unchanged default)
DEFAULT_NORM = 0.05
#: error-column roles. stat: per-point uncorrelated; sys_point: per-point systematic varying with energy; total: the
#: authors' combined per-point error; norm: an overall scale; norm_component: a constant (scale-type) component of a
#: total column; reader: digitisation; ignore: not an uncertainty of the data column.
ROLES = ("stat", "sys_point", "total", "norm", "norm_component", "reader", "ignore")

#: subentry or entry -> {EXFOR column: role}, where the label rule (integral_curate.default_roles) is wrong
ERROR_ROLES: dict[str, dict[str, str]] = {
    # Finlay 13569: DATA-ERR 'quoted uncertainties are for counting statistics' (common ERR-ANALYS)
    "13569": {"DATA-ERR": "stat"},
    # Shane 14269002/004: ERR-S counting statistics
    # Pruitt 14661: ERR-S statistical; ERR-SYS systematic per point -- thickness only for the solid samples (a scale,
    # 0.06 % Sn, 0.5 % Ni: classified norm_component and replaced by the stated 1 % normalisation below), energy-
    # dependent for the water samples (sys_point)
    **{f"14661{k:03d}": {"ERR-S": "stat", "ERR-SYS": "norm_component"} for k in (2, 3, 4, 5, 6, 7, 8, 14, 15)},
    **{f"14661{k:03d}": {"ERR-S": "stat", "ERR-SYS": "sys_point"} for k in (9, 10, 11, 12, 13)},
}

#: subentry or entry -> (fraction, source): the authors' normalisation uncertainty. Statements of the form
#: "normalization uncertainty is < x %" in a subentry's own ERR-ANALYS are read automatically
#: (integral_curate.stated_norm); this table holds the rest.
AUTHOR_NORM: dict[str, tuple[float, str]] = {
    "14661": (0.01, "Pruitt et al., PRC 102, 034601 (2020), read by Kyle 12-09: overall normalisation about 1 % "
                    "(DAQ effects a few tenths of a per cent; long and short natC samples agree within 1 %); "
                    "the EXFOR ERR-SYS of the solid samples is the thickness term only and is not the normalisation"),
    "10468002": (0.03, "Guenther et al., EXFOR DATA-ERR: 'statistical error (2 to 5%), systematic uncertainties "
                       "(<3%)'"),
    "10468005": (0.03, "Guenther et al., EXFOR DATA-ERR: 'statistical error (2 to 5%), systematic uncertainties "
                       "(<3%)'"),
    "14269003": (0.015, "Shane et al., NIM A 614, 468 (2010), EXFOR DATA-ERR: 'counting statistics and systematic "
                        "uncertainty due to oxidation of sample (up to 1.5%)'"),
    "D0356003": (0.02, "Auce et al., PRC 71, 064606 (2005): ERR-SYS (thickness and uniformity of the targets, 1-4 %) "
                       "2 % (40Ca)"),
    "D0356005": (0.02, "Auce et al., PRC 71, 064606 (2005): ERR-SYS 2 % (90Zr)"),
    "D0356006": (0.04, "Auce et al., PRC 71, 064606 (2005): ERR-SYS 4 % (208Pb)"),
    "O0341": (float(np.hypot(0.04, 0.02)), "Dicello & Igo, PRC 2, 488 (1970): ERR-1 elastic corrections 4 % "
                                          "(absolute) (+) ERR-2 average areal density 2 %"),
    "O0081": (0.05, "Menet et al., PRC 4, 1114 (1971), ERR-ANALYS: ERR-1 2 % for the thick targets, 5 % for the thin "
                    "(which is which not given): 5 %"),
}
#: subentries whose combined per-point error contains the stated normalisation: it is removed from the per-point
#: error in quadrature (not below the statistical floor of the ELM evaluation, 2 %), so it is not counted twice
#: (design section 5, D' rules; decision 6)
NORM_IN_POINT_ERROR = {"10468002", "10468005", "14269003"}

#: subentry -> (rule, citation): per-point errors from the paper where EXFOR's column is a placeholder (decision 13).
#: Harper et al., PRC 26, 1432 (1982), EXFOR ERR-ANALYS (12791001): 1.0-1.8 % below 2.3 MeV, 2.0-2.4 % from 2.3 to
#: 5.0 MeV, fluctuations 2-3x statistics included; the upper end of each range is used.
PAPER_ERRORS: dict[str, tuple[tuple[tuple[float, float], ...], str]] = {
    f"12791{k:03d}": (((2.3, 0.018), (np.inf, 0.024)),
                      "Harper et al., PRC 26, 1432 (1982), EXFOR ERR-ANALYS: 1.0-1.8 % below 2.3 MeV, 2.0-2.4 % "
                      "from 2.3 to 5.0 MeV (fluctuations included; the upper end of each range is used); EXFOR's "
                      "DATA-ERR is a 10 % placeholder for the digitised curves")
    for k in range(2, 8)
}
#: entry -> (bin width rule, citation): the authors' energy averaging (per point, full width, MeV)
AUTHOR_BIN_WIDTH: dict[str, tuple[str, float, str]] = {
    "13569": ("relative", 0.01, "Finlay et al. (EXFOR ANALYSIS): averaged over bins of 1 % of the bin energy"),
    "12791": ("absolute", 0.1, "Harper et al. (EXFOR ERR-ANALYS): +-50 keV averaging"),
}

#: subentry -> reason: pointers of one subentry that are one measurement on several samples; their weighted mean
#: is taken and half their spread added as a per-point systematic (decision 2)
POINTER_AVERAGE: dict[str, str] = {
    "14269002": ("Shane et al., NIM A 614, 468 (2010), natC: two samples (25.42 mm and 12.71 mm) in one run, ERR-S "
                 "counting only; pointer 2 (thinner) is +0.4 % on average (up to 2.4 %, 6 of 42 rows > 1 %, max "
                 "2.9 sigma): a sample-dependent systematic. Weighted mean of the two, half their difference as a "
                 "per-point systematic (Kyle 12-09, decision 2)"),
}

#: entries whose normalisation group is split by target (the authors renormalised targets separately)
NORM_GROUP_BY_TARGET: dict[str, str] = {
    "13569": ("Finlay et al.: 40Ca (+2 %), 90Zr (-2.5 %) and N (-5 %) renormalised to ORNL data, the others not: "
              "one normalisation group per target"),
}

# ---------------------------------------------------------------------------
# Energies: regions (design section 4; decision 3)
# ---------------------------------------------------------------------------

#: (A, Z) or element (0, Z) -> (limit MeV, reason): manual overrides of the computed low-energy limit (integral_curate.low_energy_limit; review default b): none. The
#: first, boundary-only limits of checkpoint (a) are superseded (git history).
RESOLVED_MAX_MEV: dict[tuple[int, int], tuple[float, str]] = {}
#: above this energy (MeV) a point is "smooth"; between the resolved limit and this, "unresolved". Per target where
#: the data say so, else the default (light: structure persists to ~10 MeV, light audit; heavy: ~3 MeV, 2026-10-14
#: fluctuation table).
SMOOTH_MIN_MEV: dict[tuple[int, int], float] = {}
SMOOTH_MIN_DEFAULT = {"elm": 3.0, "elm_light": 10.0}

# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------


def corpus_of(target: tuple[int, int]) -> str:
    """ELM (Z >= 20) or ELM-light (Z <= 18): 40Ca in ELM, 40Ar in ELM-light, as the existing corpora."""
    return "elm" if target[1] >= 20 else "elm_light"


def query_targets() -> dict[tuple[int, int], str]:
    """{(A, Z): role} for the forward queries: every ELM and ELM-light isotope (the beta2-excluded ones too, to record
    them) and the natural element of each."""
    out: dict[tuple[int, int], str] = {}
    inside = set(spec.elm_targets())
    for t in spec.BETA2_BY_TARGET:
        out[t] = "elm" if t in inside else f"excluded: outside the ELM domain (spec.ELM_DOMAIN_RULE {spec.ELM_DOMAIN_RULE})"
    for t in spec.ELM_LIGHT_TARGETS:
        out[t] = "elm_light"
    for (_, Z) in list(out):
        out.setdefault((0, Z), "natural")
    return out


#: targets the ELM evaluation excludes anyway (elm_evaluation.EXCLUDED_TARGETS): queried and listed, not written
def excluded_target(target: tuple[int, int]) -> str | None:
    from . import elm_evaluation

    if tuple(target) in elm_evaluation.EXCLUDED_TARGETS:
        return elm_evaluation.EXCLUDED_TARGETS[tuple(target)]
    role = query_targets().get(tuple(target), "")
    return role if role.startswith("excluded") else None


#: natural elements below the >= 90 % dominant-isotope rule of ELM-light keep A = 0 in their file (Mg_0); those
#: above it are written under the dominant isotope with ``natural_target`` (spec.ELM_LIGHT_NATURAL), as before
LIGHT_NATURAL_AS_ISOTOPE = dict(spec.ELM_LIGHT_NATURAL)
#: Z -> ([[A, atom fraction], ...], source): natural compositions periodictable 2.1.0 does not tabulate (it gives none
#: for U). CIAAW representative isotopic composition of uranium (atom fractions), transcribed by hand: to be checked
#: against the CIAAW table before use beyond the >= 90 % test it serves here
NATURAL_ABUNDANCE_SUPPLEMENT: dict[int, tuple[list, str]] = {
    92: ([[234, 0.000054], [235, 0.007204], [238, 0.992742]],
         "CIAAW representative isotopic composition of U (atom fractions 234: 0.000054, 235: 0.007204, 238: 0.992742; "
         "transcribed by hand; periodictable 2.1.0 has none)"),
}
#: an isotopic sample is modelled as that isotope at or above this enrichment; below it as a mixture (decision 7)
ISOTOPIC_MIN = 0.90

#: subentry -> composition block (design 7.1), where the SAMPLE text needs reading by hand. Values are EXFOR's.
COMPOSITION_OVERRIDES: dict[str, dict] = {
    "10338003": {"kind": "compound", "note": "Zircaloy-2, EXFOR SAMPLE: 98.20 % natural Zr, 1.30 % Sn, 0.13 % Fe, "
                                             "0.09 % Cr, 0.05 % Ni; the other elements are not subtracted",
                 "element_natural": True, "other_elements": "Sn 1.30 %, Fe 0.13 %, Cr 0.09 %, Ni 0.05 % (by mass), "
                                                            "not subtracted"},
}

# ---------------------------------------------------------------------------
# Selection (stage-4 item 3/4; Kyle 12-09). Flags travel with the records (payload["selection"]); nothing here
# removes a record unless it says "drop". Each default below is one line to flip.
# ---------------------------------------------------------------------------

#: decision 7, open question 1 (checkpoint a): records whose composition is "unknown" are written but excluded by
#: default (selection.default_use = False)
EXCLUDE_UNKNOWN_COMPOSITION = True
#: natural-element records written with A = 0 (Ca_0, Pb_0, ...; D-8) are excluded by default until the composite-target
#: model exists (rxmc, docs/RXMC_COMPOSITE_TARGET_DESIGN.md); light naturals >= 90 % are used as their dominant isotope
EXCLUDE_NATURAL_ELEMENT = True
#: open question 4: sets resting on a reader (digitisation) error alone are dropped (21096003)
DROP_READER_ONLY = True
#: open question 4: angular data in inverse kinematics (MEV/A; F0818002) are dropped by the angular route
#: (munge.inverse_kinematics_reason); the integral route keeps them
DROP_INVERSE_KINEMATICS_ANGULAR = True

#: subentry (or subentry#pointer) -> reason: flagged for review, kept and used (open question 3, decision 8)
FLAGGED: dict[str, str] = {
    "13766002": "identical values to 14203002 at all 5352 energies (Harvey / Larson, ORELA natSi): one data set "
                "compiled twice; flagged, not dropped (Kyle to decide)",
    "14203002": "identical values to 13766002 (see there)",
    "13766003": "identical values to 14203003 at all 5931 energies (Harvey / Larson, ORELA natSi): one data set "
                "compiled twice; flagged, not dropped",
    "14203003": "identical values to 13766003 (see there)",
    "22052003": "82 % of values identical to 22072010 at 3843 common energies (Geel natSi): possible re-report",
    "22072010": "82 % of values identical to 22052003 (see there)",
    "11460002": "identical values to 11460003 at its 77 energies (same entry, natMg): 11460003 is a subset",
    "11460003": "subset of 11460002 (same entry, identical values)",
    "14170002": "Mishra et al. 2019 (natSi): median 0.78 of its 15 overlapping sets above 5 MeV, against 7 % combined "
                "normalisation (agreement report outlier)",
}

#: author normalisations added in phase (b) (per entry, the authors' stated values)
AUTHOR_NORM.update({
    "14825": (0.007, "Lisowski et al., NSE 198, 1901 (2024), EXFOR ERR-ANALYS: systematic uncertainties 'between "
                     "0.5-0.7%' (not tabulated); the upper end"),
    "21103": (0.01, "Bowen et al., NP 22, 640 (1961), EXFOR ERR-ANALYS: systematic errors 'less than 1% for the "
                    "other cross section' (than hydrogen)"),
})

# -- 12C sigma_tot evaluation set (accepted by Kyle 12-09; light_audit REPORT.md section 3 and its review) --------

C12 = (12, 6)
EVAL_12C = "12C-sigtot-evaluation-2026-12-09"
#: subentry -> (energy range MeV or None, note): the accepted 12C sigma_tot evaluation set
EVAL_12C_MEMBERS: dict[str, tuple[tuple[float, float] | None, str]] = {
    "13753007": (None, "Abfalterer et al. 2001 (LANSCE/WNR)"),
    "13569003": (None, "Finlay et al. 1993 (LANSCE/WNR)"),
    "14661014": (None, "Pruitt et al. 2020 (LANSCE)"),
    "10888004": (None, "Kellie et al. 1979 (NBS); alternative to Perey 1972 + Clement 1970 ('Kellie or Perey + "
                       "Clement'): use one of the two"),
    "10377002": (None, "Perey et al. 1972 (ORELA), with Clement 1970; alternative to Kellie 1979"),
    "10122003": (None, "Clement et al. 1970 (RPI), with Perey 1972; alternative to Kellie 1979"),
    "21103002": ((16.0, 118.0), "Bowen et al. 1961 (Harwell cyclotron), 16-118 MeV"),
    "14349005": ((5.0, 20.0), "Rapp et al. 2012 (RPI), 5-20 MeV structure"),
    "14349006": ((5.0, 20.0), "Rapp et al. 2012 (RPI), 5-20 MeV structure"),
    "14349007": ((5.0, 20.0), "Rapp et al. 2012 (RPI), 5-20 MeV structure"),
    "12853002": ((5.0, 20.0), "Poenitz et al. 1983 (ANL), 5-20 MeV structure"),
}
#: subentry -> (energy range set aside or None for all, reason)
EVAL_12C_SET_ASIDE: dict[str, tuple[tuple[float, float] | None, str]] = {
    "20909002": (None, "Uttley et al. 1964 (Harwell linac): +8.5 % (truncated windows) to +13.6 % (pointwise) vs "
                       "Abfalterer at 6-30 MeV; outlier"),
    "32807002": (None, "Liu et al. 2019 (CSNS Back-n): level +5-6 % vs the consensus, unexplained"),
    "32807003": (None, "Liu et al. 2019 (CSNS Back-n): level +5-6 % vs the consensus, unexplained"),
    "12882003": ((70.0, 1e9), "Larson et al. 1980 (ORELA) above 70 MeV: -10 % at 75-80 MeV"),
}
#: rules for the two set-aside groups the audit names by description; their members are listed in the notebook
EVAL_12C_RULES = {
    "single_point_14MeV": ("pre-1970 single-point measurements near 14 MeV (<= 3 points, 13.5-15 MeV): mostly low by "
                           "4-17 % (poor-geometry transmission, light audit)"),
    "cyclotron_40_190": ("40-190 MeV cyclotron / synchrocyclotron points (sparse sets, <= 30 points, first energy "
                         ">= 20 MeV, reaching into 40-190 MeV, before 1990): -2 to -8 % vs LANSCE (Bubb 1974 +4-5 %)"),
}

#: proposals for Kyle (light audit section 3), NOT applied: same structure as the 12C set
PROPOSED_EVAL_16O = {
    "members": {"13569005": "Finlay 1993 (LANSCE)", "12882004": "Larson 1980 (ORELA)", "10377003": "Perey 1972 (ORELA)",
                "10177002": "Schrack (NBS), <= 20 MeV"},
    "own_group_or_set_aside": {"14661010": "Pruitt 2020 O from H2O - H: -5.4 % vs the other 16O sets (water "
                                           "subtraction systematic; Kyle 12-09 notes)"},
    "set_aside": {"11256017": "Fossan 1961: -5.5 %", "11256018": "Fossan 1961: -5.5 %"},
}
PROPOSED_EVAL_28SI = {
    "members": {"13569009": "Finlay 1993 (LANSCE)", "12882006": "Larson 1980 (ORELA)",
                "10070002": "Schwartz 1971 (NBS)", "22072010": "Weigmann 1987 (Geel)"},
    "dropped": {"10377008": "SiO2 (EXCLUDED)"},
    "note": "13766/14203 (Harvey/Larson ORELA) are one data set compiled twice: keep one if used",
}

# -- actinide sigma_tot hold-out (Kyle 12-09, after checkpoint a) ------------------------------------------------

HOLDOUT_SECTOR = "neutron_total_holdout"
#: deformed actinides: hold-out / extrapolation only, never training
HOLDOUT_TARGETS = {(232, 90): "232Th", (238, 92): "238U"}
#: natural elements written as the isotope (>= 99 %): natTh is 232Th, natU 99.27 % 238U
HOLDOUT_NATURAL_AS_ISOTOPE = {(0, 90): (232, 90), (0, 92): (238, 92)}
HOLDOUT_E_MIN = 10.0
HOLDOUT_E_MIN_REASON = (
    "Kyle: start at about 10-20 MeV. The fluctuation analysis (notebooks/elm_test/neutron_total.ipynb) gives a "
    "residual fluctuation of the 5 %-of-E Lorentz average <= 0.4 % in every dense 232Th/238U set from about 2 MeV "
    "up, so fluctuations do not force a later start; the lowest start in Kyle's window keeps the most data. The "
    "10-20 MeV window itself rests on model scope (deformation / coupled channels, fission), not on fluctuations")
HOLDOUT_REFERENCE = {(232, 90): "14825002", (238, 92): "14825005"}
#: a set joins the hold-out if it has >= HOLDOUT_MIN_POINTS points in [E_MIN, E_MAX] and its median local ratio to
#: the reference (Lisowski 2024), over the overlapping energies only, is within HOLDOUT_AGREEMENT of 1
HOLDOUT_MIN_POINTS = 20
HOLDOUT_AGREEMENT = 0.03
#: subentry -> reason: not taken although dense and in agreement
HOLDOUT_EXCLUDED = {
    "10047098": "Foster & Glasgow natU: the same values as 10047099 (238U, 'enriched to 100 %') at every energy "
                "(local ratios to Lisowski and Abfalterer identical); the 238U-coded set is kept",
}

# -- angular-sector selection for D-7 (outside this branch's integral scope; recorded, applied at D-7) ------------

#: (sector, subentry, energy MeV or None for all, action, reason); action "drop" or "flag" or "add_holdout"
ANGULAR_SELECTION: tuple[tuple[str, str, float | None, str, str], ...] = (
    *(("elastic_diff_xs", f"E22110{k:02d}", None, "drop",
       "Oda 1959 32S(p,p) 4.95-5.45 MeV: sigma/sigma_Ruth 0.08-0.10 at 20 deg where p+32S is Rutherford within a few "
       "%: about 10x low in EXFOR (STATUS CURVE; inferred axis read as mb/sr), light audit + review 12-09")
      for k in (8, 9, 10, 11, 12)),
    *(("elastic_diff_xs", f"E22110{k:02d}", None, "flag",
       "Oda 1959 28Si(p,p): below Rutherford at about 20 deg (0.60-0.82; about 1.8 deg angle offset or 30 % "
       "normalisation): suspect, small ELPD effect (light audit review 12-09)")
      for k in (2, 3, 4, 5, 6, 7)),
    *(("elastic_diff_xs", "E1677002", e, "drop",
       "Aoki 1996 28Si(p,p) <= 16.5 MeV: forward-angle level inconsistent with Cohen 1961 (F1105003), Crawley 1967 "
       "(C0618008) and Rutherford (normalisation / digitisation of Fig. 2a), not compound elastic (light audit "
       "review 12-09)")
      for e in (12.5, 14.5, 15.5, 16.5)),
    ("elastic_diff_xs", "E1677002", 20.5, "flag",
     "Aoki 1996 28Si(p,p) 20.5 MeV (training): back angles flatten at sigma/sigma_Ruth about 2.5 at 140-170 deg where "
     "every model gives 5-15; for Kyle"),
    *(("charge_exchange", "C2615004", e, "drop",
       "Wong et al. 1971 14C(p,n)14N(IAS) 7.2-13.3 MeV hold-out: resonance/compound-dominated, outside the direct "
       "model's scope (light audit 12-09)")
      for e in (7.2, 8.8, 10.4, 11.7, 12.6, 13.3)),
    ("charge_exchange", "T0112003", 27.0, "add_holdout",
     "Hansen et al., PRC 28, 1934 (1983), 197Au(p,n)197Hg IAS at 27 MeV (PAR,DA; LEVEL-PROP IAS-NUMB=0: the analog "
     "state peak, not total (p,n)); odd-A; hold-out only. CAJaD scan of a figure: DATA-ERR only at the 4 back "
     "angles."),
    ("charge_exchange", "T0112004", 27.0, "add_holdout",
     "Hansen et al. (1983), 209Bi(p,n)209Po IAS at 27 MeV (PAR,DA; IAS-NUMB=0); odd-A; hold-out only. CAJaD scan: "
     "+-DATA-ERR only at the 4 back angles."),
)
#: Hansen T0112 subentries not used: deformed targets (Kyle 12-09)
ANGULAR_NOT_USED = {"T0112002": "181Ta: deformed", "T0112005": "232Th: deformed", "T0112006": "238U: deformed",
                    "T0112007": "232Th(p,p): actinide elastic excluded", "T0112008": "238U(p,p): actinide elastic "
                                                                                     "excluded"}


# ---------------------------------------------------------------------------
# Review of checkpoint (a) (CURATION_REVIEW_A_20261209) and the defaults set until Kyle decides
# ---------------------------------------------------------------------------

#: duplicates resolved (review default c; bug 4): the dropped member of each pair, with the kept one
EXCLUDED.update({
    "14203002": "the same data as 13766002 (identical values at all 5352 energies, ORELA natSi compiled twice); "
                "13766002 kept (review default c, 12-09)",
    "14203003": "the same data as 13766003 (identical values at all 5931 energies); 13766003 kept (review default c)",
    "22052003": "82 % of values identical to 22072010 (Weigmann, Geel natSi) at 3843 common energies; 22072010 kept "
                "(review default c)",
    "11460003": "subset of 11460002 (same entry, identical values at its 77 energies; review default c)",
    "E2350003": "the same value as E2174002 (19C + p at 40 MeV/u; Yamaguchi 2011 re-reports Tanaka 2010); E2174002 "
                "kept (the first publication; review bug 4)",
    "E2350004": "the same value as E2174003 (20C + p at 40 MeV/u); E2174003 kept (review bug 4)",
})
for _k in ("14203002", "14203003", "22052003", "11460003"):
    FLAGGED.pop(_k, None)
FLAGGED.update({
    "13766002": "duplicate 14203002 (identical values) dropped; this one kept",
    "13766003": "duplicate 14203003 (identical values) dropped; this one kept",
    "22072010": "near-duplicate 22052003 (82 % identical values) dropped; this one kept",
    "11460002": "subset 11460003 dropped",
})
FLAGGED.pop("14170002", None)
#: subentry -> reason: kept in the corpus, excluded by default (selection.default_use = False)
SET_ASIDE: dict[str, str] = {
    "14170002": ("Mishra et al. (natSi): digitised curve (STATUS CURVE) from a 1991 level-density paper; median 0.78 "
                 "of its 15 overlapping sets above 5 MeV (review default d, 12-09)"),
}

#: subentry -> (EXFOR column, value kept, reason): rows of a data set selected by a column (review bug 5)
ROW_SELECT: dict[str, tuple[str, float, str]] = {
    **{s: ("MISC", 0.0, "Renberg et al. (O0213): one run, two Cu-absorber energy-loss cuts (MISC, g/cm2) at each "
                        "energy, not two samples; the 0-absorber value is kept (paper NPA 183, 81 not accessible "
                        "here; flagged, review bug 5)") for s in ("O0213009", "O0213010")},
}
FLAGGED.update({s: "two Cu-absorber cuts per energy in EXFOR: the 0-absorber value kept (ROW_SELECT)"
                for s in ("O0213009", "O0213010")})

#: subentry -> (fraction, reason): an uncertainty added in quadrature to every point (review bug 9)
ADDED_ERRORS: dict[str, tuple[float, str]] = {
    "E2616005": (float(np.hypot(0.10, 0.05)), "E2616001 ERR-ANALYS: acceptance of the ZeroDegree spectrometer "
                                              "(<10 %) and charge-state distribution (<5 %), not in ERR-SYS"),
}
FLAGGED["E2616005"] = ("sigma_R as the sum of measured isotope-production cross sections (ANALYSIS): effectively a "
                       "lower bound on sigma_R (review bug 9)")

#: enrichments from the entries' own text where SAMPLE has none (review default a): subentry or entry ->
#: (lower bound on the coded isotope's fraction, source)
ENRICHMENT: dict[str, tuple[float, str]] = {
    "O0081": (0.90, "EXFOR O0081001: 'All the targets were isotopically enriched to at least 90%' (Menet et al., "
                    "PRC 4, 1114 (1971))"),
    "O0743": (0.90, "EXFOR O0743001: 'All Targets were Enriched To at Least 90%'"),
    "C1217": (0.90, "EXFOR C1217001: 'Data corrected for samples impurities' (Ingemarsson-type correction to the pure "
                    "isotope; enrichment itself not stated): read as isotopic"),
}
#: stage-1 / kduq / 120Sn sets whose enrichment neither EXFOR (SAMPLE, any BIB field of the entry) nor an accessible
#: reference states: still "unknown" (excluded by default) until the papers are read
ENRICHMENT_NOT_FOUND: dict[str, str] = {
    "13569012": "Finlay 1993 90Zr: 'ZrO2 sample enriched in 90Zr', no number (PRC 47, 237)",
    "10468002": "Guenther et al. 90Zr: 'isotopically enriched right metallic cylinders', no number",
    "10468005": "Guenther et al. 92Zr: as 10468002",
    "13735002": "ORELA 208Pb (run 11316): '208Pb sample', no composition",
    "12215003": "208Pb: no SAMPLE",
    "13732002": "ORELA 208Pb (run 10636): no composition",
    "10639005": "Carlton et al. 120Sn: '120Sn target', no composition",
    **{f"108170{k:02d}": "Rapaport et al. (NPA 341, 56 (1980)) Sn isotopes: no composition in EXFOR"
       for k in (2, 3, 4, 5)},
}

# -- low-energy limits (review default b) -------------------------------------------------------------------------

#: no point below this energy (MeV) for any target: thermal / cold / solid-state data (Bragg edges, chemical binding)
#: are not optical-model observables
E_FLOOR_MEV = 1.0e-6
#: provisional global floor (coordinator 12-10, pending Kyle): 10 keV instead of 1 eV. One line: set to False for 1 eV
RAISE_E_FLOOR_TO_10KEV = True
if RAISE_E_FLOOR_TO_10KEV:
    E_FLOOR_MEV = 1.0e-2
#: the averaging width (I = AVERAGING_FRACTION * E) must cover at least this many s-wave spacings D0: below
#: E = LEVEL_SPACINGS * D0 / AVERAGING_FRACTION the energy average does not smooth the resonances (lower end of the
#: review's 5-10)
LEVEL_SPACINGS = 5.0
AVERAGING_FRACTION = 0.05
#: D0 (RIPL-3 via TALYS structure/resonances) and the top of the evaluated resolved-resonance range (ENDF/B-VIII.1 MF2,
#: via TALYS structure/resfiles/endfb8.1), by target: external/resonance_limits.csv (scripts/make_resonance_limits.py)
RESONANCE_TABLE = "external/resonance_limits.csv"
#: targets whose low-energy sigma_tot is smooth potential scattering, kept down to E_FLOOR_MEV by this rule instead
#: (12C: no resonance below the 2.08 MeV level; the evaluated 'resolved range' is a formal R-matrix range)
SMOOTH_POTENTIAL: dict[tuple[int, int], str] = {
    (12, 6): "12C: smooth potential scattering below the first resonance (2.08 MeV); keV data kept (review default b)",
}


# ---------------------------------------------------------------------------
# Review B (CURATION_REVIEW_B_20261210) fixes and the defaults pending Kyle (each a one-line switch)
# ---------------------------------------------------------------------------

#: item 1: an "enriched" sample (coded isotope below ISOTOPIC_MIN) is not the pure isotope: excluded by default until
#: the composite-target model exists (D-8); the composition block keeps the stated fractions
EXCLUDE_ENRICHED_BELOW_ISOTOPIC = True

#: item 2: composition.weights for the calibration (library default min_fraction = 0, partial listings raise):
#: isotopes below 1 % of the sample left out with the amount recorded (pending Kyle), and a partial listing's
#: remainder filled with the unlisted isotopes in natural proportions, recorded (composition.Weights.filled)
CALIBRATION_MIN_FRACTION = 0.01
CALIBRATION_REMAINDER = "natural"

#: item 7 (pending Kyle): natural Ca is 96.94 % 40Ca, above the >= 90 % dominant-isotope rule; written as 40Ca with
#: natural_target and its composition block (bias <= 0.2-0.6 %, review B). A separate switch from the light rule:
#: Ca is in the heavy corpus. False: natural Ca is written as Ca_0 and excluded with the other natural elements.
NATURAL_CA_AS_40CA = True
NATURAL_CA_AS_ISOTOPE = {(0, 20): ((40, 20), 0.96941)}


def natural_as_isotope() -> dict:
    """(0, Z) -> ((A, Z), abundance): natural elements written under their dominant isotope."""
    return {**LIGHT_NATURAL_AS_ISOTOPE, **(NATURAL_CA_AS_ISOTOPE if NATURAL_CA_AS_40CA else {})}


#: items 3, 4, 8: compositions read by hand from the entries' own text
COMPOSITION_OVERRIDES["10896002"] = {
    "kind": "isotopic", "isotopes": [[206, 82, None]], "lower_bound": 0.995,
    "note": ("Horen, Harvey & Hill (ORELA, run 8951), EXFOR METHOD: 'Composite sample used to correct for 207Pb and "
             "208Pb in 206Pb sample. Effective purity of sample is >99.5% 206Pb' (the SAMPLE ENR codes, 88.38 % 206Pb "
             "and a 92.4 % 207Pb compensating sample, are two samples, not one composition: they summed to 1.81). "
             "'Below energy of 70 keV, no compensation sample is used': those points are not used by default "
             "(DEFAULT_USE_E_RANGE; review B item 3)"),
}
COMPOSITION_OVERRIDES["40617008"] = {
    "kind": "isotopic",
    "isotopes": [[90, 40, 0.0429], [91, 40, 0.0134], [92, 40, 0.0190], [94, 40, 0.922], [96, 40, 0.0027]],
    "other_elements": "ZrO2 oxide; the oxygen contribution as subtracted by the authors (water-layer transmission)",
    "note": ("Pasechnik et al. 94Zr, EXFOR SAMPLE text: Zr-90 4.29 %, Zr-91 1.34 %, Zr-92 1.90 %, Zr-94 92.2 %, Zr-96 "
             "0.27 %. EXFOR's code (40-ZR-100,ENR=0.922) names the wrong isotope (EXFOR error, design section 10 N11; "
             "review B item 4): recoded to 94Zr at 92.2 % from the listing"),
}
COMPOSITION_OVERRIDES["13569018"] = {
    "kind": "isotopic",
    "isotopes": [[208, 82, 1.0]],
    "note": ("Finlay et al. 208Pb: EXFOR SAMPLE gives a radiogenic R206 sample and an 'R208 + natural Pb' sample with "
             "matched 206Pb and 207Pb thicknesses (R206: 0.10592, 0.01026; R208 + natural Pb: 0.10612, 0.01024 "
             "atoms/b) and 208Pb 0.00357 vs 0.29552 atoms/b: the difference of the two transmissions is 208Pb alone "
             "(0.292 atoms/b), the compensating-sample method of 10896002. Coded 82-PB-208. Not natural Pb (review A "
             "bug 1; review B item 8)"),
}
FLAGGED["13569018"] = ("208Pb by the difference of matched R206 and R208 + natural-Pb samples (COMPOSITION_OVERRIDES); "
                       "DATA-ERR is 0.008-0.03 % of the value, implausibly small for a difference measurement "
                       "(review B item 8): the 0.5 % normalisation and the evaluation's statistical floor dominate")

#: item 9: subentry -> ((E_min, E_max) MeV with None open, reason): points outside the range are written but not used
#: by default (selection.default_use_e_range_MeV); a point-range selection, applied by the reader
DEFAULT_USE_E_RANGE: dict[str, tuple[tuple[float | None, float | None], str]] = {
    "14349007": ((0.8, None), "Rapp et al. 2012 (RPI) thick sample: biased low below about 0.8 MeV (thick-sample "
                              "bias in the resonance region, review B); not used there by default"),
}

#: item 6: light resonance limits (bookkeeping: the light calibration windows start at 10-14 MeV, so none of these
#: changes a calibration). ENDF/B-VIII.1 light evaluations often give the low-energy range as LRU = 0 (no resonance
#: parameters, the cross section tabulated): read as "structure present" up to its top for a light target when the
#: top is below LRU0_MAX_MEV (18O: 3.15 MeV); a larger top is the whole evaluation (16O: 150 MeV), not a limit.
LRU0_AS_STRUCTURE = True
LRU0_MAX_MEV = 20.0
RESOLVED_MAX_MEV[(16, 8)] = (4.5, "16O: resonances to about 4.5 MeV (the 5 %-of-E average fluctuates 11-21 % at "
                                  "0.4-4.4 MeV, review B); ENDF/B-VIII.1 gives LRU = 0 over its whole range. "
                                  "Bookkeeping: the light calibration windows start at 10-14 MeV")
#: (A, Z) -> (E_lo, E_hi, reason): a band of points not written inside a range the low-energy limit keeps
EXCLUDED_BANDS_MEV: dict[tuple[int, int], tuple[float, float, str]] = {
    (12, 6): (2.08, 4.5, "12C: resonances from the 2.08 MeV resonance to about 4.5 MeV (the 5 %-of-E average "
                         "fluctuates 4-16 %, review B); smooth potential scattering below 2.08 MeV is kept. "
                         "Bookkeeping: the light calibration windows start at 10-14 MeV"),
}
SMOOTH_POTENTIAL[(12, 6)] = ("12C: smooth potential scattering below the first resonance (2.08 MeV); keV data kept "
                             "(review A default b), the 2.08-4.5 MeV resonances excluded (EXCLUDED_BANDS_MEV)")

#: item 10: 12C evaluation set. Larson 1980 is a member below 70 MeV and set aside above (EVAL_12C_SET_ASIDE keeps the
#: range); Kellie vs Perey + Clement is an explicit alternative group
EVAL_12C_MEMBERS["12882003"] = ((0.0, 70.0), "Larson et al. 1980 (ORELA), below 70 MeV (set aside above)")
EVAL_12C_ALTERNATIVES: dict[str, dict] = {
    "kellie_or_perey_clement": {
        "options": {"kellie": ("10888004",), "perey_clement": ("10377002", "10122003")},
        "note": "Kellie 1979 (NBS) or Perey 1972 (ORELA) + Clement 1970 (RPI): use one of the two (light audit 12-09)"},
}
#: the cyclotron rule catches sets before this year: the audit's "40-190 MeV cyclotron points" are the pre-1980
#: cyclotron / synchrocyclotron data (coordinator 12-10). Not caught: Franz 1988 22117003 (SIN, 160-300 MeV, mostly
#: above 190 MeV), Gordon 1983 12839003 (Crocker, 23-46 MeV), Zanelli 1986 12916002 (one point, 50 MeV)
EVAL_12C_CYCLOTRON_BEFORE = 1980
EVAL_12C_RULES["cyclotron_40_190"] = (
    "pre-1980 40-190 MeV cyclotron / synchrocyclotron points (sparse sets, <= 30 points, first energy >= 20 MeV, "
    "reaching into 40-190 MeV): -2 to -8 % vs LANSCE (Bubb 1974 +4-5 %)")

#: item 13, Kyle 12-10: Hansen T0112003/004 hold-out errors, applied at D-7 (integral_curate.reader_point_errors).
#: The authors' uncertainties restored from the paper (Hansen et al., PRC 28, 1934 (1983), p. 1935: 'The errors in the
#: extracted peak areas were estimated to be less than 10% at forward angles, but remained large (30-35%) for spectra
#: at angles beyond 90 deg'; error bars of Figs. 8 (Au) and 9 (Bi)): 10 % below 90 deg, EXFOR's DATA-ERR (scanned
#: from the figure bars) where given, else 35 % beyond 90 deg. The CAJaD reader uncertainty (15 %; 14-19 %) is used
#: only where neither gives one (no point at present); the 1.9 deg angle-reader error (a property of the scan, which the
#: paper cannot give) enters as |dsigma/dtheta| x 1.9 deg; normalisation 10 % (no statement in the paper; pending Kyle)
_HANSEN_PAPER = ("Hansen et al., PRC 28, 1934 (1983), p. 1935 (peak-area errors < 10 % forward, 30-35 % beyond 90 deg) "
                 "and the error bars of Fig. 8 (Au) / Fig. 9 (Bi)")
ANGULAR_ERRORS: dict[str, dict] = {
    "T0112003": {"author_forward": 0.10, "author_back": 0.35, "back_from_deg": 90.0, "reader": 0.15,
                 "angle_err_deg": 1.9, "norm": 0.10,
                 "source": _HANSEN_PAPER + "; EXFOR ERR-ANALYS: angle reader 1.9 deg, reader 15 %"},
    "T0112004": {"author_forward": 0.10, "author_back": 0.35, "back_from_deg": 90.0, "reader": 0.19,
                 "angle_err_deg": 1.9, "norm": 0.10,
                 "source": _HANSEN_PAPER + "; EXFOR ERR-ANALYS: angle reader 1.9 deg, reader 14-19 % (upper end)"},
}
_HANSEN_ERR = ("Errors (Kyle 12-10): the authors' (paper p. 1935 and Fig. {fig} bars: 10 % below 90 deg, DATA-ERR or "
               "35 % beyond), in quadrature with dsigma/dtheta x 1.9 deg (angle reader); 10 % normalisation "
               "(ANGULAR_ERRORS)")
ANGULAR_SELECTION = tuple(
    (sec, sub, e, act, why + " " + _HANSEN_ERR.format(fig="8" if sub == "T0112003"
                                                                                       else "9"))
    if sub in ANGULAR_ERRORS else (sec, sub, e, act, why)
    for sec, sub, e, act, why in ANGULAR_SELECTION)

#: paper enrichments (Kyle approved 12-10; papers in the local, git-ignored nucleon_nucleus_data/papers collection,
#: read with pdftotext; the sample analyses quoted). These replace the ENRICHMENT_NOT_FOUND entries they resolve.
_GUENTHER = ("P. Guenther, A. Smith, J. Whalen, PRC 12, 1797 (1975), p. 1797: 'fabricated out of isotopically "
             "separated material enriched to greater than 95 at.%. The mass assay is given in Table I' and 'cross "
             "sections are reported as barns per atom of the respective samples assuming 100% isotopic enrichment'; "
             "Table I (p. 1798), at.% of 90/91/92/94/96Zr: ")
COMPOSITION_OVERRIDES.update({
    "10468002": {"kind": "isotopic", "source": "paper (Guenther et al. 1975, Table I)",
                 "isotopes": [[90, 40, 0.9772], [91, 40, 0.0107], [92, 40, 0.0051], [94, 40, 0.0056], [96, 40, 0.0015]],
                 "note": _GUENTHER + "90Zr sample 97.72, 1.07, 0.51, 0.56, 0.15"},
    "10468005": {"kind": "isotopic", "source": "paper (Guenther et al. 1975, Table I)",
                 "isotopes": [[90, 40, 0.0254], [91, 40, 0.0104], [92, 40, 0.9513], [94, 40, 0.0111], [96, 40, 0.0018]],
                 "note": _GUENTHER + "92Zr sample 2.54, 1.04, 95.13, 1.11, 0.18"},
    "10639005": {"kind": "isotopic", "source": "paper (Carlton et al. 1976, pp. 1439-1440)",
                 "isotopes": [[120, 50, 0.984]],
                 "note": ("R.F. Carlton, S. Raman, J.A. Harvey, G.G. Slaughter, PRC 14, 1439 (1976), abstract p. 1439: "
                          "'performed upon 98.4% enriched samples of 120Sn'; p. 1440: 'a highly enriched sample (98.4% "
                          "120Sn)'. The other 1.6 % not itemised")},
    "12215003": {"kind": "isotopic", "source": "paper (Fowler 1962, footnote 10, p. 2192)",
                 "isotopes": [[208, 82, 0.9975], [207, 82, 0.0005], [206, 82, 0.002]],
                 "fraction_err": [0.0005, None, None],
                 "note": ("J.L. Fowler et al., PR 127, 2192 (1962), footnote 10 (p. 2192): 'The Isotopes Division of "
                          "Oak Ridge National Laboratory ... gave the following analysis for the sample: Pb208 "
                          "(99.75%+-0.05%), Pb207 (0.05%), Pb206 (0.2%)' (checked on the page image)")},
})
for _k in ("10468002", "10468005", "10639005", "12215003"):
    ENRICHMENT_NOT_FOUND.pop(_k, None)
ENRICHMENT_NOT_FOUND["13569012"] = (
    "Finlay et al., PRC 47, 237 (1993), read 12-10: 'three isotopically enriched samples of Ca, Zr, and Pb' (abstract, "
    "p. 237); Table I gives the ZrO2 sample's thickness but no isotopic composition, and the Zr result was "
    "renormalised by -2.5 % to ENDF/B-VI (p. 241). No enrichment number: still unknown (open question for Kyle)")
ENRICHMENT_NOT_FOUND["13735002"] = "ORELA 208Pb (Carlton 1991, BAPS abstract): no composition; no paper available"
ENRICHMENT_NOT_FOUND["13732002"] = "ORELA 208Pb (Harvey 1999, private communication): no composition; no paper"
for _k in (2, 3, 4, 5):
    ENRICHMENT_NOT_FOUND[f"108170{_k:02d}"] = ("Rapaport et al., NPA 341, 56 (1980) Sn isotopes: no composition in "
                                              "EXFOR; Kyle is fetching the paper (12-10)")


# -- Kyle 12-10 decisions (replace the provisional defaults above where they differ) ------------------------------

#: (1) composition: every sample with a known isotopic mixture is used with its composition weights (composite target,
#: rxmc, required for every record with more than one isotope); only unknown compositions stay excluded
EXCLUDE_NATURAL_ELEMENT = False
EXCLUDE_ENRICHED_BELOW_ISOTOPIC = False
#: (4) heavy low-energy limits: the level-spacing criterion with the calibration's averaging width (I = 0.5 MeV below
#: 5 MeV in the stage-1 heavy likelihood), not 5 % of E; ENDF resolved-range top and fluctuation.boundary are flags
HEAVY_LIMIT_FROM_CALIBRATION_AVERAGING = True
HEAVY_AVERAGING_WIDTH_MEV = 0.5

#: (3) unfolded / compensating-sample sets (Kyle 12-10): the unfolding uncertainty in the systematics. Finlay et al.,
#: PRC 47, 237 (1993), p. 238: 'The compensator method worked to better than three significant figures in the sense
#: that it yielded the same cross sections as the isotopically enriched sample' (Table I gives the thicknesses without
#: uncertainties): 0.1 % added in quadrature to the stated 0.5 % normalisation
AUTHOR_NORM["13569018"] = (float(np.hypot(0.005, 0.001)), (
    "Finlay et al., PRC 47, 237 (1993): ERR-ANALYS normalisation < 0.5 % (+) 0.1 % unfolding (compensating-sample "
    "method, p. 238: agreement with the enriched sample 'to better than three significant figures'); method: R208 + "
    "natural Pb measured against the matched R206 compensator (Table I thicknesses)"))

#: (5) Kyle 12-10: the ORELA 208Pb sets without a stated composition are ORNL isotope-program samples: assumed
#: >= 99 % 208Pb, used, flagged, with a composition systematic for <= 1 % of other Pb isotopes. Size from the corpus:
#: median local ratio natPb / 208Pb of the dense sets (checkpoint-b data) is 1.002, 0.998, 1.000, 0.996, 0.980 in 1-3,
#: 3-10, 10-30, 30-100, 100-300 MeV (16-84 % of pairs within 0.92-1.03); natPb is 47.6 % other isotopes, so they
#: differ from 208Pb by (r - 1) / 0.476 <= 1 % (median, below 100 MeV; <= 7 % for the 84th percentile), and 1 % of
#: them shifts sigma_tot by <= 0.07 %: 0.1 % taken, added in quadrature to the normalisation
_ORELA_208 = ("ORNL isotope-program 208Pb sample, enrichment not stated: assumed >= 99 % 208Pb (Kyle 12-10); "
              "composition systematic 0.1 % in the normalisation (COMPOSITION_NORM)")
for _k, _who in (("13735002", "Carlton 1991, BAPS abstract"), ("13732002", "Harvey 1999, private communication")):
    ENRICHMENT_NOT_FOUND.pop(_k, None)
    COMPOSITION_OVERRIDES[_k] = {"kind": "isotopic", "isotopes": [[208, 82, None]], "lower_bound": 0.99,
                                 "assumed_enrichment": True, "source": f"assumed (Kyle 12-10; {_who})",
                                 "note": _ORELA_208}
    FLAGGED[_k] = "assumed_enrichment: " + _ORELA_208
COMPOSITION_NORM: dict[str, tuple[float, str]] = {
    k: (0.001, "<= 1 % other Pb isotopes (natPb / 208Pb corpus ratio, elm_integral note)")
    for k in ("13735002", "13732002")}

# -- D-6 (12-10): high-energy (p,n) to the IAS for the isovector volume term; recorded for D-7, applied after the D-6
#    model checks (relativistic kinematics, partial waves / solver convergence to 300 MeV, DWBA adequacy, E - E_F forms)

#: (sector, subentry, energy MeV, action, E-EXC of the IAS row(s) in MeV or None, reason). Actions: "add_candidate"
#: (training candidate, once the model checks pass), "add_holdout", "needs_paper" (IAS row not identified from EXFOR).
#: Inventory: EXFOR index (P,N) on Z = 20-83 with E >= 60 MeV, 2026-12-10; IAS-resolved partial DA only.
PN_HIGH_ENERGY: tuple[tuple[str, str, float, str, float | None, str], ...] = (
    ("charge_exchange", "C0134002", 134.0, "add_candidate", 6.67,
     "48Ca(p,n)48Sc IAS (E-EXC 6.67) at 134 MeV, 4 angles 0.2-18.7 deg; Anderson et al., PRC 31, 1147 (1985); table "
     "from the author (IUCF), ERR-S statistical plus ERR-SYS/ERR-1..5 systematics. Companion of C0134004 (160 MeV, "
     "already in the corpus)"),
    ("charge_exchange", "C0136002", 134.0, "add_candidate", 15.1,
     "208Pb(p,n)208Bi IAS (E-EXC 15.1) at 134 MeV, 4 angles 0.3-11.5 deg; Anderson et al., PRC 40, 1985 (1989) "
     "(IUCF); ERR-S statistical, ERR-1 13 % estimated systematic (normalisation)"),
    ("charge_exchange", "T0162002", 200.0, "add_candidate", 5.1,
     "90Zr(p,n)90Nb IAS rows (E-EXC 5.1) at 200 MeV, 4 forward angles; Gaarde et al., NPA 369, 258 (1981) (IUCF); "
     "CAJaD scan of Fig. 3, ERR-T scanned, angle reader 0.2 deg: digitised, flag"),
    ("charge_exchange", "T0162003", 200.0, "add_candidate", 15.6,
     "208Pb(p,n)208Bi IAS rows (E-EXC 15.6) at 200 MeV, 6 forward angles; Gaarde et al., NPA 369, 258 (1981); scan "
     "of Fig. 4, ERR-T scanned, angle reader 0.15 deg: digitised, flag"),
    ("charge_exchange", "C0132010", 135.0, "add_holdout", 11.9,
     "124Sn(p,n)124Sb IAS (E-EXC 11.9) at 135 MeV, 2 angles (0.3, 5.7 deg); Anderson et al., PRC 43, 1630 (1991); "
     "DATA-ERR 'no details given', ERR-1 12 %: too few points to train, hold-out"),
    ("charge_exchange", "C0132009", 135.0, "add_holdout", 7.25,
     "88Sr(p,n)88Y IAS (E-EXC 7.25) at 135 MeV, 3 angles from 0.2 deg; Anderson et al. (1991); ERR-1 12 %"),
    ("charge_exchange", "C0132011", 135.0, "add_holdout", 8.9,
     "144Sm(p,n)144Eu IAS (E-EXC 8.9) at 135 MeV, 4 angles from 0.1 deg; Anderson et al. (1991); ERR-1 12 %"),
    ("charge_exchange", "C0132008", 135.0, "add_candidate", 0.0,
     "42Ca(p,n)42Sc IAS (the 0+ ground state, E-LVL 0.0) at 135 MeV, 4 angles 0-18.8 deg (lab ANG); Anderson et al., "
     "PRC 43, 1630 (1991); DATA-ERR 'no details given', ERR-1 12 %; parse fails like C0132009-011 (ERR-1 / DATA-ERR "
     "ambiguity); 42Ca joined ELM with the rotor rule (Kyle 12-11)"),
    *(("charge_exchange", f"C08300{k:02d}", 134.0, "needs_paper", None,
       f"{t}(p,n) at 134 MeV (Flanders thesis / BAPS 17, 787 (1986)): 2-3 angles (0.3-8 deg) for 12-15 states; the "
       "IAS row is not identified in EXFOR (no LEVEL-PROP); read the thesis before use")
      for k, t in ((3, "116Sn"), (4, "120Sn"), (5, "124Sn"))),
)
#: high-energy (p,n) on ELM targets in EXFOR that is NOT the IAS (recorded so it is not searched for again)
PN_HIGH_ENERGY_NOT_IAS = {
    "E1664005": "90Zr(p,n) at 295 MeV (Wakasa et al., PRC 55, 2909 (1997)): the 2.3 MeV 1+ (GT) state; no IAS row",
    "C0134004-C0134018": "48Ca(p,n) at 134/160 MeV other states (C0134004 = IAS at 160 MeV is in the corpus)",
    "C1612002/003": "48Ca(p,n) at 160 MeV, E-LVL 2.51 and 16.8 MeV (GT), Goodman et al., PRL 45, 699 (1980)",
}

#: 10896002 (Horen et al., ORELA 206Pb): EXFOR METHOD 'Below energy of 70 keV, no compensation sample is used', so
#: below 70 keV the sample is the 88.38 % 206Pb cylinder, not the > 99.5 % effective composition; with the 10 keV
#: floor and the heavy limits at the floor these points are now written: not used by default
DEFAULT_USE_E_RANGE["10896002"] = ((0.07, None), (
    "Horen et al. 206Pb, EXFOR METHOD: no compensation sample below 70 keV (88.38 % 206Pb there, not the > 99.5 % "
    "effective composition of COMPOSITION_OVERRIDES): not used below 0.07 MeV by default"))

#: Rapaport et al., NPA 341, 56 (1980), p. 57 (read 12-10): 'The scattering samples [footnote: Loaned by the Isotope
#: Division, ORNL] were all cylindrical in shape ... and had an enrichment greater than 90 %'; the total cross sections
#: used the same cylindrical samples (transmission, p. 57). Lower bound 90 %: isotopic by decision 7
for _k, _t in ((2, 118), (3, 120), (4, 122), (5, 124)):
    ENRICHMENT_NOT_FOUND.pop(f"108170{_k:02d}", None)
    COMPOSITION_OVERRIDES[f"108170{_k:02d}"] = {
        "kind": "isotopic", "isotopes": [[_t, 50, None]], "lower_bound": 0.90,
        "source": "paper (Rapaport et al. 1980, p. 57)",
        "note": (f"Rapaport et al., NPA 341, 56 (1980), p. 57: samples (ORNL Isotope Division) 'had an enrichment "
                 f"greater than 90 %'; {_t}Sn at >= 90 %, the rest not itemised")}

# -- 16O and 28Si sigma_tot evaluation sets (accepted by Kyle 12-10; docs/elm_integral/eval_16o_28si.md) ----------
#: target key -> {name, target, members {subentry: (range or None, note)}, set_aside {subentry: (range, reason)},
#: flags {subentry: note}}. Labels only, as for 12C: default_use is not changed. Offsets: median local ratio to
#: Finlay over common energies (eval_16o_28si.md); members outside about +-3 % are flagged, not dropped.
EVAL_SETS: dict[str, dict] = {
    "16O": {"name": "16O-sigtot-evaluation-2026-12-10", "target": (16, 8),
            "members": {"13569005": (None, "Finlay et al. 1993 (LANSCE/WNR): reference"),
                        "12882004": (None, "Larson et al. 1980 (ORELA): +1.5 % vs Finlay"),
                        "10377003": (None, "Perey et al. 1972 (ORELA): +0.9 %"),
                        "10177002": ((0.0, 20.0), "Schrack et al. 1972 (NBS), <= 20 MeV: +1.3 %")},
            "set_aside": {"11256017": (None, "Fossan et al. 1961: -5.0 % vs Finlay"),
                          "11256018": (None, "Fossan et al. 1961: -4.8 % vs Finlay")},
            "flags": {}},
    "28Si": {"name": "28Si-sigtot-evaluation-2026-12-10", "target": (28, 14),
             "members": {"13569009": (None, "Finlay et al. 1993 (LANSCE/WNR): reference"),
                         "12882006": (None, "Larson et al. 1980 (ORELA): +1.4 % vs Finlay"),
                         "10070002": (None, "Schwartz et al. 1971 (NBS): +0.6 %"),
                         "22072010": (None, "Weigmann et al. 1987 (Geel): -1.4 %"),
                         "13766002": (None, "Harvey et al. 1977 (ORELA): -0.1 %"),
                         "13766003": (None, "Harvey et al. 1977 (ORELA): +3.4 %")},
             "set_aside": {},
             "flags": {"13766003": "member outside +-3 % of Finlay: median local ratio 1.034 over 1234 common energies "
                                   "(5-20 MeV 1.034; eval_16o_28si.md); flagged, not dropped (Kyle 12-10)"}},
}

#: Pruitt water samples (Kyle 12-10): two normalisation contributions carried separately
#: (payload["normalization_components"]): the Pruitt entry term (group "14661", 1 %, shared by every Pruitt target)
#: and a water-sample term (group "14661/water", shared by the 16O and 18O water results). Sizing: 14661010 against the
#: accepted 16O members over common energies: 0.9524 vs Finlay, members 1.000 (Finlay), 1.0148, 1.0087, 1.0129 (mean
#: 1.0091): Pruitt / members = 0.944, a -5.6 % offset; the water term is 5.6 % (Pruitt et al. 2020 attribute the O
#: from H2O - H to the water subtraction; Kyle's notes 12-09). 14661009 (18O from water) has no independent 18O
#: reference: the same water term is used
WATER_TERM = 0.056
NORM_COMPONENTS: dict[str, list[tuple[str, float, str]]] = {
    sub: [("14661", 0.01, "Pruitt et al. 2020 entry normalisation (AUTHOR_NORM), shared by every Pruitt target"),
          ("14661/water", WATER_TERM, "water-sample (H2O - H subtraction) term: -5.6 % offset of 14661010 against the "
                                      "accepted 16O members over common energies (elm_integral note)")]
    for sub in ("14661010", "14661009")}

# -- Pruitt et al., PRC 102, 034601 (2020), read 12-10 (local papers collection) ------------------------------------
#: water term citation: they subtracted literature hydrogen (Clement 1972, Abfalterer 2001); their D - H difference is
#: 2-3 % off Abfalterer's (p. 6, Fig. 8), attributed to ~1 % normalisation errors in H, D, O and/or C. The H2O areal
#: density 0.1107(3) mol/cm2 (0.3 %, Table I, literature density at 25 C) is inside the 1 % entry term
WATER_TERM_SOURCE = ("Pruitt et al. 2020, p. 6 and Fig. 8 (D - H 2-3 % off Abfalterer; literature H subtracted); size "
                     "5.6 % from the overlapping-range offset of 14661010 against the accepted 16O members")
NORM_COMPONENTS = {k: [v[0], (v[1][0], v[1][1], v[1][2] + "; " + WATER_TERM_SOURCE)] for k, v in NORM_COMPONENTS.items()}

#: entry -> (E0, E1, fraction at E1, source): an energy-dependent systematic, zero below E0 and linear in E to the
#: fraction at E1, added in quadrature to y_err and carried in y_err_sys_point (fully correlated within the set; B2
#: may model it as a shape term). Pruitt state up to ~5 % deviation from Finlay/Abfalterer at 300 MeV (high
#: instantaneous flux). Own comparison (median local ratio, common energies; checkpoint-c data), relative to the
#: 5-50 MeV level: natC vs Abfalterer 13753007 0.994 -> 0.972 / 0.945 / 0.897 / 0.905 in 100-150 / 150-200 / 200-250 /
#: 250-300 MeV; natSn vs Finlay 13569014 0.987 -> 0.973 / 0.942 / 0.911 / 0.891; natPb vs 13753028 0.991 -> 0.968 /
#: 0.945 / 0.918 / 0.908; natNi vs 13753021 1.005 -> 0.984 / 0.955 / 0.938 / 0.921: deficits 1-3, 4-5, 6-9, 7-10 %.
#: The comparison sizes it better than the paper: 0 at 100 MeV rising linearly to 9 % at 300 MeV
ENERGY_SYSTEMATIC: dict[str, tuple[float, float, float, str]] = {
    "14661": (100.0, 300.0, 0.09, "Pruitt et al. 2020 above 100 MeV: high-flux / DAQ systematic (paper: up to ~5 % at "
                                  "300 MeV vs Finlay/Abfalterer); sized from the corpus comparison (elm_integral note): "
                                  "0 at 100 MeV, linear to 9 % at 300 MeV"),
}

#: subentry -> run configuration (Pruitt p. 3-4): Sn and O samples in one configuration (flight path 2554 cm, dead
#: time 228.1 ns), Ni and Rh in another (2709 cm, 159.7 ns); C and Pb not stated. Metadata for B2 correlations
_SN_O = {"group": "14661/sn_o", "flight_path_cm": 2554, "dead_time_ns": 228.1,
         "source": "Pruitt et al. 2020, p. 3-4: 'Sn and O run configuration'"}
_NI_RH = {"group": "14661/ni_rh", "flight_path_cm": 2709, "dead_time_ns": 159.7,
          "source": "Pruitt et al. 2020, p. 3-4: 'Ni and Rh run configuration'"}
RUN_CONFIGURATION: dict[str, dict] = {
    **{s: _SN_O for s in ("14661002", "14661003", "14661004", "14661009", "14661010", "14661011", "14661012",
                          "14661013")},
    **{s: _NI_RH for s in ("14661005", "14661006", "14661007", "14661008")},
}

#: Kyle's rule (12-10): the water term is the paper's 2-3 % (p. 6, Fig. 8) only if 14661010 sits about 2-3 % from the
#: 16O members; the overlapping-range offset is -5.6 % (clearly larger), so no water term is applied and the case is
#: reported for Kyle (no ad-hoc inflation). The two Pruitt water records carry the entry term only, and a flag.
WATER_TERM = None
NORM_COMPONENTS = {}
for _k in ("14661010", "14661009"):
    FLAGGED[_k] = ("Pruitt water sample: 14661010 is -5.6 % from the accepted 16O members over common energies "
                   "(0.9524 vs Finlay; members mean 1.0091), more than the paper's 2-3 % H-subtraction systematic "
                   "(p. 6, Fig. 8): water term not applied, pending Kyle (no ad-hoc inflation)")

# -- Review C (CURATION_REVIEW_C_20261210) interim fixes, each a one-line switch --------------------------------------

#: (1) file target -> ((E_min, E_max), reason): points outside are written but not used by default
#: (selection.default_use_e_range_MeV), until the I(E) = f E diagnostic decides the heavy limits
DEFAULT_USE_E_RANGE_BY_TARGET: dict[tuple[int, int], tuple[tuple[float | None, float | None], str]] = {
    (208, 82): ((1.5, None), "208Pb 10 keV-1.5 MeV not used by default (review C): at I = 0.5 MeV the two ORELA sets "
                             "(13735002, 13732002) still differ by 23 % at 0.51 MeV, 8 % at 1 MeV, 4 % at 1.5 MeV; "
                             "interim until the I(E) = f E diagnostic"),
}
#: (1) heavy targets without a RIPL-3 D0 (48Ca): the nearest-A even-even isotope of the same element with a D0, used
#: unscaled and flagged in limit_details (D0_fallback). Unscaled: no level-density model is assumed here; at
#: I = 0.5 MeV it only matters if 5 D0 > 0.5 MeV
D0_FALLBACK_NEAREST_EVEN_EVEN = True

#: (2) Pruitt water samples: not used by default until Kyle decides (review C: -4 to -5 % vs Finlay at 20-100 MeV)
PRUITT_WATER_HOLDOUT = True
_PRUITT_WATER = ("Pruitt 2020 O from H2O - H (and 18O from H2 18O): -4 to -5 % vs Finlay 13569005 at 20-100 MeV "
                 "(median local ratio, common energies: 5-20 MeV 0.941, 20-100 MeV 0.962, 100-300 MeV 0.951; review C: "
                 "-4.8 % overall, -3.8 % at 20-100 MeV, -6.0 % pooled vs the 16O members), more than the paper's 2-3 % "
                 "H-subtraction systematic (p. 6, Fig. 8); Abfalterer 13753 has no oxygen in EXFOR, so the paper's "
                 "'2 % from [12]' cannot be checked. Not used by default until Kyle decides (review C)")
if PRUITT_WATER_HOLDOUT:
    SET_ASIDE.update({"14661010": _PRUITT_WATER, "14661009": _PRUITT_WATER})

#: (3) Pruitt > 100 MeV drift: fraction at 300 MeV. 0.09 from the corpus comparison; 0.05 is the paper's estimate
#: (Kyle decides). Carried ONLY as a correlated shape component per run configuration (normalization_components,
#: kind "shape"), not in y_err
PRUITT_HIGH_E_FRACTION = 0.09  # alternative: 0.05 (Pruitt et al. 2020)
ENERGY_SYSTEMATIC["14661"] = (100.0, 300.0, PRUITT_HIGH_E_FRACTION, ENERGY_SYSTEMATIC["14661"][3].replace(
    "linear to 9 %", f"linear to {100 * PRUITT_HIGH_E_FRACTION:g} %"))
ENERGY_SYSTEMATIC_AS_SHAPE_ONLY = True

#: (4) entries whose subentries are separate normalisation groups (different runs / samples)
NORM_GROUP_BY_SUBENTRY: dict[str, str] = {
    "13766": "Harvey et al. 1977 (ORELA natSi): 13766002 and 13766003 are different runs with different sample "
             "thicknesses (review C): one normalisation group each",
}

#: (5) D-7 rule for angular points without a statistical error: subentry -> (angles deg, rule, flag)
ANGULAR_MISSING_ERRORS: dict[str, tuple[tuple[float, ...], str, str]] = {
    "C0136002": ((0.30, 4.05), "median relative ERR-S of the set's other points",
                 "Flanders et al. (PRC 40, 1985) 208Pb(p,n) IAS at 134 MeV: the two most forward points have no ERR-S "
                 "in EXFOR; given the set's median relative ERR-S and flagged (review C), never zero error, never "
                 "dropped silently"),
}

#: (7) subentry -> reason: hold-out only, shape only (its normalisation free), with the stated normalisation
HOLDOUT_SHAPE_ONLY: dict[str, str] = {
    "13569012": ("Finlay et al. 1993 90Zr (ZrO2): renormalised by -2.5 % to ENDF/B-VI and composition unknown: kept "
                 "out of training; hold-out, shape only, 3 % normalisation (review C)"),
}
AUTHOR_NORM["13569012"] = (0.03, "Finlay et al., PRC 47, 237 (1993), p. 241: renormalised cases (Ca, Zr, N) carry a "
                                 "3 % normalisation uncertainty")

#: (8) the >= natural-abundance rule's caveat (review C)
FLAGGED["13569010"] = ("Finlay 40Ca: EXFOR/paper 'corrected for uncertain isotopic composition' (+2 % renormalisation "
                       "to ORNL data): read under the >= natural-abundance rule as 40Ca; the correction is the authors'")


# =====================================================================================================================
# Kyle 12-10 (late) decisions A-K (08_S4_DATA_PLAN.md, "Kyle 12-10 (late)"; docs/S4_ISOTOPE_CODED_REPORT.md).
# Each a one-line switch where sensible; they replace the provisional defaults above where they differ.
# =====================================================================================================================

# -- A. isotope-coded samples without a stated composition ------------------------------------------------------------
#: drop the ">= natural abundance" rule (an isotope-coded sample without a stated composition was read as at least
#: natural abundance): every such record is FLAGGED and decided from its paper (ISOTOPE_CODED). False restores the old
#: rule
ISOTOPE_CODED_FLAG_RULE = True
#: proposed threshold: a coded isotope whose natural abundance is at least this is kept as that isotope when the paper
#: is silent or unavailable. Justification: if the sample was natural after all, the bias is at most
#: (1 - a) * max_i |sigma_i / sigma_A - 1|; isotopes of one element differ in sigma_tot by <= ~10 % (A^(2/3) scaling
#: and low-energy structure), so a >= 0.98 bounds the bias by 0.2 %, below the smallest stated normalisation (0.5 %).
#: It keeps 12C (98.94 %), 16O (99.76 %), 232Th, 238U; it does not keep 40Ca (96.94 %), 20Ne (90.48 %), 28Si (92.23 %)
ISOTOPE_CODED_KEEP_ABUNDANCE = 0.98
#: subentry -> decision from the paper / EXFOR text (docs/S4_ISOTOPE_CODED_REPORT.md has the quotes and pages).
#: action: "natural" (recoded as the natural element, X_0 file, composition weights), "isotopic" (stated composition,
#: weights), "author_corrected" (the authors' pure-isotope values, see B), "abundance" (paper silent or unavailable,
#: abundance >= ISOTOPE_CODED_KEEP_ABUNDANCE: kept as the coded isotope, flagged), "unfolded" (an isotope cross
#: section unfolded by the authors from natural and enriched samples), "exclude" (unknown: not used), "superseded".
_GRAPHITE = "EXFOR SAMPLE: {} (a natural chemical form: inference that the isotopic composition is natural)"
ISOTOPE_CODED: dict[str, dict] = {}


def _ic(action: str, subs, source: str, **kw) -> None:
    for s in subs.split():
        ISOTOPE_CODED[s] = {"action": action, "source": source, **kw}


# natural by the paper
_ic("natural", "11326002", "Huddleston et al., PR 117, 1055 (1960), p. 1055: pile-grade graphite")
_ic("natural", "12524007 12524009 12524059", "Coon et al., PR 88, 562 (1952), p. 563: graphite, O2 gas and H2O samples")
_ic("natural", "12640003", "Sleator, PR 72, 207 (1947), p. 211: National Carbon graphite")
_ic("natural", "13850002", "Carpenter, PR 114, 510 (1959), p. 513: bulk high-purity elements")
_ic("natural", "10047011", "Foster & Glasgow, PRC 3, 576 (1971), p. 581: O from B2O3 glass")
_ic("natural", "14170002", "Mishra et al., PRC 44, 2419 (1991), p. 2420: 'The sample used was natural silicon'")
_ic("natural", "C1862002", "Slaus et al., PRC 12, 1093 (1975), p. 1093: 'natural targets'")
# natural by the EXFOR sample text (chemical form; papers unavailable)
for _s, _t in (("20302008", "reactor-grade graphite, 9.984 atoms/b"), ("20909002", "reactor-grade graphite"),
               ("21044002", "reactor-quality graphite cylinders"),
               ("21096002", "reactor-grade graphite, 'about 1.1 percent of C-13 in the graphite'"),
               ("21364004", "graphite in brass cylinders"), ("21864003", "reactor-grade graphite"),
               ("30113004", "solid graphite"), ("30305002", "graphite cylinder"), ("31457002", "nuclear-grade graphite"),
               ("31807002", "element, 2.25 g/cm3 (graphite)"), ("22573004", "REACTION coded 6-C-12 = 6-C-0"),
               ("11151005", "water"), ("21789003", "light and heavy water"), ("20907014", "H2-O16 / D2-O16 water"),
               ("O0579004", "62.0 mg/cm2 SiO2")):
    _ic("natural", _s, _GRAPHITE.format(_t))
# paper silent or unavailable, abundance >= ISOTOPE_CODED_KEEP_ABUNDANCE (12C 98.94 %, 16O 99.76 %)
_ic("abundance", "10037011 11288002 11327002 20910004 21103002 21257002 21378003 30764002 40482002 41382006 "
                 "30141003 30410003 O0247008 O0247010 O0340003 O0368002 O0369002 O1946002 O1947002",
    "no composition in EXFOR or the paper (or the paper unavailable): kept as the coded isotope by natural abundance "
    ">= 98 % (inference: carbon / oxygen samples of natural composition)")
_ic("abundance", "10047094", "Foster & Glasgow, PRC 3, 576 (1971), p. 586: elements > 99.0 % one isotope labelled by "
                             "that isotope: natural Th (232Th 99.98 %), mononuclidic")
_ic("abundance", "13753030", "Abfalterer et al., PRC 63, 044608 (2001), Table I: '826.30-g depleted uranium sample' "
                             "(no assay; depleted U is >= 99.27 % 238U)")
_ic("unfolded", "20261003", "EXFOR SAMPLE: 20Ne cross section derived from a natural-neon measurement and a 98.1 % "
                            "22Ne-enriched sample (Sikkema 1958); the unfolding uncertainty is not stated")
# heavy: stated in EXFOR text the parser missed, or in the paper
_ic("isotopic", "30201003", "EXFOR 30201001 SAMPLE: '99.9 % Ca-40' (paper Z. Phys. 200, 487 unavailable)",
    isotopes=[[40, 20, 0.999]])
_ic("isotopic", "O0341003", "Dicello et al., PRC 2, 488 (1970), p. 490: foils from ORNL, 99.97 % 40Ca",
    isotopes=[[40, 20, 0.9997]])
_ic("isotopic", "11794007", "Haas & Okhuysen, PR 132, 1211 (1963), p. 1212: radiogenic lead, assay 204 0.08 %, 206 "
                            "88.25 %, 207 8.78 %, 208 2.92 %; the total cross section is for the radiolead sample",
    isotopes=[[204, 82, 0.0008], [206, 82, 0.8825], [207, 82, 0.0878], [208, 82, 0.0292]])
_ic("isotopic", "11497030", "Carlson & Barschall, PR 158, 1142 (1967), p. 1143: radiogenic lead, 88 % 206Pb (remainder "
                            "not itemised; filled in natural proportions by the calibration config)",
    isotopes=[[206, 82, 0.88]])
_ic("isotopic", "41517003", "EXFOR SAMPLE: 110.2 g, Pb-206 91.2 %, Pb-207 6.0 %, Pb-208 2.8 % (thesis unavailable)",
    isotopes=[[206, 82, 0.912], [207, 82, 0.060], [208, 82, 0.028]])
_ic("isotopic", "23123002", "EXFOR SAMPLE: '98.3 % enrichment, 99.98 % purity' (ISINN-8 unavailable)",
    isotopes=[[208, 82, 0.983]])
_ic("isotopic", "40075008", "EXFOR SAMPLE: 'Pb-208 98 % purity'", isotopes=[[208, 82, 0.98]])
_ic("isotopic", "41307003", "EXFOR SAMPLE: 'Pb-208 content is 98 %'", isotopes=[[208, 82, 0.98]])
_ic("isotopic", "40935005", "EXFOR SAMPLE: ZrO2, Zr-90 97.20 % (full assay)", isotopes=[[90, 40, 0.972], [91, 40, 0.0075], [92, 40, 0.0079], [94, 40, 0.0096], [96, 40, 0.003]])
_ic("isotopic", "40935007", "EXFOR SAMPLE: ZrO2, Zr-92 92.00 % (full assay)", isotopes=[[90, 40, 0.0446], [91, 40, 0.0147], [92, 40, 0.92], [94, 40, 0.0182], [96, 40, 0.0025]])
_ic("isotopic", "40935008", "EXFOR SAMPLE: ZrO2, Zr-94 92.20 % (full assay)", isotopes=[[90, 40, 0.0429], [91, 40, 0.0147], [92, 40, 0.019], [94, 40, 0.922], [96, 40, 0.0027]])
_ic("superseded", "41382008", "superseded by 41517005 (EXFOR: 'new correction was'; same ORNL sample): set aside")
_ic("exclude", "20435005", "EXFOR 20435001: 'unbroadened cross section' calculated from resonance parameters, not a "
                           "measured average; sample composition not stated")
_ic("exclude", "10721002", "Johnson (ORNL), report, not available; EXFOR states no composition; title 'Total neutron "
                           "cross section of calcium' (inference: natural Ca, 96.9 % 40Ca, below the 98 % threshold). "
                           "Proposal for Kyle: recode as natural Ca (Ca_0, weights) if the title inference is accepted")
_ic("exclude", "12524053", "Coon et al. 1952, Table I: 'Pb 206 Cast' (lead of atomic weight 206, radiogenic; no assay)")
_ic("exclude", "10277002 10277006 10524006", "Lambropoulos 1973 / Smith 1975 (ANL, Mo oxides): composition not stated "
                                             "in EXFOR; NPA papers (Elsevier) unavailable; ANL-NDM-7 (OSTI) may give it")
_ic("exclude", "12191006 12191010", "Day & Levin 1965, private communication: nothing stated")
_ic("exclude", "40302009", "Dyumin 1973: oxides converted to fluorides, no enrichment stated")
_ic("exclude", "40302010", "Dyumin 1973 (148Sm, natural abundance 11.25 %): same entry and SAMPLE text as 40302009, oxides converted to fluorides, no enrichment stated (Kyle 12-11: reviewed exclusion)")
_ic("exclude", "14121002", "Koehler 1997: 'isotopically enriched samples', percentage not stated")
_ic("exclude", "41005027 41005028 41005029 41005030 41005031",
    "Musaelyan 1989: nothing in the total subentries (the elastic subentries 41005032-036 give metal samples of "
    "95.7-99.6 %; transferring them is an inference, not applied)")
_ic("exclude", "14261003", "Harvey 1998 (86Sr), private communication: thickness only")
_ic("exclude", "11452011 11452012 11452013", "Newson et al., Ann. Phys. 8, 211 (1959) (Elsevier, unavailable)")
_ic("exclude", "11876002 11876006 11876010 11876016", "Good & Kim, PR 165, 1329 (1968), p. 1330: separated-isotope "
                                                      "oxides, enrichment not stated")
_ic("exclude", "11370002 11382002 20907022", "18O: composition not stated (BAPS abstract / NP 64, 343 unavailable / "
                                             "Helv. Phys. Acta; D2-18O vessels without assay)")
_ic("author_corrected", "21171004", "EXFOR 21171001: gas 46.6 % 18O, 53.4 % 16O, 'CORRECTED FOR OTHER' isotopes",
    quote="CORRECTED FOR OTHER (isotopes) (EXFOR 21171001)", systematic=None)
_ic("author_corrected", "41517005", "EXFOR SAMPLE: 231.6 g, Pb-206 1.08 %, Pb-207 1.79 %, Pb-208 97.2 %; 'Correction "
                                    "for contribution' of the other isotopes", quote="Correction for contribution "
                                    "(of other Pb isotopes) (EXFOR 41517005)", systematic=None,
    measured=[[206, 82, 0.0108], [207, 82, 0.0179], [208, 82, 0.972]])

# -- B. no double correction ------------------------------------------------------------------------------------------
#: subentry -> {"quote", "source", "systematic" (fraction or None), "measured" (the sample's assay, metadata)}: data the
#: authors already corrected to the pure isotope. They are the pure isotope (composition isotopes [[A, Z, 1.0]]), never
#: composition-weighted; composition.composition_corrected_by_authors carries the quote, the stated correction
#: systematic goes into the normalisation. Audit of every enriched / weighted record: docs/S4_ISOTOPE_CODED_REPORT.md
AUTHOR_CORRECTED: dict[str, dict] = {
    "14661006": {"quote": "the cross section for 64Ni was corrected for the isotopic enrichment of our sample (92.2%) "
                          "using our measured natNi cross section",
                 "source": "Pruitt et al., PRC 102, 034601 (2020), p. 6", "systematic": None,
                 "measured": [[64, 28, 0.922]]},
    "13569010": {"quote": "the mass numbers written on the container were clearly erroneous. We renormalized our "
                          "transmission measurements upward by 2% to two compatible Ca measurements below 80 MeV from "
                          "Oak Ridge",
                 "source": "Finlay et al., PRC 47, 237 (1993), p. 243 (EXFOR: 'corrected for uncertain isotopic "
                           "composition')",
                 "systematic": None, "measured": None,
                 "note": "the renormalised cases carry 3 % normalisation (AUTHOR_NORM, p. 241); inference: the ORNL "
                         "reference may be natural Ca (96.9 % 40Ca)"},
}
for _k, _v in ISOTOPE_CODED.items():
    if _v["action"] == "author_corrected":
        AUTHOR_CORRECTED[_k] = {"quote": _v["quote"], "source": _v["source"], "systematic": _v.get("systematic"),
                                "measured": _v.get("measured")}
AUTHOR_NORM["13569010"] = (0.03, "Finlay et al., PRC 47, 237 (1993), p. 241/243: renormalised cases (Ca +2 % to ORNL, "
                                 "Zr, N) carry a 3 % normalisation uncertainty; Ca composition corrected by the authors")
FLAGGED["13569010"] = ("Finlay 40Ca: container labels 'clearly erroneous' (p. 243), renormalised +2 % to ORNL Ca by "
                       "the authors: the authors' 40Ca values, no composition weights (B), 3 % normalisation")

# -- C. natural samples in X_0 files ----------------------------------------------------------------------------------
#: natural samples are written to their own X_0 files (EXFOR A = 0, as in every corpus), never under the dominant isotope; the >= 90 %
#: light rule and natural Ca -> 40Ca are retired. False restores the dominant-isotope files
NATURAL_IN_OWN_FILE = True
if NATURAL_IN_OWN_FILE:
    LIGHT_NATURAL_AS_ISOTOPE = {}
    NATURAL_CA_AS_40CA = False
    #: mononuclidic exception: natural Th is 99.98 % 232Th (the hold-out keeps it as 232Th); natural U goes to U_0
    HOLDOUT_NATURAL_AS_ISOTOPE = {(0, 90): (232, 90)}
#: per-target settings keyed by an isotope that also hold for the natural element's file (light structure bands)
for _iso in ((12, 6), (16, 8)):
    _nat = (0, _iso[1])
    for _m in (SMOOTH_POTENTIAL, EXCLUDED_BANDS_MEV, RESOLVED_MAX_MEV, SMOOTH_MIN_MEV):
        if _iso in _m and _nat not in _m:
            _m[_nat] = _m[_iso]


def same_element_targets(target: tuple[int, int]) -> set[tuple[int, int]]:
    """The isotope's file and the natural element's file: the evaluation sets cover both (natural C holds most of the
    12C evaluation set: Abfalterer, Finlay, Pruitt measured natural carbon)."""
    return {tuple(target), (0, target[1])}


# -- D. Pruitt water samples in training --------------------------------------------------------------------------------
PRUITT_WATER_HOLDOUT = False
for _k in ("14661010", "14661009"):
    SET_ASIDE.pop(_k, None)
WATER_TERM = 0.05
NORM_COMPONENTS = {
    sub: [("14661", 0.01, "Pruitt et al. 2020 entry normalisation (AUTHOR_NORM), shared by every Pruitt target"),
          ("14661/water", WATER_TERM, "water-sample (H2O - H subtraction) term, Kyle 12-10: 5 %, shared by the 16O and "
                                      "18O water results; " + WATER_TERM_SOURCE.replace("size 5.6 %", "observed")
                                      + " (-5.6 %)")]
    for sub in ("14661010", "14661009")}
for _k in ("14661010", "14661009"):
    FLAGGED[_k] = ("Pruitt water sample (Kyle 12-10): in training with a 1 % entry term (14661) and a 5 % water term "
                   "(14661/water, shared by 16O and 18O); 14661010 is -5.6 % from the accepted 16O members")

# -- E. high-energy drift: symmetric zero-mean shape modes --------------------------------------------------------------
#: Pruitt vs the LANSCE analog family differ by 7-10 % at 250-300 MeV; which family drifts is open (independent data:
#: docs/S4_ISOTOPE_CODED_REPORT.md, section E). Until decided: one zero-mean shape mode per Pruitt run configuration and
#: one shared by Finlay 13569 + Abfalterer 13753, each with a 1-sigma width at 300 MeV covering the whole observed
#: difference (either family alone can carry it). normalization_components only (kind "shape"), never in y_err
HIGH_E_DRIFT_FRACTION = 0.09
PRUITT_HIGH_E_FRACTION = HIGH_E_DRIFT_FRACTION
_DRIFT = ("high-energy drift between Pruitt 2020 and the LANSCE analog family (Finlay 1993 / Abfalterer 2001): 1-3 / "
          "4-5 / 6-9 / 7-10 % in 100-150 / 150-200 / 200-250 / 250-300 MeV (corpus comparison; Pruitt et al. p. 6: in "
          "'one or both approaches'); zero-mean shape mode, 0 at 100 MeV, linear to {} % at 300 MeV (Kyle 12-10)")
ENERGY_SYSTEMATIC = {
    "14661": (100.0, 300.0, HIGH_E_DRIFT_FRACTION, _DRIFT.format(f"{100 * HIGH_E_DRIFT_FRACTION:g}")),
    "13569": (100.0, 300.0, HIGH_E_DRIFT_FRACTION, _DRIFT.format(f"{100 * HIGH_E_DRIFT_FRACTION:g}")),
    "13753": (100.0, 300.0, HIGH_E_DRIFT_FRACTION, _DRIFT.format(f"{100 * HIGH_E_DRIFT_FRACTION:g}")),
}
ENERGY_SYSTEMATIC_AS_SHAPE_ONLY = True
#: entry -> shape-mode group (the Pruitt entries use their run configuration, RUN_CONFIGURATION)
DRIFT_GROUP = {"13569": "lanl_analog/high_energy_drift", "13753": "lanl_analog/high_energy_drift"}

# -- H. per-set low-energy systematics (averaging REPORT, set-to-set disagreements) ------------------------------------
#: subentry -> (E_max MeV, fraction, reason): a set-specific systematic below E_max, a zero-mean shape component
#: (kind "shape", form "step below E_max"), so B2 can let the two sets disagree there without moving the rest
LOW_E_SET_SYSTEMATIC: dict[str, tuple[float, float, str]] = {
    "13732002": (1.5, 0.10, "Harvey 1999 (ORELA, 208Pb) is ~10 % above Carlton 13735002 at 0.6-1.1 MeV (averaging "
                            "REPORT): different detectors (NE110 vs 6Li glass), similar thickness (0.169 vs 0.186 "
                            "atoms/b): a detector / background systematic, not self-shielding"),
    "10721002": (2.5, 0.08, "Johnson 1973 (ORNL, Ca) is 6-11 % above Perey / Schwartz at 0.6-2.5 MeV (averaging REPORT); "
                            "cause not identified"),
}
FLAGGED["13732002"] = ("assumed_enrichment: " + _ORELA_208 + "; low-energy detector / background systematic 10 % below "
                       "1.5 MeV vs Carlton 13735002 (LOW_E_SET_SYSTEMATIC)")

# -- I. approved defaults ------------------------------------------------------------------------------------------------
CALIBRATION_MIN_FRACTION = 0.001
#: fluctuation threshold X (averaging REPORT): 5 %; 40Ca allowed to about 2.5 MeV (Kyle)
FLUCTUATION_THRESHOLD = 0.05
#: per-target lowest usable energy (MeV) at f = 0.05, k = 5, X = 5 % (diagnostics_s4/averaging/REPORT.md, E_low
#: table, rev 2): the default-use limit. Each value is uncertain by one factor-2 bin: points are WRITTEN down to
#: E_low / 2 and used by default from E_low (selection.default_use_e_range_MeV). None: no usable low-energy average
#: (written from the I <= 0.3 E guard, used from the smooth region)
E_LOW_TABLE: dict[tuple[int, int], tuple[float | None, float, str]] = {
    # target: (E_low, guard (I <= 0.3 E from), note)
    (208, 82): (1.28, 0.32, ""), (206, 82): (1.28, 0.18, ""), (0, 82): (0.64, 0.17, ""),
    (40, 20): (2.56, 0.36, "Kyle 12-10: 40Ca allowed to ~2.5 MeV (5.12 at X = 5 %, 2.56-5.12 MeV bin 5.4 +- 0.4 %)"),
    (0, 20): (2.56, 0.36, "natural Ca: the 40Ca value (the diagnostic pooled natural Ca with 40Ca)"),
    (48, 20): (None, 1.84, "Harvey 12955 (0.2-0.58 MeV) lies below the guard"),
    (90, 40): (0.64, 0.038, ""), (0, 40): (0.64, 0.017, ""),
    (0, 28): (1.28, 0.10, "natural Ni (58Ni D0)"), (58, 28): (1.28, 0.10, "natural Ni value"),
    (64, 28): (3.25, 0.20, "data start of the diagnostic's sets"),
    (88, 38): (None, 0.12, "Koehler 13742 ends at 0.17 MeV"),
    (112, 50): (3.89, 0.01, "data start"), (120, 50): (0.04, 0.015, ""), (122, 50): (0.08, 0.027, ""),
    (124, 50): (2.56, 0.028, "Pruitt only; Carlton 0.16-0.32 MeV fluctuates 9.2 %; gap 0.32-2.56 MeV"),
    (0, 50): (0.02, 0.010, ""),
    (144, 62): (None, 0.013, "top bin fails at 21 %: the Macklin sets need curation (G)"),
}
E_LOW_TABLE_SOURCE = ("diagnostics_s4/averaging/REPORT.md rev 2 (reviewed, re-checked 12-10), E_low table at f = 0.05, "
                      "k = 5, X = 5 %; read +-1 factor-2 bin")
#: the I = 0.5 MeV heavy rule and the review-C interim 208Pb range are replaced by the E_low table (I(E) = f E)
HEAVY_LIMIT_FROM_CALIBRATION_AVERAGING = False
DEFAULT_USE_E_RANGE_BY_TARGET.pop((208, 82), None)

# -- F. resonance-region self-shielding ---------------------------------------------------------------------------------
#: a transmission sample of optical depth tau = n sigma_bar (n atoms/b) measures sigma_eff = -ln<T>/n below <sigma>
#: where sigma fluctuates within the resolution: the bias is delta(E) = tau(E) * s(E). s(E), the bias per unit optical
#: depth, from the thin/thick pair Perey natNi 10342002 (0.2304 atoms/b) / 10342003 (0.9211 atoms/b), I = 0.05 E
#: averages (build/s4/scripts_d/ss_cal2.py): thick/thin - 1 = -7.7 / -7.9 / -9.1 / -5.3 / -1.4 % in 0.20-0.41 / 0.41-0.81
#: / 0.81-1.63 / 1.63-3.26 / 3.26-6.51 MeV, Delta tau = 3.4 / 2.4 / 2.2 / 2.2 / 2.5: s = 0.023 / 0.034 / 0.041 / 0.024 /
#: 0.006. The 5 %-of-E fluctuation does NOT predict s (kappa = s / (phi_I^2 / 2) runs 6 -> 550 from 0.2 to 3 MeV): the
#: shielding comes from structure inside the resolution, so s is taken from the pair, as an envelope: 0.04 below
#: 1.63 MeV, 0.024 to 3.26 MeV, zero above (the 3-26 MeV residual 0.5-1 % is within the two samples' normalisations).
#: The natZr thickness series (Salah 12940004-009, 0.001-0.007 atoms/b, tau <= 0.1) shows no thickness trend beyond
#: its +-10-30 % set-to-set scatter at 20-450 keV, consistent with delta <= 0.4 %. Unstated thickness: tau = ln 2
#: (the common "about 50 % transmission" choice; flagged). Carried as a shape component per set
#: (group <subentry>/self_shielding, form "tabulated"), training and hold-out; capped at SELF_SHIELDING_CAP
SELF_SHIELDING = True
SELF_SHIELDING_S: tuple[tuple[float, float], ...] = ((1.63, 0.04), (3.26, 0.024))  # (E_max MeV, s) steps
SELF_SHIELDING_DEFAULT_TAU = float(np.log(2.0))
SELF_SHIELDING_CAP = 0.30
SELF_SHIELDING_SOURCE = ("thin/thick pair Perey natNi 10342002/003 (s = bias per unit optical depth), natZr series "
                         "Salah 12940004-009 as a check; elm_integral section F")
#: prefer thin samples in training: of an entry's sigma_tot sets on one target with stated thickness, a set whose
#: shielding at 1 MeV exceeds that of the entry's thinnest by more than this is not used by default below 3.26 MeV
THIN_PREFERRED_MIN_EXCESS = 0.01

#: (C) natural hold-out elements written to their own X_0 file; value: the isotope whose reference set they are
#: compared with (natural U is 99.27 % 238U)
HOLDOUT_NATURAL_OWN_FILE: dict[tuple[int, int], tuple[int, int]] = {(0, 92): (238, 92)} if NATURAL_IN_OWN_FILE else {}

# -- B audit additions (papers / EXFOR read 12-10; docs/S4_ISOTOPE_CODED_REPORT.md section B) ------------------------
_DICELLO = ("Dicello & Igo, PR 157, 1001 (1967), p. 1013: '(sigma_R)corr, which is the value of (sigma_R)av corrected for "
            "isotope impurities in the targets' (EXFOR C1217001: 'Data corrected for samples impurities')")
_CARLSON95 = ("Carlson et al., Can. J. Phys. 73, 512 (1995) (paper not obtained): EXFOR C0424001 CORRECTION 'Corrected "
              "for ... isotopic impurities'")
for _k in ("C1217014", "C1217016", "C1217017", "C1217018", "C1217020", "C1217022"):
    AUTHOR_CORRECTED[_k] = {"quote": "(sigma_R)corr ... corrected for isotope impurities in the targets",
                            "source": _DICELLO, "systematic": None, "measured": None}
for _k in ("C0424002", "C0424004", "C0424005", "C0424006", "C0424007", "C0424008"):
    AUTHOR_CORRECTED[_k] = {"quote": "Corrected for ... isotopic impurities", "source": _CARLSON95,
                            "systematic": None, "measured": None}
AUTHOR_CORRECTED.update({
    "13569018": {"quote": "the R206 sample was the proper 'sample-out' compensator to obtain a true measure of "
                          "sigma_T(208Pb)", "source": "Finlay et al., PRC 47, 237 (1993), p. 240",
                 "systematic": 0.001, "measured": None,
                 "note": "compensator 'better than three significant figures' (p. 238): 0.1 %, already in AUTHOR_NORM"},
    "10896002": {"quote": "an effectively pure sample of 206Pb (i.e., >99.5%)", "source": "Horen et al., PRC 20, 478 "
                          "(1979), p. 479 (EXFOR METHOD: compensation sample above 70 keV only)",
                 "systematic": None, "measured": None,
                 "note": "below 70 keV uncompensated (88.38 % 206Pb): not used there (DEFAULT_USE_E_RANGE)"},
    "13852008": {"quote": "Corrected for contributions of other isotopes in samples", "source": "Hicks et al., PRC 49, "
                          "103 (1994); EXFOR 13852001 CORRECTION (the paper describes the unfolding for the scattering "
                          "yields; that it covers sigma_tot is an inference)", "systematic": None,
                 "measured": [[206, 82, 0.886], [207, 82, 0.085], [208, 82, 0.029]]},
    "10884005": {"quote": "Corrected for minor isotopic impurities in sample", "source": "Auchampaugh et al. 1979, "
                          "EXFOR 10884005 CORRECTION", "systematic": None, "measured": [[12, 6, 0.9995]]},
    "41348002": {"quote": "For known impurities (-(1-3)mb)", "source": "Enik et al. 1995, EXFOR 41348002 CORRECTION",
                 "systematic": None, "measured": [[208, 82, 0.983]]},
})

# -- G. 88Sr and 144Sm (Kyle 12-10: drop if not usable) ----------------------------------------------------------------
SET_ASIDE.update({
    "13742002": ("88Sr Koehler 2000 (ORELA): ends at 0.171 MeV, in resolved resonances (D0 = 23.7 keV: I = 0.05 E covers "
                 "5 D0 only above ~2.4 MeV); no usable average (averaging REPORT, E_low none). 88Sr is served by the "
                 "natural Sr sets (Sr_0, 82.6 % 88Sr) with composition weights (G)"),
    "13587003": ("144Sm Macklin 1993 thick reprocessed Sm2O3 sample: the oxygen (1.5 O / Sm) appears not subtracted "
                 "(inference: 16O 434 keV resonance at full size in the companion runs; +4.6-6.2 b over the thin run "
                 "13587007 ~ 1.5 sigma(16O)); not usable without an oxygen subtraction (G; Kyle 12-10: drop)"),
    "13587008": ("144Sm Macklin 1993 thick Sm2O3 run: 4.6-6.2 b above 13587007 at 20-190 keV (ratio 0.94 -> 0.57), the "
                 "16O resonances at 0.434, 1.0, 1.31 MeV present: oxygen not subtracted (inference); EXFOR 96.47 % vs the "
                 "paper's compensated 99.61 % (G; Kyle 12-10: drop)"),
    "13587009": ("144Sm Macklin 1993 thick Sm2O3 run: as 13587008, and 13 b at 10-23 MeV against 5.1 b at 14.2 MeV "
                 "(40302009): unreliable above ~3 MeV (G; Kyle 12-10: drop)"),
    "13587007": ("144Sm Macklin 1993 thin capture disk (0.00161 atoms/b): per-point errors ~100 %, below 0.2 MeV only, in "
                 "resolved resonances (averaging REPORT: E_low none) (G; Kyle 12-10: drop)"),
})

# =====================================================================================================================
# Kyle 12-10 answers to the A-K review, and the review's fixes (08_S4_DATA_PLAN.md, last entries; rebuilt on the
# restored 2025 EXFOR tree). Each a one-line switch.
# =====================================================================================================================

# -- Johnson 10721002: natural Ca (worst case), composition-weighted, with the per-set low-energy systematic ----------
JOHNSON_AS_NATURAL_CA = True
if JOHNSON_AS_NATURAL_CA:
    _ic("natural", "10721002", "Johnson (ORNL) 1973, report unavailable, EXFOR states no composition; title 'Total "
                               "neutron cross section of calcium': natural Ca (Kyle 12-10: Ca_0, composition-weighted, "
                               "the worst case)")
    LOW_E_SET_SYSTEMATIC["10721002"] = (2.5, 0.08, LOW_E_SET_SYSTEMATIC["10721002"][2])

# -- Musaelyan 41005027-031 Sn sigma_tot: the assays of the sibling elastic subentries 41005032-036 ------------------
MUSAELYAN_SIBLING_ASSAY = True
SIBLING_ASSAY: dict[str, tuple[str, int, float]] = {  # sigma_tot subentry -> (elastic sibling, A, enrichment)
    "41005027": ("41005032", 116, 0.978), "41005028": ("41005033", 118, 0.985), "41005029": ("41005034", 120, 0.996),
    "41005030": ("41005035", 122, 0.957), "41005031": ("41005036", 124, 0.972)}
if MUSAELYAN_SIBLING_ASSAY:
    for _s, (_sib, _a, _f) in SIBLING_ASSAY.items():
        _ic("isotopic", _s, f"assay from sibling subentry {_sib} (EXFOR SAMPLE '(50-SN-{_a},ENR={_f:.3f}) Metal sample "
                            f"of {100 * _f:.1f}% enrichment'; same entry, same metal samples: inference, Kyle 12-10)",
            isotopes=[[_a, 50, _f]], sibling_assay=_sib)
        FLAGGED[_s] = f"assay from sibling subentry {_sib}: {_a}Sn {100 * _f:.1f} % (Kyle 12-10)"

# -- the 98 % rule accepted; the silent C / O records recoded as natural (X_0) -----------------------------------------
SILENT_CO_AS_NATURAL = True
SILENT_CO = ("10037011 11288002 11327002 20910004 21103002 21257002 21378003 30764002 40482002 41382006 30141003 "
             "30410003 O0247008 O0247010 O0340003 O0368002 O0369002 O1946002 O1947002")
if SILENT_CO_AS_NATURAL:
    _ic("natural", SILENT_CO, "no composition in EXFOR or the paper (or the paper unavailable); carbon / oxygen sample "
                              "with nothing said: natural (Kyle 12-10: 98 % rule accepted, silent C / O recoded as "
                              "natural, X_0 file, composition weights)")

# -- 144Sm sigma_tot dropped (every Macklin set; 13587003/007/008/009 in SET_ASIDE above); 88Sr set aside as before ---

# -- high-energy drift: Pruitt 9 % per run configuration, LANSCE analog family (Finlay / Abfalterer) 5 % ----------------
HIGH_E_DRIFT_FRACTION_PRUITT = 0.09
HIGH_E_DRIFT_FRACTION_ANALOG = 0.05
PRUITT_HIGH_E_FRACTION = HIGH_E_DRIFT_FRACTION_PRUITT
ENERGY_SYSTEMATIC = {
    "14661": (100.0, 300.0, HIGH_E_DRIFT_FRACTION_PRUITT, _DRIFT.format(f"{100 * HIGH_E_DRIFT_FRACTION_PRUITT:g}")),
    "13569": (100.0, 300.0, HIGH_E_DRIFT_FRACTION_ANALOG, _DRIFT.format(f"{100 * HIGH_E_DRIFT_FRACTION_ANALOG:g}")),
    "13753": (100.0, 300.0, HIGH_E_DRIFT_FRACTION_ANALOG, _DRIFT.format(f"{100 * HIGH_E_DRIFT_FRACTION_ANALOG:g}")),
}
ENERGY_SYSTEMATIC_AS_SHAPE_ONLY = True

# -- sets newly readable with the x4i3 fix: reviewed before training (Kyle 12-10) ---------------------------------------
NEWLY_READABLE_REVIEWED = True
if NEWLY_READABLE_REVIEWED:
    for _s in ("O0475002", "O0475005", "O0475006"):
        SET_ASIDE[_s] = ("Meyer (O0475), newly readable with the x4i3 fix: sigma_R ~30 % low for Sn, ~12 % for Pb, C "
                         "0.20 b vs 0.29-0.31 b of the other sets (A-K review; Kyle 12-10: set aside)")
    for _s in ("O0732002", "O0732005", "O0732006"):
        SET_ASIDE[_s] = ("Gooding (O0732), newly readable with the x4i3 fix: sigma_R(Sn) > sigma_R(Pb), unphysical "
                         "(A-K review; Kyle 12-10: set aside)")

# -- thin-preferred rule (fixed): stated thickness, used siblings only, energy overlap ----------------------------------
#: a set is "thicker" when its STATED areal density exceeds that of a used, overlapping sibling by more than this ratio
THIN_PREFERRED_MIN_RATIO = 1.10
#: ... and the extra shielding at 1 MeV, (n - n_thin) x sigma(thin sibling, overlap) x s(1 MeV), exceeds
#: THIN_PREFERRED_MIN_EXCESS (1 %): sigma only sizes the effect of the stated thickness difference
#: thickness read by hand where the SAMPLE text misleads the parser (subentry -> sample_thickness block)
THICKNESS_OVERRIDE: dict[str, dict] = {
    "20302008": {"atoms_per_b": round(1.0 / 9.984, 5), "all_atoms_per_b": [round(1.0 / 9.984, 5)],
                 "source": "EXFOR SAMPLE '9.984 atoms/barn, ... 1.18 cm in thick, reactor grade' (graphite): 1.18 cm "
                           "x ~1.7 g/cm3 is ~0.10 atoms/b, so 9.984 is the inverse thickness in b/atom (inference; "
                           "elm_integral.THICKNESS_OVERRIDE)"},
    "12715003": {"atoms_per_b": 4.91, "all_atoms_per_b": [4.91, 3.20],
                 "source": "EXFOR 12715001 SAMPLE: carbon samples 'C 4.91 AND 3.20 ATOMS/B' (the CH(2) 19.23 / 12.83 "
                           "and CH 8.10 / 6.50 atoms/b samples are for hydrogen); the largest carbon value "
                           "(elm_integral.THICKNESS_OVERRIDE)"},
}

# -- Finlay 13569010: an author RENORMALISATION (+2 % to ORNL Ca), not an isotopic correction -------------------------
AUTHOR_RENORMALISED: dict[str, dict] = {
    "13569010": {"quote": "the mass numbers written on the container were clearly erroneous. We renormalized our "
                          "transmission measurements upward by 2% to two compatible Ca measurements below 80 MeV from "
                          "Oak Ridge",
                 "source": "Finlay et al., PRC 47, 237 (1993), p. 243", "shift": 0.02, "reference": "ORNL Ca",
                 "note": "the authors' 40Ca values (EXFOR target 40Ca) after a +2 % renormalisation to ORNL Ca; not "
                         "an isotopic correction; 3 % normalisation (AUTHOR_NORM, p. 241)"}}
for _k in AUTHOR_RENORMALISED:
    AUTHOR_CORRECTED.pop(_k, None)
FLAGGED["13569010"] = ("author_renormalised: Finlay 40Ca, container mass numbers 'clearly erroneous' (p. 243), "
                       "renormalised +2 % to ORNL Ca by the authors (a renormalisation, not an isotopic correction); "
                       "the authors' values, 3 % normalisation")
AUTHOR_NORM["13569010"] = (0.03, "Finlay et al., PRC 47, 237 (1993), p. 241/243: renormalised cases (Ca +2 % to ORNL, "
                                 "Zr, N) carry a 3 % normalisation uncertainty")

# -- newly readable sigma_tot sets: checks of the A-K review (build/s4/scripts_e/ratio.py; S4_ISOTOPE_CODED_REPORT.md) -
#: Cierjacks 1980 (KfK) C / O: within +-0.7 % (C) and +1.5-2.3 % (O) of Finlay / Abfalterer / Pruitt to 18 MeV, then
#: a progressive departure (C +2 % at 20-24, +3.5 % at 26-30, +4.7 % at 31-32 MeV, the last point +12 %; O -1 % to
#: -3 % above 22 MeV, opposite sign): not only an edge artefact; trimmed to <= 20 MeV
CIERJACKS_MAX_MEV = 18.0  # review 12-10: C already +1-1.6 % at 18-20 MeV
if CIERJACKS_MAX_MEV is not None:
    for _s in ("20742002", "20742003"):
        DEFAULT_USE_E_RANGE[_s] = ((None, CIERJACKS_MAX_MEV), (
            f"Cierjacks 1980 (KfK) departs from Finlay / Abfalterer / Pruitt above ~20 MeV (C +2 to +5 %, O -1 to -3 %, "
            f"opposite signs; the 32 MeV edge point +12 %): default use <= {CIERJACKS_MAX_MEV:g} MeV (A-K review)"))
#: Weigmann 1987 (Geel) natSi is compiled twice (22027002 and 22072010: same paper PRC 36, 585, same 0.07356 atoms/b
#: sample, 3437 common energies, point ratio median 1.000, 5-95 % +-6 %): 22027002 set aside as a duplicate; the
#: "2-5 % low at 3-6 MeV" is the accepted 28Si member 22072010's -1.4 % to -3 % offset, not a new problem
SET_ASIDE["22027002"] = ("duplicate compilation of Weigmann et al. 1987 (PRC 36, 585; Geel, 0.07356 atoms/b): the same "
                         "measurement as 22072010 (28Si evaluation member; point ratio median 1.000 at 3437 common "
                         "energies): set aside to avoid double counting (A-K review)")
EVAL_SETS["28Si"]["set_aside"]["22027002"] = (None, "duplicate compilation of 22072010 (Weigmann 1987)")
#: Weigmann 1976 (ORELA) natMg 10791002 vs 10791010: two runs of the same sample (EXFOR: 'a different run'); the
#: reported 3-5 % offset was a point-mean artefact (unequal sampling of resonances): energy-weighted averages agree to
#: < 0.1 % in every bin 0.5-41 MeV and the point ratio median is 1.000. Both kept, one norm group (10791)
#: 34S Carlton 1984 (12886002, 0.48-1.54 MeV): below the light calibration windows; not used by default
SET_ASIDE["12886002"] = ("34S Carlton 1984 (ORELA) covers 0.48-1.54 MeV only, below the light calibration windows "
                         "(A-K review: out of default training unless the light windows reach below 1.5 MeV)")
#: Takahashi 1987 (OKTAVIAN) 22075221: C coded 12C, a single 14.1 MeV point, composition not stated: natural by the
#: accepted 98 % rule for silent C / O (Kyle 12-10)
if SILENT_CO_AS_NATURAL:
    _ic("natural", "22075221", "Takahashi 1987 (OKTAVIAN), single 14.1 MeV point, composition not stated: silent "
                               "carbon sample, natural (Kyle 12-10: silent C / O recoded as natural)")
#: newly readable sigma_R (x4i3 fix), reviewed: Wilkins & Igo 1963 (O0741, 10 MeV, LRL): Ni 0.666 / 0.700 b vs
#: D0314006 0.655 b at 10.2 MeV; Zr 0.79 b vs D0534007 0.88 b at 9.2 MeV (steep near the barrier); Sn, Mo, Pb have no
#: neighbour within 10 %; errors 6-14 % (Pb 68 %): kept, flagged. Its carbon (O0741003, coded 12C, silent): natural.
#: Turner 1964 (O0150, 28.5 MeV) agrees with its neighbours (40Ca +4 %, 120Sn -1 %, 208Pb +3 %) but states no
#: composition: stays excluded (unknown) until the paper gives the enrichment
if SILENT_CO_AS_NATURAL:
    _ic("natural", "O0741003", "Wilkins & Igo, PR 129, 2198 (1963): carbon coded 12C, composition not stated: silent "
                               "carbon sample, natural (Kyle 12-10)")
for _s in ("O0741008", "O0741015", "O0741016", "O0741017", "O0741019"):
    FLAGGED[_s] = ("newly readable with the x4i3 fix (Wilkins & Igo 1963, 10 MeV): reviewed 12-10; Ni agrees with "
                   "D0314006 within 2-7 %, others without a neighbour; errors 6-14 % (Pb 68 %)")

# -- E_low table refresh at the rebuilt head (12-10; build/s4/scripts_e/averaging, f = 0.05, k = 5, X = 5 %) -----------
#: recomputed on the rebuilt corpus: unchanged for 208Pb 1.28, natPb 0.64, 40Ca 2.56, natCa 2.56 (now its own group),
#: 90Zr 0.64, natNi 1.28, 64Ni 3.25, 112Sn 3.89, 120Sn 0.04, 122Sn 0.08, natSn 0.02; 48Ca, 88Sr, 144Sm none. Lowered
#: (reproducing the 8e71a8e template-swap values): 206Pb 1.28 -> 0.754, natZr 0.64 -> 0.471, both at the start of the
#: written data. Caveat: points are written only down to E_low / 2, so a refresh cannot walk below the current table's
#: half (124Sn: Carlton 13605002 at 0.16-0.32 MeV is no longer written; the walk gives 3.89 at the Pruitt start, the
#: table keeps 2.56). A full refresh needs a build that writes every point to the floor.
E_LOW_TABLE[(206, 82)] = (0.754, 0.18, "refreshed 12-10 (rebuilt head): 0.754 at the written-data start (was 1.28)")
E_LOW_TABLE[(0, 40)] = (0.471, 0.017, "refreshed 12-10 (rebuilt head): 0.471 at the written-data start (was 0.64)")
E_LOW_TABLE_SOURCE += "; refreshed 12-10 at the rebuilt head for 206Pb and natZr (elm_integral, last section)"

# -- Kyle 12-10 (answers to the rebuild report): drop only where other default-use sets cover ------------------------
#: a trim (thin-preferred rule, Cierjacks above 20 MeV) removes a set's energies only where another default-use set of
#: the same sector and target has a point in every factor-COVERAGE_BIN_RATIO bin; where it gives unique coverage the
#: set is kept there with a systematic (self-shielding component; drift step for Cierjacks). Duplicates (22027002) are
#: dropped outright. False restores unconditional trims
DROP_ONLY_WHERE_COVERED = True
COVERAGE_BIN_RATIO = 1.25
#: subentry -> (E cut MeV, shape-systematic fraction if kept above the cut, reason)
COVERAGE_CHECKED_TRIMS: dict[str, tuple[float, float, str]] = {
    "20742002": (CIERJACKS_MAX_MEV, 0.05, "Cierjacks 1980 C: +2 to +4.7 % vs Finlay / Abfalterer / Pruitt at 20-32 MeV"),
    "20742003": (CIERJACKS_MAX_MEV, 0.03, "Cierjacks 1980 O: -1 to -3 % vs Finlay at 22-32 MeV"),
}


# -- review of the rebuild (12-10), Kyle's rule "drop unless unique coverage, else trim or add a systematic" ------------
SET_ASIDE["22027002"] = ("duplicate compilation of Weigmann et al. 1987 (PRC 36, 585; Geel, 0.07356 atoms/b): 99.3 % of "
                         "its y values are identical to 22072010 (28Si evaluation member): dropped (review 12-10)")
#: Weigmann 1976 natMg: 10791002 and 10791010 are not independent (identical y at every point below 0.1 MeV, 38-74 % at
#: 0.1-2 MeV, run scatter ~1 sigma). 10791002 kept: its error budget is documented (ERR-S statistical, 3 % systematic
#: correlated over the whole range, NE-110 detector, dead-time and background corrections, approved by Larson); 10791010
#: (J. Harvey's CD) gives only an 'absolute uncertainty' (default 5 % normalisation). 10791010 used only where
#: 10791002 has no points (its energies above 10791002's last point)
WEIGMANN_MG_KEEP = "10791002"
WEIGMANN_MG_002_MAX_MEV = 39.807
DEFAULT_USE_E_RANGE["10791010"] = ((WEIGMANN_MG_002_MAX_MEV + 1e-6, None), (
    "Weigmann 1976 natMg: not independent of 10791002 (identical y below 0.1 MeV, 38-74 % identical at 0.1-2 MeV); "
    "10791002 kept (documented error budget); 10791010 used only above 10791002's range (review 12-10)"))
#: Poenitz & Whalen (12853001 CORRECTION): 'corrected for dead-time, background and resonance self-shielding': no
#: extra self-shielding mode, no thin-sample preference, flag kept (as other author corrections)
AUTHOR_SELF_SHIELDING_CORRECTED: dict[str, str] = {
    "12853": "EXFOR 12853001 CORRECTION: 'THE DATA WERE CORRECTED FOR DEAD-TIME, BACKGROUND AND RESONANCE "
             "SELF-SHIELDING' (Poenitz & Whalen)"}
#: 12715003: the SAMPLE values are b/atom (same misreading as 20302008): C 4.91 and 3.20 b/atom -> 0.204 and 0.3125
#: atoms/b (2.54 cm diameter graphite cylinders; CH2 19.23 / 12.83 and CH 8.10 / 6.50 are b/atom too)
THICKNESS_OVERRIDE["12715003"] = {
    "atoms_per_b": round(1 / 3.20, 4), "all_atoms_per_b": [round(1 / 4.91, 4), round(1 / 3.20, 4)],
    "source": "EXFOR 12715001 SAMPLE 'C 4.91 AND 3.20 ATOMS/B' read as inverse thicknesses (b/atom; as 20302008): "
              "0.204 and 0.3125 atoms/b, the larger used (review 12-10; elm_integral.THICKNESS_OVERRIDE)"}
#: Green 1973 natZr 10225015/016/017: Zircaloy (grade not stated); kept. Impact (inference): ~1.1 at.% Sn with
#: sigma_Sn / sigma_Zr ~ 1.1-1.3 and ~0.4 at.% Fe / Cr / Ni at ~0.5-0.7 sigma_Zr: |bias| <~ 0.3 %
for _s in ("10225015", "10225016", "10225017"):
    COMPOSITION_OVERRIDES[_s] = {
        "kind": "compound", "element_natural": True,
        "note": "Zircaloy (EXFOR SAMPLE 'Zircalloy sample'; grade not stated; Zircaloy-2/4 ~98.2 % Zr, 1.2-1.7 % Sn, "
                "0.1-0.2 % Fe, 0.1 % Cr, <= 0.05 % Ni by mass); the other elements are not subtracted; estimated "
                "bias <~ 0.3 % (inference)",
        "other_elements": "Sn ~1.5 %, Fe ~0.2 %, Cr ~0.1 %, Ni <= 0.05 % (by mass, typical Zircaloy), not subtracted"}
# the silent carbons of the set-aside Meyer / Gooding entries: natural, for consistency (still set aside)
_ic("natural", "O0475002 O0732002", "carbon coded 12C, composition not stated: silent carbon sample, natural "
                                   "(Kyle 12-10; the sets stay set aside)")
#: Pruitt C / Pb (14661014 / 015) carry their own 9 % drift mode (group 14661/config_not_stated): the paper does not
#: give their run configuration
for _s in ("14661014", "14661015"):
    FLAGGED[_s] = ("Pruitt run configuration not stated in the paper: own 9 % high-energy drift mode "
                   "14661/config_not_stated (review 12-10; for Kyle)")


# ---------------------------------------------------------------------------
# Kyle 12-10 (design): nnd curates and annotates; calibrations split. Review F (CURATION_REVIEW_F_20261210) fixes.
# Every record of the ELM-family corpora carries a ``curation`` block (nn_corpora.annotate): quality status (use /
# excluded with reasons), ``core`` with its reason, the split-ready group key and stratum. There is no train / hold-out
# role in nnd: the split is the calibration's (B2 / elm split tool); the documented default for elm_test is never train.
# ---------------------------------------------------------------------------

#: the corpus for out-of-domain data (Kyle 12-10, refining the design): curated and evaluated exactly as elm /
#: elm_light (same sectors, error treatment), written to data/elm_test with the reason per record (``out_of_domain``)
TEST_CORPUS = "elm_test"
#: out-of-domain reason -> why. A record leaves elm / elm_light for elm_test iff its reason is switched on in
#: OUT_OF_DOMAIN_TO_TEST; "odd-A" is "not yet" (if the training domain extends to odd-A, switch it off and the sets
#: move back)
OUT_OF_DOMAIN: dict[str, str] = {
    "deformed": "deformed actinide (232Th, 238U, natural U): a spherical optical model is not adequate (Kyle 12-09); "
                "an extrapolation test",
    "inverse-kinematics": "rare-isotope beam on hydrogen (inverse kinematics; decision 1): outside the stable targets "
                          "the model is calibrated on; an extrapolation test",
    "odd-A": "odd-A target: not yet in the model's domain (Kyle 12-10); returns to elm / elm_light if the training "
             "domain extends to odd-A",
}
OUT_OF_DOMAIN_TO_TEST: dict[str, bool] = {"deformed": True, "inverse-kinematics": True, "odd-A": True}

# -- Review F (1): EXFOR errors -----------------------------------------------------------------------------------------
#: subentry -> reason: dropped from every evaluated corpus as an EXFOR compilation error (for the NRDC list,
#: docs/EXFOR_ERRORS_FOR_NRDC.md). False keeps them
DROP_EXFOR_ERRORS = True
EXFOR_ERRORS: dict[str, str] = {
    "T0108009": ("EXFOR energy error: EN 134.7 MeV, but the paper (Schwandt et al., PRC 26, 55 (1982), abstract: "
                 "'120Sn(p,p), E = 104 MeV'; no 120Sn at 134.7 MeV) has 120Sn only at 104 MeV; the 17 values are those of "
                 "T0152006 (Kailas et al., PRC 29, 2075 (1984), EN 103.5 MeV, kept), and the last error is 0.0073 mb/sr "
                 "where T0152006 has 0.073 (a typo). Dropped (review F item 1, review G; for the NRDC)"),
}

# -- Review F (3): EXFOR STATUS SPSDD (superseded) ----------------------------------------------------------------------
#: drop every record whose subentry (or its entry's common subentry) carries EXFOR STATUS (SPSDD[,superseding]):
#: superseded data must not be used next to the data that replace them. Applied to the ELM-family corpora
#: (SPSDD_DROP_CORPORA) at query time (integral_curate.apply_exclusions) and at write time (author_errors.drop_reason);
#: the reproduction corpora (kduq, chuq, test, sm3) keep the published selection (none of them holds an SPSDD subentry
#: at 12-10). False keeps them
DROP_SPSDD = True
SPSDD_DROP_CORPORA = ("elm", "elm_light", "elm_test")
#: the SPSDD subentries of the 12-10 corpora (scan of every corpus, build/s4/scripts_g/spsdd_scan.py), with the
#: superseding subentry EXFOR names (None: not named) and whether that one is in the corpus; a test checks the rule
#: drops each
SPSDD_KNOWN: dict[str, tuple[str | None, bool]] = {
    "11286004": ("11286003", True), "11287006": ("11287003", True), "21984054": ("22188045", True),
    "21984089": ("22157033", True), "20302002": ("20302008", True), "20559003": ("22544002", True),
    "22160002": ("22160005", True), "11256011": (None, False), "11256018": (None, False),
}
if DROP_SPSDD:  # Fossan 1961 natO 11256018 was a set-aside 16O evaluation entry; it is no longer written
    for _spec in EVAL_SETS.values():
        for _s in SPSDD_KNOWN:
            _spec["set_aside"].pop(_s, None)

# -- quality: hold-out-for-quality designations become exclusions (Kyle 12-10 design) ----------------------------------
#: subentry -> reason: excluded (selection.default_use False). Replaces HOLDOUT_SHAPE_ONLY (review C (7))
QUALITY_EXCLUDED: dict[str, str] = {
    "13569012": ("Finlay et al. 1993 90Zr (ZrO2): renormalised by -2.5 % to ENDF/B-VI by the authors and the "
                 "enrichment is not stated (composition unknown): excluded (was hold-out, shape only; Kyle 12-10)"),
}
HOLDOUT_SHAPE_ONLY.clear()
#: D-6 high-energy (p,n) recorded as "add_holdout" for having 2-4 points (C0132009-011): not a quality reason; they are
#: candidates like the rest (a split may hold them out)
PN_HIGH_ENERGY = tuple((sec, sub, e, "add_candidate" if act == "add_holdout" else act, ex,
                        why.replace(": too few points to train, hold-out", ": 2 points (a split may hold it out)"))
                       for sec, sub, e, act, ex, why in PN_HIGH_ENERGY)
#: Hansen 197Au / 209Bi (p,n) IAS: odd-A, recorded for D-7 into elm_test (out_of_domain "odd-A")
ANGULAR_SELECTION = tuple((sec, sub, e, "elm_test:odd-A" if act == "add_holdout" else act,
                           why.replace("; odd-A; hold-out only.", "; odd-A: elm_test (out_of_domain 'odd-A').")
                           .replace("(PAR,DA; IAS-NUMB=0); odd-A; hold-out only.",
                                    "(PAR,DA; IAS-NUMB=0); odd-A: elm_test (out_of_domain 'odd-A')."))
                          for sec, sub, e, act, why in ANGULAR_SELECTION)
ANGULAR_OUT_OF_DOMAIN: dict[str, str] = {"T0112003": "odd-A", "T0112004": "odd-A"}

# -- core (Kyle 12-10 design) -------------------------------------------------------------------------------------------
#: a record is ``core`` if it is accurate (agrees with independent sets within its stated errors), precise (small,
#: documented errors) and/or uniquely covers a region of the energy - A - Z space no other default-use set reaches.
#: A calibration's split pins core records (with their groups) to training. Keys: subentries (8 characters; review G:
#: entry keys flagged unintended subentries); every entry has its reason. Status (use / excluded) is separate: an
#: excluded core record is not used. Never set on elm_test records (annotate.block)
CORE_CRITERIA = ("accurate (agrees with independent sets within its stated errors), precise (small, documented "
                 "errors), and/or uniquely covering a region of the energy - A - Z space (no other default-use set "
                 "there)")
CORE: dict[str, str] = {
    "14269003": "Shane et al. 48Ca sigma_tot: the only 48Ca sigma_tot above 10 MeV (unique coverage; review C anchor)",
    "13735002": "Carlton et al. (ORELA 208Pb sigma_tot): dense, precise, the low-energy 208Pb reference (Kyle 12-10 (I) "
                "anchor)",
    "13569010": "Finlay et al. 1993 40Ca sigma_tot (LANSCE): the 40Ca reference to 600 MeV and the only 40Ca sigma_tot "
                "above 80 MeV (unique coverage), 3 % normalisation (review C anchor)",
    **{s: f"12C sigma_tot evaluation member ({EVAL_12C}): {note}" for s, (_, note) in EVAL_12C_MEMBERS.items()},
    **{s: f"{spec_['name']} member: {note}" for spec_ in EVAL_SETS.values()
       for s, (_, note) in spec_["members"].items()},
}
#: proposals for Kyle, NOT applied (each with its reason; adopting one means listing its subentries in CORE, which takes
#: subentry keys only; the core_scan.py threshold is in docs/elm_integral/core_scan.md)
#: (unique coverage from build/s4/scripts_g/core_scan.py: the only used group of a corpus / sector / target / energy-band
#: cell at the 12-10 head)
CORE_PROPOSED: dict[str, str] = {
    "14261": "Harvey (ORELA) 86Sr sigma_tot: the only 86Sr sigma_tot (5113 points, 0-10 MeV): unique coverage",
    "13569": "Finlay et al. 1993 (LANSCE) sigma_tot, all used subentries (13569012 stays excluded): 1-2 % to 600 MeV on "
             "many targets, the 16O / 28Si / 40Ca references; the only 208Pb sigma_tot above 80 MeV: accurate, precise, "
             "unique",
    "13753": "Abfalterer et al. 2001 (LANSCE) sigma_tot: ~1 % from 5 to 560 MeV across A, the high-energy reference with "
             "Finlay: accurate, precise",
    "D0356": "Auce et al. 2005 sigma_R(p) 23-180 MeV, 1-4 % (ERR-SYS documented): the most precise sigma_R set over A",
    "14303": "Mueller et al. 48Ca(n,n) 12-17 MeV: the only 48Ca neutron elastic (isovector lever): unique coverage",
    "13946": "Osborne et al. 40Ca(n,n) 30-80 and > 80 MeV: the only high-energy neutron elastic on 40Ca: unique coverage",
    "O0239": "Lombardi et al. 48Ca(p,p) A_y: the only 48Ca proton A_y at 10-30 MeV: unique coverage",
    "O0178": "Doering et al. (p,n) IAS on 90Zr (30-80 MeV) and 48Ca: the only (p,n) IAS there: unique coverage",
    "D0049": "Carlson et al. (p,n) IAS at 22.8 MeV on 26Mg, 40Ar, 118Sn, 96Zr, ...: the only (p,n) IAS on several "
             "targets at 10-30 MeV: unique coverage",
}


def core_reason(subentry: str) -> str | None:
    """Why a record of ``subentry`` is core, or None (subentry keys only)."""
    return CORE.get(str(subentry)[:8])


def route(out_of_domain: str | None, corpus: str) -> tuple[str, str | None]:
    """(corpus, out_of_domain or None) of a record: elm_test iff its reason is switched on in OUT_OF_DOMAIN_TO_TEST."""
    if out_of_domain and OUT_OF_DOMAIN_TO_TEST[out_of_domain]:
        return TEST_CORPUS, out_of_domain
    return corpus, None


def drop_reason(subentry: str, corpus: str) -> str | None:
    """Why a record of ``subentry`` is dropped from ``corpus`` by the review-F rules (EXFOR errors, SPSDD), or None."""
    sub = str(subentry)[:8]
    if DROP_EXFOR_ERRORS and sub in EXFOR_ERRORS:
        return EXFOR_ERRORS[sub]
    if DROP_SPSDD and corpus in SPSDD_DROP_CORPORA:
        from . import x4text

        sup, by = x4text.superseded(sub)
        if sup:
            return (f"superseded in EXFOR (STATUS SPSDD, "
                    + (f"superseded by {by}" if by else "the superseding subentry not named") + "): dropped (review F "
                    "item 3, elm_integral.DROP_SPSDD)")
    return None


# -- Horen 1979 206Pb sigma_tot above 3.25 MeV (Kyle's deck review, 12-10) ---------------------------------------------
#: Horen, Harvey & Hill, PRC 20, 478 (1979) (EXFOR 10896002, ORELA, 0.38-9.4 MeV): the paper analyses and plots only
#: 85-605 keV; EXFOR's table to 9.4 MeV was received from D. Wiarda in 1999 (STATUS), with no stated upper limit or
#: caveat (BIB: U filter against the gamma flash; compensation sample above 70 keV). Overlapping-range comparison
#: (build/s4/scripts_g/horen.py: Horen averaged over +-2 % at each point of Hicks 13852008, Day 12191006, Foster
#: 10047091, Carlson 11497030; median per factor-1.15 bin): a steady -8 % offset from 0.6 to 3.25 MeV against all four
#: (median -0.078 over 123 points; -6.5 to -9.3 % per bin), then a progressive departure: -10 % at 3.3-3.7, -11 % at
#: 3.7-4.3, -13 % at 4.3-5, -19 % at 5.7-6.5, -28 to -30 % at 7.5-10 MeV. Departure energy: the first bin more than 2 %
#: below the steady offset, 3.25 MeV. Kyle's rule (drop unless unique coverage, else trim or add a systematic): above
#: 3.25 MeV Foster (to 15 MeV) and Carlson (to 7.5 MeV) cover 206Pb, so Horen is not used there (coverage-checked);
#: below, the steady -8 % offset is a normalisation-like difference: a second scale term of HOREN_OFFSET (0.08) is added
#: to the set's default 5 %. The paper's own range (< 0.6 MeV) is below the 206Pb E_low (0.754 MeV) and has no other
#: 206Pb set to compare with but Hicks' 4 points at 0.40-0.55 MeV (+5 % to -40 % pointwise in the resonances)
HOREN_206PB_MAX_MEV = 3.25  # None: no trim
HOREN_OFFSET = 0.08  # None: no added term
_HOREN_WHY = ("Horen et al. 1979 206Pb (paper range 85-605 keV; EXFOR data to 9.4 MeV from D. Wiarda 1999, no stated "
              "limit): a steady -8 % offset against Hicks / Day / Foster / Carlson at 0.6-3.25 MeV, then a progressive "
              "departure to -30 % at 9 MeV (build/s4/scripts_g/horen.py; Kyle deck review 12-10)")
if HOREN_206PB_MAX_MEV is not None:
    DEFAULT_USE_E_RANGE["10896002"] = ((DEFAULT_USE_E_RANGE["10896002"][0][0], HOREN_206PB_MAX_MEV), (
        DEFAULT_USE_E_RANGE["10896002"][1] + f"; not used above {HOREN_206PB_MAX_MEV:g} MeV: " + _HOREN_WHY))
    COVERAGE_CHECKED_TRIMS["10896002"] = (HOREN_206PB_MAX_MEV, 0.10, _HOREN_WHY)
if HOREN_OFFSET is not None:
    NORM_COMPONENTS["10896002"] = [
        ("10896", 0.05, "the set's normalisation (default 5 %, none stated)"),
        ("10896002/offset", HOREN_OFFSET, "observed -8 % offset against the other 206Pb sets at 0.6-3.25 MeV "
                                          "(median -0.078 over 123 points): " + _HOREN_WHY)]


# -- review G (12-10) ---------------------------------------------------------------------------------------------------
#: Horen 10896002: the effective thickness is stated in EXFOR METHOD (not SAMPLE), so the self-shielding term used
#: tau = ln 2; and the cross sections are R-matrix fits to the transmission, not the transmission data (flag)
THICKNESS_OVERRIDE["10896002"] = {
    "atoms_per_b": 0.0989, "all_atoms_per_b": [0.0989],
    "source": "EXFOR 10896002 METHOD: 'Effective purity of sample is >99.5% 206Pb, effective thickness is "
              "0.0989-atoms/barn' (compensated 206Pb sample above 70 keV; below, 0.0257 atoms/b per the paper p. 479); "
              "review G"}
FLAGGED["10896002"] = ("R-matrix derived: EXFOR METHOD 'Cross sections derived from data using R-matrix least squares "
                       "fit' (Horen et al., PRC 20, 478 (1979)); the paper analyses 85-605 keV only (review G)")


# -- Kyle 12-10 decisions on the held items (relayed by the coordinator after review G) -------------------------------
#: (1) core adopted, per subentry, the subentries that carry the stated reason (CORE_PROPOSED kept as the record)
_CORE_ADOPTED: dict[str, tuple[str, str]] = {
    "14261": ("14261002 14261003", "Harvey (ORELA) 86Sr sigma_tot: the only 86Sr sigma_tot: unique coverage"),
    "14303": ("14303004 14303005", "Mueller et al. 48Ca(n,n): the only 48Ca neutron elastic (isovector lever): unique"),
    "13946": ("13946003", "Osborne et al. 40Ca(n,n): the only neutron elastic on 40Ca above 30 MeV: unique coverage"),
    "O0178": ("O0178006 O0178007 O0178008 O0178009 O0178010 O0178011",
              "Doering et al. (p,n) IAS on 48Ca and 90Zr: the only (p,n) IAS there at 30-80 MeV: unique coverage"),
    "D0049": ("D0049008 D0049011 D0049024 D0049031",
              "Carlson et al. (p,n) IAS at 22.8 MeV: the only (p,n) IAS on 26Mg, 40Ar, 96Zr and 118Sn: unique coverage"),
    "13569": ("13569014 13569018", "Finlay et al. 1993 (LANSCE) sigma_tot (Kyle 12-10: the whole entry but 13569012): "
                                   "1-2 % to 600 MeV; the only 208Pb sigma_tot above 80 MeV: accurate, precise, unique"),
    "13753": ("13753010 13753012 13753014 13753021 13753023 13753028",
              "Abfalterer et al. 2001 (LANSCE) sigma_tot, per subentry (never elm_test): ~1 % from 5 to 560 MeV, the "
              "high-energy reference with Finlay: accurate, precise"),
    "D0356": ("D0356002 D0356003 D0356005 D0356006", "Auce et al. 2005 sigma_R(p) 23-180 MeV: precise (1-4 %, "
                                                     "ERR-SYS documented)"),
    "O0239": ("O0239015 O0239017 O0239019", "Lombardi et al. 48Ca(p,p) A_y: the only 48Ca A_y at 10-30 MeV: unique"),
}
ADOPT_CORE_1210 = True
if ADOPT_CORE_1210:
    for _e, (_subs, _why) in _CORE_ADOPTED.items():
        for _s in _subs.split():
            CORE.setdefault(_s, _why)

#: (4) Finlay 13569012 90Zr back to use (the only isotopic 90Zr sigma_tot above 10 MeV), not core. Normalisation: the
#: authors' 3 % for renormalised cases (AUTHOR_NORM, p. 241) (+) a 4 % term (COMPOSITION_NORM) for the -2.5 %
#: renormalisation to ENDF/B-VI (taken whole as 1 sigma) and the unstated enrichment of the ZrO2 sample (other Zr
#: isotopes differ from 90Zr by <= ~4 % in sigma_tot above 5 MeV (A^(2/3)); at an assumed >= 80 % 90Zr that is
#: <= ~1 %; the oxygen subtraction adds ~1-2 %): sqrt(2.5^2 + 2^2 + 1^2) ~ 3.4 %, rounded up to 4 %; total 5 %
FINLAY_90ZR_USE = True
FINLAY_90ZR_EXTRA_NORM = 0.04
if FINLAY_90ZR_USE:
    QUALITY_EXCLUDED.pop("13569012", None)
    ENRICHMENT_NOT_FOUND.pop("13569012", None)
    COMPOSITION_OVERRIDES["13569012"] = {
        "kind": "isotopic", "isotopes": [[90, 40, None]], "lower_bound": 0.80, "assumed_enrichment": True,
        "source": "Finlay et al., PRC 47, 237 (1993): 'ZrO2 sample enriched in 90Zr', no number (Kyle 12-10)",
        "note": "enrichment not stated; assumed >= 80 % 90Zr; the composition uncertainty is in the normalisation "
                "(COMPOSITION_NORM, FINLAY_90ZR_EXTRA_NORM)"}
    COMPOSITION_NORM["13569012"] = (FINLAY_90ZR_EXTRA_NORM, (
        "renormalised -2.5 % to ENDF/B-VI by the authors (taken as 1 sigma) and unstated 90Zr enrichment of the ZrO2 "
        "sample (other isotopes and O subtraction): 4 % in quadrature with the authors' 3 % (Kyle 12-10)"))
    FLAGGED["13569012"] = ("assumed_enrichment + author_renormalised: Finlay 90Zr (ZrO2, enrichment not stated, "
                           "renormalised -2.5 % to ENDF/B-VI); 5 % total normalisation (Kyle 12-10)")

#: (5) deformed natural targets of the elm sigma_tot query: to elm_test with out_of_domain "deformed". natSm: 152Sm
#: (26.7 %) and 154Sm (22.7 %) are rotors (beta2 ~0.3); with 150Sm ~57 % of the sample has beta2 >= 0.16
DEFORMED_TARGETS: dict[tuple[int, int], str] = {
    (0, 62): "natural Sm: ~49 % 152Sm / 154Sm (beta2 ~0.3), deformed (Kyle 12-10)",
}
OUT_OF_DOMAIN["deformed"] = ("deformed target (232Th, 238U, natural U; natural Sm, ~49 % 152/154Sm): a spherical "
                             "optical model is not adequate (Kyle 12-09, 12-10); an extrapolation test")


# =====================================================================================================================
# Kyle 12-11 (08_S4_DATA_PLAN.md, last entry). Each a one-line switch.
# =====================================================================================================================

# -- (a) core is a curated, best-judgement list -------------------------------------------------------------------------
#: Kyle 12-11: "what we don't want to miss in our model". CORE is the curated list itself, each subentry with its reason;
#: no automatic threshold defines it. scripts/core_scan.py only LISTS candidates (unique coverage of a corpus / sector /
#: isotope / projectile cell) to help the curator; a candidate becomes core only by being written into CORE with a
#: reason. CORE_PROPOSED is the historical 12-10 proposal list (adopted per subentry in _CORE_ADOPTED)
CORE_CRITERIA = ("a curated, best-judgement list (Kyle 12-11): records we do not want our model to miss, because they "
                 "are accurate (agree with independent sets within their stated errors), precise (small, documented "
                 "errors) and/or the only data in a region of energy - A - Z; each entry carries its reason. No "
                 "automatic threshold: scripts/core_scan.py only lists unique-coverage candidates")

# -- (b) Pruitt 14661 is core (every used subentry in elm / elm_light, never elm_test) ---------------------------------
_PRUITT = ("Pruitt et al. 2020 (LANSCE, EXFOR 14661): modern, well documented (shared entry normalisation, run-"
           "configuration drift modes, water term; elm_integral sections E / J), 2.5-300 MeV")
PRUITT_CORE = True
PRUITT_CORE_SUBENTRIES: dict[str, str] = {
    "14661006": "the only isotopic 64Ni sigma_tot above ~20 MeV (to 290 MeV): unique coverage",
    "14661004": "the only isotopic 112Sn sigma_tot (3.9-300 MeV): unique coverage",
    "14661003": "the only isotopic 124Sn sigma_tot above ~20 MeV (to 300 MeV): unique coverage",
    "14661009": "the only 18O sigma_tot at higher energies (3-300 MeV, from water): unique coverage",
    "14661008": "natural Ni to 290 MeV with the 64Ni run (same configuration): the reference that ties 64Ni to natNi",
    "14661002": "natural Sn to 300 MeV with the 112Sn / 124Sn runs (same configuration): ties the isotopes to natSn",
    "14661015": "natural Pb to 290 MeV: the same normalisation as the isotopic runs, a check on the Pb references",
    "14661010": "natural O from water to 300 MeV: fixes the water term shared with 18O (14661009)",
    "14661014": "natural C to 290 MeV: 12C sigma_tot evaluation member",
}
if PRUITT_CORE:
    for _s, _why in PRUITT_CORE_SUBENTRIES.items():
        CORE.setdefault(_s, f"{_PRUITT}: {_why}")

# -- (c) the domain rule for "deformed": a rotor, R4/2 >= ~3, from an evaluated level table ---------------------------
#: a target is out of the spherical-model domain iff it is a rotor: R4/2 = E(4+_1)/E(2+_1) >= ROTOR_R42_MIN, from
#: external/rotor_table.csv (RIPL-3 discrete levels via Nook 7a911c5; scripts/make_rotor_table.py; nn_corpora.rotor).
#: 2.9 is "about 3": the ELM-family elements have nothing between 2.64 (22Ne) and 2.996 (12C); 152Sm 3.009, 154Sm
#: 3.255, 232Th 3.284, 238U 3.303 are rotors; the heavy elm isotopes all have R4/2 <= 2.53 (130Ba, 0.1 % of natBa).
#: Replaces the hand list DEFORMED_TARGETS (natSm, justified by beta2 ~0.3) for the elm query; the beta2 cut that
#: defined the ELM target list (spec.MAX_BETA2: 42Ca, 44Ca; elm_evaluation.EXCLUDED_TARGETS: 148Sm) is REPLACED by
#: this rule too (Kyle 12-11; spec.ELM_DOMAIN_RULE): those three are not rotors (R4/2 1.81, 1.97, 2.15) and are ELM
#: targets
ROTOR_R42_MIN = 2.9
#: a natural element is a rotor if rotor isotopes make up at least this atom fraction (natSm: 152Sm + 154Sm 49.5 %);
#: every other natural element of the elm query has none
NATURAL_ROTOR_MIN_FRACTION = 0.10
#: the corpora whose targets the rule routes to elm_test. elm_light is NOT ruled: it holds the light even-even nuclei
#: "deformed or not" by design (Kyle 11-10; the calibration decides); 12C (2.996) and 24Mg (3.012) are rotors by R4/2
ROTOR_RULE_CORPORA = ("elm",)
DEFORMED_BY_ROTOR_RULE = True
if DEFORMED_BY_ROTOR_RULE:
    from . import rotor as _rotor

    DEFORMED_TARGETS = {
        t: f"rotor (Kyle 12-11 domain rule): {_rotor.reason(t)}" for t, role in query_targets().items()
        if not role.startswith("excluded") and corpus_of(t) in ROTOR_RULE_CORPORA and _rotor.is_rotor(t)}
    OUT_OF_DOMAIN["deformed"] = (
        f"deformed target, a rotor (R4/2 = E(4+)/E(2+) >= {ROTOR_R42_MIN:g} from RIPL-3, external/rotor_table.csv; "
        f"a natural element with >= {NATURAL_ROTOR_MIN_FRACTION:.0%} rotor atoms): 232Th, 238U, natural U, natural "
        "Sm (152Sm, 154Sm): a spherical optical model is not adequate (Kyle 12-09, 12-10, 12-11); an extrapolation test")

# -- E_low refresh build switch (12-11) --------------------------------------------------------------------------------
#: True (default): a target of E_LOW_TABLE is written from E_low / 2 (the guard when E_low is None). False: written from
#: the floor (E_FLOOR_MEV), default-use limits unchanged; only for the scratch build that refreshes E_LOW_TABLE (a
#: refresh cannot walk below what is written). Never commit data built with it off. Environment override for that
#: build: NN_E_LOW_WRITE_CUT=0
import os as _os

E_LOW_WRITE_CUT = _os.environ.get("NN_E_LOW_WRITE_CUT", "1") != "0"

# -- E_low refresh at the final curation head (12-11; docs/elm_integral/e_low_refresh_1211.md) ----------------------
#: built once with E_LOW_WRITE_CUT off (every point to the 10 keV floor; scratch, not committed) and re-run with the
#: averaging diagnostic's own scripts (f = 0.05, k = 5, X = 5 %; edge-trimmed grids, leave-one-out estimator, natCa its
#: own group; the conservative envelope max(binned + 1 sd, law) as a cross-check). Same as the rev-2 table except:
#: 206Pb and natZr return to 1.28 / 0.64 (the 12-10 values 0.754 / 0.471 were the written-data start: the walk could not
#: go below E_low / 2), natCa 5.12 (its own group; 2.56-5.12 MeV bin 5.4 +- 0.4 %), and the 40Ca walk itself now stops
#: at 2.56 (2.56-5.12 MeV bin 4.9 +- 0.8 %, natural Ca no longer pooled with it; Kyle: ~2.5 MeV). Read every value +-1 factor-2 bin
E_LOW_REFRESH_1211 = True
#: natural Ca at the 40Ca value (Kyle's ~2.5 MeV allowance carried over) instead of its own refreshed 5.12
NATCA_AT_40CA_VALUE = True  # Kyle 12-11: natural Ca at 2.56 MeV (its own group gives 5.12)
if E_LOW_REFRESH_1211:
    E_LOW_TABLE.update({
        (208, 82): (1.28, 0.322, "refreshed 12-11 (all points to the floor): unchanged"),
        (206, 82): (1.28, 0.183, "refreshed 12-11: 0.64-1.28 MeV bin 7.3 +- 0.7 % (the 12-10 0.754 was the written-data "
                                 "start)"),
        (0, 82): (0.64, 0.173, "refreshed 12-11: unchanged"),
        (40, 20): (2.56, 0.356, "refreshed 12-11: the walk stops at 2.56 (2.56-5.12 MeV bin 4.9 +- 0.8 %, 1.28-2.56 "
                                "9.5 +- 2.6 %); Kyle 12-10: ~2.5 MeV"),
        (0, 20): ((2.56, 0.342, "natural Ca at the 40Ca value (NATCA_AT_40CA_VALUE)") if NATCA_AT_40CA_VALUE else
                  (5.12, 0.342, "refreshed 12-11, natural Ca its own group: 2.56-5.12 MeV bin 5.4 +- 0.4 % (the 12-10 "
                                "table used the 40Ca value 2.56)")),
        (48, 20): (None, 1.84, "refreshed 12-11: no populated bin (Harvey 12955, 0.2-0.58 MeV, below the guard)"),
        (90, 40): (0.64, 0.0376, "refreshed 12-11: unchanged"),
        (0, 40): (0.64, 0.0168, "refreshed 12-11: 0.32-0.64 MeV bin 7.8 +- 2.3 % (the 12-10 0.471 was the written-data "
                                "start)"),
        (0, 28): (1.28, 0.101, "refreshed 12-11: unchanged (natural Ni, 58Ni D0)"),
        (58, 28): (1.28, 0.101, "natural Ni value"),
        (64, 28): (3.25, 0.224, "refreshed 12-11: unchanged (data start of the diagnostic's sets)"),
        (112, 50): (3.89, 0.01, "refreshed 12-11: unchanged (data start)"),
        (120, 50): (0.04, 0.0149, "refreshed 12-11: unchanged"),
        (122, 50): (0.08, 0.0267, "refreshed 12-11: unchanged (0.16 with the envelope, within +-1 bin)"),
        (44, 20): (2.94, 0.243, "12-11 (rotor rule brings 44Ca): Foster 10047103 (2.27-14.9 MeV), the only 44Ca set; "
                                "2.56-5.12 MeV bin 3.3 +- 1.0 % (envelope 4.3 %), 5.12-10.2 1.0 %: the walk reaches the "
                                "data start, raised to the first edge-trimmed average 2.94 MeV"),
        (124, 50): (2.56, 0.0284, "refreshed 12-11 with Carlton 13605002 written again: its 0.16-0.32 MeV bin "
                                  "fluctuates 9.2 +- 1.5 %; gap 0.32-2.56 MeV: unchanged"),
        (0, 50): (0.02, 0.010, "refreshed 12-11: unchanged"),
    })
    E_LOW_TABLE_SOURCE = ("diagnostics_s4/averaging/REPORT.md rev 2 method, refreshed 12-11 at the final curation head "
                          "(build with every point to the floor; f = 0.05, k = 5, X = 5 %; "
                          "docs/elm_integral/e_low_refresh_1211.md); read +-1 factor-2 bin")


# -- Kyle 12-11 (second set): rotor flag in elm_light, Dicello 40Ca flags --------------------------------------------
#: elm_light keeps its rotors (the rule is not applied there: light nuclei "deformed or not", Kyle 11-10 and 12-11);
#: their records carry the flag "rotor_R42: <R4/2> (<note>)" (curation.flags), the natural element by its dominant
#: isotope (spec.ELM_LIGHT_NATURAL)
ROTOR_FLAG_ELM_LIGHT = True
ROTOR_FLAG_NOTES: dict[tuple[int, int], str] = {
    (12, 6): "12C: alpha-cluster structure (oblate ground-state band; R4/2 from the broad 4+ at 13.3 MeV)",
    (24, 12): "24Mg: deformed (prolate ground-state rotational band)",
}
_DICELLO_CE = ("compound_elastic_check: Dicello et al. 40Ca(p,p) 10-22 MeV (PRC 4, 1130): compound elastic likely "
               "important below ~16 MeV (the (p,n) threshold, per the paper); TALYS defaults do not explain the "
               "enhanced backward angles (Kyle 12-11): recheck the compound elastic beyond TALYS defaults")
_DICELLO_SURF = ("low_E_sharp_surface: the authors' fits (PRC 4, 1130; sigma_R companion PRC 2, 488) need a sharper "
                 "surface at low energy (a ~0.3-0.4 fm in the low-energy bin, ~0.5 fm higher), consistent with "
                 "microscopic potentials; a candidate form test (energy-dependent surface diffuseness); revisit how the "
                 "ELM posterior describes this set (Kyle 12-11)")
#: ERR-3 of Dicello O0253 (documented, no numeric change): 25 % of the C/O forward-angle correction, applied below 30 deg
#: lab where the C/O peaks are unresolved, is part of the authors' relative errors; EXFOR's re-digitised O0253017 carries
#: only ERR-1 2 % / ERR-2 5 % / ERR-DIG 3 %. The correction is estimated at <~ 1 %, so its uncertainty is ~0.1-0.3 % of
#: sigma: negligible (Kyle 12-11)
DICELLO_ERR3_NOTE = ("ERR-3 (25 % of the C/O forward-angle correction, < 30 deg lab) is part of the authors' relative "
                     "errors, not in EXFOR's O0253017 (ERR-1 2 %, ERR-2 5 %, ERR-DIG 3 %); correction <~ 1 %, so "
                     "~0.1-0.3 % of sigma: negligible, no numeric change (Kyle 12-11)")
#: subentry -> flags (curation.flags). O0341003 is the 40Ca sigma_R companion (EXFOR REACTION 20-CA-40(P,NON)); O0341002
#: (12C, elm_light) is not flagged
CURATION_FLAGS: dict[str, list[str]] = {
    "O0253017": [_DICELLO_CE, _DICELLO_SURF, "ERR-3 note: " + DICELLO_ERR3_NOTE],
    "O0341003": [_DICELLO_CE, _DICELLO_SURF],
}


def extra_flags(subentry: str, target: tuple[int, int], corpus: str | None) -> list[str]:
    """Flags added to curation.flags: CURATION_FLAGS by subentry; rotor_R42 for elm_light rotors."""
    out = list(CURATION_FLAGS.get(str(subentry)[:8], []))
    if ROTOR_FLAG_ELM_LIGHT and corpus == "elm_light":
        t = tuple(target)
        if t[0] == 0:
            t = spec.ELM_LIGHT_NATURAL.get(t, (None, None))[0] or t
        from . import rotor

        if t[0] and rotor.is_rotor(t):
            out.append(f"rotor_R42: {rotor.r42(t):.3f} ({ROTOR_FLAG_NOTES.get(t, 'rotor by R4/2')}; the rotor rule is "
                       "not applied to elm_light)")
    return out
