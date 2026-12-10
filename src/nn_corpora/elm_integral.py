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

#: (A, Z) or element (0, Z) -> (resolved upper limit MeV, reason): below it sigma_tot is isolated resonances that an
#: energy average at the widths a calibration uses does not smooth; those points are not written (decision 3) and
#: feed only the fluctuation / boundary estimates (fluctuation.boundary). Filled from the data in the notebook
#: (neutron_total) and reviewed; a target with no entry keeps every point.
_RES = ("fluctuation.boundary on the 2025 EXFOR data (notebooks/elm/neutron_total.ipynb, 2026-12-09): below this "
        "energy the 5 %-of-E Lorentz average of {s} still fluctuates by {f} % (> 25 %) beyond statistics; proposal, "
        "for Kyle's review")
#: targets without an entry (Pb, Sn, Ni-0, Mo-92/94, Ba-138, O, Ne, Mg, ...): no bin above 25 %, every point kept.
RESOLVED_MAX_MEV: dict[tuple[int, int], tuple[float, str]] = {
    (12, 6): (2.64559e-08, _RES.format(s='13761003', f=30)),
    (28, 14): (0.358019, _RES.format(s='13766003', f=34)),
    (32, 16): (0.087846, _RES.format(s='20480008', f=30)),
    (40, 18): (0.245548, _RES.format(s='13501003', f=60)),
    (0, 20): (0.484, _RES.format(s='11327003', f=32)),
    (40, 20): (0.352906, _RES.format(s='10721002', f=35)),
    (48, 20): (0.440891, _RES.format(s='12955004', f=40)),
    (64, 28): (0.0352, _RES.format(s='20435005', f=25)),
    (86, 38): (0.000881239, _RES.format(s='14261003', f=36)),
    (88, 38): (0.21806, _RES.format(s='13742002', f=28)),
    (0, 40): (0.0179, _RES.format(s='12940007', f=41)),
    (90, 40): (0.0554898, _RES.format(s='13736002', f=31)),
    (92, 40): (0.011, _RES.format(s='11876006', f=41)),
    (94, 40): (0.007051, _RES.format(s='11876010', f=28)),
    (0, 42): (0.00060676, _RES.format(s='20934007', f=39)),
    (0, 56): (0.000669504, _RES.format(s='11643002', f=26)),
    (0, 62): (0.000101731, _RES.format(s='13587010', f=25)),
    (144, 62): (0.0237124, _RES.format(s='13587007', f=25)),
}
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
    for t, beta2 in spec.BETA2_BY_TARGET.items():
        out[t] = "elm" if beta2 < spec.MAX_BETA2 else "excluded: beta2 >= 0.16 (not an ELM target)"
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
#: an isotopic sample is modelled as that isotope at or above this enrichment; below it as a mixture (decision 7)
ISOTOPIC_MIN = 0.90

#: subentry -> composition block (design 7.1), where the SAMPLE text needs reading by hand. Values are EXFOR's.
COMPOSITION_OVERRIDES: dict[str, dict] = {
    "10338003": {"kind": "compound", "note": "Zircaloy-2, EXFOR SAMPLE: 98.20 % natural Zr, 1.30 % Sn, 0.13 % Fe, "
                                             "0.09 % Cr, 0.05 % Ni; the other elements are not subtracted",
                 "element_natural": True, "other_elements": "Sn 1.30 %, Fe 0.13 %, Cr 0.09 %, Ni 0.05 % (by mass), "
                                                            "not subtracted"},
}
