"""The curation decisions, as data, each with its reason (formerly ``elm_integral``; renamed 12-12).

Mostly the ELM angle-integrated sectors, plus the drops every ELM-family sector reads (EXFOR errors, STATUS SPSDD,
out of domain). sigma_tot(n) (``neutron_total``), sigma_R(p) on the target nucleus (``proton_reaction``) and sigma_R(p) measured in
inverse kinematics, a rare-isotope beam on a hydrogen target (``proton_reaction_inverse``), for the ELM (Z >= 20)
and ELM-light (Z <= 18) corpora. The route is the one of the other ELM sectors: an EXFOR query
(:mod:`nn_corpora.integral_curate`, re-exported by :mod:`nn_corpora.elm_curate`) plus the recorded judgements here,
applied in a readable order by ``scripts/build.py`` (``integral``, ``elm_test_neutron_total``). Methods: ``docs/METHODS.md``; every decision as applied: ``docs/generated/<corpus>/DECISIONS.md``.

Nothing here rescales a measured value. Every drop, flag, error role and normalisation has a reason string; the
curation reports each one it applies (``IntegralResult``), and a decision that matches nothing is reported as unused.

Each table is defined once, with its current value; the comments give the decision, its source and date. Earlier
values are in the git history (reviews A-G, Kyle's 12-09 to 12-11 decisions; 08_S4_DATA_PLAN.md).
"""
from __future__ import annotations

import numpy as np

from . import spec

# ---------------------------------------------------------------------------
# Scope
# ---------------------------------------------------------------------------

SECTORS = ("neutron_total", "proton_reaction", "proton_reaction_inverse")
#: the soft energy cap of every sector (lab MeV; MeV per nucleon in inverse kinematics). A data set with most of its
#: data at or below E_CAP keeps its points up to E_CAP_EXTENDED; one with most of its data above E_CAP keeps only
#: its points at or below E_CAP. "A data set" is a set of points (angle-integrated sectors) or, for the angular
#: sectors, the energies of one EXFOR entry in the sector (``energy_cap``). Calibration windows are the calibrations'
#: choice, not the corpus's
E_CAP = 300.0
E_CAP_EXTENDED = 500.0


def energy_cap(energies) -> float:
    """The top energy kept for a data set whose points (or, angular, whose entry's energies) are ``energies``:
    E_CAP_EXTENDED when more than half of them are at or below E_CAP, else E_CAP."""
    e = np.asarray(energies, dtype=float)
    return E_CAP_EXTENDED if 2 * int(np.count_nonzero(e <= E_CAP)) > e.size else E_CAP


def energy_cap_reason(cap: float, units: str = "MeV") -> str:
    if cap > E_CAP:
        return (f"above {cap:g} {units}: the data set has most of its data at or below the {E_CAP:g} {units} cap, "
                f"so it is kept up to {cap:g} {units}")
    return (f"above the {E_CAP:g} {units} cap: most of the data set's data are above it, so only its data at or "
            f"below {E_CAP:g} {units} are kept")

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
                 "their measured isotope-production cross sections; included, flagged as a lower bound on sigma_R"),
}

#: the (beam nucleus) entries of the inverse-kinematics sector: de Vismes (GANIL), RIKEN B/Be/C/Li/Ne/F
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
#: what an inverse-kinematics code measures (sigma_I vs sigma_R flagged per set, never mixed silently).
#: NON / R: the reaction cross section; INT: the interaction cross section (removal of the beam nucleus, which
#: excludes inelastic excitation and so is below sigma_R at low energy); ABS: EXFOR "absorption", read here as an
#: interaction cross section for the one curated case (E2018, design section 3).
INVERSE_MEASURED = {"NON": "sigma_R", "R": "sigma_R", "INT": "sigma_I", "ABS": "sigma_I"}

# ---------------------------------------------------------------------------
# Exclusions and drops (subentry or entry -> reason)
# ---------------------------------------------------------------------------

#: not written. The duplicates: the dropped member of each pair, with the kept one
EXCLUDED: dict[str, str] = {
    **{f"13569{k:03d}": "Finlay et al., PRC 47, 237 (1993): EXFOR STATUS 'final values being withheld pending "
                        "renormalization of data'" for k in (6, 7, 15, 16)},
    "40585": ("Dyumin et al. (14.2 MeV, ten isotopes): EXFOR states the error source is not specified, so the "
              "uncertainties cannot be classified; dropped"),
    "10377008": ("Perey et al. (1972), EXFOR 14-SI-OXI(N,TOT): a SiO2 sample filed as natural Si; "
                 "sigma/[sigma(Si) + 2 sigma(O)] = 1.009 over 6-28 MeV: the oxide's cross section, "
                 "not silicon's; dropped"),
    "O0325005": ("19F sigma_R: EXFOR tabulates the teflon molecule (CF2), not fluorine; to be reported to "
                 "the NRDC"),
    "14203002": "the same data as 13766002 (identical values at all 5352 energies, ORELA natSi compiled twice); "
                "13766002 kept",
    "14203003": "the same data as 13766003 (identical values at all 5931 energies); 13766003 kept",
    "22052003": "82 % of values identical to 22072010 (Weigmann, Geel natSi) at 3843 common energies; 22072010 kept "
                "",
    "11460003": "subset of 11460002 (same entry, identical values at its 77 energies)",
    "E2350003": "the same value as E2174002 (19C + p at 40 MeV/u; Yamaguchi 2011 re-reports Tanaka 2010); E2174002 "
                "kept (the first publication)",
    "E2350004": "the same value as E2174003 (20C + p at 40 MeV/u); E2174003 kept",
    # 208Pb sigma_tot review: 208Pb keeps Harvey 1999 (13732002), Finlay 1993 (13569018) and Carlton 1991 (13735002)
    "12215003": ("Fowler et al. 1962 (208Pb sigma_tot, 0.72-1.89 MeV): 208Pb sigma_tot is taken from Harvey 1999, "
                 "Finlay 1993 and Carlton 1991, which cover these energies"),
    "10047092": ("Foster & Glasgow 1971 (208Pb sigma_tot): the sample is 72 % 208Pb (27.8 % 207Pb); 208Pb sigma_tot is "
                 "taken from Harvey 1999, Finlay 1993 and Carlton 1991, which cover these energies with enriched "
                 "samples"),
    "41518002": ("Laptev et al. 2004 (natPb sigma_tot): preliminary, and about -11 % against the other natPb sets "
                 "with an energy-dependent offset; dropped"),
}
#: subentry -> (E_max MeV, reason): points above E_max removed (as elm_light.POINT_ENERGY_MAX)
POINT_ENERGY_MAX: dict[str, tuple[float, str]] = {
    "22184003": (5.0, "Moxon et al. (natC sigma_tot): EXFOR STATUS 'the cross section above 5 MeV are not thought to "
                      "be meaningful' (background, gamma flash); 1.5-3x the other 12C sets above 5 MeV"),
    "13735002": (17.25, "Carlton et al. 1991 (208Pb sigma_tot): the last 3 points (17.26-17.67 MeV) lie +11, +32 and "
                        "+24 % above Finlay 1993 and Harvey 1999 at the same energies"),
}
#: target (A, Z) -> (subentries kept, reason): the hand-picked sigma_tot sets of a target. Every other sigma_tot set of
#: the target is dropped with the reason. Systems not listed keep every set (their proposed keep lists are on the
#: review pages, from the consistency report)
SIGMA_TOT_KEEP: dict[tuple[int, int], tuple[tuple[str, ...], str]] = {
    (0, 82): (("13753028", "14661015", "10069002", "12882015"),
              "natPb sigma_tot keeps the hand-picked sets Abfalterer 2001 (13753028), Pruitt 2020 (14661015), Schwartz "
              "1974 (10069002, 0.47-15 MeV) and Larson 1980 (12882015): dense, documented and consistent with each "
              "other. Below Schwartz's start at 0.47 MeV the kept sets have no data: the 0.32-0.47 MeV part of the "
              "integral check band (0.32-0.64 MeV), where other natPb sets have points, is not covered"),
}
#: sparse sigma_tot sets: a set with fewer than SPARSE_MIN_POINTS points is dropped where denser sets (at least
#: SPARSE_MIN_POINTS used points) of the same target have a point within a factor SPARSE_COVER_RATIO in energy of each
#: of its points; a sparse set with an energy no denser set covers is kept
SPARSE_MIN_POINTS = 10
SPARSE_COVER_RATIO = 1.25

#: subentry -> reason: dropped from every evaluated corpus as an EXFOR compilation error (for the NRDC
#: list, docs/EXFOR_ERRORS_FOR_NRDC.md)
EXFOR_ERRORS: dict[str, str] = {
    "T0108009": ("EXFOR energy error: EN 134.7 MeV, but the paper (Schwandt et al., PRC 26, 55 (1982), abstract: "
                 "'120Sn(p,p), E = 104 MeV'; no 120Sn at 134.7 MeV) has 120Sn only at 104 MeV; the 17 values are those of "
                 "T0152006 (Kailas et al., PRC 29, 2075 (1984), EN 103.5 MeV, kept), and the last error is 0.0073 mb/sr "
                 "where T0152006 has 0.073 (a typo). Dropped; reported to the NRDC as a compilation error"),
    "12844007": ("EXFOR copy error: the 13.9 MeV 208Pb(n,n) A_y block repeats the 9.97 MeV block (same angles, values "
                 "and errors), and the 9.97 MeV block duplicates 13635002 (Floyd thesis 1981); the genuine 13.9 MeV "
                 "measurement is 12859002 (Floyd et al., PRC 25, 1682 (1982)). Dropped; to be reported to the NRDC as a "
                 "compilation error"),
    **{s: ("EXFOR compilation error: 40617007 (92Zr) and 40617008 (94Zr) sigma_tot carry the same 4 points "
           "(0.442-0.637 MeV: 12.74, 8.79, 9.52, 8.48 b), and the SAMPLE of 40617008 reads 40-ZR-100 (ENR=0.922), "
           "which does not match its 94Zr reaction: neither can be attributed to its isotope. Dropped; to be "
           "reported to the NRDC as a compilation error") for s in ("40617007", "40617008")},
}

#: drop every record whose subentry (or its entry's common subentry) carries EXFOR STATUS
#: (SPSDD[,superseding]): superseded data must not be used next to the data that replace them. Applied to the
#: ELM-family corpora (SPSDD_DROP_CORPORA) at query time (integral_curate.apply_exclusions) and at write time
#: (drop_reason); the reproduction corpora (kduq, chuq, test, sm3) keep the published selection (none of
#: them holds an SPSDD subentry)
SPSDD_DROP_CORPORA = ("elm", "elm_light", "elm_test")
# Whole-record exclusions of the evaluated corpora: no author source of
# uncertainty, duplicates, inconsistent or miscompiled sets (docs/METHODS.md)

#: subentries removed from every evaluated corpus: no author statement of the per-point uncertainty could be found
#: (no paper available, or the paper gives none), so the data would rest on the reader error alone.
DROP_FLAGGED = {
    "F1173002", "O0079006", "O0083016", "O0083019", "O0225146", "O0254009", "O0254010", "O0259002",
    "O0272002", "O0370002", "O0372013", "O0372014", "O0382002", "O0384002", "O0384003", "O0387002",
    "O0446002", "O0446003", "O0458004", "O0553004", "O0553006", "O0553010", "O0553014", "O0580002",
    "O1103004", "O1103006", "O1103012", "O1103014", "O1109002", "O1109004", "O1109005", "O1109006", "O1109008",
    "O1199008", "O1199009",
    # entering ELM with its 0 MeV window and 112Sn; EXFOR only, the publications not checked
    "F1407013", "O1823002", "F0930002",
    # entering ELM with the rotor rule: Bane et al., NPA 116, 580 (1968), 42Ca / 44Ca(p,p) at 22.85 MeV,
    # STATUS CURVE (CAJaD), DATA-ERR "data-point reader uncertainty"; EXFOR only, the publication not checked
    "O0440002", "O0440004",
    # entering ELM with the 500 MeV soft cap: Djalali et al., NPA 380, 42 (1982), 208Pb(p,p) at 201 MeV, CURVE (CAJaD),
    # DATA-ERR "data-point reader uncertainty"; no tabulated twin in the corpora; EXFOR only, the publication not checked
    "O0270002",
}
#: EXFOR entries (5 characters) or subentries (8) removed from every evaluated corpus as inconsistent -> reason
DROP_INCONSISTENT = {
    "14662004": ("dropped as inconsistent: Pruitt, thesis (2019), 124Sn(n,n) 11 MeV lies 1.4-2.5x above "
                 "Rapaport et al. (10817010) at the same energy and 1.57x KD03 (median), while Pruitt's own 17 MeV set "
                 "(14662005) agrees with KD03 (0.95); neither TALYS compound elastic (0.003 mb) nor the 2+ inelastic "
                 "(2-5 mb/sr vs a 12-110 mb/sr excess) accounts for it; 10 % errors on both sets leave chi2 46/16"),
    "C0622": ("dropped as inconsistent: Moyer, Finlay et al., NPA 352, 221 (1981) "
              "92Mo(p,p) 25-45 MeV quotes 0.1-0.7 % errors with no normalisation, departs 1.4-2.5x from both KD03 and "
              "the ELM-Lane prior centre away from forward angles, and is ~2x off D0295010 at 30 MeV"),
}

#: EXFOR entries (5 characters) or subentries (8) removed from every evaluated corpus because EXFOR misstates the
#: data's units -> reason
DROP_MISCOMPILED = {
    "F1127": ("dropped as miscompiled in EXFOR: Guzhovskii et al., Izv. AN SSSR "
              "37, 1880 (1973), 118-124Sn(p,p) 6.5-7.5 MeV, sigma/sigma_Ruth tabulated as NO-DIM 1014, 985, ... "
              "below the Coulomb barrier, i.e. per mille: 1000x KD03 at every point (log offset -6.9)"),
}

#: EXFOR entries (5 characters) or subentries (8) whose elastic data the authors already corrected for compound
#: elastic scattering -> reason. ``scripts/talys_compound.py apply`` does not subtract TALYS compound elastic from them
#: again (Kyle 12-16): their ``_direct`` copy is the measured value, with an ``add_model`` step of zero CE that says
#: why. Ferrer, Carlson & Rapaport, NP/A 275, 325 (1977), 11 MeV (n,n): EXFOR codes the A <= 60 subentries as the
#: direct-interaction part (SF5 DI); for A > 60 it states that the compound contribution is below the quoted error.
#: ``tests/test_talys_compound.py`` checks the table against EXFOR (every elastic subentry coded DI is in it)
COMPOUND_SUBTRACTED_BY_AUTHORS: dict[str, str] = {
    "10633": ("the authors already removed compound elastic: EXFOR 10633001 ANALYSIS 'Data corrected for compound "
              "elastic contribution.' (Ferrer, Carlson & Rapaport, NP/A 275, 325 (1977); the A <= 60 subentries are "
              "coded DI, the direct-interaction part; for A > 60 EXFOR adds 'compound nucleus contribution is less "
              "than quoted uncertainty'); TALYS compound elastic is not subtracted again"),
}


def compound_subtracted_by_authors(subentry: str) -> str | None:
    """Why the compound elastic of ``subentry`` is not subtracted again, or None."""
    for key in (subentry[:8], subentry[:5]):
        if key in COMPOUND_SUBTRACTED_BY_AUTHORS:
            return COMPOUND_SUBTRACTED_BY_AUTHORS[key]
    return None


#: the same table compiled in two EXFOR entries: subentry dropped -> reason. The rule: for the same authors and paper
#: the later, direct compilation is kept, unless EXFOR's annotations (STATUS, a preliminary mark) say otherwise; where
#: a later paper reuses an earlier measurement, the original compilation is kept. The pairs were found by comparing
#: every data set of the entries (angle and value, to 4 significant digits). ELM family only (SPSDD_DROP_CORPORA),
#: whose queries read both copies; the reproduction corpora keep the published selection (kduq holds E0166013 and
#: E1201015 without their O0032 twins)
_SAME_TABLE: tuple[tuple[str, str, int, int], ...] = (  # (dropped, kept, identical points, points)
    ("E0166002", "O0032052", 27, 27),
    ("E0166003", "O0032052", 27, 27),
    ("E0166004", "O0032003", 26, 26),
    ("E0166005", "O0032003", 26, 26),
    ("E0166006", "O0032053", 27, 27),
    ("E0166007", "O0032053", 27, 27),
    ("E0166008", "O0032054", 31, 31),
    ("E0166009", "O0032054", 31, 31),
    ("E0166010", "O0032055", 24, 24),
    ("E0166011", "O0032055", 24, 24),
    ("E0166012", "O0032002", 30, 30),
    ("E0166013", "O0032002", 30, 30),
    ("E0166014", "O0032056", 29, 29),
    ("E0166015", "O0032056", 29, 29),
    ("E0166016", "O0032057", 23, 23),
    ("E0166017", "O0032057", 23, 23),
    ("E0166018", "O0032058", 29, 29),
    ("E0166019", "O0032058", 29, 29),
    ("E0166020", "O0032059", 31, 32),
    ("E0166021", "O0032059", 32, 32),
    ("E0166022", "O0032060", 32, 32),
    ("E0166023", "O0032060", 32, 32),
    ("E0166024", "O0032061", 34, 34),
    ("E0166025", "O0032061", 34, 34),
    ("E0166026", "O0032066", 34, 34),
    ("E0166027", "O0032066", 34, 34),
    ("E0166028", "O0032021", 26, 26),
    ("E0166029", "O0032021", 26, 26),
    ("E1201006", "O0032008", 31, 31),
    ("E1201007", "O0032008", 31, 31),
    ("E1201004", "O0032015", 33, 33),
    ("E1201005", "O0032015", 33, 33),
    ("E1201014", "O0032025", 51, 51),
    ("E1201015", "O0032025", 51, 51),
    ("E1201002", "O0032062", 28, 28),
    ("E1201003", "O0032062", 27, 28),
    ("E1201008", "O0032063", 30, 30),
    ("E1201009", "O0032063", 30, 30),
    ("E1201010", "O0032064", 32, 32),
    ("E1201011", "O0032064", 32, 32),
    ("E1201012", "O0032065", 33, 34),
    ("E1201013", "O0032065", 33, 34),
    ("T0152003", "T0108007", 14, 14),
    ("T0152007", "T0108008", 16, 17),
    ("T0152002", "T0108011", 14, 14),
)


def _same_table_reason(drop: str, keep: str, same: int, n: int) -> str:
    pts = "every point identical" if same == n else f"{same} of {n} points identical"
    if keep.startswith("O0032"):
        return (f"Sakaguchi et al., 65 MeV (p,p): the same table as {keep} ({pts}), from the tables of Memoirs of the "
                f"Faculty of Science, Kyoto University, Series A 36 (1983); {keep} compiles that table directly, with "
                f"the corrections and the data replaced by the author's (EXFOR history), while this entry converts the "
                f"NRDF copy: {keep} is used, this copy dropped")
    return (f"Kailas et al., PRC 29, 2075 (1984): the same table as {keep} (Schwandt et al., PRC 26, 55 (1982); {pts}), "
            f"the measurement the later paper reuses; {keep} is the original compilation, approved by the author, "
            f"while this entry's BIB records no reply from the first author to the proof: {keep} is used, this copy "
            f"dropped")


DROP_DUPLICATE_COMPILATION: dict[str, str] = {d: _same_table_reason(d, k, s, n) for d, k, s, n in _SAME_TABLE}


#: preliminary data: subentry -> the subentry holding the final data in EXFOR, or None where the final data are not in
#: EXFOR. The rule: a set with EXFOR STATUS (PRELM), or marked preliminary in its REFERENCE or STATUS text, is excluded
#: when the final data are in EXFOR; a set whose final data are not in EXFOR is excluded only by a decision listed
#: here (None). Found by hand from the BIB text (STATUS, REFERENCE, TITLE, REL-REF) of the subentries in use; an
#: incidental mention (a preliminary conference report beside the final reference the data come from) is not one.
PRELIMINARY: dict[str, str | None] = {
    # n+12C elastic 14.1 MeV, tagged neutrons: REFERENCE "Preliminary data" (the strips of Fig. 3); the final data were
    # published in a university journal and are not compiled
    "41752002": None,
    # n+natNi sigma_tot: STATUS (PRELM) "Preliminary data", received on magnetic tape; no final set compiled
    "10342002": None,
    "10342003": None,
}


def preliminary_reason(final: str | None) -> str:
    return ("preliminary data; the final data are not in EXFOR" if final is None else
            f"preliminary data; the final data are in EXFOR {final}")


def drop_rule(subentry: str, corpus: str) -> tuple[str, str, str] | None:
    """(register, key, reason) of the rule that removes a subentry from a corpus (angular and integral sectors
    alike), or None if it is kept. In order: EXFOR compilation errors (``EXFOR_ERRORS``), EXFOR STATUS SPSDD (in
    ``SPSDD_DROP_CORPORA``), preliminary data (``PRELIMINARY``), the reader-error cleaning (``DROP_FLAGGED``; digitised
    copies of tabulated data: ``elm_curate.drop_duplicate_records``), one table compiled twice
    (``DROP_DUPLICATE_COMPILATION``) and the inconsistent or miscompiled sets. Only the
    evaluated corpora (``author_errors.SCOPE``) drop; applied where the records are built
    (elm_curate.finalize, integral_curate.apply_exclusions, corpus.curate for the evaluated copies)."""
    from .author_errors import SCOPE
    from . import x4text

    if corpus not in SCOPE:
        return None
    sub = str(subentry)[:8]
    if sub in EXFOR_ERRORS:
        return "decisions.EXFOR_ERRORS", sub, EXFOR_ERRORS[sub]
    if corpus in SPSDD_DROP_CORPORA:
        sup, by = x4text.superseded(sub)
        if sup:
            return "decisions.SPSDD_DROP_CORPORA", sub, (
                "superseded in EXFOR (STATUS SPSDD, " + (f"superseded by {by}" if by else
                                                         "the superseding subentry not named")
                + "): superseded data are not used next to the data that replace them")
    if sub in PRELIMINARY:
        return "decisions.PRELIMINARY", sub, preliminary_reason(PRELIMINARY[sub])
    if sub in DROP_DUPLICATE_COMPILATION and corpus in SPSDD_DROP_CORPORA:
        return "decisions.DROP_DUPLICATE_COMPILATION", sub, DROP_DUPLICATE_COMPILATION[sub]
    if sub in DROP_FLAGGED:
        return "decisions.DROP_FLAGGED", sub, (
            "dropped in reader-error cleaning: no author statement of the per-point uncertainty was found (paper "
            "unavailable or silent), so the data would rest on the EXFOR reader (digitisation) error alone")
    for key in (sub, sub[:5]):
        if key in DROP_INCONSISTENT:
            return "decisions.DROP_INCONSISTENT", key, DROP_INCONSISTENT[key]
        if key in DROP_MISCOMPILED:
            return "decisions.DROP_MISCOMPILED", key, DROP_MISCOMPILED[key]
    return None


def drop_reason(subentry: str, corpus: str) -> str | None:
    """Why a subentry is removed from a corpus, or None if it is kept (``drop_rule``)."""
    rule = drop_rule(subentry, corpus)
    return None if rule is None else rule[2]


#: the SPSDD subentries of the corpora (a one-off scan of every corpus), with the
#: superseding subentry EXFOR names (None: not named) and whether that one is in the corpus; a test checks the rule
#: drops each
SPSDD_KNOWN: dict[str, tuple[str | None, bool]] = {
    "11286004": ("11286003", True), "11287006": ("11287003", True), "21984054": ("22188045", True),
    "21984089": ("22157033", True), "20302002": ("20302008", True), "20559003": ("22544002", True),
    "22160002": ("22160005", True), "11256011": (None, False), "11256018": (None, False),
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
    "14661": (0.01, "Pruitt et al., PRC 102, 034601 (2020): overall normalisation about 1 % "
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
    # phase (b): the authors' stated values, per entry
    "14825": (0.007, "Lisowski et al., NSE 198, 1901 (2024), EXFOR ERR-ANALYS: systematic uncertainties 'between "
                     "0.5-0.7%' (not tabulated); the upper end"),
    "21103": (0.01, "Bowen et al., NP 22, 640 (1961), EXFOR ERR-ANALYS: systematic errors 'less than 1% for the "
                    "other cross section' (than hydrogen)"),
    # unfolded / compensating-sample sets carry the unfolding uncertainty. Finlay et al., PRC 47, 237
    # (1993), p. 238: 'The compensator method worked to better than three significant figures in the sense that it
    # yielded the same cross sections as the isotopically enriched sample' (Table I gives the thicknesses without
    # uncertainties): 0.1 % added in quadrature to the stated 0.5 % normalisation
    "13569018": (float(np.hypot(0.005, 0.001)), (
        "Finlay et al., PRC 47, 237 (1993): ERR-ANALYS normalisation < 0.5 % (+) 0.1 % unfolding (compensating-sample "
        "method, p. 238: agreement with the enriched sample 'to better than three significant figures'); method: R208 + "
        "natural Pb measured against the matched R206 compensator (Table I thicknesses)")),
    # in use since with COMPOSITION_NORM["13569012"]
    "13569012": (0.03, "Finlay et al., PRC 47, 237 (1993), p. 241: renormalised cases (Ca, Zr, N) carry a "
                       "3 % normalisation uncertainty"),
    # Finlay 40Ca: an author renormalisation (AUTHOR_RENORMALISED)
    "13569010": (0.03, "Finlay et al., PRC 47, 237 (1993), p. 241/243: renormalised cases (Ca +2 % to ORNL, "
                       "Zr, N) carry a 3 % normalisation uncertainty"),
}
#: subentries whose combined per-point error contains the stated normalisation: it is removed from the per-point
#: error in quadrature (not below the statistical floor of the ELM evaluation, 2 %), so it is not counted twice
NORM_IN_POINT_ERROR = {"10468002", "10468005", "14269003"}

#: subentry -> (rule, citation): per-point errors from the paper where EXFOR's column is a placeholder.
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
#: is taken and half their spread added as a per-point systematic
POINTER_AVERAGE: dict[str, str] = {
    "14269002": ("Shane et al., NIM A 614, 468 (2010), natC: two samples (25.42 mm and 12.71 mm) in one run, ERR-S "
                 "counting only; pointer 2 (thinner) is +0.4 % on average (up to 2.4 %, 6 of 42 rows > 1 %, max "
                 "2.9 sigma): a sample-dependent systematic. Weighted mean of the two, half their difference as a "
                 "per-point systematic"),
}

#: sigma_tot normalisation: one scale term per physical sample (its areal density), the stated normalisation, else
#: DEFAULT_NORM; no facility- or entry-wide scale term. A sample is the subentry, except that subentries of
#: one entry and target with the same single stated areal density are one sample measured in several runs (e.g. the
#: RPI 2019 natZr samples at the 100 m and 250 m flight paths, 14576008 / 14576009 and 14576010 / 14576011).
#: integral_curate.norm_group. proton_reaction keeps the entry as its normalisation group
SAMPLE_GROUP_RULE = ("one normalisation term per physical sample: the subentry, or the subentries of one entry and "
                     "target with the same stated areal density (one sample measured in several runs) and the same "
                     "stated normalisation uncertainty")
#: angular records (nn_corpora.norm_groups): subentry -> (normalisation group, reason), overriding the default rule
#: (one group per subentry; the subentries of one entry with one reference and one observable kind share one) either
#: way: a subentry named here joins the named group, alone if no other subentry names it
ANGULAR_NORM_GROUP: dict[str, tuple[str, str]] = {}

#: subentry -> (EXFOR column, value kept, reason): rows of a data set selected by a column (review bug 5)
ROW_SELECT: dict[str, tuple[str, float, str]] = {
    **{s: ("MISC", 0.0, "Renberg et al. (O0213): one run, two Cu-absorber energy-loss cuts (MISC, g/cm2) at each "
                        "energy, not two samples; the 0-absorber value is kept (paper NPA 183, 81 not accessible "
                        "here; flagged)") for s in ("O0213009", "O0213010")},
}

#: subentry -> (fraction, reason): an uncertainty added in quadrature to every point (review bug 9)
ADDED_ERRORS: dict[str, tuple[float, str]] = {
    "E2616005": (float(np.hypot(0.10, 0.05)), "E2616001 ERR-ANALYS: acceptance of the ZeroDegree spectrometer "
                                              "(<10 %) and charge-state distribution (<5 %), not in ERR-SYS"),
}

# open question 4: sets resting on a reader (digitisation) error alone are dropped (21096003; integral_curate._per_point)

# -- Pruitt et al., PRC 102, 034601 (2020): water samples, run configurations ------------------------------------------
#: water term citation: they subtracted literature hydrogen (Clement 1972, Abfalterer 2001); their
#: D - H difference is 2-3 % off Abfalterer's (p. 6, Fig. 8), attributed to ~1 % normalisation errors in H, D, O and/or
#: C. The H2O areal density 0.1107(3) mol/cm2 (0.3 %, Table I, literature density at 25 C) is inside the 1 % entry term
WATER_TERM_SOURCE = ("Pruitt et al. 2020, p. 6 and Fig. 8 (D - H 2-3 % off Abfalterer; literature H subtracted); size "
                     "5.6 % from the overlapping-range offset of 14661010 against the accepted 16O members")
#: the Pruitt water samples carry, beside their sample normalisation (1 %, AUTHOR_NORM), a 5 % water-sample term
#: (group "14661/water", shared by the 16O and 18O water results). Observed: 14661010 against the accepted 16O members
#: over common energies is 0.9524 vs Finlay, members mean 1.0091: a -5.6 % offset
WATER_TERM = 0.05

#: subentry -> run configuration (Pruitt p. 5): Sn and O samples in one configuration (flight path 2554 cm, dead
#: time 228.1 ns), Ni and Rh in another (2709 cm, 159.7 ns); C and Pb not stated. Metadata for B2 correlations
_SN_O = {"group": "14661/sn_o", "flight_path_cm": 2554, "dead_time_ns": 228.1,
         "source": "Pruitt et al. 2020, p. 5: the Sn and O run configuration, flight path 25.54 m, mean dead time "
                   "228.1 ns, dead-time correction about 40 % at small time of flight (high energies)"}
_NI_RH = {"group": "14661/ni_rh", "flight_path_cm": 2709, "dead_time_ns": 159.7,
          "source": "Pruitt et al. 2020, p. 5: the Ni and Rh run configuration, flight path 27.09 m, mean dead time "
                    "159.7 ns, dead-time correction about 20 % at small time of flight (high energies)"}
RUN_CONFIGURATION: dict[str, dict] = {
    **{s: _SN_O for s in ("14661002", "14661003", "14661004", "14661009", "14661010", "14661011", "14661012",
                          "14661013")},
    **{s: _NI_RH for s in ("14661005", "14661006", "14661007", "14661008")},
    # C and Pb: the paper does not state their configuration; a best guess from the EXFOR energy grid
    **{s: {**_NI_RH, "inferred": True,
           "source": ("best guess, not stated in the paper: the Ni and Rh run configuration, inferred from the EXFOR "
                      "energy grid (first energy 2.50475 MeV, resolution 0.0081 MeV, as the Ni and Rh sets; the Sn and "
                      "O sets start at 3.00567 MeV with 0.0113 MeV). " + _NI_RH["source"])}
       for s in ("14661014", "14661015")},
}

# -- Horen 1979 206Pb sigma_tot ----------------------------------------------------
#: Horen, Harvey & Hill, PRC 20, 478 (1979) (EXFOR 10896002, ORELA, 0.38-9.4 MeV): the paper analyses and plots only
#: 85-605 keV; EXFOR's table to 9.4 MeV was received from D. Wiarda in 1999 (STATUS), with no stated upper limit or
#: caveat (BIB: U filter against the gamma flash; compensation sample above 70 keV). Overlapping-range comparison
#: (Horen averaged over +-2 % at each point of Hicks 13852008, Day 12191006, Foster
#: 10047091, Carlson 11497030; median per factor-1.15 bin): a steady -8 % offset from 0.6 to 3.25 MeV against all four
#: (median -0.078 over 123 points; -6.5 to -9.3 % per bin), then a progressive departure: -10 % at 3.3-3.7, -11 % at
#: 3.7-4.3, -13 % at 4.3-5, -19 % at 5.7-6.5, -28 to -30 % at 7.5-10 MeV. Departure energy: the first bin more than 2 %
#: below the steady offset, 3.25 MeV. rule (drop unless unique coverage, else trim or add a systematic): above
#: 3.25 MeV Foster (to 15 MeV) and Carlson (to 7.5 MeV) cover 206Pb, so Horen is not used there (coverage-checked,
#: DEFAULT_USE_E_RANGE, COVERAGE_CHECKED_TRIMS); below, the steady -8 % offset is a normalisation-like difference: a
#: second scale term of HOREN_OFFSET (0.08) is added to the set's default 5 % (NORM_COMPONENTS). The paper's own range
#: (< 0.6 MeV) is below the 206Pb E_low (0.754 MeV) and has no other 206Pb set to compare with but Hicks' 4 points at
#: 0.40-0.55 MeV (+5 % to -40 % pointwise in the resonances)
HOREN_206PB_MAX_MEV = 3.25
HOREN_OFFSET = 0.08
_HOREN_WHY = ("Horen et al. 1979 206Pb (paper range 85-605 keV; EXFOR data to 9.4 MeV from D. Wiarda 1999, no stated "
              "limit): a steady -8 % offset against Hicks / Day / Foster / Carlson at 0.6-3.25 MeV, then a progressive "
              "departure to -30 % at 9 MeV (Horen averaged over +-2 % at each point of the other sets, median per "
              "factor-1.15 bin)")

#: subentry -> normalisation contributions carried beside the sample's own (payload["normalization_components"]);
#: systematic_normalization_error is the quadrature sum
NORM_COMPONENTS: dict[str, list[tuple[str, float, str]]] = {
    **{sub: [("14661/water", WATER_TERM, "water-sample (H2O - H subtraction) term 5 %, shared by the 16O "
                                         "and 18O water results; " + WATER_TERM_SOURCE.replace("size 5.6 %", "observed")
                                         + " (-5.6 %)")]
       for sub in ("14661010", "14661009")},
    "10896002": [("10896002/offset", HOREN_OFFSET, "observed -8 % offset against the other 206Pb sets at 0.6-3.25 MeV "
                                                   "(median -0.078 over 123 points): " + _HOREN_WHY)],
}

# -- high-energy drift of sigma_tot: one linear mode per detector setup -------------------------------------------------
#: Pruitt et al., PRC 102, 034601 (2020), p. 6, on their natural samples against Finlay 1993 and Abfalterer 2001: "in
#: excellent agreement with these previous results from 3-100 MeV and show slight deviation above 100 MeV (a relative
#: difference of up to 5% at 300 MeV), suggesting a small systematic error at high energies in one or both approaches
#: when the instantaneous neutron flux is highest". The corpus overlaps (median local ratio over common energies,
#: relative to the 5-50 MeV level): natC vs Abfalterer 13753007 0.972 / 0.945 / 0.897 / 0.905, natSn vs Finlay
#: 13569014 0.973 / 0.942 / 0.911 / 0.891, natPb vs 13753028 0.968 / 0.945 / 0.918 / 0.908, natNi vs 13753021 0.984 /
#: 0.955 / 0.938 / 0.921 in 100-150 / 150-200 / 200-250 / 250-300 MeV: Pruitt below the earlier sets by
#: DRIFT_OVERLAP. Which setup drifts is not known, so every sigma_tot setup gets the same mode: the drift is a general
#: effect of transmission measurements at high instantaneous flux, not only where sets overlap.
#:
#: The mode: y_true = y (1 + c_g b(E)), b(E) = (E - E0) / (E_ref - E0) above E0, 0 below (linear: the overlap
#: deficits grow linearly in E above ~50 MeV), so b = 1 at E_ref; one coefficient c_g per detector setup / run
#: configuration g, shared by every target measured in it; c_g ~ N(0, a^2), independent between setups, a calibration
#: marginalises the c_g analytically. The amplitude a has a fixed half-normal prior of scale DRIFT_PRIOR_SCALE, the
#: least-squares a of the overlap table: two independent coefficients differ by sqrt(2) a b(E) (rms), so
#: a = sum(d b) / sum(b^2) / sqrt(2) over the bin midpoints d (2, 4.5, 7.5, 8.5 %) at the bin centres (125, 175, 225,
#: 275 MeV; b = 0.3, 0.5, 0.7, 0.9): 0.1575 / 1.64 / sqrt(2) = 6.8 %
DRIFT_E0 = 50.0
DRIFT_E_REF = 300.0
#: (E_lo, E_hi, deficit_lo, deficit_hi): Pruitt 2020 below Finlay 1993 / Abfalterer 2001, the corpus overlaps above
DRIFT_OVERLAP = ((100.0, 150.0, 0.01, 0.03), (150.0, 200.0, 0.04, 0.05), (200.0, 250.0, 0.06, 0.09),
                 (250.0, 300.0, 0.07, 0.10))


def drift_profile(E) -> np.ndarray:
    """b(E): 0 at and below DRIFT_E0, linear above it, 1 at DRIFT_E_REF."""
    return np.clip((np.asarray(E, dtype=float) - DRIFT_E0) / (DRIFT_E_REF - DRIFT_E0), 0.0, None)


def _drift_prior_scale() -> float:
    E = np.array([(lo + hi) / 2 for lo, hi, _, _ in DRIFT_OVERLAP])
    d = np.array([(a + b) / 2 for _, _, a, b in DRIFT_OVERLAP])
    b = drift_profile(E)
    return float(np.sum(d * b) / np.sum(b * b) / np.sqrt(2.0))


DRIFT_PRIOR_SCALE = round(_drift_prior_scale(), 4)
DRIFT_SOURCE = ("Pruitt et al. 2020, p. 6: natural-sample results 'show slight deviation above 100 MeV (a relative "
                "difference of up to 5% at 300 MeV), suggesting a small systematic error at high energies in one or "
                "both approaches when the instantaneous neutron flux is highest'; corpus overlaps of Pruitt 2020 with "
                "Finlay 1993 / Abfalterer 2001 (natC, natNi, natSn, natPb): 1-3 / 4-5 / 6-9 / 7-10 % in 100-150 / "
                "150-200 / 200-250 / 250-300 MeV")
#: entry -> (drift group, evidence): the detector setup of an entry where it is stated. Pruitt's run configurations
#: are RUN_CONFIGURATION's; every other entry is one setup (group "<entry>/drift")
DRIFT_SETUP: dict[str, tuple[str, str]] = {
    "13569": ("13569/drift", "Finlay et al. 1993 (EXFOR 13569001): WNR at LAMPF, 38.14 m flight path, one 1.27 cm "
                             "BC404 detector"),
    "13753": ("13753/drift", "Abfalterer et al. 2001 (EXFOR 13753001): LANSCE/WNR, two thick BC404 slabs at 37.70 m "
                             "and 39.61 m: a setup of its own, not Finlay's"),
}

# -- H. per-set low-energy systematics (averaging REPORT, set-to-set disagreements) ------------------------------------
#: subentry -> (E_max MeV, fraction, reason): a set-specific systematic below E_max, a zero-mean shape component
#: (kind "shape", form "step below E_max"), so B2 can let the two sets disagree there without moving the rest
LOW_E_SET_SYSTEMATIC: dict[str, tuple[float, float, str]] = {
    "13732002": (1.5, 0.10, "Harvey 1999 (ORELA, 208Pb) is ~10 % above Carlton 13735002 at 0.6-1.1 MeV (5 %-of-E "
                            "averages): different detectors (NE110 vs 6Li glass), similar thickness (0.169 vs 0.186 "
                            "atoms/b): a detector / background systematic, not self-shielding"),
    "10721002": (2.5, 0.08, "Johnson 1973 (ORNL, Ca) is 6-11 % above Perey / Schwartz at 0.6-2.5 MeV (5 %-of-E averages); "
                            "cause not identified"),
}

# -- F. resonance-region self-shielding ---------------------------------------------------------------------------------
#: a transmission sample of optical depth tau = n sigma_bar (n atoms/b) measures sigma_eff = -ln<T>/n below <sigma>
#: where sigma fluctuates within the resolution (Jensen: -ln<exp(-n sigma)> <= n <sigma>): the data are biased low by
#: delta(E) = tau(E) s(E), s the bias per unit optical depth. The 5 %-of-E fluctuation does not predict s: the
#: shielding comes from structure inside the resolution, which differs by target. s is taken per class from thin/thick
#: pairs of one experiment (anchored on their 8-20 MeV ratio) and cross-experiment pairs, in bins 0.2-0.41 / 0.41-0.81
#: / 0.81-1.63 / 1.63-3.26 / 3.26-6.51 MeV:
#: - class A (strong structure within the resolution): RPI 2019 natTi (14576004/006 at 100 m, 005/007 at 250 m: s
#:   0.020-0.027 below 1.63 MeV, 0.009-0.013 at 1.63-3.26), ORELA natCa / natFe / natNi against Perey (Larson 80 m /
#:   Perey 47 m: Ca 0.037 +- 0.006 at 1.63-3.26 and 0.011 +- 0.006 at 3.26-6.51 MeV; Fe 0.018 / 0.006; Ni 0.015 /
#:   0.002), and the Perey natNi and natCr pairs (10342002/003, 10342004/005; preliminary data, used here only as
#:   evidence: Ni 0.028-0.034 below 1.63 MeV, 0.017 at 1.63-3.26; Cr 0.023-0.043, 0.020). Pair values are chord
#:   slopes of a concave bias and so biased low: the class keeps the envelope 0.04 / 0.024 / 0, with Ca 0.04 / 0.04 /
#:   0.01;
#: - class B: RPI 2019 natZr (14576008/010, 009/011: 0.009-0.013 at 0.81-1.63 MeV, 0.008-0.009 at 1.63-3.26):
#:   0.02 / 0.01 / 0;
#: - class C: natC (RPI 2012 14349005/006/007: below 0.005 from 0.8 MeV), 181Ta and 59Co (RPI, ORELA: no positive
#:   shielding), natSi (ORELA / Harvey vs Perey: 0.002-0.019): 0.01 / 0.005 / 0.
#: Class A is signed: the data are biased low, so the mode's prior mean is +tau s / 2 (the unshielded cross section
#: lies above the data by that fraction) with 1 sigma tau s / 2; classes B and C are zero-mean with 1 sigma tau s.
#: Two components per record (integral_curate.self_shielding): one shared mode per class (group
#: "self_shielding/class_<k>", profile tau(E) s_k(E), one coefficient for every record of the class) and, where the
#: thickness is not stated (tau = ln 2, the median of the stated tau is 0.72), a per-set tau mode (group
#: "<subentry>/self_shielding_tau") that widens the record's self-shielding term by SELF_SHIELDING_TAU_WIDEN. Each
#: profile value is capped at SELF_SHIELDING_CAP
SELF_SHIELDING_EDGES: tuple[float, ...] = (1.63, 3.26, 6.5)  # upper edges (MeV) of the s(E) steps; s = 0 above
SELF_SHIELDING_CLASS_S: dict[str, tuple[float, ...]] = {"A": (0.04, 0.024, 0.0), "B": (0.02, 0.01, 0.0),
                                                        "C": (0.01, 0.005, 0.0)}
#: Z -> s steps of an element whose own pairs exceed its class's envelope (natCa: 0.037 +- 0.006 at 1.63-3.26 MeV and
#: 0.011 +- 0.006 at 3.26-6.51 MeV, Larson / Perey)
SELF_SHIELDING_ELEMENT_S: dict[int, tuple[float, ...]] = {20: (0.04, 0.04, 0.01)}
#: classes with a non-zero prior mean (signed: the data are biased low)
SELF_SHIELDING_SIGNED = ("A",)
#: Z -> (class, source): every isotope and natural sample of the element, unless self_shielding_isotope_class or
#: SELF_SHIELDING_NATURAL_CLASS names it. "measured": a pair of the element; "inferred": by analogy
SELF_SHIELDING_ELEMENT_CLASS: dict[int, tuple[str, str]] = {
    6: ("C", "measured: natC (RPI 2012 pairs)"),
    8: ("C", "inferred: light target, little structure within the resolution (as C and Si)"),
    10: ("C", "inferred: light target (as C, O, Si, Mg)"),
    12: ("C", "inferred: light target (as C, O, Si)"),
    14: ("C", "measured: natSi (ORELA, Harvey vs Perey)"),
    16: ("C", "inferred: light target (as C, O, Si, Mg)"),
    18: ("C", "inferred: light target (as C, O, Si, Mg)"),
    20: ("A", "measured: natCa (Larson / Perey), steps 0.04 / 0.04 / 0.01"),
    22: ("A", "measured: natTi (RPI 2019)"),
    24: ("A", "measured: natCr (Perey pair)"),
    26: ("A", "measured: natFe (Larson / Perey)"),
    27: ("C", "measured: 59Co (ORELA): no positive shielding"),
    28: ("A", "measured: natNi (Perey pair; Larson / Perey)"),
    30: ("A", "measured: 68Zn (ORELA)"),
    38: ("B", "inferred: the Sr isotopes other than 88Sr are not closed-shell (as natZr, Mo)"),
    40: ("B", "measured: natZr (RPI 2019); the Zr isotopes other than 90Zr as natZr"),
    42: ("B", "inferred: as natZr"),
    50: ("B", "inferred: as natZr"),
    56: ("B", "inferred: the Ba isotopes other than 138Ba are not closed-shell (as natZr, Mo, Sn)"),
    62: ("C", "inferred: dense resonances (as Ta, Hf); 144Sm (N = 82) is class A"),
    72: ("C", "inferred: dense resonances (as Ta)"),
    73: ("C", "measured: 181Ta (RPI 2019): no positive shielding"),
    82: ("A", "measured: 207Pb (ORELA); the Pb isotopes and natPb as 207Pb"),
    90: ("C", "inferred: dense resonances (as Ta, Hf, Sm)"),
    92: ("C", "inferred: dense resonances (as Ta, Hf, Sm)"),
}
#: closed neutron shells: an isotope with one of these N is class A whatever its element's class (strong structure
#: within the resolution, as 208Pb): 88Sr, 90Zr, 92Mo (N = 50), 138Ba, 144Sm (N = 82)
SELF_SHIELDING_CLOSED_SHELL_N = (50, 82, 126)


def self_shielding_isotope_class(A: int, Z: int) -> tuple[str, str] | None:
    """(class, source) of an isotope whose class is not its element's (``SELF_SHIELDING_CLOSED_SHELL_N``), else None."""
    N = A - Z
    if N in SELF_SHIELDING_CLOSED_SHELL_N:
        return "A", f"inferred: N = {N} closed shell, strong structure within the resolution (as 208Pb)"
    return None


#: Z -> (class, source): natural elements with an isotope of another class that take one class, not the abundance
#: mixture (the other natural elements with mixed classes are the mixture: natSr, natBa)
SELF_SHIELDING_NATURAL_CLASS: dict[int, tuple[str, str]] = {
    40: ("B", "measured: natZr (RPI 2019)"),
    42: ("B", "inferred: natMo as natZr"),
}
SELF_SHIELDING_DEFAULT_TAU = float(np.log(2.0))
#: the self-shielding term of a record without a stated thickness is this factor wider (the stated tau scatter about
#: ln 2): sqrt(SELF_SHIELDING_TAU_WIDEN^2 - 1) times the class term, as a per-set tau mode
SELF_SHIELDING_TAU_WIDEN = 1.6
SELF_SHIELDING_CAP = 0.30
SELF_SHIELDING_SOURCE = ("class s(E) from thin/thick sample pairs: RPI 2019 natTi and natZr (14576), ORELA natCa / natFe "
                         "/ natNi against Perey, the Perey natNi and natCr pairs (10342), RPI 2012 natC (14349), ORELA "
                         "natSi, 59Co, 207Pb and 68Zn, RPI 2019 181Ta; decisions section F")
#: prefer thin samples in training (rule: stated thickness, used siblings only, energy overlap): a set is
#: "thicker" when its STATED areal density exceeds that of a used, overlapping sibling by more than
#: THIN_PREFERRED_MIN_RATIO, and the extra shielding at 1 MeV, (n - n_thin) x sigma(thin sibling, overlap) x
#: THIN_PREFERRED_S_1MEV, exceeds THIN_PREFERRED_MIN_EXCESS (1 %): sigma only sizes the effect of the stated thickness
#: difference. Such a set is not used by default below THIN_PREFERRED_MAX_MEV
THIN_PREFERRED_MIN_EXCESS = 0.01
THIN_PREFERRED_MIN_RATIO = 1.10
THIN_PREFERRED_S_1MEV = 0.04
THIN_PREFERRED_MAX_MEV = 3.26
#: thickness read by hand where the SAMPLE text misleads the parser (subentry -> sample_thickness block)
THICKNESS_OVERRIDE: dict[str, dict] = {
    # Pruitt et al. 2020 (14661), Table I: areal density rho_A of nuclei in mol/cm2, times N_A 1e-24 = 0.60221 for
    # atoms/b. Water samples (H2O, D2O, H2-18O): rho_A of molecules, one O atom per molecule, so the O thickness of the
    # subtracted 16O / 18O sets (the H term is smooth: the shielding of the water transmission is the O structure's)
    **{s: {"atoms_per_b": round(0.60221 * rho, 5), "all_atoms_per_b": [round(0.60221 * rho, 5)],
           "source": f"Pruitt et al. 2020, Table I: {what}, rho_A = {rho:g} mol/cm2 = {0.60221 * rho:.4g} atoms/b"}
       for s, what, rho in (("14661002", "natSn", 0.08414), ("14661003", "124Sn", 0.08399),
                            ("14661004", "112Sn", 0.08332), ("14661005", "103Rh", 0.02426),
                            ("14661006", "64Ni", 0.1192), ("14661007", "58Ni", 0.1197), ("14661008", "natNi", 0.1192),
                            ("14661009", "H2-18O (molecules: the 18O atoms)", 0.1107),
                            ("14661010", "H2O (molecules: the O atoms)", 0.1107), ("14661011", "D2O (molecules)", 0.1107),
                            ("14661012", "H2O (molecules)", 0.1107), ("14661013", "H2-18O (molecules)", 0.1107),
                            ("14661015", "natPb", 0.05508))},
    # natC: EXFOR SAMPLE names both samples (13.66 and 27.29 mm) and not which points come from which: both values, the
    # larger used for the shielding estimate (as for any set with several samples, sample_thickness)
    "14661014": {"atoms_per_b": round(0.60221 * 0.3835, 5),
                 "all_atoms_per_b": [round(0.60221 * 0.1921, 5), round(0.60221 * 0.3835, 5)],
                 "source": "Pruitt et al. 2020, Table I: natC 13.66 mm, rho_A = 0.1921 mol/cm2, and 27.29 mm, 0.3835 "
                           "mol/cm2 (0.1157 and 0.2309 atoms/b); EXFOR does not say which points come from which "
                           "sample: the larger used"},
    "20302008": {"atoms_per_b": round(1.0 / 9.984, 5), "all_atoms_per_b": [round(1.0 / 9.984, 5)],
                 "source": "EXFOR SAMPLE '9.984 atoms/barn, ... 1.18 cm in thick, reactor grade' (graphite): 1.18 cm "
                           "x ~1.7 g/cm3 is ~0.10 atoms/b, so 9.984 is the inverse thickness in b/atom (inference)"},
    # review: the SAMPLE values are b/atom (same misreading as 20302008): C 4.91 and 3.20 b/atom -> 0.204 and
    # 0.3125 atoms/b (2.54 cm diameter graphite cylinders; CH2 19.23 / 12.83 and CH 8.10 / 6.50 are b/atom too)
    "12715003": {
        "atoms_per_b": round(1 / 3.20, 4), "all_atoms_per_b": [round(1 / 4.91, 4), round(1 / 3.20, 4)],
        "source": "EXFOR 12715001 SAMPLE 'C 4.91 AND 3.20 ATOMS/B' read as inverse thicknesses (b/atom; as 20302008): "
                  "0.204 and 0.3125 atoms/b, the larger used"},
    # Horen's effective thickness is stated in EXFOR METHOD (not SAMPLE), so the self-shielding term used
    # tau = ln 2
    "10896002": {
        "atoms_per_b": 0.0989, "all_atoms_per_b": [0.0989],
        "source": "EXFOR 10896002 METHOD: 'Effective purity of sample is >99.5% 206Pb, effective thickness is "
                  "0.0989-atoms/barn' (compensated 206Pb sample above 70 keV; below, 0.0257 atoms/b per the paper p. 479)"},
    # Rapp et al. 2019 (RPI) natZr: EXFOR SAMPLE gives mass and diameter, not the areal density: n = m N_A / (M pi r^2),
    # M(Zr) = 91.224 g/mol; the same two samples at the 100 m (008, 010) and 250 m (009, 011) flight paths
    **{s: {"atoms_per_b": 0.2581, "all_atoms_per_b": [0.2581],
           "source": "EXFOR SAMPLE: natural Zr cylinder, (1783.4+-0.1) g, diameter (76.21+-0.01) mm: n = m N_A / "
                     "(M pi r^2) = 0.2581 atoms/b"} for s in ("14576008", "14576009")},
    **{s: {"atoms_per_b": 0.4296, "all_atoms_per_b": [0.4296],
           "source": "EXFOR SAMPLE: natural Zr cylinder, (2967.2+-0.1) g, diameter (76.19+-0.01) mm: n = m N_A / "
                     "(M pi r^2) = 0.4296 atoms/b"} for s in ("14576010", "14576011")},
}
#: Poenitz & Whalen (12853001 CORRECTION): 'corrected for dead-time, background and resonance self-shielding': no
#: extra self-shielding mode, no thin-sample preference, flag kept (as other author corrections)
AUTHOR_SELF_SHIELDING_CORRECTED: dict[str, str] = {
    "12853": "EXFOR 12853001 CORRECTION: 'THE DATA WERE CORRECTED FOR DEAD-TIME, BACKGROUND AND RESONANCE "
             "SELF-SHIELDING' (Poenitz & Whalen)"}

# ---------------------------------------------------------------------------
# Energies: the floor, the window write cut (windows: spec/windows.csv) and default-use ranges
# ---------------------------------------------------------------------------

#: no point below this energy (MeV) for any target: thermal / cold / solid-state data (Bragg edges, chemical binding)
#: are not optical-model observables. 10 keV
E_FLOOR_MEV = 1.0e-2
#: D0 (RIPL-3) and the top of the evaluated resolved-resonance range (ENDF/B-VIII.1 MF2), by target:
#: external/resonance_limits.csv (scripts/make_resonance_limits.py); D0 normalises the level spacing D(E) of the
#: sigma_tot averages (averaging.d0_table). The per-system windows are in spec/windows.csv (nn_corpora.windows)
RESONANCE_TABLE = "external/resonance_limits.csv"
#: above this energy (MeV) sigma_tot is "smooth" for the self-shielding estimate (regions.smooth_min_MeV), per corpus
#: (light: structure persists to ~10 MeV; heavy: ~3 MeV)
SMOOTH_MIN_DEFAULT = {"elm": 3.0, "elm_light": 10.0}
#: True: the integral points of a window starting at the floor are written from its write cut (nn_corpora.windows:
#: write_from_MeV, else one factor-2 bin below the window's edge) and a window's band above the floor is not written.
#: False: every point written from the floor, default-use limits unchanged; only for the scratch build that refreshes
#: the window table (a refresh cannot look below what is written): scripts/build.py --no-window-write-cut. Never
#: commit data built with it off
WINDOW_WRITE_CUT = True

#: Cierjacks 1980 (KfK) C / O (newly readable): within +-0.7 % (C) and
#: +1.5-2.3 % (O) of Finlay / Abfalterer / Pruitt to 18 MeV, then a progressive departure (C +2 % at 20-24, +3.5 % at
#: 26-30, +4.7 % at 31-32 MeV, the last point +12 %; O -1 % to -3 % above 22 MeV, opposite sign): not only an edge
#: artefact; default use to 18 MeV (review: C already +1-1.6 % at 18-20 MeV)
CIERJACKS_MAX_MEV = 18.0
#: Weigmann 1976 natMg: 10791002 and 10791010 are not independent (identical y at every point below
#: 0.1 MeV, 38-74 % at 0.1-2 MeV, run scatter ~1 sigma). 10791002 kept: its error budget is documented (ERR-S
#: statistical, 3 % systematic correlated over the whole range, NE-110 detector, dead-time and background corrections,
#: approved by Larson); 10791010 (J. Harvey's CD) gives only an 'absolute uncertainty' (default 5 % normalisation).
#: 10791010 used only where 10791002 has no points (its energies above 10791002's last point)
WEIGMANN_MG_002_MAX_MEV = 39.807
#: subentry -> ((E_min, E_max) MeV with None open, reason): points outside the range are written but not used by
#: default (selection.default_use_e_range_MeV); a point-range selection, applied by the reader
DEFAULT_USE_E_RANGE: dict[str, tuple[tuple[float | None, float | None], str]] = {
    "14349007": ((0.8, None), "Rapp et al. 2012 (RPI) thick sample: biased low below about 0.8 MeV (thick-sample "
                              "bias in the resonance region); not used there by default"),
    # 10896002 (Horen et al., ORELA 206Pb): EXFOR METHOD 'Below energy of 70 keV, no compensation sample is used', so
    # below 70 keV the sample is the 88.38 % 206Pb cylinder, not the > 99.5 % effective composition; above
    # HOREN_206PB_MAX_MEV it departs from the other 206Pb sets
    "10896002": ((0.07, HOREN_206PB_MAX_MEV), (
        "Horen et al. 206Pb, EXFOR METHOD: no compensation sample below 70 keV (88.38 % 206Pb there, not the > 99.5 % "
        "effective composition above it): not used below 0.07 MeV by default"
        + f"; not used above {HOREN_206PB_MAX_MEV:g} MeV: " + _HOREN_WHY)),
    **{s: ((None, CIERJACKS_MAX_MEV), (
        f"Cierjacks 1980 (KfK) departs from Finlay / Abfalterer / Pruitt above ~20 MeV (C +2 to +5 %, O -1 to -3 %, "
        f"opposite signs; the 32 MeV edge point +12 %): default use <= {CIERJACKS_MAX_MEV:g} MeV"))
       for s in ("20742002", "20742003")},
    "10791010": ((WEIGMANN_MG_002_MAX_MEV + 1e-6, None), (
        "Weigmann 1976 natMg: not independent of 10791002 (identical y below 0.1 MeV, 38-74 % identical at 0.1-2 MeV); "
        "10791002 kept (documented error budget); 10791010 used only above 10791002's range")),
}

#: a trim (thin-preferred rule, Cierjacks above 20 MeV, Horen above
#: 3.25 MeV) removes a set's energies only where another default-use set of the same sector and target has a point in
#: every factor-COVERAGE_BIN_RATIO bin; where it gives unique coverage the set is kept there with a systematic
#: (self-shielding component; drift step for Cierjacks). Duplicates (22027002) are dropped outright
COVERAGE_BIN_RATIO = 1.25
#: subentry -> (E cut MeV, shape-systematic fraction if kept above the cut, reason)
COVERAGE_CHECKED_TRIMS: dict[str, tuple[float, float, str]] = {
    "20742002": (CIERJACKS_MAX_MEV, 0.05, "Cierjacks 1980 C: +2 to +4.7 % vs Finlay / Abfalterer / Pruitt at 20-32 MeV"),
    "20742003": (CIERJACKS_MAX_MEV, 0.03, "Cierjacks 1980 O: -1 to -3 % vs Finlay at 22-32 MeV"),
    "10896002": (HOREN_206PB_MAX_MEV, 0.10, _HOREN_WHY),
}

# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------


def corpus_of(target: tuple[int, int]) -> str:
    """ELM (Z >= 20) or ELM-light (Z <= 18): 40Ca in ELM, 40Ar in ELM-light, as the existing corpora."""
    return "elm" if target[1] >= 20 else "elm_light"


def query_targets() -> dict[tuple[int, int], str]:
    """{(A, Z): role} for the forward queries: every ELM candidate and ELM-light isotope (an ELM candidate outside the
    domain too, to record it) and the natural element of each."""
    out: dict[tuple[int, int], str] = {}
    inside = set(spec.elm_targets())
    for t in spec.ELM_CANDIDATE_TARGETS:
        out[t] = "elm" if t in inside else "excluded: outside the ELM domain (a rotor, nn_corpora.rotor)"
    for t in spec.ELM_LIGHT_TARGETS:
        out[t] = "elm_light"
    for (_, Z) in list(out):
        out.setdefault((0, Z), "natural")
    return out


#: targets queried only to be listed (role "excluded..." in query_targets), not written
def excluded_target(target: tuple[int, int]) -> str | None:
    role = query_targets().get(tuple(target), "")
    return role if role.startswith("excluded") else None


def same_element_targets(target: tuple[int, int]) -> set[tuple[int, int]]:
    """The isotope's file and the natural element's file: the evaluation sets cover both (natural C holds most of the
    12C evaluation set: Abfalterer, Finlay, Pruitt measured natural carbon)."""
    return {tuple(target), (0, target[1])}


#: Z -> ([[A, atom fraction],...], source): natural compositions periodictable 2.1.0 does not tabulate (it gives none
#: for U). CIAAW representative isotopic composition of uranium (atom fractions), transcribed by hand: to be checked
#: against the CIAAW table before use beyond the >= 90 % test it serves here
NATURAL_ABUNDANCE_SUPPLEMENT: dict[int, tuple[list, str]] = {
    92: ([[234, 0.000054], [235, 0.007204], [238, 0.992742]],
         "CIAAW representative isotopic composition of U (atom fractions 234: 0.000054, 235: 0.007204, 238: 0.992742; "
         "transcribed by hand; periodictable 2.1.0 has none)"),
}
#: an isotopic sample is modelled as that isotope at or above this enrichment; below it as a mixture
ISOTOPIC_MIN = 0.90

#: composition.weights for the calibration (library default min_fraction = 0, partial listings
#: raise): isotopes below 1 % (atom fraction) of the sample left out, the rest scaled to 1 and the amount left out
#: recorded (e.g. 64Ni 0.93 % of natNi, 112Sn 0.97 % of natSn, 33S 0.75 % of natS, 42Ca 0.65 % of natCa); a
#: calibration fills a partial listing's remainder with the unlisted isotopes in natural proportions
#: (remainder="natural", recorded in composition.Weights.filled)
CALIBRATION_MIN_FRACTION = 0.01

# -- composition read by hand -------------------------------------------------------------------------------------------
#: enrichments from the entries' own text where SAMPLE has none (review default a): subentry or entry ->
#: (lower bound on the coded isotope's fraction, source)
ENRICHMENT: dict[str, tuple[float, str]] = {
    "O0081": (0.90, "EXFOR O0081001: 'All the targets were isotopically enriched to at least 90%' (Menet et al., "
                    "PRC 4, 1114 (1971))"),
    "O0743": (0.90, "EXFOR O0743001: 'All Targets were Enriched To at Least 90%'"),
    "C1217": (0.90, "EXFOR C1217001: 'Data corrected for samples impurities' (Ingemarsson-type correction to the pure "
                    "isotope; enrichment itself not stated): read as isotopic"),
}

#: paper enrichments (papers in the local, git-ignored nucleon_nucleus_data/papers collection,
#: read with pdftotext; the sample analyses quoted)
_GUENTHER = ("P. Guenther, A. Smith, J. Whalen, PRC 12, 1797 (1975), p. 1797: 'fabricated out of isotopically "
             "separated material enriched to greater than 95 at.%. The mass assay is given in Table I' and 'cross "
             "sections are reported as barns per atom of the respective samples assuming 100% isotopic enrichment'; "
             "Table I (p. 1798), at.% of 90/91/92/94/96Zr: ")
#: the ORELA 208Pb sets without a stated composition are ORNL isotope-program samples: assumed
#: >= 99 % 208Pb, used, flagged, with a composition systematic for <= 1 % of other Pb isotopes. Size from the corpus:
#: median local ratio natPb / 208Pb of the dense sets (checkpoint-b data) is 1.002, 0.998, 1.000, 0.996, 0.980 in 1-3,
#: 3-10, 30-100, 100-300 MeV (16-84 % of pairs within 0.92-1.03); natPb is 47.6 % other isotopes, so they
#: differ from 208Pb by (r - 1) / 0.476 <= 1 % (median, below 100 MeV; <= 7 % for the 84th percentile), and 1 % of
#: them shifts sigma_tot by <= 0.07 %: 0.1 % taken, added in quadrature to the normalisation
_ORELA_208 = ("ORNL isotope-program 208Pb sample, enrichment not stated: assumed >= 99 % 208Pb; "
              "composition systematic 0.1 % in the normalisation")
#: Finlay 13569012 90Zr in use (the only isotopic 90Zr sigma_tot above 10 MeV), not core.
#: Normalisation: the authors' 3 % for renormalised cases (AUTHOR_NORM, p. 241) (+) a 4 % term (COMPOSITION_NORM) for
#: the -2.5 % renormalisation to ENDF/B-VI (taken whole as 1 sigma) and the unstated enrichment of the ZrO2 sample
#: (other Zr isotopes differ from 90Zr by <= ~4 % in sigma_tot above 5 MeV (A^(2/3)); at an assumed >= 80 % 90Zr that
#: is <= ~1 %; the oxygen subtraction adds ~1-2 %): sqrt(2.5^2 + 2^2 + 1^2) ~ 3.4 %, rounded up to 4 %; total 5 %
FINLAY_90ZR_EXTRA_NORM = 0.04

#: subentry -> composition block (design 7.1), where the SAMPLE text needs reading by hand. Values are EXFOR's unless a
#: source says otherwise.
COMPOSITION_OVERRIDES: dict[str, dict] = {
    "10338003": {"kind": "compound", "note": "Zircaloy-2, EXFOR SAMPLE: 98.20 % natural Zr, 1.30 % Sn, 0.13 % Fe, "
                                             "0.09 % Cr, 0.05 % Ni; the other elements are not subtracted",
                 "element_natural": True, "other_elements": "Sn 1.30 %, Fe 0.13 %, Cr 0.09 %, Ni 0.05 % (by mass), "
                                                            "not subtracted"},
    # compositions read by hand from the entries' own text
    "10896002": {
        "kind": "isotopic", "isotopes": [[206, 82, None]], "lower_bound": 0.995,
        "note": ("Horen, Harvey & Hill (ORELA, run 8951), EXFOR METHOD: 'Composite sample used to correct for 207Pb and "
                 "208Pb in 206Pb sample. Effective purity of sample is >99.5% 206Pb' (the SAMPLE ENR codes, 88.38 % 206Pb "
                 "and a 92.4 % 207Pb compensating sample, are two samples, not one composition: they summed to 1.81). "
                 "'Below energy of 70 keV, no compensation sample is used': those points are not used by default "
                 ""),
    },
    "13569018": {
        "kind": "isotopic",
        "isotopes": [[208, 82, 1.0]],
        "note": ("Finlay et al. 208Pb: EXFOR SAMPLE gives a radiogenic R206 sample and an 'R208 + natural Pb' sample with "
                 "matched 206Pb and 207Pb thicknesses (R206: 0.10592, 0.01026; R208 + natural Pb: 0.10612, 0.01024 "
                 "atoms/b) and 208Pb 0.00357 vs 0.29552 atoms/b: the difference of the two transmissions is 208Pb alone "
                 "(0.292 atoms/b), the compensating-sample method of 10896002. Coded 82-PB-208. Not natural Pb"),
    },
    # paper enrichments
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
    # the ORELA 208Pb sets
    **{k: {"kind": "isotopic", "isotopes": [[208, 82, None]], "lower_bound": 0.99, "assumed_enrichment": True,
           "source": f"assumed ({who})", "note": _ORELA_208}
       for k, who in (("13735002", "Carlton 1991, BAPS abstract"), ("13732002", "Harvey 1999, private communication"))},
    # Rapaport et al., NPA 341, 56 (1980), p. 57: 'The scattering samples [footnote: Loaned by the Isotope
    # Division, ORNL] were all cylindrical in shape... and had an enrichment greater than 90 %'; the total cross
    # sections used the same cylindrical samples (transmission, p. 57). Lower bound 90 %: isotopic by
    **{f"108170{k:02d}": {
        "kind": "isotopic", "isotopes": [[a, 50, None]], "lower_bound": 0.90,
        "source": "paper (Rapaport et al. 1980, p. 57)",
        "note": (f"Rapaport et al., NPA 341, 56 (1980), p. 57: samples (ORNL Isotope Division) 'had an enrichment "
                 f"greater than 90 %'; {a}Sn at >= 90 %, the rest not itemised")}
       for k, a in ((2, 118), (3, 120), (4, 122), (5, 124))},
    # Green 1973 natZr 10225015/016/017: Zircaloy (grade not stated); kept. Impact (inference): ~1.1 at.%
    # Sn with sigma_Sn / sigma_Zr ~ 1.1-1.3 and ~0.4 at.% Fe / Cr / Ni at ~0.5-0.7 sigma_Zr: |bias| <~ 0.3 %
    **{s: {
        "kind": "compound", "element_natural": True,
        "note": "Zircaloy (EXFOR SAMPLE 'Zircalloy sample'; grade not stated; Zircaloy-2/4 ~98.2 % Zr, 1.2-1.7 % Sn, "
                "0.1-0.2 % Fe, 0.1 % Cr, <= 0.05 % Ni by mass); the other elements are not subtracted; estimated "
                "bias <~ 0.3 % (inference)",
        "other_elements": "Sn ~1.5 %, Fe ~0.2 %, Cr ~0.1 %, Ni <= 0.05 % (by mass, typical Zircaloy), not subtracted"}
       for s in ("10225015", "10225016", "10225017")},
    # Finlay 90Zr
    "13569012": {
        "kind": "isotopic", "isotopes": [[90, 40, None]], "lower_bound": 0.80, "assumed_enrichment": True,
        "source": "Finlay et al., PRC 47, 237 (1993): 'ZrO2 sample enriched in 90Zr', no number",
        "note": "enrichment not stated; assumed >= 80 % 90Zr; the composition uncertainty is in the normalisation "
                "(4 % in quadrature with the authors' 3 %)"},
}
#: subentry -> (fraction, reason): a composition systematic added in quadrature to the normalisation
COMPOSITION_NORM: dict[str, tuple[float, str]] = {
    **{k: (0.001, "<= 1 % other Pb isotopes: natPb / 208Pb of the dense sets is 0.98-1.00 below 300 MeV, so 1 % "
                "of other isotopes moves sigma_tot by <= 0.07 %")
       for k in ("13735002", "13732002")},
    "13569012": (FINLAY_90ZR_EXTRA_NORM, (
        "renormalised -2.5 % to ENDF/B-VI by the authors (taken as 1 sigma) and unstated 90Zr enrichment of the ZrO2 "
        "sample (other isotopes and O subtraction): 4 % in quadrature with the authors' 3 %")),
}

# -- A. isotope-coded samples without a stated composition ((late) A-K; evidence/composition.md) ----
#: drop the ">= natural abundance" rule (an isotope-coded sample without a stated composition was read as at least
#: natural abundance): every such record is FLAGGED and decided from its paper (ISOTOPE_CODED)
#: a coded isotope whose natural abundance is at least this is kept as that isotope when the paper is silent or
#: unavailable. Justification: if the sample was natural after all, the bias is at most
#: (1 - a) * max_i |sigma_i / sigma_A - 1|; isotopes of one element differ in sigma_tot by <= ~10 % (A^(2/3) scaling
#: and low-energy structure), so a >= 0.98 bounds the bias by 0.2 %, below the smallest stated normalisation (0.5 %).
#: It keeps 12C (98.94 %), 16O (99.76 %), 232Th, 238U; it does not keep 40Ca (96.94 %), 20Ne (90.48 %), 28Si (92.23 %)
ISOTOPE_CODED_KEEP_ABUNDANCE = 0.98
#: the silent C / O records: no composition in EXFOR or the paper; the 98 % rule accepted, and they are recoded as
#: natural
SILENT_CO = ("10037011 11288002 11327002 20910004 21103002 21257002 21378003 30764002 40482002 41382006 30141003 "
             "30410003 O0247008 O0247010 O0340003 O0368002 O0369002 O1946002 O1947002")
#: Musaelyan 41005027-031 Sn sigma_tot: the assays of the sibling elastic subentries 41005032-036
SIBLING_ASSAY: dict[str, tuple[str, int, float]] = {  # sigma_tot subentry -> (elastic sibling, A, enrichment)
    "41005027": ("41005032", 116, 0.978), "41005028": ("41005033", 118, 0.985), "41005029": ("41005034", 120, 0.996),
    "41005030": ("41005035", 122, 0.957), "41005031": ("41005036", 124, 0.972)}
#: subentry -> decision from the paper / EXFOR text (evidence/composition.md has the quotes and pages).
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
# natural: the silent C / O (first kept as the coded isotope by abundance >= 98 %)
_ic("natural", SILENT_CO, "no composition in EXFOR or the paper (or the paper unavailable); carbon / oxygen sample "
                          "with nothing said: natural (X_0 file, composition weights). The coded isotope is "
                          f"{100 * ISOTOPE_CODED_KEEP_ABUNDANCE:g} % or more of the natural element (12C 98.94 %, 16O "
                          "99.76 %), so isotope and natural sample differ by less than 0.2 % in sigma_tot")
# paper silent or unavailable, abundance >= ISOTOPE_CODED_KEEP_ABUNDANCE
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
# Johnson 10721002: natural Ca (worst case), composition-weighted, with the per-set low-energy systematic
# (LOW_E_SET_SYSTEMATIC); first excluded as unknown
_ic("natural", "10721002", "Johnson (ORNL) 1973, report unavailable, EXFOR states no composition; title 'Total "
                           "neutron cross section of calcium': natural Ca (Ca_0, composition-weighted, "
                           "the worst case)")
_ic("exclude", "12524053", "Coon et al. 1952, Table I: 'Pb 206 Cast' (lead of atomic weight 206, radiogenic; no assay)")
_ic("exclude", "10277002 10277006 10524006", "Lambropoulos 1973 / Smith 1975 (ANL, Mo oxides): composition not stated "
                                             "in EXFOR; NPA papers (Elsevier) unavailable; ANL-NDM-7 (OSTI) may give it")
_ic("exclude", "12191006 12191010", "Day & Levin 1965, private communication: nothing stated")
_ic("exclude", "40302009", "Dyumin 1973: oxides converted to fluorides, no enrichment stated")
_ic("exclude", "40302010", "Dyumin 1973 (148Sm, natural abundance 11.25 %): same entry and SAMPLE text as 40302009, oxides converted to fluorides, no enrichment stated")
_ic("exclude", "14121002", "Koehler 1997: 'isotopically enriched samples', percentage not stated")
# Musaelyan 41005027-031: nothing in the total subentries; the assays of the sibling elastic subentries (SIBLING_ASSAY)
for _s, (_sib, _a, _f) in SIBLING_ASSAY.items():
    _ic("isotopic", _s, f"assay from sibling subentry {_sib} (EXFOR SAMPLE '(50-SN-{_a},ENR={_f:.3f}) Metal sample "
                        f"of {100 * _f:.1f}% enrichment'; same entry, same metal samples: inference)",
        isotopes=[[_a, 50, _f]], sibling_assay=_sib)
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
# newly readable (x4i3 fix): Takahashi 1987 (OKTAVIAN) 22075221, C coded 12C, a single 14.1 MeV point;
# Wilkins & Igo 1963 carbon O0741003; the silent carbons of the set-aside Meyer / Gooding entries
_ic("natural", "22075221", "Takahashi 1987 (OKTAVIAN), single 14.1 MeV point, composition not stated: silent "
                           "carbon sample, natural")
_ic("natural", "O0741003", "Wilkins & Igo, PR 129, 2198 (1963): carbon coded 12C, composition not stated: silent "
                           "carbon sample, natural")
_ic("natural", "O0475002 O0732002", "carbon coded 12C, composition not stated: silent carbon sample, natural "
                                   "(the sets stay set aside)")

# -- B. no double correction ------------------------------------------------------------------------------------------
#: subentry -> {"quote", "source", "systematic" (fraction or None), "measured" (the sample's assay, metadata)}: data the
#: authors already corrected to the pure isotope. They are the pure isotope (composition isotopes [[A, Z, 1.0]]), never
#: composition-weighted; composition.composition_corrected_by_authors carries the quote, the stated correction
#: systematic goes into the normalisation. Audit of every enriched / weighted record: evidence/composition.md
_DICELLO = ("Dicello & Igo, PR 157, 1001 (1967), p. 1013: '(sigma_R)corr, which is the value of (sigma_R)av corrected for "
            "isotope impurities in the targets' (EXFOR C1217001: 'Data corrected for samples impurities')")
_CARLSON95 = ("Carlson et al., Can. J. Phys. 73, 512 (1995) (paper not obtained): EXFOR C0424001 CORRECTION 'Corrected "
              "for ... isotopic impurities'")
AUTHOR_CORRECTED: dict[str, dict] = {
    "14661006": {"quote": "the cross section for 64Ni was corrected for the isotopic enrichment of our sample (92.2%) "
                          "using our measured natNi cross section",
                 "source": "Pruitt et al., PRC 102, 034601 (2020), p. 6", "systematic": None,
                 "measured": [[64, 28, 0.922]]},
    **{k: {"quote": v["quote"], "source": v["source"], "systematic": v.get("systematic"), "measured": v.get("measured")}
       for k, v in ISOTOPE_CODED.items() if v["action"] == "author_corrected"},
    **{k: {"quote": "(sigma_R)corr ... corrected for isotope impurities in the targets", "source": _DICELLO,
           "systematic": None, "measured": None}
       for k in ("C1217014", "C1217016", "C1217017", "C1217018", "C1217020", "C1217022")},
    **{k: {"quote": "Corrected for ... isotopic impurities", "source": _CARLSON95, "systematic": None, "measured": None}
       for k in ("C0424002", "C0424004", "C0424005", "C0424006", "C0424007", "C0424008")},
    "13569018": {"quote": "the R206 sample was the proper 'sample-out' compensator to obtain a true measure of "
                          "sigma_T(208Pb)", "source": "Finlay et al., PRC 47, 237 (1993), p. 240",
                 "systematic": 0.001, "measured": None,
                 "note": "compensator 'better than three significant figures' (p. 238): 0.1 %, already in the normalisation"},
    "10896002": {"quote": "an effectively pure sample of 206Pb (i.e., >99.5%)", "source": "Horen et al., PRC 20, 478 "
                          "(1979), p. 479 (EXFOR METHOD: compensation sample above 70 keV only)",
                 "systematic": None, "measured": None,
                 "note": "below 70 keV uncompensated (88.38 % 206Pb): not used there by default"},
    "13852008": {"quote": "Corrected for contributions of other isotopes in samples", "source": "Hicks et al., PRC 49, "
                          "103 (1994); EXFOR 13852001 CORRECTION (the paper describes the unfolding for the scattering "
                          "yields; that it covers sigma_tot is an inference)", "systematic": None,
                 "measured": [[206, 82, 0.886], [207, 82, 0.085], [208, 82, 0.029]]},
    "10884005": {"quote": "Corrected for minor isotopic impurities in sample", "source": "Auchampaugh et al. 1979, "
                          "EXFOR 10884005 CORRECTION", "systematic": None, "measured": [[12, 6, 0.9995]]},
    "41348002": {"quote": "For known impurities (-(1-3)mb)", "source": "Enik et al. 1995, EXFOR 41348002 CORRECTION",
                 "systematic": None, "measured": [[208, 82, 0.983]]},
}
#: Finlay 13569010: an author RENORMALISATION (+2 % to ORNL Ca), not an isotopic correction
AUTHOR_RENORMALISED: dict[str, dict] = {
    "13569010": {"quote": "the mass numbers written on the container were clearly erroneous. We renormalized our "
                          "transmission measurements upward by 2% to two compatible Ca measurements below 80 MeV from "
                          "Oak Ridge",
                 "source": "Finlay et al., PRC 47, 237 (1993), p. 243", "shift": 0.02, "reference": "ORNL Ca",
                 "note": "the authors' 40Ca values (EXFOR target 40Ca) after a +2 % renormalisation to ORNL Ca; not "
                         "an isotopic correction; 3 % normalisation (p. 241)"}}

# ---------------------------------------------------------------------------
# Selection. Flags travel with the records (payload["selection"]); nothing here
# removes a record unless it says "drop".
# ---------------------------------------------------------------------------

#, open question 1 (checkpoint a): records whose composition is "unknown" are written but excluded by
# default (selection.default_use = False)
# every sample with a known isotopic mixture is used with its composition weights (composite target,
# rxmc, required for every record with more than one isotope); only unknown compositions stay excluded. So natural-
# element records (A = 0) and "enriched" samples (coded isotope below ISOTOPIC_MIN) are not excluded
#: open question 4: angular data in inverse kinematics (MEV/A; F0818002) are dropped by the angular route
#: (munge.inverse_kinematics_reason); the integral route keeps them
DROP_INVERSE_KINEMATICS_ANGULAR = True

#: subentry (or subentry#pointer) -> reason: flagged for review, kept and used
#: subentry -> (E_max MeV, reason): the reported per-point errors (DATA-ERR) below E_max are implausibly small. The
#: values are kept; the record names the range (``implausible_point_errors``), its points take the evaluation's
#: per-point error floor, and the review's error statistics (the reported-error percentiles) leave them out.
#: Finlay et al. 1993: DATA-ERR is 0.01-0.09 % of the value below 50 MeV, while the set's own point-to-point scatter
#: is about 0.6-1 % (13569018 at 5.29 MeV: 7.36983 b +- 0.0006207 b)
_FINLAY_ERR = ("DATA-ERR (counting statistics) is 0.01-0.09 % of the value below 50 MeV, while the set's own "
               "point-to-point scatter there is about 0.6-1 % (e.g. 7.36983 b +- 0.0006207 b at 5.29 MeV in 13569018): "
               "the stated errors are implausibly small; the values are kept and these points take the per-point "
               "error floor")
IMPLAUSIBLE_POINT_ERRORS: dict[str, tuple[float, str]] = {
    s: (50.0, _FINLAY_ERR) for s in ("13569018", "13569004", "13569005", "13569012")}


FLAGGED: dict[str, str] = {
    # duplicates resolved: the dropped member is in EXCLUDED
    "13766002": "duplicate 14203002 (identical values) dropped; this one kept",
    "13766003": "duplicate 14203003 (identical values) dropped; this one kept",
    "22072010": "near-duplicate 22052003 (82 % identical values) dropped; this one kept",
    "11460002": "subset 11460003 dropped",
    **{s: "two Cu-absorber cuts per energy in EXFOR: the 0-absorber value kept"
       for s in ("O0213009", "O0213010")},
    "E2616005": ("sigma_R as the sum of measured isotope-production cross sections (ANALYSIS): effectively a "
                 "lower bound on sigma_R"),
    "13569018": ("208Pb by the difference of matched R206 and R208 + natural-Pb samples; "
                 "DATA-ERR is implausibly small below 50 MeV (implausible point errors): "
                 "the 0.5 % normalisation and the evaluation's per-point floor dominate"),
    "13735002": "assumed_enrichment: " + _ORELA_208,
    "13732002": ("assumed_enrichment: " + _ORELA_208 + "; low-energy detector / background systematic 10 % below "
                 "1.5 MeV vs Carlton 13735002"),
    **{k: ("Pruitt water sample: its 1 % sample normalisation and a 5 % water term "
           "(14661/water, shared by 16O and 18O); 14661010 is -5.6 % from the accepted 16O members")
       for k in ("14661010", "14661009")},
    "13569010": ("author_renormalised: Finlay 40Ca, container mass numbers 'clearly erroneous' (p. 243), "
                 "renormalised +2 % to ORNL Ca by the authors (a renormalisation, not an isotopic correction); "
                 "the authors' values, 3 % normalisation"),
    **{s: f"assay from sibling subentry {sib}: {a}Sn {100 * f:.1f} %"
       for s, (sib, a, f) in SIBLING_ASSAY.items()},
    # newly readable sigma_R (x4i3 fix): Wilkins & Igo 1963 (O0741, 10 MeV, LRL): Ni 0.666 / 0.700 b
    # vs D0314006 0.655 b at 10.2 MeV; Zr 0.79 b vs D0534007 0.88 b at 9.2 MeV (steep near the barrier); Sn, Mo, Pb
    # have no neighbour within 10 %; errors 6-14 % (Pb 68 %): kept, flagged. Turner 1964 (O0150, 28.5 MeV) agrees with
    # its neighbours (40Ca +4 %, 120Sn -1 %, 208Pb +3 %) but states no composition: stays excluded (unknown) until the
    # paper gives the enrichment
    **{s: ("Wilkins & Igo 1963, 10 MeV: Ni agrees with "
           "D0314006 within 2-7 %, others without a neighbour; errors 6-14 % (Pb 68 %)")
       for s in ("O0741008", "O0741015", "O0741016", "O0741017", "O0741019")},
    # Pruitt C / Pb (14661014 / 015): the paper does not give their run configuration
    **{s: ("Pruitt run configuration not stated in the paper: taken as the Ni and Rh configuration (a best guess "
           "from the EXFOR energy grid, shared with the Ni and Rh sets), so the set shares their high-energy drift "
           "coefficient") for s in ("14661014", "14661015")},
    "10896002": ("R-matrix derived: EXFOR METHOD 'Cross sections derived from data using R-matrix least squares "
                 "fit' (Horen et al., PRC 20, 478 (1979)); the paper analyses 85-605 keV only"),
    "13569012": ("assumed_enrichment + author_renormalised: Finlay 90Zr (ZrO2, enrichment not stated, "
                 "renormalised -2.5 % to ENDF/B-VI); 5 % total normalisation"),
}
#: subentry -> reason: kept in the corpus, excluded by default (selection.default_use = False)
SET_ASIDE: dict[str, str] = {
    "14170002": ("Mishra et al. (natSi): digitised curve (STATUS CURVE) from a 1991 level-density paper; median 0.78 "
                 "of its 15 overlapping sets above 5 MeV"),
    # G. 88Sr and 144Sm: 144Sm sigma_tot dropped (every Macklin set); 88Sr set aside
    "13742002": ("88Sr Koehler 2000 (ORELA): ends at 0.171 MeV, in resolved resonances (D0 = 23.7 keV: I = 0.05 E covers "
                 "5 D0 only above ~2.4 MeV); no usable 5 %-of-E average. 88Sr is served by the "
                 "natural Sr sets (Sr_0, 82.6 % 88Sr) with composition weights"),
    "13587003": ("144Sm Macklin 1993 thick reprocessed Sm2O3 sample: the oxygen (1.5 O / Sm) appears not subtracted "
                 "(inference: 16O 434 keV resonance at full size in the companion runs; +4.6-6.2 b over the thin run "
                 "13587007 ~ 1.5 sigma(16O)); not usable without an oxygen subtraction"),
    "13587008": ("144Sm Macklin 1993 thick Sm2O3 run: 4.6-6.2 b above 13587007 at 20-190 keV (ratio 0.94 -> 0.57), the "
                 "16O resonances at 0.434, 1.0, 1.31 MeV present: oxygen not subtracted (inference); EXFOR 96.47 % vs the "
                 "paper's compensated 99.61 %"),
    "13587009": ("144Sm Macklin 1993 thick Sm2O3 run: as 13587008, and 13 b at 10-23 MeV against 5.1 b at 14.2 MeV "
                 "(40302009): unreliable above ~3 MeV"),
    "13587007": ("144Sm Macklin 1993 thin capture disk (0.00161 atoms/b): per-point errors ~100 %, below 0.2 MeV only, in "
                 "resolved resonances (no usable 5 %-of-E average)"),
    # sets newly readable with the x4i3 fix: reviewed before training
    **{s: ("Meyer (O0475): sigma_R ~30 % low for Sn, ~12 % for Pb, C "
           "0.20 b vs 0.29-0.31 b of the other sets")
       for s in ("O0475002", "O0475005", "O0475006")},
    **{s: "Gooding (O0732): sigma_R(Sn) > sigma_R(Pb), unphysical"
       for s in ("O0732002", "O0732005", "O0732006")},
    # Weigmann 1987 (Geel) natSi is compiled twice (22027002 and 22072010: same paper PRC 36, 585, same 0.07356
    # atoms/b sample); the "2-5 % low at 3-6 MeV" is the accepted 28Si member 22072010's -1.4 % to -3 % offset
    "22027002": ("duplicate compilation of Weigmann et al. 1987 (PRC 36, 585; Geel, 0.07356 atoms/b): 99.3 % of "
                 "its y values are identical to 22072010 (28Si evaluation member), which is used"),
    "12886002": ("34S Carlton 1984 (ORELA) covers 0.48-1.54 MeV only, below the light calibration windows "
                 "(out of default training unless the light windows reach below 1.5 MeV)"),
}

# ---------------------------------------------------------------------------
# Evaluation sets (labels only: default_use is not changed)
# ---------------------------------------------------------------------------

# -- 12C sigma_tot evaluation set (accepted by light_audit REPORT.md section 3 and its review
#    item 10) -----------------------------------------------------------------------------------------------------------
C12 = (12, 6)
EVAL_12C = "12C-sigtot-evaluation-2026-12-09"
#: subentry -> (energy range MeV or None, note): the accepted 12C sigma_tot evaluation set. Larson 1980 is a member
#: below 70 MeV and set aside above (EVAL_12C_SET_ASIDE keeps the range)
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
    "12882003": ((0.0, 70.0), "Larson et al. 1980 (ORELA), below 70 MeV (set aside above)"),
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
    "cyclotron_40_190": (
        "pre-1980 40-190 MeV cyclotron / synchrocyclotron points (sparse sets, <= 30 points, first energy >= 20 MeV, "
        "reaching into 40-190 MeV): -2 to -8 % vs LANSCE (Bubb 1974 +4-5 %)"),
}
#: Kellie vs Perey + Clement is an explicit alternative group
EVAL_12C_ALTERNATIVES: dict[str, dict] = {
    "kellie_or_perey_clement": {
        "options": {"kellie": ("10888004",), "perey_clement": ("10377002", "10122003")},
        "note": "Kellie 1979 (NBS) or Perey 1972 (ORELA) + Clement 1970 (RPI): use one of the two"},
}
#: the cyclotron rule catches sets before this year: the audit's "40-190 MeV cyclotron points" are the pre-1980
#: cyclotron / synchrocyclotron data. Not caught: Franz 1988 22117003 (SIN, 160-300 MeV, mostly
#: above 190 MeV), Gordon 1983 12839003 (Crocker, 23-46 MeV), Zanelli 1986 12916002 (one point, 50 MeV)
EVAL_12C_CYCLOTRON_BEFORE = 1980

# -- 16O and 28Si sigma_tot evaluation sets ----------
#: target key -> {name, target, members {subentry: (range or None, note)}, set_aside {subentry: (range, reason)},
#: flags {subentry: note}}. Labels only, as for 12C: default_use is not changed. Offsets: median local ratio to
#: Finlay over common energies (eval_16o_28si.md); members outside about +-3 % are flagged, not dropped. Fossan 1961
#: natO 11256018 was a set-aside 16O entry; it is superseded in EXFOR (SPSDD_KNOWN) and no longer written
EVAL_SETS: dict[str, dict] = {
    "16O": {"name": "16O-sigtot-evaluation-2026-12-10", "target": (16, 8),
            "members": {"13569005": (None, "Finlay et al. 1993 (LANSCE/WNR): reference"),
                        "12882004": (None, "Larson et al. 1980 (ORELA): +1.5 % vs Finlay"),
                        "10377003": (None, "Perey et al. 1972 (ORELA): +0.9 %"),
                        "10177002": ((0.0, 20.0), "Schrack et al. 1972 (NBS), <= 20 MeV: +1.3 %")},
            "set_aside": {"11256017": (None, "Fossan et al. 1961: -5.0 % vs Finlay")},
            "flags": {}},
    "28Si": {"name": "28Si-sigtot-evaluation-2026-12-10", "target": (28, 14),
             "members": {"13569009": (None, "Finlay et al. 1993 (LANSCE/WNR): reference"),
                         "12882006": (None, "Larson et al. 1980 (ORELA): +1.4 % vs Finlay"),
                         "10070002": (None, "Schwartz et al. 1971 (NBS): +0.6 %"),
                         "22072010": (None, "Weigmann et al. 1987 (Geel): -1.4 %"),
                         "13766002": (None, "Harvey et al. 1977 (ORELA): -0.1 %"),
                         "13766003": (None, "Harvey et al. 1977 (ORELA): +3.4 %")},
             "set_aside": {"22027002": (None, "duplicate compilation of 22072010 (Weigmann 1987)")},
             "flags": {"13766003": "member outside +-3 % of Finlay: median local ratio 1.034 over 1234 common energies "
                                   "(5-20 MeV 1.034); flagged, not dropped"}},
}

# ---------------------------------------------------------------------------
# Core: every record of the ELM-family corpora carries a ``curation`` block
# (nn_corpora.annotate): quality status (use / excluded with reasons), ``core`` with its reason, the split-ready group
# key and stratum. There is no train / hold-out role in nnd: the split is the calibration's (B2 / elm split tool).
# ---------------------------------------------------------------------------

#: "what we don't want to miss in our model". CORE is the curated list itself, each subentry with its reason;
#: no automatic threshold defines it. A unique-coverage scan only listed candidates to help the curator; a candidate becomes core only by being written into CORE with a
#: reason. Keys: subentries (8 characters: entry keys flagged unintended subentries). Status (use / excluded)
#: is separate: an excluded core record is not used. Never set on elm_test records (annotate.block)
CORE_CRITERIA = ("a curated, best-judgement list: records we do not want our model to miss, because they "
                 "are accurate (agree with independent sets within their stated errors), precise (small, documented "
                 "errors) and/or the only data in a region of energy - A - Z; each entry carries its reason. No "
                 "automatic threshold: a unique-coverage scan only lists candidates")
CORE: dict[str, str] = {
    "14269003": "Shane et al. 48Ca sigma_tot: the only 48Ca sigma_tot above 10 MeV (unique coverage)",
    "13735002": "Carlton et al. (ORELA 208Pb sigma_tot): dense, precise, the low-energy 208Pb reference",
    "13569010": "Finlay et al. 1993 40Ca sigma_tot (LANSCE): the 40Ca reference to 600 MeV and the only 40Ca sigma_tot "
                "above 80 MeV (unique coverage), 3 % normalisation",
    **{s: f"12C sigma_tot evaluation member ({EVAL_12C}): {note}" for s, (_, note) in EVAL_12C_MEMBERS.items()},
    **{s: f"{spec_['name']} member: {note}" for spec_ in EVAL_SETS.values()
       for s, (_, note) in spec_["members"].items()},
}
#: the proposal list (unique coverage from a one-off scan: the only used group of a corpus /
#: sector / target / energy-band cell at the head), kept as the record; adopted per subentry in _CORE_ADOPTED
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
#: core adopted, per subentry, the subentries that carry the stated reason
_CORE_ADOPTED: dict[str, tuple[str, str]] = {
    "14261": ("14261002 14261003", "Harvey (ORELA) 86Sr sigma_tot: the only 86Sr sigma_tot: unique coverage"),
    "14303": ("14303004 14303005", "Mueller et al. 48Ca(n,n): the only 48Ca neutron elastic (isovector lever): unique"),
    "13946": ("13946003", "Osborne et al. 40Ca(n,n): the only neutron elastic on 40Ca above 30 MeV: unique coverage"),
    "O0178": ("O0178006 O0178007 O0178008 O0178009 O0178010 O0178011",
              "Doering et al. (p,n) IAS on 48Ca and 90Zr: the only (p,n) IAS there at 30-80 MeV: unique coverage"),
    "D0049": ("D0049008 D0049011 D0049024 D0049031",
              "Carlson et al. (p,n) IAS at 22.8 MeV: the only (p,n) IAS on 26Mg, 40Ar, 96Zr and 118Sn: unique coverage"),
    "13569": ("13569014 13569018", "Finlay et al. 1993 (LANSCE) sigma_tot (every used subentry but 13569012): "
                                   "1-2 % to 600 MeV; the only 208Pb sigma_tot above 80 MeV: accurate, precise, unique"),
    "13753": ("13753010 13753012 13753014 13753021 13753023 13753028",
              "Abfalterer et al. 2001 (LANSCE) sigma_tot, per subentry (never elm_test): ~1 % from 5 to 560 MeV, the "
              "high-energy reference with Finlay: accurate, precise"),
    "D0356": ("D0356002 D0356003 D0356005 D0356006", "Auce et al. 2005 sigma_R(p) 23-180 MeV: precise (1-4 %, "
                                                     "ERR-SYS documented)"),
    "O0239": ("O0239015 O0239017 O0239019", "Lombardi et al. 48Ca(p,p) A_y: the only 48Ca A_y at 10-30 MeV: unique"),
}
for _e, (_subs, _why) in _CORE_ADOPTED.items():
    for _s in _subs.split():
        CORE.setdefault(_s, _why)
#: Pruitt 14661 is core (every used subentry in elm / elm_light, never elm_test); a subentry already
#: core (14661014, a 12C evaluation member) keeps that reason
_PRUITT = ("Pruitt et al., PRC 102, 034601 (2020) (LANSCE, EXFOR 14661): modern, well documented (a stated "
           "normalisation of about 1 %, a drift mode per run configuration, a water term for the water samples), "
           "2.5-490 MeV")
PRUITT_CORE_SUBENTRIES: dict[str, str] = {
    "14661006": "the only isotopic 64Ni sigma_tot above ~20 MeV (to 490 MeV): unique coverage",
    "14661004": "the only isotopic 112Sn sigma_tot (3.9-480 MeV): unique coverage",
    "14661003": "the only isotopic 124Sn sigma_tot above ~20 MeV (to 480 MeV): unique coverage",
    "14661009": "the only 18O sigma_tot at higher energies (3-480 MeV, from water): unique coverage",
    "14661008": "natural Ni to 490 MeV with the 64Ni run (same configuration): the reference that ties 64Ni to natNi",
    "14661002": "natural Sn to 480 MeV with the 112Sn / 124Sn runs (same configuration): ties the isotopes to natSn",
    "14661015": "natural Pb to 490 MeV: the same normalisation as the isotopic runs, a check on the Pb references",
    "14661010": "natural O from water to 480 MeV: fixes the water term shared with 18O (14661009)",
    "14661014": "natural C to 490 MeV: 12C sigma_tot evaluation member",
}
for _s, _why in PRUITT_CORE_SUBENTRIES.items():
    CORE.setdefault(_s, f"{_PRUITT}: {_why}")


def core_reason(subentry: str) -> str | None:
    """Why a record of ``subentry`` is core, or None (subentry keys only)."""
    return CORE.get(str(subentry)[:8])


# ---------------------------------------------------------------------------
# Out of domain: the elm_test corpus, the deformed actinide sigma_tot, the rotor rule
# ---------------------------------------------------------------------------

#: the domain rule for "deformed": a target is out of the spherical-model domain iff it is a rotor:
#: R4/2 = E(4+_1)/E(2+_1) >= ROTOR_R42_MIN, from external/rotor_table.csv (RIPL-3 discrete levels via Nook 7a911c5;
#: scripts/make_rotor_table.py; nn_corpora.rotor). 2.9 is "about 3": the ELM-family elements have nothing between 2.64
#: (22Ne) and 2.996 (12C); 152Sm 3.009, 154Sm 3.255, 232Th 3.284, 238U 3.303 are rotors; the heavy elm isotopes all have
#: R4/2 <= 2.53 (130Ba, 0.1 % of natBa). It replaces the hand list of deformed targets (natSm, justified by beta2 ~0.3)
#: and the beta2 cut that defined the ELM target list (42Ca, 44Ca and 148Sm are not rotors, R4/2 1.81, 1.97, 2.15, and
#: are ELM targets; spec.elm_targets)
ROTOR_R42_MIN = 2.9
#: a natural element is a rotor if rotor isotopes make up at least this atom fraction (natSm: 152Sm + 154Sm 49.5 %);
#: every other natural element of the elm query has none
NATURAL_ROTOR_MIN_FRACTION = 0.10
#: the corpora whose targets the rule routes to elm_test. elm_light is NOT ruled: it holds the light even-even nuclei
#: "deformed or not" by design; 12C (2.996) and 24Mg (3.012) are rotors by R4/2
ROTOR_RULE_CORPORA = ("elm",)

#: the corpus for out-of-domain data: curated and evaluated exactly as elm /
#: elm_light (same sectors, error treatment), written to data/elm_test with the reason per record (``out_of_domain``)
TEST_CORPUS = "elm_test"
#: out-of-domain reason -> why. A record leaves elm / elm_light for elm_test iff its reason is switched on in
#: OUT_OF_DOMAIN_TO_TEST; "odd-A" is "not yet" (if the training domain extends to odd-A, switch it off and the sets
#: move back)
OUT_OF_DOMAIN: dict[str, str] = {
    "deformed": (
        f"deformed target, a rotor (R4/2 = E(4+)/E(2+) >= {ROTOR_R42_MIN:g} from the RIPL-3 discrete levels; "
        f"a natural element with >= {NATURAL_ROTOR_MIN_FRACTION:.0%} rotor atoms): 232Th, 238U, natural U, natural "
        "Sm (152Sm, 154Sm): a spherical optical model is not adequate; an extrapolation test"),
    "inverse-kinematics": "rare-isotope beam on hydrogen (inverse kinematics): outside the stable targets "
                          "the model is calibrated on; an extrapolation test",
    "odd-A": "odd-A target: not yet in the model's domain; returns to elm / elm_light if the training "
             "domain extends to odd-A",
}
OUT_OF_DOMAIN_TO_TEST: dict[str, bool] = {"deformed": True, "inverse-kinematics": True, "odd-A": True}


def route(out_of_domain: str | None, corpus: str) -> tuple[str, str | None]:
    """(corpus, out_of_domain or None) of a record: elm_test iff its reason is switched on in OUT_OF_DOMAIN_TO_TEST."""
    if out_of_domain and OUT_OF_DOMAIN_TO_TEST[out_of_domain]:
        return TEST_CORPUS, out_of_domain
    return corpus, None


# -- actinide sigma_tot: written to elm_test --------------------------------------
HOLDOUT_SECTOR = "neutron_total_holdout"
#: deformed actinides: hold-out / extrapolation only, never training
HOLDOUT_TARGETS = {(232, 90): "232Th", (238, 92): "238U"}
#: natural elements written as the isotope: natural Th is 99.98 % 232Th, mononuclidic (only this
#: exception; natural U goes to U_0)
HOLDOUT_NATURAL_AS_ISOTOPE = {(0, 90): (232, 90)}
#: (C) natural hold-out elements written to their own X_0 file; value: the isotope whose reference set they are
#: compared with (natural U is 99.27 % 238U)
HOLDOUT_NATURAL_OWN_FILE: dict[tuple[int, int], tuple[int, int]] = {(0, 92): (238, 92)}
HOLDOUT_E_MIN = 10.0
HOLDOUT_E_MIN_REASON = (
    "start at 10 MeV, the low end of a 10-20 MeV start set by model scope (deformation / coupled channels, "
    "fission), not by fluctuations: the fluctuation analysis (1-300 MeV) gives a residual "
    "fluctuation of the 5 %-of-E Lorentz average <= 0.4 % in every dense 232Th/238U set from about 2 MeV up, so "
    "fluctuations do not force a later start; the lowest start keeps the most data")
HOLDOUT_REFERENCE = {(232, 90): "14825002", (238, 92): "14825005"}
#: a set joins the hold-out if it has >= HOLDOUT_MIN_POINTS points from E_MIN to its energy cap and its median local ratio to
#: the reference (Lisowski 2024), over the overlapping energies only, is within HOLDOUT_AGREEMENT of 1
HOLDOUT_MIN_POINTS = 20
HOLDOUT_AGREEMENT = 0.03
#: subentry -> reason: not taken although dense and in agreement
HOLDOUT_EXCLUDED = {
    "10047098": "Foster & Glasgow natU: the same values as 10047099 (238U, 'enriched to 100 %') at every energy "
                "(local ratios to Lisowski and Abfalterer identical); the 238U-coded set is kept",
}

# -- deformed targets of the elm sigma_tot query: the rotors (natural Sm), to elm_test with out_of_domain "deformed" --
from . import rotor as _rotor  # noqa: E402  (rotor reads the constants above at call time)

DEFORMED_TARGETS: dict[tuple[int, int], str] = {
    t: f"rotor (the domain rule): {_rotor.reason(t)}" for t, role in query_targets().items()
    if not role.startswith("excluded") and corpus_of(t) in ROTOR_RULE_CORPORA and _rotor.is_rotor(t)}

# -- curation flags: rotor flag in elm_light, Dicello 40Ca flags ----------------------------
#: elm_light keeps its rotors (the rule is not applied there: light nuclei "deformed or not", and);
#: their records carry the flag "rotor_R42: <R4/2> (<note>)" (curation.flags), the natural element by its dominant
#: isotope (spec.ELM_LIGHT_NATURAL)
ROTOR_FLAG_NOTES: dict[tuple[int, int], str] = {
    (12, 6): "12C: alpha-cluster structure (oblate ground-state band; R4/2 from the broad 4+ at 13.3 MeV)",
    (24, 12): "24Mg: deformed (prolate ground-state rotational band)",
}
_DICELLO_CE = ("compound_elastic_check: Dicello et al. 40Ca(p,p) 10-22 MeV (PRC 4, 1130): compound elastic likely "
               "important below ~16 MeV (the (p,n) threshold, per the paper); TALYS defaults do not explain the "
               "enhanced backward angles: recheck the compound elastic beyond TALYS defaults")
_DICELLO_SURF = ("low_E_sharp_surface: the authors' fits (PRC 4, 1130; sigma_R companion PRC 2, 488) need a sharper "
                 "surface at low energy (a ~0.3-0.4 fm in the low-energy bin, ~0.5 fm higher), consistent with "
                 "microscopic potentials; a candidate form test (energy-dependent surface diffuseness); revisit how the "
                 "ELM posterior describes this set")
#: ERR-3 of Dicello O0253 (documented, no numeric change): 25 % of the C/O forward-angle correction, applied below 30 deg
#: lab where the C/O peaks are unresolved, is part of the authors' relative errors; EXFOR's re-digitised O0253017 carries
#: only ERR-1 2 % / ERR-2 5 % / ERR-DIG 3 %. The correction is estimated at <~ 1 %, so its uncertainty is ~0.1-0.3 % of
#: sigma: negligible
DICELLO_ERR3_NOTE = ("ERR-3 (25 % of the C/O forward-angle correction, < 30 deg lab) is part of the authors' relative "
                     "errors, not in EXFOR's O0253017 (ERR-1 2 %, ERR-2 5 %, ERR-DIG 3 %); correction <~ 1 %, so "
                     "~0.1-0.3 % of sigma: negligible, no numeric change")
#: subentry -> flags (curation.flags). O0341003 is the 40Ca sigma_R companion (EXFOR REACTION 20-CA-40(P,NON)); O0341002
#: (12C, elm_light) is not flagged
CURATION_FLAGS: dict[str, list[str]] = {
    "O0253017": [_DICELLO_CE, _DICELLO_SURF, "ERR-3 note: " + DICELLO_ERR3_NOTE],
    "O0341003": [_DICELLO_CE, _DICELLO_SURF],
}


def extra_flags(subentry: str, target: tuple[int, int], corpus: str | None) -> list[str]:
    """Flags added to curation.flags: CURATION_FLAGS by subentry; rotor_R42 for elm_light rotors."""
    out = list(CURATION_FLAGS.get(str(subentry)[:8], []))
    if corpus == "elm_light":
        t = tuple(target)
        if t[0] == 0:
            t = spec.ELM_LIGHT_NATURAL.get(t, (None, None))[0] or t
        from . import rotor

        if t[0] and rotor.is_rotor(t):
            out.append(f"rotor_R42: {rotor.r42(t):.3f} ({ROTOR_FLAG_NOTES.get(t, 'rotor by R4/2')}; the rotor rule is "
                       "not applied to elm_light)")
    return out


# ---------------------------------------------------------------------------
# Angular sectors (D-7; outside this module's integral scope: recorded here, applied at D-7)
# ---------------------------------------------------------------------------

#: Hansen T0112003/004 (p,n) IAS errors, applied at D-7 (integral_curate.reader_point_errors). The
#: authors' uncertainties restored from the paper (Hansen et al., PRC 28, 1934 (1983), p. 1935: 'The errors in the
#: extracted peak areas were estimated to be less than 10% at forward angles, but remained large (30-35%) for spectra
#: at angles beyond 90 deg'; error bars of Figs. 8 (Au) and 9 (Bi)): 10 % below 90 deg, EXFOR's DATA-ERR (scanned
#: from the figure bars) where given, else 35 % beyond 90 deg. The CAJaD reader uncertainty (15 %; 14-19 %) is used
#: only where neither gives one (no point at present); the 1.9 deg angle-reader error (a property of the scan, which the
#: paper cannot give) enters as |dsigma/dtheta| x 1.9 deg; normalisation 10 %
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
_HANSEN_ERR = ("Errors: the authors' (paper p. 1935 and Fig. {fig} bars: 10 % below 90 deg, DATA-ERR or "
               "35 % beyond), in quadrature with dsigma/dtheta x 1.9 deg (angle reader); 10 % normalisation")
#: (sector, subentry, energy MeV or None for all, action, reason); action "drop" or "flag" or "elm_test:odd-A". Hansen
#: 197Au / 209Bi (p,n) IAS: odd-A, recorded for D-7 into elm_test (out_of_domain "odd-A")
ANGULAR_SELECTION: tuple[tuple[str, str, float | None, str, str], ...] = (
    *(("elastic_diff_xs", f"E22110{k:02d}", None, "drop",
       "Oda 1959 32S(p,p) 4.95-5.45 MeV: sigma/sigma_Ruth 0.08-0.10 at 20 deg where p+32S is Rutherford within a few "
       "%: about 10x low in EXFOR (STATUS CURVE; inferred axis read as mb/sr)")
      for k in (8, 9, 10, 11, 12)),
    *(("elastic_diff_xs", f"E22110{k:02d}", None, "flag",
       "Oda 1959 28Si(p,p): below Rutherford at about 20 deg (0.60-0.82; about 1.8 deg angle offset or 30 % "
       "normalisation): suspect, small ELPD effect")
      for k in (2, 3, 4, 5, 6, 7)),
    *(("elastic_diff_xs", "E1677002", e, "drop",
       "Aoki 1996 28Si(p,p) <= 16.5 MeV: forward-angle level inconsistent with Cohen 1961 (F1105003), Crawley 1967 "
       "(C0618008) and Rutherford (normalisation / digitisation of Fig. 2a), not compound elastic")
      for e in (12.5, 14.5, 15.5, 16.5)),
    ("elastic_diff_xs", "E1677002", 20.5, "flag",
     "Aoki 1996 28Si(p,p) 20.5 MeV (training): back angles flatten at sigma/sigma_Ruth about 2.5 at 140-170 deg where "
     "every model gives 5-15; flagged for review"),
    *(("charge_exchange", "C2615004", e, "drop",
       "Wong et al. 1971 14C(p,n)14N(IAS) 7.2-13.3 MeV hold-out: resonance/compound-dominated, outside the direct "
       "model's scope")
      for e in (7.2, 8.8, 10.4, 11.7, 12.6, 13.3)),
    ("charge_exchange", "T0112003", 27.0, "elm_test:odd-A",
     "Hansen et al., PRC 28, 1934 (1983), 197Au(p,n)197Hg IAS at 27 MeV (PAR,DA; LEVEL-PROP IAS-NUMB=0: the analog "
     "state peak, not total (p,n)); odd-A: elm_test (out_of_domain 'odd-A'). CAJaD scan of a figure: DATA-ERR only at "
     "the 4 back angles. " + _HANSEN_ERR.format(fig="8")),
    ("charge_exchange", "T0112004", 27.0, "elm_test:odd-A",
     "Hansen et al. (1983), 209Bi(p,n)209Po IAS at 27 MeV (PAR,DA; IAS-NUMB=0); odd-A: elm_test (out_of_domain "
     "'odd-A'). CAJaD scan: +-DATA-ERR only at the 4 back angles. " + _HANSEN_ERR.format(fig="9")),
)
# Hansen T0112 subentries not used: T0112002 181Ta, T0112005 232Th, T0112006 238U (deformed);
# T0112007 232Th(p,p), T0112008 238U(p,p) (actinide elastic excluded)
ANGULAR_OUT_OF_DOMAIN: dict[str, str] = {"T0112003": "odd-A", "T0112004": "odd-A"}
#: D-7 rule for angular points without a statistical error: subentry -> (angles deg, rule, flag)
ANGULAR_MISSING_ERRORS: dict[str, tuple[tuple[float, ...], str, str]] = {
    "C0136002": ((0.30, 4.05), "median relative ERR-S of the set's other points",
                 "Flanders et al. (PRC 40, 1985) 208Pb(p,n) IAS at 134 MeV: the two most forward points have no ERR-S "
                 "in EXFOR; given the set's median relative ERR-S and flagged, never zero error, never "
                 "dropped silently"),
}

# -- D-6: high-energy (p,n) to the IAS for the isovector volume term; recorded for D-7, applied after the D-6
#    model checks (relativistic kinematics, partial waves / solver convergence to 300 MeV, DWBA adequacy, E - E_F forms)
#: (sector, subentry, energy MeV, action, E-EXC of the IAS row(s) in MeV or None, reason). Actions: "add_candidate"
#: (training candidate, once the model checks pass; the 2-4 point sets C0132009-011 too: a split may hold them out,
#: design), "needs_paper" (IAS row not identified from EXFOR). Inventory: EXFOR index (P,N) on Z = 20-83
#: with E >= 60 MeV; IAS-resolved partial DA only.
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
    ("charge_exchange", "C0132010", 135.0, "add_candidate", 11.9,
     "124Sn(p,n)124Sb IAS (E-EXC 11.9) at 135 MeV, 2 angles (0.3, 5.7 deg); Anderson et al., PRC 43, 1630 (1991); "
     "DATA-ERR 'no details given', ERR-1 12 %: 2 points (a split may hold it out)"),
    ("charge_exchange", "C0132009", 135.0, "add_candidate", 7.25,
     "88Sr(p,n)88Y IAS (E-EXC 7.25) at 135 MeV, 3 angles from 0.2 deg; Anderson et al. (1991); ERR-1 12 %"),
    ("charge_exchange", "C0132011", 135.0, "add_candidate", 8.9,
     "144Sm(p,n)144Eu IAS (E-EXC 8.9) at 135 MeV, 4 angles from 0.1 deg; Anderson et al. (1991); ERR-1 12 %"),
    ("charge_exchange", "C0132008", 135.0, "add_candidate", 0.0,
     "42Ca(p,n)42Sc IAS (the 0+ ground state, E-LVL 0.0) at 135 MeV, 4 angles 0-18.8 deg (lab ANG); Anderson et al., "
     "PRC 43, 1630 (1991); DATA-ERR 'no details given', ERR-1 12 %; parse fails like C0132009-011 (ERR-1 / DATA-ERR "
     "ambiguity); 42Ca is an ELM target (not a rotor)"),
    *(("charge_exchange", f"C08300{k:02d}", 134.0, "needs_paper", None,
       f"{t}(p,n) at 134 MeV (Flanders thesis / BAPS 17, 787 (1986)): 2-3 angles (0.3-8 deg) for 12-15 states; the "
       "IAS row is not identified in EXFOR (no LEVEL-PROP); read the thesis before use")
      for k, t in ((3, "116Sn"), (4, "120Sn"), (5, "124Sn"))),
)
# high-energy (p,n) on ELM targets in EXFOR that is NOT the IAS (so it is not searched for again): E1664005 90Zr(p,n)
# at 295 MeV (Wakasa et al., PRC 55, 2909 (1997)), the 2.3 MeV 1+ (GT) state, no IAS row; C0134004-C0134018 48Ca(p,n)
# at 134/160 MeV other states (C0134004 = IAS at 160 MeV is in the corpus); C1612002/003 48Ca(p,n) at 160 MeV,
# E-LVL 2.51 and 16.8 MeV (GT), Goodman et al., PRL 45, 699 (1980)
