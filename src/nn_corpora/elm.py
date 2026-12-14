"""The ELM corpus: curation decisions ported from the ELM notebooks.

Unlike KDUQ, CHUQ and Test, the ELM corpus is not defined by a table of subentries.
It is a query -- every EXFOR data set for elastic nucleon scattering on a set of
near-spherical targets in a given energy window -- followed by a long sequence of
human judgements: entries excluded as duplicates or as lacking uncertainties, parses
repaired by naming the right uncertainty columns, and individual points corrected for
apparent transcription errors.

Those judgements are the corpus. They are collected here as data, with the reasons
recorded in the ELM notebooks preserved verbatim, so that the notebooks in
``notebooks/elm/`` read as a curation record rather than a wall of edits.

Source: ``~/elm/elm_data/curate_elastic_dataset_from_exfor.ipynb``,
``curate_Ay_from_exfor.ipynb`` and ``curate_pn_from_exfor.ipynb``.
"""

from __future__ import annotations

from dataclasses import dataclass

# ---------------------------------------------------------------------------
# Entries excluded, with the reason recorded in the notebooks
# ---------------------------------------------------------------------------

EXCLUDED_PP_ABSOLUTE: dict[str, str] = {
    "E0120": "no uncertainties reported",
    "C0078": "redundant, huge uncertainties",
    "E0795": "duplicate, no uncertainties",
    "O0032": "duplicate to E0166 and E0249",
    "E0249": "duplicate to E0166 and O0032",
    "O0253": "duplicate to the ratio to Rutherford from the same entry",
    "C3000": "no uncertainties",
    "E0904": "no uncertainties",
    "C1019": "old and in poor agreement with other measurements due to normalization, "
             "but no normalization uncertainty given",
    "O0553": "ratio to Rutherford does not go to 1 at low angle",
    "O0166": "ratio to Rutherford does not go to 1 at low angle",
    "C0081": "apparent mistranscriptions",
    "T0289": "no uncertainties",
}

EXCLUDED_PP_RUTHERFORD: dict[str, str] = {
    "O0490": "no uncertainties",
    "E0120": "no uncertainties",
    "O0432": "no uncertainties",
    "C3001": "no uncertainties",
    "E1846": "no uncertainties",
    "C1397": "no uncertainties",
    "C1019": "old and in poor agreement with other measurements due to normalization, "
             "but no normalization uncertainty given",
    "O0553": "ratio to Rutherford does not go to 1 at low angle",
    "O0166": "ratio to Rutherford does not go to 1 at low angle",
    "O1199": "angles in EXFOR are systematically offset compared to the figures in the "
             "paper (lab vs CM angle?)",
    "O0169": "no uncertainties",
    "F0733": "no uncertainties",
    "O0300": "no uncertainties",
    "O1825": "no uncertainties",
    "T0289": "no uncertainties",
    "O0581": "no uncertainties",
    "O01240": "no uncertainties",
    "E0904": "no uncertainties",
}

EXCLUDED_NN: dict[str, str] = {
    "14317": "duplicate",
}

EXCLUDED_PN: dict[str, str] = {
    "T0162": "dominated by Gamow-Teller strength, not the isobaric analog state",
}

#: proton analysing powers (48Ca: E0249 and O0032 are kept for Ay, though excluded from the cross sections, where they
#: duplicate E0166)
EXCLUDED_PP_AY: dict[str, str] = {
    "E0773": "duplicate",
    "E0904": "no uncertainties",
}

# ---------------------------------------------------------------------------
# Uncertainty-column assignments read from each entry's ERR-ANALYS text
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ParseRecipe:
    statistical: tuple[str, ...]
    systematic: tuple[str, ...] = ()
    treatment: str = "independent"

    @property
    def parsing_kwargs(self) -> dict:
        return {
            "statistical_err_labels": list(self.statistical),
            "statistical_err_treatment": self.treatment,
            "systematic_err_labels": list(self.systematic),
        }


PARSE_RECIPES: dict[str, ParseRecipe] = {
    "C0624": ParseRecipe(("DATA-ERR",), ("ERR-SYS",)),
    "O0211": ParseRecipe(("DATA-ERR", "ERR-T")),
    "O0253": ParseRecipe(("ERR-1", "ERR-DIG"), ("ERR-2",)),
    "O0302": ParseRecipe(("DATA-ERR1", "ERR-DIG"), ("DATA-ERR2",)),
    "O0287": ParseRecipe(("DATA-ERR",), ("ERR-1",)),
    "O0552": ParseRecipe(("DATA-ERR", "ERR-T")),
    "O0142": ParseRecipe(("ERR-T",), ("ERR-1",)),
    "O0208": ParseRecipe(("ERR-2",), ("ERR-1",)),
    "O0382": ParseRecipe(("ERR-T", "DATA-ERR")),
    "T0101": ParseRecipe(("DATA-ERR",), ("DATA-ERR1",)),
    "O0389": ParseRecipe(("ERR-2",), ("ERR-1",)),
    "O0124": ParseRecipe(("DATA-ERR1",)),
    "O0328": ParseRecipe(("ERR-1", "ERR-DIG"), ("ERR-2", "ERR-3")),
    "D0289": ParseRecipe(("ERR-S", "ERR-DIG"), ("ERR-1", "ERR-2")),
    "F1173": ParseRecipe(("DATA-ERR2", "ERR-DIG")),
    "10633": ParseRecipe(("DATA-ERR1",), ("DATA-ERR2",)),
    "12701": ParseRecipe(("DATA-ERR1",), ("DATA-ERR2",)),
    "22987": ParseRecipe(("ERR-S",), ("ERR-1", "ERR-2")),
    "10867": ParseRecipe(("ERR-T",), ("ERR-1",)),
    "C0134": ParseRecipe(("ERR-S",), ("ERR-SYS",)),
    "O0178": ParseRecipe(("ERR-T", "DATA-ERR"), ("ERR-1",)),
    "O0090": ParseRecipe(("DATA-ERR",), ("ERR-T",)),
    "O0138": ParseRecipe(("+ERR-T", "-ERR-T"), treatment="sum"),
}

# ---------------------------------------------------------------------------
# Point-level corrections made after inspecting the plotted data
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class PointFix:
    """A single data point rescaled, with the evidence (the EXFOR value against its neighbours)."""

    entry: str
    quantity: str
    target: tuple[int, int]
    measurement_index: int
    point_index: int
    factor: float
    note: str
    scale_uncertainty: bool = True


POINT_FIXES: tuple[PointFix, ...] = (
    # factor-10 slips: the EXFOR value is ten times off its neighbours on a smooth angular distribution
    PointFix("12701", "dXS/dA", (208, 82), 1, 1, 10.0,
             "18.1 deg point increased by a factor of 10 (transcription slip: EXFOR's 25.6 mb/sr lies far below "
             "its neighbours, 469 at 15.1 and 284 at 21.1 deg; its uncertainty, 22.8 mb/sr, is already on their "
             "scale and is kept)", scale_uncertainty=False),
    PointFix("O0142", "dXS/dA", (208, 82), 0, 3, 0.1,
             "26 deg point decreased by a factor of 10 (transcription slip: sigma/sigma_R 5.58 in EXFOR, ten times "
             "its neighbours, 0.638 at 24 and 0.438 at 28 deg)"),
    PointFix("O0157", "dXS/dA", (208, 82), 0, 0, 0.1,
             "7.87 deg point decreased by a factor of 10 (transcription slip: sigma/sigma_R 9.77 in EXFOR at the most "
             "forward angle, against 1.32 at 8.56 and 1.29 at 10.6 deg)"),
    PointFix("O0211", "dXS/dRuth", (208, 82), 0, -12, 0.1,
             "90.0 deg point decreased by a factor of 10 (transcription slip: sigma/sigma_R 0.300 in EXFOR, against "
             "0.0658 at 87.9 and 0.0493 at 93.0 deg)"),
    PointFix("C2174", "dXS/dA", (120, 50), 0, 8, 10.0,
             "55.4 deg point increased by a factor of 10 (transcription slip: sigma/sigma_R 0.0636 in EXFOR, a tenth "
             "of its neighbours, 0.329 at 50.4 and 0.472 at 60.4 deg)", scale_uncertainty=False),
    # O0393005: Greenlees et al., PRC 3, 1231 (1971), p + 64Ni at 9.69 MeV: EXFOR's 2.86E+02 mb/sr at 50.7 deg
    # (sigma/sigma_R 0.852 between 0.678 at 48.2 and 0.503 at 53.2 deg, ~15 sigma off the smooth trend) is read as a
    # transcription slip for 1.86E+02 (0.554, on the trend and on the 11.0/11.7/12.0 MeV sets at 0.55-0.56). Inferred,
    # so its uncertainty is set to 10 % (UNCERTAINTY_PATCHES). Index 14 is the raw row of 50.7 deg (no blank row precedes it).
    PointFix("O0393", "dXS/dA", (64, 28), 0, 14, 186.0 / 286.0,
             "50.7 deg point corrected from 286 to 186 mb/sr (inferred transcription slip: sigma/sigma_R 0.852 between "
             "0.678 at 48.2 and 0.503 at 53.2 deg, ~15 sigma off the smooth trend; 186 gives 0.554, on the trend and "
             "on the 11.0-12.0 MeV sets)"),
)

@dataclass(frozen=True)
class UncertaintyPatch:
    """An uncertainty absent from EXFOR, or misprinted there, supplied from the original publication or the
    neighbouring points.

    Scoped to a single subentry. The original notebooks index into a per-entry list of
    measurements that spans several targets, so a patch written for one isotope would
    otherwise be applied to every isotope the entry measured -- overwriting perfectly
    good uncertainties elsewhere. `measurement_index` counts within this subentry.
    `point_index` of None patches every point whose uncertainty is missing.
    """

    subentry: str
    quantity: str
    measurement_index: int
    point_index: int | None
    value: float
    note: str

    @property
    def entry(self) -> str:
        return self.subentry[:5]


#: 10817007: 118Sn, "this one looks like it is just missing a data point" -- the
#: original flags (entry 1, measurement 1) of entry 10817, which is subentry 10817007.
#: C0134004: read off Fig. 5 of Phys. Rev. C 31 (1985) 1147, where "the markers used are
#: larger than the error bars for the points with missing error"; set conservatively to
#: about the size of the first reported one.
#: O0393007: Greenlees et al., PRC 3, 1231 (1971), p + 90Zr at 9.7 MeV: ERR-T at 88.0 and 90.5 deg is 0.15 and
#: 0.14 mb/sr on 89.4 and 81.2 mb/sr (0.17 %), where the other 55 points carry 1.3-2.1 % (83 deg 1.9 %, 93 deg
#: 1.8 %): a decimal slip for 1.5 and 1.4 mb/sr (1.7 %). Indices are rows of the raw subentry, which here still
#: include the 85.5 deg row with no cross section (it is Ay's, removed later by elm_curate.drop_other_pointers_rows);
#: values in b/sr, the units at this step.
UNCERTAINTY_PATCHES: tuple[UncertaintyPatch, ...] = (
    UncertaintyPatch("10817007", "dXS/dA", 1, 7, 3.0e-4,
                     "single missing uncertainty supplied by interpolation from its "
                     "neighbours"),
    UncertaintyPatch("C0134004", "dXS/dA", 0, None, 3.0e-5,
                     "missing uncertainties set to the size of the first reported one, "
                     "read from Fig. 5 of Phys. Rev. C 31 (1985) 1147"),
    *(UncertaintyPatch("O0393007", "dXS/dA", 0, i, err,
                       f"uncertainty at {theta:g} deg corrected from {printed:g} to {err * 1e3:g} mb/sr: EXFOR's "
                       f"ERR-T there (0.17 %) is a decimal slip; the neighbouring points carry 1.6-1.9 %")
      for i, theta, printed, err in ((28, 88.0, 0.15, 1.5e-3), (29, 90.5, 0.14, 1.4e-3))),
    UncertaintyPatch("O0393005", "dXS/dA", 0, 14, 1.86e-2,
                     "uncertainty at 50.7 deg set to 10 % of the corrected 186 mb/sr: the value is an inferred "
                     "correction of EXFOR's 286 mb/sr (the scale step before this one)"),
)

#: 144Sm: the two 65 MeV data sets, published by the same author in consecutive years,
#: are the same data at different normalizations. Take the normalization from the later
#: (E0904) and the uncertainties from the earlier (O0032), which E0904 lacks.
UNCERTAINTY_TRANSPLANT = {
    "target": (144, 62),
    "quantity": "dXS/dA",
    "into": "E0904",
    "from": "O0032",
    "note": "the two 65 MeV data sets, published by the same author in consecutive "
            "years, are the same data at different normalizations; the normalization is "
            "taken from the later E0904 and the uncertainties from O0032, which E0904 "
            "does not report",
}

#: Entries reporting lab-frame angles, converted to the CM frame during munging.
LAB_ANGLE_ENTRIES = {"O0090": "Batty et al. report lab-frame angles"}

#: 208Pb (p,n): D0049 (Carlson) reports the analog-state excitation energy differently
#: from modern compilations, so its excitation-energy window is widened.
WIDE_IAS_WINDOW_ENTRIES = {
    "D0049": ("Carlson data are older and report the isobaric analog state excitation "
              "energy differently from modern compilations"),
}
WIDE_IAS_WINDOW = 0.5

#: subentry -> reason: duplicate versions removed after the query (elm_curate.drop_subentries). E1667 (Jon et al.,
#: PRC 56, 900 (1997), (p,n) IAS at 35 MeV) holds each Ca target twice: the authors' table recompiled in 2008 (E1667012
#: 42Ca, 013 44Ca, 014 48Ca; ANG-CM, DATA-CM, DATA-ERR; data from H. Orihara) and the 2000 NRDF conversion (015, 016,
#: 017; DATA with +-DATA-ERR). The old rule (drop the entry's measurement 0 as "duplicate/blank") removed the 2008 tables,
#: which are not blank, and E1667016 does not parse ("Invalid x data!"), which took 013 with it for 44Ca. Kyle 12-11:
#: keep the 2008 tables, drop the NRDF duplicates (48Ca: E1667017 -> E1667014)
SUBENTRY_DROPS: dict[str, str] = {
    s: (f"E1667 2000 NRDF duplicate of the authors' 2008 table {k} (the 2008 tables are kept)")
    for s, k in (("E1667015", "E1667012"), ("E1667016", "E1667013"), ("E1667017", "E1667014"))}

#: The floor below which a reported uncertainty is treated as absent, per quantity.
#: Looser for the dimensionless analyzing power than for cross sections.
MIN_STAT_ERR = {"dXS/dA": 1.0e-9, "dXS/dRuth": 1.0e-9, "Ay": 1.0e-3}
