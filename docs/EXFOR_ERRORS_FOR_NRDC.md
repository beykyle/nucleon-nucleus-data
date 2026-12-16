# EXFOR errors for the NRDC (collected from the stage-4 curation)

This list goes to the NRDC through the coordinator. Each item is handled in nnd by a switch that has its reason.
Nothing is patched silently.

| subentry | error | source | nnd handling |
|---|---|---|---|
| 12844007 | **Repeated block.** The A_y block at EN = 13.9 MeV repeats the EN = 9.97 MeV block point for point (same 24 angles, values and uncertainties); the 9.97 MeV block also duplicates 13635002 (same thesis) except the uncertainty at 70.46 deg (0.056 vs 0.033). The 13.9 MeV values do not match the 13.9 MeV 208Pb analysing powers of 12859002 (Floyd et al., PRC 25, 1682 (1982)). | EXFOR 12844007, 13635002 and 12859002 compared row by row | Dropped (`decisions.EXFOR_ERRORS`). 12859002 is kept. |
| 40617007, 40617008 | **Identical data, wrong sample.** The 92Zr (40617007) and 94Zr (40617008) sigma_tot subentries carry the same 4 points (0.442-0.637 MeV: 12.74, 8.79, 9.52, 8.48 b). The SAMPLE of 40617008 reads `40-ZR-100, ENR=0.922`, which does not match its 94Zr reaction. Neither set can be attributed to its isotope. | EXFOR 40617007 and 40617008 compared point by point | Both dropped (`decisions.EXFOR_ERRORS`). |
| T0108009 | **Energy.** EN is 134.7 MeV, but the Schwandt et al. paper (PRC 26, 55 (1982)) lists 120Sn(p,p) only at 104 MeV (abstract and figures; no 120Sn at 134.7 MeV). The 17 angles and values are identical to T0152006 (Kailas et al., PRC 29, 2075 (1984), EN 103.5 MeV, the paper's "104 MeV"). **Error typo:** the last point's DATA-ERR is 0.0073 mb/sr; T0152006 has 0.073. | Both papers (local collection), EXFOR T0108009 / T0152006 compared row by row (12-10); reviews F and G | Dropped (`decisions.EXFOR_ERRORS`). T0152006 is kept. |
| O0287011–O0287017 | **Angle frame.** The angles are coded `ANG` (lab), but they are the CM images of the paper's 2.5° lab grid. The value frame is CM. | PRC 10, 307 ("2.5 deg steps between 15 and 167.5 deg (lab)"); `evidence/frame_verdicts.tsv` | `kinematics.ANGLE_FRAME` / `VALUE_FRAME` (12-10; review F item 2 added 011, 013, 014, 015 and 017) |
| O0325005 | The 19F values are for the teflon molecule. | σ_R inventory check | Excluded |
| F1089011 | 18O `(P,NON),PAR` is inelastic scattering, not σ_R. | σ_R inventory check | Excluded |
| 40617008 | The SAMPLE code is `(40-ZR-100,ENR=0.922)`, but the text gives Zr-94 at 92.2 %. | EXFOR SAMPLE against the paper text | `COMPOSITION_OVERRIDES` |
| 13569018 | The SAMPLE abundances are 75.53 % / 54.4 %; the paper's Table II gives 72.53 % / 52.4 %. DATA-ERR is implausibly small. | EXFOR SAMPLE against the paper text | The composition comes from the thicknesses. |

## Superseded subentries (STATUS SPSDD)

These are not EXFOR errors; the list is here for completeness. The ELM family drops them (`decisions.SPSDD_DROP_CORPORA`).
EXFOR does not name the superseding subentry for 11256011 and 11256018 (Fossan 1961, C and O σ_tot).

| dropped | superseded by (EXFOR STATUS) | superseding set in the corpus |
|---|---|---|
| 11286004 (12C n el 14.1 MeV) | 11286003 | yes |
| 11287006 (12C n el 6.04 MeV) | 11287003 | yes |
| 21984054 (12C n el 14.2 / 18.2 MeV) | 22188045 | yes |
| 21984089 (16O n el 14.2 MeV) | 22157033 | yes |
| 20302002 (natC sigma_tot) | 20302008 | yes |
| 20559003 (12C n el 8-14.5 MeV, 14 energies) | 22544002 | no |
| 22160002 (12C n el 28.15 MeV) | 22160005 | no |
| 11256011 (natC sigma_tot, Fossan 1961) | not named | — |
| 11256018 (natO sigma_tot, Fossan 1961; a set-aside 16O evaluation entry) | not named | — |
