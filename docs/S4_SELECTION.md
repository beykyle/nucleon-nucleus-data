# Stage-4 selection: drops, flags, additions (D-5 phase 2, items 3–4; for D-7)

Every decision is data in `src/nn_corpora/elm_integral.py`, with its reason; this page lists them for review.
Defaults that wait on Kyle's answers are one-line switches there. Records carry the outcome in `selection`
(`default_use`, `reasons`, `flags`, `evaluation_sets`); nothing is silently filtered.

## Integral sectors (applied in this branch)

| what | where in `elm_integral` | effect |
|---|---|---|
| 10377008 (SiO2 filed as natSi) | `EXCLUDED` | dropped (also no longer matched by exfor_tools 5be41a9) |
| Finlay 13569006/007/015/016 (withheld) | `EXCLUDED` | dropped |
| Dyumin 40585 | `EXCLUDED` | dropped (decision 12) |
| O0325005 (19F: teflon molecule) | `EXCLUDED` | dropped |
| Moxon 22184003 above 5 MeV | `POINT_ENERGY_MAX` | points removed |
| reader-only sets (21096003) | `DROP_READER_ONLY = True` | dropped (open question 4) |
| unknown composition (54 σ_tot, 15 σ_R sets) | `EXCLUDE_UNKNOWN_COMPOSITION = True` | kept, `default_use: false` (open question 1) |
| natural elements with A = 0 (Ca_0, Pb_0, Mg_0, …) | `EXCLUDE_NATURAL_ELEMENT = True` | kept, `default_use: false` until the rxmc composite target exists (RXMC_COMPOSITE_TARGET_DESIGN.md) |
| low energies | `E_FLOOR_MEV` (1 eV), `LEVEL_SPACINGS` (5 D0), `AVERAGING_FRACTION` (5 % of E), `SMOOTH_POTENTIAL` (12C), `RESOLVED_MAX_MEV` (manual overrides, none) | points below the per-target limit not written: 1 eV floor; then the lower of the D0 criterion and the ENDF/B-VIII.1 resolved-range top (`external/resonance_limits.csv`); then `fluctuation.boundary` above (review default b) |
| duplicates: 14203002/003 (= 13766002/003), 22052003 (~ 22072010), 11460003 (⊂ 11460002), E2350003/004 (= E2174002/003) | `EXCLUDED` | dropped, the other member kept and flagged (review default c, bug 4) |
| Mishra 14170002 (0.78 of its partners; digitised, 1991) | `SET_ASIDE` | kept, `default_use: false` (review default d) |
| Renberg O0213009/010: two Cu-absorber cuts per energy | `ROW_SELECT` | the 0-absorber value kept, flagged (review bug 5) |
| 136Xe E2616005 (sum of isotope production: a lower bound) | `ADDED_ERRORS`, `FLAGGED` | acceptance 10 % and charge state 5 % added in quadrature; flagged (review bug 9) |
| Finlay 13569018 (R208 + natural Pb, coded 208Pb) | `COMPOSITION_OVERRIDES`, `FLAGGED` | 208Pb (inferred unfolded by the authors), not natural Pb (review bug 1) |
| enrichments from the entries' text (O0081, O0743 "at least 90 %", C1217 "corrected for impurities") | `ENRICHMENT` | isotopic (review default a) |
| enrichment not found in EXFOR: 13569012, 10468002/005, 13735002, 12215003, 13732002, 10639005, 10817002–005 | `ENRICHMENT_NOT_FOUND` | still `unknown`, excluded by default until the papers are read |
| raw-file search (design §9 step 5) | `integral_curate.raw_reactions` | REACTION fields of subentries the x4i3 index lacks; read from the .x4 file, or reported when x4i3 cannot parse it (BrokenNumberError) |
| Pruitt 14661 normalisation 1 % | `AUTHOR_NORM` | per entry (Kyle 12-09) |
| Lisowski 14825 0.7 %, Bowen 21103 1 % | `AUTHOR_NORM` | the authors' stated systematics |
| inverse kinematics (σ_R(p) of rare isotopes, 136Xe) | sector `proton_reaction_inverse` | `default_use: holdout_only` (decision 1) |
| 232Th, 238U σ_tot | sector `neutron_total_holdout` | `default_use: holdout_only`, 10–300 MeV (`HOLDOUT_*`) |

### 12C σ_tot evaluation set (accepted by Kyle 12-09)

`EVAL_12C_MEMBERS`: Abfalterer 2001 13753007, Finlay 1993 13569003, Pruitt 2020 14661014, Kellie 1979 10888004 **or**
Perey 1972 10377002 + Clement 1970 10122003, Bowen 1961 21103002 (16–118 MeV), Rapp 2012 14349005/006/007 and
Poenitz 1983 12853002 (5–20 MeV). `EVAL_12C_SET_ASIDE`: Uttley 1964 20909002, Liu 2019 32807002/003, Larson 1980
12882003 above 70 MeV; by rule (`EVAL_12C_RULES`): pre-1970 single-point 14 MeV sets and the 40–190 MeV cyclotron
points (members listed in the notebook and in `docs/elm_integral/eval_12c.csv`). The duplicate 14269002#2 no longer
exists as a record: the two Shane pointers are averaged (decision 2). Comparisons: overlapping energies only
(`docs/elm_integral_agreement.md`, last section).

Normalisation: one per-entry uncertainty on every σ_tot set (authors' value where stated, else 5 %; Finlay split by
target as the authors renormalised targets separately). No facility-level terms; `exfor.institute` and
`exfor.facility` are carried as metadata.

Proposals for Kyle, not applied: `PROPOSED_EVAL_16O` (Finlay 13569005 + Larson 12882004 + Perey 10377003 + Schrack
10177002 ≤ 20 MeV; Pruitt 14661010 own group or set aside; Fossan 11256017/018 set aside) and `PROPOSED_EVAL_28SI`
(Finlay 13569009 + Larson 12882006 + Schwartz 10070002 + Weigmann 22072010; one of the duplicate ORELA pairs).

## Angular sectors (recorded here; applied at D-7)

`ANGULAR_SELECTION` (test: every key matches a current record or EXFOR subentry):

| sector | subentry | energies | action | reason (short) |
|---|---|---|---|---|
| elastic_diff_xs | E2211008–012 (Oda 1959, 32S) | all | drop | ≈ 10× below Rutherford at 20° |
| elastic_diff_xs | E2211002–007 (Oda 1959, 28Si) | all | flag | below Rutherford at 20° (0.60–0.82) |
| elastic_diff_xs | E1677002 (Aoki 1996, 28Si) | 12.5, 14.5, 15.5, 16.5 MeV | drop | forward level inconsistent with Cohen 1961, Crawley 1967, Rutherford |
| elastic_diff_xs | E1677002 | 20.5 MeV | flag | back angles flatten at σ/σ_R ≈ 2.5 (for Kyle) |
| charge_exchange | C2615004 (Wong 1971, 14C) | 7.2–13.3 MeV | drop | resonance/compound-dominated, outside the direct model's scope |
| charge_exchange | T0112003 (Hansen 1983, 197Au) | 27 MeV | add, hold-out, odd-A | IAS peak (PAR,DA; LEVEL-PROP IAS-NUMB=0) |
| charge_exchange | T0112004 (Hansen 1983, 209Bi) | 27 MeV | add, hold-out, odd-A | IAS peak (PAR,DA; IAS-NUMB=0) |

Hansen T0112: 181Ta (002), 232Th (005), 238U (006) not used (deformed); its (p,p) 007/008 not used (actinide
elastic excluded). Caveat for Kyle: both added sets are CAJaD scans of figures; EXFOR gives DATA-ERR only at the 4
back angles, the 11 (Au) / 12 (Bi) forward points carry only the stated reader uncertainty (15 %, 14–19 %), which
the author-error rules would drop. Proposal: keep them hold-out-only with the reader uncertainty as their error,
or restore the authors' errors from PRC 28, 1934.

Angular data in inverse kinematics (F0818002, 18O(p,p) at 43 MeV/A): dropped by the angular route
(`DROP_INVERSE_KINEMATICS_ANGULAR = True`, open question 4).
