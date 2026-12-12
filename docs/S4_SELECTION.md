# Stage-4 selection: drops, flags, additions (D-5 phase 2, items 3–4; for D-7)

Every decision is data in `src/nn_corpora/decisions.py`, with its reason; this page lists them for review.
Defaults that wait on Kyle's answers are one-line switches there. Records carry the outcome in `selection`
(`default_use`, `reasons`, `flags`, `evaluation_sets`); nothing is silently filtered.

## Integral sectors (applied in this branch)

| what | where in `decisions` | effect |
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
| inverse kinematics (σ_R(p) of rare isotopes, 136Xe) | corpus `elm_test`, sector `proton_reaction_inverse` | `out_of_domain: inverse-kinematics` (Kyle 12-10; was `holdout_only`, decision 1) |
| 232Th, 238U σ_tot | corpus `elm_test`, sector `neutron_total` | `out_of_domain: deformed`, 10–300 MeV (`HOLDOUT_*`; Kyle 12-10, was sector `neutron_total_holdout`) |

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

## Review B fixes and Kyle's 12-10 decisions (applied in this branch)

These supersede rows above where they differ. Switches in `decisions` (each one line).

| what | where | effect |
|---|---|---|
| composition (Kyle 12-10) | `EXCLUDE_NATURAL_ELEMENT = False`, `EXCLUDE_ENRICHED_BELOW_ISOTOPIC = False` | every known mixture (natural, enriched, natCa, natC/natO) `default_use: true` with its composition weights; only `unknown` excluded. Composite-target support (rxmc) is required for every record with more than one isotope (D-7, B2) |
| `composition.weights` (review B 2) | library `min_fraction = 0`, `remainder="error"`; calibration `CALIBRATION_MIN_FRACTION = 0.01`, `remainder="natural"` | sums > 1 raise; partial listings raise or are filled with the unlisted isotopes in natural proportions, recorded (`filled`, `filled_fraction`); rounding within 0.2 % noted |
| natural Ca (review B 7) | `NATURAL_CA_AS_40CA = True` | natCa written next to 40Ca (`natural_target`, natural composition); False writes `Ca_0` |
| 10896002, 40617008, 13569018 (review B 3, 4, 8) | `COMPOSITION_OVERRIDES` | >99.5 % 206Pb (METHOD); 94Zr 92.2 % (EXFOR codes Zr-100: design §10 N11); 208Pb by matched compensating samples, +0.1 % unfolding in the normalisation (Finlay p. 238) |
| paper enrichments (Kyle 12-10) | `COMPOSITION_OVERRIDES` | Guenther 10468002/005 (Table I), Carlton 10639005 (98.4 %), Fowler 12215003 (99.75 %); Finlay 13569012 still unknown (no number in the paper); Rapaport 10817002–005 unknown until the paper is read |
| ORELA 208Pb 13735002, 13732002 (Kyle 12-10) | `COMPOSITION_OVERRIDES`, `COMPOSITION_NORM`, `FLAGGED` | assumed ≥ 99 % 208Pb, used, flagged `assumed_enrichment`, 0.1 % composition systematic (natPb/208Pb corpus ratio) |
| global floor (pending Kyle) | `RAISE_E_FLOOR_TO_10KEV = True` | 10 keV instead of 1 eV |
| heavy low-energy limits (Kyle 12-10) | `HEAVY_LIMIT_FROM_CALIBRATION_AVERAGING`, `HEAVY_AVERAGING_WIDTH_MEV = 0.5` | cut only where I = 0.5 MeV covers fewer than 5 D0 (no heavy target): the floor; ENDF resolved top and `fluctuation.boundary` kept as flags in `regions.limit_details` |
| light limits (review B 6) | `RESOLVED_MAX_MEV[16O] = 4.5`, `LRU0_AS_STRUCTURE` (18O 3.15 MeV), `EXCLUDED_BANDS_MEV[12C] = 2.08–4.5` | bookkeeping: light windows start at 10–14 MeV |
| Rapp 14349007 (review B 9) | `DEFAULT_USE_E_RANGE` | `selection.default_use_e_range_MeV = [0.8, null]`: a point range for the reader |
| 12C evaluation labels (review B 10) | `EVAL_12C_MEMBERS`, `EVAL_12C_ALTERNATIVES`, `EVAL_12C_CYCLOTRON_BEFORE = 1980` | Larson 1980 member below 70 MeV with `set_aside_e_range_MeV`; Kellie vs Perey + Clement labelled; the cyclotron rule is pre-1980 (Franz 1988, Gordon 1983, Zanelli 1986 not caught) |
| raw-file search (review B 5), year parser (11), hold-out regions (12) | `integral_curate` | pointered REACTION seen (Junghans 23755003–005 found; x4i3 cannot read them, design §10 X11); YYMMDD, 2-digit years, EXP-YEAR; hold-out regions use the neutron_total keys |
| Hansen T0112003/004 (review B 13, Kyle 12-10) | `ANGULAR_ERRORS`, `integral_curate.reader_point_errors` | authors' errors (PRC 28, 1934, p. 1935; Figs. 8, 9): 10 % below 90°, DATA-ERR or 35 % beyond, + dσ/dθ × 1.9°; 10 % normalisation; applied at D-7 |
| high-energy (p,n) IAS (D-6) | `PN_HIGH_ENERGY` | candidates for D-7 after the D-6 model checks (see the D-6 note in the handover) |
| Rapaport 10817002–005 (Kyle 12-10) | `COMPOSITION_OVERRIDES` | NPA 341, 56 (1980), p. 57: 'enrichment greater than 90 %': isotopic (lower bound 0.90), used |
| 16O, 28Si evaluation sets (Kyle 12-10) | `EVAL_SETS` | labels as for 12C. 16O: Finlay, Larson 12882004, Perey 10377003, Schrack 10177002 ≤ 20 MeV; Fossan set aside. 28Si: Finlay, Larson 12882006, Schwartz, Weigmann 22072010, Harvey 13766002/003 (13766003 +3.4 % vs Finlay: flagged). Offsets: `docs/elm_integral/eval_16o_28si.md` |
| Pruitt water samples 14661010 (16O), 14661009 (18O) (Kyle 12-10) | `NORM_COMPONENTS` (empty), `WATER_TERM = None`, `FLAGGED` | used with the entry term `14661` (1 %) only; the offset against the 16O members is -5.6 %, larger than the paper's 2-3 % (p. 6, Fig. 8), so by Kyle's rule no water term is applied: flagged, pending Kyle. Every record carries `normalization_components` (one per group; a shared group name correlates) |
| Pruitt 14661 above 100 MeV (Pruitt PRC 102, 034601, read 12-10) | `ENERGY_SYSTEMATIC` | 0 at 100 MeV, linear to 9 % at 300 MeV, in y_err and `y_err_sys_point` (correlated within the set); sized from the corpus: Pruitt natC/natSn/natPb/natNi vs Finlay/Abfalterer fall 7–10 % below their 5–50 MeV level at 250–300 MeV (paper: ~5 %) |
| Pruitt run configurations | `RUN_CONFIGURATION` | `run_configuration` metadata: `14661/sn_o` (Sn, O, water; 2554 cm, 228.1 ns), `14661/ni_rh` (2709 cm, 159.7 ns); C and Pb not stated |

## Review C interim fixes (12-10; each a one-line switch)

| what | where | effect |
|---|---|---|
| 208Pb 10 keV–1.5 MeV | `DEFAULT_USE_E_RANGE_BY_TARGET` | written, not used by default (`default_use_e_range_MeV = [1.5, null]`): the ORELA sets differ 23 % at 0.51 MeV at I = 0.5 MeV; until the I(E) = f·E diagnostic. Other heavy limits unchanged |
| D0 fallback (48Ca) | `D0_FALLBACK_NEAREST_EVEN_EVEN` | nearest-A even-even isotope of the element with a RIPL-3 D0 (48Ca → 44Ca, 24.1 keV), unscaled, recorded in `limit_details.D0_fallback`; no level-density scaling assumed |
| Pruitt water 14661010, 14661009 | `PRUITT_WATER_HOLDOUT` (`SET_ASIDE`) | `default_use: false` until Kyle decides: −4 to −5 % vs Finlay at 20–100 MeV (5–20: 0.941, 20–100: 0.962, 100–300: 0.951) |
| Pruitt > 100 MeV drift | `PRUITT_HIGH_E_FRACTION = 0.09` (alternative 0.05, the paper), `ENERGY_SYSTEMATIC_AS_SHAPE_ONLY` | only a correlated shape component `<run configuration>/high_energy_drift` in `normalization_components` (`kind: shape`); not in y_err |
| Harvey 13766002 / 003 | `NORM_GROUP_BY_SUBENTRY` | separate normalisation groups (different runs and thicknesses) |
| C0136002 forward points (0.30°, 4.05°) | `ANGULAR_MISSING_ERRORS` | D-7 rule: the set's median relative ERR-S, flagged |
| Finlay 13569012 | `QUALITY_EXCLUDED`, `AUTHOR_NORM` 3 % | `default_use: false` (Kyle 12-10: excluded, renormalised + composition unknown; was hold-out shape-only) |
| Finlay 13569010 | `FLAGGED` | caveat: "corrected for uncertain isotopic composition" (+2 %), read under the ≥ natural rule |
| D-2 split v2 | `nn_corpora.split` | superseded (Kyle 12-10): no split in nnd; the anchors are `decisions.CORE`; records carry group / stratum metadata (docs/RECORD_SCHEMA.md) |

## Kyle 12-10 (late) decisions A–K (each a switch in `decisions`, last section; details and audit in `docs/S4_ISOTOPE_CODED_REPORT.md`)

| what | where | effect |
|---|---|---|
| A. isotope-coded samples, no stated composition | `ISOTOPE_CODED_FLAG_RULE`, `ISOTOPE_CODED`, `ISOTOPE_CODED_KEEP_ABUNDANCE = 0.98` | the ≥ natural-abundance rule is gone; every such record is flagged (`isotope_coded_no_stated_composition`) and decided per record from its paper / EXFOR text: natural → X_0; stated assay → weights; paper silent and abundance ≥ 98 % → coded isotope (12C, 16O, 232Th, depleted U); otherwise unknown (excluded). Records not in the table: unknown |
| B. no double correction | `AUTHOR_CORRECTED`; `composition.composition_corrected_by_authors` (every record) | Pruitt 64Ni 14661006, Finlay 40Ca 13569010 (3 % normalisation), Laptev 208Pb 41517005, Schellenberg 18O 21171004 (and the audit's additions): pure isotope, never weighted; the measured assay kept as `measured_sample_isotopes` |
| C. natural samples in X_0 files | `NATURAL_IN_OWN_FILE`, existing `X_0` naming (EXFOR A = 0) | ELM / ELM-light integral sectors write C_0, O_0, Ca_0, Pb_0, ... (as every other corpus); natural Ca no longer 40Ca; 12C / 16O / 28Si evaluation labels cover both files; natural U hold-out → U_0 (Th mononuclidic → 232Th) |
| D. Pruitt water 14661010 / 009 | `PRUITT_WATER_HOLDOUT = False`, `NORM_COMPONENTS` | training; scale components `14661` 1 % + `14661/water` 5 % |
| E. high-energy drift | `ENERGY_SYSTEMATIC`, `DRIFT_GROUP`, `HIGH_E_DRIFT_FRACTION = 0.09` | zero-mean shape modes (0 at 100 MeV → 9 % at 300 MeV): one per Pruitt run configuration and one shared by Finlay 13569 + Abfalterer 13753 (`lanl_analog/high_energy_drift`); never in y_err |
| F. self-shielding | `SELF_SHIELDING*`, `integral_curate.sample_thickness`, `self_shielding` | `sample_thickness` (atoms/b or "not stated") on every σ_tot record; shape component `<sub>/self_shielding` = τ(E)·s(E) below 3.26 MeV (s from Perey natNi thin/thick; τ = ln 2 if unstated); thicker samples of an entry not used below 3.26 MeV (`THIN_PREFERRED_MIN_EXCESS`) |
| H. per-set low-E systematics | `LOW_E_SET_SYSTEMATIC` | Harvey 13732002 10 % below 1.5 MeV, Johnson 10721002 8 % below 2.5 MeV (zero-mean shape, step) |
| I. defaults | `CALIBRATION_MIN_FRACTION = 0.001`, `FLUCTUATION_THRESHOLD = 0.05`, `E_LOW_TABLE`, `split.ANCHOR_ENTRIES` += 13735 | per-target E_low (averaging REPORT, f = 0.05) is `default_use_from_MeV`; points written from E_low / 2 (±1 factor-2 bin); 40Ca 2.56 MeV; targets without a value: 5 D0 / f, ENDF top, then fluctuation above 5 % as the default-use limit |
| J. RIPL-3 D0 | `scripts/make_resonance_limits.py`, `external/resonance_limits.csv` | D0 from Nook 7a911c5 `data/ripl3/resonances/resonances0.dat` (md5 in the header); the TALYS value kept as `D0_talys_eV`; only difference 115Sn (TALYS 46 eV, none in RIPL-3) |
| K. x4i3 | — | waiting for Kyle's fork; nothing patched |

## Kyle 12-11 decisions (each a switch in `decisions`, section "Kyle 12-11")

| what | where | effect |
|---|---|---|
| (a) core is curated | `CORE`, `CORE_CRITERIA`; `docs/elm_integral/core_scan.md` (the scan script deleted 12-12) | core is a best-judgement list ("what we don't want to miss in our model"), each subentry with its reason; no automatic threshold. `core_scan.py` only lists unique-coverage candidates (`docs/elm_integral/core_scan.md`) |
| (b) Pruitt 14661 core | `PRUITT_CORE`, `PRUITT_CORE_SUBENTRIES` | every used subentry in elm / elm_light: 64Ni 006, 112Sn 004, 124Sn 003, 18O 009 (unique isotopic σ_tot at higher energies), natNi 008, natSn 002, natPb 015, natO 010 (water term), natC 014 (already a 12C evaluation member; that reason kept); never elm_test |
| (c) deformed = rotor | `ROTOR_R42_MIN = 2.9`, `NATURAL_ROTOR_MIN_FRACTION = 0.10`, `ROTOR_RULE_CORPORA = ("elm",)`, `DEFORMED_BY_ROTOR_RULE`; `nn_corpora.rotor`; `external/rotor_table.csv` (`scripts/make_rotor_table.py`) | R4/2 = E(4+₁)/E(2+₁) from RIPL-3 discrete levels (ENSDF 2021 cut; Nook 7a911c5 `data/ripl3/levels`; first level whose ENSDF string is 2+ / 4+). `DEFORMED_TARGETS` (elm → elm_test) now follows the rule: natural Sm only (152Sm 3.009 + 154Sm 3.255 = 49.5 % of the atoms). 232Th 3.284, 238U 3.303 (and natural Th / U) are rotors (the separate actinide query). natNi (max 1.99) and natMo (max 2.12) stay in elm; every elm isotope ≤ 2.31, every isotope of the elm natural elements but Sm ≤ 2.53 (130Ba). Kyle 12-11 (second set): the rule REPLACES the β2 cut (`spec.ELM_DOMAIN_RULE = "rotor"`; `"beta2"` restores it): 42Ca (1.81), 44Ca (1.97), 148Sm (2.15) are elm targets in every sector with data (`elm_evaluation.EXCLUDED_TARGETS` empty; (p,n) IAS 42Sc g.s., 44Sc 2.779 MeV, RIPL-3). elm_light is not ruled (light nuclei "deformed or not", Kyle 11-10, 12-11): 12C (2.996) and 24Mg (3.012) stay, flagged `rotor_R42` (`ROTOR_FLAG_ELM_LIGHT`, `ROTOR_FLAG_NOTES`) |
| E_low refresh | `E_LOW_REFRESH_1211`, `E_LOW_TABLE`, `NATCA_AT_40CA_VALUE = False`; `E_LOW_WRITE_CUT` (scratch build only) | table refreshed on a build that writes every point to the floor (`docs/elm_integral/e_low_refresh_1211.md`): 206Pb 0.754 → 1.28 and natZr 0.471 → 0.64 (the 12-10 values were write-cut artefacts), natCa 2.56 (Kyle 12-11: `NATCA_AT_40CA_VALUE = True`; its own group gives 5.12), 40Ca 2.56 (the walk itself now, and Kyle's ~2.5), the rest unchanged |
| Dicello 40Ca flags | `CURATION_FLAGS`, `DICELLO_ERR3_NOTE`, `extra_flags` (curation.flags) | O0253017 (40Ca(p,p) 10–22 MeV) and O0341003 (its 40Ca σ_R companion; O0341002, 12C, not flagged): `compound_elastic_check` (CE likely important below ~16 MeV; recheck beyond TALYS defaults) and `low_E_sharp_surface` (authors need a ≈ 0.3–0.5 fm surface at low E). ERR-3 (25 % of the C/O forward-angle correction, < 30° lab) is in the authors' relative errors, not in EXFOR's O0253017; ≲ 0.1–0.3 % of σ: documented, no numeric change |
| E1667 duplicates | `elm.SUBENTRY_DROPS`, `elm_curate.drop_subentries` (replaces `MEASUREMENT_DROPS`) | Jon et al. (p,n) IAS at 35 MeV is in EXFOR twice per Ca target: keep the authors' 2008 tables (E1667012 42Ca, 013 44Ca, 014 48Ca), drop the 2000 NRDF versions (015, 016, 017). The old index rule dropped the 2008 tables; 016 does not parse and took 013 with it. 48Ca: E1667017 → E1667014 (Kyle 12-11) |
| C0132008 | `PN_HIGH_ENERGY` | 42Ca(p,n) IAS (42Sc g.s.) at 135 MeV recorded as a D-6 candidate (same parse ambiguity as C0132009–011; not written) |
| 148Sm 40302010 | `ISOTOPE_CODED` | reviewed exclusion: Dyumin 1973, same sample text as 40302009, no enrichment stated, 148Sm 11.25 % natural |
| 44Ca E_low | `E_LOW_TABLE[(44, 20)] = 2.94` | averaging method on Foster 10047103 (the only 44Ca σ_tot): 2.56–5.12 MeV bin 3.3 ± 1.0 % passes, walk reaches the data start, raised to the first edge-trimmed average. 148Sm 10615002 (27 points) takes the fallback (used from 0.745 MeV); 42Ca has no σ_tot |
| Bane O0440002 / 004 | `author_errors.DROP_FLAGGED` | 42Ca / 44Ca(p,p) 22.85 MeV, CAJaD curves with reader-only errors, paper not checked: dropped as for the other reader-only sets |
