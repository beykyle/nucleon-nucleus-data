# Record schema (version 2)

Every corpus is `data/<corpus>/<sector>/<Target>.json`: a list of records, one per measurement (a data set at one
incident energy for angular data; a data set over energy for the integral sectors), plus `<sector>.bib`, the corpus's
`manifest.json` (`"schema_version": 2`, versions, counts) and `excluded.json` (the data sets left out; docs/CHAIN.md).
Records do not carry the schema version. `tests/test_docs.py` checks that every top-level field found in `data/` is in
this document.

Records extend what `exfor_tools` writes (`Distribution.to_dataframe`), so files stay readable by
`AngularDistribution.from_dataframe` and `EnergyDistribution.from_dataframe`.

## Every corpus

| field | meaning |
|---|---|
| `type` | `ECS` (dσ/dΩ in b/sr: neutron elastic, (p,n)), `ECS_Rutherford` (ratio to Rutherford: charged-projectile elastic, always, whatever EXFOR reports), `APower` (analysing power), `CS` (σ_tot, σ_R in b) |
| `EXFORAccessionNumber` | the EXFOR subentry (8 characters) |
| `source` | the citation |
| `corpus`, `sector` | where the record lives, so files can be recombined |
| `projectile` | `"neutron"` or `"proton"` |
| `target` | the target, `"Ca-40"`; `"Ca-0"` for a natural target |
| `energy`, `energy_err`, `energy_units` | incident lab energy of an angular record (MeV) |
| `x_units`, `y_units` | `CM-degrees` / `MeV`; `b/sr`, `no-dim`, `b` |
| `data` | the points (below) |
| `flag_notes` | with `data.flag`: what each flag value means (the BIB keyword FLAG), keyed by the value as text (`"1"`) |
| `notes` | provenance remarks no step carries: natural targets, EXFOR reassignments and substitutions, frame verdicts, "derived from" / "copied from" lines |
| `chain` | how the record was made: the steps from the EXFOR read to the record (docs/CHAIN.md) |
| `summed_excitation_max_MeV` | only on quasi-elastic records (EXFOR `SCT`, summed below an upper bound on the residual's excitation, or over the levels it lists): that bound, or the highest level. The published corpora count them as elastic; a consumer may filter on it |
| `inelastic_contamination` | only on records that may include inelastic scattering (docs/METHODS.md, Inelastic contamination): `category` (A: `SCT` below a bound; B: `SCT` over listed levels; C: the EXFOR text or supplement says so; D: an unresolved first excited state below 150 keV), `levels_MeV` (the excited levels involved, or null if unknown), `basis` (why), `evidence` (a list of `source`, `quote`: EXFOR text verbatim). A note repeats it. `kduq_evaluated` leaves these records out |
| `norm_group`, `normalization_components` | angular records of the ELM corpora (elastic dσ/dΩ and σ/σ_R, A_y, (p,n), and their `_direct` copies): the shared normalisation group and its `scale` components, as on the integral records below (docs/METHODS.md, Normalisation groups of angular records) |
| `value_frame_unresolved` | EXFOR codes the values with `ANG-CM` but neither the entry nor the paper settles their frame: they are taken as CM, and this gives why (verdicts: `evidence/frame_verdicts.tsv`) |

`data`:

| field | meaning |
|---|---|
| `x`, `x_err` | CM angle (deg) or lab energy (MeV) |
| `y`, `y_err` | the values and their per-point uncertainty (the total the curation uses) |
| `systematic_normalization_error` | the fractional, fully correlated normalisation uncertainty (5 % where none is reported: a `norm` step with `default`) |
| `flag` | only where the EXFOR data set has a FLAG column: EXFOR's flag of each point (null where a point has none; all null after a pointer average) |

Units are homogenised: energies in MeV, angles in CM degrees, cross sections in b or b/sr.

## ELM family (`elm`, `elm_light`, `elm_test`) and the `_direct` copies

| field | meaning |
|---|---|
| `ex_energy`, `ex_energy_err`, `ex_energy_units` | the final-state excitation energy of a (p,n) record (the IAS) |
| `pointer` | the EXFOR pointer of a data set that is one of several in its subentry |
| `run` | ELM family: the run of a data set whose EXFOR flags mark separate runs (`spec/flags.csv`, `nn_corpora.flags`): the flag value as text (`"1"`), or `main` for the points with no run flag. A record is identified by subentry, pointer and run; the runs of a subentry share its normalisation group |
| `evaluations` | the evaluations that have seen the record (`"elm-evaluation v1"`); an evaluation that changes nothing leaves no step |
| `curation` | the quality block (below) |
| `selection` | only what `curation` does not hold: `default_use_e_range_MeV`, `band_e_range_MeV` (σ_tot and σ_R: the band of the system's integral window, lo <= x < hi, where the record has points; they are written and in the default-use range, and a calibration decides how it uses them; docs/METHODS.md, Energy windows), `evaluation_sets`, a used record's `reasons`; omitted when empty |
| `natural_target` | measured on a natural sample (kept as the dominant isotope where it is ≥ 90 %, docs/METHODS.md) |
| `run_configuration` | a run's setup where one subentry holds several (decisions.RUN_CONFIGURATION) |
| `out_of_domain`, `out_of_domain_reason` | only in `elm_test`: `"deformed"`, `"inverse-kinematics"` or `"odd-A"` (decisions.OUT_OF_DOMAIN) |

`curation` (written by `nn_corpora.annotate`):

| field | meaning |
|---|---|
| `status` | `"use"` or `"excluded"`: `"excluded"` a record kept in the corpus but not for use (a quality problem, or inside the clear part of its system's energy window) |
| `reasons` | why it is excluded (empty when used) |
| `window_band` | only on an angular record (elastic dσ/dΩ, its `_direct` copy, A_y, the (p,n) to the IAS) inside the band of its system's angular window: `{"window": "ang", "range_MeV": [lo, hi], "reason": ..., "evidence": "evidence/windows.md#..."}`; the status is unchanged and a calibration decides how it uses the record (docs/METHODS.md, Energy windows) |
| `core`, `core_reason` | a curated list of records a calibration should not miss (decisions.CORE, criteria decisions.CORE_CRITERIA): accurate, precise, or the only data in a region of energy, A and Z; never set in `elm_test` |
| `group` | the EXFOR entry: the unit a calibration's train / hold-out split should keep whole |
| `stratum` | `sector` (the source sector, shared by `_direct` copies), `a_tier`, `energy_bands` (points per band 0-10, 10-30, 30-80, > 80 MeV) and `energy_band_majority` |
| `flags` | review flags: an unresolved value frame, the curation's selection flags, rotor and other extra flags (decisions.extra_flags) |
| `version` | the annotation version |

nnd assigns no train / hold-out role; calibrations make the split.

Integral sectors (`neutron_total`, `proton_reaction`, `proton_reaction_inverse`; `nn_corpora.integral_curate`):

| field | meaning |
|---|---|
| `data.energy_resolution`, `energy_resolution_source` | the energy resolution (half width, MeV) and the EXFOR column it comes from |
| `data.bin_width`, `bin_width_source` | the energy bin (full width, MeV) and its source |
| `data.y_err_stat`, `data.y_err_sys_point` | the statistical and the per-point systematic parts of `y_err` |
| `error_roles` | the role of each EXFOR error column (statistical, per-point systematic, normalisation, total) |
| `error_model` | a remark on the error model none of the other fields carries; omitted otherwise |
| `digitized` | read from a figure (EXFOR's digitisation flags) |
| `norm_group` | the normalisation group: records in one group share one normalisation (σ_tot: the physical sample) |
| `normalization_components` | `[{group, fraction, reason, kind, ...}]`: normalisation (and shape) contributions; a group shared by records is correlated across them. Shape terms add `form`, `mode` and the form's fields (`E0_MeV`, `E_ref_MeV`, `prior` for the high-energy drift; `E_MeV`, `fraction_profile`, `class`, `prior_mean_profile` for self-shielding); the σ_tot modes are defined in `data/<corpus>/systematic_modes.json` (docs/METHODS.md, Normalisation components and shape terms) |
| `composition` | the sample: kind (isotopic, natural, mixture), isotopes and fractions, source |
| `exfor` | the EXFOR reaction, quantity, first author, year, institute, facility and target as coded |
| `regions` | σ_tot and σ_R: `windows`, the system's energy windows (`spec/windows.csv`): `ang`, `int`, `ang_check`, `int_check` as lists of `[lo, hi]` MeV bands (lo <= E < hi; a band from the floor starts at 0.01 MeV) and one `reason` with its evidence anchor; `write_from_MeV` (nothing below is written); σ_tot also `smooth_min_MeV` (the energy above which σ_tot is taken as smooth) |
| `sample_thickness`, `self_shielding_corrected_by_authors` | σ_tot: the sample thickness read from EXFOR and whether the authors corrected for self-shielding |
| `implausible_point_errors` | `{e_range_MeV: [lo, hi], reason}`: the reported per-point errors in this range are implausibly small; the values are kept, the points take the ELM floor and stay out of reported-error statistics (docs/METHODS.md, The ELM relative error floor) |
| `inverse_kinematics`, `nucleus`, `measured_quantity`, `energy_per_nucleon_source`, `data.energy_per_nucleon` | `proton_reaction_inverse` only: the beam nucleus on hydrogen, what was measured, and the beam energy per nucleon; `x` is the equal-velocity proton energy |

`_direct` sectors and `kduq_evaluated_direct` (compound elastic subtracted, `add_model`): `data.ce_fraction`
(|CE| / |y|), `data.ce_fraction_model` (CE over TALYS's own elastic or σ_R), `data.talys_model` (that TALYS
quantity) and `data.compound_uncertainty` (the fraction of CE added in quadrature).

## Read from the chain

Version 2 dropped the fields that copied what the chain holds; `nn_corpora.chain` and `nn_corpora.annotate` read
them back:

| v1 field | v2 |
|---|---|
| `data.y_err_before_floor` | `chain.pre_floor_errors(record)` |
| `data.y_err_before_added_error` | `chain.errors_before_added_error(record)` |
| `data.y_measured`, `data.y_err_before_compound` | `chain.measured(record)` (the points before `add_model`) |
| `data.compound_elastic` | `chain.compound_elastic(record)` |
| `norm_err_source` | `chain.norm_source(record)` (the reason of the last `norm`) |
| `selection.default_use`, `selection.flags`, an excluded record's `selection.reasons` | `curation.status`, `curation.flags`, `curation.reasons` (`annotate.selection(record)` gives the v1 view) |
| notes that restated a step (default normalisation, lab → CM, ratio to Rutherford, floor, energy cuts) | the steps' reasons; `chain.has_step(record, op)` |

Loaders written for v1 need a v1 snapshot (docs/SNAPSHOTS.md).

## excluded.json

`{"corpus", "sectors": {sector: {"read", "written", "excluded_count", "combined"?, "split"?, "excluded": [entry]}}}`
(read + split = written + excluded + combined). An entry holds what is known of the data set when it is left out
(`subentry`, `entry`, `pointer`, `run`, `target`, `projectile`, `quantity`, `type`, `energy`, `ex_energy`, `kinematics`), for the tabulated corpora
`category` and `spec_row`, and `chain`, ending in an `exclude` step (docs/CHAIN.md). The data sets of one subentry
left out at many incident energies by one rule are one entry with `energies` (sorted) and `count` in place of `energy`;
`excluded_count` counts data sets. The file has one entry a line.
