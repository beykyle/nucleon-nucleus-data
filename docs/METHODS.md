# Methods

This page describes how the curation changes EXFOR data, one method per section. Every change to a data set's points
is a step of the record's `chain`: an `op`, a `stage` (`read`, `convert`, `curate`, `evaluate`, `model`) and a
`reason` ([CHAIN.md](CHAIN.md); step classes in [src/nn_corpora/chain.py](../src/nn_corpora/chain.py)). A data set
left out of a corpus ends its chain in an `exclude` step. The record fields are in
[RECORD_SCHEMA.md](RECORD_SCHEMA.md); the order in which the builders run the steps is in [PIPELINE.md](PIPELINE.md).

Conventions for every corpus: energies in MeV (lab), angles in CM degrees, neutron and (p,n) differential cross
sections in b/sr, charged-particle elastic cross sections as a ratio to Rutherford, analysing powers dimensionless,
angle-integrated cross sections in b ([src/nn_corpora/munge.py](../src/nn_corpora/munge.py)).

Two kinds of corpus are built. The static corpora (`kduq`, `chuq`, `test`) reproduce the published corpora by their
supplements' rules. The evaluated corpora (`elm`, `elm_light`, `elm_test`, `sm3`, and the `*_evaluated` copies of the
static corpora) apply the author-uncertainty rules below. The ELM family (`elm`, `elm_light`, `elm_test`) also passes
through the ELM evaluation (error floor, exclusions) and has `_direct` copies with the compound elastic removed.

## Angle and energy frames

Op: `frame` (convert). Code: `nn_corpora.kinematics`, `munge.to_cm_degrees`; inverse kinematics
`integral_curate.equivalent_proton_energy`.

**Lab to CM.** Angles coded lab (`ANG`) are converted to CM with relativistic two-body kinematics
(`kinematics.frame_transform`) for `projectile + target -> ejectile + residual(Ex)` at the lab energy. Elastic
scattering by default. For (p,n) to the isobaric analogue state the ejectile is a neutron, the residual is
(A, Z + 1) and Ex is the state's excitation energy: the measurement's own, else the tabulated IAS energy
(`elm_curate.channel_kwargs`). Masses are nuclear masses: `periodictable` atomic masses less Z electron masses; a
natural target (A = 0) takes the abundance-weighted mass. With gamma the Lorentz factor of the CM frame and rho the
CM velocity over the ejectile's CM velocity:

- tan theta_lab = sin theta_cm / (gamma (cos theta_cm + rho));
- theta_cm = x + arcsin(rho sin x), with tan x = gamma tan theta_lab (single valued only for rho < 1; the code
  raises otherwise);
- the converted CM angles must be monotonic, or the data set is rejected.

**Values.** An absolute cross section given in the lab frame is multiplied, value and uncertainty, by the solid-angle
Jacobian at the CM angle:

  J = dOmega_lab / dOmega_cm = gamma (1 + rho cos theta) / (sin^2 theta + gamma^2 (cos theta + rho)^2)^(3/2),
  sigma_cm(theta_cm) = sigma_lab(theta_lab) J(theta_cm).

Ratios to Rutherford and analysing powers are frame invariant and are not scaled. A data set with an absolute
offset uncertainty in the lab frame is refused (the offset is not a constant in the CM frame). The frame step runs
before the ratio to Rutherford and before any compound-elastic subtraction. Its parameters (E, masses, Ex, whether
angles and/or values were converted) are stored, so the step is invertible.

**Frame of the values** (`kinematics.value_frame`). EXFOR codes the frame of the values (`DATA` lab, `DATA-CM`) apart
from the frame of the angles (`ANG`, `ANG-CM`). The rules, in order:

1. a per-subentry verdict from the entry text or the paper (`kinematics.VALUE_FRAME`) overrides the coding;
2. `dXS/dRuth` and `Ay` are invariant;
3. `DATA-CM` gives CM values; `DATA` with lab angles gives lab values (J applied);
4. `DATA` with CM angles is an inconsistent coding: the values are taken as CM (a missing "-CM" is assumed). Where no
   verdict resolves it, the record carries a note and the flag `value_frame_unresolved`, so a calibration can test
   its sensitivity;
5. `DATA-CM` with lab angles follows the coding: CM values, angles converted.

The verdicts (one row per subentry: coding, value frame, angle frame, confidence, quoted evidence, source) are in
[evidence/frame_verdicts.tsv](../evidence/frame_verdicts.tsv).

**Relabelled angles** (`frame`, kind `relabel`). Where the check found the angle coding itself wrong with high
confidence (`kinematics.ANGLE_FRAME`), the angles are taken as CM without conversion; the values do not change. The
Clark-collection 208Pb(p,p) sets O0287011–017 are coded lab, but their angles are the CM images of the paper's
2.5° lab grid (PRC 10, 307: "in 2.5 deg steps between 15 and 167.5 deg (lab)") to within 0.063°. Three sets coded
`COS-CM` whose angles look lab (11286004, 20265003, 11465007) are not relabelled: the confidence is low and the papers
were not obtained.

**Inverse kinematics.** EXFOR gives rare-isotope beams on hydrogen as an energy per nucleon (`MEV/A`).

- Angular data in inverse kinematics are not curated (`munge.inverse_kinematics_reason`): EXFOR does not say
  uniformly whose CM angle (the proton's or the beam nucleus's, pi - theta) is tabulated. They are excluded with this
  reason.
- Angle-integrated data (`proton_reaction_inverse`) are kept. `frame` (kind `inverse_to_forward`) sets x to the
  equal-velocity proton energy on the nucleus at rest: T_p = m_p (gamma - 1) with gamma - 1 = A t / M, i.e.
  T_p = m_p A t / M, where t is the beam energy per nucleon and M the nuclear mass (AME2020 atomic mass less Z
  electrons; A u if not tabulated). The energy per nucleon is kept in `data.energy_per_nucleon`. The record carries
  `inverse_kinematics`, `nucleus` and `measured_quantity`: `sigma_R` (EXFOR `NON`, `R`) or `sigma_I` (`INT`, `ABS`,
  interaction cross section); the two are never mixed. These records go to `elm_test` (see
  [the rotor domain rule](#the-rotor-domain-rule)).

## Ratio to Rutherford

Op: `ratio` (convert); with `drop` (kind `angle`) and `scale` (units). Code: `munge.to_ratio_to_rutherford`,
`kinematics.rutherford_xs_b_per_sr`.

Charged-particle elastic cross sections are stored as sigma / sigma_Ruth whether or not EXFOR reports them that way.
This keeps the forward Coulomb divergence out of the data, matches what the ELM corpus and `rxmc` work in, and is
exactly invertible from the energy and target. (The KDUQ supplement rescales the other way, into mb/sr.) Steps, after
the frame step:

1. points below 1° CM are dropped (`drop`, kind `angle`, stage convert): the Rutherford cross section diverges and
   the ratio there is set by the angular resolution;
2. mb/sr is converted to b/sr (`scale`, stage convert, with the unit change);
3. values and uncertainties are divided by the Rutherford cross section at each CM angle (`ratio`).

The Rutherford cross section uses the semi-relativistic kinematics of Ingemarsson (Phys. Scr. 9, 156 (1974)), ported
from `jitr` (`kinematics.semi_relativistic_kinematics`), so that a model divided by its own Rutherford cross section
compares exactly. Data EXFOR already gives as a ratio (`dXS/dRuth`) are not divided again.

## Units and documented corrections

Op: `scale` (convert for units, curate for corrections). Code: `munge.scale`, `nn_corpora.overrides`,
`elm_curate.apply_repairs` (`elm.POINT_FIXES`).

A `scale` step multiplies values (and, unless stated, uncertainties) by a factor, at all points or at named points.
Unit conversions are convert steps and record the unit change. Corrections are curate steps with the source as the
reason: a data set a factor of 1000 out through a units mismatch (stated in the KDUQ / Test supplements and encoded in
`overrides`), or a single point mistranscribed in EXFOR (`elm.POINT_FIXES`, with the inferred value's uncertainty set
by `error_set`). No other step rescales a measured value.

## Quasi-elastic (summed scattering) data sets

Not a step: a record field (`summed_excitation_max_MeV`) and a note. Code: `retrieve.summed_scattering_bound`,
`elm_curate._flag_summed_scattering`, `serialize.to_record`.

EXFOR compiles some measurements under the scattering code `SCT`, "Total scattering (elastic + inelastic)", and states
separately which residual excitation the data cover. Where it gives one level per row (a single `E-LVL`, `E-EXC` or
`LVL-NUMB` column) and the row is the ground state, the data are elastic: exfor_tools' excitation filter selects them.
Otherwise the data are the ground state summed with excited states the experiment could not separate, quasi-elastic
rather than elastic, in two ways: an upper bound on the excitation (`E-LVL-MAX`, `E-EXC-MAX`, `E-EXC-MX-A`; bounds
from 30 keV, 93Nb's 30.8 keV level, to 800 keV), or the levels summed listed in repeated level columns (`E-LVL` 0 and
12.4 keV for 45Sc, `LVL-NUMB` 0 and 1 for 93Nb). x4i3 keeps the repeated columns; until 12-16 any level column was
read as resolved, and the second kind went unflagged.

The supplements count them as elastic, and so do the static corpora here: dropping them would depart from the corpora
being reproduced. Each such record carries `summed_excitation_max_MeV` (the bound, or the highest level listed) and
an `inelastic_contamination` flag of category A or B (below). The tabulated corpora flag them during retrieval, the
ELM family when the record is built.

## Inelastic contamination

Not a step: a record field (`inelastic_contamination`) and a note; in `kduq_evaluated` a drop. Code:
`nn_corpora.inelastic`, `retrieve.contamination`; level energies and abundances `spec/levels.csv`
(`scripts/build_level_table.py`, from the RIPL-3 levels of the TALYS structure database).

An optical potential describes scattering on the ground state. Data that may include scattering to low-lying excited
states are flagged with a category, the levels involved, a basis and the evidence (the EXFOR text quoted verbatim, each
quote checked against the EXFOR database when the record is built; Kyle 12-16):

- **A**: `SCT` with an upper bound on the excitation (above): the ground state and every level below the bound.
- **B**: `SCT` with the levels summed listed (above).
- **C**: coded elastic (`EL`), but the EXFOR text, or the supplement, says the data include or may include inelastic
  scattering: "The elastic cross sections include the inelastic scattering on the 0.320 MeV level" (51V, 22409002),
  "Some inelastic contribution probable" (11486), "Possible inclusion of inelastic scattering below Ex ~1. MeV"
  (127I, 40221029), the resolution of 0.8 MeV of 22121, and the 7.5 MeV natCd set the supplement calls
  "pseudo-elastic" (`inelastic.CATEGORY_C`, from a reading of every BIB sentence on inelastic scattering, resolution,
  levels or admixtures of the tabulated corpora's elastic subentries up to 20 MeV).
- **D**: coded `(N,EL)` with no excitation column, at 20 MeV or below, on a target half or more of whose nuclei have a
  first excited state below 150 keV (93Nb 30.8 keV, 103Rh 39.8 keV, 55Mn 126 keV, natSb, ...). Fast-neutron
  time-of-flight measurements resolve outgoing energies to about 100 keV or worse, so scattering to that state is very
  likely in the data, though the EXFOR text does not say so.

Data whose unresolved inelastic part the authors subtracted with a model or other data (10867, 22962, 32673;
`inelastic.INELASTIC_SUBTRACTED`) are not flagged; a note quotes the subtraction.

The static corpora (`kduq`, `chuq`, `test`, the ELM family) keep every flagged record: they reproduce the published
corpora. `kduq_evaluated` leaves categories A-D out (register `inelastic.DROP_CORPORA`, in `excluded.json`), and
`kduq_evaluated_direct`, built from it, with them; a later refinement may restore records whose inelastic part a TALYS
estimate shows to be small. The flag is not applied to proton data (magnetic spectrometers resolve tens of keV).

The supplement tabulates natCd from 13585002, which EXFOR codes as
`((48-CD-0(N,EL)48-CD-0,,DA)+(48-CD-0(N,INL)48-CD-0,PAR,DA))` with `E-LVL` 0.650 MeV, elastic and inelastic scattering
to the first excited state summed. x4i3 1.2.6 does not build coupled data sets with different quantities, so the
subentry does not parse; the elastic-only 13585003 of the same entry (STATUS `DEP,13585002`) is read instead at the
energies it has (5.0-8.08 MeV, a substitution note on each record), and the rows at 4.5, 8.41, 9.06, 9.5 and 9.99 MeV,
which only the summed set has, are left out (`summed-not-elastic`). Its 7.5 MeV set is category C.

## Uncertainty columns

Op: the `read` step's error rule (read); `error_set`, `error_add`, `norm` (curate). Code: `nn_corpora.errors`,
`nn_corpora.author_errors`; angle-integrated sets `integral_curate.default_roles`.

**The column rule of the static corpora** (`errors.resolve`). EXFOR data sets often carry several uncertainty
columns with no machine-readable statement of how they relate. The KDUQ supplement states a preference, and
`errors.PREFERENCE` implements it, extended where the supplement is silent:

1. `ERR-T`; then the average of `+ERR-T` and `-ERR-T`;
2. the average of `+DATA-ERR` and `-DATA-ERR`;
3. `DATA-ERR` (an overall uncertainty, ranked below the explicit totals and above the partial ones);
4. `ERR-S`, `ERR-DIG`, `ERR-SYS`.

A label repeated in one subentry (partial uncertainties split across columns, one in per cent and one absolute) and
numbered `DATA-ERRn` columns without a preferred label are added in quadrature, as the CHUQ notes direct. Columns that
qualify the independent variables (`ANG`, `EN`, `E-LVL`, `E-EXC`) are never candidates. Subentries the rule cannot
resolve are handled in `nn_corpora.overrides` or recorded as unresolved. The supplement assigns one overall
uncertainty per point; the correlated part is the normalisation uncertainty ([below](#default-normalisation-uncertainty)).

**Reader (digitisation) uncertainties.** Many angular distributions in EXFOR were read off published figures. Their
only per-point uncertainty is then the compilers' estimate of how precisely each point could be read (the "data-point
reader" uncertainty), which says nothing about the measurement and can be far smaller than the authors' error. In the
evaluated corpora no point rests on a reader uncertainty alone. The columns of each subentry are classified from the
ERR-ANALYS text of the subentry and of the entry's common subentry 001, not from the labels, which EXFOR has changed
between releases (`DATA-ERR` renamed `ERR-DIG`; author columns relabelled `ERR-n`) (`author_errors.classify`):

- reader: `ERR-DIG`, or any column ERR-ANALYS describes as a reader, reading or digitisation uncertainty;
- systematic: a numbered `ERR-n` column with one value in every row; `ERR-SYS`, monitor, beam-polarisation and
  auxiliary-quantity (`MISC`) columns; and columns an entry's text shows to be common (`author_errors.COMMON`);
- author: every other uncertainty column on the observable.

A point is reader-only if a reader column is present and every author column is blank or zero there.

**Author uncertainties** (`author_errors`). The per-point uncertainty at a reader-only point becomes
sigma = sigma_reader (+) sigma_author (sum in quadrature), sigma_reader the largest reader column. The reader term is
kept because the values were read off a figure. sigma_author comes from the best source available, in order:

1. a tabulation by the authors that replaces EXFOR's digitisation (a `combine` step, `how = replace`; Doering's (p,n)
   thesis table, [Pointer averages and merges](#pointer-averages-and-merges));
2. EXFOR's author column, interpolated linearly in angle where it is blank and held constant beyond the first and
   last filled point (relative for cross sections, absolute for analysing powers; `COLUMN_AUTHOR`);
3. a statement in the paper's text: relative for cross sections, absolute for analysing powers (`PER_PAPER`, an
   `error_add` step at the points without an author column, stage curate).

Where EXFOR does give the authors' error, a record's error may not fall below it at any point. Where a label rule took
the wrong column, or folded a normalisation into the per-point error, the per-point error is rebuilt from the columns
ERR-ANALYS describes (`COLUMNS`: reader (+) the authors' per-point columns, normalisation from their constant
columns); a column EXFOR labels with the data's units but which holds per cent is read as per cent (`PERCENT_ERR`).
Where EXFOR files only part of the authors' stated total, the total is set where it is larger (`TOTAL`, `error_set`).
Records with reader-only points and no usable author statement are excluded (`decisions.DROP_FLAGGED`).

The column choice is the `errors` argument of the record's `read` step, made before any unit, frame or Rutherford
conversion, so a replay repeats it. The values the papers state are curate steps whose reason cites the paper.
[evidence/author_uncertainty_sources.md](../evidence/author_uncertainty_sources.md) holds the statements in each
publication behind these rules (page, table or figure, and the quoted text).

**Angle-integrated sets** (`integral_curate`). Every column of a sigma_tot or sigma_R set gets a role: `stat`
(per-point, uncorrelated), `sys_point` (per-point systematic varying with energy), `total` (the authors' combined
per-point error), `norm` (an overall scale), `norm_component` (a constant component of a total), `reader`, or
`ignore`. Roles come from the label and the ERR-ANALYS text (`default_roles`), with explicit overrides
(`decisions.ERROR_ROLES`). Then:

- per-point error = the total columns in quadrature, or else stat (+) sys_point (+) reader;
- constant components inside a total are removed from it in quadrature into the normalisation, but only if they are
  below the total at every point; otherwise the total does not contain them and stays per point;
- a set whose only stated error is constant uses it per point (the normalisation then takes its default);
- a set with only a reader error, or none, is excluded (stage convert); points without an uncertainty are removed;
- where the paper gives the per-point error and EXFOR's column is a placeholder, the paper's is used
  (`decisions.PAPER_ERRORS`);
- where a stated normalisation is inside the published per-point error, it is removed in quadrature, not below 2 % of
  the value, and carried once as the normalisation (`error_set`; `decisions.NORM_IN_POINT_ERROR`);
- an added allowance in quadrature where the entry states a term the columns lack (`error_add`;
  `decisions.ADDED_ERRORS`).

The record keeps `y_err` (the per-point uncertainty), `y_err_stat`, `y_err_sys_point` where known, `error_roles`,
and `error_model` (remarks no step carries). The per-point rule is the reason of the `read` step.

## Default normalisation uncertainty

Op: `norm` (convert when it is the default; curate when it is the authors'). Code: `munge.apply_default_norm_err`,
`author_errors.NORM`, `NORM_AY`, `integral_curate._evaluate_errors`.

Every record carries a correlated normalisation uncertainty, `data.systematic_normalization_error` (a fraction).
Where the data set reports none, it is 5 % (`munge.DEFAULT_SYSTEMATIC_NORM_ERR`, `decisions.DEFAULT_NORM`): a `norm`
step marked `default`, stage convert. The same 5 % is used by the ELM notebooks, and the KDUQ / CHUQ analyses
likewise carry an uncertainty beyond the tabulated errors. For sigma_tot it is the default of each physical sample
(Normalisation components and shape terms).

Where the authors state their own, a `norm` step (stage curate) sets it, with the statement as the reason. Cross
sections and analysing powers are treated apart: target thickness, beam integration and detector efficiency scale an
absolute cross section but cancel in an analysing power, whose scale is the beam polarisation. Analysing powers take
only an analysing-power statement (`NORM_AY`). Several papers normalised their data to an optical-model fit or to
other measurements and state no uncertainty; those keep the default, and a fit is better off treating the
normalisation as free.

For angle-integrated sets the normalisation is, in order: the authors' (`decisions.AUTHOR_NORM`), a number stated in
the subentry's ERR-ANALYS ("normalization uncertainty is < 3 %", read automatically, `stated_norm`), EXFOR's constant
columns in quadrature, else the default. A composition term is added in quadrature where the sample's enrichment
is assumed (`decisions.COMPOSITION_NORM`; [evidence/composition.md](../evidence/composition.md)). Only the bare default
is a convert step.

## Normalisation components and shape terms

Not a step: record metadata. Code: `integral_curate._evaluate_errors`, `_record`, `self_shielding`,
`systematic_modes`; `decisions.NORM_COMPONENTS`, `DRIFT_*`, `LOW_E_SET_SYSTEMATIC`, `SELF_SHIELDING_*`.

Angle-integrated records list their correlated terms in `normalization_components`, one object per term: `group`
(the mode it belongs to; records of one group share one coefficient), `fraction`, `reason`, and `kind`. Every term
multiplies the data, y_true = y (1 + sum_m c_m u_m(E)), with u_m the term's fraction (`scale`) or profile (`shape`)
and c_m ~ N(0, 1) unless the term states a prior mean.

- `scale`: an overall normalisation. For sigma_tot it is one term per physical sample (`norm_group`, below); a record's
  normalisation can be split into separately correlated contributions (`NORM_COMPONENTS`: Pruitt's water samples,
  Horen's offset); then `systematic_normalization_error` is their quadrature sum. There is no facility-wide scale
  term.
- `shape`: an energy-dependent mode, never added to `y_err`. Forms:
  - `linear above E0`: the high-energy drift of a detector setup (below);
  - `step below E_max`: a set-specific systematic below E_max where two sets disagree there and the cause is not
    identified (`LOW_E_SET_SYSTEMATIC`);
  - `tabulated`: resonance-region self-shielding, `E_MeV` and `fraction_profile` (below).

The sigma_tot modes are defined once per corpus in `data/<corpus>/systematic_modes.json`: each mode's
definition, E0 / E_ref, prior, group key, evidence, and the records of each group. A calibration marginalises the
coefficients analytically; the records name their groups.

**Sample normalisation.** `norm_group` of a sigma_tot record is its physical sample: `<entry>/sample/<target>/<n>`
where the EXFOR SAMPLE text states one thickness n (atoms/b), so sets measured with the same sample share it, else
the subentry. Subentries of one sample that state different normalisation uncertainties keep one group each (a group
holds one fraction; Weigmann 10791002 and 10791010, natMg). The angular and reaction records keep the entry
([Normalisation groups of angular records](#normalisation-groups-of-angular-records)).

**High-energy drift.** Pruitt et al. (PRC 102, 034601, p. 6) compare their two LANSCE approaches: they "show slight
deviation above 100 MeV (a relative difference of up to 5% at 300 MeV), suggesting a small systematic error at high
energies in one or both approaches when the instantaneous neutron flux is highest". Their overlap table (natC, natO
and natCa, DRIFT_OVERLAP) gives the deficit of one approach against the other in 50 MeV bins. One mode per detector
setup or run configuration g, for every sigma_tot record with points above E0 = 50 MeV:

  u(E) = c_g b(E),  b(E) = (E - 50) / (300 - 50) for E > 50 MeV, 0 below;  b(300 MeV) = 1;  c_g ~ N(0, a^2).

Two setups' coefficients differ by sqrt(2) a b(E) (rms), so a is fitted by least squares to the overlap table's bin
midpoints d = (2, 4.5, 7.5, 8.5) % at the bin centres b = (0.3, 0.5, 0.7, 0.9):
a = sum(d b) / sum(b^2) / sqrt(2) = 0.1575 / 1.64 / sqrt(2) = 0.068. The amplitude has a half-normal prior of that
scale (`DRIFT_PRIOR_SCALE`). Groups: Pruitt by run configuration (`RUN_CONFIGURATION`; C and Pb, not stated in
the paper, in the Ni and Rh configuration as a best guess from their EXFOR energy grid), Finlay (13569) and
Abfalterer (13753) one each, every other entry its own (`integral_curate.drift_group`).

**Self-shielding.** A transmission sample of optical depth tau = n sigma_bar (n atoms/b) measures
sigma_eff = -ln<T>/n, below <sigma>, where sigma fluctuates within the resolution. The bias is tau(E) s(E), with
s(E) the bias per unit optical depth, a step function of E with steps at 1.63, 3.26 and 6.5 MeV per class of
nucleus (`SELF_SHIELDING_CLASS_S`):

| class | below 1.63 MeV | 1.63-3.26 MeV | 3.26-6.5 MeV | nuclei |
|---|---|---|---|---|
| A | 0.04 (Ca 0.04) | 0.024 (Ca 0.04) | 0 (Ca 0.01) | near closed shells, few broad resonances: Ca, Ti, Cr, Fe, Ni, Zn, Pb; the closed neutron shells 88Sr, 90Zr, 92Mo (N = 50), 138Ba, 144Sm (N = 82) |
| B | 0.02 | 0.01 | 0 | intermediate: Sr, Zr, Mo, Sn, Ba (other isotopes and natural Zr, Mo) |
| C | 0.01 | 0.005 | 0 | light or dense-level nuclei: C, O, Ne, Mg, Si, S, Ar, Co, Sm (other isotopes), Hf, Ta, Th, U |

The class values come from thin / thick sample pairs of one experiment (RPI Ti; ORELA Ca, Fe, Ni) and Perey's
self-shielding analysis (`SELF_SHIELDING_SOURCE`); the class of each element is `SELF_SHIELDING_ELEMENT_CLASS`,
of an isotope with a closed neutron shell (N = 50, 82, 126: `SELF_SHIELDING_CLOSED_SHELL_N`) class A. A natural sample takes the abundance
mixture: one term per class present, weighted by the atom fraction. tau(E) uses the stated thickness
(`sample_thickness`, `THICKNESS_OVERRIDE`: e.g. Pruitt 2020 from the paper's Table I, the areal densities in mol/cm2
times 0.60221; for the water samples the O atoms per barn, one per molecule, since the H term subtracted is smooth and
the shielding of the water transmission is that of the O structure) and the record's own cross section; where the
thickness is not stated
tau = ln 2 (about 50 % transmission). The profile is tabulated at each point below 6.5 MeV, at the point's own energy
(sigma in tau is the median of the record in the point's factor-1.25 bin). Each term is capped at 30 %.

The modes: (i) one per class, `self_shielding/class_<k>`, shared by every sigma_tot record of the class, profile
w tau(E) s_k(E); (ii) for a record whose thickness is not stated, a mode of its own,
`<subentry>/self_shielding_tau`, of sqrt(1.6^2 - 1) times its class terms, so the two together widen its term by 1.6.
Class A is signed: shielding only lowers the measured cross section, so its mode has a non-zero prior mean. Its
`fraction_profile` and `prior_mean_profile` are both tau s / 2: y_true = y (1 + c u(E)) with c ~ N(1, 1), centre
+tau s / 2, 1 sigma tau s / 2. Classes B and C are zero-mean with 1 sigma tau s. Records whose authors corrected for
self-shielding carry `self_shielding_corrected_by_authors` and no such term.

## Normalisation groups of angular records

Not a step: record metadata, written after a corpus's angular sectors are built. Code: `nn_corpora.norm_groups`;
`decisions.ANGULAR_NORM_GROUP`.

The angular records of the ELM corpora (elastic dσ/dΩ and σ/σ_R, A_y, the (p,n) to the IAS, and their `_direct`
copies, which `scripts/talys_compound.py apply` writes from the parent record afterwards) carry `norm_group` and `normalization_components` (kind `scale`), as the
angle-integrated records do:

- **Subentry level, always.** Every record of one subentry, at any energy, is in one group with the subentry's
  normalisation (`systematic_normalization_error`: reported, or the default 5 %). A subentry holding both a cross
  section and A_y (two pointers) is one unit per observable kind, named `subentry/xs` and `subentry/ay`.
- **Entry level, by default.** The units of one EXFOR entry share one group, `entry/kind/target`, when they have
  the same target (the record's target as written: a natural sample by its element row, `C-0`, or as the isotope it
  is written as), the same reference (the subentry's REFERENCE, else the entry's 001 REFERENCE) and the same
  observable kind: cross sections (dσ/dΩ, σ/σ_R and (p,n)) together, A_y apart. Where several references split one
  kind and target of an entry, each shared group is named `entry/kind/target/first subentry`. Otherwise each unit is
  its own group, named for it.
- **Group amplitude.** A shared group's component has the smallest normalisation of its members. A member whose own
  normalisation n is larger than that common c has a second component, in its own group, of sqrt(n^2 - c^2), so the
  two in quadrature give its own n (`systematic_normalization_error` is unchanged).
- **Overrides.** `decisions.ANGULAR_NORM_GROUP` (subentry -> group, reason) puts a subentry into the named group,
  joining or splitting either way (empty: the default holds everywhere).

## Sparse sets, blanks, A_y bounds, downsampling

Op: `drop` (kinds `blank`, `bound`, `angle`, `downsample`, `band`, `point`). Code: `munge`.

A `drop` step removes points and records their indices; it has no inverse.

- **Blank rows** (kind `blank`, stage read). One EXFOR subentry can hold several data sets in one DATA table, one per
  pointer. `exfor_tools` keeps every row in every set, so a set carries the rows only another set fills, with a NaN
  value and a zero error. A row is removed only if its value is blank there and another pointer fills that row in the
  raw table (matched by angle at the set's energy; `elm_curate.drop_other_pointers_rows`). A blank that no pointer
  fills, and every blank of a single-pointer set, is left for the uncertainty check.
- **Analysing-power bounds** (kind `bound`). |A_y| cannot exceed 1. Points with |A_y| > 1.1 are dropped (excursions up
  to 1.1 are ordinary statistical fluctuations). If more than 20 % of a set's points exceed 1.1 the set is not an
  analysing power (a polarisation cross section, or a column that lost its normalisation) and is excluded. A data set
  matched as `Ay` but given in cross-section units is a polarisation cross section and is excluded too.
- **Downsampling of sigma_tot** (kind `downsample`, static corpora only). Neutron total cross sections are trimmed to
  the tabulated energy range (`window`) and thinned to at most one point per MeV: the points nearest a uniform grid
  over the set's range, endpoints kept. This reproduces the source tables, which state that the cross section varies
  slowly enough here that tens of thousands of energy bins add nothing an optical-model fit can use. The ELM sectors
  are not thinned.
- **Single points** (kind `point`, stage evaluate): points named one by one with the reason (an EXFOR-flagged angle off
  the paper's grid; levels of an unresolved multiplet not fitted at some angles; `elm_evaluation.EXCLUDED_POINTS`).
- **Bands** (kind `band`): the part of an integral window above the floor ([Energy windows](#energy-windows)).

**Sparse sets** are left out whole (`exclude`, stage convert), not thinned: an angular distribution with fewer than 3
angles (static corpora) or 5 (ELM family, `spec.ELM_MIN_NUM_PTS`) cannot constrain a potential. The count is made
after the subentry is unrolled into one data set per energy, because a subentry that scans many energies at a few
angles passes a row count of the whole subentry. This is the supplement's criterion for data that "included over 100
scattering energies but only a few angles for each energy". A data set split into runs (`flags`) must pass the rule
as a whole and each run must pass it too; a run that does not is left out.

**Sparse sigma_tot sets** (stage curate, `integral_curate.drop_sparse_sets`): a sigma_tot record with fewer than 10
points (`decisions.SPARSE_MIN_POINTS`) is left out where denser records of the same target (10 or more used points)
have a point within a factor 1.25 in energy of each of its used energies (`SPARSE_COVER_RATIO`); the reason names
them. A sparse set at energies no dense set covers is kept. The other angle-integrated sectors have no minimum.

A data set any of whose remaining points has an uncertainty <= 0 is excluded (stage convert): the supplement lists the
cross-section error as a necessary feature. The ELM family also requires the uncertainty to be above a small floor per
quantity (`elm.MIN_STAT_ERR`). Points <= 0 of a sigma_tot set (transmission data at resonance minima) are kept:
dropping them would bias an energy average upward.

## Exclusions

Op: `exclude` (any stage). Code: `nn_corpora.exclusions`, `chain.Exclude`.

Every data set a build reads but does not write is an entry of `data/<corpus>/excluded.json`, per sector (the data
sets of one subentry left out at many energies by one rule share an entry with `energies` and `count`). An entry
holds the data set's identity (subentry, entry, target, projectile, quantity, energy, as far as known when it was left
out) and a chain that ends in an `exclude` step: its stage, its reason, and, where a decision table holds the decision,
the table (`register`) and `key`. Where the set was read, the chain starts with its `read` and carries the steps applied
before it was left out. Each sector section states its counts, and

  read + split = written + excluded + combined,

where `combined` counts data sets merged into another record and `split` the records a data set's runs add beyond the
one it was read as (Runs of a data set); a set is counted in the corpus that writes it.
`tests/test_exclusions.py` checks the balance.

Sets are left out at these stages:

- **read:** the entry does not parse (`exfor_tools` or x4i3 fails on it); an EXFOR index row screened out by reaction
  or quantity (only `SIG` and `SIG,,EXP` are curated for the angle-integrated sectors; not calculated, ratio, derived,
  transmission or partial quantities); a tabulated row whose subentry cannot be retrieved.
- **convert:** too sparse; no or zero uncertainty; only a reader uncertainty (angle-integrated); not an analysing
  power; a polarisation cross section; angular data in inverse kinematics; no point left above the minimum ratio angle.
- **curate:** the decision tables, each entry with its reason: no author source of uncertainty, duplicates of tabulated
  data, sets inconsistent with independent data, sets miscompiled in EXFOR (`decisions.DROP_FLAGGED`,
  `DROP_INCONSISTENT`, `DROP_MISCOMPILED`, `EXFOR_ERRORS`; the compilation errors are reported in
  [EXFOR_ERRORS_FOR_NRDC.md](EXFOR_ERRORS_FOR_NRDC.md)); data superseded per EXFOR STATUS `SPSDD` (ELM family only);
  preliminary data (`decisions.PRELIMINARY`, ELM family only): a set with EXFOR STATUS `PRELM`, or marked
  preliminary in its REFERENCE or STATUS text, is left out when the final data are in EXFOR ("preliminary data; the
  final data are in EXFOR <subentry>"), and by decision where they are not ("preliminary data; the final data are not
  in EXFOR"); a preliminary conference report cited beside the final reference the data come from is not one;
  one table compiled in two EXFOR entries (`decisions.DROP_DUPLICATE_COMPILATION`, ELM family only, every sector; found by comparing every
  data set of the entries point by point): for the same authors and paper the later, direct compilation is kept
  unless EXFOR's annotations (STATUS, a preliminary mark) say otherwise, and where a
  later paper reuses an earlier measurement the original compilation is kept;
  per-corpus tables (`decisions.EXCLUDED`, `elm_light.MANUAL_DROPS`, ...); sets with every point outside the curated
  energy window or below the integral window's write cut; angular data sets above their entry's energy cap
  ([Energy cap](#energy-cap)); sigma_tot sets of a target with a hand-picked keep list that are not on it
  (`decisions.SIGMA_TOT_KEEP`: natural Pb); sparse sigma_tot sets that denser sets cover ([Sparse sets, blanks, A_y
  bounds, downsampling](#sparse-sets-blanks-a_y-bounds-downsampling)); duplicate angular data sets of one entry at one
  incident energy (`elm_curate.drop_duplicate_records`, ELM family): a digitised copy (a data set with EXFOR reader-error
  columns: read off a figure), where the entry tabulates the same data with author errors and no reader column (either quantity, dσ/dΩ or
  σ/σ_R; "digitised copy of the tabulated <subentry> ...; the table is used"), and an absolute cross section where
  the entry also gives the ratio to Rutherford (the ratio is used). The queries keep both quantities apart so that
  exfor_tools removes neither itself.
- **evaluate:** the ELM evaluation (`elm_evaluation.EXCLUDED_SUBENTRIES`, `EXCLUDED_RECORDS`), e.g. neutron elastic
  sets in the isolated-resonance region of 208Pb that disagree with an energy-averaged model by factors of 1.5–2.7.

Records kept but not used by default are records, not exclusions: they stay in the corpus with
curation status "excluded" and the reasons (e.g. angular data inside their system's window; unknown sample
composition; sets set aside after comparison with other data).

## The ELM relative error floor

Op: `error_floor` (evaluate). Code: `elm_evaluation.evaluate` (`REL_ERR_FLOOR`, `FLOOR_REASON`).

On cross sections of the ELM family (sectors `elastic_diff_xs`, `charge_exchange`, `neutron_total`,
`proton_reaction`, `proton_reaction_inverse`): y_err = max(y_err, 0.02 |y|). The reason: unrecognised systematic
uncertainties of about 2 % are typical, and without a floor a few sets with sub-percent errors dominate any calibration
that does not first learn a model error. Analysing powers are exempt: they cross zero, so a relative floor means
nothing there.

**Implausible reported errors.** Where a set's reported per-point errors are implausibly small over an energy range
(`decisions.IMPLAUSIBLE_POINT_ERRORS`: Finlay 1993 13569004, 005, 012 and 018 below 50 MeV, where DATA-ERR is
0.01-0.09 % of the value against a point-to-point scatter of about 0.6-1 %), the record keeps its values and errors and
names the range and reason in `implausible_point_errors`; its points there take the floor, and the floor step's reason
says so. The review's reported-error statistics (`review.consistency` `SetData.err_stats`: the error histograms,
percentiles and fractions below the floor) leave these sets out whole, every point of them, and the sector report
states it.

The step stores the indices of the points it raised and their uncertainties before, so it is invertible:
`chain.pre_floor_errors` gives the errors before it, and `elm_evaluation.revert` removes it. `sm3`, which copies ELM
records, reverts the floor and keeps the published errors. The evaluation also applies, before the floor, the
point-level choices for single records (`drop` kind `point`; an `error_add` allowance over an angle range for a
systematic the published errors lack), and marks the record `elm-evaluation v1` in `evaluations` so it is never applied
twice.

## TALYS compound-elastic subtraction

Op: `add_model` (model). Code: [scripts/talys_compound.py](../scripts/talys_compound.py).

The optical model describes shape (direct) elastic scattering; compound-nucleus elastic scattering (CE) is part of its
absorption. The `_direct` sectors are copies with CE from TALYS:

- elastic angular data: direct = measured - CE(theta) (`sign` = -1);
- proton reaction cross sections: sigma_R(OM) = sigma_nonel + sigma_CE (`sign` = +1), since CE is in the model's
  absorption but not in the measured nonelastic cross section;
- neutron total cross sections: no correction (sigma_tot = sigma_SE + sigma_R(OM) already contains CE);
- analysing powers: no `_direct` copy.
- data the authors already corrected for compound elastic (`decisions.COMPOUND_SUBTRACTED_BY_AUTHORS`; EXFOR codes
  them as the direct-interaction part, SF5 `DI`, or states the correction in ANALYSIS): not subtracted again. The
  `add_model` step carries CE = 0 and the reason, so the `_direct` value is the measured one. So far one entry,
  Ferrer, Carlson & Rapaport (10633, 11 MeV (n,n)); `tests/test_talys_compound.py` checks that every elastic
  subentry coded `DI` in EXFOR is in the table.

The `add_model` step stores CE at the data points and the measured uncertainties, and adds err_frac CE in quadrature:
y_err = sqrt(y_err^2 + (0.3 CE)^2) (`CE_UNCERTAINTY` = 0.30, also kept as `data.compound_uncertainty`). The stored
values are replayed, never recomputed; `chain.measured` and `chain.compound_elastic` give the measured points and CE.
A calibration can instead treat the CE uncertainty as one correlated scale per set, as TALYS's CE is.

The record also keeps `ce_fraction` = |CE| / |measured|, `talys_model` (TALYS's own elastic, shape + compound, or its
sigma_R, at the data points) and `ce_fraction_model` = |CE| / talys_model. Cut on `ce_fraction_model`, not
`ce_fraction`: the latter divides by the measured value, so a cut on it masks points that fluctuate low and keeps those
that fluctuate high. Below about 2 MeV, where the energy-averaged CE can exceed a measurement in the resonance region,
direct values can be negative (`ce_fraction` > 1).

TALYS runs with its defaults (KD03 or its local optical potentials; Hauser–Feshbach with width fluctuations) plus
`outangle y`, `fileelastic y`, `filetotal y`, and `cpang y` for protons. CE is interpolated to the data angles in
cos theta; for (p,p) ratio data CE / sigma_Ruth uses TALYS's own Rutherford cross section (xs / (xs/Rutherford)); for a
natural (p,p) target, the mean of the per-isotope Rutherford cross sections. Natural targets run as natural (`mass 0`,
abundance-weighted). For sigma_R, CE is set to zero above 50 MeV (`CE_ZERO_ABOVE_MEV`) and TALYS is not run there: the
largest CE / sigma_R at 50 MeV in every run is 1.3e-5. `run` caches the parsed TALYS results in
`compound_elastic/<corpus>/<sector>/`; `apply` reads only that cache.

## Composition

Not a step: record metadata (`composition`). Code: `integral_curate.composition`, `nn_corpora.composition`;
`decisions.COMPOSITION_OVERRIDES`, `ISOTOPE_CODED`, `AUTHOR_CORRECTED`, `ENRICHMENT`, `ISOTOPIC_MIN`.

The angle-integrated records carry a `composition` block: `kind` (`isotopic`, `enriched`, `natural`, `compound`,
`unknown`), `isotopes` ([A, Z, atom fraction] of the element measured), `fraction_err`, `source`, `other_elements`,
`note`. Sources, in order: a hand-read override; the decision for an isotope-coded sample read from its paper; EXFOR
`ENR=` codes in SAMPLE; an isotope listing in the SAMPLE text; an enrichment stated in the entry text
(`decisions.ENRICHMENT`); a percentage in the SAMPLE text; natural abundances (periodictable: IUPAC/CIAAW
representative abundances) for a natural sample. [evidence/composition.md](../evidence/composition.md) gives the paper
and EXFOR evidence for every sample decided by hand.

- **Isotopic and enriched.** A sample is modelled as its coded isotope at or above 90 % of that isotope
  (`ISOTOPIC_MIN`, kind `isotopic`), and as a mixture below (kind `enriched`). An isotopic code with only a lower bound
  (">= 90 %") is that isotope.
- **Natural targets.** Natural samples are written to the element's own file (EXFOR A = 0: `Ca_0`, `Pb_0`, ...) with
  the natural composition. A sample EXFOR codes as an isotope but the SAMPLE text or the paper shows to be natural
  (graphite, water, O2 gas, "natural silicon") is recoded as natural (`recoded_from`).
- **Isotope-coded samples with no stated composition** are decided one by one from the paper and EXFOR text: natural,
  a stated assay, corrected by the authors, or unknown. Where the paper is silent or unavailable, a coded isotope of
  natural abundance >= 98 % is kept as that isotope and flagged (`ISOTOPE_CODED_KEEP_ABUNDANCE`): if the sample was
  natural after all the bias is at most (1 - a) max_i |sigma_i / sigma_A - 1|, and isotopes of one element differ in
  sigma_tot by <~ 10 %, so a >= 0.98 bounds it by 0.2 %, below the smallest stated normalisation (0.5 %). A sample
  whose composition cannot be established is `unknown`: kept and not used by default.
- **Corrected by the authors.** Data the authors already corrected to the pure isotope are the pure isotope, never
  composition-weighted (no double correction); the quote and source are in `composition_corrected_by_authors`, the
  sample's assay in `measured_sample_isotopes`.
- **Compound samples** (oxides, Zircaloy, teflon, water) carry the other elements and whether the authors subtracted
  them (`other_elements`).
- **Natural as isotope (ELM-light angular data).** In `elm_light`, natural targets whose dominant isotope is at least
  90 % abundant (C, O, Ne, Si, S, Ar) are filed under the dominant isotope with `natural_target: true` and a note
  (`spec.ELM_LIGHT_NATURAL`); natural samples EXFOR codes as the dominant isotope are found from the SAMPLE text
  (`elm_light.natural_sample`). Natural Mg (79 % 24Mg) is below the threshold and its samples are excluded. In the
  ELM angle-integrated sectors natural samples always go to the `X_0` file.

**Composition weights** (`composition.weights`). For an observable linear in the target density (sigma_tot, sigma_R,
dsigma/dOmega) a sample's value is sum_i w_i O_i with w_i the atom fractions; an analysing power is
sigma-weighted, sum_i w_i sigma_i A_y,i / sum_i w_i sigma_i. Nothing is renormalised silently: stated fractions summing
above 1 (beyond a 0.002 rounding tolerance) raise an error; a partial listing raises unless the caller asks for the
remainder to be filled with the element's other isotopes in natural proportions (recorded in `filled`); isotopes below
a threshold can be left out, the rest scaled to 1, with the amount recorded (the calibration setting is 1 % atom fraction,
`decisions.CALIBRATION_MIN_FRACTION`). A record without a composition block is its target isotope.

## Energy windows

Op: `window` (curate), `drop` (kind `band`) for the integral points; curation status for the angular records. Code:
`nn_corpora.windows` (the table `spec/windows.csv`), `integral_curate._integral_window` and `apply_selection`,
`elm_evaluation.window_status`; `decisions.E_FLOOR_MEV`, `WINDOW_WRITE_CUT`.

An optical model gives the energy-averaged cross section, and TALYS's compound elastic is energy-averaged too. At low
energy the data show isolated or overlapping resonances; an energy average of the data over an interval I(E) reduces
them only where I covers several level spacings. Where it cannot reduce them to the level the model describes, the
data are not used. Each system (corpus, target, projectile) has one row of `spec/windows.csv` with two windows of
incident lab energy, each a list of bands lo <= E < hi:

- **W_ang**, the angular window: elastic dσ/dΩ (and its `_direct` copy) and elastic A_y records, neutrons and
  protons, whose incident energy lies in it are kept with curation status "excluded" and the reason (A_y follows
  dσ/dΩ); the (p,n) to the isobaric analogue state (`charge_exchange`) follows the target's proton row (14C(p,n) at
  7.2 and 8.8 MeV, for instance, lies in the window of 14C(p));
- **W_int**, the integral window: σ_tot and σ_R points in it are not used. For a neutron row W_int lies inside W_ang
  (the angle-integrated cross section averages more structure than the angular data); for a proton row the two are
  the same.

A window may end in a **band** (the `W_ang_check`, `W_int_check` columns): the part between the edge of clear
structure (the window's firm edge) and the outer edge of possible structure (its top), where the evidence for the
edge is marginal. The records state what the data are and leave the use to the calibration: data inside the clear
part of a window are excluded with the window's reason; data inside the band keep status "use" and are marked.
An angular record in the band carries `curation.window_band` (the window `ang`, `range_MeV`, `reason`,
`evidence`); an integral record with points in the band carries `selection.band_e_range_MeV`, and those points are
written and in its default-use range. A calibration reads the marks and decides, per run, whether it trains on the
band, checks with it or holds it out.

Each row gives its `source` (`data`: the averaged data; `model`: the level spacing or the evaluated resolved range;
`default`: the light-proton or no-window default; `data end`: the data stop there) and its evidence, an anchor in
[evidence/windows.md](../evidence/windows.md), which has the per-system tables (estimators, fluctuation per bin,
compound-elastic support). The reason of every exclusion is the row's reason with that anchor. A record measured on a
natural sample and written as its dominant isotope uses the natural element's row. There is no computed fallback: a
build stops at a system with data and no row (`windows.MissingRow`), and the table is checked when it is read
(edges ascending and non-overlapping; neutron W_int inside W_ang; proton W_int equal to W_ang with the same band;
each band inside a band of its window, ending at that band's top; a source, an evidence anchor and a reason on
every row).

What is written of the integral points:

- nothing below 10 keV for any system (`E_FLOOR_MEV`): thermal and solid-state data (Bragg edges, chemical binding)
  are not optical-model observables;
- a W_int band starting at the floor: written from the write cut, used by default from its firm edge
  (`selection.default_use_e_range_MeV`; the points in its band are used and marked); the write cut is the row's
  `write_from_MeV` on the guard rows (systems without a usable low-energy average: written from where the averaging
  interval is still an energy average, I <= 0.3 E), else max(floor, firm edge / 2), one factor-2 bin below the firm
  edge (the band's lower edge, else the window's top), so that a refresh of the table can move an edge down (a `window` step);
- a W_int band starting above the floor (12C: resonances from 2.0 MeV; smooth potential scattering below is used):
  its firm part is not written (`drop`, kind `band`).

`decisions.WINDOW_WRITE_CUT` off (`scripts/build.py --no-window-write-cut`) writes every point from the floor, with
the same default-use ranges: only for the scratch build that refreshes the table (`scripts/windows_evidence.py`),
never for committed data. Records carry the result in `regions` (docs: [RECORD_SCHEMA.md](RECORD_SCHEMA.md)): the
system's windows with the one reason, `write_from_MeV`, and for σ_tot `smooth_min_MeV`.

## Energy cap

Op: `window` (angle-integrated sets), `exclude` (angular data sets). Code: `decisions.energy_cap`,
`integral_curate._window`, `elm_curate.cap_entry`; `decisions.E_CAP`, `E_CAP_EXTENDED`.

The ELM corpora reach 300 MeV (`E_CAP`), softly: a data set or entry with most of its data at or below 300 MeV keeps
its points up to 500 MeV (`E_CAP_EXTENDED`), so one experiment's energy range is not cut in two; one with most of its
data above 300 MeV keeps only those at or below it. Angle-integrated sets count their points; angular entries count
their data sets (one per incident energy) separately for each target and quantity (the cap is decided per
entry x target x quantity, one sector's query of one target), and the angular queries reach 500 MeV
(`spec.ELM_ELASTIC_EINC_RANGE`, `ELM_PN_EINC_RANGE`). The data sets of an angular entry above its cap are left out
with the reason.

## Energy averages of sigma_tot

Not a step: a library for the review figures and the B2 fold. Code:
[src/nn_corpora/averaging.py](../src/nn_corpora/averaging.py).

The width is I(E) = max(f E, k D(E)) with f = 0.05, k = 5 and D the mean spacing of the compound resonances (TALYS level
densities normalised to RIPL-3 D0, `external/resonance_limits.csv`, written by `scripts/make_resonance_limits.py` with
the top of the ENDF/B-VIII.1 resolved-resonance range of each isotope). The average at E_j takes the points of one data
set (sets are never mixed: resolution and normalisation differ) in [E_j - 3I, E_j + 3I), weighted by the energy interval
each point represents over a Lorentzian of half-width I, on a grid spaced 2I whose windows lie inside the set. A set is
split at its system's window and band edges first, both data edges (`averaging.averages(..., edges=)`,
`windows.Windows.edges`), so no average crosses an edge. The fluctuation of the averages about a leave-one-out
reference, per factor-2 energy bin, is the evidence for the window edges. The reference must be two-sided, with points
spanning at least I(E) on each side of the average (`averaging.MIN_REF_SPAN`): the first and last average of a set,
whose window starts or ends at the data's edge, are left out of the fluctuation estimate rather than referenced to a few
edge points; neighbouring averages overlap, so an envelope taken from their scatter as if independent understates the
spread somewhat.

## Pointer averages and merges

Op: `combine` (curate). Code: `chain.Combine`; `elm_curate.merge_pointer_sets`, `integral_curate.average_pointers`,
`author_errors.curate`.

A `combine` step makes one data set from several. Its `inputs` are the chains of the inputs; it is replayed by running
them and combining by `how`:

- `merge`: the pointer data sets of one subentry that are one measurement (same quantity, energy, final-state level,
  units and normalisation) are concatenated and sorted by angle (stable), so they share one normalisation. Sets of
  different quantities sharing rows (a cross section and an analysing power) stay separate.
- `average`: pointers measured on two samples in one run. The 1/y_err^2-weighted mean on their common energies, with
  y_err = statistical (+) half the spread of the inputs, the two parts kept as `y_err_stat` and `y_err_sys_point`
  (`decisions.POINTER_AVERAGE`).
- `replace`: x, y and y_err taken from another tabulation of the same data (the authors' thesis table instead of
  EXFOR's digitisation of a figure), keeping the normalisation.

Merged inputs count as `combined` in `excluded.json`. `combine` has no inverse.

## Runs of a data set

Op: `split` (curate). Code: `nn_corpora.flags`, `spec/flags.csv`; `elm_curate.split_runs`,
`integral_curate.split_runs`. ELM family only.

EXFOR's FLAG column marks points with a note (the BIB keyword FLAG). `spec/flags.csv` holds one row per (subentry,
flag value) the curation acts on: kind `run` (the flagged points are a separate run: another series, sample, detector,
target or beam setup), `drop` (not data; removed before the split) or `keep` (information only: an average, the source
figure, an angular acceptance), with a reason from the flag note. Separate detectors are separate runs; strips or
channels of one detector are one run. Only the subentries in the table are touched.

A data set of a subentry with a `run` row becomes one record per run present, each with a `split` step right after
the parent's read, so each run's chain replays from that read; the points with no run flag form the main run
(`run` = `main`). A record is identified by subentry, pointer and run. The minimum-angle rules (`ELM_MIN_NUM_PTS`;
elm_light's distinct angles) apply to the parent before the split: a parent too sparse is left out whole, and a run
of a parent that passes is kept however few its points. The uncertainty, |A_y| and window rules apply to each run.
Within a run only whole rows repeated in every column are removed (a `drop` of kind `duplicate`); a repeated angle
with another value is a repeated measurement and stays. Integral records split the same way: a flag that tracks the
energy (one per beam setup) gives one excitation function per run.

The runs of one subentry share the subentry's normalisation group (Normalisation groups of angular records; the
integral sectors' `norm_group`); each run's own normalisation mode is the calibration's. Dossiers draw the runs of one
subentry as one group (one marker), each run in its own colour.

## The rotor domain rule

Not a step: routing (`corpus`, `out_of_domain`). Code: [src/nn_corpora/rotor.py](../src/nn_corpora/rotor.py),
`decisions.DEFORMED_TARGETS`, `OUT_OF_DOMAIN`, `route`; `spec.elm_targets`.

A spherical optical model is not adequate for a deformed target. A target is out of the ELM domain if it is a rotor:
R4/2 = E(4+_1) / E(2+_1) >= 2.9 (`decisions.ROTOR_R42_MIN`; the rigid-rotor limit is 10/3, a vibrator 2), taken from
an evaluated level table (`external/rotor_table.csv`, RIPL-3 discrete levels; `scripts/make_rotor_table.py`), not from
a B(E2)-derived beta2. Odd-A isotopes have no R4/2 and are not rotors. A natural element is a rotor if its rotor
isotopes make up at least 10 % of its atoms (`NATURAL_ROTOR_MIN_FRACTION`; natural Sm: 152Sm + 154Sm, 49.5 %). The
ELM elements have nothing between R4/2 = 2.64 and 2.996, so the threshold is not delicate.

- The ELM target list is the candidates that are not rotors (`spec.elm_targets`).
- In the `elm` queries, rotor targets (`DEFORMED_TARGETS`: natural Sm; 232Th and 238U) are written to `elm_test` with
  `out_of_domain: "deformed"` and the reason. `elm_test` holds out-of-domain data curated exactly as `elm` / `elm_light`
  (same sectors and error treatment): deformed targets, inverse kinematics and odd-A targets
  (`OUT_OF_DOMAIN_TO_TEST`).
- `elm_light` is not ruled: it holds the light even-even nuclei whether deformed or not, and its rotors (12C, 24Mg)
  carry the flag `rotor_R42`.
- The deformed actinides' sigma_tot (232Th, 238U, natural U) are hold-out data from 10 MeV, where model scope
  (deformation, fission) rather than fluctuation sets the start; a set is taken if it has at least 20 points there and
  its median local ratio to the reference set is within 3 % of 1.

## Sorting and rounding

Ops: `sort` (curate), `round` (convert). Code: `chain.Sort`, `chain.Round`; `integral_curate._window`.

`sort` reorders the points (stored as the permutation; invertible). Angle-integrated sets whose energies are not
ascending are sorted by energy, with every per-point array (x_err, y_err_stat, energy_resolution, ...) following. A
`combine` merge sorts by angle itself.

`round` rounds every number to a number of decimals, as a JSON writer that rounds would. It makes such rounding a
visible step. The writers write the values as computed, so records carry no `round` step; in particular the
angle-integrated sectors never have one. Only the record's `energy` field is written to 10 decimals, so that tables
keyed by energy find the record; that is not a change to the points.
