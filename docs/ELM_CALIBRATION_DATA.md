# ELM calibration data

`data/elm` is the data the ELM-family optical-model calibrations use, exactly. On top of the author-error evaluation
([AUTHOR_UNCERTAINTIES.md](AUTHOR_UNCERTAINTIES.md)) it carries three things, all decided on 2026-10-14 from the
data audit of the ELM-Lane calibration (`elm/calibrations/elm_lane/DATA_AUDIT.md`):

1. **The ELM calibration evaluation** ([src/nn_corpora/elm_evaluation.py](../src/nn_corpora/elm_evaluation.py)).
2. **Data from 0 MeV.** Elastic scattering is curated from 0 MeV (previously 10 MeV), and the corpus gains the
   isotopic angle-integrated observables.
3. **Compound-elastic-corrected copies** of the elastic and proton reaction sectors, computed with TALYS
   ([scripts/talys_compound.py](../scripts/talys_compound.py)).

## Sectors

| sector | contents | use in a calibration |
|---|---|---|
| `elastic_diff_xs` | (n,n) dσ/dΩ (b/sr) and (p,p) σ/σ_Ruth, 0–200 MeV, as measured | — (reference) |
| `elastic_diff_xs_direct` | the same records, compound elastic subtracted | elastic angular data |
| `elastic_ay` | analysing powers | as is |
| `charge_exchange` | (p,n) to the IAS, ≥ 22 MeV | as is (IAS compound negligible) |
| `neutron_total` | isotopic σ_tot, 0.1–200 MeV, every point | as is: σ_tot = σ_SE + σ_R(OM) already contains compound elastic |
| `proton_reaction` | measured σ_R (nonelastic) | — (reference) |
| `proton_reaction_direct` | σ_R(OM) = σ_nonel + σ_CE | proton reaction cross sections |

## 1. The ELM calibration evaluation

`elm_evaluation.apply` runs after `author_errors` when ELM sectors are written (`serialize.write_sector`), and in
`scripts/apply_author_errors.py --elm`:
- **Excluded targets:** 148Sm (deformed, β2 0.142).
- **Relative error floor:** y_err = max(y_err, 2 % |y|) on cross sections (elastic, charge exchange, σ_tot, σ_R).
  Analysing powers are exempt, since they cross zero. The floor is an `error_floor` step of the record's
  chain (`chain.pre_floor_errors` gives the errors before it; v1 records: `data.y_err_before_floor`), and
  `elm_evaluation.revert` restores them. `scripts/curate_sm3.py` does this, so sm3
  keeps the published errors.
- **Point-level choices for single records** (2026-12-01; `EXCLUDED_POINTS`, `ADDED_ERRORS`): points removed, and an
  error allowance added in quadrature over an angle range (all angles for D0049008) (errors before it:
  `chain.errors_before_added_error`; `revert` does not undo it). So far only elm_light's D0049008 (26Mg IAS, unresolved
  triplet; ELM_LIGHT_DATA.md §7); no data/elm record matches it.
- **Pointer data sets** (`elm_curate.merge_pointer_sets`, 2026-12-01): rows of a multi-pointer subentry that another
  pointer fills are removed from each set, and sets of one observable are merged (ELM_LIGHT_DATA.md §7). In data/elm
  this added Greenlees O0393005/007 σ and O0393005/007/008 Ay (section 4).
- **Marker:** each record is marked `elm-evaluation v1`; the steps are in the record's `chain` (docs/RECORD_SCHEMA.md), and `revert` undoes the floor from it.

The same audit removed sets from every evaluated corpus (AUTHOR_UNCERTAINTIES.md §6): the Van Oers digitised
duplicates O0287004–010, C0622 (92Mo(p,p)) and 14662004 (Pruitt 124Sn(n,n) 11 MeV). It also added Rapaport's
total uncertainty for entry 10817 (§4.2).

## 2. Data from 0 MeV

- **Elastic window:** `spec.ELM_ELASTIC_EINC_RANGE` is now (0, 200) MeV. The neutron elastic sector gained 370 sets
  below 10 MeV, among them 92/94Mo (229), 208Pb and 206Pb (54), 40/48Ca (23), 90/92/94Zr (44) and Sn (43). Proton
  elastic gained 15 sets below 10 MeV. Three newly entering
  subentries rest on reader errors alone and are removed (F1407013, O1823002, F0930002; AUTHOR_UNCERTAINTIES.md §6).
  Guzhovskii et al.'s Sn(p,p) at 6.5–7.5 MeV (F1127) is removed too: EXFOR tabulates its σ/σ_Ruth per mille as
  NO-DIM (§6, `DROP_MISCOMPILED`).
- **Angle-integrated sectors** (since stage 4, D-5): curated from scratch from an EXFOR query over every ELM and
  ELM-light target and natural element, in `notebooks/elm/{neutron_total,proton_reaction}.ipynb` (out-of-domain data:
  `notebooks/elm_test/{neutron_total,proton_reaction_inverse}.ipynb`, corpus `elm_test`; docs/RECORD_SCHEMA.md)
  (`nn_corpora.integral_curate`; decisions with reasons in `nn_corpora.elm_integral`; design
  [ELM_INTEGRAL_CURATION_DESIGN.md](ELM_INTEGRAL_CURATION_DESIGN.md); agreement with the kduq/test tables and the
  earlier corpora in [elm_integral_agreement.md](elm_integral_agreement.md)). This replaced
  `scripts/curate_elm_integral.py` (the supplement tables' subentries plus the hand-added `ELM_ADDED_ROWS`).
  - Energies to 300 MeV (calibration windows stay at 200 MeV until the D-6 checks); down to each target's
    resolved-resonance limit (`elm_integral.RESOLVED_MAX_MEV`, from `nn_corpora.fluctuation.boundary`), with no
    thinning. The residual fluctuation of the energy-averaged data is an uncertainty the calibration computes
    (`nn_corpora.fluctuation`), not a reason to drop data.
  - Every error column is classified (stat, sys_point, total, norm, ...); the per-point rule is the Read step's reason
    and the normalisation a Norm step (`chain.norm_source`); records carry `error_roles`, `error_model` (remarks
    only, where any), `norm_group`, `composition` (natural targets are kept, D-8) and `digitized`.
  - Only isotopic measurements are kept. Shane et al.'s σ_tot labelled 40Ca (14269004) is a natural-Ca sample and
    is removed from ELM (`EXCLUDED_SUBENTRIES`). Finlay et al.'s enriched 40Ca (13569010) covers the same energies.
  - Errors: the authors' normalisations where stated (Finlay 3 % and 0.5 %, Auce 2–4 %, Dicello & Igo 4.5 %,
    Menet 5 %), and Pruitt's per-point ERR-SYS in quadrature (`author_errors.NORM`, `SYS_COLUMN`). The rest keep
    the default 5 %. A row listed under 208Pb resolved to natural Pb (10047089) and was
    dropped.
  - Three σ_R subentries do not parse with x4i3.
- **112Sn:** added to `spec.BETA2_BY_TARGET` with β2 0.123, from B(E2)↑ 0.242(8) e²b² (Kumar et al., PRC 81, 024306
  (2010)).

**Screening the new low-energy neutron sets.** Each set was compared with TALYS's elastic (KD03 shape elastic +
compound). The median ratio over the 400 sets is 0.99, with 5–95 % between 0.84 and 1.26. Outside 0.67–1.5:
- Fowler et al. (12217002), 208Pb, 0.7–1.8 MeV: 1.5–2.7×. These are isolated resonances in doubly magic 208Pb.
- Bostrom et al. (11130029), 206Pb, 4.2 MeV: 1.8×.
- Hicks et al., 48Ca: 13507002 at 8.0 MeV, 1.7×; 13508002 at 2.35 MeV, 0.64×.

None has independent data on the same target at the same energy. The ones in the isolated-resonance region are
removed (`elm_evaluation.EXCLUDED_RECORDS`, 2026-10-14): the 8 Fowler 208Pb energies and Hicks 48Ca at 2.35 MeV.
That region is where σ_tot shows resonance structure above 20 % beyond statistics:

| E (MeV) | 208Pb (13735002) | 40Ca (10721002) | 90Zr (13736003) |
|---|---:|---:|---:|
| 0.1–0.3 | 16 % | 140 % | 64 % |
| 0.5–0.75 | 51 % | 71 % | 28 % |
| 1–1.5 | 28 % | 39 % | 16 % |
| 2–2.5 | 21 % | 30 % | 7 % |
| 3–4 | 10 % | 15 % | — |
| 4–5 | 5 % | 9 % | — |
| 6–8 | 1 % | 4 % | — |

Bostrom 206Pb at 4.2 MeV and Hicks 48Ca at 8.0 MeV lie above the region and are kept. The rest of Fowler's 208Pb
set is removed too (`EXCLUDED_SUBENTRIES`): all 29 of its energies, 0.715–1.761 MeV, lie in the region, with a median
ratio of 1.33. A calibration should keep the region's
fluctuations out of the fit: energy-average there, or start above it.

## 3. Compound elastic from TALYS

The optical model describes shape (direct) elastic scattering. Compound-nucleus elastic scattering (CE) is part of
its absorption. So:
- **Elastic angular data:** direct = measured − CE(θ). The record's `add_model` step keeps the compound elastic
  and the measured errors (`chain.compound_elastic`, `chain.measured`; v1: `y_measured`, `compound_elastic`), the
  record keeps `ce_fraction` = |CE|/|measured|, and y_err = √(y_err² + (0.3 CE)²).
  - It also keeps `talys_model` (TALYS's own elastic, shape + compound, at the data angles) and
    `ce_fraction_model` = |CE|/talys_model. **Cut on `ce_fraction_model`, not `ce_fraction`:** the latter divides
    by the measured value, so a cut on it masks points that fluctuate low and keeps those that fluctuate high.
  - `chain.measured(record).y_err` (v1 `y_err_before_compound`) and `compound_uncertainty` (0.3) let a calibration treat the CE uncertainty as one
    correlated scale per data set, as TALYS's CE is, instead of the independent per-point term folded into y_err.
- **Proton reaction:** σ_R(OM) = σ_nonel + σ_CE (`talys_model` is TALYS's σ_R).
- **Neutron total:** no correction.

**TALYS** is the git submodule `external/talys` (github.com/arjankoning1/talys, MIT, commit 7629373, TALYS-2.26;
output headers say TALYS-2.24). It is shallow, with `update = none` in `.gitmodules`, because the repository with its structure
database is about 9 GB, so a plain clone or CI never fetches it. Settings: TALYS defaults (KD03 optical potentials,
Hauser–Feshbach with width fluctuations) plus `outangle y`, `fileelastic y`, `filetotal y`, and `cpang y` for
protons.

```bash
uv run python scripts/talys_compound.py build      # init the submodule, make (gfortran), smoke test
uv run python scripts/talys_compound.py run --sector elastic_diff_xs --workers 8      # ~2 min, all 35 systems
uv run python scripts/talys_compound.py run --sector proton_reaction --workers 8
uv run python scripts/talys_compound.py apply --sector elastic_diff_xs
uv run python scripts/talys_compound.py apply --sector proton_reaction
```

- **Smoke test:** reproduces the Direct column of jitr's TALYS regression case T1 (n + 120Sn, 10 MeV, JLM).
- **Cache:** `run` writes the parsed TALYS results to `compound_elastic/<corpus>/<sector>/<proj>_<Target>/`:
  `angular.csv`, `integral.csv`, `talys.inp` and `meta.json` with the commit. `apply` reads only that cache, so the
  `_direct` sectors can be rebuilt without TALYS.
- **Interpolation:** CE is interpolated to the data angles in cos θ. For (p,p) ratio data, CE/σ_Ruth uses TALYS's
  own Rutherford cross section (xs / (xs/Rutherford)).

**What TALYS finds.** Compound elastic matters only below about 6 MeV (median over sets of the per-set median
`ce_fraction_model`):

| E (MeV) | neutron sets | median | largest set median |
|---|---:|---:|---:|
| 0–3 | 294 | 0.37 | 0.77 |
| 3–6 | 43 | 0.24 | 0.78 |
| 6–10 | 33 | 0.005 | 0.41 |
| 10–15 | 27 | 5e-5 | 0.004 |
| ≥ 15 | 41 | < 1e-10 | 1e-4 |

- **Protons:** CE is a few per cent of the elastic data at most, except at the lowest energies (90Zr at 5.45 MeV:
  set median 3 %, back-angle points up to 14 %); up to 6 % of σ_R (40Ca).
- **The 40Ca excess:** the audit found 40Ca at 10–20 MeV 20–60 % above KD03. Compound elastic does not explain
  this.
- **Negative direct values:** below about 2 MeV, where TALYS's energy-averaged CE exceeds a measurement in the
  resonance region, `elastic_diff_xs_direct` can go negative. Those points carry ce_fraction > 1. Calibrations
  should keep data sets whose median `ce_fraction_model` is below a threshold (0.5 in ELM-Lane) and mask points above
  it.

### kduq_evaluated_direct

`data/kduq_evaluated_direct` is `kduq_evaluated` with the same correction, for fits on the KDUQ corpus. It keeps
`kduq_evaluated`'s records and sector names, so a fit switches by changing only the corpus name:

| sector | contents |
|---|---|
| `neutron_elastic`, `proton_elastic` | measured − CE(θ), with the fields above (`proton_elastic` is σ/σ_Ruth) |
| `proton_reaction` | σ_R(OM) = σ_nonel + σ_CE |
| `neutron_total`, `neutron_ay`, `proton_ay` | copied unchanged, as in ELM |

**Natural targets.** KDUQ has natural targets (30 of 75 neutron elastic systems, 9 proton systems). TALYS runs
them itself (`mass 0`) and weights `all.tot` and the elastic angular distribution by abundance. Before 5139b48 and
7629373 (which we reported) it left the last isotope's angular distribution instead. TALYS's natural angular file
has no xs/Rutherford column, so for (p,p) σ/σ_Ruth uses the mean Rutherford cross section of the per-isotope files
(`pp….ang.L00.NNN`); the isotopes differ by at most 0.3 % (natSi). `meta.json` marks natural targets.

**What TALYS finds** (median over sets of the per-set median `ce_fraction_model`):

| E (MeV) | neutron sets | median | largest set median |
|---|---:|---:|---:|
| 0–3 | 80 | 0.34 | 0.66 |
| 3–6 | 158 | 0.096 | 0.74 |
| 6–10 | 169 | 0.006 | 0.74 |
| 10–15 | 82 | 2e-4 | 0.17 |
| ≥ 15 | 90 | < 1e-8 | 0.004 |

- Protons: per-set medians at most 2 % of the elastic data (back-angle points up to 19 %, 54Fe at 12 MeV), and up
  to 6 % of σ_R (below 10 MeV).
- 26 neutron sets have negative direct values somewhere; cut on `ce_fraction_model` as for ELM.
- Where KDUQ and ELM share a system and energy, the CE agrees with ELM's (to 4e-7: output rounding).

```bash
sbatch scripts/talys_compound.slurm      # compute node: run all three sectors (NN_TALYS_DIR: a TALYS build)
for s in neutron_elastic proton_elastic proton_reaction; do
  uv run python scripts/talys_compound.py apply --corpus kduq_evaluated --sector $s --out-corpus kduq_evaluated_direct; done
for s in neutron_total neutron_ay proton_ay; do
  uv run python scripts/talys_compound.py copy --corpus kduq_evaluated --sector $s --out-corpus kduq_evaluated_direct; done
uv run python scripts/build_manifests.py
```

After `kduq_evaluated` is rebuilt (`scripts/apply_author_errors.py`), rerun `apply`/`copy`; rerun TALYS only if
its energies or targets change.

**Tests:**
- [tests/test_talys_compound.py](../tests/test_talys_compound.py): TALYS output parsing, interpolation, and the
  subtraction on a synthetic case.
- [tests/test_elm_evaluation.py](../tests/test_elm_evaluation.py): the floor, exclusions, idempotency, `revert`,
  the drops, and Rapaport's total.

## 4. Several data sets in one DATA table (2026-12-01)

One EXFOR subentry can hold several data sets, one per REACTION pointer (`DATA 1`, `DATA 2`, ...), in one DATA
table. `exfor_tools` splits the table by pointer but keeps every row in every set: a row where a set's cell is blank
comes through with a NaN value and a zero error (blank error cell). The error checks then dropped such a set whole.
The fix (from elm-light-pn-fixes, where it restored E1667006, 26Mg(p,n) IAS; ELM_LIGHT_DATA.md §7), run on every
entry in `elm_curate.finalize` before the checks: `elm_curate.drop_other_pointers_rows` (via `munge.drop_blank_rows`)
removes a set's row only if its value is blank there **and** another pointer fills that row in the raw EXFOR table
(matched by angle, at the set's energy). A blank no pointer fills (e.g. an upper limit in DATA-MAX), and every blank
of a single-pointer set, is left to the checks as before. Then `elm_curate.merge_pointer_sets` merges sets of one
subentry that agree in quantity, energy, level, units and normalisation into one record (one observable split
across pointers); sets of different quantities, as O0393's σ and Ay, stay separate. Each removal or merge is noted
on the record.

**Rebuild of `data/elm`** (branch elm-pointer-fixes, from 6f9ace3; notebooks `elastic_diff_xs`, `elastic_ay`,
`charge_exchange` re-run on X4-2025-12-31 with exfor_tools 1.3.dev11+gc623ddd6d, the repository's
`external/exfor_tools` copy; the integral sectors do not go through this step and were not re-run). The only data
change is one EXFOR entry, O0393 (Greenlees, Poppe, Sievers and Watson, PRC 3, 1231 (1971), p elastic at 9.7 MeV).
There σ (pointer 1) and Ay (pointer 2) share the angle rows: σ fills (nearly) every row and Ay every other row (every
row up to 85.5° for 90Zr), with σ blank on one row of 64Ni (120.8°) and 90Zr (85.5°).

| subentry | target, E | added | before |
|---|---|---|---|
| O0393005 | 64Ni, 9.69 MeV | σ/σ_R 58 points (and its `_direct` copy), Ay 28 points | neither |
| O0393007 | 90Zr, 9.7 MeV | σ/σ_R 57 points (and its `_direct` copy), Ay 42 points | neither |
| O0393008 | 120Sn, 9.7 MeV | Ay 28 points | σ (33 points, no blank σ cell) already in |

Every other record of `data/elm` is unchanged (record by record against 6f9ace3). The values match the EXFOR
table (Ay and angles exactly; σ/σ_R at the published relative errors). Charge exchange: unchanged (no heavy (p,n)
subentry has this layout).

**Compound elastic.** The TALYS cache had no p + 64Ni at 9.69 MeV or p + 90Zr at 9.7 MeV. After merging main's
TALYS 7629373 cache (fbbb9ad), both systems were re-run with the same TALYS build (7629373) on their previous energies
plus the new one: the previous energies' rows came back byte-identical, so the cache only gains the two energies, and
the `_direct` sector was re-applied (only the O0393005 / O0393007 records change). CE is small here: median `ce_fraction_model` 7e-4
(64Ni) and 7e-3 (90Zr), largest 0.009 and 0.07 (back angles). The Ay sets get no CE correction (no `_direct` copy
of `elastic_ay`, as for every Ay set).

**Flags for the calibrations (not changed in the data unless marked corrected):**
- **O0393005 (64Ni) at 50.7°: corrected** (PI, 2026-12-01). EXFOR gives σ = 2.86E+02 mb/sr between 2.75E+02
  (48.2°) and 1.41E+02 (53.2°), i.e. σ/σ_R 0.852 between 0.678 and 0.503, about 15 standard deviations (2 % floor) off
  the smooth angular trend, a lone spike. Read as a transcription slip (2→1 in the hundreds digit) for 1.86E+02:
  σ/σ_R 0.554, on the Greenlees trend and on the 11.0 / 11.7 / 12.0 MeV sets at that angle (0.55–0.56; Benveniste
  9.6 MeV runs higher there, 0.67). The value is inferred, so its uncertainty is set to 10 % of 186 mb/sr.
  Mechanism: `elm.POINT_FIXES` (factor 186/286 on raw row 14; no blank row precedes it) and
  `elm.UNCERTAINTY_PATCHES` (1.86E-02 b/sr), applied by `elm_curate.apply_repairs`
  in the `elastic_diff_xs` notebook; both carry a note on the record. The `_direct`
  sector was re-applied from the TALYS cache. Only `data/elm` contains O0393005.
- **O0393007 (90Zr) at 88.0° and 90.5°: corrected** (PI, 2026-12-01). EXFOR's ERR-T is 0.15 and 0.14 mb/sr on
  89.4 and 81.2 mb/sr (0.17 %), where the other 55 σ points carry 1.3–2.1 % and the neighbours (80.5–95.5°)
  1.6–1.9 %: a decimal slip for 1.5 and 1.4 mb/sr (1.7 %), which the curation now uses. Mechanism: the existing
  per-point uncertainty patch, `elm.UNCERTAINTY_PATCHES` (as for 10817007 and C0134004), applied by
  `elm_curate.apply_repairs` in the `elastic_diff_xs` notebook before munging; each of the two points
  gets a note on the record. Effect: in `data/elm` the 2 % floor still sets both errors (1.7 % < 2 %), so `y_err`
  is unchanged in `elastic_diff_xs` and `elastic_diff_xs_direct`; the published errors kept in
  `y_err_before_floor` go from 0.00153 / 0.00156 to 0.0153 / 0.0156 (σ/σ_R). That is what a corpus reverting the
  floor reads (`elm_evaluation.revert`, used by `scripts/curate_sm3.py` for its ELM picks), so the correction holds
  there too. O0393007 is not an sm3 pick, and no other corpus (KDUQ, CHUQ, Test or their evaluated copies)
  contains O0393005 or O0393007 (kduq, kduq_evaluated and kduq_evaluated_direct hold only O0393001 and O0393008,
  120Sn σ), so `data/elm` is the only corpus that changes. The TALYS cache is unchanged (errors only); the
  `_direct` sector was re-applied from it (`talys_compound.py apply --sector elastic_diff_xs`).
- **Ay:** the ELM-Lane likelihood does not read `elastic_ay` (its sectors are `elastic_diff_xs_direct`,
  `charge_exchange`, `neutron_total`, `proton_reaction_direct`), so the three Ay sets are recorded but unused there.

## 5. Carlson et al. 48Ca σ_R (2026-12-08)

**What.** R. F. Carlson, A. J. Cox, N. E. Davison, T. Eliyakut-Roshko, R. H. McCamis and W. T. H. van Oers, PRC 49,
3090 (1994), EXFOR C0462004: 48Ca(p,non) σ_R at 23.0, 25.3, 30.3, 35.1, 39.9, 45.3 and 48.0 MeV (7 points,
1.062–0.883 b), attenuation technique at the Manitoba cyclotron, target enriched to 90.81 % 48Ca. Added to
`proton_reaction` and `proton_reaction_direct` (PI, 2026-12-08). It is the corpus's first σ_R on 48Ca.

**Why it was missing.** (Superseded in stage 4: the from-scratch curation, `notebooks/elm/proton_reaction.ipynb`,
finds C0462004 through the EXFOR query; `ELM_ADDED_ROWS` and the script below were removed.) 48Ca is an ELM target
(β2 0.107 < 0.16), but `curate_elm_integral.py` took σ_R subentries
only from the test and kduq spec tables, and neither lists a 48Ca set. Those tables reproduce the published corpora,
so they are not changed: the subentry is an explicit ELM-only addition, `ELM_ADDED_ROWS` in
`scripts/curate_elm_integral.py` (removed), which rejected a row whose target is not an ELM
target. The same entry's 42Ca (C0462002) and 44Ca (C0462003) are not ELM targets (β2 0.245 and 0.251) and are not
added.

**Errors.** EXFOR's DATA-ERR is the authors' total, statistics and the target areal density added in quadrature
(ERR-ANALYS): 20–55 mb, 2.3–5.5 %, above the 2 % floor at every point, so the published errors are used as they are.
No separate normalisation uncertainty is stated (the paper is not in `papers/`), so the record has the repository's
default 5 %, as the group's other σ_R sets in ELM have: Carlson et al. O0330003/004 (40Ca, 208Pb; PRC 12, 1167
(1975)) and C0424006 (120Sn; CJP 73, 512 (1995)). Since
the areal density is already in the per-point total, that 5 % double-counts part of it; it is the conservative
choice, and a calibration that fits a free normalisation per set is not affected.

**Compound elastic.** TALYS 7629373 (the main checkout's `external/talys`, via `NN_TALYS_DIR`) was run for the new
system p + 48Ca at the 7 energies only; no other system's cache changed. CE is 3e-5 mb at 23 MeV and falls to 1e-7 mb
at 48 MeV (`ce_fraction_model` < 3e-8), so the `_direct` copy equals the measurement to 8 digits. TALYS's σ_R is
1092–945 mb, 3–7 % above the data.

**Rebuild.** `curate_elm_integral.py --sector proton_reaction` (X4-2025-12-31), `talys_compound.py run` for Ca_48
and `apply --sector proton_reaction`, `build_manifests.py`. Every other file in `data/` and `compound_elastic/` is
byte-identical to main (the four existing σ_R files and their `_direct` copies included); `data/elm/manifest.json`
changes only in the two σ_R sectors (15 → 16 sets, 73 → 80 points, entry C0462, target Ca-48). Test:
[tests/test_elm_integral.py](../tests/test_elm_integral.py).
