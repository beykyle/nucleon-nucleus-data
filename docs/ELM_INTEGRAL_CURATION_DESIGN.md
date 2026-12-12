# Design: curating σ_tot(n) and σ_R(p) for ELM from scratch (stage-4 item D-5)

Status: **design reviewed and decided (2026-12-09; decisions in section 11); curation in progress.** Implements item D-5 of the stage-4 data plan
(`elm/calibrations/consolidation/08_S4_DATA_PLAN.md`, with Kyle's 12-09 changes) and the error rules of item D′
(`elm/calibrations/elm_lane/PLAN_STAGE2_3.md`). Decisions that need Kyle are collected in section 11.

## 1. Why

`data/elm/{neutron_total,proton_reaction}` are made by `scripts/curate_elm_integral.py`, which takes only the subentries
the kduq and test supplement tables list for ELM targets, plus hand-added rows (`ELM_ADDED_ROWS`, now C0462004 48Ca).
It never searches EXFOR. What that misses:
- **120Sn σ_tot** (Rapaport, Harper, Carlton; 10639005 and others): never in ELM's training, although KDUQ was fitted
  with natural Sn and Carlton's 120Sn. Heavy ELM σ_tot covers only 40/48Ca, 64Ni, 90Zr, 112/124Sn, 208Pb (section 3).
- **48Ca σ_R** (Carlson, C0462004): added by hand on 2026-12-08 for the same reason.
- **Rare isotopes in inverse kinematics** (σ_R on 1-H-1): none in any ELM corpus.
- **Energies:** capped at 200 MeV, and starting at 0.1 MeV by a fixed cut rather than by what the data support.

ELM-light already searches EXFOR (`elm_light.integral_rows`), but through the tabulated-corpus machinery, with the
supplement's single-column error rule and `(p,non)` only. The heavy and light routes differ; this design makes one.

## 2. The route: the ELM notebook way

The other ELM sectors are a **query plus recorded judgements**: `elm_curate.query_*` asks exfor_tools for every data
set on every target, the decisions live as data in `elm.py` / `elm_light.py`, and a notebook per sector applies them
in a readable order, plots every set, and writes the sector. σ_tot and σ_R get the same:

- `notebooks/elm/neutron_total.ipynb` and `notebooks/elm/proton_reaction.ipynb`, each covering **both** corpora: the
  query runs over the ELM targets and the ELM-light targets (and their natural elements), and records are written to
  `data/elm` (A ≥ 40) or `data/elm_light` (12 ≤ A ≤ 40, 40Ca in ELM, as now) by target.
- `src/nn_corpora/decisions.py`: the decisions as data, each with its reason (exclusions, error-column roles,
  author normalisations, normalisation groups, point cuts, duplicates). `elm_curate.py` gains the functions that apply
  them (`query_integral`, `query_inverse`, `classify_errors`, `finalize_integral`).
- Order in each notebook: targets → query (forward; inverse) → parse repairs → exclusions (with reasons) → error
  classification per set (section 5) → normalisation groups → cleaning (section 6) → munge (units b, lab MeV,
  sorted, no thinning) → plot every set per target (count asserted, as in the other notebooks) → write → the
  agreement report (section 8).
- Records go through `serialize.write_sector` as every ELM record does (author errors, ELM evaluation: excluded
  targets, 2 % floor, marker); `talys_compound.py run/apply` then makes `proton_reaction_direct`.

**Replaced:** `scripts/curate_elm_integral.py` and `ELM_ADDED_ROWS` (deleted; C0462004 comes in through the query);
`elm_light.integral_rows` and the integral path of `scripts/curate_elm_light.py`; `tests/test_elm_integral.py`
(rewritten for the new route). The light curation of the angular sectors is untouched.

## 3. What exists (EXFOR X4-2025-12-31, survey 2026-12-09)

A survey (`scripts/survey_elm_integral.py`, deleted 12-12 with its CSV; in the git history) listed every index row for the queries of section 9 (1586 subentry/pointer data
sets, of which 30 are inverse-kinematics `TCC`, charge-changing, listed only) with energy range, error columns, SAMPLE, ERR-ANALYS, and whether the stage-1 snapshots (heavy corpus_6f9ace3,
light corpus_c149506), current main or the kduq/test tables hold it (`docs/elm_integral_inventory.csv`).
Counts below are **usable candidates**: quantity `SIG` (or `SIG,,EXP`), at least one error column, first point
≤ 300 MeV, not `TCC`. They are before any cleaning (duplicates, quantity checks, composition), so they are an upper bound.

**σ_tot, isotopic, ELM (heavy) targets** (sets; points ≤ 300 MeV; lowest–highest energy; sets in stage 1):

| target | sets | points | E range (MeV) | stage 1 | not in stage 1 (examples) |
|---|---:|---:|---|---:|---|
| 40Ca | 11 | 10023 | 4e-2 – 600 | 2 | 10136002–005, 12981002, 40585002 (1 pt at 14.2), 14269004 (natural sample) |
| 48Ca | 3 | 320 | 0.2 – 276 | 1 | 12955004, 40585005 |
| 64Ni | 4 | 5925 | 4e-6 – 575 | 1 | 20435005, 40813042, 41088005 |
| 86Sr / 88Sr | 3 / 2 | 21816 / 4843 | 6e-6 – 14.2 | 0 | 14261002/003, 13742002 |
| 90Zr | 12 | 17672 | 5e-5 – 600 | 4 | 13736002 (resonances), 11876002, 10225018/019, 11452011 |
| 92Zr / 94Zr / 96Zr | 7 / 5 / 1 | 1045 / 553 / 363 | 1e-3 – 14.2 | 0 | 10468005 (Guenther, 92Zr: same entry as the 90Zr set in stage 1) |
| 92Mo / 94Mo | 3 / 1 | 736 / 558 | 0.1 – 5.5 | 0 | 10277002/006, 10524006 |
| 112Sn | 3 | 493 | 2.5e-8 – 483 | 1 | 40813018, 40957003 |
| 116Sn | 4 | 90 | 0.02 – 14.2 | 0 | 12791002 (Harper 0.27–5 MeV) |
| 118Sn | 5 | 123 | 0.25 – 26 | 0 | 10817002 (Rapaport 5–26 MeV), 12791003 |
| **120Sn** | 5 | 13768 | 4e-5 – 26 | **0** | **10639005 (Carlton, 4e-5–0.12 MeV, resolved resonances), 10817003 (Rapaport 5–26), 12791004 (Harper 0.26–5)** |
| 122Sn | 5 | 4827 | 0.013 – 26 | 0 | 10817004, 12791005, 13148002 |
| 124Sn | 6 | 3201 | 0.014 – 483 | 1 | 10817005, 12791006, 13605002 |
| 138Ba | 1 | 4 | < 1e-3 | 0 | thermal only |
| 144Sm | 5 | 31732 | 4e-7 – 23 | 0 | 13587003–009 |
| 206Pb | 12 | 22700 | 1e-6 – 18 | 0 | 10047091, 12191006, 22716004, … |
| 208Pb | 17 | 18231 | 1e-6 – 600 | 3 | 10047092, 13732002, 41307003 (2 pointers), … |
| 42Ca / 44Ca / 148Sm (β2-excluded) | 1 / 2 / 2 | 1 / 253 / 28 | | 0 | recorded only |

So the heavy stage-1 σ_tot had 13 sets on 7 targets; EXFOR has candidates on every heavy ELM target except 138Ba
(thermal only), including 120Sn (5 sets), 116/118/122Sn, 92–96Zr, 86/88Sr, 92/94Mo, 144Sm and 206Pb. Many are
resolved-resonance transmission data below ~0.1–1 MeV (section 4).

**σ_tot, light targets:** 12C 39 (33 in stage 1, incl. natural samples coded as 12C), 16O 12 (12), 18O 6 (4), 20Ne 1
(0), 24Mg 1 (1), 28Si 4 (2), 32S 1 (1), 40Ar 2 (2); none for 26Mg, 30Si, 34S. Natural elements: natC 117 (87 used as
12C in stage 1), natO 48 (39), natNe 5 (1), natSi 49 (30), natS 44 (29), natAr 7 (2), natMg 36 (0; < 90 % rule).

**σ_R(p), forward:** heavy isotopic 40Ca 4 (4 in stage 1), 42/44Ca 1/1 (C0462002/003), 48Ca 1 (C0462004, on main
since 12-08), 64Ni 1 (O0081011), 90Zr 4 (3), 92/94/96Zr 1/1/1, 112Sn 2, 116Sn 4, 118Sn 3, 120Sn 5 (4), 122Sn 1,
124Sn 2, 208Pb 5 (4); mostly 1–7 points each (Carlson/Alberta C0424 Sn isotopes 22.8–47.9 MeV, Ingemarsson O0579 at
65.5 MeV, C1217 at 14.5 MeV). Light: 12C 14 (11), 16O 4 (4), 20Ne 1, 24Mg 1, 28Si 1, 40Ar 1 (all in stage 1);
natC 5, natSi 2. Heavy natural: natCa 2, natNi 6, natZr 2, natMo 1, natSn 2, natPb 5.

**σ_R(p), inverse kinematics on 1-H-1** (28 usable candidates by the filter above, plus 14 coded as coupled reactions):
de Vismes O1011006–026 (9Li, 9–11Be, 21–24F, 23–26Ne, 25–29Na, 29–32Mg; 34–67 MeV/u; ERR-T 5–6 %); Tanaka/
Yamaguchi E2174/E2350 (19,20,22C, 9Be at 40 MeV/u); Kanungo E2018003 (17B, coded ABS: an interaction cross section, ±30 %); and, coded as
coupled reactions (section 10, issue X5), Tanaka E2707 (13–15B, 46–120 MeV/u), Du E2720 (15,16C), Moriguchi E2669
(17Ne) and E2794 (17F, 66–461 MeV/u), E2710 (11Be), E2437/E2474 (11Li, 14Be), E2616 (136Xe at 168 MeV/u). **No
inverse-kinematics σ_R(p) exists for any isotope of Ca, Ni, Sr, Zr, Mo, Sn, Ba, Sm or Pb** below 300 MeV/u in this
release (136Xe is the only A ≥ 40 one; the 32–35Mg D0643 sets are at 900 MeV/u). So for the heavy ELM domain the
inverse-kinematics part is empty; it matters for ELM-light (F/Ne/Na/Mg) and the p shell.

**Natural and enriched samples (D-8),** σ_tot / σ_R forward, usable candidates (sets / points ≤ 300 MeV), by what
EXFOR says of the sample (heuristic from the SAMPLE text; to be checked set by set):

| sector, domain | natural element | isotope code but natural sample | isotopic, ENR= given | isotopic, enrichment in text | isotopic, nothing stated |
|---|---|---|---|---|---|
| σ_tot heavy | 281 / 184505 | 4 / 5831 | 18 / 33529 | 53 / 59951 | 45 / 59994 |
| σ_tot light | 306 / 122839 | 13 / 36624 | 3 / 5274 | 3 / 5768 | 47 / 3948 |
| σ_R heavy | 18 / 27 | 2 / 7 | 0 | 28 / 114 | 7 / 23 |
| σ_R light | 10 / 93 | 5 / 37 | 1 / 7 | 4 / 15 | 12 / 173 |

Other sectors (raw EXFOR index, subentries on the natural elements of ELM/ELM-light targets, all energies, before
any filtering): (n,n) dσ/dΩ 539, (p,p) dσ/dΩ 112, n A_y 59, p A_y 42, (p,n) 1 (natNi). By element: natC 92/13/6/6,
natPb 98/4/18/4, natNi 54/16/8/6, natSi 52/12/3/3, natSn 43/4/6/1, natZr 41/0/4/1, natMg 20/41/2/3, natCa 27/10/0/9
((n,n)/(p,p)/nA_y/pA_y); the rest smaller. These need the same composition metadata when the angular sectors take
natural targets (D-8; outside D-5).

Examples the composition fields must handle: 13569018 "208Pb" is radiogenic Pb mixed with natural Pb (composition in
SAMPLE); 13569012 "90Zr" is an enriched ZrO2 sample (oxygen subtracted); 10338003 natZr is Zircaloy-2 (98.2 % Zr,
1.3 % Sn, …); 14269004 "40Ca" is natural Ca (dropped in stage 1); 10047089 "208Pb" resolved to natural Pb (dropped).

## 4. Energies

- **Upper end: 300 MeV** (lab, per nucleon for inverse kinematics), for both sectors. The ELM evaluation's elastic
  windows stay as they are until D-6.
- **Lower end: as low as the data are usable, not a fixed cut** (Kyle 12-09: extrapolating to 0 MeV is a goal).
  Every point down to the lowest measured energy is curated; nothing below 0.1 MeV is dropped by the curation. Each
  point instead carries a region flag, so a calibration chooses what to average and what to leave out:
  - `resolved`: below the energy where the target's σ_tot shows isolated resonances (transmission dips; e.g. 90Zr
    13736003 reaches 0 at 13 keV; 208Pb resonances up to ~1 MeV). Not describable by an energy-averaged optical
    model even after averaging if the averaging width is below the level spacing.
  - `unresolved`: overlapping or fluctuating structure that energy averaging (Lorentz, width I) makes usable, with an
    uncertainty that grows as the energy falls.
  - `smooth`: above the fluctuation region.
  The boundaries are set per target **from the data** (section 4.1), cross-checked against the evaluated libraries'
  resolved-resonance upper limits (ENDF/B-VIII.0 / JEFF-3.3 MF2 ranges; numbers only, no files committed).
- **Per-set metadata for energy averaging** (new fields in the record, `data` per point where marked):
  `energy_resolution` (per point, MeV, from EN-RSL/EN-RES or EN-ERR, FW→HW stated; today x4i3 folds FW/2 into
  `x_err` without saying which), `bin_width` (EN-MIN/EN-MAX, or the authors' averaging, e.g. Finlay "averaged over bins
  of 1 % of the energy"), `region` (per point, as above), and the set's `energy_range`.

### 4.1 Fluctuations: a library function and per-set inputs, not a stored table

What the likelihood needs (designed with stage-4 item G) is the fluctuation of the **averaged** datum about the
optical-model (energy-averaged) value. That depends on the averaging width I, which is a likelihood choice, so the
corpus does not store one fixed estimate. Instead (review 12-09):
- **Per-set inputs in the record:** per-point `energy_resolution` and `bin_width` (and the authors' averaging, e.g.
  Finlay's 1 %-of-energy bins, Harper's ±50 keV), the `region` flag, and the set's normalisation group, so an estimate
  can be made per set, after normalisation, and aware of resolution (a set measured with 1 keV resolution fluctuates
  more than one averaged over 100 keV at the same energy).
- **A library function** in nnd, e.g. `nn_corpora.fluctuation.estimate(records, width=I(E), ...)`: per set (sets
  first put on a common scale by their normalisation, or with a fitted per-set scale), Lorentz-average with a width
  that scales with energy or with the level spacing (a fixed 0.5 MeV means nothing at keV energies: I(E) = c·E, or
  I = k·D(E) with D the s-wave level spacing where known), and return the relative scatter of the averaged values
  about a smooth reference beyond their propagated statistical errors, with counts and the effective number of
  independent averages. Deterministic, tested on a synthetic resonance ladder; the calibration calls it with its own I.
- The 2026-10-14 table in ELM_CALIBRATION_DATA.md §2 (208Pb 16–51 % at 0.1–0.75 MeV, 40Ca up to 140 %, 90Zr 64 %) is
  the unaveraged version and the first test case. The resolved/unresolved boundary per target is reported from the
  same function (where the scatter stops falling smoothly with energy) for review, not applied silently.

## 5. Errors: classify every set

Today the tabulated route keeps **one** error column per set by the supplement's preference rule (ERR-T > DATA-ERR >
ERR-S > ERR-DIG > ERR-SYS), adds Pruitt's ERR-SYS per point by hand, and gives a 5 % normalisation unless
`author_errors.NORM` has the authors'. The new route classifies each column of each set, from the EXFOR labels, the
ERR-ANALYS text, and the paper where EXFOR is unclear:

| role | meaning | goes to |
|---|---|---|
| `stat` | per-point, uncorrelated (counting) | `y_err_stat` (and the diagonal) |
| `sys_point` | per-point systematic that varies with energy (dead time, background, ERR-SYS of water samples) | `y_err_sys_point`; in `y_err` by default; flagged as energy-correlated |
| `total` | the authors' total per point | `y_err` (no split possible; noted) |
| `norm` | overall scale (target thickness/areal density, flux, enrichment) | `norm_err` (fraction) |
| `reader` | digitisation | as `author_errors` (reader-only sets dropped or restored from the paper) |

Each record then carries `y_err` (as now: what the 2 % floor and existing loaders use), `y_err_stat`,
`y_err_sys_point`, `norm_err`, `norm_err_source` (`author: <citation>` or `default`), `norm_group` (section 7) and a
one-line `error_model` statement. A set with no stated error is dropped (as now). Defaults stay as decided (5 %
normalisation where the authors give none; 2 % floor), so the classification changes no numbers unless a rule below
does.

**D′ rules built in:**
- **10377008** (EXFOR `14-SI-OXI(N,TOT)`: SiO2 filed as natural Si, used as 28Si in light; ×2.6): excluded; and the
  query rejects compound/chemical target codes (OXI, CMP, …) outright (section 10, issue N4).
- **Finlay 13569**: the authors' normalisation from each subentry's own ERR-ANALYS, **uniformly in heavy and light**:
  "< 3 %" on 13569004 (natN), 010 (40Ca), 012 (90Zr) — the three the authors renormalised to ORNL data (N −5 %,
  Ca +2 %, Zr −2.5 %) — and "< 0.5 %" on every other subentry (including 003 natC, 005 natO, 009 natSi, 014 natSn,
  018 208Pb, which light and the tables now give 5 %). Normalisation group **per target** (13569/Ca, 13569/Zr,
  13569/Pb, 13569/C, …), so 3 % and 0.5 % sets are not one fully correlated mode. 13569006/007/015/016 ("final
  values being withheld pending renormalization") are excluded.
- **14269002 pointers 1 and 2** (Shane, natC): EXFOR's SAMPLE says two natC samples, 25.42 mm (1/n = 4.72 b/atom)
  and 12.71 mm (9.46 b/atom): two transmission measurements in one run, ERR-S counting only. Pointer 2 (the thinner
  sample) is systematically higher: mean +0.4 %, up to 2.4 %, 6 of 42 rows differ by more than 1 %, largest 2.9σ
  (review 12-09). So not a duplicate, and not identical within statistics: a sample-dependent systematic (thickness,
  in-scattering) of a few tenths of a per cent. Options in section 11.
- **Pruitt 14661 ERR-SYS** (thickness-only for the solid samples: 0.06 % Sn, 0.5 % Ni; energy-dependent 0.27–1.23 % for
  the water samples): classified `norm` (solid) and `sys_point` (water); **not** used as the set's overall
  normalisation; the solid samples keep the default (few-%) normalisation, the thickness term noted. Citation PRC 102,
  034601 (2020).
- **10468, 10338, 14269003:** EXFOR gives one combined per-point column each, but already states the systematic
  part for two of them:
  - 10468002 (Guenther, 90Zr) and 10468005 (92Zr): DATA-ERR "includes statistical error (2 to 5 %), systematic
    uncertainties (< 3 %)". Proposal: `norm_err` 3 % (authors'), per-point error reduced to the statistical part by
    removing 3 % in quadrature where the combined error exceeds it (floor: the 2 % ELM floor), noted.
  - 14269003 (Shane, 48Ca): DATA-ERR "counting statistics and systematic uncertainty due to oxidation of sample (up
    to 1.5 %)": a sample-scale term. Proposal: `norm_err` 1.5 %, per-point error reduced by 1.5 % in quadrature.
  - 10338004 (Stooksberry, 90Zr): "includes statistical and systematic uncertainties", no size: kept `total`, default
    normalisation, unless the paper (NSE 51, 235 (1973)) gives the split.
- **Harper 12791002–006** (116–124Sn, natC 12791007; PRC 26, 1432 (1982)): EXFOR STATUS "(CURVE) Fig. 6", HISTORY
  "digitized the cross section curves per S. Mughabghab", and a DATA-ERR that is a placeholder (10 %, review 12-09),
  while ERR-ANALYS states the authors' errors: 1.0–1.8 % below 2.3 MeV, 2.0–2.4 % from 2.3 to 5.0 MeV (fluctuations
  2–3× statistics included), with ±50 keV averaging. So: `digitized: true` (reader provenance, as `author_errors`
  treats reader columns), y_err from the paper's statement (energy-dependent, as stated), `bin_width` 0.1 MeV, and
  the authors' remark that unresolved fine structure is visible below 1 MeV kept in the notes.
- **Changelog per set** (old → new: points, energies, y_err, norm, group) in the agreement report, and loader
  regression tests (old snapshot vs new records of every set that exists in both).

## 6. Cleaning

- **Targets:** natural and enriched samples are **kept** (D-8, section 7.1), not dropped: the stage-1 drops (14269004
  natCa, 10047089 natPb, the natural heavy sets the supplement tables list) come back with their composition. Natural
  samples coded as an isotope are found from the SAMPLE text (as `elm_light.natural_sample`) and recoded as natural.
  Compound samples (oxides, Zircaloy, teflon, water) carry their composition and the subtraction the authors made.
- **Duplicates:** within an entry (pointers of one subentry, as 14269002; renumbered subentries) and across entries
  (the same data re-reported, compared point by point on common energies, relative difference and identical values),
  every flagged pair listed with its evidence; drops are decisions, not automatic.
- **No minimum-points criterion** (Kyle 12-08): one-point sets stay (de Vismes O1011, single-energy σ_R).
- **Outliers:** flagged, not dropped: a set whose median ratio to the other sets of the target at common energies is
  off by more than 3× their combined errors, and isolated points (EXFOR STATUS remarks such as Moxon 22184003 "not
  meaningful above 5 MeV", kept as `POINT_ENERGY_MAX`).
- **Quantity:** only `SIG` (and `SIG,,EXP`); not `CALC`, `RAT`, `AV` derived, `TRN` (transmission; listed in the
  inventory), `(P,NON),PAR` (partial: F1089011 18O is inelastic, not σ_R), `TCC`.
- **EXFOR coding errors** found on the way (O0325005 19F tabulates the teflon molecule) are listed and reported to
  the NRDC through the coordinator, not patched silently.

## 7. Grouping by experiment

`norm_group` names the normalisation mode a calibration should share between sets: by default the EXFOR **entry**
(one experiment; the current `elm_lane.data.norm_group` rule for integral data), with explicit splits where the
authors give different normalisations within an entry (Finlay, by target) and merges only where the paper states
one common scale across entries. The stage-4 entry-level train/hold-out split (D-2) assigns whole groups.

### 7.1 Target composition (D-8, Kyle 12-09)

Every record gets a `composition` block, written by the curation and read by `nn_corpora.read`:

```json
"composition": {
  "kind": "isotopic | enriched | natural | compound | unknown",
  "isotopes": [[A, Z, fraction], ...],            // atom fractions of the element measured, summing to 1
  "fraction_err": [..] | null,                     // where the source states uncertainties (purity +- x)
  "source": "EXFOR SAMPLE (ENR=...) | paper <ref> | IUPAC/CIAAW 2021 isotopic abundances (version) | assumed",
  "other_elements": "e.g. ZrO2: O subtracted by the authors; Zircaloy-2: 1.3 % Sn not subtracted",
  "note": "free text"
}
```
- **Priority of sources:** EXFOR isotopic-composition fields (`ENR=` codes in SAMPLE), then SAMPLE text, then the
  paper's table, then (natural samples only) the IUPAC/CIAAW representative abundances with the table's version.
  `kind: unknown` when an isotopic code has no stated enrichment and no paper is at hand: kept and flagged (decision).
- **Test cases:** 14269003 "48Ca" is ENR 0.923 with 0.07 40Ca (`isotopes` [[48,20,0.923],[40,20,0.07],…]);
  14661006 "64Ni" ENR 0.922; 13569018 "208Pb" radiogenic + natural Pb; 13569012 ZrO2 enriched in 90Zr; 10338003
  Zircaloy-2. Stage 1 treated the first two as pure isotopes.
- `target` stays as EXFOR gives it (A = 0 for natural), so file names and existing loaders are unchanged; ELM-light's
  "natural used as dominant isotope" rule becomes a reader-side choice from `composition` (the current
  `natural_target` flag is kept for compatibility).
- **Manifest:** per sector, counts by `composition.kind` and the elements/isotopes involved, so a calibration sees
  which isotopes its inputs tables need.
- **Further schema additions** (with the error-role and averaging fields above):
  - inverse kinematics: `inverse_kinematics: true`, `nucleus` (the beam nucleus, which is what `target` names),
    `energy_per_nucleon` (MeV/u, with how it was obtained: EXFOR MEV/A, or EN/A from a total energy) and the
    equal-velocity proton energy used as `x`; `measured_quantity`: `sigma_R` (NON/R) or `sigma_I` (ABS, interaction)
    — never mixed silently;
  - reader provenance: `digitized: true` (STATUS CURVE, or a reader/digitisation column or history) with the source
    figure, so a calibration can treat digitised sets separately.
- **What the model side (rxmc composite target) needs from this:** the isotope list with fractions (and optionally
  their uncertainties) per set; the element; whether other elements were subtracted; the observable type for the
  weighting rule (σ-like linear in fractions; A_y σ-weighted, which needs the per-isotope σ at the same angles, so the
  model computes both); a threshold rule for dropping minor isotopes is a model option, not stored.

## 8. Verification against the kduq and test tables (agreement report)

The supplement tables are independent of this search, so they test it. For every kduq/test `neutron_total` and
`proton_reaction` row whose target is an ELM or ELM-light target (isotopic or natural):
- **in both:** points in the common energy range, median and maximum |relative difference| of values at matched
  energies, ratio of errors (point and normalisation), and why they differ (thinning to 1/MeV in the supplement,
  window, author errors, floor);
- **only in the tables:** why the search did not keep it (natural target, quantity, no error, exclusion) — each must
  have a reason, or it is a search bug;
- **only in the search:** new sets, with reference and energies (expected: 120Sn, C0462, inverse kinematics, …).
The same report compares with the stage-1 snapshots (heavy corpus_6f9ace3, light corpus_c149506) and current main per
target: sets, points, energy range, norm — the data changelog D-7 builds on. Written to
`docs/elm_integral_agreement.md` (+ CSV), regenerated by the notebook.

## 9. Search queries (EXFOR X4-2025-12-31, index + raw-file grep)

Index (`index.tbl`, `theworks`), every target T in the ELM list (all of `BETA2_BY_TARGET`, including the β2-excluded
42/44Ca and 148Sm for the record), the ELM-light list, and their natural elements:
1. `projectile='N' and reaction='N,TOT' and target=T` — σ_tot (quantities SIG; TRN listed, not curated).
2. `projectile='P' and reaction in ('P,NON','P,R','P,ABS','P,INT','P,TOT') and target=T` — σ_R; P,TOT only to record
   that it is widths/attenuation, not σ_R.
3. `target in ('H-1','H-0') and (reaction like '%,NON' or '%,R' or '%,ABS' or '%,INT' or '%,TOT')` with projectile
   A ≥ 9 — inverse kinematics, all isotopes (ELM targets and rare isotopes); `TCC` (charge-changing) listed only.
4. Forward codings of inverse experiments (`P,NON` on a rare-isotope target, e.g. E2794002 is indexed both ways) —
   deduplicated by subentry.
5. Raw-file grep of `db/*/*.x4` for `(N,TOT)` and `(P,NON|R|ABS)` and `1-H-1(…,NON|R|ABS)` on the targets, to catch
   subentries x4i3 does not index or parse (the light sigr search found two this way).
Literature (not EXFOR): Carlson's σ_R compilation (ADNDT 63, 93 (1996)); de Vismes 2002 22Ne (in the abstract, not
compiled); RIKEN/GSI/FRIB σ_R(p) and σ_I(p) on Ca, Ni, Sn isotopes in inverse kinematics; any σ_tot above 200 MeV on
the targets (Abfalterer et al. 2001 to 500 MeV, LANSCE). Recorded with reference; added only if in EXFOR or from a
table in the paper (never digitised by us without a decision).

## 10. Issues in nucleon_nucleus_data and exfor_tools this curation hits (D-5b)

Concrete, found while designing (X = exfor_tools, N = nucleon_nucleus_data). "Small" ones can go on a fix branch now;
the rest are proposals for phase 2.

| # | where | issue | evidence | proposed fix | size |
|---|---|---|---|---|---|
| X1 | `reaction.query_for_reaction` | Heavy-ion projectiles cannot be queried: the projectile symbol is written `F-17`, EXFOR's index has `9-F-17` (Z-SYM-A) for projectiles; inverse kinematics (`Reaction(target=(1,1), projectile=(17,9), process="NON")`) returns nothing | index: 0 rows with projectile `F-17`; E2794002 coded `9-F-17,NON` | Z-SYM-A for projectiles with A > 4 in the query; `Reaction(..., inverse=True)` helper (04_upstream_libs E2) | M |
| X2 | x4i3 units, `parse_inc_energy` | `MEV/A` incident energies are not an x4i3 energy unit; every inverse-kinematics σ set except O1011 uses it. O1011 gives the total beam energy in MeV, so EN/A must be applied by hand | inventory `e_units` | an `EnergyDistribution` option: per-nucleon energy (MEV/A, or EN/A_proj) and the equal-velocity proton energy; unit table entry | M |
| X3 | `parse_energy_distribution` | blank error cells become 0 (`np.nan_to_num`), so a multi-pointer integral subentry gets zero-error points (the angular bug fixed in nnd `elm_curate.drop_other_pointers_rows`) | same code path as ELM_CALIBRATION_DATA §4 | keep NaN; let the caller drop or flag | S |
| X4 | `parse_inc_energy` (x4i3 column pairs) | EN-RSL-FW (×0.5), EN-RES, EN-ERR and EN-MIN/EN-MAX half-widths all land in one `x_err`; the record cannot say which. Energy resolution / bin width is exactly the averaging metadata of section 4 | x4i3 `incidentEnergyParserList` | return the source label (or kind) with `Einc_err`; nnd stores it as `energy_resolution` / `bin_width` | S–M |
| X5 | x4i3 / `is_match` | Coupled REACTION codings (two codes for one data set, e.g. forward and inverse) come back as the string "Coupled" instead of reaction objects; the quantity match fails, so 37 rows (43 with the listed TCC sets), including 14 inverse-kinematics σ_R sets (E2707, E2720, E2669, E2794, …), are invisible to the query | inventory `quantity` = "Coupled" | in exfor_tools, expand a coupled reaction into its codes and match any | M |
| X6 | `is_match`, x4i3 target | Compound/chemical target codes (`14-SI-OXI`) parse as the natural element; 10377008 SiO2 became 28Si | ELM-light, sigtot review | reject (or expose) non-numeric mass codes | S |
| X7 | `EnergyDistribution.parse_subentry` | every ERR column (except EN/E-LVL/E-EXC) is passed as a statistical error unless the caller names roles; ERR-SYS, ERR-1..n of integral sets are summed per point by default | code | integral route passes explicit roles (section 5); document the default | S (doc) |
| X8 | `parse_energy_dependent_xs` | error columns must have the data's units unless PER-CENT; to verify whether x4i3 converts MB data but not MB errors (mismatch raises) | code reading; not yet seen in data | test on an MB-unit set in phase 2; convert errors with the data | S |
| X9 | nnd pin | nnd's submodule pins exfor_tools c623ddd; origin/main is 5179900 (charge-exchange polarisation parsing) | git | bump with the curation PR | S |
| X10 | index vs x4i3 keys | 30 index rows have no x4i3 data set under the same (subentry, pointer) (e.g. 10001013 pointer 2, 13587004 pointer 3, 22184002) | inventory | check whether x4i3 drops the pointer or the subentry fails to parse; report | S (investigation) |
| N1 | `errors.PREFERENCE` | the supplement rule keeps one error column per set; for integral sets it discards systematic columns (Pruitt ERR-SYS needed a hand rule) | errors.py, author_errors.SYS_COLUMN | the integral route classifies every column (section 5); the tabulated corpora keep the supplement rule | M (new code) |
| N2 | `author_errors.NORM` | keyed by heavy Finlay subentries only (13569010/012/018), so the same experiment has 0.5–3 % in heavy and 5 % in light | author_errors.py | per-subentry rule from ERR-ANALYS, applied to every corpus (D′) | S |
| N3 | `curate_elm_integral.py`, `curate_elm_light.py` | monkey-patch `corpus.load_sector` and the global `NEUTRON_TOTAL_POINTS_PER_MEV`; heavy took only the first pointer of a subentry | scripts | removed by the new route | — |
| N4 | `elm_light.integral_rows` | `(p,non)` only; misses `(P,R)`/`(P,ABS)` and all inverse kinematics; quantity filter excludes `SIG,RAW`-style sets silently | elm_light.py | replaced by `elm_curate.query_integral` / `query_inverse` | — |
| N5 | record schema | no fields for error roles, normalisation group, composition, energy resolution/bin width, resonance region; consumers infer from notes | serialize | new optional fields (sections 4, 5, 7.1), read by `nn_corpora.read` (D-4 branch) | M |
| N6 | `elm_evaluation.EXCLUDED_SUBENTRIES`, natural drops | natural samples are dropped (14269004; natural records after curation); D-8 keeps them | elm_evaluation.py, curate_elm_integral.py | drops become composition metadata | S |
| N7 | file layout | records of nuclei outside the ELM tables (rare isotopes) are written fine, but the calibrations' loader maps symbols through a fixed table (`elm_lane.data.SYMBOL`) and would fail | calibration side | calibrations read through `nn_corpora.read` (D-4) | — |
| N8 | TALYS CE above 200 MeV | `proton_reaction_direct` needs CE for 200–300 MeV and for unstable nuclei; CE is < 1e-7 of σ_R above ~50 MeV (48Ca, §5) | ELM_CALIBRATION_DATA §5 | set CE = 0 with a note above a stated energy (e.g. 50 MeV) instead of running TALYS there; TALYS for the rest | S |
| N9 | EXFOR coding errors | O0325005 (19F, values are the teflon molecule), F1089011 (18O `(P,NON),PAR` is inelastic), 13569006/007/015/016 (withheld pending renormalisation) | sigr_check, inventory | excluded with reasons; list for the NRDC | S |
| N11 | EXFOR coding / transcription errors (review B, 12-10) | 40617008 (Pasechnik 94Zr): SAMPLE code `(40-ZR-100,ENR=0.922)`, the text lists Zr-94 at 92.2 %; 13569018 (Finlay 208Pb): SAMPLE gives R208 208Pb 75.53 % and natural Pb 54.4 %, the paper's Table II 72.53 % and 52.4 % (75.53 makes the R208 listing sum to 103 %); 13569018 DATA-ERR 0.008-0.03 % of the value (implausibly small for a difference measurement) | EXFOR SAMPLE vs text / Finlay PRC 47, 237 Table II | 40617008 recoded by `COMPOSITION_OVERRIDES` with the reason; 13569018 composition from the matched thicknesses (unaffected); all three to the NRDC list | S |
| X11 | x4i3 `X4DataSection` row collapse (`exfor_section.py:256`) | multi-line data rows (> 6 columns) are joined with `line[0:67]`, which takes column 67 (the first character of the record ID) into the row: every continuation-line field is read one column late (two on a third line). Silent when the shifted text still parses (23755002 row 1: 1.3178 read as 21.3178, 0.14902 as 1.4902; labels '2DATA', '2ERR-S'), a BrokenNumberError otherwise. All 23 BrokenNumberError entries of the raw-file search (10455, 10628, 10791, 11599, 11671, 11983, 12886, 20742, 21808, 22027, 22075, 22386, 22451, 22813, 22921, 23405, 23658, 23755, C1863, O0150, O0475, O0732, O0741) parse once each line is cut to columns 1-66, including the lone "." and "O ... 1" cases: none is malformed EXFOR. Corpus impact: only 22113003 and 40075004 have > 6 columns, and their shifted 7th column (FLAG, MISC2-ERR) is not curated | reproduced 12-10 (scratch script reparse66.py) | x4i3: `[0:66]`; until then, nnd's raw-file reader can cut lines to 66 columns before `X4Entry` (proposal, not applied: it would add the 23 entries' sets) | S |
| N10 | `munge.homogenize_units` (munge.py:238–240) | With exfor_tools s4-exfor-fixes, inverse-kinematics sets come back with `Einc_units` / `x_units` = `"MEV/A"` (per-nucleon columns as given; a total beam energy in MEV divided by A_proj). `homogenize_units` accepts only `"MeV"` and raises. First case: **F0818002**, 18O(p,p) at 43 MeV/A, which failed to parse before (TypeError on the MEV/A energy column) and is now returned by the angular ELM queries (24 points; the only new angular set in the before/after comparison of the exfor_tools branch). Not implemented yet | exfor_tools s4-exfor-fixes review, angular before/after | the curation must handle `MEV/A` explicitly, never by relabelling: either keep the set with an `inverse_kinematics` flag (A_proj, the per-nucleon energy as given) and the equivalent proton energy (equal velocity, Section 4) as the record energy, or drop it with a stated reason (e.g. "inverse kinematics, MEV/A; not in the ELM angular corpus"); the angular and integral routes must make the same choice | S |


## 11. Decisions needed from Kyle

"Reviewer (12-09)" is the phase-1 review's view where it gave one ("—" where it did not comment); the last column is
Kyle's decision (12-09), which the curation follows.

| # | question | options; recommendation (this note) | reviewer (12-09) | Kyle (12-09) |
|---|---|---|---|---|
| 1 | Rare isotopes in inverse kinematics: where, and which nuclei | sector: (a) same `proton_reaction` of elm/elm_light, flagged, keyed by the nucleus; (b) separate `proton_reaction_inverse`. Nuclei: (i) all A ≥ 9 found; (ii) Z of the ELM/ELM-light range (F–Mg and up); (iii) only neighbours of ELM targets. **Rec. (b) + (ii)**, p shell recorded, not written. Nothing exists for A ≥ 40 below 300 MeV/u except 136Xe | schema must carry `inverse_kinematics`, nucleus, energy per nucleon, σ_R vs σ_I (adopted, 7.1) | (b) separate `proton_reaction_inverse`, default hold-out/extrapolation tests. Scope: de Vismes O1011 (F–Mg, 9Li, 9–11Be), RIKEN B/Be/C (E2174, E2350, E2437, E2474, E2669, E2707, E2710, E2720, E2794, E2018; σ_I vs σ_R flagged per set), 136Xe E2616005; ≤ 300 MeV/u (D0643, E2012 listed, not written); WID entries excluded; coupled codings and MeV/A handled; energy per nucleon recorded |
| 2 | 14269002 pointers 1 and 2 (natC, two thicknesses, one run) | (a) keep both, one normalisation group; (b) thicker only; (c) average. **Rec. (a)**, with a per-pointer scale allowed by the group | pointer 2 (thinner) systematically higher, +0.4 % mean, up to 2.4 % (6/42 rows > 1 %, max 2.9σ): a sample-dependent systematic, so they are not interchangeable | weighted average of the two thicknesses, their spread as a systematic |
| 3 | Low energies | every point to the lowest measured energy with `region` flags (**rec.**), or a curated floor (e.g. 1 keV); heavy σ_tot grows from ~26k to ~160k points | — (F3 assumes the per-point flags and resolution fields) | curate unresolved + smooth points; resolved-resonance points only feed the fluctuation/boundary estimates (not written) |
| 4 | Fluctuation estimate | **library function + per-set inputs** (4.1, revised), not a stored per-target file | per set, resolution-aware, after normalisation; I(E) scaling with E or level spacing; the needed quantity depends on I, a likelihood choice (adopted) | library function + per-set inputs (resolution-aware), no stored file |
| 5 | Pruitt 14661 solid samples: normalisation | default 5 % as now, or a stated few-% (2–3 %, citing Pruitt vs Finlay natSn −1.4 %); thickness term recorded, not used as the normalisation (D′). No recommendation: the stage-1 σ_tot review found no support for a universal 3 % and the heavy hold-out (one shared mode) cannot discriminate | — | 2–3 %, chosen from the paper's stated scale/thickness budget, basis stated |
| 6 | 10468 / 14269003 / 10338: systematics into `norm_err` | **10468: 3 % and 14269003: 1.5 % from EXFOR's own statements** (5, revised); 10338: keep total unless the paper splits it | EXFOR already states 10468 "< 3 %" and 14269003 "up to 1.5 %" (oxidation, a scale term) | set by set; EXFOR's own statements when they suffice, the paper only otherwise |
| 7 | Composition: unknown-enrichment isotopic sets, and enriched samples | keep unknown ones flagged `unknown` (**rec.**) or drop; record every stated enrichment (no longer treat ENR 0.92 as pure); threshold below which an "isotopic" set is modelled as a mixture (e.g. < 90 %) | 14269003 48Ca ENR 0.923 (7 % 40Ca) and 14661006 64Ni ENR 0.922 were treated as pure: must be recorded (adopted as test cases, 7.1) | keep flagged; ≥ 90 % = isotopic; calibrations exclude `unknown` by default |
| 8 | Duplicates and outliers | flag with evidence, decide case by case (**rec.**), or drop every flagged pair (ELM-light 11-10 choice for angular data) | — | flag only, case by case, listed for Kyle |
| 9 | Upper energy now | 300 MeV for σ_tot and σ_R in this curation (**rec.**), before D-6 extends the other sectors | — | curate to 300 MeV; calibration windows stay at 200 MeV until the D-6 checks pass |
| 10 | TALYS CE for σ_R above ~50 MeV and for unstable nuclei | CE = 0 with a note (**rec.**; CE < 1e-7 of σ_R at 48 MeV in 48Ca), or run TALYS | — | CE = 0 above ~50 MeV and for unstable nuclei, threshold justified from existing TALYS runs |
| 11 | One PR or two | heavy + light in one branch (**rec.**, one route), or light separately | — | one nnd PR (heavy + light); exfor_tools fixes as a separate PR first |
| 12 | Single points with "error not specified" (Dyumin 40585, 14.2 MeV, ten isotopes) | keep with their column, or drop as unsupported (EXFOR says the error source is not specified). No recommendation | — | drop |
| 13 | Harper 12791 (digitised curves, placeholder DATA-ERR) | **paper errors (1.0–2.4 %), `digitized` flag, bin_width 0.1 MeV** (5), or drop as digitised | digitised (STATUS CURVE), DATA-ERR a 10 % placeholder, authors' errors in ERR-ANALYS, ±50 keV averaging (adopted) | (not asked; Harper treatment as proposed unless Kyle says otherwise) |
| 14 | D-4 snapshot PR (s4-snapshot-tools) | open now | approved with minor fixes (done: e249484) | open |

## 12. Implementation notes (phase 2, 2026-12-09)

What the implementation does where this note left a choice open, or differs from it. Code:
`src/nn_corpora/integral_curate.py` (re-exported by `elm_curate`), decisions `src/nn_corpora/decisions.py`,
`src/nn_corpora/fluctuation.py`, driver `scripts/build.py` (the notebooks run the build steps until 12-12; now views,
`scripts/make_notebooks.py`), report `scripts/elm_integral_agreement.py` →
`docs/elm_integral_agreement.md`, `docs/elm_integral/*.csv`, curation logs `docs/elm_integral/<sector>_log.json`.

- **Functions live in `integral_curate.py`**, imported into `elm_curate` (section 2 named `elm_curate`): the angular
  module stays readable.
- **Low-energy limits (decision 3; superseded after the checkpoint-(a) review):** 1 eV floor for every target; then
  the lower of (a) the energy where a 5 %-of-E average covers 5 s-wave spacings D0 (RIPL-3) and (b) the top of the
  ENDF/B-VIII.1 resolved-resonance range (both from TALYS, `external/resonance_limits.csv`,
  `scripts/make_resonance_limits.py`); 12C is smooth potential scattering below 2.08 MeV and keeps the floor; then
  `fluctuation.boundary` on the data above, if higher. The thermal D0 alone would put 208Pb at 9 MeV and 28Si at
  33 MeV (spacings shrink fast with excitation), hence the lower of the two. Points ≤ 0 are kept. The text below
  describes checkpoint (a).
- **Resolved-resonance limits (checkpoint a):** `fluctuation.boundary` proposes, per file target, the highest energy at
  which even a Lorentz average with I = 0.05 E still fluctuates by more than 25 % beyond statistics; the proposals are
  recorded in `decisions.RESOLVED_MAX_MEV` with their evidence. A first criterion on the *unaveraged* point
  scatter put 12C at 11 MeV and 16O at 7.6 MeV, the conservative cut Kyle asked to avoid; it was replaced. Result:
  keV-range limits for most targets, 0.2–0.5 MeV for Ca, 28Si, 40Ar, 88Sr; none for O, Ne, Mg, Ni, Sn, Pb (every point
  kept). The region is a record-level block (`regions`: resolved_max_MeV, smooth_min_MeV), not a per-point list.
- **Fluctuation reference:** a leave-one-out local quadratic fit in ln E of the neighbouring averages (a wide Lorentz
  average as reference carried the curvature of σ(E) as a spurious 1–3 % fluctuation on smooth mock data).
- **Error roles, two rules added:** (1) a constant column (ERR-n, ERR-SYS) beside a total is removed from the total
  in quadrature into the normalisation only if it is below the total at every point; otherwise (O0341003: 4.5 % >
  ERR-T at 6 of 17 points) the total does not contain it and stays per point. (2) A set whose only stated error is
  constant (11151003/005: COMMON ERR-SYS 1 %; the counting error ERR-ANALYS names is not tabulated) uses it per point,
  default normalisation, as stage 1 did. Normalisations stated as a number in a subentry's own ERR-ANALYS
  ("normalization uncertainty is <3%", Finlay) are read from the database, not tabulated by hand.
- **Composition:** an isotopic code with nothing stated is `isotopic` when the isotope's natural abundance is already
  ≥ 90 % (12C, 16O, 40Ca, 28Si, 32S, 40Ar: natural or enriched, it is ≥ 90 % either way, decision 7), `unknown`
  otherwise. Natural light elements ≥ 90 % keep the stage-1 layout (dominant-isotope file, `natural_target`); other
  natural samples are written with A = 0 (`Ca_0.json`, `Mg_0.json`, ...).
- **Reader-only sets** (21096003, digitised 12C with only ERR-DIG) are dropped, as `author_errors` does for angular data;
  stage 1 kept it.
- **Angular MEV/A (N10):** the angular route drops inverse-kinematics angular data with a stated reason
  (`munge.inverse_kinematics_reason`): EXFOR's c.m. angle may be the proton's or the beam nucleus's. The integral
  route keeps them (no angle). F0818002 is the only case so far.
- **`author_errors`** leaves records with an `error_model` unchanged: the integral classification carries the
  Pruitt ERR-SYS, Finlay, Auce, Dicello and Menet rules itself.
- **File format:** the integral sectors are written with each number array on one line
  (`serialize.COMPACT_SECTORS`); same JSON. σ_tot is 18.6 MB for 390k points (main: 17 MB for 139k).
- **Compound elastic (decision 10):** `talys_compound.py` sets CE = 0 above 50 MeV (`CE_ZERO_ABOVE_MEV`; largest CE/σ_R
  at 50 MeV in the existing TALYS runs is 1.3e-5, 12C) and runs TALYS only at ≤ 50 MeV.
