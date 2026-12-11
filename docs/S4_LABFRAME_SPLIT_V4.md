# Lab-frame Jacobian fix and split v4 (12-10, fifth agent)

Kyle's go (coordinator, 12-10): (A) split v4 with a stratified hash; (B) the lab-frame fix
(`elm/calibrations/diagnostics_s4/labframe/REPORT.md`). Every corpus was rebuilt on the fixed scratch index (job 22719663,
`build/s4/rebuild_wt.slurm` in the scratch worktree `/mnt/gs21/scratch/beyerkyl/nnd-s4-lab`): 440 passed, 10 skipped.

## B. Lab-frame fix

- **exfor_tools** branch `value-frame` (beykyle/exfor_tools, ecb8ac7, pushed; PR body draft in
  `build/s4/scripts_f/exfor_tools_value_frame_PR.md`): `parse_value_frame`, plus `y_frame` / `y_label` on each angular
  measurement (DATA -> LAB, DATA-CM -> CM). Tests on 22075177, 10391002, O0788014 and 10263004. The submodule is pinned
  to it.
- **nnd** `munge.to_cm_degrees` handles both the angles and the values:
  - Absolute lab-frame dσ/dΩ: y and y_err are multiplied by J = dΩ_lab/dΩ_cm at θ_cm. This happens before the ratio to
    Rutherford and before the TALYS compound-elastic subtraction.
  - Ratios to Rutherford and A_y are unchanged.
  - (p,n) uses the analog state's Q (neutron, residual (A, Z+1), Ex_IAS).
  - Each record carries a provenance note.
- **`kinematics.frame_transform`** uses relativistic two-body kinematics with the same masses as before. Its CM momentum
  equals the semi-relativistic k.
  - Tests: an independent four-vector boost; the 22075177 regression in the classical option (θ_cm 16.2469°,
    J 0.855587, 0.566399 b/sr); jitr `lab-cm-jacobian` 8f45176 in both modes, within 1e-6, for the elastic case, the
    208Pb IAS case (Q = −18.8 MeV) and the 14C(p,n) case (Q = −2.94 MeV). The jitr test is skipped when the installed
    jitr lacks the function.
  - Compared with the classical map, the relativistic one moves converted angles by up to 0.3° for 12C at 65 MeV and
    0.76° at 200 MeV. J moves by 0.2 % for 12C at 14 MeV and 1 % at 65 MeV.
- **Inconsistent codings** (`frames.py`, `docs/labframe/frame_verdicts.tsv`): 129 subentries were checked against the
  entry text and the papers (25 papers downloaded to nucleon_nucleus_data/papers; Elsevier DOIs in
  `docs/labframe/elsevier_dois.tsv`).
  - Value frame: **86 CM, 43 unresolved, none LAB.** Unresolved DATA with ANG-CM is taken as CM (noted on the record).
    Since review F the records carry `value_frame_unresolved`; 42 of the 43 are in the data (11286004 is an SPSDD drop).
  - **Clark O0287012/016** (p + 208Pb, heavy training in stage 1): coded lab ANG, but the angles were already CM. Every
    point is the CM image of the paper's 2.5° lab grid within 0.04°. Before this fix the angles were converted twice
    (≤ 0.3°). `frames.ANGLE_FRAME` now overrides the coding.
  - Still flagged:
    - 11286004, 20265003 and 11465007: coded COS-CM, but the angles look like lab angles (low confidence).
    - 12191007/011: the angles match neither frame.
    - 11527006: the column holds cosines.
    - T0152006 duplicates T0108009, but the two are labelled with different energies.
- **Records with J applied:** elm 323, elm_light 1229, kduq 261, test 123, chuq 5, sm3 3. These match the review's
  counts; sm3 has 2 fewer because O0287 now counts as CM.
- **Lab-frame hold-outs** (`elm_light.LAB_FRAME_HOLDOUT`), checked with `build/s4/scripts_f/labholdout_check.py`:
  - 20007002–032 and 22075177 are back in default use. Against default-use sets the cos-θ slope of the log ratio fell
    from about +0.25 to +0.1, and the scatter from about 15 % to 6 %.
  - Once both were in the CM frame, 14784003 (0.8–1.9 MeV) and 14784007 (2 MeV) duplicate 20007 to within 2–3 %. They
    are dropped by the near-duplicate rule.
  - Still held out: 22075202, which scatters by about 50 % (set quality), and E0823003–006, which have no comparison
    set.
- `author_errors.FRAME_TOL` raised from 5° to 8°, because the relativistic lab→CM map shifts 12C angles by up to 5.7°.

### Diff vs 3dd5ff5 (every field; `build/s4/scripts_f/diff_frame.py`)

| corpus | records | changed | max \|y_new/y_old − 1\| per record: median / max | max \|Δx\| deg: median / max |
|---|---|---|---|---|
| elm | 1106 | 396 (325 with y changed) | 2.0 % / 4.2 % | 0.0007 / 0.28 |
| elm_light | 5556 | 1583 (1229 y), 6 removed | 13.7 % / 19.2 % | 0.011 / 0.76 |
| kduq / kduq_evaluated | 929 / 914 | 387 / 385 (263 y) | 1.9 % / 7.7 % | 0.003 / 0.30 |
| test / test_evaluated | 258 / 257 | 125 / 124 (123 / 122 y) | 1.0 % / 3.7 % | 0.002 / 0.08 |
| chuq / chuq_evaluated | 211 / 202 | 34 / 34 (5 y) | 2.9 % / 3.5 % | 0.011 / 0.015 |
| sm3 | 46 | 17 (5 y) | 1.0 % / 1.9 % | 0.014 / 0.28 |
| elm / elm_light / kduq `_direct` | 645 / 4720 / 914 | 367 / 1352 / 385 | CE-subtracted values follow; ratios are large where the direct part is near 0 | same |

- The changes are y and y_err (by the same factor), x, the notes, and the TALYS compound-elastic fields of the
  `_direct` copies.
- In elm_light, 64 selection changes come from the returned hold-outs.
- One unrelated change: 10280006 (U_238, sample thickness) lists both samples. This comes from the 3901312 parser,
  which the 3dd5ff5 data predated.

## A. Split v4

- `split.DRAW = "stratified_hash"`, version 4. Within each stratum (sector × A tier × energy band), the free groups are
  ranked by u(seed, group) and held out until 20 % of the stratum's capped points (cap 40 %). Anchors are pinned and
  holdout_only groups are fixed.
- The unit test adds and removes groups one at a time. Only the touched stratum's boundary moves, and the changed groups
  are consecutive in the ranking. A mutation that reshuffles the ranking makes the test fail.
- v2 ranked by the same hash (its hex order equals the order of u). **O0124 and C1217 moved under v2 because their
  stratum totals changed, not because of the key:**
  - light/30–80: the x4i3-fix rebuild added D0294 and E0823, raising the 20 % target from 129 to 158 capped points, so
    O0124 entered the hold-out.
  - proton_reaction Zr-Sn/10–30: O0741 grew from 8 to 10 points, so C1217 (6 points) fell under the 40 % cap
    (6/16 instead of 6/14).
  - v4 keeps that behaviour, which is a boundary move inside the stratum.
- Full tables: `docs/split/SPLIT_V4_REPORT.md` (points, sets and groups per corpus × sector × stratum, against v3 and
  stage 1). The table below shows hold-out shares for elm + elm_light. Each cell gives v4 / v3 / stage 1, where stage 1
  is the union over the stage1_final runs.

| sector | points | sets | groups |
|---|---|---|---|
| elastic_diff_xs | 16 % / 14 % / 86 % | 13 % / 10 % / 89 % | 26 % / 19 % / 80 % |
| elastic_ay | 20 % / 9 % / – | 24 % / 15 % / – | 26 % / 19 % / – |
| charge_exchange | 5 % / 5 % / 35 % | 5 % / 5 % / 43 % | 13 % / 13 % / 46 % |
| neutron_total | 28 % / 11 % / 63 % | 33 % / 23 % / 89 % | 29 % / 17 % / 85 % |
| proton_reaction | 10 % / 5 % / – | 29 % / 12 % / – | 34 % / 7 % / – |

- Per corpus, elm neutron_total is held out at **34 % of raw points** (v3: 5 %). The draw targets 20 % of *capped*
  points (100 per group), so a few dense TOF sets in the hold-out carry many raw points.
- elm_light charge_exchange has no hold-out: either a stratum has a single free group, or every group exceeds the 40 %
  cap.
- 375 records changed role between v3 and v4. They are listed in the report.
