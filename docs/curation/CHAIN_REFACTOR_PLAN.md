I've read the whole curation path. Here is the plan.

# Plan: curation as an explicit chain of steps (nnd, `s4-integral-curation`)

## 1. Summary

- **One new module.** Add `src/nn_corpora/chain.py`: a `Points` container, a small `Step` base class, 11 concrete steps and a `Chain` list.
- **Refactor by wrapping, not rewriting the arithmetic.** Every place that changes x, y, y_err or the normalisation today becomes "build a step, apply it, append it". Each step's `apply` keeps the existing numpy expression verbatim and in the same order. That is what makes outputs bit-identical.
- **The only new JSON field is `chain`.** All legacy fields keep exactly the same bytes in this refactor (`notes`, `y_err_before_floor`, `y_measured`, ...). In code they are now produced from the steps, and they can be dropped in a later schema v2.
- **There is a hidden rounding step today.** Angular records pass through `exfor_tools` `to_dataframe` and then pandas `to_json`, which rounds every number to 10 decimal places (for example `24.6008408195`, and `1.2345e-7` → `1.235e-7`). Integral records do not (`integral_curate._list`). The chain must show this as an explicit `Round` step. Removing it is a follow-up because it changes data.
- **σ_tot averaging stays out of the chain.** It remains a review/B2 utility (section 6).

## 2. Data-path map (in order; [step] = chain class, (rec) = whole record dropped, not in the chain, {meta} = plain field)

### A. Angular sectors of the ELM family
Covers elm, elm_light and elm_test, plus sm3's own EXFOR picks. Drivers: `notebooks/elm/{elastic_diff_xs,elastic_ay,charge_exchange}.ipynb`, `scripts/curate_elm_light.py`, `scripts/curate_sm3.py:curated`.

1. Query and parse.
   - `elm_curate.query_elastic` / `query_pn` / `_query_screened` / `readd_entry`.
   - Error columns come from `elm_curate.repair_failed_parses` (`elm.PARSE_RECIPES`) and `elm_light.repair_by_supplement_rule` (`errors.resolve_entry`).
   - These settings define the raw y_err → **[Read]**.
2. Whole entries removed: `exclude_entries`, `elm_light.exclude_pn_by_target`, and the notebook's `elm.MEASUREMENT_DROPS` (rec).
3. Point repairs:
   - `apply_point_fixes` → **[Scale @points]**
   - `apply_uncertainty_patches` → **[ErrorSet @points]**
   - `apply_uncertainty_transplant` (144Sm) → **[ErrorSet]**, with the source named.
4. `finalize`:
   - `author_errors.drop_reason` (rec).
   - `merge_pointer_sets`: first `drop_other_pointers_rows` → `munge.drop_blank_rows` **[Drop]**, then concatenate and sort **[Combine merge]**.
5. `elm_curate._munge_one`:
   - `is_too_sparse` and `inverse_kinematics_reason` (rec).
   - `munge.to_cm_degrees` **[Frame]**. This covers the relabel-only case (`frames.ANGLE_FRAME`), angles lab→CM, and y, err × J (`kinematics.frame_transform`, `lab_to_cm_angle`, `dOmega_lab_dOmega_cm`).
   - `to_ratio_to_rutherford`: **[Drop x < 1°]**, then **[Scale mb/sr→b/sr]** (only if the factor is not 1), then **[Ratio]**.
   - `is_polarization_cross_section` (rec); `homogenize_units` (renames unit labels only, no step).
   - `check_analyzing_power` **[Drop]**; the `MIN_STAT_ERR` check (rec).
   - `apply_default_norm_err` **[Norm]**.
6. Metadata:
   - `_flag_summed_scattering` {meta}.
   - `serialize.to_record` → `exfor_tools` `to_dataframe` + pandas `to_json` → **[Round 10 dp]**.
   - elm_light: `split_natural` / `mark_natural` {meta}; `drop_pn_not_ias` and `apply_manual_drops` (rec).
7. `serialize.write_sector` has hidden side effects:
   - `author_errors.apply` → `correct`:
     - Doering replacement → **[Combine replace]**
     - `PERCENT_ERR`, `COLUMN_AUTHOR`, `COLUMNS`, `PER_PAPER`, `TOTAL` → **[ErrorSet]**
     - `NORM` / `NORM_AY` → **[Norm]**
   - `elm_evaluation.apply` → `evaluate`:
     - excluded targets/records (rec)
     - `_exclude_points` → **[Drop]**
     - `_add_errors` → **[ErrorAdd]**
     - floor → **[ErrorFloor 2 %]**
   - `annotate.apply` {meta: curation}.
   - `curate_elm_light.py` also calls both evaluations before `write_sector`. That is a double application, hidden today by the `MARK` guards.
   - `elm_light.mark_lab_frame_excluded` {meta}.
8. `scripts/talys_compound.py:apply` builds the `*_direct` sectors → **[AddModel −CE, err ⊕ 0.3·CE]**.
9. sm3:
   - `copied` uses `elm_evaluation.revert`, which becomes the inverse of the ErrorFloor step.
   - `curated` uses `sm3.EXFOR_UNCERTAINTIES` → **[ErrorSet]** + **[Norm]**, then `finalize`.

### B. Static corpora (kduq, chuq, test)
Driver: `scripts/curate_corpus.py` → `corpus.curate`.

- `retrieve.build_sector`, with parse settings from `errors.resolve_subentry` or `overrides` → **[Read]**.
- `retrieve._record` adds target-reassignment, substitution and SCT notes {meta}.
- `retrieve.apply_overrides` → **[Scale]**.
- `corpus._munge_one`:
  - Integral sectors: `restrict_to_energy_window` **[Window]**, then `downsample_energy` (n σ_tot) **[Drop]**.
  - Angular sectors: as in A.5, but with `has_usable_uncertainties` (err ≤ 0) instead of `MIN_STAT_ERR`. The check also runs **before** `check_analyzing_power`, not after.
  - Then **[Norm]** and **[Round]**.
- Evaluated copies: `scripts/apply_author_errors.py:evaluate_static` → `author_errors.correct`. For energy distributions this goes through `_correct_integral` (**[ErrorAdd]** from `SYS_COLUMN`, **[Norm]**).
- `kduq_evaluated_direct`: talys `apply` / `copy`.

### C. Integral sectors (σ_tot, σ_R(p), σ_R in inverse kinematics; elm, elm_light, elm_test)
Drivers: `notebooks/elm/{neutron_total,proton_reaction}`, `notebooks/elm_test/*`.

1. `integral_curate.query_integral` / `query_inverse` → `read_set` **[Read]**. The Read carries every error column; `ROW_SELECT` → **[Drop]**.
2. `apply_exclusions` (rec).
3. `classify_errors` → `_classify`:
   - blank y → **[Drop]**
   - roles and the per-point build are part of Read's error model {`error_roles`}
   - `PAPER_ERRORS` → **[ErrorSet]**
   - points with no error → **[Drop]**
   - normalisation → **[Norm]**
   - `NORM_IN_POINT_ERROR` → **[ErrorSet]**
   - `ADDED_ERRORS` → **[ErrorAdd]**
   - shape terms (`ENERGY_SYSTEMATIC`, `LOW_E_SET_SYSTEMATIC`) {meta: `normalization_components`}
4. `average_pointers` → **[Combine average]**.
5. `assign_composition` {meta}.
6. `to_records` → `_window`:
   - `E_MAX`, `POINT_ENERGY_MAX` and the low-energy limit → **[Window]**
   - `EXCLUDED_BANDS_MEV` → **[Drop]**
   - sort → **[Sort]**
7. `_record`: inverse kinematics x → equal-velocity proton energy (`equivalent_proton_energy`) → **[Frame inverse→forward]**. No rounding.
8. `apply_selection` {meta: selection}. `curate_holdout`: window **[Window]**, the reference test is per record (rec).
9. At write: `author_errors.correct` returns early (`"error_model" in payload`); `elm_evaluation` → **[ErrorFloor]**; talys apply on proton_reaction → **[AddModel +CE]**. σ_tot is written raw.

## 3. Technical debt (delete / merge / keep)

### Delete (no output change; the gate proves it)
- **`elm_integral.py` history overlays.** Many tables and switches are defined several times or toggled by switches that are always on.
  - Redefined: `WATER_TERM`, `NORM_COMPONENTS` and `ENERGY_SYSTEMATIC` (three times each); `ANGULAR_SELECTION` and `PN_HIGH_ENERGY` (twice); `EXCLUDE_NATURAL_ELEMENT` and `EXCLUDE_ENRICHED_BELOW_ISOTOPIC` (twice); `PRUITT_WATER_HOLDOUT` (True, then False); `HEAVY_LIMIT_FROM_CALIBRATION_AVERAGING`; `CALIBRATION_MIN_FRACTION`; `PRUITT_HIGH_E_FRACTION`.
  - Always-on `if` switches: `RAISE_E_FLOOR_TO_10KEV`, `NATURAL_IN_OWN_FILE`, `JOHNSON_AS_NATURAL_CA`, `MUSAELYAN_SIBLING_ASSAY`, `SILENT_CO_AS_NATURAL`, `NEWLY_READABLE_REVIEWED`, `ADOPT_CORE_1210`, `FINLAY_90ZR_USE`, `PRUITT_CORE`, `DEFORMED_BY_ROTOR_RULE`, `E_LOW_REFRESH_1211`, `ROTOR_FLAG_ELM_LIGHT`, `HOREN_*`, `CIERJACKS_MAX_MEV`.
  - Fix: collapse each to its final value, one definition per table, with the reason kept in the comment.
- **Unused tables:** `PROPOSED_EVAL_16O`, `PROPOSED_EVAL_28SI`, `HOLDOUT_SHAPE_ONLY` (defined, then `.clear()`ed), `LRU0_AS_STRUCTURE`, `RESOLVED_MAX_MEV` (no reader in `src`).
- **Dead branches in `integral_curate`:**
  - The non-shape `ENERGY_SYSTEMATIC` path in `_classify` and the `energy_dependent_systematic` payload in `_record` (`ENERGY_SYSTEMATIC_AS_SHAPE_ONLY` is always True).
  - The `DROP_READER_ONLY`-off tail in `_classify`, which sets `sysp` and then returns "no stated uncertainty" anyway.
- **elm_light:** fold the `E0823_TO_USE` toggle into `LAB_FRAME_USE_FLAGGED`.
- **`elm_curate`:**
  - Delete the re-export block of `integral_curate`.
  - Delete `convert_lab_angles` and the O0090 notebook cell that calls it. `finalize` does the same conversion, and it is idempotent.
  - Delete `elm.LAB_ANGLE_ENTRIES`.
- **`scripts/apply_author_errors.py`:** delete `--elm`, `--baseline`, `correct_elm` and `baseline_text`. They were superseded once the notebooks started applying the corrections at write time.
- **Idempotence guards:**
  - `author_errors.correct`'s hard-coded `"elm-evaluation v1"` test, and the `MARK` guards, become a check on the chain.
  - The `MARK` note strings are still written in v1.
- **`elm_evaluation.revert`:** replace with the inverse of the ErrorFloor step.
- **`kinematics.lab_to_cm_angle_elastic`:** tests only; `frame_transform(..., relativistic=False)` already covers the classical limit.
- **`munge.note`:** remove the handling of `notes` that are not a list.
- **Pending Kyle:**
  - `split.py`, `make_split.py`, `split_report.py` and `test_split.py`. The build does not run them, and `annotate` duplicates their tiers.
  - The `spec.ELM_DOMAIN_RULE == "beta2"` path, `BETA2_BY_TARGET`, `MAX_BETA2` and the 148Sm pop, once the rotor rule is final.
  - The `NN_E_LOW_WRITE_CUT` env switch: move it to a script flag, or delete it.

### Merge
- **One conversion function.** `corpus._munge_one` and `elm_curate._munge_one` become `munge.convert(m, sector, target, projectile, channel, min_err, min_points)`.
  - The two differ in which error test they use and where it sits relative to the A_y drop. Make that a parameter.
  - Merge them without a parameter only if the diff gate shows no change. Otherwise list it as a follow-up.
- **One repair function:** `apply_point_fixes`, `apply_uncertainty_patches` and `apply_uncertainty_transplant` become one `apply_repairs` that emits steps.
- **No side effects in `write_sector`.** It only writes. A new `evaluate(records, corpus, sector)` (author_errors, then elm_evaluation, then annotate) is called once and explicitly by every driver. This also removes the double application in `curate_elm_light`.
- **Natural-target notes and abundances:**
  - The notes are written in four places: `integral_curate.assign_composition`, `curate_holdout`, `elm_light.mark_natural` and `elm_light.apply_natural_samples`. They become one helper.
  - The abundance code is in three places (`rotor.natural_abundances`, `integral_curate.natural_abundances`, `composition._natural`). It moves into `composition.py`, together with the SAMPLE-text and thickness parsing (`integral_curate` lines ~886–1170).
- **Energy-unit maps:** `retrieve._TO_MEV`, `integral_curate._EN_UNITS`, `elm_curate._EN_SCALE` and `author_errors.energy_column` become one helper in `x4text`.
- **Author normalisations.** The entries `D0356*`, `O0341`, `O0081` and `14661` are in both `author_errors.NORM`/`SYS_COLUMN` and `elm_integral.AUTHOR_NORM`. Merge them only if the reason strings are identical; otherwise list it as a follow-up.
- **Plotting:** `plotting.py` (works on `exfor_tools` objects), `integral_curate.plot_records` and `curate_elm_light.plot` become one plotting module that reads only JSON payloads.

### Keep as is
`kinematics`, `frames` (verdict tables), `errors.resolve`, `x4text`, `retrieve`/`overrides` (static path), `composition.weights`, `fluctuation`, `rotor`, `report`, `integral_report`, `annotate`, and the `elm_integral` register once cleaned.

### Fields on records

| Field | In v1 | Later |
|---|---|---|
| `notes` | Kept byte-identical | v2: transform notes and MARK notes come from the chain; only provenance remarks stay |
| `y_err_before_floor`, `y_err_before_added_error`, `y_measured`, `y_err_before_compound`, `compound_elastic` | Now computed from the steps' stored values | Removable in v2. `elm_lane/nt_likelihood.py` reads `y_err_before_floor`, so migrate it first |
| `error_model`, `norm_err_source` | Kept | Derivable from Read + Norm |
| `selection` | Kept | v2: drop the parts that duplicate `curation` (status, reasons, flags) |
| `regions.note` | Kept | The same long sentence repeats in 306 records; move it to the docs |

These stay as plain metadata and are not steps: `composition`, `normalization_components` (including the shape modes), `norm_group`, `run_configuration`, `sample_thickness`, `regions`, `selection`, `curation` (status, core, flags), `out_of_domain`, `natural_target`, `summed_excitation_max_MeV`, `value_frame_unresolved`, `exfor`, `digitized`.

## 4. Class design

### Base class

```python
# src/nn_corpora/chain.py
@dataclass
class Points:
    x: np.ndarray; y: np.ndarray; y_err: np.ndarray
    norm: float = 0.0
    aligned: dict[str, np.ndarray] = field(default_factory=dict)  # x_err, y_err_stat, bin_width, ...
    def take(self, keep): ...          # mask x, y, y_err and every aligned array

STEPS: dict[str, type] = {}

class Step:
    op: ClassVar[str]; stage: ClassVar[str] = "curate"   # read|convert|curate|evaluate|model
    invertible: ClassVar[bool] = True
    def __init_subclass__(cls, **kw): super().__init_subclass__(**kw); STEPS[cls.op] = cls
    def apply(self, p: Points) -> Points: raise NotImplementedError
    def undo(self, p: Points) -> Points: raise TypeError(f"{self.op} discards information")
    def inverse(self) -> "Step": return Inverse(self)       # Inverse.apply = step.undo
    def to_dict(self): return {"op": self.op, **{k: v for k, v in asdict(self).items() if v not in (None, "", [], ())}}
    @staticmethod
    def from_dict(d): d = dict(d); return STEPS[d.pop("op")](**d)

class Chain(list):
    def record(self, step, p): p = step.apply(p); self.append(step); return p
    def run(self, p, start=0): ...;  def to_json(self): ...;  def describe(self, start=0): ...
```

### Three representative steps

```python
@dataclass
class Frame(Step):
    op = "frame"; stage = "convert"
    E: float; target: str; projectile: str
    ejectile: str | None = None; residual: str | None = None; Ex: float = 0.0
    angles: bool = True; values: bool = False; reason: str = ""
    def apply(self, p):                     # verbatim munge.to_cm_degrees arithmetic
        ft = kin.frame_transform(...)
        x = kin.lab_to_cm_angle(p.x, ft) if self.angles else p.x
        J = kin.dOmega_lab_dOmega_cm(x, ft) if self.values else 1.0
        return replace(p, x=x, y=p.y * J, y_err=p.y_err * J)
    def undo(self, p): ...                  # cm_to_lab_angle, / J at the CM angle
    def __str__(self): return "frame lab → CM" + (" (×J)" if self.values else "")

@dataclass
class Drop(Step):
    op = "drop"; invertible = False
    removed: list[int]; rule: str = ""; reason: str = ""
    def apply(self, p): keep = np.ones(p.x.size, bool); keep[self.removed] = False; return p.take(keep)
    def __str__(self): return f"drop {len(self.removed)} pt ({self.rule})"

@dataclass
class ErrorFloor(Step):
    op = "error_floor"; stage = "evaluate"
    frac: float; idx: list[int] = (); before: list[float] = (); reason: str = ""
    def apply(self, p):
        floor = self.frac * np.abs(p.y)
        return replace(p, y_err=np.where(p.y_err < floor, floor, p.y_err))
    def undo(self, p): e = p.y_err.copy(); e[self.idx] = self.before; return replace(p, y_err=e)
    def __str__(self): return f"error floor {100 * self.frac:g} %"
```

### All step classes (11)

| Class | Kind | What it records |
|---|---|---|
| `Read` | head of the chain | Subentry, pointer, E, Ex, quantity, error columns or roles. Replay needs EXFOR; also reads the Doering CSV |
| `Drop` | non-invertible | Removed indices |
| `Window` | non-invertible | lo, hi, removed indices ("window 2–46 MeV") |
| `Sort` | invertible | Permutation, stored only if the data were not already sorted |
| `Scale` | invertible | Factor, units, optional point list ("units mb/sr → b/sr", point fixes, overrides) |
| `Frame` | invertible | Lab→CM, relabel-only, or inverse→forward kinematics |
| `Ratio` | invertible | "ratio to Rutherford"; E, target, projectile |
| `AddModel` | invertible | ±values, err_frac, model id ("subtract TALYS CE") |
| `ErrorSet`, `ErrorAdd`, `ErrorFloor` | invertible | Each stores `before` at the indices it changes |
| `Norm` | invertible | from → to, plus reason |
| `Combine` | non-invertible | how ∈ {merge, average, replace}; `inputs` are nested chains |

There is also `Round` (decimals = 10, stage "convert"). Its `apply` calls the same pandas `to_json` path so replay is exact; its `undo` is the identity, within a stated tolerance.

### Design decisions
- **Per-point kinematics are re-evaluated from parameters**, not stored (Frame, Ratio, inverse kinematics). The step stores the exact float E used: record `energy` is rounded, and `Ex` matters for (p,n).
- **Every step that changes y_err stores `before` at the indices it changed.** This one rule makes every error change exactly invertible from the JSON alone, without EXFOR. The plot and trace tools can then undo evaluation steps.
- **TALYS CE values are stored inside `AddModel`** with the TALYS commit and settings. Replay never re-runs TALYS. The git-tracked `compound_elastic/` caches remain the provenance.
- **Notes** keep their exact v1 text from the existing `note()` calls. `Chain.describe()` produces the short strings. In v2, notes become `[str(s) + ": " + s.reason for s in chain]` plus provenance remarks.
- **Trace:** by default it starts at the first step whose stage is not `read` or `convert`. For Kyle to decide: whether the default 5 % `Norm` counts as `convert`. If it does not, nearly every record would appear in the trace.

### Size
Measured: 15,728 records, 82 MB today.
- Parameters: about 0.4 kB per record, ≈ 6 MB.
- `before` arrays: about 112k floor-raised points and about 81k CE errors, plus the CE values, ≈ 4–5 MB.
- Total about +11 MB (+13 %). If the legacy duplicate arrays are dropped in v2, the net growth is about +5 %.

## 5. Record schema change
- Add `"chain": [step.to_dict(), ...]` to every record of every corpus (static, evaluated, `_direct`, sm3), written by `serialize.to_record` / `integral_curate._record`.
- Payload-level stages append to it: `evaluate`, talys `apply`. sm3's revert removes the ErrorFloor step.
- Nothing else changes. Document it in `docs/RECORD_SCHEMA.md`, with `"chain_version": 1` inside each Read step.

## 6. σ_tot energy averaging
**Recommendation:** keep it as a review/B2 utility, not an applied step.
- The B2 kernel (`diagnostics_s4/averaging/REPORT.md`) needs the data and the model averaged with the **same** row weights. Pre-averaged data would lose that.
- Averaging produces a full covariance (Σ w w e²) that a y_err + norm record cannot carry.
- E_low still depends on it, and it is still under review.

nnd keeps σ_tot raw and records the averaging spec (f = 0.05, k = 5, guard 0.3E, E_low) in `regions` metadata. If it is ever applied, it would fit as one non-invertible step per record, `Combine(how="average", kernel=…)`, storing its row weights.

## 7. Migration commits

**C0 — baseline and tools.**
- After the E1667 / x4i3 1.2.6 / `exfor_tools` dc1fbee round lands, run `rebuild_h.slurm` on a worktree under `/mnt/gs21/scratch/beyerkyl/chain/`. The output is the baseline data.
- Add `build/s4/scripts_g/diff_chain.py`. It compares file by file and record by record in order, because `diff_g.py`'s dict key loses duplicate (subentry, energy) records. It does **not** skip `.curation`. It ignores only `.chain`, and exits non-zero on any difference.
- Add `scripts/snapshot_register.py`: a repr dump of every public name in `elm_integral`, `elm`, `elm_light`, `author_errors`, `elm_evaluation` and `spec`.

**C1 — `chain.py` and `tests/test_chain.py`.** Synthetic Points; dict round-trip; apply then undo within tolerance; the string formats. Gate: dev node, no EXFOR.

**C2 — register cleanup** (section 3 Delete, first group).
- Gate on the dev node: identical register snapshot, plus the unit tests.
- The dead integral branches are covered by the slurm diff in C6.

**C3 — angular conversion through steps.**
- `munge.*` emits steps; add `munge.convert`.
- Read steps are created in `retrieve._record` and `elm_curate.finalize`; Round in `to_record`.
- Delete `convert_lab_angles` and the re-export block.
- Gates:
  - slurm full rebuild with zero diffs;
  - dev node: `tests/test_chain_json.py` (from_dict / to_dict round-trip on every built record);
  - dev node: the inverse of the invertible steps from JSON, back to the post-Read state, within tolerance.

**C4 — ELM point repairs and pointer merge** (Scale, ErrorSet, Drop, Combine merge). Gate: slurm rebuild of the elm angular notebooks, elm_light and sm3; zero diffs.

**C5 — explicit `evaluate` stage.**
- author_errors and elm_evaluation emit steps; `write_sector` loses its side effects; MARK checks become chain checks; sm3 revert becomes the inverse step; legacy arrays are computed from the steps; delete `--elm`.
- Gates: slurm full rebuild with zero diffs; dev-node test that sm3 revert equals the floor inverse exactly.

**C6 — integral sectors** (Read with roles, Drop, ErrorSet/ErrorAdd/Norm, Combine average, Window, Sort, Frame inverse→forward, holdout). Gate: slurm rebuild of the integral notebooks and elm_test; zero diffs.

**C7 — talys `apply`/`copy` emit AddModel.** Gate: dev node, one process, using the cached CSVs; zero diffs.

**C8 — merges and consumers.** The merges from section 3, one plotting module, `scripts/trace.py`, `scripts/check_chain.py --replay --inverse`.
- Gate: slurm full rebuild with zero diffs.
- `check_chain.py` is appended to `rebuild_h.slurm`, so the replay test runs where EXFOR is available.

**C9 — docs** (`RECORD_SCHEMA.md`, `README` build order).

**Where tests run:**
- **Dev node** (at most 2 python processes; `pytest -p no:xdist`): unit tests, register snapshot, JSON round-trip, inverse-from-JSON, talys apply.
- **Slurm** (EXFOR needed): rebuilds and Read-based replay. `X43I_DATAPATH` points to `/mnt/gs21/scratch/beyerkyl/x4db_fix/X4-2025-12-31` and is exported before any x4i3 import. The EXFOR-dependent tests skip unless that path is on scratch, and nothing writes to `/mnt/research/.../x4db`.

## 8. Risks
1. **Rounding.** `Round` must match pandas `to_json` (double_precision 10) bit for bit. Implement it with the same call, and test it on every record. Replay comparisons start after it.
2. **Order of operations.** Copy the expressions verbatim: `y*scale/sigma`; `np.hypot` versus `_hypot` (which copies a lone array); `np.where` floors; the floor being computed after added errors. The zero-diff gate at each commit catches any slip.
3. **Energies.** Kinematics used the unrounded Einc; the step stores E.
4. **Merges and averages.** `merge_pointer_sets` concatenates, then does a stable argsort, then deduplicates notes. `average_pointers` uses `intersect1d`/`searchsorted`. Port both unchanged into `Combine`, and stop the inverse test there. The in-flight E1667 round may change this code; rebase C4 on it.
5. **Duplicate records.** Multiple records with the same subentry and energy (elm_light keys with a point count) can be silently missed by `diff_g.py`. Use the ordered diff.
6. **Double evaluation.** Removing the second pass in `curate_elm_light` must leave the output unchanged; the guards make that true today, and the diff confirms it.
7. **author_errors uses rounded y** (`unit_factor`). It stays after serialization in v1.
8. **Notebooks** must be updated together with their generators (`make_integral_notebooks.py`, `generate_notebooks.py`; the latter deleted 12-12 with the kduq/chuq/test notebooks) and the hand-written elm notebooks.

## Proposed follow-ups (they change data; not part of this refactor)
- **F1.** Drop the pandas 10-dp rounding (133 values below 1e-5 keep only 4–5 significant digits).
- **F2.** Replace the `author_errors.unit_factor` log-sin fit and the `FRAME_TOL` positional matching with the exact chain inverse.
- **F3.** Unify the order of the error test and the A_y drop between the static and ELM paths, if C8 shows they differ.
- **F4.** Schema v2 (section 3 field table).
- **F5.** Replace `elm.MEASUREMENT_DROPS` (E1667, keyed by index), if the in-flight round has not already done so.
- **F6.** Fix the stale "below beta2" text in the elastic notebook.

### Critical Files for Implementation
- /mnt/home/beyerkyl/nnd-s4-integral/src/nn_corpora/munge.py
- /mnt/home/beyerkyl/nnd-s4-integral/src/nn_corpora/elm_curate.py
- /mnt/home/beyerkyl/nnd-s4-integral/src/nn_corpora/integral_curate.py
- /mnt/home/beyerkyl/nnd-s4-integral/src/nn_corpora/serialize.py
- /mnt/home/beyerkyl/nnd-s4-integral/src/nn_corpora/author_errors.py

Also central: `/mnt/home/beyerkyl/nnd-s4-integral/src/nn_corpora/elm_evaluation.py`, `/mnt/home/beyerkyl/nnd-s4-integral/src/nn_corpora/elm_integral.py`, `/mnt/home/beyerkyl/nnd-s4-integral/scripts/talys_compound.py`, `/mnt/home/beyerkyl/nnd-s4-integral/build/s4/scripts_g/diff_g.py`, `/mnt/home/beyerkyl/nnd-s4-integral/build/s4/rebuild_h.slurm`.