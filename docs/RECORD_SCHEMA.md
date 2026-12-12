# ELM-family record schema: quality, core, domain, split metadata (Kyle 12-10)

nnd curates and annotates. Calibrations make the train / hold-out split. No record carries a split role, and nnd
ships no split manifest. The stage-4 split tool (`src/nn_corpora/split.py`, `scripts/make_split.py`) was removed
(chain refactor C2; it is in the git history for the B2 port). Its last report, `docs/split/SPLIT_V4_REPORT.md`, is in the git history
too.

Scope: every record of `spec.ELM_CORPORA` = `elm`, `elm_light`, `elm_test`, including the `*_direct` copies.
`serialize.write_sector` writes the block through `nn_corpora.annotate`. Briefly (a full docs consolidation comes later):

| field | meaning |
|---|---|
| `curation.status` | `"use"` or `"excluded"`, set from the curation's selection (`default_use`, only `true` / `false`; `"holdout_only"` no longer exists). Records the curation does not select (most angular records) are used. A used record may still be limited to an energy range (`selection.default_use_e_range_MeV`). |
| `curation.reasons` | Why the record is excluded (empty when it is used). A quality problem is a reason to exclude, never a reason to hold out. |
| `curation.core`, `curation.core_reason` | `decisions.CORE` (subentry keys; never set on `elm_test`), with criteria `decisions.CORE_CRITERIA`: a curated, best-judgement list (Kyle 12-11: what we don't want our model to miss; accurate, precise and/or the only data in a region of E–A–Z), each subentry with its reason; no automatic threshold (`scripts/core_scan.py` only lists candidates). A calibration's split should pin core records (and their groups) to training. `decisions.CORE_PROPOSED` is the historical 12-10 proposal list. |
| `curation.group` | The split unit: the whole EXFOR entry (Kyle 12-10; review G). Keep a group whole. The normalisation group stays its own top-level field (`norm_group`), which can be finer (13569 per target, 13766 per run). |
| `curation.stratum` | `sector` (the source sector, so `*_direct` copies share it), `a_tier` (12C, light, Ca, Ni-Sr, Zr-Sn, heavy; natural targets by Z), `energy_bands` (points per band: 0-10, 10-30, 30-80, >80 MeV; for inverse kinematics, the equal-velocity proton energy) and `energy_band_majority`. |
| `curation.flags` | Review flags: `value_frame_unresolved: ...`, the curation's selection flags (integral records, elm_light lab-frame sets) and `decisions.extra_flags` (rotor, Dicello). |
| `selection` | Only what `curation` does not hold (schema v2; `annotate.SELECTION_KEPT`): `default_use_e_range_MeV`, `evaluation_sets` (e.g. the 12C evaluation set) and a used record's `reasons` (remarks such as the low-energy default limit); left out when empty. `annotate.selection(record)` returns the full v1-style view (`default_use`, `reasons`, `flags`, ...). |
| `value_frame_unresolved` | Top level, on any corpus. EXFOR codes the values `DATA` with `ANG-CM`, and neither the entry text nor the paper settles the frame. The values are taken as CM and the reason is given (verdict table `docs/labframe/frame_verdicts.tsv`). A calibration may test its sensitivity to these sets. |
| `out_of_domain`, `out_of_domain_reason` | Only in `elm_test`: `"deformed"`, `"inverse-kinematics"` or `"odd-A"` (`decisions.OUT_OF_DOMAIN`). |

`elm_test` holds data outside the model's domain, curated, error-treated and evaluated exactly like `elm` /
`elm_light`, with the same sectors (`neutron_total`, `proton_reaction_inverse`; `charge_exchange` once the Hansen
(p,n) sets are curated at D-7). `data/elm_test/README.md` lists every set and why it is out of domain. The documented
default is an extrapolation test, never training. A reason switched off in `decisions.OUT_OF_DOMAIN_TO_TEST`
moves its sets back: "odd-A" is "not yet" in the domain. `elm` and `elm_light` hold only in-domain data, and every
used record in them is valid for either training or hold-out.

Drops (records not written; listed in the curation logs): `decisions.EXFOR_ERRORS` (T0108009, see
`docs/EXFOR_ERRORS_FOR_NRDC.md`) and the EXFOR STATUS SPSDD rule (`decisions.SPSDD_DROP_CORPORA`, ELM family only).

## `chain`: how the record was made (every corpus)

Every record carries `chain`, the list of steps that turned the data as read from EXFOR into the record's `data`.
Each step is a dict with `op`, its `stage`, its parameters and an optional `reason`; fields equal to their defaults
are left out. `nn_corpora.chain` holds the step classes: `Chain.from_json(record["chain"])` rebuilds them,
`.run()` replays them from the Read (needs the EXFOR database) and `.describe()` prints one line a step
(`scripts/trace.py` does this for records chosen by subentry, entry or target).

| stage | steps |
|---|---|
| `read` | `read` (source `exfor_entry`: the exfor_tools query and the subentry, energy and rank, and in the evaluated corpora `errors`, the authors' error columns the Read takes: `author_errors.read_rule`, since 12-12; `doering`; `integral_set`: `integral_curate.read_integral`), blank rows dropped |
| `convert` | `frame` (lab → CM, relabel, inverse → forward kinematics), `ratio` (to Rutherford), unit `scale`, the default 5 % `norm`; `round` only in chains written before F1 (the 10-decimal JSON writer of angular records) |
| `curate` | `window`, `drop`, `sort`, `scale` (point fixes), `error_set` (repaired uncertainties), `combine` (`merge` pointers of one measurement, `average` pointers of one run, `replace` by another source), `error_add`; in the evaluated corpora the papers' uncertainties (`author_errors.curate`: Doering `combine` replace, `error_add` at points without an author column, `error_set` the authors' total, `norm`) |
| `evaluate` | ELM evaluation (`drop`, `error_add`, `error_floor`); author uncertainties only in chains written before 12-12 |
| `model` | `add_model` (TALYS compound elastic subtracted from or added to the data, with its uncertainty) |

Steps that change values (`frame`, `ratio`, `scale`, `sort`, `error_*`, `norm`, `add_model`) store what they need to
be undone exactly; steps that discard (`window`, `drop`) list the removed point indices and why (point indices,
`removed`, `idx` and `order`, are written as runs: `"801-2046,2050"`); `combine` holds the
chains of its inputs. `scripts/check_chain.py [--replay] [--inverse]` checks the chains of a data tree. Each step
of a written chain is one line of the file, and a `read` step leaves out the arguments the record already holds
(`subentry`, `entry`, and for EXFOR reads the energy `E`); `chain.chain_of(record)` puts them back.

## Schema version 2 (every corpus)

Each corpus's `manifest.json` states `"schema_version": 2` (`serialize.SCHEMA_VERSION`); the records do not carry it.
Version 2 drops the fields that copied
what the chain holds; read them through `nn_corpora.chain` (or `nn_corpora.annotate`):

| v1 field | v2: read with |
|---|---|
| `data.y_err_before_floor` | `chain.pre_floor_errors(record)` (the errors before the ELM 2 % floor; in a `*_direct` copy also before the compound-elastic uncertainty, as in v1) |
| `data.y_err_before_added_error` | `chain.errors_before_added_error(record)` |
| `data.y_measured`, `data.y_err_before_compound` | `chain.measured(record).y`, `.y_err` (the points before the `add_model` step) |
| `data.compound_elastic` | `chain.compound_elastic(record)` (the `add_model` step's values; None without one) |
| `norm_err_source` (integral records) | `chain.norm_source(record)` (the reason of the last `norm` step) |
| `error_model` (integral records) | the per-point rule is the `read` step's reason, the roles `error_roles`, the normalisation the `norm` step, shape components `normalization_components`, digitisation `digitized`. `error_model` is kept only for remarks none of those carries (e.g. a constant component removed into the normalisation), and left out otherwise. |
| `selection.default_use`, `selection.flags`, an excluded record's `selection.reasons` | `curation.status`, `curation.flags`, `curation.reasons` (`annotate.default_use`, `annotate.selection`) |
| `regions.note` | the fixed sentence is gone: below `low_energy_limit_MeV` nothing is written; between it and `smooth_min_MeV` the data are resonances or fluctuations to be energy-averaged (`nn_corpora.fluctuation`); above, smooth |
| notes that a step carries (default normalisation, lab → CM, Jacobian, ratio to Rutherford, the ELM floor / point removals / added errors, the author-uncertainty corrections, energy cuts, the compound-elastic sentence) | the steps' `reason`s; `chain.has_step(record, "ratio")` for "divided by the Rutherford cross section" |
| the notes `"author-errors v4 (...)"`, `"elm-evaluation v1 (...)"` | `evaluations`: the list of evaluations that have seen the record (`"elm-evaluation v1"`; an evaluation that changes nothing leaves no step, so the chain alone cannot say it ran). Since 12-12 the author errors are part of the read and curation and leave no mark: `author_errors.steps_of(record)` lists their steps |

`notes` keeps the provenance remarks no step carries (natural targets, EXFOR reassignments, frame verdicts, point
fixes, "derived from" / "copied from" lines). Kept as metadata: `data.ce_fraction`, `data.ce_fraction_model`,
`data.talys_model`, `data.compound_uncertainty`.

Loaders written for v1 (the frozen stage 0-3 calibrations, `elm_lane*/elm_lane/data.py` and its copies) need a v1
snapshot: they read `y_err_before_compound`, `compound_elastic` and `y_measured` directly and raise without them.
