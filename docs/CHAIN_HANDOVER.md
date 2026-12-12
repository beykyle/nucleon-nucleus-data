# Transform-chain refactor: handover (running log)

Plan: `/mnt/home/beyerkyl/.claude/plans/glittery-stargazing-hanrahan.md` section 2.0; audit `docs/curation/CHAIN_REFACTOR_PLAN.md`.
Phase 1 rule: no data change; every corpus byte-identical except the new per-record field `chain`.
Phase 2 (Kyle 12-11): size option A, schema v2, follow-ups F1-F10; no-data commits gated on zero change in x, y,
y_err and the normalisation (`diff_chain.py --numeric`), each data-changing commit with its own rebuild and change
table (below).

## Where things are
- Branch `s4-chain-refactor` (from 17b0415) in `~/nnd-s4-integral`. Push to origin after each passing gate; never to
  main or `s4-integral-curation`; no session trailers in commits.
- Scratch: `/mnt/gs21/scratch/beyerkyl/chain/`
  - `wt/`: detached worktree for slurm rebuilds (checkout the commit to test, then submit).
  - `rebuild_build.slurm` (since 12-12; runs `scripts/build.py`, no notebooks; log to `logs/`):
    `env -u LD_LIBRARY_PATH sbatch rebuild_build.slurm fix /mnt/gs21/scratch/beyerkyl/chain/wtNN` (~75 min).
    `rebuild_chain.slurm` is the notebook-era version (for commits before f1727bf).
  - `baseline/`: the C0 data (copied from `wt/data` after job 22757682).
  - `snap/reg_c0.txt`: register snapshot at C0 (`scripts/snapshot_register.py`).
  - `wt_c2/`: worktree of branch `chain-c2-registers` (C2 register cleanup, done by a sub-agent).
- Gate: `python scripts/diff_chain.py BASELINE_DATA NEW_DATA` must print `differing files: 0`.
  Float noise <= 1e-12 (listed separately) exists between builds: the author_errors `unit_factor` polyfit (F2).
- EXFOR: `export X43I_DATAPATH=/mnt/gs21/scratch/beyerkyl/x4db_fix/X4-2025-12-31` before any python (the
  profile points it at the shared read-only tree).

## Commits (on 17b0415)
- ed69a29 C0 tools (diff_chain.py, snapshot_register.py, audit copy)
- 930f71f C1 chain.py + tests/test_chain.py
- 8684815 C3/C4 angular conversion, ELM repairs, pointer merge (Read stamps; Round in to_record)
- 581fa43 C5 explicit evaluation stage (serialize.evaluate), author errors / ELM evaluation as steps
- 5d75d3d C7 TALYS AddModel
- 23e52f9 C6 integral sectors (integral_set Read; Norm/ErrorSet/ErrorAdd/Combine average/Window/Drop/Sort/Frame)
- dd486c8 C8 munge.convert, elm_curate.apply_repairs, x4text.TO_MEV, trace.py, check_chain.py; lab_to_cm_angle_elastic gone
- 5f07cb2 C9 docs (RECORD_SCHEMA chain section, README)
- a28a9df C8 one natural-abundance table (composition.natural_abundances)
- 966d7e2 handover
- fc9f326 C2 register cleanup (sub-agent branch chain-c2-registers, cherry-picked); 28a5de3 two switches left unread
- 0cba4a0 index fields written as runs; 3e97701 refresh of the reports 53d9c95 left stale
- bd6c2b5 replay parses each EXFOR entry once; e28dae1 descending runs
- d7a8d0f MARK guards restored; O0393 tests read the pre-floor errors from the chain

Phase 2 (one scratch worktree per commit, `wt6`-`wt13`, so every commit has its own build):
- b067d5f size A: one line per chain step; Read args the record holds left out (`chain.slim_reads` / `chain_of`)
- e55f95c F7 dead and always-on switches deleted; F8 stale prose fixed
- b865ffc `diff_chain.py --numeric` (per-sector change table)
- dc68e53 merge origin/main (snapshot tools, supplement PDF untracked; x4i3 >= 1.2.6 in the curate extra)
- bc56cb6 schema v2 (fields copied from the chain removed; chain / annotate helpers; `schema_version`;
  `evaluations` marks; selection slimmed; RECORD_SCHEMA v1 -> v2 table)
- 916d78a F1 no 10-decimal rounding (resolves F10)
- 701888f F2 exact EXFOR-units factor from the chain (`chain.exfor_units_factor`)
- 285679a F3 one uncertainty check, after the Ay drop
- 159abc0 F5 Combine replace drops the replaced points' per-point arrays (Doering x_err)
- 58d303e F9 a default normalisation with a composition term is stage curate
- df1e44f F6 one natural-target note (`composition.natural_note`), one plotter of written records
  (`plotting.record_figures`)

- a2711de diff_chain --numeric counts chain changes; e61cde6 records matched by energy to 9 decimals
- f759826 F1 fix: record energy / energy_err rounded to 10 decimals again (registers keyed by energy missed records)
- 5a6869e F2 fix: the exact factor includes x4i3's DATA-unit conversion (MB/SR author errors were 1000x too large)
- 4e2a722 author_errors.rows_at: rows at the record's exact energy first (C0733003 6.134 / 6.14 MeV at 145 deg)

## Phase 2 verification (12-12; logs in scratch `logs/`, tables `logs/numeric_*.txt`)
Builds: wt6 22768798 (b865ffc), wt7 22769065 (bc56cb6), wt8 22769097 (F1), wt9 22769220 (F2), wt10 22769232 (F3),
wt11 22769245 (F5), wt12 22769247 (F9), wt13 22769298 (F6), wt14 22771889 (f759826 F1 fix), wt15 22772038 (5a6869e),
wt16 22773771 (4e2a722, the final head).
- Build tests: wt8-wt13 pytest 4-5 failed each (F1's missing drops and direct files; wt9+ also the crosscheck test
  F2 broke), check_chain 0 problems, jitr 133 passed. wt14: only the crosscheck test failed (fixed in 5a6869e).
  wt15: 549 passed, 1 failed: test_every_reader_only_record_is_corrected[elm_light], C0733003 6.14 MeV flagged
  at 145 deg because the audit matched the 6.134 MeV row (fixed in 4e2a722).
- Gate baseline vs wt6: 0 numeric changes (15805 records, 539004 points); text: 29 curation / 21 selection reasons
  lose the deleted switch name (F7/F8). wt6: check_chain 15805 replayed, 15779 inverted, 0 problems; pytest 530
  passed, 10 skipped; jitr 133 passed.
- Gate wt6 vs wt7 (v2): 0 numeric changes; check_chain 0 problems; pytest 549 passed, 11 skipped; jitr 133.
- v2 migration check: wt5 (b73cf7d) vs wt7: 50 problems, all the F7/F8 reason texts; wt6 vs wt7: 0 problems
  (1348 floor, 6147 measured/compound, 844 norm sources, 854 selections, 1 added-error checked).
- F1 (wt7 -> wt8) FAILED: the parsed energy (2.3000000000000003, 4.262499999999999) broke energy-keyed lookups:
  READER_ONLY_DROPS missed 21729007 (Si_28 2.3/2.8/3.3) and 21729006 (S_32 1.65); talys apply KeyError 4.262 ->
  elm_light elastic_diff_xs_direct lost 11 files / 4663 records (every build wt8-wt13). Fixed in f759826 (wt14).
  Values otherwise: 16 records above 1e-6 relative, all |change| <= 5e-11 on values ~1e-5 (the rounding).
- F2 (wt8 -> wt9) FAILED: 145 records' author errors 1000x too large (MB/SR data; the fit had absorbed x4i3's unit
  conversion). Fixed in 5a6869e (wt15). wt14 -> wt15 reverts all 163 (145 + their _direct copies in elm_light);
  net wt7 -> wt15 one F2 change above rounding: 22987002 (Fe-56 96 MeV, test_evaluated) 33.6 deg y_err 0.0015 ->
  0.0016 and the author-errors mark: Test's value there (36.9 mb/sr) is not EXFOR's (40.2); the fit scaled EXFOR's
  1.6 mb/sr error by 0.918 (within the 5 % "already carried" tolerance), the exact factor keeps 1.6 (F2's rule:
  a value that is not EXFOR's keeps EXFOR's absolute error).
- F1 fix (wt13 -> wt14): 0 numeric change; 4667 records back (the 4663 direct records and the 4 drops undone);
  518 energies / 395 energy_err back to 10 decimals. wt7 -> wt15: no record added or removed; 18 records above
  1e-6 relative: 17 are the F1 rounding (|change| <= 5e-11 on values ~1e-5: T0101003 Zr-90 135 MeV, T0101004
  Pb-208 182 MeV, C0084002 Si-28 179 MeV, E2042012 Sn-120 300 MeV and their copies) and 22987002 above; x_err:
  811 records by <= 5e-11, 24 removed (F5); ce_fraction / talys_model follow the rounding.
- F3 (wt9 -> wt10): 0 numeric change, no record added or removed.
- F5 (wt10 -> wt11): 0 numeric change; x_err leaves 24 records (12 Doering-replaced O0178 records each in elm and
  sm3 charge_exchange; 7 per corpus had a mismatched length, 5 a matching one, all from the replaced EXFOR points).
- F9 (wt11 -> wt12): 0 numeric change; chain only, 13732002 / 13735002 (Pb-208 sigma_tot 5.001 %) Norm -> curate.
- F6 (wt12 -> wt13): 0 numeric change; notes only, 616 integral records ("kept as the natural element; the
  composition block gives the isotopes").

- wt16 (4e2a722, 22773771): check_chain 15805 replayed, 15779 inverted, 0 problems; pytest 551 passed, 11 skipped;
  jitr 133 passed. wt15 -> wt16 (rows_at): 0 numeric change; chain of O1367002 (C-12 10.65 MeV, elm_light and its
  _direct copy) differs by 1 ulp in an error_set value. wt7 -> wt16 equals wt7 -> wt15 above.
- b4d17ad Data commit: diff_chain wt16/data vs data: 0 differing files (1153). Record JSON (sum of data/**/*.json)
  83.7 MB; v1 (b73cf7d build) 120.9 MB, v0 (baseline) 83.6 MB by the same measure. pytest on the committed data
  (dev node, -p no:xdist): 552 passed, 10 skipped. No PDF tracked. Scratch worktrees wt5-wt16 removed; logs and
  tables kept in scratch `logs/`.
- Waiting for Kyle: the elm-side migrations to schema v2 (elm_predict, sm3 templates, diagnostics).

## Cleanup round (12-12; Kyle approved the list; audit = plan section 8)
Commits on fa2971a: 29b5924 author_errors.match (repeated EXFOR angles), 0ad8c79 no `schema_version` in records
(manifests carry it), b312712 kduq/chuq/test notebooks and generate_notebooks.py deleted, c4a7ba5
`nn_corpora.elm_integral` -> `nn_corpora.decisions`, b72c87a nbconvert the one runner (nbmake gone), f1727bf
`scripts/build.py --corpus ...` the one build entry point (notebooks are views, `scripts/make_notebooks.py`),
54fc346 low-risk deletions (dead names, one-off scripts, surveys, split leftovers, black, one drop_reason,
frames -> kinematics, always-true switches, data-missing skips fail), f963f38 CI fails on a tracked PDF.
- Build wt17 (f963f38, slurm 22783386): check_chain 15805 replayed, 15779 inverted, 0 problems; pytest 549 passed,
  11 skipped; jitr 133 passed; the elm_test view notebook executes.
- `diff_chain --numeric` committed data (b4d17ad) vs wt17: 1 record changed, 22987002 (Fe-56 96 MeV,
  test_evaluated) 33.6 deg point 2 y_err 0.0016 -> 0.0015 (its own EXFOR row; pre-phase-2 value), its author-errors
  ErrorSet and mark gone. No record added or removed. Text only (checked by substitution, `task1/explain_text.py`):
  `schema_version` removed from all 15805 records (in the 11 manifests instead); `elm_integral.` -> `decisions.`,
  `frames.AMBIGUOUS_DATA_WITH_CM_ANGLES` -> `kinematics.` (272 value_frame_unresolved, notes), `decisions.DROP_SPSDD`
  -> `decisions.SPSDD_DROP_CORPORA` (logs), natCa E_low reason "(NATCA_AT_40CA_VALUE)" -> "(Kyle 12-11)",
  HOLDOUT_E_MIN_REASON names `fluctuation.estimate_set` instead of the old notebook; data/elm_test/README.md and the
  three generated logs/reports the same renames.
- Duplicate angles: 614 groups of repeated angles in 200 records (424 agree within errors); Kyle 12-12: keep every
  point (repeated measurements), no Drop. Follow-up: carry EXFOR's FLAG (measurement / run) per point.
- TALYS: research checkout external/talys sparse (`/*`, `!/samples/`): 77,966 -> 59,794 files, structure/ kept.

## Gate results (diff_chain vs the C0 baseline; all 1153 files, 15805 records)
- C0 (17b0415, job 22757682) vs committed data: 0 differing, 14 float-noise files (<= 3.5e-15, unit_factor polyfit).
- 5f07cb2 (22758569), 28a5de3 (22758607), 0cba4a0 (22760174): 0 differing, 0 noise, every record has a chain.
- Register snapshot at 28a5de3 vs C0: only the deleted names (C2) and the new spec.ELM_CANDIDATE_TARGETS.
- check_chain --replay --inverse on the 0cba4a0 data (22762280): 15805 replayed, 15779 inverted (24 stop at a
  Combine), 2 problems: O2575002 at 5.393 MeV in elm_light elastic_diff_xs(_direct) replays 65.8057002158 where the
  file has ...157 (a tie at the 10th decimal; the replayed pre-rounding value matches the build path; open).
- Reports (docs/elm_integral etc.): deterministic; the committed ones were stale (fixed in 3e97701).
- e28dae1 (22762322) and the head b73cf7d (22763634): 0 differing, 0 noise; check_chain 15805 replayed, 15779
  inverted, 0 problems; pytest 529 passed, 10 skipped; jitr frame tests 133 passed. The O2575002 tie above is
  CPU-dependent (1 ulp in numpy transcendental functions between node types; F10).

## Size
Phase 2 (schema v2, one line per step): 83.7 MB, as v0. Phase 1: record JSON 83.5 -> 121.3 MB (+45 %) with index runs. Mostly indentation (indent=4: one key per line); one line per
step would give +19 %; see the final report for the breakdown and proposals.

## Follow-ups (phase 1 list; all applied in phase 2 except F4 = schema v2 and F10, resolved by F1)
- F1 10-decimal rounding of angular records (pandas to_json), now a visible Round step.
- F2 author_errors unit_factor polyfit float noise (1e-16) between builds.
- F3 two uncertainty checks (supplement: any err <= 0, before the Ay drop; ELM: per-quantity floor, after).
- F4 schema v2: drop the legacy fields the chain duplicates (y_err_before_floor, y_err_before_compound,
  compound_elastic, y_measured, y_err_before_added_error).
- F5 Doering replacement leaves x_err the old length if a record has x_err.
- F6 natural-target notes: 4 writers, different texts (unify = data change); one plotting module (not done).
- F7 dead switches still read in integral_curate (C2 list): HEAVY_LIMIT_FROM_CALIBRATION_AVERAGING (False, with
  _heavy_limit), EXCLUDE_ENRICHED_BELOW_ISOTOPIC / EXCLUDE_NATURAL_ELEMENT (False), natural_as_isotope() ({}), and
  always-True ones (ISOTOPE_CODED_FLAG_RULE, LRU0_AS_STRUCTURE, D0_FALLBACK_NEAREST_EVEN_EVEN, SELF_SHIELDING,
  DROP_ONLY_WHERE_COVERED, EXCLUDE_UNKNOWN_COMPOSITION).
- F8 stale prose naming deleted switches (integral_curate docstring, make_integral_notebooks markdown, notebooks).
- F10 numpy transcendental functions differ by 1 ulp between CPU types: one exact 10-decimal tie (O2575002
  5.393 MeV, elm_light O_16) replays ...158 on some nodes, ...157 on others; builds could flip it the same way.
- F9 a default normalisation with a composition term added (e.g. 208Pb sigma_tot 5.001 %) is labelled stage
  convert (hidden by trace); arguably curate.

## Kyle 12-12 round: E_low exclusion (A) and author errors folded into read / curate (B)
Commits: aeec770 (A), 878c463 + ca0983f (B), 01ec818 (docs), ad148da (data, slurm 22788633 at ca0983f).

- A: neutron elastic (elastic_diff_xs and _direct) below the target's sigma_tot E_low gets status excluded
  (`elm_evaluation.below_e_low`, E_low from `integral_curate.e_low`, the sigma_tot code path and table). Gate
  (slurm 22785640, wt18 vs 37f7e81): 0 numeric change; curation changed on 2678 records (1339 x 2 with _direct):
  elm Ca-40 10, Ca-48 2, Ni-64 4, Sn-124 7, Pb-206 3, Pb-208 2; elm_light natSi 1256, natO 51, O-16 4.
  check_chain 0 problems, pytest 552 passed, jitr 133 passed.
- B: the Read takes the authors' error columns (`author_errors.read_rule` / `read_errors`, the rule kept as the
  Read's `errors`), the papers' values are curate steps (`author_errors.curate`), DROP_* / drop_reason in
  decisions, evaluated copies built by curate_corpus.py (`corpus.curate(evaluated=True)`, only the static corpus's
  records). Removed: the post-hoc pass, match / rows_at / best_data_set / exfor_points, unit_factor /
  chain.exfor_units_factor, the "author-errors v4" mark, author_errors.apply, scripts/apply_author_errors.py.
  Gate (wt18 vs wt19 at ca0983f): every value above 1e-9 relative:
  - elm (and _direct) Pb-208 O0142011 30.3 MeV point 3, y_err 0.1675 -> 0.01675, and O0157004 30.8 MeV point 0,
    0.392 -> 0.052: the two POINT_FIXES points scaled by 0.1; the old pass kept EXFOR's absolute error of the
    unfixed value (30 % / 40 %); the error now scales with the fix, as the neighbours (3 %, 5.3 %). Fix.
  - chuq_evaluated O0091023 24.6 MeV Ay point 19: 0.01 -> 0.0102 = ERR-DIG (+) DATA-ERR, the PER_PAPER rule for
    points with an author column; the old pass skipped it (its 0.95 test). Fix.
  - elm_light O0484002 Ay 8.58 MeV (12 points) added: a blank ERR-S made munge.convert drop it before the old pass
    could fill it; the Read fills it (COLUMN_AUTHOR, interpolated in angle). Fix.
  check_chain 0 problems (15806 records), pytest 544 passed, jitr 133 passed.
- rebuild_build.slurm skips scripts/apply_author_errors.py when absent (backup rebuild_build.slurm.bak_1212).
- Open: exfor_tools skips all-None error columns, which can misalign other_fields labels (outside nnd).
  docs/AUTHOR_ERRORS_DIFF.md is no longer generated (kept as of 12-11).
