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
  - `rebuild_chain.slurm` (copy of `build/s4/rebuild_h.slurm`, log to `logs/`): `env -u LD_LIBRARY_PATH sbatch
    rebuild_chain.slurm fix /mnt/gs21/scratch/beyerkyl/chain/wt` (~45 min).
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
Record JSON 83.5 -> 121.3 MB (+45 %) with index runs. Mostly indentation (indent=4: one key per line); one line per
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
