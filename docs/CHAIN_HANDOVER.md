# Transform-chain refactor: handover (running log)

Plan: `/mnt/home/beyerkyl/.claude/plans/glittery-stargazing-hanrahan.md` section 2.0; audit `docs/curation/CHAIN_REFACTOR_PLAN.md`.
Rule: no data change; every corpus byte-identical except the new per-record field `chain`.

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

## Commits
- ed69a29 C0 tools (diff_chain.py, snapshot_register.py, audit copy)
- 930f71f C1 chain.py + tests/test_chain.py
- 8684815 C3/C4 angular conversion, ELM repairs, pointer merge (Read stamps; Round in to_record)
- 581fa43 C5 explicit evaluation stage (serialize.evaluate), author errors / ELM evaluation as steps
- 5d75d3d C7 TALYS AddModel
- 23e52f9 C6 integral sectors (integral_set Read; Norm/ErrorSet/ErrorAdd/Combine average/Window/Drop/Sort/Frame)
- dd486c8 C8 munge.convert, elm_curate.apply_repairs, x4text.TO_MEV, trace.py, check_chain.py; lab_to_cm_angle_elastic gone
- 5f07cb2 C9 docs (RECORD_SCHEMA chain section, README)
- a28a9df C8 one natural-abundance table (composition.natural_abundances)

## Gate results
- C0: baseline job 22757682 (17b0415).
- C3–C9 batch (5f07cb2): job 22758569 in `wt2/` (scratch worktree); the slurm script also runs
  `scripts/check_chain.py --replay --inverse`.
- Dev-node replay checks: static test/proton_elastic 11/11, ELM 48Ca p elastic 15/15, ELM sigma_tot 40Ca 10/10.

## Next
- C2 (sub-agent branch `chain-c2-registers`) merge, then a final gate rebuild of the head (includes a28a9df).
- Not done (follow-ups): the natural-target notes (4 writers with different texts: one helper only pays off
  once the texts are unified, which changes data); one plotting module.
