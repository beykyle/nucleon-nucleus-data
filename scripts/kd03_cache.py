#!/usr/bin/env python3
"""Fill the KD03 cache of the review figures (``nn_corpora.review.kd03``) on slurm, one task per array index.

    python scripts/kd03_cache.py --list [--corpus elm elm_light elm_test]     # number of tasks
    python scripts/kd03_cache.py --task I [--corpus ...]                     # compute task I

Tasks: per isotope, sigma_tot(n) and the transmission coefficients (for D(E)) or sigma_R(p) on the standard grids
(the isotopes of every sigma_tot / sigma_R target and record composition >= 1 %, and of the natural elements); per
system, the angular curves at every energy slot of its differential plots. Run in the review environment
(scripts/review_env.sh); ``scripts/kd03_cache.slurm`` submits the array.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora.review import common as R, kd03, plots as P  # noqa: E402


def tasks(corpora) -> list[tuple]:
    iso: set = set()
    ang: list = []
    for corpus in corpora:
        for stem in R.targets(corpus):
            recs = R.system_records(corpus, stem)
            A, Z = R.stem_AZ(stem)
            for sec, proj in (("neutron_total", "n"), ("proton_reaction", "p"), ("proton_reaction_inverse", "p")):
                if sec not in recs:
                    continue
                for a, z, _ in P._natural_weights(A, Z):
                    iso.add((proj, a, z))
                if proj == "n":
                    for r in recs[sec]:
                        try:
                            for a, z, _ in P._weights(r):
                                iso.add(("n", a, z))
                        except Exception:  # noqa: BLE001
                            pass
            if any(s in recs for s in ("elastic_diff_xs", "elastic_ay")):
                ang.append((corpus, stem))
    return [("integral",) + t for t in sorted(iso)] + [("angular",) + t for t in ang]


def run(task) -> None:
    t0 = time.time()
    if task[0] == "integral":
        _, proj, A, Z = task
        r = kd03.integral(proj, A, Z)
        if proj == "n":
            kd03.transmission(A, Z)
        print(task, "ok" if r is not None else "FAILED", f"{time.time() - t0:.0f} s", flush=True)
        return
    _, corpus, stem = task
    A, Z = R.stem_AZ(stem)
    groups = P.differential_groups(R.system_records(corpus, stem))
    n = 0
    for (obs, proj), recs in groups.items():
        if obs not in kd03.QUANTITY:
            continue
        for s in P.energy_slots(recs):
            n += kd03.angular(obs, proj, A, Z, s.E) is not None
    print(task, f"{n} curves", f"{time.time() - t0:.0f} s", flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--corpus", nargs="+", default=["elm", "elm_light", "elm_test"])
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--task", type=int)
    a = ap.parse_args(argv)
    T = tasks(a.corpus)
    if a.list:
        for i, t in enumerate(T):
            print(i, t)
        print(len(T))
        return 0
    run(T[a.task])
    return 0


if __name__ == "__main__":
    sys.exit(main())
