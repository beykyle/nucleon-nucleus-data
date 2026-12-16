#!/usr/bin/env python3
"""Error-floor and consistency report of one sector of a corpus (nn_corpora.review.consistency, .sector_report).

    python scripts/consistency_report.py --build DIR --corpus elm --sector neutron_total --out DIR
    python scripts/consistency_report.py --build DIR --all --out DIR

Writes ``<out>/<corpus>/<sector>.html``, its figures and ``summary.json`` under ``<out>/<corpus>/<sector>/``.
Workers for the simulations: NN_REVIEW_WORKERS (default: the CPUs available). KD03 comes from the review
cache (``NN_REVIEW_CACHE``) or jitr (the review environment); D(E) needs the TALYS
structure data (``NN_TALYS_DIR``). A review aid: nothing in the build changes.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora.review import consistency as CS  # noqa: E402
from nn_corpora.review import sector_report as SR  # noqa: E402

CORPORA = ("elm", "elm_light")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--build", type=Path, default=ROOT)
    ap.add_argument("--corpus", choices=CORPORA)
    ap.add_argument("--sector", choices=sorted(CS.INTEGRAL))
    ap.add_argument("--all", action="store_true", help="every corpus and integral sector")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--no-compute", action="store_true", help="KD03 and D(E) from the cache only")
    ap.add_argument("--no-keep", action="store_true", help="skip the keep-list analysis")
    ap.add_argument("--boot-reps", type=int, default=100, help="parametric bootstrap replicates (0: none)")
    ap.add_argument("--null-reps", type=int, default=200,
                    help="null simulations for the chance rates of the range rules (0: none)")
    a = ap.parse_args(argv)
    if not a.all and not (a.corpus and a.sector):
        ap.error("give --corpus and --sector, or --all")
    if a.out.resolve().is_relative_to((a.build / "data").resolve()):
        raise SystemExit("--out: the report is not part of data/")
    jobs = [(c, s) for c in CORPORA for s in CS.INTEGRAL] if a.all else [(a.corpus, a.sector)]
    for corpus, sector in jobs:
        if not (a.build / "data" / corpus / sector).is_dir():
            print(f"{corpus}/{sector}: no data, skipped")
            continue
        t = time.time()
        A = CS.analyse(a.build / "data", corpus, sector, compute=not a.no_compute, keep=not a.no_keep,
                       boot_reps=a.boot_reps, null_reps=a.null_reps)
        page = SR.write(A, a.out)
        print(f"{corpus}/{sector}: {len(A.sets)} sets, {A.fit.nobs} averages in the fit, σ_ν = {A.fit.sig_nu:.4f}; "
              f"{time.time() - t:.0f} s -> {page}", flush=True)
        for w in A.warnings:
            print("WARNING:", w)
    return 0


if __name__ == "__main__":
    sys.exit(main())
