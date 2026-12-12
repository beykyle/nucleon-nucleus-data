#!/usr/bin/env python3
"""Regenerate ``spec/known_missing.csv`` from ``data/<corpus>/excluded.json`` of the tabulated corpora.

Every row of a tabulated corpus's spec tables must be accounted for. Rows that do not resolve, and rows whose data set
is left out in cleaning, are recorded by the build in ``data/<corpus>/excluded.json`` (``nn_corpora.exclusions``);
this allowlist is the subset the coverage check reads (``report.check_coverage``): any row that stops resolving
later -- because EXFOR was revised, or because a change here silently dropped it -- fails the build instead of
passing unnoticed until it is reviewed and the allowlist regenerated.

Run this only after reviewing why the rows in question do not resolve: it records the current state, it does not
judge it.

Usage::

    python scripts/refresh_known_missing.py [--corpus NAME ...] [--check]

``--check``: exit 1 if the file on disk differs from what the data give (nothing written).
"""

from __future__ import annotations

import argparse
import collections
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from nn_corpora import exclusions, report, spec  # noqa: E402


def rows_from_excluded(corpora) -> list[report.KnownMissing]:
    rows = []
    for corpus in corpora:
        doc = exclusions.load(corpus, spec.DATA_DIR)
        for sector, section in doc["sectors"].items():
            for e in section["excluded"]:
                if "category" not in e:
                    continue
                row = e["spec_row"]
                rows.append(report.KnownMissing(
                    corpus=corpus, sector=sector, target_label=row["target"], energy_mev=float(row["energy"]),
                    subentry=row["subentry"], category=e["category"], reason=e["chain"][-1]["reason"]))
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", nargs="+", help="only these corpora (default: every tabulated corpus)")
    ap.add_argument("--check", action="store_true", help="compare with the file on disk; write nothing")
    args = ap.parse_args()
    unknown = set(args.corpus or ()) - set(spec.TABULATED)
    if unknown:
        ap.error(f"not registered in nn_corpora.spec.TABULATED: {', '.join(sorted(unknown))}")
    corpora = args.corpus or list(spec.TABULATED)
    rows = rows_from_excluded(corpora)
    if args.corpus:  # keep the other corpora's rows
        rows += [r for r in report.load_known_missing().values() if r.corpus not in args.corpus]
    counts = collections.Counter(r.category for r in rows)
    print(f"{len(rows)} unresolved rows:")
    for category, n in counts.most_common():
        print(f"  {n:5d}  {category}")
    if args.check:
        on_disk = report.load_known_missing()
        now = {r.key: r for r in rows}
        diff = sorted(set(on_disk.items()) ^ set(now.items()), key=str)
        for key, r in diff:
            print(f"  {'-' if on_disk.get(key) == r else '+'} {r.corpus} {r.sector} {r.subentry} {r.energy_mev}: "
                  f"{r.category}: {r.reason[:100]}")
        sys.exit(1 if diff else 0)
    report.write_known_missing(rows)
    print(f"wrote {report.KNOWN_MISSING_PATH}")


if __name__ == "__main__":
    main()
