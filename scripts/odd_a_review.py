#!/usr/bin/env python3
"""The odd-A review list (nn_corpora.review.odd_a): one row per (corpus, system, projectile, sector) with a record
measured on a natural or composite sample. A review list, never data.

    python scripts/odd_a_review.py [--data DIR] OUT.md
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora.review import common as R  # noqa: E402
from nn_corpora.review import odd_a  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--data", type=Path, default=R.DATA)
    ap.add_argument("--label", default=None, help="how the report names the data (default: the directory)")
    a = ap.parse_args(argv)
    rs = odd_a.rows(a.data)
    a.out.write_text(odd_a.markdown(rs, a.label or str(a.data)))
    print(f"{len(rs)} rows, {sum(r.total >= odd_a.LOOK_AT for r in rs)} to look at -> {a.out}")


if __name__ == "__main__":
    main()
