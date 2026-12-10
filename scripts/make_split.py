#!/usr/bin/env python3
"""Write the stage-4 entry-level train / hold-out split manifest (D-2; nn_corpora.split) for the ELM and ELM-light
corpora, and print the counts per sector.

    uv run python scripts/make_split.py [--out docs/split/split_manifest.json] [--fraction 0.2] [--seed s4-2026-12]
"""
import argparse
import json
from pathlib import Path

from nn_corpora import spec, split

ap = argparse.ArgumentParser()
ap.add_argument("--out", default="docs/split/split_manifest.json")
ap.add_argument("--fraction", type=float, default=split.FRACTION)
ap.add_argument("--seed", default=split.SEED)
a = ap.parse_args()
m = split.assign(split.corpus_records(spec.DATA_DIR), fraction=a.fraction, seed=a.seed)
out = Path(a.out)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(m, indent=1) + "\n")
print(f"wrote {out}")
for sec, c in sorted(m["counts"].items()):
    print(f"{sec:40s} " + "  ".join(f"{k}: {v['groups']} groups / {v['records']} records / {v['points']} pts"
                                    for k, v in sorted(c.items())))
print(f"excluded (default_use false): {len(m['excluded'])} records")
