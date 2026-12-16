"""Print what the curation did to records: their chains of steps, as compact lines with reasons.

usage: python scripts/trace.py KEY [KEY ...] [--corpus elm] [--data DIR] [--all-stages]

KEY is an EXFOR subentry (``O0287011``), entry (``O0287``) or target file stem (``Pb_208``). By default only the steps
after reading and conversion are shown (units, frame, ratio to Rutherford, the default normalisation and the JSON
rounding are stages ``read`` / ``convert``), and records with no such step are skipped; ``--all-stages`` shows every
step of every matching record.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora.chain import STAGES, chain_of  # noqa: E402
from nn_corpora.serialize import record_files  # noqa: E402


def records(data: Path, corpus: str, keys: list[str]):
    for path in record_files((data / corpus).glob("*/*.json")):
        stem_match = path.stem in keys
        for rec in json.loads(path.read_text()):
            sub = str(rec.get("EXFORAccessionNumber", ""))
            if stem_match or sub in keys or sub[:5] in keys:
                yield path, rec


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("keys", nargs="+")
    ap.add_argument("--corpus", default="elm")
    ap.add_argument("--data", type=Path, default=ROOT / "data")
    ap.add_argument("--all-stages", action="store_true")
    a = ap.parse_args(argv)
    stages = STAGES if a.all_stages else ("curate", "evaluate", "model")
    shown = skipped = 0
    for path, rec in records(a.data, a.corpus, a.keys):
        lines = chain_of(rec).describe(stages)
        if not lines:
            skipped += 1
            continue
        shown += 1
        e = rec.get("energy")
        print(f"{path.parent.name}/{path.stem} {rec['EXFORAccessionNumber']}"
              + (f" {e:g} MeV" if e is not None else "") + f" ({len(rec['data']['x'])} pt)")
        for line in lines:
            print(f"    {line}")
    print(f"{shown} record(s) shown, {skipped} with no step after read/convert")


if __name__ == "__main__":
    main()
