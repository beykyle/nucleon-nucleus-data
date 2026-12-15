#!/usr/bin/env python3
"""The rebuild's change gate: compare two builds of ``data/`` and put every difference into a named category
(``nn_corpora.review.changes``); fail on anything uncategorised.

    python scripts/system_changes.py --base c6a8748 --allow FILE [--new data] [--out LOG] [--json LOG.json] [--check]

``--base``: a git revision (its ``data/`` and ``spec/windows.csv`` are read with ``git archive``) or a directory
holding ``data/`` (and ``spec/``). ``--new``: the new ``data/`` tree (default: this checkout's). ``--allow``: JSON
``{category: [key, ...]}``, the exact data sets each category allows (``SUBENTRY[#POINTER][@MeV]``; required: the
keys are never derived from the data). ``--out``: write the per-system report there (a log: outside the repository's
data/, docs/ and notebooks/); without it the report goes to stdout. ``--json``: the changes as JSON, the input of the
review items' ``gate`` producer (a log too). ``--check``: exit 1 if any change is
uncategorised.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora.review import changes as CH  # noqa: E402

#: the report is a log; it is never written into these
NOT_HERE = ("data", "docs", "notebooks", "spec", "evidence")


def base_tree(base: str, workdir: Path) -> Path:
    """The directory holding the base build's ``data/`` (and ``spec/``): ``base`` itself, or a git revision's tree
    extracted into ``workdir``."""
    p = Path(base)
    if (p / "data").is_dir():
        return p
    out = workdir / "base"
    out.mkdir(parents=True, exist_ok=True)
    tar = workdir / "base.tar"
    with open(tar, "wb") as f:
        subprocess.run(["git", "archive", base, "data", "spec"], cwd=ROOT, stdout=f, check=True)
    with tarfile.open(tar) as t:
        t.extractall(out, filter="data")
    tar.unlink()
    return out


def check_out_path(out: Path) -> None:
    out = out.resolve()
    for d in NOT_HERE:
        if out.is_relative_to((ROOT / d).resolve()):
            raise SystemExit(f"--out {out}: the change report is a log, not part of {d}/")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--base", required=True, help="git revision or directory holding data/")
    ap.add_argument("--new", type=Path, default=ROOT / "data", help="the new data/ tree (default: this checkout's)")
    ap.add_argument("--allow", type=Path, required=True,
                    help="JSON {category: [key, ...]}: the data sets each category allows (SUBENTRY[#POINTER][@MeV])")
    ap.add_argument("--out", type=Path, help="write the report here (a log outside data/, docs/, notebooks/)")
    ap.add_argument("--check", action="store_true", help="exit 1 if any change is uncategorised")
    ap.add_argument("--json", type=Path, help="also write the changes as JSON (a log; the review items' gate input)")
    a = ap.parse_args(argv)
    for p in (a.out, a.json):
        if p:
            check_out_path(p)
    with tempfile.TemporaryDirectory() as tmp:
        bt = base_tree(a.base, Path(tmp))
        base = CH.load_build(bt / "data", bt / "spec" / "windows.csv")
    new = CH.load_build(a.new, a.new.parent / "spec" / "windows.csv")
    keys = CH.make_keys(base, new, json.loads(a.allow.read_text()) if a.allow else None)
    changes = CH.compare(base, new, keys)
    text = CH.report(base, new, keys, changes, a.base, str(a.new))
    if a.json:
        a.json.parent.mkdir(parents=True, exist_ok=True)
        a.json.write_text(json.dumps(CH.to_json(changes, a.base, str(a.new))))
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(text)
        print(f"wrote {a.out}")
    else:
        print(text)
    unc = [c for c in changes if c.uncategorised]
    print(f"{len(changes)} changes, {len(unc)} uncategorised")
    return 1 if a.check and unc else 0


if __name__ == "__main__":
    sys.exit(main())
