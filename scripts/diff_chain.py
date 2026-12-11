"""Ordered diff of two data trees, record by record, ignoring only the ``chain`` field of each record.

usage: python scripts/diff_chain.py OLD NEW [--tol 1e-12] [--max-show 5]

Every file under OLD and NEW is compared (same relative paths):
- ``*.json``: parsed and compared in order, strictly: list order, key order, value types (1 vs 1.0 vs True) and
  exact float values. A ``chain`` key on any record (dict inside a top-level list) is removed first. Because every
  writer here is Python ``json``, equal parsed structures with equal key order mean equal text; the bytes are also
  compared when neither side carries a ``chain``, so a pure formatting change is still reported.
- other files: bytes.

Unlike diff_g.py nothing is keyed, so duplicate (subentry, energy) records cannot hide each other, and the
``curation`` block is compared too.

A file whose only differences are floats with relative difference <= --tol is reported as float noise (listed,
and not counted as a failure). Exit status: 0 if no file differs beyond noise, 1 otherwise.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path


def strip_chain(doc):
    if isinstance(doc, list):
        return [{k: v for k, v in r.items() if k != "chain"} if isinstance(r, dict) else r for r in doc], any(
            isinstance(r, dict) and "chain" in r for r in doc)
    return doc, False


def walk(a, b, path, out, tol):
    """Append (path, kind, reldiff) for each difference; kind 'noise' for floats within tol."""
    if type(a) is not type(b):
        out.append((path, f"type {type(a).__name__} -> {type(b).__name__}", None))
    elif isinstance(a, dict):
        if list(a) != list(b):
            out.append((path, f"keys {sorted(set(a) ^ set(b)) or 'order'}", None))
        for k in a:
            if k in b:
                walk(a[k], b[k], f"{path}.{k}", out, tol)
    elif isinstance(a, list):
        if len(a) != len(b):
            out.append((path, f"length {len(a)} -> {len(b)}", None))
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", out, tol)
    elif isinstance(a, float):
        if a != b and not (math.isnan(a) and math.isnan(b)):
            rel = abs(a - b) / max(abs(a), abs(b))
            out.append((path, "noise" if rel <= tol else "value", rel))
    elif a != b:
        out.append((path, "value", None))


def compare(fa: Path, fb: Path, tol):
    if fa.suffix != ".json":
        return [] if fa.read_bytes() == fb.read_bytes() else [("", "bytes", None)]
    ta, tb = fa.read_text(), fb.read_text()
    da, ca = strip_chain(json.loads(ta))
    db, cb = strip_chain(json.loads(tb))
    out = []
    walk(da, db, "", out, tol)
    if not out and not (ca or cb) and ta != tb:
        out.append(("", "formatting", None))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("old", type=Path)
    ap.add_argument("new", type=Path)
    ap.add_argument("--tol", type=float, default=1e-12, help="relative float difference reported as noise")
    ap.add_argument("--max-show", type=int, default=5, help="differences shown per file")
    a = ap.parse_args(argv)
    files_a = {p.relative_to(a.old) for p in a.old.rglob("*") if p.is_file()}
    files_b = {p.relative_to(a.new) for p in a.new.rglob("*") if p.is_file()}
    bad, noise, n_rec, n_chain = [], [], 0, 0
    for f in sorted(files_a - files_b):
        bad.append(f"- only in OLD: {f}")
    for f in sorted(files_b - files_a):
        bad.append(f"+ only in NEW: {f}")
    for f in sorted(files_a & files_b):
        if f.suffix == ".json":
            doc = json.loads((a.new / f).read_text())
            if isinstance(doc, list):
                n_rec += len(doc)
                n_chain += sum(isinstance(r, dict) and "chain" in r for r in doc)
        d = compare(a.old / f, a.new / f, a.tol)
        if not d:
            continue
        if all(k == "noise" for _, k, _ in d):
            noise.append((f, len(d), max(r for _, _, r in d)))
            continue
        real = [x for x in d if x[1] != "noise"]
        bad.append(f"! {f}: {len(real)} differences" + (f" (+{len(d) - len(real)} noise)" if len(d) > len(real) else ""))
        for p, k, r in real[: a.max_show]:
            bad.append(f"    {p or '<file>'}: {k}" + (f" rel {r:.3g}" if r is not None else ""))
    print(f"files compared: {len(files_a & files_b)}; records in NEW: {n_rec}; records with chain: {n_chain}")
    print(f"float-noise files (rel <= {a.tol:g}): {len(noise)}")
    for f, n, r in noise:
        print(f"  ~ {f}: {n} values, max rel {r:.3g}")
    print(f"differing files: {sum(1 for b in bad if not b.startswith('    '))}")
    print("\n".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
