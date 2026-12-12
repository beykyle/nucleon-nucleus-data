"""Ordered diff of two data trees, record by record, ignoring only the ``chain`` field of each record.

usage: python scripts/diff_chain.py OLD NEW [--tol 1e-12] [--max-show 5]
       python scripts/diff_chain.py OLD NEW --numeric [--tol 1e-12] [--show 1e-6]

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

``--numeric``: only the numbers a calibration uses are compared: each record's data.x, data.y, data.y_err and
systematic_normalization_error, records matched by (subentry, energy to 9 decimals, pointer, occurrence). Printed: records only in
one tree, a per-sector table (records and points changed, the largest relative change), every record changed by
more than --show, and which other fields changed how often (chain, text, metadata). Exit status 1 if any number
changed by more than --tol or a record appears or disappears.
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


NUMERIC = ("x", "y", "y_err")


def _key(r, seen):
    e = r.get("energy")
    if isinstance(e, float):
        e = round(e, 9)  # F1: an energy written with its full float, not 10 decimals, is the same record
    k = (str(r.get("EXFORAccessionNumber")), e, r.get("pointer"))
    seen[k] = seen.get(k, -1) + 1
    return (*k, seen[k])


def _rel(a, b):
    a, b = float(a), float(b)
    if a == b or (math.isnan(a) and math.isnan(b)):
        return 0.0
    return abs(a - b) / max(abs(a), abs(b))


def numeric(a, tol, show):
    files = sorted({p.relative_to(a.old) for p in a.old.rglob("*.json")} | {p.relative_to(a.new) for p in a.new.rglob("*.json")})
    table, big, structural, other = {}, [], [], {}
    for f in files:
        pa, pb = a.old / f, a.new / f
        da = json.loads(pa.read_text()) if pa.exists() else []
        db = json.loads(pb.read_text()) if pb.exists() else []
        if not (isinstance(da, list) and isinstance(db, list)) or not any(isinstance(r, dict) and "data" in r
                                                                         for r in da + db):
            continue
        sa, sb = {}, {}
        ra = {_key(r, sa): r for r in da}
        rb = {_key(r, sb): r for r in db}
        sector = "/".join(f.parts[:2])
        row = table.setdefault(sector, [0, 0, 0, 0, 0.0])  # records, changed records, points, changed points, max rel
        for k in sorted(set(ra) ^ set(rb), key=str):
            structural.append(f"{'-' if k in ra else '+'} {f} {k[0]} E={k[1]}" + (f" #{k[2]}" if k[2] else ""))
        for k in ra.keys() & rb.keys():
            x, y = ra[k], rb[k]
            row[0] += 1
            dx, dy = x["data"], y["data"]
            n = len(dx.get("x", []))
            row[2] += n
            worst, fields, changed_pts = 0.0, set(), set()
            for c in NUMERIC:
                u, v = dx.get(c, []), dy.get(c, [])
                if len(u) != len(v):
                    structural.append(f"! {f} {k[0]} E={k[1]}: {c} length {len(u)} -> {len(v)}")
                    worst, fields = 1.0, fields | {c}
                    continue
                for i, (p, q) in enumerate(zip(u, v)):
                    r = _rel(p, q)
                    if r > tol:
                        worst, fields = max(worst, r), fields | {c}
                        changed_pts.add(i)
            r = _rel(dx.get("systematic_normalization_error", 0.0), dy.get("systematic_normalization_error", 0.0))
            if r > tol:
                worst, fields = max(worst, r), fields | {"norm"}
            if fields:
                row[1] += 1
                row[3] += len(changed_pts)
                row[4] = max(row[4], worst)
                if worst > show:
                    big.append(f"{f} {k[0]} E={k[1]}" + (f" #{k[2]}" if k[2] else "") +
                               f": {', '.join(sorted(fields))} max rel {worst:.3g}")
            for key in set(x) | set(y):
                if key != "data" and x.get(key) != y.get(key):
                    other[key] = other.get(key, 0) + 1
            for key in set(dx) | set(dy):
                if key not in NUMERIC and key != "systematic_normalization_error" and dx.get(key) != dy.get(key):
                    other["data." + key] = other.get("data." + key, 0) + 1
    print(f"{'sector':45s} {'records':>8s} {'changed':>8s} {'points':>9s} {'changed':>8s} {'max rel':>9s}")
    for sec, (nr, cr, npt, cp, mx) in sorted(table.items()):
        if cr or a.all_rows:
            print(f"{sec:45s} {nr:8d} {cr:8d} {npt:9d} {cp:8d} {mx:9.3g}")
    tot = [sum(v[i] for v in table.values()) for i in range(4)]
    print(f"{'total':45s} {tot[0]:8d} {tot[1]:8d} {tot[2]:9d} {tot[3]:8d}")
    print(f"records added / removed / resized: {len(structural)}")
    print("\n".join("  " + x for x in structural[:200]))
    print(f"records changed by more than {show:g}: {len(big)}")
    print("\n".join("  " + x for x in big[:500]))
    print("other fields changed (records):", dict(sorted(other.items())))
    return 1 if (tot[1] or structural) else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("old", type=Path)
    ap.add_argument("new", type=Path)
    ap.add_argument("--tol", type=float, default=1e-12, help="relative float difference reported as noise")
    ap.add_argument("--max-show", type=int, default=5, help="differences shown per file")
    ap.add_argument("--numeric", action="store_true", help="compare only x, y, y_err and the normalisation")
    ap.add_argument("--show", type=float, default=1e-6, help="--numeric: list records changed by more than this")
    ap.add_argument("--all-rows", action="store_true", help="--numeric: list unchanged sectors too")
    a = ap.parse_args(argv)
    if a.numeric:
        return numeric(a, a.tol, a.show)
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
