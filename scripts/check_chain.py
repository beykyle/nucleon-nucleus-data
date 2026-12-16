"""Check the ``chain`` of every record of a data tree.

usage: python scripts/check_chain.py [DATA_DIR] [--replay] [--inverse] [--workers N] [--corpus C ...]

Always (no EXFOR needed):
- every record has a chain, which starts with a Read (or a Combine of read chains);
- the chain round-trips through the step classes (``chain_of``, which completes the Read from the record, then
  ``to_json`` and ``slim_reads``, as the writer does).

``--replay`` (needs the EXFOR database: export X43I_DATAPATH first): replaying the chain from its Read reproduces the
record's x, y, y_err and normalisation exactly, and the per-point arrays the record and the replay both have (x_err,
...); the record has EXFOR's ``flag`` if and only if the replay does.

``--inverse`` (needs EXFOR too): undoing the steps from the record's data back to the Read (the invertible steps by
their inverse; Drop and Window by putting the removed points back as unknown; stopping at a Combine) gives the points
as read, at the points kept, within the 10-decimal rounding of the angular records' JSON writer.

Exit status 1 if any record fails.
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora import chain as C  # noqa: E402
from nn_corpora.serialize import record_files  # noqa: E402


def undo_to_read(ch: C.Chain, p: C.Points) -> tuple[C.Points, int]:
    """(points at the Read, how many steps were undone): removed points come back as NaN."""
    for k in range(len(ch) - 1, 0, -1):
        step = ch[k]
        if isinstance(step, (C.Drop, C.Window)):
            n = p.n + len(step.removed)
            keep = np.ones(n, bool)
            keep[np.asarray(step.removed, dtype=int)] = False

            def put(a):
                out = np.full(n, np.nan)
                out[keep] = a
                return out
            p = C.Points(put(p.x), put(p.y), put(p.y_err), p.norm)
        elif step.invertible:
            p = step.undo(p)
        else:
            raise StopIteration(step.op)
    return p, len(ch) - 1


def same_aligned(q: C.Points, final: C.Points) -> bool:
    """Whether a replay's per-point arrays match the record's: equal where both have one, and the flag in both or
    neither (a record leaves out what its writer omits, e.g. an all-zero x_err)."""
    if ("flag" in q.aligned) != ("flag" in final.aligned):
        return False
    return all(np.array_equal(np.asarray(q.aligned[k], dtype=float), np.asarray(final.aligned[k], dtype=float),
                              equal_nan=True) for k in set(q.aligned) & set(final.aligned))


def check_file(path: str, replay: bool, inverse: bool) -> tuple[Counter, list[str]]:
    n, bad = Counter(), []
    for i, rec in enumerate(json.loads(Path(path).read_text())):
        where = f"{path}[{i}] {rec.get('EXFORAccessionNumber')} {rec.get('energy', '')}"
        items = rec.get("chain")
        n["records"] += 1
        if not items:
            bad.append(f"{where}: no chain")
            continue
        if items[0]["op"] not in ("read", "combine"):
            bad.append(f"{where}: chain starts with {items[0]['op']}")
        ch = C.chain_of(rec)
        if json.loads(json.dumps(C.slim_reads({**rec, "chain": ch.to_json()}))) != items:
            bad.append(f"{where}: chain does not round-trip")
        n["steps"] += len(ch)
        if not (replay or inverse):
            continue
        d = rec["data"]
        final = C.payload_points(rec)
        try:
            if replay:
                q = ch.run()
                same = (np.array_equal(q.x, final.x, equal_nan=True) and np.array_equal(q.y, final.y, equal_nan=True)
                        and np.array_equal(q.y_err, final.y_err, equal_nan=True)
                        and q.norm == float(d.get("systematic_normalization_error", 0.0)) and same_aligned(q, final))
                n["replayed"] += 1
                if not same:
                    bad.append(f"{where}: replay differs")
            if inverse and items[0]["op"] == "read":
                try:
                    back, _ = undo_to_read(ch, final)
                except StopIteration as stop:
                    n[f"inverse stopped at {stop.value}"] += 1
                    continue
                raw = ch[0].apply()
                ok = ~np.isnan(back.y)
                if raw.n != back.n:
                    bad.append(f"{where}: inverse has {back.n} points, the Read {raw.n}")
                    continue
                scale = np.nanmax(np.abs(raw.y[ok])) if ok.any() else 1.0
                tol = dict(rtol=1e-6, atol=1e-9 * scale)
                if not (np.allclose(back.x[ok], raw.x[ok], rtol=1e-6, atol=1e-9 * np.nanmax(np.abs(raw.x)))
                        and np.allclose(back.y[ok], raw.y[ok], **tol)
                        and np.allclose(back.y_err[ok], raw.y_err[ok], **tol)):
                    bad.append(f"{where}: inverse does not give the points as read")
                n["inverted"] += 1
        except Exception as e:  # noqa: BLE001 - reported per record
            bad.append(f"{where}: {type(e).__name__}: {e}")
    return n, bad


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("data", nargs="?", type=Path, default=ROOT / "data")
    ap.add_argument("--replay", action="store_true")
    ap.add_argument("--inverse", action="store_true")
    ap.add_argument("--corpus", nargs="*")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(argv)
    files = [str(f) for f in record_files(a.data.glob("*/*/*.json"))
             if not a.corpus or f.parts[-3] in a.corpus]
    total, bad = Counter(), []
    with ProcessPoolExecutor(a.workers) as ex:
        for n, b in ex.map(check_file, files, [a.replay] * len(files), [a.inverse] * len(files)):
            total.update(n)
            bad += b
    print(dict(total))
    print(f"{len(bad)} problem(s)")
    for line in bad[:200]:
        print("  " + line)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
