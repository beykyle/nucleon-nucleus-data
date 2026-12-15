"""EXFOR FLAG values that mark separate runs: ``spec/flags.csv`` and the Split of a data set into its runs.

EXFOR's FLAG column marks points with a note in the BIB keyword FLAG. Where the note says the points are another
measurement (a second series, another sample, detector, target or beam setup), the points of each flag value are a
separate run with its own normalisation. ``spec/flags.csv`` holds one row per (subentry, flag value) the curation acts
on, with its kind and a self-contained reason taken from the flag note:

- ``run``: the points with this flag are one run (a record of their own);
- ``drop``: the points with this flag are not data (removed before the split);
- ``keep``: the flag is information only (an average, the source figure, an angular acceptance); nothing changes.

A subentry with a ``run`` row is split (``runs``): one record per run, the points without a run flag (no flag, or a
``keep`` flag) forming the main run. Separate detectors are separate runs; strips or channels of one detector are one
run. Only the subentries in the table are touched; the other flags stay on the points as information.

The split goes in the chain right after the data set's read (``chain.Split``), so every run's chain starts from the
parent's read and replays. The minimum-angle rules apply to the parent before the split; the uncertainty, |A_y| and
window rules to each run. Within a run, only whole identical rows are removed as duplicates (``duplicates``): repeated
angles with other values are repeated measurements and stay.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from . import spec
from .chain import Drop, Points, Split

TABLE = spec.SPEC_DIR / "flags.csv"
KINDS = ("run", "drop", "keep")
#: the run label of the points without a run flag
MAIN = "main"
MAIN_REASON = "the points with no run flag: the main measurement"


@dataclass(frozen=True)
class Row:
    subentry: str
    flag: float
    kind: str
    reason: str


def parse(path: Path) -> dict[str, dict[float, Row]]:
    """{subentry: {flag value: Row}} of a flag table; raises on an unknown kind, a missing reason or a repeated row."""
    out: dict[str, dict[float, Row]] = {}
    with Path(path).open(newline="") as f:
        for r in csv.DictReader(f):
            row = Row(r["subentry"].strip(), float(r["flag"]), r["kind"].strip(), r["reason"].strip())
            if row.kind not in KINDS:
                raise ValueError(f"{path}: {row.subentry} flag {row.flag:g}: kind {row.kind!r} is not one of {KINDS}")
            if not row.reason:
                raise ValueError(f"{path}: {row.subentry} flag {row.flag:g}: no reason")
            if row.flag in out.setdefault(row.subentry, {}):
                raise ValueError(f"{path}: {row.subentry} flag {row.flag:g} twice")
            out[row.subentry][row.flag] = row
    return out


@lru_cache(maxsize=None)
def table(path: Path = TABLE) -> dict[str, dict[float, Row]]:
    return parse(path)


def label(flag: float) -> str:
    """The run label of a flag value ("1" for 1.0)."""
    return f"{flag:g}"


def split_subentries(rows: dict[str, dict[float, Row]] | None = None) -> set[str]:
    """The subentries the table splits (those with a ``run`` or ``drop`` row)."""
    rows = table() if rows is None else rows
    return {s for s, r in rows.items() if any(x.kind in ("run", "drop") for x in r.values())}


def runs(subentry: str, flag, rows: dict[str, dict[float, Row]] | None = None) -> list[tuple[str, list]] | None:
    """The steps that make the runs of a data set of ``subentry`` whose points carry EXFOR flags ``flag`` (NaN: no
    flag): [(run label, [Drop of the drop-flag points, if any; Split])], one per run present, the main run (``MAIN``)
    first; None when the table does not split the subentry or the data set has no FLAG column."""
    rows = (table() if rows is None else rows).get(str(subentry)[:8], {})
    if flag is None or not any(r.kind in ("run", "drop") for r in rows.values()):
        return None
    flag = np.asarray(flag, dtype=float)
    kind = np.array([rows[f].kind if np.isfinite(f) and f in rows else "keep" for f in flag], dtype=object)
    steps: list = []
    if (kind == "drop").any():
        dropped = sorted({float(f) for f, k in zip(flag, kind) if k == "drop"})
        steps.append(Drop(removed=np.flatnonzero(kind == "drop").tolist(), kind="flag",
                          reason="; ".join(f"flag {label(f)}: {rows[f].reason}" for f in dropped)))
        flag, kind = flag[kind != "drop"], kind[kind != "drop"]
    groups = [(MAIN, kind != "run", MAIN_REASON)] + [
        (label(f), (kind == "run") & (flag == f), rows[f].reason)
        for f in sorted({float(f) for f, k in zip(flag, kind) if k == "run"})]
    return [(run, [*steps, Split(run=run, removed=np.flatnonzero(~mask).tolist(), reason=why)])
            for run, mask, why in groups if mask.any()]


def duplicates(p: Points) -> Drop | None:
    """A Drop of the rows of ``p`` that repeat an earlier row in every column (x, y, y_err and every per-point
    array), or None if there is none."""
    seen, dup = set(), []
    cols = [p.x, p.y, p.y_err, *(np.asarray(v) for _, v in sorted(p.aligned.items()))]
    for i, row in enumerate(zip(*cols)):
        key = tuple("nan" if isinstance(v, float) and v != v else v for v in (x.item() if hasattr(x, "item") else x
                                                                             for x in row))
        if key in seen:
            dup.append(i)
        seen.add(key)
    if not dup:
        return None
    return Drop(removed=dup, kind="duplicate", reason="whole rows repeated in EXFOR (every column the same)")
