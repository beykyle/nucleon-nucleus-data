#!/usr/bin/env python3
"""Write spec/levels.csv: the lowest levels of every stable isotope, with its natural abundance.

The inelastic-contamination flags (``nn_corpora.inelastic``) need two facts a build must not depend on the TALYS
checkout for (the submodule is ``update = none``): the energy of a level EXFOR names only by number (``LVL-NUMB``),
and how many of a target's nuclei have an excited state low enough that a fast-neutron scattering experiment cannot
separate it from the ground state. Both come from the TALYS structure database (RIPL-3 discrete levels,
``structure/levels/final/<Sym>.lev``, and ``structure/abundance/<Sym>.abun``), read once here and committed.

    NN_TALYS_DIR=<a TALYS checkout> uv run python scripts/build_level_table.py [--levels 3] [--top 1.0]

Columns: Z, A, symbol, abundance_pct (natural abundance, %), level (0 = ground state), E_MeV, J, parity.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from nn_corpora import inelastic  # noqa: E402

TALYS = Path(os.environ.get("NN_TALYS_DIR", REPO_ROOT / "external" / "talys"))


def abundances(path: Path) -> list[tuple[int, int, float]]:
    """(Z, A, abundance %) of each stable isotope in an abundance file."""
    out = []
    for line in path.read_text().splitlines():
        p = line.split()
        if len(p) >= 3:
            out.append((int(p[0]), int(p[1]), float(p[2])))
    return out


def levels(path: Path, symbol: str, A: int, n: int, top: float) -> list[tuple[int, float, float, int]]:
    """The levels (number, E MeV, J, parity) of ``symbol``-``A`` in a RIPL level file: the ground state, the first
    ``n`` excited levels, and every further level up to ``top`` MeV."""
    lines = path.read_text(errors="replace").splitlines()
    head = re.compile(rf"\s*\d+\s+{A}\s+\d+\s+\d+\s+.*{symbol}0*{A}\s*$")
    for i, line in enumerate(lines):
        if head.match(line):
            out = []
            for body in lines[i + 1:]:
                if re.search(r"[A-Z][a-z]?\d+\s*$", body):
                    break  # the next nucleus's header
                # RIPL level line: the level number in columns 1-4, then E (MeV), J, parity; gamma-branching lines
                # are indented past column 4
                if body[:4].strip().isdigit():
                    p = body.split()
                    level = (int(p[0]), float(p[1]), float(p[2]), int(p[3]))
                    if len(out) > n and level[1] > top:
                        break
                    out.append(level)
            return out
    return []


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--levels", type=int, default=3, help="excited levels per isotope at least (default 3)")
    ap.add_argument("--top", type=float, default=1.0, help="and every level up to this energy, MeV (default 1)")
    args = ap.parse_args()
    root = TALYS / "structure"
    if not (root / "abundance").is_dir():
        raise SystemExit(f"no TALYS structure database at {root} (set NN_TALYS_DIR)")
    rows = []
    for abun in sorted((root / "abundance").glob("*.abun")):
        symbol = abun.stem
        lev = root / "levels" / "final" / f"{symbol}.lev"
        for Z, A, pct in abundances(abun):
            found = levels(lev, symbol, A, args.levels, args.top) if lev.exists() else []
            if not found:
                print(f"warning: no levels for {symbol}-{A}", file=sys.stderr)
            for number, E, J, parity in found:
                rows.append((Z, A, symbol, pct, number, E, J, parity))
    rows.sort(key=lambda r: (r[0], r[1], r[4]))
    with open(inelastic.LEVEL_TABLE, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["Z", "A", "symbol", "abundance_pct", "level", "E_MeV", "J", "parity"])
        for Z, A, symbol, pct, number, E, J, parity in rows:
            w.writerow([Z, A, symbol, f"{pct:g}", number, f"{E:.6f}", f"{J:g}", parity])
    print(f"wrote {inelastic.LEVEL_TABLE} ({len(rows)} levels)")


if __name__ == "__main__":
    main()
