#!/usr/bin/env python3
"""Write external/rotor_table.csv: E(2+_1), E(4+_1) and R4/2 = E(4+_1) / E(2+_1) per even-even isotope of every element
the ELM-family corpora (elm, elm_light, elm_test) query, from the RIPL-3 discrete-level library (levels/zZZZ.dat, the
2021 cut of ENSDF; Capote et al., Nucl. Data Sheets 110, 3107 (2009)), read from Kyle's Nook repository
(https://github.com/beykyle/nook, data/ripl3/levels) at a pinned commit (Kyle 12-11).

    NN_RIPL3_LEVELS=~/nook/data/ripl3/levels uv run python scripts/make_rotor_table.py

The first 2+ and first 4+ are the lowest levels whose ORIGINAL ENSDF spin-parity string (the RIPL 'spins' column, a18)
is 2+ or 4+, firm or tentative ("(2+)", "(4+)": flagged tentative); RIPL's own unique spin / parity columns are not
used because RIPL infers unknown spins and draws unknown parities at random (levels readme). Odd-A and odd-odd isotopes
have no R4/2 and are listed without one. Numbers only (no evaluated file is copied); the Nook commit and the md5 of each
level file read are in the header. Used by nn_corpora.rotor (the elm_integral domain rule for "deformed", Kyle 12-11).
"""
from __future__ import annotations

import hashlib
import os
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

LEVELS = Path(os.environ.get("NN_RIPL3_LEVELS", Path.home() / "nook" / "data" / "ripl3" / "levels"))
NOOK_COMMIT = "7a911c52ab9028cedd9b7980002831a7df67eeff"
#: the elements of the ELM-family queries (elm: Ca Ni Sr Zr Mo Sn Ba Sm Pb; elm_light: C O Ne Mg Si S Ar; elm_test:
#: Th U) and every isotope of each that the corpora or a natural sample hold
ELEMENTS = (6, 8, 10, 12, 14, 16, 18, 20, 28, 38, 40, 42, 50, 56, 62, 82, 90, 92)
_HEADER = re.compile(r"^\s*(\d+)([A-Z][a-z]?)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)")


def _levels(path: Path) -> dict[int, list[tuple[float, str]]]:
    """{A: [(E MeV, ENSDF spin-parity string), ...]} for every nucleus of one RIPL-3 levels file."""
    out: dict[int, list[tuple[float, str]]] = {}
    lines = path.read_text(errors="replace").splitlines()
    i = 0
    while i < len(lines):
        m = _HEADER.match(lines[i])
        if not m:
            i += 1
            continue
        A, nol = int(m.group(3)), int(m.group(5))
        i += 1
        levs = []
        while len(levs) < nol and i < len(lines):
            ln = lines[i]
            i += 1
            if ln[:3].strip().isdigit() and len(ln) > 45:  # a level record (gamma records start with 39 blanks)
                levs.append((float(ln[4:14]), ln[45:63].strip()))
        out[A] = levs
    return out


def first(levs, jp: str) -> tuple[float | None, bool]:
    """(energy of the lowest level whose ENSDF string is jp or (jp), tentative?)."""
    for e, s in levs:
        if e <= 0:
            continue
        if s == jp:
            return e, False
        if s in (f"({jp})", f"({jp[0]}){jp[1]}", f"{jp[0]}({jp[1]})"):
            return e, True
    return None, False


def main():
    from nn_corpora.composition import natural_abundances  # the abundances the corpora use (CIAAW + supplement)

    rows = []
    md5 = {}
    for Z in ELEMENTS:
        p = LEVELS / f"z{Z:03d}.dat"
        md5[p.name] = hashlib.md5(p.read_bytes()).hexdigest()
        table = _levels(p)
        As = sorted({int(A) for A, _, _ in natural_abundances(Z)} | {A for (A, z) in _extra() if z == Z})
        for A in As:
            if A % 2 or Z % 2:
                rows.append((Z, A, "", "", "", "", "odd-A or odd-odd: no R4/2"))
                continue
            levs = table.get(A, [])
            e2, t2 = first(levs, "2+")
            e4, t4 = first(levs, "4+")
            r = f"{e4 / e2:.3f}" if e2 and e4 else ""
            note = "; ".join(x for x in ("2+ tentative" if t2 else "", "4+ tentative" if t4 else "",
                                          "" if levs else "nucleus not in the file") if x)
            rows.append((Z, A, f"{e2:.6f}" if e2 else "", f"{e4:.6f}" if e4 else "", r,
                         "tentative" if (t2 or t4) else "", note))
    head = ("# E(2+_1), E(4+_1) (MeV) and R4/2 = E(4+_1)/E(2+_1) per isotope: RIPL-3 discrete levels (levels/zZZZ.dat, "
            "ENSDF 2021 cut; Capote et al., NDS 110, 3107 (2009)), from https://github.com/beykyle/nook commit "
            f"{NOOK_COMMIT} data/ripl3/levels; first level whose ENSDF spin-parity string is 2+ / 4+ (tentative "
            "flagged); md5 " + ", ".join(f"{k} {v}" for k, v in md5.items()) + "; scripts/make_rotor_table.py\n")
    with open(REPO / "external" / "rotor_table.csv", "w") as f:
        f.write(head)
        f.write("Z,A,E2_MeV,E4_MeV,R42,flag,note\n")
        for r in rows:
            f.write(",".join(str(v) for v in r) + "\n")
    print(f"{len(rows)} rows")


def _extra():
    """Non-natural isotopes of the corpora: 14C (elm_light), 232Th / 238U (elm_test; natural too)."""
    return {(14, 6), (232, 90), (238, 92)}


if __name__ == "__main__":
    main()
