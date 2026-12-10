#!/usr/bin/env python3
"""Write external/resonance_limits.csv: per isotope of the ELM / ELM-light / hold-out targets, the s-wave level
spacing D0 (RIPL-3 values as shipped with TALYS, structure/resonances/<Sym>.res) and the top of the first evaluated
resonance range with its type (ENDF/B-VIII.1 MF2 MT151, as shipped with TALYS, structure/resfiles/endfb8.1).

    NN_TALYS_DIR=/path/to/talys uv run python scripts/make_resonance_limits.py

Numbers only (no evaluated files are copied); the TALYS commit is recorded in the header. Used by
integral_curate.low_energy_limit (elm_integral: E_FLOOR_MEV, LEVEL_SPACINGS, AVERAGING_FRACTION, SMOOTH_POTENTIAL).
"""
from __future__ import annotations

import csv
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from nn_corpora import elm_integral as D  # noqa: E402
from nn_corpora import spec  # noqa: E402

TALYS = Path(os.environ.get("NN_TALYS_DIR", REPO / "external" / "talys"))


def isotopes() -> list[tuple[int, int]]:
    """Every isotope a curated sigma_tot target can mean: the targets, and every naturally abundant isotope of
    their elements (natural samples)."""
    from nn_corpora.integral_curate import natural_abundances

    out = set(spec.BETA2_BY_TARGET) | set(spec.ELM_LIGHT_TARGETS) | set(D.HOLDOUT_TARGETS)
    for Z in {z for _, z in out}:
        out |= {(a, z) for a, z, _ in natural_abundances(Z)}
    return sorted(out, key=lambda t: (t[1], t[0]))


def d0(A: int, Z: int):
    """D0 (eV) for neutrons on target (A, Z): TALYS lists RIPL-3 resonance parameters by the compound nucleus A + 1
    (e.g. Sm 148 holds D0 = 5.7 eV, the 147Sm target value)."""
    import periodictable

    path = TALYS / "structure" / "resonances" / f"{periodictable.elements[Z].symbol}.res"
    if not path.exists():
        return None, None
    for line in path.read_text().splitlines():
        if line.startswith("#") or len(line) < 27:
            continue
        # fixed-width columns: Z [0:4], A [4:8], l [8:12], D [12:27], dD [27:42] (blank where unknown)
        z, a, l, dv, dd = line[0:4], line[4:8], line[8:12], line[12:27].strip(), line[27:42].strip()
        if int(z) == Z and int(a) == A + 1 and int(l) == 0:
            return (float(dv) if dv else None), (float(dd) if dd else None)
    return None, None


def endf_range(A: int, Z: int):
    """(EL, EH in eV, LRU, NER) of the first resonance range in MF2 MT151, or Nones."""
    import periodictable

    path = TALYS / "structure" / "resfiles" / "endfb8.1" / f"n-{periodictable.elements[Z].symbol}{A:03d}.res.endfb8.1"
    if not path.exists():
        path = TALYS / "structure" / "resfiles" / "endfb8.1" / f"n-{periodictable.elements[Z].symbol}{A}.res.endfb8.1"
    if not path.exists():
        return None, None, None, None
    mf2 = [line for line in path.read_text().splitlines() if line[70:72].strip() == "2" and line[72:75].strip() == "151"]
    if len(mf2) < 3:
        return None, None, None, None

    def num(s):
        s = s.strip()
        if not s:
            return 0.0
        for i in range(1, len(s)):
            if s[i] in "+-" and s[i - 1] not in "eE":
                return float(s[:i] + "e" + s[i:])
        return float(s)

    ner = int(mf2[1][44:55])
    el, eh, lru = num(mf2[2][:11]), num(mf2[2][11:22]), int(mf2[2][22:33])
    return el, eh, lru, ner


def main() -> None:
    commit = subprocess.run(["git", "-C", str(TALYS), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    out = REPO / D.RESONANCE_TABLE
    with open(out, "w", newline="") as fh:
        fh.write(f"# D0: s-wave spacing for neutrons on the target (A), RIPL-3 values in TALYS structure/resonances (listed there by the compound nucleus A+1); resolved range: ENDF/B-VIII.1 MF2 MT151 first range "
                 f"(TALYS structure/resfiles/endfb8.1); TALYS commit {commit[:10]}; scripts/make_resonance_limits.py\n")
        w = csv.writer(fh)
        w.writerow(["Z", "A", "D0_eV", "dD0_eV", "range1_EL_eV", "range1_EH_eV", "range1_LRU", "NER"])
        for A, Z in isotopes():
            dv, dd = d0(A, Z)
            el, eh, lru, ner = endf_range(A, Z)
            w.writerow([Z, A, "" if dv is None else f"{dv:.6g}", "" if dd is None else f"{dd:.6g}",
                        "" if el is None else f"{el:.6g}", "" if eh is None else f"{eh:.6g}",
                        "" if lru is None else lru, "" if ner is None else ner])
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
