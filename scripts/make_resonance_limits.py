#!/usr/bin/env python3
"""Write external/resonance_limits.csv: per isotope of the ELM / ELM-light / hold-out targets, the s-wave level
spacing D0 (RIPL-3 resonances0.dat, Ignatyuk 2009, from Kyle's Nook repository data/ripl3/resonances at a pinned
commit; Kyle 12-10, replacing the TALYS structure/resonances copy) and the top of the first evaluated resonance range
with its type (ENDF/B-VIII.1 MF2 MT151, as shipped with TALYS, structure/resfiles/endfb8.1).

    NN_RIPL3_DIR=~/nook/data/ripl3/resonances NN_TALYS_DIR=/path/to/talys uv run python scripts/make_resonance_limits.py

Numbers only (no evaluated files are copied); the Nook and TALYS commits and the RIPL-3 file md5 are in the header. Read
by nn_corpora.averaging (D0 normalises the level spacing D(E) of the averaging width I(E) = max(0.05E, 5D);
decisions.RESONANCE_TABLE). The energy windows themselves are spec/windows.csv (nn_corpora.windows).
"""
from __future__ import annotations

import csv
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from nn_corpora import decisions as D  # noqa: E402
from nn_corpora import spec  # noqa: E402

TALYS = Path(os.environ.get("NN_TALYS_DIR", REPO / "external" / "talys"))
#: RIPL-3 average resonance parameters (resonances0.dat, resonances1.dat, resonances.readme), from
#: https://github.com/beykyle/nook at NOOK_COMMIT, cloned outside this repository (Kyle 12-10)
RIPL3 = Path(os.environ.get("NN_RIPL3_DIR", Path.home() / "nook" / "data" / "ripl3" / "resonances"))
NOOK_COMMIT = "7a911c52ab9028cedd9b7980002831a7df67eeff"


def ripl3_table(name: str = "resonances0.dat") -> dict[tuple[int, int], dict]:
    """{(A, Z): {"D_eV", "dD_eV", "S", "dS"}} from RIPL-3 resonances0.dat (s wave; D0, S0) or resonances1.dat (p wave;
    D1, S1). A is the TARGET mass number (readme: 'mass number of the target nucleus'); D in keV in the file."""
    out = {}
    for line in (RIPL3 / name).read_text(errors="replace").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        try:
            Z, A, D, dD = int(f[0]), int(f[2]), float(f[5]), float(f[6])
        except (ValueError, IndexError):
            continue
        S = dS = None
        try:
            S, dS = float(f[7]), float(f[8])
        except (ValueError, IndexError):
            pass
        out[(A, Z)] = {"D_eV": D * 1e3, "dD_eV": dD * 1e3, "S": S, "dS": dS}
    return out


def d0_ripl3(A: int, Z: int):
    """D0 and dD0 (eV) for neutrons on target (A, Z) from RIPL-3 resonances0.dat."""
    r = ripl3_table().get((A, Z))
    return (None, None) if r is None else (r["D_eV"], r["dD_eV"])


def isotopes() -> list[tuple[int, int]]:
    """Every isotope a curated sigma_tot target can mean: the targets, and every naturally abundant isotope of
    their elements (natural samples)."""
    from nn_corpora.composition import natural_abundances

    out = set(spec.ELM_CANDIDATE_TARGETS) | set(spec.ELM_LIGHT_TARGETS) | set(D.HOLDOUT_TARGETS)
    for Z in {z for _, z in out}:
        out |= {(a, z) for a, z, _ in natural_abundances(Z)}
    return sorted(out, key=lambda t: (t[1], t[0]))


def d0_talys(A: int, Z: int):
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
    import hashlib

    commit = subprocess.run(["git", "-C", str(TALYS), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    nook = subprocess.run(["git", "-C", str(RIPL3), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    if nook != NOOK_COMMIT:
        raise SystemExit(f"{RIPL3}: Nook checkout at {nook or '?'}, expected the pinned {NOOK_COMMIT}")
    md5 = hashlib.md5((RIPL3 / "resonances0.dat").read_bytes()).hexdigest()
    out = REPO / D.RESONANCE_TABLE
    diffs = []
    with open(out, "w", newline="") as fh:
        fh.write(f"# D0: s-wave spacing for neutrons on the target (A, Z), RIPL-3 resonances0.dat (Ignatyuk 2009; "
                 f"https://github.com/beykyle/nook commit {NOOK_COMMIT[:10]}, data/ripl3/resonances, md5 {md5}); "
                 f"D0_talys_eV: the TALYS structure/resonances value replaced (Kyle 12-10), for comparison only; "
                 f"resolved range: ENDF/B-VIII.1 MF2 MT151 first range (TALYS structure/resfiles/endfb8.1); TALYS "
                 f"commit {commit[:10]}; scripts/make_resonance_limits.py\n")
        w = csv.writer(fh)
        w.writerow(["Z", "A", "D0_eV", "dD0_eV", "D0_talys_eV", "range1_EL_eV", "range1_EH_eV", "range1_LRU", "NER"])
        for A, Z in isotopes():
            dv, dd = d0_ripl3(A, Z)
            tv, _ = d0_talys(A, Z)
            if (dv is None) != (tv is None) or (dv and tv and abs(dv / tv - 1) > 1e-3):
                diffs.append(f"{A}-{Z}: RIPL-3 {dv} eV, TALYS {tv} eV")
            el, eh, lru, ner = endf_range(A, Z)
            w.writerow([Z, A, "" if dv is None else f"{dv:.6g}", "" if dd is None else f"{dd:.6g}",
                        "" if tv is None else f"{tv:.6g}", "" if el is None else f"{el:.6g}", "" if eh is None else f"{eh:.6g}",
                        "" if lru is None else lru, "" if ner is None else ner])
    print(f"wrote {out}")
    print("D0 differences RIPL-3 (Nook) vs TALYS copy:", *diffs, sep="\n  ")


if __name__ == "__main__":
    main()
