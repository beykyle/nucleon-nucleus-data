"""The domain rule for "deformed" (Kyle 12-11): a target is out of the spherical-model domain if it is a ROTOR,
R4/2 = E(4+_1) / E(2+_1) >= elm_integral.ROTOR_R42_MIN (2.9, "about 3": the rigid-rotor limit is 10/3, a vibrator 2),
from an evaluated level table, not from memory and not from a B(E2)-derived beta2. The table is external/rotor_table.csv
(RIPL-3 discrete levels, ENSDF 2021 cut, via Kyle's Nook repository; scripts/make_rotor_table.py).

A natural target is a rotor if its rotor isotopes make up at least elm_integral.NATURAL_ROTOR_MIN_FRACTION of the
atoms (the corpora's abundances, natural_abundances below). Odd-A isotopes have no R4/2 and count as non-rotors there
(natural Sm: 152Sm + 154Sm = 49.5 % of the atoms; 147Sm / 149Sm not counted)."""
from __future__ import annotations

import csv
from functools import lru_cache
from pathlib import Path

from . import spec

TABLE = "external/rotor_table.csv"


@lru_cache(maxsize=1)
def table() -> dict[tuple[int, int], dict]:
    """{(A, Z): {"E2_MeV", "E4_MeV", "R42" (None for odd-A), "flag", "note"}}."""
    path = Path(spec.REPO_ROOT) / TABLE
    rows = [ln for ln in path.read_text().splitlines() if not ln.startswith("#")]
    out = {}
    for r in csv.DictReader(rows):
        out[(int(r["A"]), int(r["Z"]))] = {
            "E2_MeV": float(r["E2_MeV"]) if r["E2_MeV"] else None,
            "E4_MeV": float(r["E4_MeV"]) if r["E4_MeV"] else None,
            "R42": float(r["R42"]) if r["R42"] else None, "flag": r["flag"], "note": r["note"]}
    return out


def source() -> str:
    return (Path(spec.REPO_ROOT) / TABLE).read_text().splitlines()[0].lstrip("# ")


def r42(target: tuple[int, int]) -> float | None:
    row = table().get(tuple(target))
    return row["R42"] if row else None


def is_rotor(target: tuple[int, int]) -> bool:
    """True iff an isotope's R4/2 >= ROTOR_R42_MIN, or a natural element's rotor isotopes reach
    NATURAL_ROTOR_MIN_FRACTION of its atoms. KeyError if an even-even isotope is missing from the table."""
    from . import elm_integral as D

    A, Z = tuple(target)
    if A == 0:
        return rotor_fraction(Z) >= D.NATURAL_ROTOR_MIN_FRACTION
    if A % 2 or Z % 2:
        return False
    v = table()[(A, Z)]["R42"]
    return v is not None and v >= D.ROTOR_R42_MIN


def natural_abundances(Z: int) -> list[list]:
    """[[A, Z, atom fraction], ...]: the same as integral_curate.natural_abundances (CIAAW via periodictable, or
    elm_integral.NATURAL_ABUNDANCE_SUPPLEMENT), repeated here because elm_integral uses this module at import time
    (a test checks the two agree)."""
    from periodictable import elements

    from . import elm_integral as D

    if Z in D.NATURAL_ABUNDANCE_SUPPLEMENT:
        return [[A, Z, f] for A, f in D.NATURAL_ABUNDANCE_SUPPLEMENT[Z][0]]
    el = elements[Z]
    iso = [[int(A), int(Z), float(el[A].abundance) / 100.0] for A in el.isotopes if el[A].abundance > 0]
    tot = sum(f for _, _, f in iso)
    return [[A, z, f / tot] for A, z, f in iso]


def rotor_fraction(Z: int) -> float:
    """Atom fraction of a natural element in rotor isotopes."""
    return float(sum(f for A, z, f in natural_abundances(Z) if is_rotor((A, z))))


def weighted_r42(Z: int) -> tuple[float, float]:
    """(abundance-weighted mean R4/2 over the even-even isotopes, their atom fraction) of a natural element."""
    ee = [(f, r42((A, z))) for A, z, f in natural_abundances(Z) if not (A % 2 or z % 2)]
    ee = [(f, r) for f, r in ee if r is not None]
    w = sum(f for f, _ in ee)
    return (sum(f * r for f, r in ee) / w if w else float("nan")), w


def reason(target: tuple[int, int]) -> str:
    """One line: why a target is (or is not) a rotor, with the numbers."""
    from . import elm_integral as D

    A, Z = tuple(target)
    if A == 0:
        m, w = weighted_r42(Z)
        return (f"natural Z = {Z}: rotor fraction {rotor_fraction(Z):.1%} (threshold "
                f"{D.NATURAL_ROTOR_MIN_FRACTION:.0%}), abundance-weighted R4/2 {m:.2f} over {w:.1%} even-even atoms "
                f"(external/rotor_table.csv)")
    row = table().get((A, Z))
    if row is None or row["R42"] is None:
        return f"({A}, {Z}): odd-A / odd-odd, no R4/2"
    return (f"({A}, {Z}): E(2+) {row['E2_MeV']:.4g}, E(4+) {row['E4_MeV']:.4g} MeV, R4/2 {row['R42']:.3f} "
            f"({'rotor' if is_rotor((A, Z)) else 'not a rotor'}, threshold {D.ROTOR_R42_MIN:g}; RIPL-3)")
