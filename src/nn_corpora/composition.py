"""Target composition of a corpus record (stage-4 D-8): the isotopes a natural or enriched sample contains and the
weights a model combines them with.

The record's ``composition`` block (written by ``integral_curate.composition``) holds atom fractions of the element
measured. For an observable linear in the target density (sigma_tot, sigma_R, dsigma/dOmega) the sample's value is
sum_i w_i O_i with w_i the atom fractions; an analysing power is sigma-weighted, sum_i w_i sigma_i Ay_i / sum_i w_i
sigma_i. This module gives the weights; the model side (rxmc composite target) is designed in
docs/RXMC_COMPOSITE_TARGET_DESIGN.md.

Nothing is renormalised silently (review B, 12-10):

- stated fractions summing above 1 (beyond the rounding tolerance ``SUM_TOL``) raise ``CompositionInvalid``;
- a partial listing (fractions summing below 1 - ``SUM_TOL``) raises ``CompositionIncomplete`` unless the caller asks
  for the remainder to be filled (``remainder="natural"``: the element's unlisted isotopes in their natural
  proportions), which is recorded in ``filled`` / ``filled_fraction`` and the note;
- isotopes below ``min_fraction`` (library default 0; the calibration setting is
  ``elm_integral.CALIBRATION_MIN_FRACTION``) are left out, the rest scaled up, and the amount left out is recorded in
  ``dropped`` / ``dropped_fraction``.
"""
from __future__ import annotations

from dataclasses import dataclass, field

#: stated fractions within this of 1 are rounding (e.g. 12791006: ten 4-digit fractions summing to 1.0015)
SUM_TOL = 0.002


@dataclass
class Weights:
    #: [(A, Z, weight)], weights summing to 1
    isotopes: list[tuple[int, int, float]]
    #: [(A, Z, fraction)] left out below the threshold
    dropped: list[tuple[int, int, float]] = field(default_factory=list)
    #: total atom fraction left out (of the complete composition)
    dropped_fraction: float = 0.0
    kind: str = ""
    note: str = ""
    #: [(A, Z, fraction)] added to complete a partial listing (remainder="natural")
    filled: list[tuple[int, int, float]] = field(default_factory=list)
    filled_fraction: float = 0.0


class CompositionUnknown(ValueError):
    """The record states no usable composition (kind "unknown", or no fractions)."""


class CompositionIncomplete(CompositionUnknown):
    """The stated fractions are a partial listing (sum below 1) and no remainder rule was asked for."""


class CompositionInvalid(ValueError):
    """The stated fractions sum above 1."""


def natural_abundances(Z: int) -> list[list]:
    """[[A, Z, atom fraction], ...] of the natural element (periodictable: CIAAW representative abundances, or
    elm_integral.NATURAL_ABUNDANCE_SUPPLEMENT). The one table of the corpora (integral_curate, rotor, weights)."""
    from periodictable import elements

    from . import elm_integral as D

    if Z in D.NATURAL_ABUNDANCE_SUPPLEMENT:
        return [[A, Z, f] for A, f in D.NATURAL_ABUNDANCE_SUPPLEMENT[Z][0]]
    el = elements[Z]
    iso = [[int(A), int(Z), float(el[A].abundance) / 100.0] for A in el.isotopes if el[A].abundance > 0]
    tot = sum(f for _, _, f in iso)
    return [[A, z, f / tot] for A, z, f in iso]


def natural_note(symbol: str, A: int = 0, abundance: float | None = None, coded_as_isotope: bool = False,
                 block: bool = False) -> str:
    """The one note of a record measured on a natural target (every writer: integral_curate, elm_light):
    kept as the natural element (``A`` 0) or treated as its dominant isotope ``A`` (``abundance``); whether EXFOR codes
    the sample as the isotope (SAMPLE text); whether the record's ``composition`` block lists the isotopes."""
    out = f"measured on a natural {symbol} target" + (" (EXFOR SAMPLE; coded as the isotope)" if coded_as_isotope else "")
    out += f"; treated as {symbol}-{A} ({abundance:.2%} abundant)" if A else "; kept as the natural element"
    return out + ("; the composition block gives the isotopes" if block else "")


def natural_source(Z: int | None = None) -> str:
    import periodictable

    from . import elm_integral as D

    if Z in D.NATURAL_ABUNDANCE_SUPPLEMENT:
        return D.NATURAL_ABUNDANCE_SUPPLEMENT[Z][1]
    return (f"IUPAC/CIAAW representative isotopic abundances as tabulated by periodictable {periodictable.__version__} "
            "(centre of the CIAAW range; Pb and Ar per periodictable's notes)")


def weights(payload: dict, min_fraction: float = 0.0, remainder: str = "error") -> Weights:
    """Isotope weights of a record's sample.

    ``min_fraction``: isotopes below it (as fractions of the complete composition) are left out and the rest scaled
    to sum to 1; the amount is in ``dropped_fraction``. ``remainder``: "error" (default) raises CompositionIncomplete
    for a partial listing; "natural" fills the unlisted remainder with the element's other isotopes in natural
    proportions and records it. A record without a composition block (the older corpora) is its target isotope with
    weight 1.
    """
    if remainder not in ("error", "natural"):
        raise ValueError(f"remainder must be 'error' or 'natural', not {remainder!r}")
    comp = payload.get("composition")
    acc = payload.get("EXFORAccessionNumber")
    if comp is None:
        from .serialize import parse_target_symbol

        A, Z = parse_target_symbol(payload["target"])
        return Weights([(A, Z, 1.0)], kind="isotopic", note="no composition block: the target isotope")
    iso = [(int(a), int(z), f) for a, z, f in comp.get("isotopes") or []]
    note = comp.get("note", "")
    if comp.get("kind") == "unknown" or not iso or any(f is None for _, _, f in iso):
        if comp.get("kind") == "isotopic" and len(iso) == 1:
            # an isotopic code with nothing stated but >= 90 % (decision 7): the isotope
            a, z, _ = iso[0]
            return Weights([(a, z, 1.0)], kind="isotopic", note=note)
        raise CompositionUnknown(f"{acc}: composition {comp.get('kind')!r}: {note}")
    iso = [(a, z, float(f)) for a, z, f in iso]
    total = sum(f for _, _, f in iso)
    if total <= 0:
        raise CompositionUnknown(f"{acc}: fractions sum to {total}")
    if total > 1 + SUM_TOL:
        raise CompositionInvalid(f"{acc}: stated fractions sum to {total:.4f} > 1 (a parse or EXFOR error)")
    filled: list[tuple[int, int, float]] = []
    if total < 1 - SUM_TOL:
        if remainder == "error":
            raise CompositionIncomplete(f"{acc}: stated fractions sum to {total:.4f}: a partial listing (pass "
                                        "remainder='natural' to fill it explicitly)")
        Z = iso[0][1]
        listed = {a for a, _, _ in iso}
        rest = [(a, z, f) for a, z, f in natural_abundances(Z) if a not in listed and f > 0]
        s = sum(f for *_, f in rest)
        if s <= 0:
            raise CompositionIncomplete(f"{acc}: fractions sum to {total:.4f} and the element has no other "
                                        "natural isotope to fill the remainder")
        filled = [(a, z, (1 - total) * f / s) for a, z, f in rest]
        iso = iso + filled
        note = (note + "; " if note else "") + (f"stated fractions sum to {total:.4f}: the remainder "
                                                f"{1 - total:.4f} filled with the unlisted isotopes in natural "
                                                "proportions")
    elif abs(total - 1) > 1e-9:
        note = (note + "; " if note else "") + f"stated fractions sum to {total:.4f} (rounding): scaled to 1"
    tot = sum(f for *_, f in iso)
    keep = [(a, z, f / tot) for a, z, f in iso if f / tot >= min_fraction]
    drop = [(a, z, f / tot) for a, z, f in iso if f / tot < min_fraction]
    if not keep:
        raise CompositionUnknown(f"{acc}: every isotope below {min_fraction}")
    kept = sum(f for *_, f in keep)
    if drop:
        note = (note + "; " if note else "") + (f"{sum(f for *_, f in drop):.4f} below min_fraction {min_fraction:g} "
                                                "left out, the rest scaled to 1")
    return Weights([(a, z, f / kept) for a, z, f in keep], drop, float(sum(f for *_, f in drop)),
                   comp.get("kind", ""), note, filled, float(sum(f for *_, f in filled)))
