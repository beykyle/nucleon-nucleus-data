"""Target composition of a corpus record (stage-4 D-8): the isotopes a natural or enriched sample contains and the
weights a model combines them with.

The record's ``composition`` block (written by ``integral_curate.composition``) holds atom fractions of the element
measured. For an observable linear in the target density (sigma_tot, sigma_R, dsigma/dOmega) the sample's value is
sum_i w_i O_i with w_i the atom fractions; an analysing power is sigma-weighted, sum_i w_i sigma_i Ay_i / sum_i w_i
sigma_i. This module gives the weights, optionally without minor isotopes (the rest renormalised, and said so); the
model side (rxmc composite target) is designed in docs/RXMC_COMPOSITE_TARGET_DESIGN.md.
"""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Weights:
    #: [(A, Z, weight)], weights summing to 1
    isotopes: list[tuple[int, int, float]]
    #: [(A, Z, fraction)] left out below the threshold
    dropped: list[tuple[int, int, float]] = field(default_factory=list)
    #: total atom fraction left out (before renormalisation)
    dropped_fraction: float = 0.0
    kind: str = ""
    note: str = ""


class CompositionUnknown(ValueError):
    """The record states no usable composition (kind "unknown", or no fractions)."""


def weights(payload: dict, min_fraction: float = 0.0) -> Weights:
    """Isotope weights of a record's sample: its composition block's atom fractions, isotopes below
    ``min_fraction`` left out and the rest renormalised to 1. Raises CompositionUnknown if there are no fractions.

    A record without a composition block (the older corpora) is its target isotope with weight 1.
    """
    comp = payload.get("composition")
    if comp is None:
        from .serialize import parse_target_symbol

        A, Z = parse_target_symbol(payload["target"])
        return Weights([(A, Z, 1.0)], kind="isotopic", note="no composition block: the target isotope")
    iso = [(int(a), int(z), f) for a, z, f in comp.get("isotopes") or []]
    if comp.get("kind") == "unknown" or not iso or any(f is None for _, _, f in iso):
        if comp.get("kind") == "isotopic" and len(iso) == 1:
            # an isotopic code with nothing stated but >= 90 % natural abundance: the isotope (decision 7)
            a, z, _ = iso[0]
            return Weights([(a, z, 1.0)], kind="isotopic", note=comp.get("note", ""))
        raise CompositionUnknown(f"{payload.get('EXFORAccessionNumber')}: composition {comp.get('kind')!r}: "
                                 f"{comp.get('note', '')}")
    total = sum(f for _, _, f in iso)
    if total <= 0:
        raise CompositionUnknown(f"{payload.get('EXFORAccessionNumber')}: fractions sum to {total}")
    keep = [(a, z, f) for a, z, f in iso if f / total >= min_fraction]
    drop = [(a, z, f) for a, z, f in iso if f / total < min_fraction]
    kept = sum(f for _, _, f in keep)
    if not keep:
        raise CompositionUnknown(f"{payload.get('EXFORAccessionNumber')}: every isotope below {min_fraction}")
    note = comp.get("note", "")
    if total < 0.999:
        note = (note + "; " if note else "") + f"stated fractions sum to {total:.4f}: renormalised to 1"
    return Weights([(a, z, f / kept) for a, z, f in keep], drop, float(sum(f for _, _, f in drop) / total),
                   comp.get("kind", ""), note)
