"""Window bands: where a record says it lies in the band between a system's clear-structure edge and its outer window
edge (the ``*_check`` columns of ``spec/windows.csv``). A record in a band keeps status ``use``; the calibration run
decides whether the band is training, check or hold-out. Status is only ``use`` or ``excluded``.

The field names are the curation's (``nn_corpora.windows``):

- an angular record: ``curation.window_band`` = ``{"window": "ang", "range_MeV": [lo, hi], "reason", "evidence"}``;
- an integral record: ``selection.band_e_range_MeV`` = ``[lo, hi]`` (its points inside).
"""
from __future__ import annotations

from ..windows import ANGULAR_BAND, INTEGRAL_BAND

#: curation status values (nothing else is a status)
STATUSES = ("use", "excluded")
#: the record keys that hold a band mark (``curation`` / ``selection``), for a comparison of two builds
FIELDS = (("curation", ANGULAR_BAND), ("selection", INTEGRAL_BAND))


def status(rec: dict) -> str:
    """The record's curation status (``use`` when it has no curation block)."""
    return (rec.get("curation") or {}).get("status", "use")


def angular_band(rec: dict) -> dict | None:
    """The angular record's band mark, or None."""
    return (rec.get("curation") or {}).get(ANGULAR_BAND) or None


def ranges(rec: dict) -> list[tuple[float, float]]:
    """The band energy ranges of a record: the angular mark's ``range_MeV`` or the integral record's ranges."""
    band = angular_band(rec)
    rng = band.get("range_MeV") if band else (rec.get("selection") or {}).get(INTEGRAL_BAND)
    if not rng:
        return []
    if not isinstance(rng[0], (list, tuple)):
        rng = [rng]
    return [(float(lo), float(hi)) for lo, hi in rng]


def in_band(rec: dict) -> bool:
    """True if the record (angular) or some of its points (integral) lie in a window band."""
    return bool(angular_band(rec) or ranges(rec))


def reason(rec: dict) -> str:
    """The band's reason (angular marks carry one; integral records: the ranges)."""
    band = angular_band(rec)
    if band:
        return str(band.get("reason") or "")
    return "; ".join(f"{lo:g}-{hi:g} MeV" for lo, hi in ranges(rec))
