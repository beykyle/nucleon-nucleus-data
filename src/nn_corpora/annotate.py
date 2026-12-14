"""The ``curation`` block of every ELM-family record (Kyle 12-10, design: nnd curates and annotates; calibrations split).

nnd does not assign a train / hold-out role. Each record of ``spec.ELM_CORPORA`` (elm, elm_light, elm_test) carries
what a calibration needs to make any split itself (docs/RECORD_SCHEMA.md):

``curation.status``
    ``"use"``, ``"check"`` or ``"excluded"``, with precedence excluded > check > use; ``curation.reasons`` lists why
    a record is excluded or in the check group (empty when used). It is set from the curation's selection
    (``selection.default_use``, True / False: angle-integrated sectors, the elm_light lab-frame exclusions and the
    window exclusions; ``selection.check_reasons``: the window check bands, ``elm_evaluation.window_status`` and
    ``integral_curate.apply_selection``); records without one are used. Schema v2: the written ``selection`` block
    keeps only what ``curation`` does not hold (``SELECTION_KEPT``): a used record's energy range
    (``default_use_e_range_MeV``) and remarks (``reasons``), the integral check-band range (``check_e_range_MeV``),
    and the evaluation-set memberships; a record whose curation is already set keeps it.
``curation.core``, ``curation.core_reason``
    ``decisions.CORE`` (criteria ``decisions.CORE_CRITERIA``): accurate, precise and/or uniquely covering.
``curation.group``
    the split unit: the whole EXFOR entry (Kyle 12-10; review G). The normalisation group stays its own field
    (``norm_group``), which can be finer (13569 per target, 13766 per run).
``curation.stratum``
    ``sector`` (the source sector: ``*_direct`` copies share it), ``a_tier`` (``A_TIERS`` / ``Z_TIERS``),
    ``energy_bands`` covered (``E_BANDS``, with the point count in each) and ``energy_band_majority``.
``curation.flags``
    review flags a calibration may act on (``value_frame_unresolved``; the selection flags of integral records).

Records of elm_test also carry ``out_of_domain`` (a key of ``decisions.OUT_OF_DOMAIN``) and its reason. The tiers
and bands are the stage-4 split's (the B2 split tool ports them); the 12C tier is its own, and the Ni-Sr / Zr-Sn
overlap at A = 90-99 is resolved by Z (Z >= 40 is Zr-Sn).
"""
from __future__ import annotations

import numpy as np

#: (name, A_min, A_max); 12C its own tier; Ni-Sr ends where Zr-Sn begins by Z (Z >= 40 is Zr-Sn)
A_TIERS = (("12C", 12, 12), ("light", 1, 39), ("Ca", 40, 50), ("Ni-Sr", 51, 99), ("Zr-Sn", 90, 130),
           ("heavy", 131, 260))
#: natural element (A = 0): tier by Z
Z_TIERS = (("12C", 6, 6), ("light", 1, 19), ("Ca", 20, 20), ("Ni-Sr", 21, 39), ("Zr-Sn", 40, 50), ("heavy", 51, 120))
#: lab energy bands (MeV); for inverse kinematics the equal-velocity proton energy (the record's x)
E_BANDS = ((0.0, 10.0), (10.0, 30.0), (30.0, 80.0), (80.0, 1e9))
VERSION = 2  # review G: group = entry; never core in elm_test
STATUSES = ("use", "check", "excluded")
#: selection keys written (schema v2); default_use, flags, check_reasons and an excluded record's reasons are in
#: ``curation``
SELECTION_KEPT = ("default_use_e_range_MeV", "check_e_range_MeV", "evaluation_sets")


def a_tier(A: int, Z: int) -> str:
    if A == 0:
        return next(n for n, lo, hi in Z_TIERS if lo <= Z <= hi)
    if A == 12 and Z == 6:
        return "12C"
    for n, lo, hi in A_TIERS[1:]:
        if lo <= A <= hi and not (n == "Ni-Sr" and Z >= 40):
            return n
    return "heavy"


def e_band(e: float) -> str:
    for lo, hi in E_BANDS:
        if lo <= e < hi:
            return f"{lo:g}-{hi:g}" if hi < 1e9 else f">{lo:g}"
    return "?"


def energies(p: dict) -> np.ndarray:
    """One energy per point: the incident energy of an angular record, x of an energy distribution."""
    if p.get("energy") is not None:
        return np.full(len(p["data"]["x"]), float(p["energy"]))
    return np.asarray(p["data"]["x"], float)


def group_of(p: dict) -> str:
    """The split unit: the record's whole EXFOR entry (Kyle 12-10)."""
    return str(p["EXFORAccessionNumber"])[:5]


def block(p: dict, sector: str, target: tuple[int, int], corpus: str | None = None) -> dict:
    from . import decisions as D

    sel, prev = p.get("selection"), p.get("curation")
    extra = D.extra_flags(p["EXFORAccessionNumber"], target, corpus)  # Kyle 12-11: rotor_R42, Dicello
    if sel and ("default_use" in sel or "check_reasons" in sel):  # fresh from the curation or the evaluation
        use, reasons, sel_flags = sel.get("default_use", True), sel.get("reasons") or [], list(sel.get("flags") or [])
        checks = list(sel.get("check_reasons") or [])
    elif prev:  # written already (schema v2 keeps the selection's status and flags only here)
        use, reasons = prev["status"] != "excluded", prev["reasons"]
        checks = list(prev["reasons"]) if prev["status"] == "check" else []
        sel_flags = [f for f in prev["flags"] if not f.startswith("value_frame_unresolved: ") and f not in extra]
    else:
        use, reasons, sel_flags, checks = True, [], [], []
    if use not in (True, False):
        raise ValueError(f"{p['EXFORAccessionNumber']}: selection.default_use {use!r} (only True / False exist)")
    status = "excluded" if not use else "check" if checks else "use"
    counts: dict[str, int] = {}
    for e in energies(p):
        b = e_band(e)
        counts[b] = counts.get(b, 0) + 1
    order = [e_band(lo) for lo, _ in E_BANDS]
    bands = {b: counts[b] for b in order if b in counts}
    core = None if corpus == D.TEST_CORPUS else D.core_reason(p["EXFORAccessionNumber"])  # never core in elm_test
    flags = []
    if p.get("value_frame_unresolved"):
        flags.append(f"value_frame_unresolved: {p['value_frame_unresolved']}")
    flags += sel_flags + extra
    return {
        "version": VERSION,
        "status": status,
        "reasons": {"use": [], "check": checks, "excluded": list(reasons or ["not stated"])}[status],
        "core": core is not None, "core_reason": core,
        "group": group_of(p),
        "stratum": {"sector": sector.removesuffix("_direct"), "a_tier": a_tier(*target),
                    "energy_bands": bands, "energy_band_majority": max(bands, key=bands.get) if bands else None},
        "flags": flags,
    }


def apply(records, corpus: str, sector: str) -> None:
    """Set ``payload["curation"]`` on each serialize.Record of an ELM-family corpus (in place; idempotent)."""
    from . import spec

    if corpus not in spec.ELM_CORPORA:  # a corpus derived from ELM records (sm3) does not carry their block
        for r in records:
            r.payload.pop("curation", None)
        return
    for r in records:
        r.payload["curation"] = block(r.payload, sector, tuple(r.target), corpus)
        slim_selection(r.payload)


def slim_selection(p: dict) -> None:
    """Schema v2: the selection block without what ``curation`` holds (``SELECTION_KEPT``, and a used record's
    remarks); left out when nothing remains."""
    sel = p.get("selection")
    if sel is None:
        return
    out = {k: sel[k] for k in SELECTION_KEPT if sel.get(k)}
    if sel.get("default_use", p["curation"]["status"] == "use") is True and sel.get("reasons"):
        out["reasons"] = list(sel["reasons"])
    if out:
        p["selection"] = out
    else:
        del p["selection"]


def default_use(p: dict) -> bool:
    """Whether a record is used by default: ``curation.status == "use"`` (schema v2; a check record is not), else
    ``selection.default_use`` (v1 and records not yet annotated), else True."""
    if "curation" in p:
        return p["curation"]["status"] == "use"
    return (p.get("selection") or {}).get("default_use", True) is True


def excluded_reasons(p: dict) -> list[str]:
    """Why a record is not used by default, excluded or in the check group (``curation.reasons``; v1 and unannotated:
    ``selection.reasons``)."""
    if default_use(p):
        return []
    return list(p["curation"]["reasons"] if "curation" in p else (p.get("selection") or {}).get("reasons") or [])


def check_points(p: dict) -> np.ndarray:
    """Which points of an integral record lie in its check band (``selection.check_e_range_MeV``, lo <= x < hi):
    written, not for training, a check group with the records of status "check"."""
    x = np.asarray(p["data"]["x"], float)
    rng = (p.get("selection") or {}).get("check_e_range_MeV")
    if not rng:
        return np.zeros(x.size, bool)
    return (x >= rng[0]) & (x < rng[1])


def selection(p: dict) -> dict:
    """The record's full selection view, as schema v1 wrote it: default_use, reasons (why excluded, or a used record's
    remarks), flags (``curation.flags``), evaluation_sets and default_use_e_range_MeV where set."""
    sel = dict(p.get("selection") or {})
    if "curation" not in p:
        return sel
    use = default_use(p)
    out = {"default_use": use, "reasons": excluded_reasons(p) if not use else list(sel.get("reasons") or []),
           "flags": list(p["curation"]["flags"])}
    out.update({k: sel[k] for k in SELECTION_KEPT if k in sel})
    out.setdefault("evaluation_sets", {})
    return out
