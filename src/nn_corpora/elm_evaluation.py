"""ELM calibration evaluation: the choices the ELM-family calibrations make on top of the author-error evaluation.

Applied to the ELM corpus only, after ``author_errors`` (``serialize.write_sector`` for corpus "elm"), so every
calibration reading ``data/elm`` uses exactly this data:

1. Excluded subentries and measurements (``EXCLUDED_SUBENTRIES``, ``EXCLUDED_RECORDS``): Fowler 208Pb(n,n),
   outliers in the isolated-resonance region, and Shane's natural-Ca sigma_tot labelled 40Ca.
2. A per-point relative error floor on cross sections (``REL_ERR_FLOOR``, 2 %): y_err = max(y_err, floor * |y|).
   Unrecognised systematic uncertainties of this size are typical; without a floor a few sets with sub-percent errors
   dominate any calibration that does not first learn a model error. Analysing powers (sector elastic_ay) are exempt:
   they cross zero, so a relative floor is meaningless there. The floor is an ErrorFloor step of the record's chain
   (``chain.pre_floor_errors`` gives the errors before it), so a derived corpus that must stay faithful to the
   published errors (sm3) can undo it (``revert``).
3. Neutron elastic where the target's sigma_tot is not used (Kyle 12-12, ``neutron_elastic_exclusion``): an angular
   record of neutron elastic scattering below its target's sigma_tot E_low (``integral_curate.e_low``, the one
   source), or inside one of its sigma_tot resonance bands (``decisions.EXCLUDED_BANDS_MEV``: 12C and natC
   2.08-4.5 MeV), gets curation status "excluded" with the reason; it stays in the corpus.
4. Point-level choices for single records, applied before the floor: points removed (``EXCLUDED_POINTS``) and an
   added per-point error allowance, in quadrature, over an angle range (``ADDED_ERRORS``), for a systematic the
   published errors do not carry (``chain.errors_before_added_error`` gives the errors before it). ``revert`` does not undo these (they are calibration choices about the data, not the floor).

Each change is a step of the record's chain (``nn_corpora.chain``: Drop, ErrorAdd, ErrorFloor), and every record this
evaluation sees gets ``MARK`` in its ``evaluations`` list (an evaluation that changes nothing leaves no step). It runs
once, in the evaluation stage (``serialize.evaluate``); a record already carrying ``MARK`` is returned unchanged. The audit
behind these choices: elm/calibrations/elm_lane/DATA_AUDIT.md (2026-10-14).
"""
from __future__ import annotations

import copy

import numpy as np

from . import spec
from .chain import Drop, ErrorAdd, ErrorFloor, apply_to_payload, chain_of, mark, payload_points, unmark

MARK = "elm-evaluation v1"
# Deformed targets are not excluded here: the rotor rule (Kyle 12-11, spec.elm_targets) replaced the beta2 cut that
# excluded 148Sm here from 2026-10-14 (R4/2 2.15, not a rotor: an ELM target)
_RES = ("in the isolated-resonance region and {r} the TALYS (KD03 + compound) elastic; removed. "
        "Resonance structure in sigma_tot exceeds 20 % (beyond statistics) up to ~3 MeV in 208Pb (13735002) and "
        "40Ca (10721002), which an energy-averaged optical model does not describe")
#: subentry -> reason: every measurement of the subentry removed from the ELM calibrations
EXCLUDED_SUBENTRIES: dict[str, str] = {
    "12217002": ("Fowler, PR 147, 870 (1966), 208Pb(n,n) 0.7-1.8 MeV: all in the isolated-resonance region, 1.33x the "
                 "TALYS (KD03 + compound) elastic (median over its energies, up to 2.7x); removed"),
    # 14269004 (Shane, natural Ca coded 40Ca) was removed here on 2026-10-14; since stage 4 (D-8) the integral
    # curation recodes it as natural Ca with its composition (integral_curate.composition), and it is kept
}
#: (subentry, energy MeV) -> reason: single measurements removed from the ELM calibrations
EXCLUDED_RECORDS: dict[tuple[str, float], str] = {
    **{("12217002", e): _RES.format(r=f"{q} x") for e, q in (
        (0.723, 2.18), (0.821, 2.74), (0.953, 1.61), (1.154, 1.54), (1.239, 1.76), (1.477, 1.75), (1.701, 1.77),
        (1.749, 1.69))},
    ("13508002", 2.35): _RES.format(r="0.64 x"),
}
_D0049008_TRIPLET = (
    "Carlson et al., NPA 249 (1975) 29 (EXFOR D0049008), 26Mg(p,n)26Al IAS (0.229 MeV) at 23 MeV: the IAS is one peak of "
    "a 5+ (g.s.) / 0+ (0.229) / 3+ (0.418) triplet spaced 229 and 189 keV, fitted at 50-200 keV resolution; EXFOR "
    "tabulates the three levels separately")
#: (subentry, energy MeV, ex_energy MeV or None) -> (CM angles deg, reason): points removed from one record
EXCLUDED_POINTS: dict[tuple, tuple[tuple[float, ...], str]] = {
    ("D0049008", 23.0, 0.229): ((18.28, 26.1), "the 3+ (0.418 MeV) was not fitted at these angles (EXFOR tabulates no "
                                                "3+ value there), so any 3+ yield is inside the IAS; unresolved "
                                                "5+ / 0+ / 3+ triplet, see the added-error note"),
}
# review G (12-10): Clark 208Pb(p,p) 21 MeV, the point EXFOR flags (FLAG 1: "Compiler believe that this angle must be
# 69.32, because angular step in this region is 2.5 degrees. But B. Clark suggested the absence of a misprint"): off the
# 2.5-deg lab grid in both frames and ~12 % (~5 sigma) above its neighbours
EXCLUDED_POINTS[("O0287011", 21.0, None)] = ((63.92,), (
    "EXFOR FLAG 1 on this point (compiler: the angle should be 69.32 deg; B. Clark: no misprint); off the paper's "
    "2.5-deg lab grid in both frames and ~12 % (~5 sigma) above its neighbours: removed"))
#: (subentry, energy MeV, ex_energy MeV or None) -> (theta_min, theta_max deg CM, fraction, reason): an allowance
#: fraction x |y| added in quadrature to y_err at theta_min <= theta <= theta_max
ADDED_ERRORS: dict[tuple, tuple[float, float, float, str]] = {
    ("D0049008", 23.0, 0.229): (0.0, 180.0, 0.30, (
        "unresolved-triplet allowance 30 % at every angle: where fitted, the 3+ is 21-116 % of the IAS (24-49 % at "
        "10-57 deg) and the 5+ 18-129 % (about equal to the IAS at 110-126 and 154 deg); the IAS is 0.32-0.68 of the triplet "
        "sum, least at back angles, so the partition is uncertain at the tens-of-per-cent level at all angles, "
        "most at back angles where the stated errors (5-14 %) are smallest. 30 % is the middle of the data check's "
        "25-35 %. " + _D0049008_TRIPLET)),
}
#: largest CM angle difference (deg) at which an EXCLUDED_POINTS angle is the record's point
POINT_ANGLE_TOL = 0.06
REL_ERR_FLOOR = 0.02
#: why the floor (the step's reason)
FLOOR_REASON = ("relative error floor for the ELM calibrations: unrecognised systematic uncertainties of about "
                "2 % are typical, and without a floor a few sets with sub-percent errors dominate any calibration "
                "that does not first learn a model error (analysing powers are exempt: they cross zero)")
#: sectors the relative error floor applies to (cross sections, not analysing powers)
FLOOR_SECTORS = {"elastic_diff_xs", "charge_exchange", "neutron_total", "proton_reaction", "proton_reaction_inverse"}


#: Kyle 12-12: why a neutron elastic record below its target's sigma_tot E_low is excluded ({e}: E_low, {src}: its source)
BELOW_E_LOW = ("excluded: neutron elastic below the target's sigma_tot E_low = {e:g} MeV ({src}). There "
               "the averaging interval I(E) = max(0.05E, 5D(E)) cannot average the resonance structure to X = 5 %; "
               "this region includes the resolved resonances, and TALYS's energy-averaged compound elastic does not "
               "hold there")
#: Kyle 12-12: why a neutron elastic record inside a sigma_tot resonance band is excluded ({lo}-{hi}: the band, {why}:
#: the band's own reason)
IN_RESONANCE_BAND = ("excluded: neutron elastic inside the target's sigma_tot resonance band {lo:g}-{hi:g} MeV, where "
                     "sigma_tot is left out as well ({why}); TALYS's energy-averaged compound elastic does not hold "
                     "there")


def neutron_elastic_exclusion(payload: dict, sector: str, target: tuple[int, int]) -> str | None:
    """Why a neutron elastic angular record (elastic_diff_xs and its _direct copy) lies where its target's sigma_tot
    is not used, or None: below the sigma_tot E_low (``integral_curate.e_low``), or inside a sigma_tot resonance band
    (``decisions.EXCLUDED_BANDS_MEV``, lo <= E < hi as for the sigma_tot points). A natural target uses the natural
    element's E_low and band, as its sigma_tot does."""
    if sector.removesuffix("_direct") != "elastic_diff_xs" or payload.get("projectile") != "neutron":
        return None
    from . import decisions
    from .integral_curate import e_low

    t = (0, target[1]) if payload.get("natural_target") else tuple(target)
    energy = float(payload["energy"])
    e, src = e_low(t)
    if energy < e:
        return BELOW_E_LOW.format(e=e, src=src)
    band = decisions.EXCLUDED_BANDS_MEV.get(t)
    if band is not None and band[0] <= energy < band[1]:
        return IN_RESONANCE_BAND.format(lo=band[0], hi=band[1], why=band[2])
    return None


def _exclude_neutron_elastic(payload: dict, sector: str, target: tuple[int, int]) -> None:
    """Curation status "excluded" (selection.default_use False) with the reason, added to any the record has."""
    why = neutron_elastic_exclusion(payload, sector, target)
    if why is None:
        return
    sel = payload.get("selection") or {}
    reasons = list(sel.get("reasons") or []) if sel.get("default_use") is False else []
    if why in reasons:
        return
    payload["selection"] = {**sel, "default_use": False, "reasons": reasons + [why], "flags": list(sel.get("flags") or [])}


def evaluate(payload: dict, sector: str, target: tuple[int, int]) -> dict | None:
    """The evaluated payload, or None if the record is excluded."""
    if excluded_record(payload):
        return None
    _exclude_neutron_elastic(payload, sector, target)
    if MARK in (payload.get("evaluations") or []):  # evaluated already: never twice
        return payload
    _exclude_points(payload)
    _add_errors(payload)
    if sector in FLOOR_SECTORS:
        data = payload["data"]
        y = np.asarray(data["y"], dtype=float)
        e = np.asarray(data["y_err"], dtype=float)
        raised = np.flatnonzero(e < REL_ERR_FLOOR * np.abs(y))
        if raised.size:
            apply_to_payload(payload, ErrorFloor(frac=REL_ERR_FLOOR, idx=raised.tolist(), before=e[raised].tolist(),
                                                 reason=FLOOR_REASON))
    mark(payload, MARK)
    return payload


def _point_key(payload: dict, table: dict):
    sub, energy, ex = str(payload.get("EXFORAccessionNumber", ""))[:8], payload.get("energy"), payload.get("ex_energy")
    for key in table:
        s, e, x = key
        if s == sub and energy is not None and abs(float(energy) - e) < 1e-3 and \
                ((x is None and ex is None) or (x is not None and ex is not None and abs(float(ex) - x) < 1e-3)):
            return key
    return None


def _exclude_points(payload: dict) -> None:
    key = _point_key(payload, EXCLUDED_POINTS)
    if key is None:
        return
    angles, why = EXCLUDED_POINTS[key]
    data = payload["data"]
    x = np.asarray(data["x"], dtype=float)
    drop = np.zeros(x.size, bool)
    for a in angles:
        hit = np.abs(x - a) <= POINT_ANGLE_TOL
        if not hit.any():
            raise ValueError(f"{key}: no point at {a} deg to remove (EXFOR changed?)")
        drop |= hit
    apply_to_payload(payload, Drop(removed=np.flatnonzero(drop).tolist(), kind="point", reason=why,
                                   stage="evaluate"))


def _add_errors(payload: dict) -> None:
    key = _point_key(payload, ADDED_ERRORS)
    if key is None:
        return
    lo, hi, frac, why = ADDED_ERRORS[key]
    data = payload["data"]
    x = np.asarray(data["x"], dtype=float)
    e = np.asarray(data["y_err"], dtype=float)
    on = (x >= lo) & (x <= hi)
    if not on.any():
        raise ValueError(f"{key}: no point in {lo}-{hi} deg for the added error (EXFOR changed?)")
    idx = np.flatnonzero(on)
    apply_to_payload(payload, ErrorAdd(idx=idx.tolist(), frac=frac, before=e[idx].tolist(), reason=why))


def excluded_rule(payload: dict) -> tuple[str, str, str] | None:
    """(register, key, reason) of the rule that removes a record from the ELM calibrations, or None."""
    sub, energy = str(payload.get("EXFORAccessionNumber", ""))[:8], payload.get("energy")
    if sub in EXCLUDED_SUBENTRIES:
        return "elm_evaluation.EXCLUDED_SUBENTRIES", sub, EXCLUDED_SUBENTRIES[sub]
    for (s, e), why in EXCLUDED_RECORDS.items():
        if s == sub and energy is not None and abs(float(energy) - e) < 1e-3:
            return "elm_evaluation.EXCLUDED_RECORDS", str((s, e)), why
    return None


def excluded_record(payload: dict) -> str | None:
    rule = excluded_rule(payload)
    return None if rule is None else rule[2]


def apply(records, corpus: str, sector: str):
    """Evaluate a sector's records (serialize.Record) of an ELM-family corpus; excluded records removed."""
    if corpus not in spec.ELM_CORPORA:
        return records
    from . import exclusions

    out = []
    for r in records:
        rule = excluded_rule(r.payload)
        p = evaluate(r.payload, sector, r.target)
        if p is not None:
            r.payload = p
            out.append(r)
        else:
            exclusions.exclude_payload(corpus, sector, r.payload, rule[2], stage="evaluate", register=rule[0],
                                       key=rule[1])
    return out


def revert(payload: dict) -> dict:
    """A copy of an ELM record with the error floor undone (the inverse of its ErrorFloor step, which leaves the chain;
    the evaluation's mark dropped), for derived corpora."""
    p = copy.deepcopy(payload)
    data = p["data"]
    chain = chain_of(p)
    floors = [i for i, s in enumerate(chain) if s.op == "error_floor"]
    if floors:
        (i,) = floors
        if i != len(chain) - 1:
            raise ValueError(f"{p.get('EXFORAccessionNumber')}: steps after the error floor; cannot revert it alone")
        data["y_err"] = chain[i].undo(payload_points(p)).y_err.tolist()
        p["chain"] = p["chain"][:i]
    unmark(p, MARK)
    return p
