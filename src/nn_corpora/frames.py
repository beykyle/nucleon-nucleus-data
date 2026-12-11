"""Frame of the values of a differential measurement (stage-4 lab-frame fix, Kyle 12-10).

EXFOR codes the frame of the values (``DATA`` lab, ``DATA-CM`` centre of mass) separately from the frame of the angles
(``ANG`` / ``ANG-CM``); exfor_tools records the value coding on each measurement (``y_frame``, ``y_label``: branch
value-frame of beykyle/exfor_tools). An absolute cross section in the laboratory frame becomes a CM cross section only
with the solid-angle Jacobian J = dOmega_lab / dOmega_cm (``munge.to_cm_degrees``); ratios to Rutherford and analysing
powers are frame invariant.

Rules (``value_frame``):

- ``VALUE_FRAME`` (per subentry, with its source: the entry text or the paper) overrides the coding; ``ANGLE_FRAME``
  overrides the coding of the angles (``munge.to_cm_degrees``);
- ratios to Rutherford (``dXS/dRuth``) and analysing powers are invariant;
- ``DATA-CM`` -> CM; ``DATA`` with lab angles -> LAB (J applied);
- ``DATA`` with CM angles (``ANG-CM``) is an inconsistent coding: the values are taken as CM
  (``AMBIGUOUS_DATA_WITH_CM_ANGLES``), i.e. a compiler's omission of "-CM" is assumed, unless ``VALUE_FRAME`` says
  otherwise; such records carry a provenance note. ``DATA-CM`` with lab angles follows the coding (CM values, angles
  converted).
"""
from __future__ import annotations

#: paper / entry-text check of the inconsistent codings (12-10): one row per subentry, value_frame and angle_frame
#: CM | LAB | unresolved, confidence, verbatim evidence and source (docs/labframe/frame_verdicts.tsv)
VERDICTS = "docs/labframe/frame_verdicts.tsv"


def _verdicts() -> dict[str, dict]:
    import csv

    from .spec import REPO_ROOT

    with open(REPO_ROOT / VERDICTS, newline="") as f:
        return {r["subentry"]: r for r in csv.DictReader(f, delimiter="\t")}


#: subentry -> (frame of the values "LAB" | "CM", source): every resolved verdict of the check (none came out LAB)
VALUE_FRAME: dict[str, tuple[str, str]] = {
    sub: (r["value_frame"], f"{r['source']} ({r['confidence']} confidence; {VERDICTS})")
    for sub, r in _verdicts().items() if r["value_frame"] in ("CM", "LAB")}

#: subentry -> (frame of the angles, source) where the check found the angle coding wrong with high confidence:
#: Clark O0287012 / 016 (p + 208Pb 24.1 / 45 MeV) are coded lab ANG, but every tabulated angle is the CM image of the
#: paper's 2.5-deg lab grid (15-167.5 deg lab, PRC 10, 307) within 0.04 deg. Not applied (low confidence, papers not
#: obtained): 11286004, 20265003, 11465007 coded COS-CM whose angles look lab.
ANGLE_FRAME: dict[str, tuple[str, str]] = {
    s: ("CM", "the angles are the CM images of the paper's 2.5-deg lab grid (PRC 10, 307: 'in 2.5 deg steps between "
              "15 and 167.5 deg (lab)'); EXFOR codes them lab ANG") for s in ("O0287012", "O0287016")}
#: review F item 2: the other Clark-collection sets O0287011 / 013 / 014 / 015 / 017 (21-47.3 MeV) are coded the same
#: way; their angles invert (relativistic CM -> lab) onto the 2.5-deg lab grid within 0.063 deg at every point but one
#: (O0287011 63.92 deg CM, lab 63.67: off-grid in both frames). Value frame CM as for 012 / 016 (frame_verdicts.tsv)
CLARK_ALL = ("O0287011", "O0287012", "O0287013", "O0287014", "O0287015", "O0287016", "O0287017")
ANGLE_FRAME.update({s: ANGLE_FRAME["O0287012"] for s in CLARK_ALL})

#: frame assumed for values coded DATA (lab) whose angles are coded CM, where VALUE_FRAME has no verdict
AMBIGUOUS_DATA_WITH_CM_ANGLES = "CM"

INVARIANT_QUANTITIES = ("dXS/dRuth", "Ay")


def unresolved_reason(subentry: str, why: str) -> str:
    """The ``value_frame_unresolved`` flag of a record whose value frame neither EXFOR nor the paper / entry-text check
    resolves (review F: kept as CM, flagged, a calibration may test its sensitivity)."""
    v = _verdicts().get(str(subentry)[:8])
    base = f"value frame unresolved, taken as {AMBIGUOUS_DATA_WITH_CM_ANGLES}: {why}"
    if v is None:
        return base + " (no paper / entry-text verdict)"
    return base + f"; check ({VERDICTS}): {v['confidence']} confidence, {v['evidence']} [{v['source']}]"


def value_frame(measurement) -> tuple[str, str]:
    """("LAB" | "CM" | "invariant", why) for the values of ``measurement`` as they stand now.

    A measurement already put in the CM frame by ``munge.to_cm_degrees`` has ``y_frame == "CM"`` and is returned as
    CM. Raises if the value frame is not known (a measurement not parsed by exfor_tools' value-frame branch).
    """
    if measurement.quantity in INVARIANT_QUANTITIES:
        return "invariant", f"{measurement.quantity} is frame invariant"
    coded = getattr(measurement, "y_frame", None)
    if coded == "CM" and getattr(measurement, "y_label", None) is None:
        return "CM", "already in the CM frame"
    sub = str(measurement.subentry)[:8]
    if sub in VALUE_FRAME:
        frame, source = VALUE_FRAME[sub]
        return frame, f"values in the {frame} frame per {source} (EXFOR codes {getattr(measurement, 'y_label', '?')})"
    if coded is None:
        raise ValueError(f"{measurement.subentry}: frame of the values unknown (no y_frame on the measurement)")
    if coded == "CM":
        return "CM", f"EXFOR {measurement.y_label}"
    if coded != "LAB":
        raise ValueError(f"{measurement.subentry}: unexpected value frame {coded!r}")
    if measurement.x_units == "CM-degrees":
        return AMBIGUOUS_DATA_WITH_CM_ANGLES, (
            f"EXFOR codes the values {measurement.y_label} (lab) but the angles CM: taken as "
            f"{AMBIGUOUS_DATA_WITH_CM_ANGLES} (inconsistent coding; frames.AMBIGUOUS_DATA_WITH_CM_ANGLES)")
    return "LAB", f"EXFOR {measurement.y_label} with lab angles"
