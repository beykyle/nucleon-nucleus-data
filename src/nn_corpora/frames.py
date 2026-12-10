"""Frame of the values of a differential measurement (stage-4 lab-frame fix, Kyle 12-10).

EXFOR codes the frame of the values (``DATA`` lab, ``DATA-CM`` centre of mass) separately from the frame of the angles
(``ANG`` / ``ANG-CM``); exfor_tools records the value coding on each measurement (``y_frame``, ``y_label``: branch
value-frame of beykyle/exfor_tools). An absolute cross section in the laboratory frame becomes a CM cross section only
with the solid-angle Jacobian J = dOmega_lab / dOmega_cm (``munge.to_cm_degrees``); ratios to Rutherford and analysing
powers are frame invariant.

Rules (``value_frame``):

- ``VALUE_FRAME`` (per subentry, with its source: the entry text or the paper) overrides the coding;
- ratios to Rutherford (``dXS/dRuth``) and analysing powers are invariant;
- ``DATA-CM`` -> CM; ``DATA`` with lab angles -> LAB (J applied);
- ``DATA`` with CM angles (``ANG-CM``) is an inconsistent coding: the values are taken as CM
  (``AMBIGUOUS_DATA_WITH_CM_ANGLES``), i.e. a compiler's omission of "-CM" is assumed, unless ``VALUE_FRAME`` says
  otherwise; such records carry a provenance note. ``DATA-CM`` with lab angles follows the coding (CM values, angles
  converted).
"""
from __future__ import annotations

#: subentry -> (frame of the values "LAB" | "CM", source). Filled from the paper check of the inconsistent codings
#: (docs/S4_LABFRAME_REPORT.md).
VALUE_FRAME: dict[str, tuple[str, str]] = {}

#: frame assumed for values coded DATA (lab) whose angles are coded CM, where VALUE_FRAME has no verdict
AMBIGUOUS_DATA_WITH_CM_ANGLES = "CM"

INVARIANT_QUANTITIES = ("dXS/dRuth", "Ay")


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
