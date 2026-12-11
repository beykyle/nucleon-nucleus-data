"""Homogenise units and frames, and apply the corpus-wide cleaning steps.

Conventions for every corpus in this repo:

===========================================  ==================  ==============
quantity                                     units               ``type`` in JSON
===========================================  ==================  ==============
neutron differential elastic / (p,n)         b/sr                ``ECS``
charged-projectile differential elastic      ratio to Rutherford ``ECS_Rutherford``
analyzing power                              dimensionless       ``APower``
neutron total / proton reaction              b                   ``CS``
===========================================  ==================  ==============

with energies in MeV and angles in CM degrees throughout.

Note that charged-projectile elastic data are stored as a *ratio* whether or not
EXFOR reports them that way; absolute cross sections are divided by the Rutherford
cross section of :mod:`nn_corpora.kinematics`. This deviates from the supplement,
which rescales the other way, into absolute mb/sr. Storing the ratio keeps the
low-angle Coulomb divergence out of the data, matches what the ELM corpus and
``rxmc`` work in, and is exactly invertible given the tabulated energy and target.

Every transformation is a step of the measurement's ``chain`` (``nn_corpora.chain``), and also records what it
did in the measurement's ``notes``, following the ELM notebooks' practice of keeping an auditable record of each edit.
"""

from __future__ import annotations

import numpy as np

from . import kinematics as kin
from .chain import Drop, Frame, Norm, Ratio, Scale, Window, apply_to_measurement

# Units exfor_tools may emit, mapped to the spelling used in this corpus.
DIFFERENTIAL_UNITS = {"barns/ster": "b/sr", "b/Sr": "b/sr", "b/sr": "b/sr"}
INTEGRAL_UNITS = {"barns": "b", "b": "b"}
DIMENSIONLESS_UNITS = {"no-dim": "no-dim", "unitless": "no-dim"}

CM_DEGREES = "CM-degrees"
LAB_DEGREES = "LAB-degrees"

# If a data set reports no correlated normalisation uncertainty, assign this. The ELM
# notebooks use the same 5%, and the KDUQ/CHUQ analyses likewise carry an
# unaccounted-for uncertainty term rather than trusting the tabulated errors alone.
DEFAULT_SYSTEMATIC_NORM_ERR = 0.05

# Below this CM angle the Rutherford cross section diverges fast enough that the
# ratio is dominated by the angular resolution rather than the measurement.
MIN_RATIO_ANGLE_DEG = 1.0

# The analyzing power is bounded by one, but a measured central value can sit just
# outside that bound through ordinary statistical fluctuation. Excursions within this
# tolerance are kept; anything beyond is a tabulation error.
AY_TOLERANCE = 1.1

# If this fraction of a data set's points lies beyond the tolerance, the data set is not
# an analyzing power at all -- typically a polarization cross section, or a column that
# has lost its normalisation -- and the whole measurement is dropped.
AY_MAX_UNPHYSICAL_FRACTION = 0.2


def note(measurement, text: str) -> None:
    """Record an edit on a measurement, for provenance."""
    if getattr(measurement, "notes", None) is None:
        measurement.notes = []
    measurement.notes.append(text)


def to_cm_degrees(measurement, target: tuple[int, int], projectile: tuple[int, int],
                  ejectile: tuple[int, int] | None = None, residual: tuple[int, int] | None = None,
                  Ex: float = 0.0) -> None:
    """Put a differential measurement in the CM frame: angles in CM degrees and, for absolute cross sections given in
    the laboratory frame (``frames.value_frame``), values and uncertainties multiplied by the solid-angle Jacobian
    J = dOmega_lab / dOmega_cm at the CM angle (lab-frame fix, Kyle 12-10). Ratios to Rutherford and analysing powers
    are frame invariant. Relativistic two-body kinematics (``kinematics.frame_transform``); elastic scattering unless
    ``ejectile`` / ``residual`` / ``Ex`` give another channel ((p,n) to the analog state). Runs before the ratio to
    Rutherford and before any compound-elastic subtraction; idempotent (sets ``y_frame = "CM"``)."""
    from . import frames

    if measurement.x_units not in (CM_DEGREES, LAB_DEGREES):
        raise ValueError(
            f"{measurement.subentry}: cannot interpret angle units {measurement.x_units!r}"
        )
    sub = str(measurement.subentry)[:8]
    if measurement.x_units == LAB_DEGREES and frames.ANGLE_FRAME.get(sub, ("",))[0] == "CM":
        measurement.x_units = CM_DEGREES
        apply_to_measurement(measurement, Frame(kind="relabel", reason=frames.ANGLE_FRAME[sub][1]))
        note(measurement, f"angles taken as CM although EXFOR codes them lab: {frames.ANGLE_FRAME[sub][1]}")
    frame, why = frames.value_frame(measurement)
    if getattr(measurement, "y_label", None) is not None and sub in frames.VALUE_FRAME and frame == "CM":
        note(measurement, f"frame of the values checked (12-10): {why}")
    lab_angles, lab_values = measurement.x_units == LAB_DEGREES, frame == "LAB"
    if not (lab_angles or lab_values):
        if "inconsistent" in why:
            note(measurement, why)
            # review F: kept as CM, flagged (no hold-out); the paper / entry-text verdict where there is one
            measurement.value_frame_unresolved = frames.unresolved_reason(sub, why)
        if frame == "CM":
            measurement.y_frame, measurement.y_label = "CM", None
        return
    if lab_values and not np.allclose(getattr(measurement, "systematic_offset_err", 0.0), 0.0):
        raise NotImplementedError(f"{measurement.subentry}: an absolute offset uncertainty in the lab frame is "
                                  "not a constant in the CM frame")
    step = Frame(E=float(measurement.Einc), target=list(target), projectile=list(projectile),
                 ejectile=None if ejectile is None else list(ejectile),
                 residual=None if residual is None else list(residual), Ex=float(Ex),
                 angles=lab_angles, values=lab_values, reason=why if lab_values else "")
    apply_to_measurement(measurement, step)
    channel = "" if ejectile is None else f", Ex = {float(Ex):g} MeV"
    if lab_angles:
        measurement.x_units = CM_DEGREES
        note(measurement, "converted scattering angles from the lab to the CM frame (relativistic two-body "
                          f"kinematics{channel})")
        if not np.all(np.diff(measurement.x) >= 0):
            raise ValueError(f"{measurement.subentry}: CM angles are not monotonic")
    if lab_values:
        J = step.jacobian(measurement.x)
        note(measurement, f"lab-frame cross sections and uncertainties multiplied by the solid-angle Jacobian "
                          f"dOmega_lab/dOmega_cm (relativistic two-body kinematics{channel}; J = {J.min():.4f} to "
                          f"{J.max():.4f}): {why}")
    if frame != "invariant":
        measurement.y_frame, measurement.y_label = "CM", None


def to_ratio_to_rutherford(
    measurement, target: tuple[int, int], projectile: tuple[int, int]
) -> None:
    """Convert an absolute charged-particle elastic cross section to a Rutherford ratio.

    A no-op for data EXFOR already reports as a ratio.
    """
    if measurement.quantity == "dXS/dRuth":
        return
    if measurement.quantity != "dXS/dA":
        raise ValueError(
            f"{measurement.subentry}: cannot form a Rutherford ratio from "
            f"{measurement.quantity!r}"
        )
    if projectile[1] == 0:
        raise ValueError(
            f"{measurement.subentry}: Rutherford ratio is undefined for a neutral projectile"
        )
    if measurement.x_units != CM_DEGREES:
        raise ValueError(
            f"{measurement.subentry}: convert to CM angles before forming the ratio"
        )

    keep = measurement.x >= MIN_RATIO_ANGLE_DEG
    if not np.all(keep):
        dropped = int((~keep).sum())
        apply_to_measurement(measurement, Drop(removed=np.flatnonzero(~keep).tolist(), stage="convert",
                                               rule=f"x < {MIN_RATIO_ANGLE_DEG:g} deg",
                                               reason="the Rutherford cross section diverges"))
        note(measurement,
             f"dropped {dropped} point(s) below {MIN_RATIO_ANGLE_DEG} degrees, where the "
             "Rutherford cross section diverges")
    if measurement.rows == 0:
        return

    scale = _to_b_per_sr(measurement.y_units, measurement.subentry)
    if scale != 1.0:
        apply_to_measurement(measurement, Scale(factor=scale, stage="convert",
                                                what=f"units {measurement.y_units} → b/sr"))
    apply_to_measurement(measurement, Ratio(E=float(measurement.Einc), target=list(target),
                                            projectile=list(projectile)))
    measurement.quantity = "dXS/dRuth"
    measurement.y_units = "no-dim"
    note(measurement,
         "divided by the Rutherford cross section (semi-relativistic kinematics) to "
         "give a ratio to Rutherford")


def _to_b_per_sr(units: str, subentry: str) -> float:
    if units in DIFFERENTIAL_UNITS:
        return 1.0
    if units in ("mb/sr", "mb/Sr", "millibarns/ster"):
        return 1.0 / kin.MB_PER_BARN
    raise ValueError(f"{subentry}: unexpected differential cross section units {units!r}")


def drop_blank_rows(measurement, only=None) -> int:
    """Remove rows with no value (a blank DATA cell, parsed as NaN), restricted to ``only`` (boolean mask) if given;
    return how many.

    One EXFOR subentry can hold several data sets in its DATA table, one per pointer (``DATA-CM 1``, ``DATA-CM 2``,
    ...), with each row filling only some sets' columns. ``exfor_tools`` (external/exfor_tools) splits the table by
    pointer but keeps every row in every set, so a set carries the rows only other sets fill with a NaN value and a
    zero uncertainty (blank error cells are read as 0). Those rows are not points of the set; without this step the
    zero uncertainties drop the whole set (E1667006, Jon et al. 26Mg(p,n) IAS at 35 MeV). Callers decide which blank
    rows are another set's (``elm_curate.drop_other_pointers_rows``: another pointer fills the row in EXFOR). Rows
    with a value but no uncertainty are left for the uncertainty checks.
    """
    keep = np.isfinite(np.asarray(measurement.y, dtype=float))
    if only is not None:
        keep |= ~np.asarray(only, dtype=bool)
    n = int((~keep).sum())
    if n:
        apply_to_measurement(measurement, Drop(removed=np.flatnonzero(~keep).tolist(), stage="read",
                                               rule="blank value", reason="EXFOR rows of another data set (pointer) "
                                                                          "of the same subentry"))
        note(measurement, f"removed {n} row(s) with a blank value (EXFOR rows that belong to another data set "
                          "(pointer) of the same subentry)")
    return n


def is_too_sparse(measurement, min_points: int) -> bool:
    """Whether an angular distribution has too few angles to constrain a potential.

    ``exfor_tools``'s ``min_num_pts`` filter counts the rows of a whole subentry, before
    it is unrolled into one measurement per incident energy. A subentry that scans many
    energies at a handful of angles -- a thin-film excitation function, say -- therefore
    passes that filter and becomes hundreds of one- or two-point angular distributions.
    The supplement excludes such data sets explicitly, repeatedly noting data "included
    over 100 scattering energies but only a few angles for each energy". This is the
    same criterion, applied after unrolling.
    """
    return measurement.rows < min_points


def check_analyzing_power(measurement) -> str | None:
    """Drop unphysical analyzing power points, or the whole data set if it is not one.

    The CHUQ notes describe an instance of the tabulation error this catches: in the
    64Ni data set of Sakaguchi et al., "the first datum possessed an unphysical error of
    3.0034 (the analyzing power can only assume a value between -1 and 1)".

    Returns a reason if the measurement should be dropped entirely, otherwise None.
    """
    unphysical = np.abs(measurement.y) > AY_TOLERANCE
    if not np.any(unphysical):
        return None

    fraction = unphysical.sum() / measurement.rows
    if fraction > AY_MAX_UNPHYSICAL_FRACTION:
        return (f"{unphysical.sum()} of {measurement.rows} values exceed "
                f"|Ay| = {AY_TOLERANCE}; this is not an analyzing power")

    dropped = int(unphysical.sum())
    apply_to_measurement(measurement, Drop(removed=np.flatnonzero(unphysical).tolist(),
                                           rule=f"|Ay| > {AY_TOLERANCE}",
                                           reason="the analyzing power cannot physically exceed 1"))
    note(measurement,
         f"dropped {dropped} point(s) with |Ay| above {AY_TOLERANCE}, which the "
         "analyzing power cannot physically exceed")
    return None


def is_polarization_cross_section(measurement) -> bool:
    """Whether a data set matched as an analyzing power is really a cross section.

    EXFOR's "POL/DA" is used for two different observables. With dimensionless units it
    is the analyzing power (or, for elastic scattering, the equal outgoing-particle
    polarization). With cross section units it is the polarization differential cross
    section, the analyzing power multiplied by the elastic cross section -- the
    "analyzing cross section" the CH89 analysis fitted. The two are not interchangeable,
    and only the dimensionless form belongs in an analyzing power sector.
    """
    return (measurement.quantity == "Ay"
            and measurement.y_units not in DIMENSIONLESS_UNITS)


def homogenize_units(measurement) -> None:
    """Normalise unit spellings and assert the quantity carries the expected units."""
    quantity, units = measurement.quantity, measurement.y_units

    if quantity == "dXS/dA":
        measurement.y_units = _require(units, DIFFERENTIAL_UNITS, measurement)
    elif quantity in ("dXS/dRuth", "Ay"):
        measurement.y_units = _require(units, DIMENSIONLESS_UNITS, measurement)
    elif quantity == "XS":
        measurement.y_units = _require(units, INTEGRAL_UNITS, measurement)
    else:
        raise ValueError(f"{measurement.subentry}: unknown quantity {quantity!r}")

    energy_units = getattr(measurement, "Einc_units", None) or measurement.x_units
    if energy_units == PER_NUCLEON:
        raise ValueError(f"{measurement.subentry}: {inverse_kinematics_reason(measurement)}")
    if energy_units != "MeV":
        raise ValueError(f"{measurement.subentry}: energies are in {energy_units!r}, not MeV")


#: exfor_tools (>= 5be41a9) returns inverse-kinematics energies per nucleon with this unit, never relabelled MeV
PER_NUCLEON = "MEV/A"


def inverse_kinematics_reason(measurement) -> str | None:
    """Why an angular measurement in inverse kinematics (energy per nucleon, ``MEV/A``) is not curated, else None.

    The angle-integrated sectors keep such data (``integral_curate``: the equal-velocity proton energy as x, the
    energy per nucleon kept). An angular distribution would also need its angles moved to the proton-nucleus c.m.
    frame of the corpus, and EXFOR does not say uniformly whose c.m. angle (the proton's or the beam nucleus's,
    pi - theta) is tabulated; so it is dropped with this reason rather than relabelled (design issue N10; first
    case F0818002, 18O(p,p) at 43 MeV/A)."""
    from . import elm_integral

    units = getattr(measurement, "Einc_units", None) or getattr(measurement, "x_units", None)
    if units != PER_NUCLEON or not elm_integral.DROP_INVERSE_KINEMATICS_ANGULAR:
        return None
    return ("inverse kinematics (beam energy per nucleon, MEV/A): angular data not curated, because the c.m. angle "
            "convention (proton or beam nucleus) is not uniform in EXFOR; the integral sectors keep such data with "
            "the equal-velocity proton energy (design issue N10)")


def _require(units: str, allowed: dict[str, str], measurement) -> str:
    if units not in allowed:
        raise ValueError(
            f"{measurement.subentry}: {measurement.quantity} reported in {units!r}, "
            f"expected one of {sorted(allowed)}"
        )
    return allowed[units]


def restrict_to_energy_window(measurement, lo: float, hi: float) -> bool:
    """Trim an energy-dependent measurement to [lo, hi]. Returns False if nothing remains.

    The supplement tabulates each neutron total cross section data set over the energy
    range it drew from EXFOR, which is often narrower than the full data set.
    """
    keep = (measurement.x >= lo) & (measurement.x <= hi)
    if not np.any(keep):
        return False
    if np.all(keep):
        return True
    dropped = int((~keep).sum())
    apply_to_measurement(measurement, Window(lo=lo, hi=hi, removed=np.flatnonzero(~keep).tolist(),
                                             reason="the tabulated energy range"))
    note(measurement,
         f"restricted to the tabulated energy range {lo}-{hi} MeV, dropping {dropped} point(s)")
    return True


def downsample_energy(measurement, max_per_mev: float = 1.0) -> None:
    """Thin an energy-dependent measurement to at most ``max_per_mev`` points per MeV.

    The supplement's rationale (p.1): many neutron total cross section data sets have
    "an unnecessarily large number of energy bins for the requirements of optical
    potential optimization" -- one set spans 250 keV to 20 MeV in nearly 50,000 bins --
    and "given the slowly-varying nature of the total cross section in this energy
    regime ... we downsampled each data set to have one datum per MeV".

    Points are taken from uniform energy bins, keeping the one nearest each bin centre,
    so the retained points sample the range evenly and the endpoints are preserved.
    """
    span = float(measurement.x[-1] - measurement.x[0])
    # a uniform grid spanning the data, inclusive of both endpoints, whose spacing is
    # 1 / max_per_mev; keeping the datum nearest each grid point retains at most this
    # many points and preserves the range
    target = max(int(span * max_per_mev) + 1, 2)
    if measurement.rows <= target:
        return

    grid = np.linspace(measurement.x[0], measurement.x[-1], target)
    keep = np.zeros(measurement.rows, dtype=bool)
    keep[np.unique(np.abs(measurement.x[:, None] - grid[None, :]).argmin(axis=0))] = True

    before = measurement.rows
    apply_to_measurement(measurement, Drop(removed=np.flatnonzero(~keep).tolist(),
                                           rule=f"downsample to {max_per_mev:g} per MeV"))
    note(measurement,
         f"downsampled from {before} to {measurement.rows} points, at most "
         f"{max_per_mev:g} per MeV")


def apply_default_norm_err(measurement, default: float = DEFAULT_SYSTEMATIC_NORM_ERR) -> None:
    """Assign a default correlated normalisation uncertainty where none is reported."""
    if np.allclose(measurement.systematic_norm_err, 0):
        apply_to_measurement(measurement, Norm(to=default, before=float(measurement.systematic_norm_err),
                                               default=True, reason="none reported"))
        note(measurement,
             f"assigned a default normalisation uncertainty of {default:.0%}, none reported")


def scale(measurement, factor: float, reason: str) -> None:
    """Rescale a measurement's values and uncertainties, recording why.

    Used for the transcription errors the supplement documents, e.g. Test corpus
    54Fe: "we reduced the cross section values and reported errors ... by a factor of
    1000; the data as listed in EXFOR appear to be 1000 too small".
    """
    apply_to_measurement(measurement, Scale(factor=factor, reason=reason))
    note(measurement, f"scaled values and uncertainties by {factor:g}: {reason}")


def convert(measurement, target: tuple[int, int], projectile: tuple[int, int], *, angular: bool = True,
            channel: dict | None = None, ratio: bool = False, min_points: int = 3, min_err: dict | None = None,
            default_norm_err: float = DEFAULT_SYSTEMATIC_NORM_ERR) -> str | None:
    """Put one measurement in the corpus conventions, in place; return why it must be dropped, else None.

    An angular distribution (``angular``) too sparse to constrain a potential, or in inverse kinematics, is dropped;
    otherwise it is put in the CM frame (``channel``: the final state of ``to_cm_degrees``, elastic by default) and,
    with ``ratio``, divided by the Rutherford cross section. Then every measurement: polarisation cross sections are
    dropped, unit spellings homogenised, the uncertainties checked, unphysical analysing-power points removed and the
    default normalisation assigned where none is reported.

    The uncertainty check differs between the corpora (F3: to unify): ``min_err=None`` (the tabulated corpora, the
    supplement's rule) drops a set with any uncertainty <= 0, before the analysing-power points are removed; a dict
    (the ELM family, ``elm.MIN_STAT_ERR``) drops one with any uncertainty below its quantity's floor (default 0),
    after.
    """
    if angular:
        if is_too_sparse(measurement, min_points):
            return f"only {measurement.rows} scattering angle(s); too sparse to constrain an optical potential"
        why = inverse_kinematics_reason(measurement)
        if why is not None:
            return why
        to_cm_degrees(measurement, target, projectile, **(channel or {}))
        if ratio:
            to_ratio_to_rutherford(measurement, target, projectile)
            if measurement.rows == 0:
                return "no points remain above the minimum ratio angle"
    if is_polarization_cross_section(measurement):
        return ("reported as a polarization cross section in "
                f"{measurement.y_units}, not a dimensionless analyzing power")
    homogenize_units(measurement)
    if min_err is None and not has_usable_uncertainties(measurement):
        # The supplement removes any data set missing a "necessary feature", listing the cross section error
        return "one or more data points carry no uncertainty"
    if measurement.quantity == "Ay":
        why = check_analyzing_power(measurement)
        if why is not None:
            return why
    if min_err is not None:
        floor = min_err.get(measurement.quantity, 0.0)
        if measurement.rows == 0 or np.any(measurement.statistical_err < floor):
            return f"one or more uncertainties below the {measurement.quantity} floor {floor:g}"
    apply_default_norm_err(measurement, default_norm_err)
    return None


def has_usable_uncertainties(measurement) -> bool:
    """Whether every datum carries a non-zero uncertainty.

    The supplement removes data sets missing a "necessary feature", listing "scattering
    energy, scattering angle, cross section, and cross section error" as necessary for
    differential cross sections.
    """
    return measurement.rows > 0 and not np.any(measurement.statistical_err <= 0)
