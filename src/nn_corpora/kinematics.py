"""Relativistic kinematics and the Rutherford cross section.

Ported from ``jitr`` (``jitr.utils.kinematics.semi_relativistic_kinematics`` and
``jitr.xs.elastic.ElasticXS.rutherford_xs``) so that curation does not depend on the
modelling stack. Keeping the two in step matters: this repo stores charged-projectile
elastic data as a ratio to Rutherford, and ``rxmc`` divides model cross sections by
its own Rutherford cross section when comparing against them.

``tests/test_kinematics.py`` checks agreement with ``jitr`` directly, where it is
importable.

Masses come from ``periodictable``, whose isotope masses are the experimental atomic
masses; the electron rest masses are subtracted to give nuclear masses. Natural
abundance targets, which EXFOR denotes ``A = 0`` and which KDUQ, CHUQ and Test use
heavily, take the abundance-weighted atomic mass.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from periodictable import elements

# CODATA / PDG values, matching jitr.utils.constants
HBARC = 197.3269804  # MeV fm
ALPHA = 1.0 / 137.0359991
AMU = 931.494102  # MeV / c^2
MASS_E = 0.51099895  # MeV / c^2
MASS_N = 1.008665 * AMU
MASS_P = 1.007276 * AMU

# barns/sr -> mb/sr, and back
MB_PER_BARN = 1000.0


@dataclass(frozen=True)
class ChannelKinematics:
    """CM energy, reduced mass, wavenumber and Sommerfeld parameter of a channel."""

    Elab: float
    Ecm: float
    mu: float
    k: float
    eta: float


def nuclear_mass(A: int, Z: int) -> float:
    """Nuclear rest mass in MeV/c^2.

    ``A = 0`` denotes a natural-abundance target and returns the abundance-weighted
    mass, which is what a natural target's kinematics are governed by to the accuracy
    relevant here.
    """
    if (A, Z) == (1, 0):
        return MASS_N
    if (A, Z) == (1, 1):
        return MASS_P

    element = elements[Z]
    if A == 0:
        atomic_mass_u = element.mass
    else:
        try:
            atomic_mass_u = element[A].mass
        except KeyError as exc:
            raise ValueError(f"no mass tabulated for A={A}, Z={Z}") from exc
        if atomic_mass_u is None:
            raise ValueError(f"no mass tabulated for A={A}, Z={Z}")

    return atomic_mass_u * AMU - Z * MASS_E


def semi_relativistic_kinematics(
    mass_target: float, mass_projectile: float, Elab: float, Zz: float = 0
) -> ChannelKinematics:
    """CM kinetic energy and wavenumber in the relativistic approximation.

    Follows Ingemarsson (1974), https://doi.org/10.1088/0031-8949/9/3/004.

    Args:
        mass_target: target rest mass [MeV]
        mass_projectile: projectile rest mass [MeV]
        Elab: incident kinetic energy in the lab frame [MeV]
        Zz: product of the charges of the two nuclei
    """
    m_t, m_p = mass_target, mass_projectile

    Ecm = m_t / (m_t + m_p) * Elab
    Ep = Ecm + m_p

    k = (
        m_t
        * np.sqrt(Elab * (Elab + 2 * m_p))
        / np.sqrt((m_t + m_p) ** 2 + 2 * m_t * Elab)
        / HBARC
    )
    mu = k**2 * Ep / (Ep**2 - m_p * m_p) * HBARC**2
    eta = ALPHA * Zz * mu / (HBARC * k)

    return ChannelKinematics(Elab, Ecm, mu, k, eta)


def elastic_kinematics(
    target: tuple[int, int], projectile: tuple[int, int], Elab: float
) -> ChannelKinematics:
    """Kinematics of ``projectile`` elastically scattering from ``target`` at ``Elab``."""
    A_t, Z_t = target
    A_p, Z_p = projectile
    return semi_relativistic_kinematics(
        nuclear_mass(A_t, Z_t), nuclear_mass(A_p, Z_p), Elab, Zz=Z_t * Z_p
    )


def rutherford_xs_mb_per_sr(angles_cm_deg: np.ndarray, kin: ChannelKinematics) -> np.ndarray:
    """Rutherford differential cross section in mb/sr, on a CM angular grid."""
    angles = np.deg2rad(np.asarray(angles_cm_deg, dtype=float))
    if np.any(angles <= 0.0) or np.any(angles >= np.pi):
        raise ValueError(
            "Rutherford cross section diverges at 0 degrees and is undefined at 180; "
            "angles must lie strictly within (0, 180)"
        )
    sin2 = np.sin(angles / 2.0) ** 2
    return 10 * kin.eta**2 / (4 * kin.k**2 * sin2**2)


def rutherford_xs_b_per_sr(angles_cm_deg: np.ndarray, kin: ChannelKinematics) -> np.ndarray:
    """Rutherford differential cross section in b/sr, on a CM angular grid."""
    return rutherford_xs_mb_per_sr(angles_cm_deg, kin) / MB_PER_BARN


def lab_to_cm_angle_elastic(
    angles_lab_deg: np.ndarray, target: tuple[int, int], projectile: tuple[int, int]
) -> np.ndarray:
    """Convert lab-frame to CM-frame scattering angles for elastic scattering.

    For elastic scattering the CM angle is single valued in the lab angle whenever the
    projectile is lighter than the target, which holds throughout these corpora:

        theta_cm = theta_lab + arcsin(tau sin theta_lab),    tau = m_projectile / m_target

    which inverts ``tan theta_lab = sin theta_cm / (cos theta_cm + tau)`` exactly.
    """
    tau = nuclear_mass(*projectile) / nuclear_mass(*target)
    if tau >= 1.0:
        raise ValueError(
            f"projectile is not lighter than the target (tau={tau:.3f}); the lab to CM "
            "angle map is not single valued"
        )
    lab = np.deg2rad(np.asarray(angles_lab_deg, dtype=float))
    return np.rad2deg(lab + np.arcsin(tau * np.sin(lab)))


# ---------------------------------------------------------------------------
# Lab <-> CM frame transformation of a two-body reaction a + b -> c + d, and the solid-angle Jacobian
# (stage-4 lab-frame fix, 12-10). Relativistic two-body kinematics with the same nuclear masses as above: the CM
# momentum of the incoming channel equals ``semi_relativistic_kinematics(...).k * HBARC`` (Ingemarsson's k is the
# exact CM momentum), so the angles and the Jacobian are consistent with the CM energies and wavenumbers the models
# use. In the nonrelativistic limit gamma -> 1 and rho -> sqrt(m_a m_c / (m_b m_d) E_cm / (E_cm + Q)) (m_a / m_b for
# elastic scattering): the classical formulas (``lab_to_cm_angle_elastic``, jitr's ``lab_to_cm_frame``).
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FrameTransform:
    """Boost from the CM to the lab frame for the ejectile of a two-body reaction.

    ``gamma``: Lorentz factor of the CM frame in the lab; ``rho``: beta_cm / beta*_c, the CM-frame velocity over the
    ejectile's velocity in the CM frame. ``tan theta_lab = sin theta_cm / (gamma (cos theta_cm + rho))``.
    """

    gamma: float
    rho: float


def frame_transform(target: tuple[int, int], projectile: tuple[int, int], Elab: float,
                    ejectile: tuple[int, int] | None = None, residual: tuple[int, int] | None = None,
                    Ex: float = 0.0, relativistic: bool = True) -> FrameTransform:
    """CM -> lab transformation for ``projectile + target -> ejectile + residual(Ex)`` at lab kinetic energy ``Elab``
    (MeV). Elastic scattering by default; for (p,n) to the isobaric analog state pass ``ejectile=(1, 0)``,
    ``residual=(A, Z + 1)`` and the state's excitation energy ``Ex``, which enter through the final-state masses
    (the Q value). ``relativistic=False``: the classical limit (gamma = 1, rho = sqrt(m_a m_c / (m_b m_d) E_cm /
    (E_cm + Q)) with the entrance-channel E_cm = m_b / (m_a + m_b) Elab), as jitr's default; the curation uses the
    relativistic transformation."""
    ma, mb = nuclear_mass(*projectile), nuclear_mass(*target)
    mc = ma if ejectile is None else nuclear_mass(*ejectile)
    md = (mb if residual is None else nuclear_mass(*residual)) + Ex
    if not relativistic:
        Ecm, Q = mb / (ma + mb) * Elab, ma + mb - mc - md
        if Ecm + Q <= 0:
            raise ValueError(f"channel closed at Elab = {Elab} MeV")
        return FrameTransform(1.0, float(np.sqrt(ma * mc / (mb * md) * Ecm / (Ecm + Q))))
    s = (ma + mb) ** 2 + 2.0 * mb * Elab
    p_lab = np.sqrt(Elab * (Elab + 2.0 * ma))
    E_tot = Elab + ma + mb
    beta_cm, gamma = p_lab / E_tot, E_tot / np.sqrt(s)
    pf2 = (s - (mc + md) ** 2) * (s - (mc - md) ** 2) / (4.0 * s)
    if pf2 <= 0:
        raise ValueError(f"channel closed at Elab = {Elab} MeV")
    pf = np.sqrt(pf2)
    rho = beta_cm / (pf / np.sqrt(pf2 + mc * mc))
    return FrameTransform(float(gamma), float(rho))


def _check_rho(ft: FrameTransform) -> None:
    if ft.rho >= 1.0:
        raise ValueError(f"rho = {ft.rho:.3f} >= 1: the lab -> CM angle map is not single valued")


def cm_to_lab_angle(angles_cm_deg, ft: FrameTransform) -> np.ndarray:
    """Lab angles (degrees) of the ejectile at CM angles ``angles_cm_deg``."""
    th = np.deg2rad(np.asarray(angles_cm_deg, dtype=float))
    return np.rad2deg(np.arctan2(np.sin(th), ft.gamma * (np.cos(th) + ft.rho)))


def lab_to_cm_angle(angles_lab_deg, ft: FrameTransform) -> np.ndarray:
    """CM angles (degrees) at lab angles ``angles_lab_deg`` (rho < 1: single valued). With
    ``tan x = gamma tan theta_lab`` the relation is the classical one, ``theta_cm = x + arcsin(rho sin x)``."""
    _check_rho(ft)
    lab = np.deg2rad(np.asarray(angles_lab_deg, dtype=float))
    x = np.arctan2(ft.gamma * np.sin(lab), np.cos(lab))
    return np.rad2deg(x + np.arcsin(ft.rho * np.sin(x)))


def dOmega_lab_dOmega_cm(angles_cm_deg, ft: FrameTransform) -> np.ndarray:
    """Solid-angle Jacobian J = dOmega_lab / dOmega_cm at CM angles ``angles_cm_deg``:

        J = gamma (1 + rho cos theta) / (sin^2 theta + gamma^2 (cos theta + rho)^2)^(3/2)

    (nonrelativistic: |1 + rho cos| / (1 + rho^2 + 2 rho cos)^(3/2)). A lab-frame cross section becomes a CM one as
    ``sigma_cm(theta_cm) = sigma_lab(theta_lab) * J(theta_cm)``."""
    _check_rho(ft)
    th = np.deg2rad(np.asarray(angles_cm_deg, dtype=float))
    c, s = np.cos(th), np.sin(th)
    return ft.gamma * (1.0 + ft.rho * c) / (s * s + ft.gamma ** 2 * (c + ft.rho) ** 2) ** 1.5
