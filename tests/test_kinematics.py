"""Tests for the kinematics ported from jitr.

The critical property is agreement with jitr: this repo divides charged-projectile
elastic cross sections by a Rutherford cross section computed here, while rxmc
multiplies model predictions by one computed in jitr. Any disagreement would show up
as a spurious normalisation offset in every proton elastic data set.
"""

from __future__ import annotations

import numpy as np
import pytest

from nn_corpora import kinematics as kin

jitr = pytest.importorskip("jitr", reason="jitr not installed; cross-check skipped")

from jitr.utils import constants as jitr_constants  # noqa: E402
from jitr.utils import kinematics as jitr_kinematics  # noqa: E402
from jitr.utils import mass as jitr_mass  # noqa: E402

TARGETS = [(40, 20), (48, 20), (90, 40), (120, 50), (208, 82)]
ENERGIES = [10.0, 30.0, 65.0, 100.0, 200.0]
ANGLES = np.array([5.0, 15.0, 30.0, 60.0, 90.0, 120.0, 170.0])


def test_constants_match_jitr():
    assert kin.HBARC == jitr_constants.HBARC
    assert kin.ALPHA == jitr_constants.ALPHA
    assert kin.AMU == jitr_constants.AMU
    assert kin.MASS_N == jitr_constants.MASS_N
    assert kin.MASS_P == jitr_constants.MASS_P


@pytest.mark.parametrize("target", TARGETS)
def test_masses_match_jitr(target):
    """periodictable atomic masses reproduce jitr's AME2020 nuclear masses.

    They are not the same table, so agreement is only expected to the level of
    electron binding energies -- a relative tolerance of 1e-6 is ~50 keV at A=208.
    """
    A, Z = target
    assert kin.nuclear_mass(A, Z) == pytest.approx(jitr_mass.mass(A, Z)[0], rel=1e-6)


def test_natural_target_mass_is_between_isotopes():
    """A = 0 denotes a natural target; its mass must lie within the isotopic range."""
    assert kin.nuclear_mass(54, 26) < kin.nuclear_mass(0, 26) < kin.nuclear_mass(58, 26)


@pytest.mark.parametrize("target", TARGETS)
@pytest.mark.parametrize("Elab", ENERGIES)
def test_kinematics_match_jitr(target, Elab):
    A, Z = target
    m_t, m_p = jitr_mass.mass(A, Z)[0], jitr_constants.MASS_P
    expected = jitr_kinematics.semi_relativistic_kinematics(m_t, m_p, Elab, Zz=Z)
    got = kin.semi_relativistic_kinematics(m_t, m_p, Elab, Zz=Z)

    assert got.Ecm == pytest.approx(expected.Ecm, rel=1e-12)
    assert got.mu == pytest.approx(expected.mu, rel=1e-12)
    assert got.k == pytest.approx(expected.k, rel=1e-12)
    assert got.eta == pytest.approx(expected.eta, rel=1e-12)


@pytest.mark.parametrize("target", TARGETS)
@pytest.mark.parametrize("Elab", ENERGIES)
def test_rutherford_matches_jitr(target, Elab):
    A, Z = target
    m_t, m_p = jitr_mass.mass(A, Z)[0], jitr_constants.MASS_P
    jk = jitr_kinematics.semi_relativistic_kinematics(m_t, m_p, Elab, Zz=Z)

    expected = 10 * jk.eta**2 / (4 * jk.k**2 * np.sin(np.deg2rad(ANGLES) / 2) ** 4)
    got = kin.rutherford_xs_mb_per_sr(ANGLES, kin.semi_relativistic_kinematics(
        m_t, m_p, Elab, Zz=Z))

    np.testing.assert_allclose(got, expected, rtol=1e-12)


def test_neutron_rutherford_vanishes():
    k = kin.elastic_kinematics((208, 82), (1, 0), 20.0)
    assert k.eta == 0.0
    np.testing.assert_allclose(kin.rutherford_xs_mb_per_sr(ANGLES, k), 0.0)


@pytest.mark.parametrize("angle", [0.0, 180.0, -5.0, 200.0])
def test_rutherford_rejects_endpoints(angle):
    k = kin.elastic_kinematics((208, 82), (1, 1), 65.0)
    with pytest.raises(ValueError):
        kin.rutherford_xs_mb_per_sr([angle], k)


def test_unit_conversion_consistent():
    k = kin.elastic_kinematics((90, 40), (1, 1), 40.0)
    np.testing.assert_allclose(
        kin.rutherford_xs_mb_per_sr(ANGLES, k),
        kin.rutherford_xs_b_per_sr(ANGLES, k) * kin.MB_PER_BARN,
        rtol=1e-14,
    )


@pytest.mark.parametrize("target", TARGETS)
def test_lab_to_cm_inverts_the_forward_relation(target):
    """theta_cm must satisfy tan(theta_lab) = sin(theta_cm) / (cos(theta_cm) + tau).

    Compared in cross-multiplied form, which stays finite at theta_lab = 90 degrees
    where the tangent diverges.
    """
    projectile = (1, 1)
    tau = kin.nuclear_mass(*projectile) / kin.nuclear_mass(*target)
    lab = np.deg2rad(np.array([1.0, 10.0, 45.0, 90.0, 135.0, 179.0]))
    cm = np.deg2rad(kin.lab_to_cm_angle_elastic(np.rad2deg(lab), target, projectile))

    np.testing.assert_allclose(
        np.sin(lab) * (np.cos(cm) + tau), np.cos(lab) * np.sin(cm), atol=1e-12
    )


def test_lab_to_cm_is_monotonic_and_bounded():
    lab = np.linspace(0.5, 179.5, 200)
    cm = kin.lab_to_cm_angle_elastic(lab, (40, 20), (1, 0))
    assert np.all(np.diff(cm) > 0)
    assert cm[0] > lab[0] and cm[-1] <= 180.0


def test_lab_to_cm_equal_masses_rejected():
    with pytest.raises(ValueError):
        kin.lab_to_cm_angle_elastic([30.0], (1, 1), (1, 1))


# --- lab <-> CM frame transformation and the solid-angle Jacobian (lab-frame fix, 12-10) ---------------------------

def _boost_cos_lab(theta_cm_deg, target, projectile, Elab, ejectile=None, residual=None, Ex=0.0):
    """Independent four-vector boost of the ejectile from the CM to the lab frame: cos(theta_lab)."""
    ma, mb = kin.nuclear_mass(*projectile), kin.nuclear_mass(*target)
    mc = ma if ejectile is None else kin.nuclear_mass(*ejectile)
    md = (mb if residual is None else kin.nuclear_mass(*residual)) + Ex
    s = (ma + mb) ** 2 + 2 * mb * Elab
    pz_lab, E_lab = np.sqrt(Elab * (Elab + 2 * ma)), Elab + ma + mb
    beta = pz_lab / E_lab
    gamma = 1 / np.sqrt(1 - beta**2)
    p = np.sqrt((s - (mc + md) ** 2) * (s - (mc - md) ** 2)) / (2 * np.sqrt(s))
    E = np.sqrt(p**2 + mc**2)
    th = np.deg2rad(theta_cm_deg)
    pz = gamma * (p * np.cos(th) + beta * E)
    pt = p * np.sin(th)
    return pz / np.hypot(pz, pt)


CHANNELS = [((12, 6), (1, 1), 65.0, {}), ((12, 6), (1, 0), 14.1, {}), ((208, 82), (1, 1), 45.0, {}),
            ((0, 14), (1, 0), 8.0, {}), ((48, 20), (1, 1), 35.0, dict(ejectile=(1, 0), residual=(48, 21), Ex=6.6775)),
            ((208, 82), (1, 1), 25.0, dict(ejectile=(1, 0), residual=(208, 83), Ex=15.164))]


@pytest.mark.parametrize("target,projectile,Elab,kw", CHANNELS)
def test_frame_transform_against_a_four_vector_boost(target, projectile, Elab, kw):
    ft = kin.frame_transform(target, projectile, Elab, **kw)
    cm = np.array([1.0, 15.0, 45.0, 90.0, 135.0, 175.0])
    lab = kin.cm_to_lab_angle(cm, ft)
    np.testing.assert_allclose(np.cos(np.deg2rad(lab)), _boost_cos_lab(cm, target, projectile, Elab, **kw),
                               atol=1e-12)
    np.testing.assert_allclose(kin.lab_to_cm_angle(lab, ft), cm, atol=1e-9)
    h = 1e-5  # J = d cos(theta_lab) / d cos(theta_cm), numerically from the boost
    num = ((_boost_cos_lab(cm + h, target, projectile, Elab, **kw) - _boost_cos_lab(cm - h, target, projectile,
                                                                                   Elab, **kw))
           / (np.cos(np.deg2rad(cm + h)) - np.cos(np.deg2rad(cm - h))))
    np.testing.assert_allclose(kin.dOmega_lab_dOmega_cm(cm, ft), num, rtol=1e-6)


def test_jacobian_nonrelativistic_limit_and_size():
    """Low energy: gamma -> 1, rho -> m_p / m_t, J -> |1 + g cos| / (1 + g^2 + 2 g cos)^1.5 (labframe REPORT)."""
    ft = kin.frame_transform((12, 6), (1, 1), 0.01)
    g = kin.nuclear_mass(1, 1) / kin.nuclear_mass(12, 6)
    assert ft.gamma == pytest.approx(1, abs=1e-5) and ft.rho == pytest.approx(g, rel=1e-4)
    c = np.cos(np.deg2rad([0.0, 90.0, 180.0]))
    np.testing.assert_allclose(kin.dOmega_lab_dOmega_cm([0.0, 90.0, 180.0], ft),
                               np.abs(1 + g * c) / (1 + g * g + 2 * g * c) ** 1.5, rtol=1e-4)
    np.testing.assert_allclose(1 / kin.dOmega_lab_dOmega_cm([0.0, 180.0], ft) - 1, [0.175, -0.161], atol=2e-3)
    # the old elastic angle map is the same nonrelativistic limit
    np.testing.assert_allclose(kin.lab_to_cm_angle([30.0, 120.0], ft),
                               kin.lab_to_cm_angle_elastic([30.0, 120.0], (12, 6), (1, 1)), atol=1e-3)


def _jitr_jacobian():
    """jitr's lab <-> CM solid-angle Jacobian, if the installed jitr provides one (PR lab-cm-jacobian)."""
    k = pytest.importorskip("jitr.utils.kinematics")
    for name in ("lab_to_cm_jacobian", "cm_to_lab_jacobian", "dOmega_lab_dOmega_cm", "solid_angle_jacobian",
                 "jacobian_lab_to_cm", "lab_cm_jacobian"):
        if hasattr(k, name):
            return name, getattr(k, name)
    pytest.skip("installed jitr has no lab <-> CM Jacobian yet")


def test_jacobian_matches_jitr():
    """Cross-check against jitr (classical frame transformation, elastic): agreement in the nonrelativistic limit."""
    name, f = _jitr_jacobian()
    target, projectile, E = (40, 20), (1, 1), 0.5
    mt, mp = kin.nuclear_mass(*target), kin.nuclear_mass(*projectile)
    cm = np.array([10.0, 45.0, 90.0, 135.0, 170.0])
    ours = kin.dOmega_lab_dOmega_cm(cm, kin.frame_transform(target, projectile, E))
    theirs = np.asarray(f(cm, mp, mt, mp, mt, E, 0.0), dtype=float)
    if "cm_to_lab" not in name and not np.allclose(theirs, ours, rtol=1e-3):
        theirs = 1 / theirs  # the other convention, dOmega_cm / dOmega_lab
    np.testing.assert_allclose(theirs, ours, rtol=1e-3)
