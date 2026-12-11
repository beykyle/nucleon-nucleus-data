"""Lab <-> CM frame transformation and the solid-angle Jacobian (lab-frame fix, 12-10). Independent of jitr except
the cross-check, which skips when jitr (or its jax) is not importable or lacks the function."""
import numpy as np
import pytest

from nn_corpora import kinematics as kin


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
    # the classical elastic angle map, theta_cm = theta_lab + arcsin(tau sin theta_lab), is the same limit
    lab = np.deg2rad([30.0, 120.0])
    np.testing.assert_allclose(kin.lab_to_cm_angle([30.0, 120.0], ft),
                               np.rad2deg(lab + np.arcsin(g * np.sin(lab))), atol=1e-3)


def test_jacobian_regression_22075177():
    """n + 12C at 14 MeV, 15 deg lab, 0.662 b/sr lab (22075177): classical theta_cm = 16.2469 deg, J = 0.855587,
    0.566399 b/sr CM (coordinator / jitr 063c25a). J < 1 forward: CM values are smaller than lab there. The
    relativistic transformation the curation uses moves theta_cm by +0.017 deg and J by -0.2 %."""
    ft = kin.frame_transform((12, 6), (1, 0), 14.0, relativistic=False)
    cm = kin.lab_to_cm_angle([15.0], ft)[0]
    J = kin.dOmega_lab_dOmega_cm([cm], ft)[0]
    assert cm == pytest.approx(16.2469, abs=2e-4) and J == pytest.approx(0.855587, abs=2e-5)
    assert 0.662 * J == pytest.approx(0.566399, abs=2e-5)
    fr = kin.frame_transform((12, 6), (1, 0), 14.0)
    cmr = kin.lab_to_cm_angle([15.0], fr)[0]
    assert cmr - cm == pytest.approx(0.017, abs=0.003)
    assert kin.dOmega_lab_dOmega_cm([cmr], fr)[0] / J - 1 == pytest.approx(-0.002, abs=0.001)


#: elastic and the two (p,n) cases of the jitr cross-check: (target, Elab, ejectile/residual/Ex)
JITR_CASES = [((40, 20), 0.5, {}), ((12, 6), 14.0, {}), ((12, 6), 65.0, {}),
              ((208, 82), 45.0, dict(ejectile=(1, 0), residual=(208, 83), Ex=15.164)),  # IAS, Q ~ -18.8 MeV
              ((14, 6), 35.0, dict(ejectile=(1, 0), residual=(14, 7), Ex=2.313))]  # 14N IAS, Q ~ -2.94 MeV


@pytest.mark.parametrize("target,E,kw", JITR_CASES)
@pytest.mark.parametrize("relativistic", [False, True])
def test_jacobian_matches_jitr(target, E, kw, relativistic):
    """Cross-check with jitr's jacobian_lab_to_cm (beykyle/jitr lab-cm-jacobian, 8f45176) where installed."""
    k = pytest.importorskip("jitr.utils.kinematics")
    import inspect

    if not hasattr(k, "jacobian_lab_to_cm") or "kinematics" not in inspect.signature(k.jacobian_lab_to_cm).parameters:
        pytest.skip("installed jitr has no lab <-> CM Jacobian (taking a ChannelKinematics, 8f45176) yet")
    ma, mb = kin.nuclear_mass(1, 1), kin.nuclear_mass(*target)
    mc = kin.nuclear_mass(*kw["ejectile"]) if kw else ma
    md = kin.nuclear_mass(*kw["residual"]) + kw["Ex"] if kw else mb
    cm = np.array([5.0, 30.0, 60.0, 90.0, 120.0, 150.0, 175.0])
    ft = kin.frame_transform(target, (1, 1) if kw or target != (12, 6) or E != 14.0 else (1, 0), E,
                             relativistic=relativistic, **kw)
    if not kw and target == (12, 6) and E == 14.0:
        ma = mc = kin.nuclear_mass(1, 0)
    channel = k.semi_relativistic_kinematics(mb, ma, E)  # (target, projectile)
    theirs = np.asarray(k.jacobian_lab_to_cm(cm, ma, mb, mc, md, channel, ma + mb - mc - md,
                                             relativistic=relativistic))
    np.testing.assert_allclose(kin.dOmega_lab_dOmega_cm(cm, ft), theirs, rtol=1e-6)
    if hasattr(k, "lab_to_cm_frame") and not relativistic:
        lab = kin.cm_to_lab_angle(cm, ft)
        np.testing.assert_allclose(k.lab_to_cm_frame(lab, ma, mb, mc, md, mb / (ma + mb) * E, ma + mb - mc - md),
                                   cm, atol=1e-6)
