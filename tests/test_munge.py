"""Tests for unit homogenisation and the corpus-wide cleaning steps."""

from __future__ import annotations

import numpy as np
import pytest

from nn_corpora import kinematics as kin
from nn_corpora import munge


class FakeMeasurement:
    """A stand-in for exfor_tools' Distribution, carrying only what munging touches."""

    def __init__(self, x, y, err=None, *, quantity="dXS/dA", x_units="CM-degrees",
                 y_units="barns/ster", Einc=65.0, Einc_units="MeV", y_frame="CM", y_label="DATA-CM"):
        self.subentry = "X0000002"
        self.quantity = quantity
        self.x = np.asarray(x, dtype=float)
        self.x_err = np.zeros_like(self.x)
        self.y = np.asarray(y, dtype=float)
        self.statistical_err = (np.full_like(self.y, 0.01) if err is None
                                else np.asarray(err, dtype=float))
        self.systematic_norm_err = 0.0
        self.systematic_offset_err = 0.0
        self.rows = len(self.x)
        self.x_units = x_units
        self.y_units = y_units
        self.Einc = Einc
        self.Einc_units = Einc_units
        self.y_frame, self.y_label = y_frame, y_label
        self.notes = []


class TestUnits:
    @pytest.mark.parametrize("given,expected", [
        ("barns/ster", "b/sr"), ("b/Sr", "b/sr"), ("b/sr", "b/sr"),
    ])
    def test_differential_spellings_normalise(self, given, expected):
        m = FakeMeasurement([30, 60], [1.0, 0.5], y_units=given)
        munge.homogenize_units(m)
        assert m.y_units == expected

    def test_integral_units_normalise(self):
        m = FakeMeasurement([10, 20], [2.0, 1.0], quantity="XS",
                            y_units="barns", x_units="MeV", Einc_units=None)
        munge.homogenize_units(m)
        assert m.y_units == "b"

    def test_wrong_units_for_quantity_are_rejected(self):
        m = FakeMeasurement([30, 60], [1.0, 0.5], quantity="Ay", y_units="barns/ster")
        with pytest.raises(ValueError, match="reported in"):
            munge.homogenize_units(m)

    def test_non_mev_energies_are_rejected(self):
        m = FakeMeasurement([30, 60], [1.0, 0.5], Einc_units="keV")
        with pytest.raises(ValueError, match="not MeV"):
            munge.homogenize_units(m)

    def test_per_nucleon_energies_are_named_not_relabelled(self):
        # inverse kinematics (exfor_tools returns MEV/A): explicit reason, never treated as MeV
        m = FakeMeasurement([30, 60], [1.0, 0.5], Einc=43.0, Einc_units="MEV/A")
        assert "inverse kinematics" in munge.inverse_kinematics_reason(m)
        with pytest.raises(ValueError, match="inverse kinematics"):
            munge.homogenize_units(m)
        assert m.Einc == 43.0 and m.Einc_units == "MEV/A"
        assert munge.inverse_kinematics_reason(FakeMeasurement([30], [1.0])) is None


class TestPolarizationCrossSection:
    def test_dimensioned_ay_is_recognised(self):
        """EXFOR's POL/DA is the analyzing power only when it is dimensionless."""
        m = FakeMeasurement([30], [1.0], quantity="Ay", y_units="barns/ster")
        assert munge.is_polarization_cross_section(m)

    def test_dimensionless_ay_is_not(self):
        m = FakeMeasurement([30], [0.5], quantity="Ay", y_units="no-dim")
        assert not munge.is_polarization_cross_section(m)


class TestFrames:
    def test_cm_angles_pass_through_unchanged(self):
        m = FakeMeasurement([30, 60], [1.0, 0.5])
        munge.to_cm_degrees(m, (208, 82), (1, 1))
        assert m.notes == []

    def test_lab_angles_are_converted_and_noted(self):
        m = FakeMeasurement([30, 60], [1.0, 0.5], x_units="LAB-degrees")
        munge.to_cm_degrees(m, (208, 82), (1, 1))
        assert m.x_units == "CM-degrees"
        assert np.all(m.x > [30, 60])       # CM angle exceeds lab angle
        assert [st.op for st in m.chain] == ["frame"] and m.notes == []  # schema v2: the step, no note

    def test_lab_values_get_the_jacobian_before_the_ratio(self):
        """Lab-frame fix (12-10): DATA (lab) with lab angles -> y and errors times dOmega_lab/dOmega_cm at theta_cm."""
        lab = np.array([20.0, 60.0, 120.0, 160.0])
        m = FakeMeasurement(lab, [4.0, 3.0, 2.0, 1.0], err=[0.4, 0.3, 0.2, 0.1], x_units="LAB-degrees",
                            y_frame="LAB", y_label="DATA")
        munge.to_cm_degrees(m, (12, 6), (1, 1))
        ft = kin.frame_transform((12, 6), (1, 1), 65.0)
        J = kin.dOmega_lab_dOmega_cm(m.x, ft)
        np.testing.assert_allclose(m.x, kin.lab_to_cm_angle(lab, ft))
        np.testing.assert_allclose(m.y, [4.0, 3.0, 2.0, 1.0] * J)
        np.testing.assert_allclose(m.statistical_err, [0.4, 0.3, 0.2, 0.1] * J)
        assert J[0] < 0.9 and J[-1] > 1.1  # 12C: forward lab values too high, backward too low
        assert m.y_frame == "CM" and m.chain[-1].values
        y = m.y.copy()
        munge.to_cm_degrees(m, (12, 6), (1, 1))  # idempotent
        np.testing.assert_array_equal(m.y, y)
        munge.to_ratio_to_rutherford(m, (12, 6), (1, 1))  # ratio of the CM cross section
        sig = kin.rutherford_xs_b_per_sr(m.x, kin.elastic_kinematics((12, 6), (1, 1), 65.0))
        np.testing.assert_allclose(m.y, y / sig)

    def test_cm_values_with_lab_angles_only_move_the_angles(self):
        m = FakeMeasurement([30.0, 60.0], [1.0, 0.5], x_units="LAB-degrees")
        munge.to_cm_degrees(m, (12, 6), (1, 0))
        np.testing.assert_array_equal(m.y, [1.0, 0.5])
        assert not any(st.values for st in m.chain)

    def test_ratios_and_ay_are_frame_invariant(self):
        for q, u in (("dXS/dRuth", "no-dim"), ("Ay", "no-dim")):
            m = FakeMeasurement([30.0, 60.0], [0.9, 0.4], quantity=q, y_units=u, x_units="LAB-degrees",
                                y_frame="LAB", y_label="DATA")
            munge.to_cm_degrees(m, (12, 6), (1, 1))
            np.testing.assert_array_equal(m.y, [0.9, 0.4])
            assert m.x_units == "CM-degrees"

    def test_data_with_cm_angles_taken_as_cm_and_noted(self, monkeypatch):
        from nn_corpora import kinematics

        m = FakeMeasurement([30.0, 60.0], [1.0, 0.5], y_frame="LAB", y_label="DATA")
        munge.to_cm_degrees(m, (12, 6), (1, 0))
        np.testing.assert_array_equal(m.y, [1.0, 0.5])
        assert any("inconsistent coding" in n for n in m.notes)
        monkeypatch.setitem(kinematics.VALUE_FRAME, "X0000002", ("LAB", "the paper"))
        m = FakeMeasurement([30.0, 60.0], [1.0, 0.5], y_frame="LAB", y_label="DATA")
        munge.to_cm_degrees(m, (12, 6), (1, 0))
        ft = kin.frame_transform((12, 6), (1, 0), 65.0)
        np.testing.assert_allclose(m.y, [1.0, 0.5] * kin.dOmega_lab_dOmega_cm([30.0, 60.0], ft))
        assert "per the paper" in m.chain[-1].reason and m.chain[-1].values  # the Frame step carries the verdict

    def test_angle_frame_override_and_paper_verdicts(self):
        """O0287012: coded lab ANG, angles already CM (paper check 12-10); values CM per the verdict table."""
        from nn_corpora import kinematics

        assert kinematics.VALUE_FRAME["O0287012"][0] == "CM" and kinematics.VALUE_FRAME["10263004"][0] == "CM"
        assert all(f == "CM" for f, _ in kinematics.VALUE_FRAME.values())  # the check found no lab-frame values
        m = FakeMeasurement([15.08, 90.4], [1.0, 0.5], x_units="LAB-degrees", y_frame="LAB", y_label="DATA")
        m.subentry = "O0287012"
        munge.to_cm_degrees(m, (208, 82), (1, 1))
        np.testing.assert_array_equal(m.x, [15.08, 90.4])
        np.testing.assert_array_equal(m.y, [1.0, 0.5])
        assert m.x_units == "CM-degrees" and [st.kind for st in m.chain] == ["relabel"]
        assert any("frame of the values checked" in n for n in m.notes)

    @pytest.mark.parametrize("sub", ["O0287011", "O0287013", "O0287014", "O0287015", "O0287017"])
    def test_clark_override_covers_every_clark_set(self, sub):
        """Review F item 2: O0287011-017 are all CM angles coded lab: no second conversion, no Jacobian."""
        from nn_corpora import kinematics

        assert kinematics.ANGLE_FRAME[sub][0] == "CM" and kinematics.VALUE_FRAME[sub][0] == "CM"
        m = FakeMeasurement([15.08, 90.4], [1.0, 0.5], x_units="LAB-degrees", y_frame="LAB", y_label="DATA")
        m.subentry = sub
        munge.to_cm_degrees(m, (208, 82), (1, 1))
        np.testing.assert_array_equal(m.x, [15.08, 90.4])
        np.testing.assert_array_equal(m.y, [1.0, 0.5])
        assert all(st.kind == "relabel" for st in m.chain)

    def test_clark_angles_are_cm_images_of_the_lab_grid(self):
        """Review F item 2: the CM -> lab images of the first Clark angles fall on the paper's 2.5-deg lab grid."""
        for E, angles in ((21.0, [15.08, 20.11, 22.62]), (47.3, [15.04, 17.55, 20.06])):
            lab = kin.cm_to_lab_angle(angles, kin.frame_transform((208, 82), (1, 1), E))
            assert np.all(np.abs(lab - 2.5 * np.round(lab / 2.5)) < 0.05)
        assert np.all(np.abs(np.array([17.60, 20.11, 22.62]) - [17.5, 20.0, 22.5]) > 0.1)  # the EXFOR angles are not

    def test_unresolved_value_frame_is_kept_as_cm_and_flagged(self):
        """Review F item 4: DATA with ANG-CM and no verdict: CM, unchanged values, flag value_frame_unresolved (with
        the verdict table's evidence where it has a row)."""
        from nn_corpora import kinematics

        m = FakeMeasurement([30.0, 60.0], [1.0, 0.5], y_frame="LAB", y_label="DATA")
        munge.to_cm_degrees(m, (12, 6), (1, 0))
        np.testing.assert_array_equal(m.y, [1.0, 0.5])
        assert m.value_frame_unresolved.startswith("value frame unresolved, taken as CM")
        m.subentry = "12191011"
        assert "low confidence" in kinematics.unresolved_reason("12191011", "x")
        resolved = FakeMeasurement([30.0, 60.0], [1.0, 0.5])
        munge.to_cm_degrees(resolved, (12, 6), (1, 0))
        assert getattr(resolved, "value_frame_unresolved", None) is None

    def test_unknown_value_frame_is_rejected(self):
        m = FakeMeasurement([30.0], [1.0], x_units="LAB-degrees", y_frame=None, y_label=None)
        with pytest.raises(ValueError, match="frame of the values"):
            munge.to_cm_degrees(m, (12, 6), (1, 0))

    def test_unknown_angle_units_are_rejected(self):
        m = FakeMeasurement([30], [1.0], x_units="cos(theta)")
        with pytest.raises(ValueError, match="angle units"):
            munge.to_cm_degrees(m, (208, 82), (1, 1))


class TestRutherfordRatio:
    def test_absolute_becomes_a_ratio(self):
        angles = [30.0, 60.0, 90.0]
        channel = kin.elastic_kinematics((208, 82), (1, 1), 65.0)
        sigma = kin.rutherford_xs_b_per_sr(angles, channel)
        # a data set that is exactly Rutherford must come back as exactly 1
        m = FakeMeasurement(angles, sigma, err=sigma * 0.1)
        munge.to_ratio_to_rutherford(m, (208, 82), (1, 1))
        assert m.quantity == "dXS/dRuth"
        assert m.y_units == "no-dim"
        np.testing.assert_allclose(m.y, 1.0, rtol=1e-12)
        np.testing.assert_allclose(m.statistical_err, 0.1, rtol=1e-12)

    def test_millibarn_input_is_scaled(self):
        angles = [30.0, 60.0]
        channel = kin.elastic_kinematics((90, 40), (1, 1), 40.0)
        sigma_mb = kin.rutherford_xs_mb_per_sr(angles, channel)
        m = FakeMeasurement(angles, sigma_mb, y_units="mb/sr", Einc=40.0)
        munge.to_ratio_to_rutherford(m, (90, 40), (1, 1))
        np.testing.assert_allclose(m.y, 1.0, rtol=1e-12)

    def test_existing_ratio_is_left_alone(self):
        m = FakeMeasurement([30, 60], [0.9, 0.4], quantity="dXS/dRuth", y_units="no-dim")
        munge.to_ratio_to_rutherford(m, (208, 82), (1, 1))
        assert m.notes == []

    def test_forward_angles_are_dropped(self):
        """The Rutherford cross section diverges as the angle goes to zero."""
        m = FakeMeasurement([0.0, 0.5, 30.0, 60.0], [1.0, 1.0, 1.0, 1.0])
        munge.to_ratio_to_rutherford(m, (208, 82), (1, 1))
        assert m.rows == 2
        assert "diverges" in m.chain[0].reason and m.chain[0].op == "drop"

    def test_neutral_projectile_is_rejected(self):
        m = FakeMeasurement([30], [1.0])
        with pytest.raises(ValueError, match="neutral projectile"):
            munge.to_ratio_to_rutherford(m, (208, 82), (1, 0))

    def test_lab_angles_must_be_converted_first(self):
        m = FakeMeasurement([30], [1.0], x_units="LAB-degrees")
        with pytest.raises(ValueError, match="CM angles"):
            munge.to_ratio_to_rutherford(m, (208, 82), (1, 1))


class TestEnergyHandling:
    def test_window_trims_and_notes(self):
        m = FakeMeasurement(np.arange(1.0, 11.0), np.ones(10), quantity="XS",
                            x_units="MeV", y_units="barns")
        assert munge.restrict_to_energy_window(m, 3.0, 7.0)
        assert m.rows == 5 and m.x[0] == 3.0 and m.x[-1] == 7.0
        assert [st.op for st in m.chain] == ["window"] and "energy range" in m.chain[0].reason

    def test_window_outside_the_data_returns_false(self):
        m = FakeMeasurement([1.0, 2.0], [1.0, 1.0], quantity="XS", x_units="MeV")
        assert not munge.restrict_to_energy_window(m, 50.0, 60.0)

    def test_downsampling_reaches_one_point_per_mev(self):
        x = np.linspace(1.0, 21.0, 4000)
        m = FakeMeasurement(x, np.ones_like(x), quantity="XS", x_units="MeV")
        munge.downsample_energy(m, max_per_mev=1.0)
        assert m.rows <= 21
        assert m.chain[0].op == "drop" and m.chain[0].kind == "downsample"

    def test_downsampling_keeps_the_endpoints(self):
        x = np.linspace(5.0, 100.0, 2000)
        m = FakeMeasurement(x, np.ones_like(x), quantity="XS", x_units="MeV")
        munge.downsample_energy(m, max_per_mev=1.0)
        assert m.x[0] == pytest.approx(5.0) and m.x[-1] == pytest.approx(100.0)

    def test_downsampling_leaves_sparse_data_alone(self):
        m = FakeMeasurement([1.0, 10.0, 20.0], [1.0, 1.0, 1.0], quantity="XS",
                            x_units="MeV")
        munge.downsample_energy(m, max_per_mev=1.0)
        assert m.rows == 3 and m.notes == []


class TestUncertainties:
    def test_default_norm_err_applied_when_absent(self):
        m = FakeMeasurement([30, 60], [1.0, 0.5])
        munge.apply_default_norm_err(m)
        assert m.systematic_norm_err == munge.DEFAULT_SYSTEMATIC_NORM_ERR
        assert m.chain[0].op == "norm" and m.chain[0].default

    def test_reported_norm_err_is_left_alone(self):
        m = FakeMeasurement([30, 60], [1.0, 0.5])
        m.systematic_norm_err = 0.03
        munge.apply_default_norm_err(m)
        assert m.systematic_norm_err == 0.03 and m.notes == []

    def test_zero_uncertainty_is_unusable(self):
        m = FakeMeasurement([30, 60], [1.0, 0.5], err=[0.01, 0.0])
        assert not munge.has_usable_uncertainties(m)

    def test_all_positive_uncertainties_are_usable(self):
        assert munge.has_usable_uncertainties(FakeMeasurement([30, 60], [1.0, 0.5]))

    def test_unknown_uncertainty_is_unusable(self):
        """A data set with no error column parses with NaN errors, which pass a ``<= 0`` test."""
        m = FakeMeasurement([30, 60], [1.0, 0.5], err=[0.01, np.nan])
        assert not munge.has_usable_uncertainties(m)

    def test_set_without_any_uncertainty_is_dropped_as_such(self):
        m = FakeMeasurement([30, 60, 90], [1.0, 0.5, 0.2], err=[np.nan] * 3)
        assert munge.convert(m, (40, 20), (1, 0)) == munge.NO_UNCERTAINTY_IN_EXFOR

    def test_set_with_some_unknown_uncertainties_is_dropped(self):
        m = FakeMeasurement([30, 60, 90], [1.0, 0.5, 0.2], err=[0.01, np.nan, 0.01])
        assert munge.convert(m, (40, 20), (1, 0)) == "one or more data points carry no uncertainty"

    def test_floor_rejects_unknown_uncertainties(self, monkeypatch):
        """The floor alone (the finite check bypassed): a NaN uncertainty is not above it."""
        monkeypatch.setattr(munge, "has_usable_uncertainties", lambda m: True)
        m = FakeMeasurement([30, 60, 90], [1.0, 0.5, 0.2], err=[0.01, np.nan, 0.01])
        assert "floor" in munge.convert(m, (40, 20), (1, 0), min_err={"dXS/dA": 0.001})


class TestSparsity:
    def test_sparse_distribution_is_flagged(self):
        """Excitation-function data sets unroll into near-empty angular distributions."""
        assert munge.is_too_sparse(FakeMeasurement([30.0], [1.0]), 3)

    def test_dense_distribution_is_not(self):
        m = FakeMeasurement([10.0, 30.0, 60.0, 90.0], [1.0] * 4)
        assert not munge.is_too_sparse(m, 3)


class TestBlankRows:
    """A subentry with two data sets (pointers 1 and 2) whose rows interleave: exfor_tools gives each set every row,
    the other set's rows with a NaN value and a zero error (E1667006, Jon et al. 26Mg(p,n) IAS at 35 MeV)."""

    def test_other_pointers_rows_are_removed_and_noted(self):
        m = FakeMeasurement([0.0, 3.1, 10.4, 15.6, 20.9], [2.7, 2.6, np.nan, 1.1, np.nan],
                            err=[0.075, 0.073, 0.0, 0.047, 0.0])
        assert munge.drop_blank_rows(m) == 2
        np.testing.assert_allclose(m.x, [0.0, 3.1, 15.6])
        np.testing.assert_allclose(m.statistical_err, [0.075, 0.073, 0.047])
        assert m.rows == 3 and len(m.x_err) == 3 and munge.has_usable_uncertainties(m)
        assert m.notes == [] and m.chain[0].kind == "blank"

    def test_a_missing_error_is_not_a_blank_row(self):
        """A value without an error stays, for the uncertainty checks to judge."""
        m = FakeMeasurement([30, 60], [1.0, 0.5], err=[0.01, 0.0])
        assert munge.drop_blank_rows(m) == 0 and m.rows == 2 and m.notes == []
        assert not munge.has_usable_uncertainties(m)


def test_scale_records_its_reason():
    m = FakeMeasurement([30, 60], [1.0, 0.5], err=[0.1, 0.05])
    munge.scale(m, 1000.0, "units mismatch in EXFOR")
    np.testing.assert_allclose(m.y, [1000.0, 500.0])
    np.testing.assert_allclose(m.statistical_err, [100.0, 50.0])
    assert m.chain[0].reason == "units mismatch in EXFOR" and m.notes == []
