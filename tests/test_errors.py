"""Tests for the overall-uncertainty resolver.

The supplement's preference rule is the reason this repo can assemble the KDUQ, CHUQ
and Test corpora without hand-adjudicating every data set, so it is tested directly
on synthetic label sets and on real subentries.
"""

from __future__ import annotations

import pytest

from nn_corpora import errors


class TestCandidateLabels:
    def test_keeps_observable_uncertainties(self):
        labels = ["EN", "ANG-CM", "DATA-CM", "ERR-T", "ERR-1"]
        assert errors.candidate_labels(labels) == ["ERR-T", "ERR-1"]

    @pytest.mark.parametrize("label", ["EN-ERR", "ANG-ERR", "E-LVL-ERR", "E-EXC-ERR"])
    def test_drops_independent_variable_uncertainties(self, label):
        """These qualify the energy or angle, not the observable."""
        assert errors.candidate_labels(["DATA", label, "DATA-ERR"]) == ["DATA-ERR"]

    def test_keeps_monitor_and_beam_uncertainties(self):
        """MONIT-ERR and POL-BM-ERR reach the parser, so the resolver must rank them."""
        assert errors.candidate_labels(["DATA-ERR1", "MONIT-ERR", "POL-BM-ERR"]) == [
            "DATA-ERR1", "MONIT-ERR", "POL-BM-ERR",
        ]


class TestPreferenceOrder:
    def test_err_t_wins_over_partial_errors(self):
        """The case that motivates the rule: 30463008, the first KDUQ row."""
        a = errors.resolve("30463008", ["ERR-1", "ERR-2", "ERR-3", "EN", "EN-ERR",
                                        "ANG-CM", "DATA-CM", "ERR-T"])
        assert a.resolved
        assert a.chosen == ["ERR-T"]
        assert a.treatment == "independent"

    @pytest.mark.parametrize(
        "labels,expected",
        [
            (["ERR-T", "DATA-ERR", "ERR-S", "ERR-DIG", "ERR-SYS"], ["ERR-T"]),
            (["DATA-ERR", "ERR-S", "ERR-DIG", "ERR-SYS"], ["DATA-ERR"]),
            (["ERR-S", "ERR-DIG", "ERR-SYS"], ["ERR-S"]),
            (["ERR-DIG", "ERR-SYS"], ["ERR-DIG"]),
            (["ERR-SYS"], ["ERR-SYS"]),
        ],
    )
    def test_full_preference_chain(self, labels, expected):
        assert errors.resolve("X", labels).chosen == expected

    def test_asymmetric_pair_is_averaged(self):
        """(+DATA-ERR + -DATA-ERR)/2, per the supplement."""
        a = errors.resolve("X", ["+DATA-ERR", "-DATA-ERR"])
        assert a.chosen == ["+DATA-ERR", "-DATA-ERR"]
        assert a.treatment == "average"

    def test_asymmetric_pair_loses_to_err_t(self):
        a = errors.resolve("X", ["+DATA-ERR", "-DATA-ERR", "ERR-T"])
        assert a.chosen == ["ERR-T"]

    def test_lone_asymmetric_column_is_not_averaged(self):
        """A "+DATA-ERR" with no partner is not the supplement's averaging case."""
        a = errors.resolve("X", ["+DATA-ERR", "ERR-S"])
        assert a.chosen == ["ERR-S"]

    def test_numbered_partial_errors_combine_in_quadrature(self):
        """The CHUQ treatment of the Ferrer (n,n) data sets."""
        a = errors.resolve("X", ["DATA-ERR1", "DATA-ERR2", "MONIT-ERR"])
        assert a.chosen == ["DATA-ERR1", "DATA-ERR2"]
        assert a.treatment == "independent"
        assert a.rule == "quadrature:DATA-ERRn"

    def test_numbered_partials_lose_to_named_total(self):
        a = errors.resolve("X", ["DATA-ERR1", "DATA-ERR2", "ERR-T"])
        assert a.chosen == ["ERR-T"]


class TestUnresolved:
    def test_no_uncertainty_column(self):
        a = errors.resolve("X", ["EN", "ANG-CM", "DATA-CM"])
        assert not a.resolved and a.rule == "no-uncertainty"

    def test_unrecognised_partial_errors(self):
        """ERR-1/ERR-2 carry no standard meaning; these need an explicit override."""
        a = errors.resolve("X", ["ERR-1", "ERR-2"])
        assert not a.resolved and a.rule == "unrecognised"

    def test_unresolved_assignment_selects_nothing(self):
        a = errors.resolve("X", ["ERR-1", "ERR-2"])
        assert a.parsing_kwargs["statistical_err_labels"] == []


class TestRepeatedColumns:
    """A repeated label means partial uncertainties split across columns.

    The CHUQ notes for the Mellema (n,n) data sets: "the first and second DATA-ERR
    columns listed errors in percent and in absolute units, respectively. The first
    column contained mostly 'null' values ... we converted the percent errors that did
    exist in the first DATA-ERR column into absolute units, then merged the two columns
    into one absolute DATA-ERR column." Nulls parse as zero, so quadrature is that merge.
    """

    def test_both_occurrences_are_taken(self):
        a = errors.resolve("X", ["DATA-ERR", "DATA-ERR"])
        assert a.resolved
        assert a.chosen == ["DATA-ERR", "DATA-ERR"]
        assert a.treatment == "independent"
        assert a.rule.endswith(":merged")

    def test_unrepeated_label_is_not_marked_merged(self):
        assert not errors.resolve("X", ["DATA-ERR"]).rule.endswith(":merged")

    def test_repeat_does_not_override_preference(self):
        a = errors.resolve("X", ["DATA-ERR", "DATA-ERR", "ERR-T"])
        assert a.chosen == ["ERR-T"]


def test_parsing_kwargs_shape():
    """systematic_err_labels is empty by design: one overall uncertainty per datum."""
    kwargs = errors.resolve("X", ["ERR-T", "ERR-SYS"]).parsing_kwargs
    assert kwargs == {
        "statistical_err_labels": ["ERR-T"],
        "statistical_err_treatment": "independent",
        "systematic_err_labels": [],
    }



class _DataSet:
    def __init__(self, labels, units):
        self.labels, self.units = labels, units


def test_a_layout_without_errors_does_not_prevail(monkeypatch):
    """14452: one subentry gives ERR-1, ERR-2 (per cent) and ERR-T, seven give no uncertainty; the entry reads with
    ERR-T, which applies where it is present."""
    with_errors = _DataSet(["EN", "ERR-1", "ERR-2", "ANG", "DATA", "ERR-T"], ["MEV", "PER-CENT", "PER-CENT", "ADEG",
                                                                              "MB/SR", "MB/SR"])
    bare = _DataSet(["EN", "ANG", "DATA"], ["MEV", "ADEG", "MB/SR"])
    blocks = {("E", f"E00{i}", " "): ds for i, ds in enumerate([with_errors] + [bare] * 7)}
    monkeypatch.setattr(errors, "entry_data_sets", lambda entry: blocks)
    a = errors.resolve_entry("E")
    assert a.resolved and a.chosen == ["ERR-T"]
    monkeypatch.setattr(errors, "entry_data_sets", lambda entry: {k: bare for k in blocks})
    assert errors.resolve_entry("E").rule == "no-uncertainty"

@pytest.mark.slow
class TestAgainstDatabase:
    @pytest.mark.parametrize(
        "entry,subentry,pointer,chosen",
        [
            ("30463", "30463008", "", ["ERR-T"]),
            ("O0032", "O0032002", "S", ["ERR-S"]),
            ("13753", "13753010", "", ["ERR-S"]),
            ("D0314", "D0314002", "", ["DATA-ERR"]),
        ],
    )
    def test_real_subentries(self, entry, subentry, pointer, chosen):
        assert errors.resolve_subentry(entry, subentry, pointer).chosen == chosen

    def test_pointer_selects_a_block(self):
        """O0032002 carries the cross section under S and the analyzing power under A."""
        for pointer in ("S", "A"):
            blocks = errors.data_sets_for("O0032", "O0032002", pointer)
            assert {k[2].strip() for k in blocks} == {pointer}

    def test_absent_pointer_falls_back_to_all_blocks(self):
        """O0208006 carried pointers 1 and 2 in the supplement, but none in 2025."""
        blocks = errors.data_sets_for("O0208", "O0208006", "1")
        assert blocks and {k[2].strip() for k in blocks} == {""}

    def test_14452_reads_where_err_t_is_given(self):
        """n + 12C (entry 14452): 14452002 gives ERR-T beside the partial ERR-1 and ERR-2; 14452003-009 give no
        uncertainty. The entry reads as a whole: 14452002 with ERR-T, the others with none."""
        import numpy as np
        from exfor_tools import ExforEntry
        from exfor_tools.reaction import Reaction

        a = errors.resolve_entry("14452")
        assert a.chosen == ["ERR-T"]
        e = ExforEntry("14452", Reaction(target=(12, 6), projectile=(1, 0), process="EL"), "dXS/dA",
                       Einc_range=(0, 200), elastic_only=True, parsing_kwargs=a.parsing_kwargs,
                       filter_kwargs={"min_num_pts": 1, "allow_cos": True, "filter_lab_angle": False})
        assert not e.failed_parses
        finite = {m.subentry: bool(np.all(np.isfinite(m.statistical_err))) for m in e.measurements}
        assert finite.pop("14452002") and finite and not any(finite.values())

    def test_missing_subentry_is_reported_not_raised(self):
        a = errors.resolve_subentry("13585", "13585002", "")
        assert not a.resolved and a.rule == "missing"


class TestConvertibleUnits:
    """An error column whose units cannot be converted to the values' is the error of another quantity; exfor_tools
    (v1.4) does not read it, so it is not a candidate."""

    LABELS = ["EN", "ERR-2", "ASSUM1", "ASSUM1-ERR", "ANG-CM", "DATA-CM", "ERR-T", "ERR-S", "ERR-1"]
    UNITS = ["MEV", "PER-CENT", "MB", "MB", "ADEG", "MB/SR", "MB/SR", "PER-CENT", "MB/SR"]

    def test_unconvertible_column_is_not_a_candidate(self):
        """22847002: ASSUM1-ERR, the error of an assumed integrated cross section in MB, beside values in MB/SR."""
        assert errors.candidate_labels(self.LABELS, self.UNITS) == ["ERR-2", "ERR-T", "ERR-S", "ERR-1"]
        assert "ASSUM1-ERR" in errors.candidate_labels(self.LABELS)

    @pytest.mark.parametrize("unit,data_unit,ok", [
        ("PER-CENT", "MB/SR", True), ("B/SR", "MB/SR", True), ("MB", "MB/SR", False), ("MB", "B", True),
        ("NO-DIM", "NO-DIM", True), ("MB/SR", "NO-DIM", False), ("no-dim", "NO-DIM", True), ("CM", "CM", True), ("MB", "CM", False),
    ])
    def test_convertible(self, unit, data_unit, ok):
        assert errors.convertible(unit, data_unit) is ok

    def test_resolve_uses_the_units(self):
        """An ERR-T in units the values cannot take is not the preferred column."""
        assert errors.resolve("X", ["DATA", "ERR-T", "ERR-S"], ["MB/SR", "MB", "PER-CENT"]).chosen == ["ERR-S"]


@pytest.mark.slow
def test_22847002_point_error_is_the_authors_full_budget():
    """n + 12C at 96 MeV (Klug et al.): exfor_tools reads EXFOR's ERR-T (ASSUM1-ERR, in MB, is not an error of the
    values); the Read's column rule makes each point's error ERR-T (+) ERR-1 (angle uncertainty), which exceeds ERR-T
    at 8 of 22 angles, and the normalisation ERR-2 (+) ERR-3; the record is kept."""
    import numpy as np
    from exfor_tools import ExforEntry
    from exfor_tools.reaction import Reaction

    from nn_corpora import author_errors, elm_light

    ds = next(iter(errors.data_sets_for("22847", "22847002").values()))
    assert errors.candidate_labels(ds.labels, ds.units) == ["ERR-2", "ERR-3", "ERR-T", "ERR-S", "ERR-1"]
    col = {lab: np.array([np.nan if r[i] is None else r[i] for r in ds.data], dtype=float) * 1e-3
           for i, lab in enumerate(ds.labels) if lab in ("ANG-CM", "ERR-T", "ERR-1")}
    order = np.argsort(col["ANG-CM"], kind="stable")
    err_t, err_1 = col["ERR-T"][order], np.nan_to_num(col["ERR-1"][order])
    e = ExforEntry("22847", Reaction(target=(12, 6), projectile=(1, 0), process="el"), "dXS/dA",
                   Einc_range=(0.0, 200.0), elastic_only=True,
                   filter_kwargs={"min_num_pts": 5, "allow_cos": True, "filter_lab_angle": False},
                   parsing_kwargs={"statistical_err_labels": ["ERR-T"], "statistical_err_treatment": "independent",
                                   "systematic_err_labels": []})
    m = next(m for m in e.measurements if m.subentry == "22847002")
    np.testing.assert_allclose(m.statistical_err, err_t)
    assert int(np.sum(err_t < err_1)) == 8 and m.rows == 22
    rule = author_errors.read(m)
    assert rule is not None and rule["rule"] == "columns" and rule["reader"] == []
    np.testing.assert_allclose(m.statistical_err, np.hypot(err_t, err_1))
    assert m.systematic_norm_err == pytest.approx(np.hypot(0.03, 0.01))
    assert ("22847002", 96.0) not in elm_light.BELOW_AUTHOR_DROPS
