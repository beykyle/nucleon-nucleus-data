"""EXFOR FLAG values that mark separate runs (nn_corpora.flags, spec/flags.csv) and the Split of a data set into its
runs: angular measurements (elm_curate.split_runs), integral sets (integral_curate.split_runs), the record identity
(subentry + pointer + run), the ledger, and the shared normalisation group of the runs."""
import json

import numpy as np
import pytest

from nn_corpora import elm_curate, exclusions, flags, munge, serialize
from nn_corpora import integral_curate as ic
from nn_corpora import norm_groups as NG
from nn_corpora.chain import Chain, Points, Read, Split, measurement_points


def _table(tmp_path, text):
    p = tmp_path / "flags.csv"
    p.write_text("subentry,flag,kind,reason\n" + text)
    return flags.parse(p)


# --------------------------------------------------------------------------------------------------------------------
# the table
# --------------------------------------------------------------------------------------------------------------------

def test_the_table_holds_the_decisions():
    t = flags.table()
    kinds = lambda s: {k: r.kind for k, r in t[s].items()}  # noqa: E731
    for s in ("10277005", "10277009"):
        assert kinds(s) == {1.0: "run", 2.0: "run", 3.0: "run"}
    for s in ("12944002", "13194002", "22113003", "C0057002", "F1100002", "O0330002", "22284003", "12928069",
              "20220002", "O0741003", "O0741008", "O0741015", "O0741016"):
        assert set(kinds(s).values()) == {"run"}, s
    assert kinds("F1013003") == {1.0: "run", 2.0: "run", 3.0: "run"}          # "from excitation curves": a run
    for s in ("41752002", "O0124002", "O0124004", "O0492003", "D0049008", "D0049023", "D0049024"):
        assert set(kinds(s).values()) == {"keep"}, s                          # no split
    assert not any(r.kind == "drop" for rows in t.values() for r in rows.values())
    assert "41752002" not in flags.split_subentries() and "10277005" in flags.split_subentries()
    for rows in t.values():
        for r in rows.values():
            assert r.reason and not any(w in r.reason for w in ("Kyle", "census", ".pdf", "/mnt", "2026"))


def test_the_table_refuses_an_unknown_kind_or_a_repeated_row(tmp_path):
    with pytest.raises(ValueError, match="kind"):
        _table(tmp_path, "X0000002,1,split,why\n")
    with pytest.raises(ValueError, match="twice"):
        _table(tmp_path, "X0000002,1,run,why\nX0000002,1.0,keep,why\n")
    with pytest.raises(ValueError, match="no reason"):
        _table(tmp_path, "X0000002,1,run,\n")


# --------------------------------------------------------------------------------------------------------------------
# the runs of a data set
# --------------------------------------------------------------------------------------------------------------------

def test_runs_main_first_and_keep_flags_stay_in_the_main_run(tmp_path):
    t = _table(tmp_path, "X0000002,1,run,first series\nX0000002,2,run,second series\nX0000002,5,keep,an average\n")
    flag = np.array([np.nan, 1.0, 2.0, 1.0, 5.0, np.nan])
    parts = flags.runs("X0000002", flag, t)
    assert [r for r, _ in parts] == ["main", "1", "2"]
    p = Points(np.arange(6.0), np.ones(6), np.full(6, 0.1), 0.05, {"flag": flag})
    got = {r: steps[-1].apply(p) for r, steps in parts}
    np.testing.assert_array_equal(got["main"].x, [0.0, 4.0, 5.0])
    np.testing.assert_array_equal(got["1"].x, [1.0, 3.0])
    np.testing.assert_array_equal(got["2"].x, [2.0])
    assert sum(q.n for q in got.values()) == p.n                       # points in = points out
    assert parts[1][1][-1].reason == "first series" and parts[0][1][-1].reason == flags.MAIN_REASON


def test_runs_only_for_split_subentries_with_a_flag_column(tmp_path):
    t = _table(tmp_path, "X0000002,1,keep,an average\nX0000003,1,run,a series\n")
    assert flags.runs("X0000002", np.array([1.0, np.nan]), t) is None   # keep only
    assert flags.runs("X0000003", None, t) is None                     # no FLAG column
    assert flags.runs("X0000004", np.array([1.0]), t) is None          # not in the table
    (only,) = flags.runs("X0000003", np.array([1.0, 1.0]), t)           # one run present: still labelled
    assert only[0] == "1" and only[1][-1].removed == []


def test_drop_flags_are_removed_before_the_split(tmp_path):
    t = _table(tmp_path, "X0000002,1,run,a series\nX0000002,9,drop,not measured\n")
    flag = np.array([np.nan, 9.0, 1.0, 9.0])
    parts = dict(flags.runs("X0000002", flag, t))
    p = Points(np.arange(4.0), np.ones(4), np.full(4, 0.1), 0.0, {"flag": flag})
    for steps in parts.values():
        assert steps[0].op == "drop" and steps[0].kind == "flag" and steps[0].removed == [1, 3]
    np.testing.assert_array_equal(Chain(parts["main"]).run(p).x, [0.0])
    np.testing.assert_array_equal(Chain(parts["1"]).run(p).x, [2.0])


def test_duplicates_are_whole_identical_rows_only():
    p = Points([1.0, 1.0, 1.0, 2.0], [5.0, 5.0, 6.0, 7.0], [0.1, 0.1, 0.1, 0.1], 0.0,
               {"flag": np.array([1.0, 1.0, 1.0, np.nan])})
    d = flags.duplicates(p)
    assert d.removed == [1] and d.kind == "duplicate"                  # the repeated angle with another value stays
    assert flags.duplicates(p.take([0, 2, 3])) is None


# --------------------------------------------------------------------------------------------------------------------
# angular measurements
# --------------------------------------------------------------------------------------------------------------------

def _measurement(flag, x=None):
    from exfor_tools.distribution import AngularDistribution

    n = len(flag)
    x = np.linspace(20.0, 160.0, n) if x is None else np.asarray(x, dtype=float)
    m = AngularDistribution(14.0, 0.0, "MeV", 0.0, 0.0, "MeV", "X0000002", "dXS/dA", "CM-degrees", "b/sr",
                            x, np.zeros(n), np.linspace(1.0, 0.1, n), np.full(n, 0.05), 0.05, 0.0,
                            flag=np.asarray(flag, dtype=float))
    m.flag_notes = {1.0: "first series", 2.0: "second series"}
    m.y_frame, m.y_label = "CM", "DATA-CM"
    m.chain = Chain([Read(source="test", args={"subentry": "X0000002"})])
    return m


@pytest.fixture
def table(tmp_path, monkeypatch):
    t = _table(tmp_path, "X0000002,1,run,first series\nX0000002,2,run,second series\n")
    monkeypatch.setattr(flags, "table", lambda path=None: t)
    return t


def test_an_angular_measurement_becomes_one_record_per_run(table):
    m = _measurement([1.0, 2.0, 1.0, 2.0, 1.0, 2.0, np.nan])
    parent = measurement_points(m)
    result = elm_curate.ElmSectorResult("elastic_diff_xs")
    parts = elm_curate.split_runs(m, result)
    assert [p.run for p in parts] == ["main", "1", "2"] and [p.rows for p in parts] == [1, 3, 3]
    for p in parts:                                   # the chain: the parent's Read, then the run's Split
        assert [s.op for s in p.chain] == ["read", "split"] and p.chain[1].run == p.run
        replay = Chain(p.chain[1:]).run(parent)
        np.testing.assert_array_equal(replay.x, p.x)
        np.testing.assert_array_equal(replay.aligned["flag"], p.flag)
    assert [s.op for s in m.chain] == ["read"]        # the parent is left as it was
    assert exclusions.LEDGER[("elm", "elastic_diff_xs")]["split"] == 2
    # a run below the minimum points is kept: the rule is the parent's; the uncertainty rules are each run's
    assert munge.convert(parts[0], (40, 20), (1, 0), min_points=0) is None
    rec = serialize.to_record(parts[1], corpus="elm", sector="elastic_diff_xs", projectile="neutron",
                              target=(40, 20)).payload
    assert rec["run"] == "1" and rec["data"]["flag"] == [1.0, 1.0, 1.0]
    assert exclusions.measurement_identity(parts[2])["run"] == "2"
    exclusions.LEDGER.clear()


def test_a_measurement_below_the_minimum_angles_is_not_split(table):
    result = elm_curate.ElmSectorResult("elastic_diff_xs")
    m = _measurement([1.0, 2.0, 1.0, 2.0])
    assert elm_curate.split_runs(m, result, min_points=5) == [m]
    m = _measurement([1.0, 2.0, 1.0, 2.0, 1.0, 2.0], x=[20, 20, 40, 40, 60, 60])
    assert elm_curate.split_runs(m, result, min_points=5, min_distinct_angles=5) == [m]
    assert len(elm_curate.split_runs(m, result, min_points=5, min_distinct_angles=3)) == 2
    exclusions.LEDGER.clear()


def test_whole_repeated_rows_of_a_run_are_removed(table):
    from exfor_tools.distribution import AngularDistribution

    m = AngularDistribution(14.0, 0.0, "MeV", 0.0, 0.0, "MeV", "X0000002", "dXS/dA", "CM-degrees", "b/sr",
                            np.array([20.0, 20.0, 20.0, 40.0, 60.0]), np.zeros(5), np.array([1.0, 1.0, 1.1, 0.5, 0.2]),
                            np.full(5, 0.05), 0.05, 0.0, flag=np.array([1.0, 1.0, 1.0, 1.0, 2.0]))
    m.chain = Chain([Read(source="test", args={})])
    one, two = elm_curate.split_runs(m, elm_curate.ElmSectorResult("elastic_diff_xs"), min_points=0)
    np.testing.assert_array_equal(one.y, [1.0, 1.1, 0.5])
    assert [s.op for s in one.chain] == ["read", "split", "drop"] and one.chain[-1].kind == "duplicate"
    exclusions.LEDGER.clear()


# --------------------------------------------------------------------------------------------------------------------
# integral sets
# --------------------------------------------------------------------------------------------------------------------

def _set(flag):
    n = len(flag)
    s = ic.IntegralSet("proton_reaction", "X0000", "X0000002", "", (40, 20), "P,R", ("SIG",),
                       x=np.linspace(9.9, 10.2, n), x_err=np.zeros(n), y=np.linspace(0.6, 0.7, n),
                       flag=np.asarray(flag, dtype=float))
    s.y_err, s.norm_err, s.file_target = np.full(n, 0.02), 0.05, (40, 20)
    s.composition = {"kind": "isotopic", "isotopes": [[40, 20, 1.0]]}
    s.chain = Chain([Read(source="integral_set", args={})])
    s.ledger = "elm"
    return s


def test_an_integral_set_becomes_one_set_per_run(table):
    r = ic.IntegralResult("proton_reaction", sets=[_set([1.0, 2.0])])
    ic.split_runs(r)
    assert [s.run for s in r.sets] == ["1", "2"] and [s.n for s in r.sets] == [1, 1]
    recs = [ic._record(s).payload for s in r.sets]
    assert [p["run"] for p in recs] == ["1", "2"]
    assert [[st["op"] for st in p["chain"]] for p in recs] == [["read", "split"]] * 2
    assert recs[0]["norm_group"] == recs[1]["norm_group"] == "X0000"   # the subentry's group, shared
    assert ic.set_identity(r.sets[1])["run"] == "2"
    assert exclusions.LEDGER[("elm", "proton_reaction")]["split"] == 1
    exclusions.LEDGER.clear()


def test_the_ledger_balances_with_split_records():
    section = {"read": 3, "split": 2, "written": 4, "combined": 0, "excluded": [{"chain": []}]}
    assert exclusions.balance(section) == 0


# --------------------------------------------------------------------------------------------------------------------
# normalisation: the runs of a subentry share its group
# --------------------------------------------------------------------------------------------------------------------

def test_the_runs_of_a_subentry_share_its_normalisation_group(tmp_path):
    def rec(run, E):
        return {"EXFORAccessionNumber": "77777002", "energy": E, "run": run, "target": "Mo-92",
                "sector": "elastic_diff_xs", "data": {"x": [10.0], "y": [1.0], "y_err": [0.1],
                                                       "systematic_normalization_error": 0.05}}
    d = tmp_path / "elm" / "elastic_diff_xs"
    d.mkdir(parents=True)
    (d / "Mo_92.json").write_text(json.dumps([rec("1", 1.0), rec("2", 1.0), rec("1", 2.0)]))
    NG.apply(tmp_path, "elm", ref=lambda entry, sub: "J,PR,1,2,1970", overrides={})
    out = json.loads((d / "Mo_92.json").read_text())
    assert {r["norm_group"] for r in out} == {"77777002"}
    assert all(r["normalization_components"] == out[0]["normalization_components"] for r in out)
