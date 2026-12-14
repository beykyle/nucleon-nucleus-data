"""Unit tests of nn_corpora.chain: every step applies, round-trips through its dict, and (if invertible) undoes."""

import json

import numpy as np
import pytest

from nn_corpora import chain as C


def pts(n=6):
    x = np.linspace(20.0, 150.0, n)
    y = np.linspace(1.0, 0.1, n)
    return C.Points(x, y, 0.01 + 0.05 * y, 0.05, {"x_err": np.full(n, 0.5)})


def same(a, b, rtol=1e-12):
    np.testing.assert_allclose(a.x, b.x, rtol=rtol)
    np.testing.assert_allclose(a.y, b.y, rtol=rtol)
    np.testing.assert_allclose(a.y_err, b.y_err, rtol=rtol)
    assert a.norm == pytest.approx(b.norm)


INVERTIBLE = [
    C.Sort(order=[5, 4, 3, 2, 1, 0], key="x descending"),
    C.Scale(factor=1e-3, units="mb/sr → b/sr"),
    C.Scale(factor=10.0, idx=[2], errors=False, reason="mistranscribed point"),
    C.Frame(E=10.0, target=[40, 20], projectile=[1, 1], values=True),
    C.Frame(E=30.0, target=[48, 20], projectile=[1, 1], ejectile=[1, 0], residual=[48, 21], Ex=7.17),
    C.Frame(kind="relabel"),
    C.Frame(kind="inverse_to_forward", target=[12, 6]),
    C.Ratio(E=30.0, target=[208, 82], projectile=[1, 1]),
    C.Norm(to=0.08, before=0.05, reason="author"),
    C.Norm(to=0.05, before=0.0, default=True),
]


@pytest.mark.parametrize("step", INVERTIBLE, ids=lambda s: s.op + ":" + str(s))
def test_apply_then_undo(step):
    p = pts()
    if isinstance(step, C.Norm):
        p.norm = step.before
    same(step.undo(step.apply(p)), p, rtol=1e-12)


def error_steps(p):
    i = [1, 3]
    yield C.ErrorSet(idx=i, values=[0.2, 0.3], before=p.y_err[i].tolist(), reason="paper")
    yield C.ErrorAdd(idx=i, frac=0.1, before=p.y_err[i].tolist())
    yield C.ErrorAdd(idx=i, added=[0.01, 0.02], before=p.y_err[i].tolist())
    floor = 0.2 * np.abs(p.y)
    j = np.flatnonzero(p.y_err < floor)
    yield C.ErrorFloor(frac=0.2, idx=j.tolist(), before=p.y_err[j].tolist())
    v = 0.1 * p.y
    yield C.AddModel(values=v.tolist(), err_frac=0.3, model="TALYS CE", before=p.y_err.tolist())


def test_error_steps_undo_exactly():
    p = pts()
    for step in error_steps(p):
        q = step.apply(p)
        assert not np.array_equal(q.y_err, p.y_err)
        back = step.undo(q)
        np.testing.assert_array_equal(back.y_err, p.y_err)  # exact: the step stores what it replaced
        np.testing.assert_allclose(back.y, p.y, rtol=1e-15)


def test_floor_raises_only_below():
    p = pts()
    s = C.ErrorFloor(frac=0.2)
    q = s.apply(p)
    assert np.all(q.y_err >= 0.2 * np.abs(p.y))
    assert np.all((q.y_err == p.y_err) | (p.y_err < 0.2 * np.abs(p.y)))


def test_drop_and_window():
    p = pts()
    d = C.Drop(removed=[0, 4], kind="angle", limit=1.0)
    q = d.apply(p)
    assert q.n == 4 and q.aligned["x_err"].size == 4
    np.testing.assert_array_equal(q.x, np.delete(p.x, [0, 4]))
    with pytest.raises(TypeError):
        d.undo(q)
    w = C.Window(lo=30.0, hi=120.0, removed=C.Window.removed_by(p.x, 30.0, 120.0))
    q = w.apply(p)
    assert np.all((q.x >= 30) & (q.x <= 120))
    assert str(w) == "window 30–120 MeV"
    assert str(C.Window(lo=2.0, removed=[])) == "window ≥ 2 MeV"


def test_frame_lab_to_cm_matches_kinematics():
    from nn_corpora import kinematics as kin

    p = pts()
    s = C.Frame(E=10.0, target=[40, 20], projectile=[1, 1], values=True)
    q = s.apply(p)
    ft = kin.frame_transform((40, 20), (1, 1), 10.0)
    np.testing.assert_array_equal(q.x, kin.lab_to_cm_angle(p.x, ft))
    np.testing.assert_array_equal(q.y, p.y * kin.dOmega_lab_dOmega_cm(q.x, ft))


def test_round_matches_pandas_writer():
    import pandas as pd

    p = C.Points([24.60084081951234, 1.2345678e-7], [1.0 / 3.0, 2.0], [1e-12, 0.1], 0.05)
    q = C.Round().apply(p)
    ref = json.loads(pd.DataFrame([{"d": {"x": p.x.tolist()}}]).to_json(orient="records"))[0]["d"]["x"]
    assert q.x.tolist() == ref
    assert q.x[0] == 24.6008408195


@pytest.mark.parametrize("step", INVERTIBLE + list(error_steps(pts())) + [
    C.Drop(removed=[1]), C.Window(lo=1.0, hi=None, removed=[]), C.Round(),
    C.Read(source="exfor_entry", args={"entry": "12345", "subentry": "12345002", "rank": 0}),
    C.Combine(how="merge", inputs=[[{"op": "read", "args": {"subentry": "1"}}], [{"op": "read", "args": {"subentry": "2"}}]]),
], ids=lambda s: s.op)
def test_dict_round_trip(step):
    d = step.to_dict()
    text = json.dumps(d)
    back = C.Step.from_dict(json.loads(text))
    assert back == step or back.to_dict() == d
    assert type(back) is type(step)
    assert str(back) == str(step)


def test_to_dict_omits_defaults():
    assert C.Ratio(E=1.0, target=[1, 1], projectile=[1, 1]).to_dict() == {
        "op": "ratio", "E": 1.0, "target": [1, 1], "projectile": [1, 1]}
    d = C.Scale(factor=2.0).to_dict()
    assert d == {"op": "scale", "factor": 2.0}


def test_norm_default_is_a_conversion():
    assert C.Norm(to=0.05, default=True).stage == "convert"
    assert C.Norm(to=0.05).stage == "curate"


def test_chain_record_run_describe_json():
    p = pts()
    ch = C.Chain()
    q = ch.record(C.Frame(E=10.0, target=[40, 20], projectile=[1, 1]), p)
    q = ch.record(C.Drop(removed=[0], kind="point", reason="why"), q)
    q = ch.record(C.ErrorFloor(frac=0.02, idx=[], before=[]), q)
    same(ch.run(p), q)
    back = C.Chain.from_json(json.loads(json.dumps(ch.to_json())))
    same(back.run(p), q)
    assert ch.describe() == ["drop 1 pt (single points): why", "error floor 2 % (0 pt raised)"]
    assert C.Chain(ch[2:]).undo(q).n == q.n


def test_apply_to_payload_rewrites_only_changed_arrays():
    payload = {"data": {"x": [1.0, 2.0], "y": [1.0, 2.0], "y_err": [0.001, 0.5], "x_err": [0.1, 0.1],
                        "systematic_normalization_error": 0.05}}
    x_before = payload["data"]["x"]
    C.apply_to_payload(payload, C.ErrorFloor(frac=0.02, idx=[0], before=[0.001]))
    assert payload["data"]["x"] is x_before
    assert payload["data"]["y_err"] == [0.02, 0.5]
    assert payload["chain"] == [{"op": "error_floor", "frac": 0.02, "idx": "0", "before": [0.001]}]


def test_combine_merge_replays_inputs():
    C.READERS["test"] = lambda x, y: C.Points(x, y, [0.1] * len(x), 0.05, {"x_err": np.zeros(len(x))})
    a = C.Chain([C.Read(source="test", args={"x": [10.0, 30.0], "y": [1.0, 3.0]})])
    b = C.Chain([C.Read(source="test", args={"x": [20.0, 30.0], "y": [2.0, 4.0]}), C.Scale(factor=2.0)])
    q = C.Combine(inputs=[a.to_json(), b.to_json()]).apply()
    assert q.x.tolist() == [10.0, 20.0, 30.0, 30.0] and q.y.tolist() == [1.0, 4.0, 3.0, 8.0]
    assert q.aligned["x_err"].size == 4
    del C.READERS["test"]


def test_combine_average_weighted_mean_on_common_points():
    a = C.Points([1.0, 2.0, 3.0], [10.0, 20.0, 30.0], [1.0, 1.0, 1.0], 0.05)
    b = C.Points([2.0, 3.0], [22.0, 30.0], [2.0, 1.0], 0.05)
    q, keep = C.Combine.average([a, b])
    assert keep.tolist() == [False, True, True] and q.x.tolist() == [2.0, 3.0]
    np.testing.assert_allclose(q.y, [(20 + 22 / 4) / 1.25, 30.0])
    np.testing.assert_allclose(q.aligned["y_err_stat"], [1 / np.sqrt(1.25), 1 / np.sqrt(2)])
    np.testing.assert_allclose(q.aligned["y_err_sys_point"], [1.0, 0.0])
    np.testing.assert_allclose(q.y_err, np.hypot(q.aligned["y_err_stat"], q.aligned["y_err_sys_point"]))


def test_combine_replace_keeps_norm_not_the_replaced_points_arrays():
    C.READERS["test"] = lambda: C.Points([5.0, 6.0, 7.0], [1.0, 2.0, 3.0], [0.1, 0.2, 0.3])
    p = C.Points([5.0, 6.0], [9.0, 9.0], [9.0, 9.0], 0.07, {"x_err": np.zeros(2)})
    q = C.Combine(how="replace", inputs=[[C.Read(source="test").to_dict()]]).apply(p)
    assert q.y.tolist() == [1.0, 2.0, 3.0] and q.norm == 0.07 and q.aligned == {}
    del C.READERS["test"]


@pytest.mark.parametrize("idx", [[], [5], [0, 1, 2, 3, 7, 9, 10], [3, 2, 1], [5, 4, 3, 7, 8, 9, 1], list(range(801, 2047)), list(range(2579, -1, -1))])
def test_index_runs_round_trip(idx):
    assert C.unruns(C.runs(idx)) == idx


def test_index_fields_written_as_runs():
    d = C.Window(lo=2.0, removed=list(range(10)) + [12]).to_dict()
    assert d["removed"] == "0-9,12"
    assert C.Step.from_dict(d).removed == list(range(10)) + [12]


def test_descending_runs():
    assert C.runs([5, 4, 3, 2, 9, 10]) == "5-2,9-10"


def test_read_args_the_record_holds_are_left_out_and_put_back():
    read = C.Read(args={"entry": "O0123", "subentry": "O0123002", "E": 30.0, "quantity": "dXS/dA", "rank": 0})
    rec = {"EXFORAccessionNumber": "O0123002", "energy": 30.0, "chain": [read.to_dict(), {"op": "round"}]}
    slim = C.slim_reads(rec)
    assert slim[0]["args"] == {"quantity": "dXS/dA", "rank": 0} and slim[1] == {"op": "round"}
    assert C.chain_of({**rec, "chain": slim})[0].args == read.args
    rec2 = {**rec, "energy": 30.000000001}  # not the Read's energy: kept
    assert C.slim_reads(rec2)[0]["args"]["E"] == 30.0


def test_records_written_one_step_per_line():
    from nn_corpora import serialize

    rec = {"EXFORAccessionNumber": "O0123002", "energy": 30.0, "data": {"x": [1.0, 2.0]},
           "chain": [C.Read(args={"subentry": "O0123002", "rank": 0}).to_dict(), {"op": "round"}]}
    for sector in ("elastic", "neutron_total"):
        text = serialize.dumps_records([rec], sector)
        lines = [ln.strip() for ln in text.splitlines()]
        assert '{"op": "read", "args": {"rank": 0}},' in lines
        assert '{"op": "round"}' in lines
        assert json.loads(text)[0]["chain"][1] == {"op": "round"}


def _rec(y, e, steps, norm=0.05):
    return {"EXFORAccessionNumber": "X0000002", "data": {"x": list(range(len(y))), "y": list(y), "y_err": list(e),
                                                         "systematic_normalization_error": norm},
            "chain": [s.to_dict() for s in steps]}


def test_schema_v2_helpers_read_the_history_from_the_chain():
    """The fields schema v1 copied from the chain (y_err_before_floor, y_measured, y_err_before_compound,
    compound_elastic, y_err_before_added_error, norm_err_source) come back from the steps."""
    p0 = C.Points(x=np.array([1.0, 2.0]), y=np.array([1.0, 2.0]), y_err=np.array([0.001, 0.1]), norm=0.0)
    steps = [C.Norm(to=0.05, before=0.0, default=True, reason="none reported"),
             C.ErrorAdd(idx=[0, 1], frac=0.1, before=[0.001, 0.1], reason="allowance"),
             C.ErrorFloor(frac=0.2, idx=[0], before=[float(np.hypot(0.001, 0.1))], reason="floor"),
             C.AddModel(values=[0.5, 0.25], sign=-1.0, err_frac=0.3, before=[0.2, float(np.hypot(0.1, 0.2))],
                        model="TALYS", reason="direct")]
    p = p0
    for s in steps:
        p = s.apply(p)
    rec = _rec(p.y, p.y_err, steps)
    assert C.compound_elastic(rec) == pytest.approx([0.5, 0.25])
    m = C.measured(rec)
    assert m.y == pytest.approx([1.0, 2.0]) and m.y_err == pytest.approx([0.2, np.hypot(0.1, 0.2)])
    assert C.pre_floor_errors(rec) == pytest.approx([np.hypot(0.001, 0.1), np.hypot(0.1, 0.2)])
    assert C.errors_before_added_error(rec) == pytest.approx([0.001, 0.1])
    assert C.norm_source(rec) == "none reported"
    assert C.has_step(rec, "add_model") and not C.has_step(rec, "ratio")
    plain = _rec([1.0], [0.1], [])
    assert C.pre_floor_errors(plain) == pytest.approx([0.1]) and C.compound_elastic(plain) is None
    assert C.measured(plain).y == pytest.approx([1.0]) and C.norm_source(plain) == ""
    avg = _rec([1.0], [0.1], [C.Combine(how="average", inputs=[[{"op": "norm", "reason": "author: 2 %"}]])])
    assert C.norm_source(avg) == "author: 2 %"


def test_marks_record_an_evaluation_once():
    p = {}
    C.mark(p, "a v1")
    C.mark(p, "a v1")
    C.mark(p, "b v2")
    assert p["evaluations"] == ["a v1", "b v2"]
    C.unmark(p, "a v1")
    C.unmark(p, "b v2")
    assert "evaluations" not in p


def test_replace_takes_the_per_point_arrays_with_the_points(monkeypatch):
    """F5: a record replaced by another tabulation (the Doering table) loses the per-point arrays of the replaced
    points (x_err of 33 EXFOR points stayed on 32 Doering rows)."""
    monkeypatch.setitem(C.READERS, "test", lambda: C.Points([5.0, 6.0], [1.0, 2.0], [0.1, 0.2]))
    rec = {"data": {"x": [1.0, 2.0, 3.0], "y": [1.0, 1.0, 1.0], "y_err": [0.1] * 3, "x_err": [0.5] * 3,
                    "systematic_normalization_error": 0.1}}
    C.apply_to_payload(rec, C.Combine(how="replace", inputs=[[C.Read(source="test").to_dict()]]))
    assert rec["data"] == {"x": [5.0, 6.0], "y": [1.0, 2.0], "y_err": [0.1, 0.2], "systematic_normalization_error": 0.1}


def test_legacy_step_fields_load():
    """Step dicts written before the reason / parameter split still load: the free text joins the reason."""
    d = C.Step.from_dict({"op": "drop", "removed": "0-1", "rule": "blank value", "reason": "why"})
    assert d.reason == "blank value: why" and d.removed == [0, 1]
    s = C.Step.from_dict({"op": "scale", "factor": 2.0, "what": "units mb/sr → b/sr"})
    assert s.units == "units mb/sr → b/sr"
    e = C.Step.from_dict({"op": "error_set", "idx": "0", "values": 1.0, "source": "the authors' total"})
    assert e.reason == "the authors' total"
    r = C.Step.from_dict({"op": "read", "source": "exfor_entry", "args": {}})
    assert r.source == "exfor_entry"


# --------------------------------------------------------------------------------------------------------------------
# EXFOR's FLAG: the aligned array "flag" (NaN where a point has none) follows the points
# --------------------------------------------------------------------------------------------------------------------

class FlaggedDistribution:
    """Enough of an exfor_tools distribution with a FLAG column (v1.4: ``flag``, ``flag_notes``)."""

    def __init__(self, x, flag):
        n = len(x)
        self.subentry = "X0000002"
        self.x, self.x_err = np.asarray(x, dtype=float), np.zeros(n)
        self.y, self.statistical_err = np.linspace(1.0, 2.0, n), np.full(n, 0.1)
        self.systematic_norm_err, self.rows = 0.05, n
        self.flag, self.flag_notes = np.asarray(flag, dtype=float), {1.0: "first run", 2.0: "second run"}


def test_flag_follows_the_points_of_a_distribution():
    m = FlaggedDistribution([10.0, 20.0, 30.0, 40.0], [1.0, np.nan, 2.0, 1.0])
    assert np.array_equal(C.measurement_points(m).aligned["flag"], m.flag, equal_nan=True)
    C.apply_to_measurement(m, C.Drop(removed=[0], kind="point"))
    C.apply_to_measurement(m, C.Sort(order=[2, 1, 0], key="x descending"))
    np.testing.assert_array_equal(m.flag, [1.0, 2.0, np.nan])
    assert m.rows == 3 and m.x.tolist() == [40.0, 30.0, 20.0]


def test_distribution_without_flag_gets_none():
    m = FlaggedDistribution([10.0, 20.0], [1.0, 1.0])
    m.flag = None
    assert "flag" not in C.measurement_points(m).aligned
    C.apply_to_measurement(m, C.Drop(removed=[0], kind="point"))
    assert m.flag is None


def test_combine_merge_keeps_a_flag_one_part_has():
    a = C.Points([10.0, 30.0], [1.0, 3.0], [0.1, 0.1], 0.05, {"x_err": np.zeros(2), "flag": np.array([1.0, 2.0])})
    b = C.Points([20.0], [2.0], [0.1], 0.05, {"x_err": np.zeros(1)})
    q = C.Combine.merge([a, b])
    np.testing.assert_array_equal(q.aligned["flag"], [1.0, np.nan, 2.0])
    np.testing.assert_array_equal(C.Combine.merge([b, a]).aligned["flag"], [1.0, np.nan, 2.0])
    with pytest.raises(ValueError, match="author_blank"):
        C.Combine.merge([C.Points([1.0], [1.0], [0.1], 0.0, {"author_blank": np.array([True])}), b])


def test_combine_average_has_no_flag():
    a = C.Points([1.0, 2.0], [10.0, 20.0], [1.0, 1.0], 0.05, {"flag": np.array([1.0, 1.0])})
    b = C.Points([1.0, 2.0], [12.0, 22.0], [1.0, 1.0], 0.05)
    for parts in ([a, b], [b, a]):
        q, _ = C.Combine.average(parts)
        assert q.aligned["flag"].shape == (2,) and np.all(np.isnan(q.aligned["flag"]))
    assert "flag" not in C.Combine.average([b, b])[0].aligned


def test_record_flag_written_as_null_and_dropped_with_its_notes(monkeypatch):
    rec = {"data": {"x": [1.0, 2.0, 3.0], "y": [1.0, 2.0, 3.0], "y_err": [0.1] * 3, "flag": [1.0, None, 2.0],
                    "systematic_normalization_error": 0.1}, "flag_notes": {"1": "first run", "2": "second run"}}
    np.testing.assert_array_equal(C.payload_points(rec).aligned["flag"], [1.0, np.nan, 2.0])
    C.apply_to_payload(rec, C.Drop(removed=[0], kind="point"))
    assert rec["data"]["flag"] == [None, 2.0] and json.loads(json.dumps(rec))["data"]["flag"] == [None, 2.0]
    assert rec["flag_notes"] == {"1": "first run", "2": "second run"}
    monkeypatch.setitem(C.READERS, "test", lambda: C.Points([5.0, 6.0], [1.0, 2.0], [0.1, 0.2]))
    C.apply_to_payload(rec, C.Combine(how="replace", inputs=[[C.Read(source="test").to_dict()]]))
    assert "flag" not in rec["data"] and "flag_notes" not in rec


def _flag_support():
    from exfor_tools.distribution import Distribution

    return hasattr(Distribution, "add_flag")


@pytest.mark.skipif(not _flag_support(), reason="exfor_tools < 1.4 reads no FLAG")
def test_flag_reaches_the_record():
    """The contract: ``data.flag`` (null where a point has none) and ``flag_notes`` (the flag value as text -> its
    meaning) on the records of a data set with a FLAG column, aligned with the points the curation kept."""
    from exfor_tools.distribution import AngularDistribution

    from nn_corpora import munge, serialize

    m = AngularDistribution(30.0, 0.0, "MeV", 0.0, 0.0, "MeV", "X0000002", "dXS/dA", "CM-degrees", "b/sr",
                            np.array([10.0, 20.0, 30.0, 40.0]), np.zeros(4), np.array([1.0, 0.8, 0.6, 0.4]),
                            np.full(4, 0.05), 0.05, 0.0, flag=np.array([1.0, np.nan, 2.0, 1.0]))
    m.flag_notes = {1.0: "first run", 2.0: "second run"}
    m.y_frame, m.y_label = "CM", "DATA-CM"
    C.apply_to_measurement(m, C.Drop(removed=[0], kind="point"))
    assert munge.convert(m, (40, 20), (1, 0)) is None
    p = serialize.to_record(m, corpus="kduq", sector="neutron_elastic", projectile="neutron", target=(40, 20)).payload
    assert p["data"]["flag"] == [None, 2.0, 1.0] and p["flag_notes"] == {"1": "first run", "2": "second run"}
    m.flag = None
    p = serialize.to_record(m, corpus="kduq", sector="neutron_elastic", projectile="neutron", target=(40, 20)).payload
    assert "flag" not in p["data"] and "flag_notes" not in p


def test_check_chain_replay_compares_the_per_point_arrays():
    import importlib.util
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "scripts" / "check_chain.py"
    spec = importlib.util.spec_from_file_location("check_chain", path)
    cc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cc)
    rec = C.payload_points({"data": {"x": [1.0, 2.0], "y": [1.0, 2.0], "y_err": [0.1, 0.1], "flag": [1.0, None]}})
    replay = C.Points([1.0, 2.0], [1.0, 2.0], [0.1, 0.1], 0.0, {"x_err": np.zeros(2), "flag": np.array([1.0, np.nan])})
    assert cc.same_aligned(replay, rec)
    assert not cc.same_aligned(replace_flag(replay, [2.0, np.nan]), rec)
    assert not cc.same_aligned(C.Points([1.0, 2.0], [1.0, 2.0], [0.1, 0.1]), rec)


def replace_flag(p, flag):
    return C.Points(p.x, p.y, p.y_err, p.norm, {**p.aligned, "flag": np.asarray(flag, dtype=float)})
