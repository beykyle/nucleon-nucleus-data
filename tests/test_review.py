"""Review tooling (nn_corpora.review): the trace, the plot grouping (energy slots, ordering, offsets), the palette, and
a smoke test that renders one figure of each kind from the committed data (Agg backend, no KD03)."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from nn_corpora import chain as C  # noqa: E402
from nn_corpora import decisions as D  # noqa: E402
from nn_corpora.review import common as R  # noqa: E402
from nn_corpora.review import plots as P  # noqa: E402
from nn_corpora.review import trace as T  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data"


def _rec(E, sub="X0001002", y=(1.0, 0.5, 0.2), sector="elastic_diff_xs", typ="ECS", status="use"):
    n = len(y)
    return {"EXFORAccessionNumber": sub, "energy": E, "sector": sector, "type": typ, "projectile": "neutron",
            "source": "A.Author, B.Other, et al., Journal 1, 1 (1999);  Data taken from EXFOR",
            "data": {"x": list(np.linspace(20, 160, n)), "y": list(y), "y_err": [0.1 * v for v in y]},
            "curation": {"status": status, "reasons": [] if status == "use" else ["why"]}, "chain": []}


# --------------------------------------------------------------------------------------------------------------------
# trace
# --------------------------------------------------------------------------------------------------------------------

def _synthetic():
    """A record built through a chain: read (stand-in), convert (ratio-like scale), curate scale at one point,
    error_set, evaluate floor; the record holds the final points and the chain."""
    p = C.Points([10.0, 20.0, 30.0, 40.0], [2.0, 1.0, 0.5, 0.25], [0.2, 0.01, 0.05, 0.002], 0.05)
    ch = C.Chain()
    p = ch.record(C.Scale(factor=1000.0, stage="convert", units="b → mb"), p)
    p = ch.record(C.Scale(factor=0.5, idx=[1], reason="point fix"), p)
    p = ch.record(C.ErrorSet(idx=[2], values=40.0, before=[float(p.y_err[2])], reason="repair"), p)
    floor = 0.02 * np.abs(p.y)
    raised = np.flatnonzero(p.y_err < floor)
    p = ch.record(C.ErrorFloor(frac=0.02, idx=raised.tolist(), before=p.y_err[raised].tolist(),
                               reason="ELM floor"), p)
    rec = {"EXFORAccessionNumber": "Z9999002", "energy": 10.0, "sector": "elastic_diff_xs", "type": "ECS",
           "target": "Ca-40", "corpus": "elm",
           "data": {"x": p.x.tolist(), "y": p.y.tolist(), "y_err": p.y_err.tolist(),
                    "systematic_normalization_error": p.norm},
           "chain": [s.to_dict() for s in ch]}
    return rec


def test_trace_canonical_from_json():
    rec = _synthetic()
    assert T.has_review_steps(rec)
    t = T.trace_record(rec, "canonical", allow_replay=False)
    assert t.method == "json"
    assert [s.index for s in t.steps] == [1, 2, 3]           # the conversion (step 0) is not shown
    np.testing.assert_allclose(t.start.y, [2000.0, 1000.0, 500.0, 250.0])   # canonical: converted, not curated
    np.testing.assert_allclose(t.final.y, rec["data"]["y"])
    ids, x, dy, de = t.steps[0].changes()
    np.testing.assert_allclose(dy, [0, -0.5, 0, 0])
    ids, x, dy, de = t.steps[1].changes()
    np.testing.assert_allclose(de, [0, 0, 40.0 / 50.0 - 1, 0])
    assert all(s.removed().size == 0 for s in t.steps)
    text = "\n".join(t.text())
    assert "chain.py" in text and "point fix" in text


def test_trace_skips_unchanged_and_code_locations():
    rec = _synthetic()
    rec["chain"] = rec["chain"][:1]
    assert not T.has_review_steps(rec)
    assert T.class_location("error_floor").startswith("src/nn_corpora/chain.py:")
    assert T.cited("as decisions.E_MAX says")[0].startswith("decisions.E_MAX src/nn_corpora/decisions.py:")


def test_trace_drop_without_exfor_is_partial():
    rec = _synthetic()
    d = C.Drop(removed=[0], kind="point", reason="test")
    p = C.payload_points(rec)
    rec["chain"] = rec["chain"][:2] + [d.to_dict()] + rec["chain"][2:3]
    rec["data"]["x"], rec["data"]["y"], rec["data"]["y_err"] = p.x[1:].tolist(), p.y[1:].tolist(), p.y_err[1:].tolist()
    rec["chain"][3]["idx"] = "1"   # error_set after the drop: point 2 is now index 1
    t = T.trace_record(rec, "canonical", allow_replay=False)
    assert t.method == "partial" and "needs EXFOR" in "\n".join(t.text())
    assert [s.index for s in t.steps] == [3]


def test_trace_real_records_invert_exactly():
    """JSON-only traces of real records end on the record's points and start on the canonical ones."""
    n = 0
    for path, rec in T.find(["Ca_40"], "elm", DATA):
        if not T.has_review_steps(rec):
            continue
        t = T.trace_record(rec, "canonical", path, allow_replay=False)
        np.testing.assert_allclose(t.final.y, rec["data"]["y"])
        if t.method == "json":
            for st in t.steps:
                assert st.removed().size == 0
            n += 1
    assert n > 20


def test_trace_figure_renders():
    t = T.trace_record(_synthetic(), "canonical", allow_replay=False)
    fig = T.figure(t)
    assert len(fig.axes) == 3
    plt.close(fig)


def test_trace_replace_combine_keeps_ids_at_the_same_x():
    """A combine how=replace (another tabulation) is a value change at the x it shares, not 'all points removed'."""
    p = T._with_ids(C.Points([0.0, 10.0, 20.0, 30.0], [4.0, 3.0, 2.0, 1.0], [0.4, 0.3, 0.2, 0.1], 0.1))
    q = C.Points([0.0, 10.0, 25.0], [4.4, 3.0, 1.5], [0.4, 0.3, 0.15], 0.1)
    step = C.Combine(how="replace", inputs=[], reason="thesis table")
    step.apply = lambda _p: q          # stands in for the replayed input
    after = T._apply(step, p, [100])
    np.testing.assert_array_equal(T.ids(after), [0, 1, 100 + 2])
    st = T.StepTrace(1, step, p, after)
    np.testing.assert_array_equal(st.removed(), [2, 3])
    np.testing.assert_array_equal(st.added(), [102])
    ids, x, dy, de = st.changes()
    np.testing.assert_allclose(dy, [0.1, 0.0])
    assert "replaced the 4 pt by 3 pt (2 at the same x" in st.summary()[0]


def test_trace_shows_status_and_normalisation():
    rec = _synthetic()
    rec["chain"].append(C.Norm(to=0.1118, before=0.05, reason="authors' normalisation").to_dict())
    rec["data"]["systematic_normalization_error"] = 0.1118
    rec["curation"] = {"status": "excluded", "reasons": ["inside the resonance band"]}
    t = T.trace_record(rec, "canonical", allow_replay=False)
    text = "\n".join(t.text())
    assert "status: excluded: inside the resonance band" in text
    assert "normalisation 5 % -> 11.2 %" in text
    fig = T.figure(t)
    assert any("normalisation 5 % -> 11.2 %" in x.get_text() for x in fig.axes[2].get_legend().get_texts())
    plt.close(fig)


def test_trace_replay_compares_x_and_errors():
    a = C.Points([1.0, 2.0], [1.0, 2.0], [0.1, 0.2])
    assert T.reproduces(a, C.Points([1.0, 2.0], [1.0, 2.0], [0.1, 0.2]))
    assert not T.reproduces(a, C.Points([1.0, 2.0], [1.0, 2.0], [0.1, 0.3]))
    assert not T.reproduces(a, C.Points([1.0, 2.5], [1.0, 2.0], [0.1, 0.2]))


def test_trace_lists_records_excluded_without_steps(tmp_path):
    rec = _synthetic()
    rec["chain"] = rec["chain"][:1]
    rec["curation"] = {"status": "excluded", "reasons": ["inside the resonance band"]}
    d = tmp_path / "elm" / "elastic_diff_xs"
    d.mkdir(parents=True)
    (d / "Ca_40.json").write_text(json.dumps([rec]))
    ts = list(T.traces(["Z9999002"], "elm", data=tmp_path, allow_replay=False))
    assert len(ts) == 1 and "status: excluded" in "\n".join(ts[0].text())


# --------------------------------------------------------------------------------------------------------------------
# grouping
# --------------------------------------------------------------------------------------------------------------------

def test_energy_slots_within_one_mev_and_sorted():
    recs = [_rec(E, f"X{i:04d}002") for i, E in enumerate([14.1, 10.0, 10.9, 12.0, 11.2, 30.0, 13.9])]
    slots = P.energy_slots(recs)
    assert [round(s.lo, 2) for s in slots] == [10.0, 11.2, 13.9, 30.0]
    assert [len(s.records) for s in slots] == [2, 2, 2, 1]
    assert all(s.hi - s.lo <= 1.0 + 1e-9 for s in slots)
    assert slots[0].E == pytest.approx(10.45)


def test_pages_at_most_ten_lowest_first():
    recs = [_rec(float(E)) for E in range(0, 50, 2)]       # 25 slots
    pg = P.pages(P.energy_slots(recs))
    assert [len(p) for p in pg] == [9, 9, 7]
    assert pg[0][0].lo == 0 and pg[-1][-1].lo == 48
    assert all(len(p) <= P.SLOTS_PER_FIGURE for p in pg)


def test_offsets_top_is_lowest_energy():
    slots = P.energy_slots([_rec(E) for E in (5.0, 10.0, 20.0)])
    o = P.offsets("dsdo", slots)
    assert o[0] == 1.0 and o[0] > o[1] > o[2] and np.allclose(np.log10(o[0] / o[1]), np.log10(o[1] / o[2]))
    a = P.offsets("ay", slots)
    assert a == [0.0, -2.0, -4.0]
    r = P.offsets("ratio", P.energy_slots([_rec(E, typ="ECS_Rutherford", y=(1.0, 2.6, 0.3)) for E in (5.0, 10.0)]))
    assert r[0] == 0.0 and r[1] <= -2.5


def test_palette_fixed_and_distinct():
    recs = {"elastic_diff_xs": [_rec(E, f"X{i:04d}002") for i, E in enumerate([5.0, 7.0, 9.0])],
            "elastic_diff_xs_direct": [dict(_rec(5.0, "X0000002"), sector="elastic_diff_xs_direct")]}
    pal = R.Palette(recs)
    cols = [pal.of(r) for r in recs["elastic_diff_xs"]]
    assert len({str(c) for c in cols}) == 3
    assert pal.of(recs["elastic_diff_xs_direct"][0]) == cols[0]       # a set and its direct copy share a colour
    assert R.Palette(recs).of(recs["elastic_diff_xs"][1]) == cols[1]  # deterministic


def test_the_runs_of_a_subentry_share_its_marker_and_colour():
    """Colour = normalisation group: the runs of one subentry (``run``) share their subentry's marker and colour and
    differ in fill (tests/test_review_items.py)."""
    runs = [dict(_rec(5.0, "X0000002"), run=r) for r in ("1", "2", "main")]
    other = _rec(5.0, "X0001002")
    pal = R.Palette({"elastic_diff_xs": runs + [other]})
    assert len({str(pal.of(r)) for r in runs}) == 1 and pal.of(other) != pal.of(runs[0])
    assert R.set_key(runs[0]) == "X0000002 run 1" and R.set_label(runs[1]).startswith("X0000002 run 2 ")
    marks = P.slot_markers(runs + [other])
    assert marks[0] == marks[1] == marks[2] != marks[3]


def test_excluded_entries_of_a_system():
    """The dossier inventory reads data/<corpus>/excluded.json: every entry of a system, with its exclude step."""
    rows = R.excluded_entries("elm", "Ca_40", DATA)
    assert rows and all(r["reason"] for r in rows)
    assert {r["sector"] for r in rows} >= {"neutron_total"}
    every = R.excluded_entries("elm", None, DATA)
    sections = json.loads((DATA / "elm" / "excluded.json").read_text())["sectors"]
    assert len(every) == sum(len(s["excluded"]) for s in sections.values())
    assert R.excluded_stem("Ca-40") == R.excluded_stem("Ca_40") == "Ca_40"
    assert R.excluded_stem("ZR-OXI") == "Zr_0"


def test_labels():
    r = _rec(10.0)
    assert R.author_year(r) == ("Author", "1999")
    assert R.set_label(r) == "X0001002 Author 1999"
    assert R.status(_rec(1.0, status="excluded")) == "excluded"
    assert R.stem_plain("Ca_0") == "natCa" and R.stem_plain("Pb_208") == "208Pb"


# --------------------------------------------------------------------------------------------------------------------
# smoke: one figure of each kind from real data
# --------------------------------------------------------------------------------------------------------------------

def test_smoke_real_figures(tmp_path, talys_tree):
    recs = R.system_records("elm", "Ca_40", DATA)
    pal = R.Palette(recs)
    g = P.differential_groups(recs)
    for key in (("dsdo", "neutron"), ("ratio", "proton"), ("ay", "proton")):
        fig, page = next(P.differential_figures("Ca_40", *key, g[key], pal, "elm", kd=False))
        assert 1 <= len(page) <= P.SLOTS_PER_FIGURE
        fig.savefig(tmp_path / f"{key[0]}.png", dpi=40)
        plt.close(fig)
    fig = P.integral_figure("Ca_40", "neutron_total", recs["neutron_total"], pal, "elm", kd=False)
    fig.savefig(tmp_path / "int.png", dpi=40)
    plt.close(fig)
    by = {s: R.system_records("elm", s, DATA).get("proton_reaction", []) for s in ("Ca_40", "Pb_208")}
    fig = P.sector_overview("elm", "proton_reaction", by, kd=False)
    fig.savefig(tmp_path / "ov.png", dpi=40)
    plt.close(fig)
    r = max(recs["neutron_total"], key=lambda r: len(r["data"]["x"]))
    assert P.excluded_ranges(r)
    fig = P.sigma_tot_figure(r, "Ca_40", pal.of(r), None, "elm", compute=False)
    fig.savefig(tmp_path / "avg.png", dpi=40)
    plt.close(fig)
    assert len(list(tmp_path.glob("*.png"))) == 6


def test_tooling_does_not_write_data():
    before = {p: p.stat().st_mtime_ns for p in (DATA / "elm" / "neutron_total").glob("*.json")}
    list(T.traces(["Ca_40"], "elm", data=DATA, allow_replay=False))
    after = {p: p.stat().st_mtime_ns for p in (DATA / "elm" / "neutron_total").glob("*.json")}
    assert before == after
    json.loads((DATA / "elm" / "manifest.json").read_text())


@pytest.fixture()
def talys_tree(tmp_path, monkeypatch):
    """A TALYS tree with an (empty) structure/: D(E) is then limited by the KD03 transmission, which these tests do
    not compute (no cache, compute=False), so the widths take the WARNING fallback."""
    (tmp_path / "structure" / "masses").mkdir(parents=True)
    monkeypatch.setenv("NN_TALYS_DIR", str(tmp_path))
    monkeypatch.setattr(P.kd03, "CACHE", tmp_path / "no_cache")
    P._SPACINGS.clear()
    P.WARNINGS.clear()
    yield tmp_path
    P._SPACINGS.clear()
    P.WARNINGS.clear()


def test_missing_talys_structure_raises(tmp_path, monkeypatch):
    """No silent I = 0.05E: without TALYS structure data D(E) raises, in averaging and in the review width, also
    where the KD03 transmission is missing too (it used to be reported as the transmission's absence)."""
    from nn_corpora import averaging as AV

    monkeypatch.setenv("NN_TALYS_DIR", str(tmp_path))
    monkeypatch.setattr(P.kd03, "CACHE", tmp_path / "no_cache")
    P._SPACINGS.clear()
    with pytest.raises(FileNotFoundError, match="NN_TALYS_DIR"):
        AV.talys_structure()
    for compute in (False, True):
        with pytest.raises(FileNotFoundError, match="NN_TALYS_DIR"):
            P.width_for([(208, 82, 1.0)], compute=compute)
    P._SPACINGS.clear()


def test_d_fallback_is_a_visible_warning(talys_tree, monkeypatch):
    """Where D(E) cannot be computed for a nuclide (no KD03 transmission) the width is 0.05E, and the note says
    WARNING: the dossier prints it and the sigma_tot figure puts it in its title."""
    monkeypatch.setattr(P, "spacing_of", lambda z, a, compute=True: None)
    I, note = P.width_for([(208, 82, 1.0)])
    assert note.startswith("WARNING: D(E) unavailable") and P.WARNINGS == [note]
    assert np.isclose(I(np.array([10.0]))[0], 0.5)
    rec = max(R.system_records("elm", "Pb_208", DATA)["neutron_total"], key=lambda r: len(r["data"]["x"]))
    fig = P.sigma_tot_figure(rec, "Pb_208", "C0", None, "elm", compute=False)
    assert "WARNING" in fig.axes[0].get_title()
    plt.close(fig)


def test_unknown_composition_is_a_visible_warning(talys_tree, monkeypatch):
    """A set whose composition is unknown gets I = 0.05E with a WARNING, as a missing D(E) does."""
    def unknown(rec):
        raise KeyError("no composition")

    monkeypatch.setattr(P, "_weights", unknown)
    rec = max(R.system_records("elm", "Pb_208", DATA)["neutron_total"], key=lambda r: len(r["data"]["x"]))
    av = P.sigma_tot_averages(rec, None, compute=False)
    assert av["I_note"].startswith("WARNING: composition unknown") and P.WARNINGS == [av["I_note"]]


def test_dense_energies_cap_the_slot():
    recs = [_rec(1.0 + 0.01 * i, f"X{i:04d}002") for i in range(20)]
    slots = P.energy_slots(recs)
    assert [len(s.records) for s in slots] == [6, 6, 6, 2]
    assert all(s.hi - s.lo <= 1.0 for s in slots)


def test_averaging_convention_is_stated(talys_tree):
    """The averages use [E-3I, E+3I) and are correlated (overlapping windows): the figure and the dossier say so."""
    assert "[E-3I, E+3I)" in P.AVERAGING_NOTE and "understated" in P.AVERAGING_NOTE
    rec = max(R.system_records("elm", "Ca_40", DATA)["neutron_total"], key=lambda r: len(r["data"]["x"]))
    fig = P.sigma_tot_figure(rec, "Ca_40", "C0", None, "elm", compute=False)
    assert "[E-3I, E+3I)" in fig.axes[0].get_title()
    plt.close(fig)


# --------------------------------------------------------------------------------------------------------------------
# windows in the dossier (a fixture table in the format of spec/windows.csv)
# --------------------------------------------------------------------------------------------------------------------

FIXTURE_WINDOWS = """corpus,target,projectile,W_ang,W_int,W_ang_check,W_int_check,write_from_MeV,source,evidence,reason
elm,Ar_40,n,floor-5.12,floor-2.56,2.56-5.12,1.28-2.56,,data,evidence/windows.md#ar-n,fluctuations above 2.56 MeV
elm,C_12,n,2.0-12.2,2.0-10.24,,,,data,evidence/windows.md#c12-n,resonances
elm,Ca_40,n,floor-5.12,floor-2.56,,,,data,evidence/windows.md#ca40-n,fluctuations
elm,Ca_40,p,,,,,,default,evidence/windows.md#heavy-p,no window for heavy protons
"""


@pytest.fixture()
def windows_csv(tmp_path):
    f = tmp_path / "windows.csv"
    f.write_text(FIXTURE_WINDOWS)
    return f


def test_window_spans_shade_w_int_rest_of_w_ang_and_the_bands(windows_csv):
    from nn_corpora.review import changes as CH

    ar = CH.read_windows(windows_csv)[("elm", "Ar_40", "n")]
    floor = D.E_FLOOR_MEV
    assert P.window_spans(ar) == [(floor, 2.56, "W_int"), (2.56, 5.12, "W_ang"), (1.28, 2.56, "band"),
                                  (2.56, 5.12, "band")]
    assert ar.edges() == [1.28, 2.56]
    assert P._minus([(floor, 12.2)], [(2.0, 4.5)]) == [(floor, 2.0), (4.5, 12.2)]
    assert CH.read_windows(windows_csv)[("elm", "Ca_40", "p")].ang == ()
    assert list(P.in_bands([0.001, 1.0, 3.0], ar.int_)) == [True, True, False]   # the floor band holds all below


def _sigtot(x, status="use"):
    x = np.asarray(x, float)
    return {"EXFORAccessionNumber": "Z9999003", "sector": "neutron_total", "type": "SIG", "projectile": "neutron",
            "target": "C-12", "source": "A.Author, et al., Journal 1, 1 (1999)",
            "data": {"x": x.tolist(), "y": (4.0 + np.sin(5 * x)).tolist(), "y_err": (0.02 * np.ones_like(x)).tolist()},
            "curation": {"status": status, "reasons": []}, "chain": []}


def test_averages_per_piece_never_straddle_a_window_edge(talys_tree, windows_csv, monkeypatch):
    """S1: no average takes points from both sides of a window or band edge; W_int is where integral data are not
    used: the averages above it are used, those in its band marked, those below the band neither."""
    from nn_corpora.review import changes as CH

    monkeypatch.setattr(P, "_weights", lambda rec: (_ for _ in ()).throw(KeyError("synthetic")))
    row = CH.read_windows(windows_csv)[("elm", "Ar_40", "n")]
    av = P.sigma_tot_averages(_sigtot(np.linspace(0.2, 8.0, 800)), None, compute=False, row=row)
    I = av["I"](av["E"])
    edges = [0.0, *row.edges(), np.inf]
    for E, w in zip(av["E"], I):
        k = np.searchsorted(edges, E, side="right") - 1
        assert edges[k] <= E - 3 * w and E + 3 * w <= edges[k + 1] + 1e-12, (E, w)
    np.testing.assert_array_equal(av["used"], av["E"] >= 2.56)
    np.testing.assert_array_equal(av["band"], (av["E"] >= 1.28) & (av["E"] < 2.56))
    assert av["used"].any() and av["band"].any() and (~av["used"] & ~av["band"]).any()


def test_sigma_tot_figure_draws_the_windows(talys_tree, windows_csv, monkeypatch):
    from nn_corpora.review import changes as CH

    monkeypatch.setattr(P, "_weights", lambda rec: (_ for _ in ()).throw(KeyError("synthetic")))
    row = CH.read_windows(windows_csv)[("elm", "Ar_40", "n")]
    fig = P.sigma_tot_figure(_sigtot(np.linspace(0.2, 8.0, 400)), "Ar_40", "C0", None, "elm", compute=False, row=row)
    labels = [t.get_text() for t in fig.axes[0].get_legend().get_texts()]
    assert {P.WINDOW_LABEL[k] for k in ("W_int", "W_ang", "band")} <= set(labels)
    assert any("outside W_int (used)" in s for s in labels) and any("in a window band" in s for s in labels)
    assert "W_ang floor-5.12, W_int floor-2.56 MeV" in fig.axes[0].get_title()
    plt.close(fig)


def test_dossier_windows_bands_and_traces(windows_csv):
    from nn_corpora.review import dossier as D

    S = D.System("elm", "Ca_40", DATA, compute_kd=False, windows=windows_csv)
    assert set(S.windows) == {"n", "p"}
    wt = S.window_table()
    assert list(wt.projectile) == ["n", "p"] and wt.loc[0, "W_int"] == "floor-2.56"
    assert {"sector", "subentry", "what", "points"} <= set(S.window_band().columns) or S.window_band().empty
    recs = S.trace_records()
    assert recs and all(any(s.stage == "curate" for s in C.chain_of(r)) for _, r in recs)
    assert not any(sec.endswith("_direct") for sec, _ in recs)
    cells = "".join(c.source for c in D.notebook("elm", "Ca_40").cells)
    assert "S.windows_section()" in cells and "changed" not in cells


def test_dossier_lists_the_data_in_window_bands(tmp_path, windows_csv):
    """No status 'check': angular records carry a band mark, integral records their band ranges (status use)."""
    from nn_corpora.review import dossier as D

    plain = _sigtot(np.linspace(1.0, 8.0, 50))
    used = _sigtot(np.linspace(1.0, 8.0, 50))
    used["EXFORAccessionNumber"] = "Z9999004"
    used["selection"] = {"band_e_range_MeV": [2.56, 5.12]}
    ang = {**_sigtot([30.0, 60.0]), "EXFORAccessionNumber": "Z9999005", "sector": "elastic_diff_xs", "energy": 4.0,
           "type": "DA"}
    ang["curation"]["window_band"] = {"window": "ang", "range_MeV": [2.56, 5.12], "reason": "between the edges",
                                      "evidence": "structure fades"}
    for sec, recs in (("neutron_total", [plain, used]), ("elastic_diff_xs", [ang])):
        d = tmp_path / "elm" / sec
        d.mkdir(parents=True)
        (d / "Ar_40.json").write_text(json.dumps(recs))
    wb = D.System("elm", "Ar_40", tmp_path, compute_kd=False, windows=windows_csv).window_band()
    assert sorted(wb.subentry) == ["Z9999004", "Z9999005"] and set(wb.status) == {"use"}
    wb = wb.set_index("subentry")
    assert wb.loc["Z9999005", "what"] == "record (angular)" and wb.loc["Z9999005", "points"] == 2
    assert wb.loc["Z9999005", "band"] == "between the edges"
    assert wb.loc["Z9999004", "what"] == "points in 2.56-5.12 MeV" and wb.loc["Z9999004", "points"] == int(
        ((np.asarray(used["data"]["x"]) >= 2.56) & (np.asarray(used["data"]["x"]) < 5.12)).sum())


def test_band_data_have_their_own_marker():
    """Angular records in a window band: half-filled; used: filled; excluded: open."""
    rec = _sigtot([1.0, 2.0])
    assert "fillstyle" not in P._marker_kw(rec, "C0", "o")
    rec["curation"]["window_band"] = {"window": "ang", "range_MeV": [2.56, 5.12], "reason": "r", "evidence": "e"}
    assert P._marker_kw(rec, "C0", "o")["fillstyle"] == "bottom"
    rec["curation"]["status"] = "excluded"
    assert P._marker_kw(rec, "C0", "o")["mfc"] == "white"


def test_band_fields_are_the_curations():
    """One definition of the band fields: nn_corpora.windows, which the curation writes with."""
    from nn_corpora import windows
    from nn_corpora.review import band as B

    assert B.FIELDS == (("curation", windows.ANGULAR_BAND), ("selection", windows.INTEGRAL_BAND))
    assert (windows.ANGULAR_BAND, windows.INTEGRAL_BAND) == ("window_band", "band_e_range_MeV")


def test_trace_cites_only_existing_modules():
    import importlib

    for m in T._MODULES:
        importlib.import_module(f"nn_corpora.{m}")


def test_angular_figures_and_headings_name_the_rows_they_use(windows_csv):
    """A differential figure names W_ang in its title; a group with natural-sample records names the element's
    _0 row as well."""
    from nn_corpora import windows as W
    from nn_corpora.review import dossier as D

    S = D.System("elm", "Ca_40", DATA, compute_kd=False, windows=windows_csv)
    rec = {"natural_target": True}
    rows = S.rows_of([rec], "n")
    assert [w.label for w in rows] == ["40Ca(n)"]          # the fixture has no Ca_0 row
    S.table[("elm", "Ca_0", "n")] = W.Windows(**{**S.windows["n"].__dict__, "target": "Ca_0"})
    rows = S.rows_of([rec], "n")
    assert [w.label for w in rows] == ["40Ca(n)", "natCa(n)"]
    assert P.w_ang_label(rows) == "W_ang (angular data not used): floor-5.12 MeV (40Ca(n) row); floor-5.12 MeV (natCa(n) row)"
    recs = R.system_records("elm", "Ca_40", DATA)
    g = P.differential_groups(recs)
    key = next(iter(g))
    fig, _ = next(P.differential_figures("Ca_40", *key, g[key], R.Palette(recs), "elm", kd=False, rows=rows))
    assert "W_ang (angular data not used): floor-5.12 MeV (40Ca(n) row)" in fig.axes[0].get_title()
    plt.close(fig)


def test_review_texts_name_what_exists():
    """The trace's docstring cites existing decision names; the review wrapper states that a missing TALYS tree
    raises."""
    import re as _re

    from nn_corpora import decisions as Dn

    for name in _re.findall(r"``decisions\.([A-Za-z_]+)``", T.__doc__ or ""):
        assert hasattr(Dn, name), name
    head = (Path(__file__).resolve().parents[1] / "scripts" / "review_py.sh").read_text()
    assert "fall back to I = 0.05" not in head and "raises" in head
