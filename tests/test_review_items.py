"""Review items (nn_corpora.review.items, .producers) and the per-system page (nn_corpora.review.page)."""
from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

from nn_corpora.review import common as R  # noqa: E402
from nn_corpora.review import items as I  # noqa: E402
from nn_corpora.review import page as PG  # noqa: E402
from nn_corpora.review import plots as P  # noqa: E402
from nn_corpora.review import producers as PR  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def _rec(sub, sector="elastic_diff_xs", E=10.0, run=None, status="use", target="Pb-208", **kw):
    r = {"EXFORAccessionNumber": sub, "energy": E, "sector": sector, "type": "ECS", "projectile": "neutron",
         "target": target, "source": "A.Author, et al., Journal 1, 1 (1999);  Data taken from EXFOR",
         "data": {"x": [20.0, 40.0, 60.0], "y": [1.0, 0.5, 0.2], "y_err": [0.1, 0.05, 0.02]},
         "curation": {"status": status, "reasons": [] if status == "use" else ["why"]}, "chain": [], **kw}
    if run:
        r["run"] = run
    return r


WINDOWS = """corpus,target,projectile,W_ang,W_int,W_ang_check,W_int_check,write_from_MeV,source,evidence,reason
elm,Pb_0,n,floor-1.28,floor-0.64,,0.32-0.64,,data,evidence/windows.md#n-pb,fluctuations; marginal at 0.32-0.64
elm,Pb_208,n,floor-2.56,floor-1.28,,,,data,evidence/windows.md#n-pb,fluctuations
"""


@pytest.fixture()
def build(tmp_path):
    """A small build: elm Pb_208 (angular: a shared normalisation group, a split subentry, an enriched sigma_tot set)
    and Pb_0 (natural sigma_tot), the window and flag tables."""
    d = tmp_path / "data" / "elm"
    comps = [{"group": "E0001/xs/Pb-208", "fraction": 0.05, "kind": "scale", "reason": "shared"}]
    ang = [_rec("E0001002", norm_group="E0001/xs/Pb-208", normalization_components=comps),
           _rec("E0001003", E=12.0, norm_group="E0001/xs/Pb-208", normalization_components=comps),
           _rec("F0002002", run="main", norm_group="F0002002", flag_notes={"1": "measured later"}),
           _rec("F0002002", run="1", norm_group="F0002002", flag_notes={"1": "measured later"}),
           _rec("G0003002", E=30.0, status="excluded")]
    tot = [_rec("10047092", "neutron_total", None, target="Pb-208", norm_group="10047",
                composition={"kind": "enriched", "isotopes": [[204, 82, 0.02], [207, 82, 0.278], [208, 82, 0.702]],
                             "note": "208Pb 0.702"})]
    nat = [_rec("41518002", "neutron_total", None, target="Pb-0", natural_target=True)]
    for sec, stem, recs in (("elastic_diff_xs", "Pb_208", ang), ("neutron_total", "Pb_208", tot),
                            ("neutron_total", "Pb_0", nat)):
        (d / sec).mkdir(parents=True, exist_ok=True)
        (d / sec / f"{stem}.json").write_text(json.dumps(recs))
    (d / "excluded.json").write_text(json.dumps({"corpus": "elm", "sectors": {"elastic_diff_xs": {"excluded": [
        {"subentry": "H0004002", "target": "Pb-208", "energy": 5.0,
         "chain": [{"op": "exclude", "stage": "read", "reason": "no uncertainty given in EXFOR"}]}]}}}))
    (tmp_path / "spec").mkdir()
    (tmp_path / "spec" / "windows.csv").write_text(WINDOWS)
    (tmp_path / "spec" / "flags.csv").write_text("subentry,flag,kind,reason\nF0002002,1,run,separate measurement\n")
    return tmp_path


# --------------------------------------------------------------------------------------------------------------------
# items: schema, file, merge
# --------------------------------------------------------------------------------------------------------------------

def test_item_schema():
    it = I.Item("elm", "Pb_208", "flag", "look", "t", subentry="F0002002", record="F0002002 run 1")
    assert I.Item.from_dict(it.to_dict()) == it
    with pytest.raises(ValueError, match="level"):
        I.Item("elm", "Pb_208", "flag", "urgent", "t")
    with pytest.raises(ValueError, match="names its subentry"):
        I.Item("elm", "Pb_208", "flag", "info", "t", record="F0002002 run 1")
    with pytest.raises(ValueError, match="not a data set"):
        I.Item("elm", "Pb_208", "flag", "info", "t", subentry="F0002002", record="E0001002")
    with pytest.raises(ValueError, match="unknown item fields"):
        I.Item.from_dict({**it.to_dict(), "verdict": "ok"})


def test_items_file_round_trip(tmp_path):
    its = [I.Item("elm", "Pb_208", "flag", "info", "a", source="flags"),
           I.Item("elm", "Pb_208", "window", "decide", "b", source="notes")]
    I.write(its, tmp_path / "review_items.json")
    assert I.read(tmp_path / "review_items.json") == its
    doc = json.loads((tmp_path / "review_items.json").read_text())
    assert doc["counts"]["by_level"] == {"info": 1, "decide": 1}
    assert doc["counts"]["by_source"] == {"flags": {"info": 1}, "notes": {"decide": 1}}


def test_items_merge_by_record():
    rows = [("row-1", "F0002002 run main"), ("row-2", "F0002002 run 1"), ("row-3", "E0001002")]
    sub = I.Item("elm", "Pb_208", "flag", "info", "every run", subentry="F0002002")
    run = I.Item("elm", "Pb_208", "flag", "look", "one run", subentry="F0002002", record="F0002002 run 1")
    sys_ = I.Item("elm", "Pb_208", "window", "decide", "the system")
    gone = I.Item("elm", "Pb_208", "flag", "info", "no row", subentry="Z9999002")
    by, apart = I.attach([sub, run, sys_, gone], rows)
    assert by == {"row-1": [sub], "row-2": [sub, run], "row-3": []}
    assert apart == [sys_, gone]


def test_adding_a_producer_is_one_registration(build):
    @I.producer("test_extra")
    def extra(ctx):
        yield I.Item("elm", "Pb_208", "extra", "look", "from a new tool")

    try:
        got = I.collect(I.Context(build), ["test_extra"])
        assert [(it.source, it.title) for it in got] == [("test_extra", "from a new tool")]
        assert "test_extra" in I.counts(got)["by_source"]
        assert "## test_extra (1 items: 0 decide, 1 look, 0 info)" in I.markdown(got)
    finally:
        I.PRODUCERS.pop("test_extra")


def test_context_covers_only_its_systems(build):
    ctx = I.Context(build, [("elm", "Pb_208")])
    got = I.collect(ctx, ["odd_a"])
    assert {it.system for it in got} == {"Pb_208"}
    assert I.Context(build).all_systems == [("elm", "Pb_0"), ("elm", "Pb_208")]


# --------------------------------------------------------------------------------------------------------------------
# producers on mock data
# --------------------------------------------------------------------------------------------------------------------

def test_windows_producer(build, tmp_path):
    """A row with a window band is a look; a row without one is the system's rule (the dossier's table), no item."""
    got = [it for it in I.collect(I.Context(build), ["windows"])
           if it.kind == "window"]
    assert [(it.system, it.level) for it in got] == [("Pb_0", "look")]
    assert "W_int band 0.32-0.64" in got[0].title and got[0].evidence == "evidence/windows.md#n-pb"


def test_no_producer_compares_with_an_earlier_build():
    """The dossier states the final curation: no change-log producer (the change gate is its own tool)."""
    import nn_corpora.review.producers  # noqa: F401
    from nn_corpora.review import changes as CH

    assert set(I.PRODUCERS) == {"windows", "kd03_distance", "odd_a", "norm_groups", "duplicates", "flags",
                                "flag_census", "preliminary", "notes"}
    assert not hasattr(CH, "to_json")


def test_odd_a_producer(build):
    got = I.collect(I.Context(build), ["odd_a"])
    rec = [it for it in got if it.subentry == "10047092"]
    assert len(rec) == 1 and rec[0].level == "look" and "27.8%" in rec[0].title and rec[0].record == "10047092"
    nat = [it for it in got if it.system == "Pb_0"]
    assert nat and not nat[0].subentry and nat[0].level == "look"          # natPb: 207Pb 22.1 %


def test_norm_groups_producer(build, monkeypatch):
    """An entry split into groups by its references is a look; a shared group (the rule applied) is no item."""
    from nn_corpora import x4text

    path = build / "data/elm/elastic_diff_xs/Pb_208.json"
    recs = json.loads(path.read_text())
    recs.append(_rec("E0001004", E=14.0, norm_group="E0001004"))
    path.write_text(json.dumps(recs))
    bib = {"E0001": {"E0001001": ("BIB", "REFERENCE  (J,PR,1,1,1970)", "ENDBIB"), "E0001002": (), "E0001003": (),
                     "E0001004": ("BIB", "REFERENCE  (J,NP,2,2,1971)", "ENDBIB")}}
    monkeypatch.setattr(x4text, "subentries", lambda e: bib.get(e) or (_ for _ in ()).throw(FileNotFoundError(e)))
    got = I.collect(I.Context(build), ["norm_groups"])
    assert [(it.system, it.level) for it in got] == [("Pb_208", "look")]
    assert "E0001004: (J,NP,2,2,1971)" in got[0].text and "E0001002: (J,PR,1,1,1970)" in got[0].text
    bib["E0001"]["E0001004"] = ()
    assert I.collect(I.Context(build), ["norm_groups"]) == []


def test_flags_producers(build, tmp_path):
    got = I.collect(I.Context(build), ["flags"])
    assert [(it.subentry, it.title) for it in got] == [("F0002002", "EXFOR FLAG: 1 run")]
    census = tmp_path / "census.json"
    census.write_text(json.dumps({"subentries": {
        "F0002002": {"category": {"1": "run", "2": "unclear"}, "notes": {"2": "a second detector?"}},
        "E0001002": {"category": {"1": "drop"}, "notes": {"1": "bad point"}},
        "Z9999002": {"category": {"1": "unclear"}}}}))
    got = I.collect(I.Context(build, inputs={"census": census}), ["flag_census"])
    assert sorted((it.subentry, it.level) for it in got) == [("E0001002", "look"), ("F0002002", "look")]
    assert "flag 2 unclear" in next(it.title for it in got if it.subentry == "F0002002")


def test_preliminary_producer(build, monkeypatch):
    from nn_corpora import decisions as D
    from nn_corpora import x4text

    bib = {"E0001": {"E0001001": ("BIB", "STATUS     (PRELM) Preliminary data", "ENDBIB"), "E0001002": (),
                     "E0001003": ()},
           "41518": {"41518001": ("BIB", "TITLE      Preliminary results of the measurements", "ENDBIB"),
                     "41518002": ()},
           "G0003": {"G0003002": ("BIB", "STATUS     (PRELM)", "ENDBIB")}}
    monkeypatch.setattr(x4text, "subentries", lambda e: bib.get(e) or (_ for _ in ()).throw(FileNotFoundError(e)))
    monkeypatch.setitem(D.PRELIMINARY, "E0001003", None)
    got = {(it.subentry, it.level): it for it in I.collect(I.Context(build), ["preliminary"])}
    assert ("E0001002", "decide") in got and "not in decisions.PRELIMINARY" in got[("E0001002", "decide")].title
    rows = {r["EXFORAccessionNumber"]: r for r in json.loads((build / "data/elm/elastic_diff_xs/Pb_208.json").read_text())}
    assert rows["E0001002"]["curation"]["status"] == "use"
    assert ("E0001003", "info") in got                                   # registered
    assert "(not in use)" in got[("G0003002", "info")].title             # excluded anyway: context only
    assert got[("41518002", "info")].text.startswith("TITLE: Preliminary results")
    assert ("H0004002", "look") in got                                   # not in the database: not checked


NOTES = ROOT / "tests" / "fixtures" / "review_notes.yaml"


def test_notes_producer(build, tmp_path):
    ctx = I.Context(build, inputs={"notes": NOTES})
    got = I.collect(ctx, ["notes"])
    assert [(it.system, it.subentry, it.record, it.level) for it in got] == [
        ("Pb_0", "", "", "decide"), ("Pb_208", "10047092", "", "decide"),
        ("Pb_208", "F0002002", "F0002002 run 1", "look"), ("Pb_208", "E0001002", "", "info"),
        ("Pb_208", "E0001003", "", "info")]
    f = tmp_path / "notes.yaml"
    f.write_text("- {subentry: '99999002', level: info, title: nowhere}\n")
    ctx = I.Context(build, inputs={"notes": f})
    assert I.collect(ctx, ["notes"]) == [] and "99999002" in ctx.warnings[0]


@pytest.mark.parametrize("note, error", [
    ("{system: elm/Pb_0, level: decide, title: t, verdict: ok}", "unknown fields"),
    ("{level: look, title: t}", "its target"),
    ("{system: elm/Pb_0, title: t}", "level are required"),
    ("{system: elm/Pb_0, level: urgent, title: t}", "is not decide, look or info"),
    ("{system: elm/Pb_0, level: look, title: t, text: '" + "word " * 70 + "'}", "over 300 characters"),
    ("{record: 'F0002002 run 1', subentry: E0001002, level: look, title: t}", "not a data set"),
])
def test_a_note_targets_one_place_has_a_level_and_is_short(build, tmp_path, note, error):
    f = tmp_path / "notes.yaml"
    f.write_text(f"- {note}\n")
    with pytest.raises(ValueError, match=error):
        I.collect(I.Context(build, inputs={"notes": f}), ["notes"])


def test_a_note_is_not_written_twice(build, tmp_path):
    f = tmp_path / "notes.yaml"
    f.write_text("- {subentry: '10047092', level: look, title: same}\n" * 2)
    with pytest.raises(ValueError, match="a second note"):
        I.collect(I.Context(build, inputs={"notes": f}), ["notes"])


def test_a_note_does_not_repeat_the_records_or_the_producers(build, tmp_path):
    """Hand notes say what nothing else says: one that restates a record's FLAG note, the flag table or another
    producer's item is refused (readability: no note proliferation)."""
    f = tmp_path / "notes.yaml"
    f.write_text("- {subentry: F0002002, level: info, title: flag 1, text: 'separate measurement'}\n")
    I.collect(I.Context(build, inputs={"notes": f}), ["notes", "flags"])          # too short to restate anything
    path = build / "data/elm/elastic_diff_xs/Pb_208.json"
    recs = json.loads(path.read_text())
    recs[0]["notes"] = ["the second detector was moved to forward angles after the first run"]
    path.write_text(json.dumps(recs))
    for sub, text in (("E0001002", "after the first run the second detector moved to forward angles"),  # the record
                      ("F0002002", "EXFOR flag 1 marks a run: a separate measurement"),         # the flag table
                      ("10047092", "the enriched sample's odd-A fraction is 27.8 % after the cut")):  # odd_a
        f.write_text(f"- {{subentry: '{sub}', level: look, title: restated, text: \"{text}\"}}\n")
        with pytest.raises(ValueError, match="repeat what the records or the producers state"):
            I.collect(I.Context(build, inputs={"notes": f}), ["notes", "flags", "odd_a"])
    assert I.repeats("the runs of flag 1 are a separate measurement, measured later", "separate measurement; "
                     "measured later; the runs of flag 1") and not I.repeats("keep it", "keep it")

def test_colour_is_the_normalisation_group_stable_and_in_fixed_order():
    a = dict(_rec("E0001002", E=12.0), norm_group="E0001/xs")
    b = dict(_rec("E0001003", E=14.0), norm_group="E0001/xs")
    c = _rec("F0002002", E=5.0)
    d = _rec("G0003002", E=20.0)
    pal = R.Palette({"elastic_diff_xs": [d, b, a, c]})
    base = R._base_colours()
    assert pal.of(c) == base[0] and pal.of(a) == pal.of(b) == base[1] and pal.of(d) == base[2]  # by lowest energy
    assert R.Palette({"elastic_diff_xs": [c, a, b, d]}).of(a) == pal.of(a)                       # stable
    assert [k for _, k, _, _ in pal.legend()] == ["F0002002", "E0001/xs", "G0003002"]


def test_runs_share_colour_and_marker_and_differ_in_fill():
    runs = [_rec("F0002002", run=r) for r in ("main", "1", "2")]
    pal = R.Palette({"elastic_diff_xs": runs})
    assert len({pal.of(r) for r in runs}) == 1
    marks = P.slot_markers(runs)
    assert len(set(marks)) == 1
    faces = [P._marker_kw(r, pal.of(r), marks[0])["mfc"] for r in runs]
    assert faces[0] == pal.of(runs[0]) and len({str(f) for f in faces}) == 3
    assert P._marker_kw(dict(runs[1], curation={"status": "excluded", "reasons": ["x"]}), "C0", "o")["mfc"] == "white"


# --------------------------------------------------------------------------------------------------------------------
# the page
# --------------------------------------------------------------------------------------------------------------------

def test_rows_every_data_set_and_the_left_out_ones(build):
    ctx = I.Context(build)
    rows = PG.build_rows(ctx.records("elm", "Pb_208"), ctx.excluded("elm", "Pb_208"))
    assert [(r.n, r.sector, r.key) for r in rows] == [
        (1, "elastic_diff_xs", "E0001002"), (2, "elastic_diff_xs", "E0001003"),
        (3, "elastic_diff_xs", "F0002002 run main"), (4, "elastic_diff_xs", "F0002002 run 1"),
        (5, "elastic_diff_xs", "G0003002"), (6, "neutron_total", "10047092"), (7, "elastic_diff_xs", "H0004002")]
    assert rows[-1].left_out["reason"] == "no uncertainty given in EXFOR"
    assert PG.status_line(rows[4])[0] == "excluded 1"


def test_badges_drawn_on_the_sets_with_notes(build):
    import matplotlib.pyplot as plt

    ctx = I.Context(build)
    recs = ctx.records("elm", "Pb_208")["elastic_diff_xs"]
    fig, _ = next(P.differential_figures("Pb_208", "dsdo", "neutron", recs, R.Palette({"elastic_diff_xs": recs}),
                                         "elm", kd=False, badges={"E0001003": 2}))
    ax = fig.axes[0]
    assert [t.get_text() for t in ax.texts if t.get_text() == "2"] == ["2"]
    assert any(t.get_text().startswith("[2] E0001003") for t in ax.get_legend().get_texts())
    plt.close(fig)


def test_verdicts_merge_into_the_log(tmp_path):
    log = tmp_path / "review_log.md"
    log.write_text("# Review log\n\n## elm (1 systems)\n\n| system | verdict |\n|---|---|\n| natPb | |\n")
    f = tmp_path / "v.csv"
    head = ",".join(PG.VERDICT_COLUMNS)
    f.write_text(head + "\nelm,Pb_208,1,elastic_diff_xs,E0001002,use 1,0,1,0,ok,,\n"
                 "elm,Pb_208,2,elastic_diff_xs,E0001003,use 1,0,0,1,,,\n")
    assert PG.merge_verdicts([f], log) == 1
    f.write_text(head + "\nelm,Pb_208,1,elastic_diff_xs,E0001002,use 1,0,1,0,changes,drop point 3,a | b\n")
    assert PG.merge_verdicts([f], log) == 1
    text = log.read_text()
    assert text.startswith("# Review log") and "| natPb | |" in text
    assert text.count("| elm | Pb_208 | E0001002 | elastic_diff_xs |") == 1
    assert "| changes | drop point 3 | a / b |" in text


def test_dossier_end_to_end_on_a_small_real_system(tmp_path, monkeypatch):
    """Sr_88 of the committed corpus (a σ_tot set, a dσ/dΩ and an A_y record): items, the page, its rows and figures,
    the verdict CSV and the index."""
    talys = tmp_path / "talys"
    (talys / "structure" / "masses").mkdir(parents=True)
    monkeypatch.setenv("NN_TALYS_DIR", str(talys))
    monkeypatch.setattr(P.kd03, "CACHE", tmp_path / "no_cache")
    ctx = I.Context(ROOT, [("elm", "Sr_88")])
    names = [n for n in I.PRODUCERS if n != "preliminary" or os.environ.get("X43I_DATAPATH")] or None
    its = I.collect(ctx, names)
    its.append(I.Item("elm", "Sr_88", "note", "decide", "a test decision", subentry="10729004", source="test"))
    out = tmp_path / "review"
    page = PG.Dossier(ctx, "elm", "Sr_88", its, out, compute_kd=False, traces=True).write()
    html = page.read_text()
    for head in ("1. Decisions for this system", "2. The system's rules", "3. Curated data", "4. Data sets",
                 "5. σ_tot averaging per set"):
        assert head in html
    assert "a test decision" in html and 'href="#row-' in html
    n_rows = html.count('<tr id="row-')
    assert n_rows >= 3
    assert len(list((out / "elm" / "Sr_88").glob("fig_*.png"))) >= 3
    lines = (out / "elm" / "Sr_88_verdicts.csv").read_text().splitlines()
    assert lines[0] == ",".join(PG.VERDICT_COLUMNS) and len(lines) == n_rows + 1
    idx = PG.index(ctx, its, out).read_text()
    assert 'href="elm/Sr_88.html"' in idx
    assert np.all([lv in idx for lv in I.LEVELS])


def test_a_crowded_target_keeps_one_colour_per_group_and_repeats_with_a_variant():
    """More normalisation groups than colours: every group keeps its colour in every figure; the colours repeat and
    the repeat is a later variant (dashed / dotted error bars, another marker in the σ figures)."""
    nb = len(R._base_colours())
    recs = [_rec(f"X{i:04d}002", E=1.0 + i) for i in range(nb + 8)]
    pal = R.Palette({"elastic_diff_xs": recs})
    assert [pal.of(r) for r in recs[:nb]] == R._base_colours()
    assert pal.of(recs[nb + 3]) == pal.of(recs[3]) and pal.variant(recs[nb + 3]) == 1 and pal.variant(recs[3]) == 0
    assert not hasattr(pal, "for_figure")
    fig = P.integral_figure("Pb_208", "neutron_total", [dict(r, sector="neutron_total") for r in recs],
                            R.Palette({"neutron_total": [dict(r, sector="neutron_total") for r in recs]}), "elm",
                            kd=False)
    assert len(fig.axes) == len(P.decades(np.concatenate([r["data"]["x"] for r in recs])))   # one per decade
    import matplotlib.pyplot as plt
    plt.close(fig)


def test_one_subentry_at_several_energies_in_a_slot_is_told_apart():
    a, b, c = _rec("X0001002", E=4.0), _rec("X0001002", E=4.5), _rec("X0002002", E=4.2)
    assert P._energies_of_a_subentry([a, c, b]) == {id(a): 0, id(b): 1}


def test_sigma_tot_piece_narrower_than_an_average_is_named():
    x = np.concatenate([np.linspace(1.2, 2.0, 50), np.linspace(10.3, 13.5, 50)])
    assert P.pieces_without_averages(x, [2.0, 10.24], np.array([1.5])) == [(10.3, 13.5)]
def test_dossier_names_the_window_rows_of_natural_samples(build):
    """A figure with natural-sample records names the element's _0 row as well (the dossier's W_ang line)."""
    ctx = I.Context(build, [("elm", "Pb_208")])
    D = PG.Dossier(ctx, "elm", "Pb_208", [], build / "review", compute_kd=False)
    assert [w.label for w in D._window_rows([{}], "n")] == ["208Pb(n)"]
    assert [w.label for w in D._window_rows([{"natural_target": True}], "n")] == ["208Pb(n)", "natPb(n)"]
    assert P.w_ang_label(D._window_rows([{"natural_target": True}], "n")).endswith("(natPb(n) row)")


def test_row_facts_list_the_data_in_window_bands():
    """No status 'check': an angular record carries a band mark, an integral record its band ranges (status use)."""
    ang = _rec("Z9999005", E=4.0)
    ang["curation"]["window_band"] = {"window": "ang", "range_MeV": [2.56, 5.12], "reason": "between the edges",
                                      "evidence": "structure fades"}
    assert "in a window band: between the edges" in PG.record_facts(ang)
    tot = _rec("Z9999004", "neutron_total", None)
    tot["data"]["x"] = [1.0, 3.0, 4.0, 6.0]
    tot["data"]["y"] = tot["data"]["y_err"] = [1.0] * 4
    tot["selection"] = {"band_e_range_MeV": [[2.56, 5.12]]}
    assert "2 points in the window band 2.56–5.12 MeV" in PG.record_facts(tot)


def test_dossier_collapses_info_and_leaves_out_what_the_row_already_shows(build):
    """decide and look items are listed; info items are collapsed per row; an info item that restates the row's chain
    summary is not repeated."""
    ctx = I.Context(build, [("elm", "Pb_208")])
    its = [I.Item("elm", "Pb_208", "flag", "look", "the flagged run reads lower", subentry="F0002002", source="t"),
           I.Item("elm", "Pb_208", "flag", "info", "context", "an unrelated remark about the detector geometry",
                  subentry="F0002002", source="t"),
           I.Item("elm", "Pb_208", "flag", "info", "FLAG", "flag 1 runs: a separate measurement, measured later",
                  subentry="F0002002", source="t")]
    path = build / "data/elm/elastic_diff_xs/Pb_208.json"
    recs = json.loads(path.read_text())
    for r in recs:
        if r["EXFORAccessionNumber"] == "F0002002":
            r["notes"] = ["flag 1 runs: a separate measurement, measured later"]
    path.write_text(json.dumps(recs))
    D = PG.Dossier(ctx, "elm", "Pb_208", its, build / "review", compute_kd=False)
    row = next(r for r in D.rows if r.key == "F0002002 run 1")
    assert [it.title for it in row.items] == ["the flagged run reads lower", "context"]
    html = PG.items_html(row.items)
    assert html.index("the flagged run reads lower") < html.index("<details><summary class=muted>1 info</summary>")


def test_sigma_tot_use_is_computed_from_the_build(build):
    """The final σ_tot use of a system, from the records and the window row: written from, used from, points in use
    of the written points, records without a point in use (look); the numbers never come from a note."""
    path = build / "data/elm/neutron_total/Pb_208.json"
    recs = json.loads(path.read_text())
    low = _rec("Z9999002", "neutron_total", None, target="Pb-208", status="excluded")
    low["data"]["x"] = [0.5, 0.9, 1.1]
    path.write_text(json.dumps(recs + [low]))
    got = {it.system: it for it in I.collect(I.Context(build), ["windows"]) if it.kind == "σ_tot use"}
    from nn_corpora import windows as W

    w = W.load(build / "spec/windows.csv").rows[("elm", "Pb_208", "n")]
    assert got["Pb_208"].level == "look" and got["Pb_208"].projectile == "n"
    assert got["Pb_208"].text == (f"Written from {w.write_from:g} MeV, used from {w.use_from:g}: 3 of 6 written points "
                                  f"in use; 1 record has no point from {w.use_from:g} MeV and is excluded (Z9999002).")
    assert got["Pb_0"].level == "info" and ": 3 of 3 written points in use." in got["Pb_0"].text


def test_a_note_without_text_marks_the_items_of_its_kind(build, tmp_path):
    """A hand note can make a computed item a decision without restating its numbers."""
    f = tmp_path / "notes.yaml"
    f.write_text("- {system: elm/Pb_208, projectile: n, kind: σ_tot use, level: decide, title: is this the edge, "
                 "evidence: open item 3}\n- {system: elm/Pb_208, kind: nothing like it, level: look, title: lonely}\n")
    ctx = I.Context(build, inputs={"notes": f})
    got = I.collect(ctx, ["windows", "notes"])
    it = next(i for i in got if i.kind == "σ_tot use" and i.system == "Pb_208")
    assert it.level == "decide" and it.title.startswith("is this the edge: ") and it.evidence.endswith("open item 3")
    assert it.source == "windows" and not any(i.title == "is this the edge" for i in got)
    assert any(i.title == "lonely" for i in got) and "marks no" in ctx.warnings[0]


def test_sigma_tot_use_counts_the_data_sets_not_written(build):
    """A system whose σ_tot data all end below the window's written-from edge has no file; its item says so."""
    from nn_corpora import windows as W

    csv = build / "spec/windows.csv"
    csv.write_text(csv.read_text() + "elm,Zr_92,n,floor-1.28,floor-0.64,,,,data,evidence/windows.md#n-zr,fluctuations\n")
    wf = W.load(csv).rows[("elm", "Zr_92", "n")].write_from
    ex = json.loads((build / "data/elm/excluded.json").read_text())
    ex["sectors"]["neutron_total"] = {"excluded": [
        {"entry": "Z0001", "subentry": f"Z000100{i}", "target": "Zr-92", "projectile": "neutron", "quantity": "SIG",
         "chain": [{"op": "exclude", "reason": f"every point below {wf:g} MeV (written from {wf:g} MeV, ...)"}]}
        for i in (2, 3)]}
    (build / "data/elm/excluded.json").write_text(json.dumps(ex))
    got = {it.system: it for it in I.collect(I.Context(build), ["windows"]) if it.kind == "σ_tot use"}
    assert got["Zr_92"].level == "look" and got["Zr_92"].title.endswith("σ_tot: no point written")
    assert got["Zr_92"].text.endswith(f"no σ_tot point is written; 2 records end below {wf:g} MeV and are not "
                                      "written (Z0001002, Z0001003).")


def test_sigma_tot_use_of_test_data_and_dropped_bands(build):
    """Out-of-domain σ_tot counts as test data, not as unused; a W_int band above the floor is named as not written."""
    csv = build / "spec/windows.csv"
    csv.write_text(csv.read_text().replace("elm,Pb_208,n,floor-2.56,floor-1.28,", "elm,Pb_208,n,floor-12.2,2-10.24,"))
    path = build / "data/elm/neutron_total/Pb_208.json"
    recs = json.loads(path.read_text())
    for r in recs:
        r["out_of_domain"] = True
    path.write_text(json.dumps(recs))
    it = next(i for i in I.collect(I.Context(build), ["windows"]) if i.kind == "σ_tot use" and i.system == "Pb_208")
    assert "not written inside 2-10.24 MeV" in it.text and "(as test data" in it.text and it.level == "info"


def test_a_used_integral_set_far_from_kd03_is_a_look(build, monkeypatch):
    """Far from KD03 on average, or offset as a whole: look; points inside W_int do not count."""
    import nn_corpora.review.producers as PR

    path = build / "data/elm/neutron_total/Pb_208.json"
    near = _rec("N0001002", "neutron_total", None, target="Pb-208")
    far = _rec("N0002002", "neutron_total", None, target="Pb-208")
    low = _rec("N0003002", "neutron_total", None, target="Pb-208")
    near["data"] = {"x": [2.0, 5.0, 20.0], "y": [5.2, 4.8, 5.1], "y_err": [0.1] * 3}
    far["data"] = {"x": [9.0], "y": [7.4], "y_err": [0.2]}
    low["data"] = {"x": [0.5, 0.8, 3.0], "y": [9.0, 9.0, 5.0], "y_err": [0.1] * 3}  # far only inside W_int (< 1.28)
    path.write_text(json.dumps([near, far, low]))
    monkeypatch.setattr(P, "kd_integral", lambda stem, proj, compute=True: (np.array([0.01, 300.0]),
                                                                             np.array([5.0, 5.0])))
    got = [it for it in I.collect(I.Context(build, [("elm", "Pb_208")]), ["kd03_distance"])]
    assert [(it.record, it.level) for it in got] == [("N0002002", "look")]
    assert got[0].title.endswith("+48% from KD03 on average") and f"{PR.KD03_FAR:.0%}" in got[0].text
    assert PR.kd03_distance_of(np.full(30, -0.07)) == "offset" and PR.kd03_distance_of(np.full(10, -0.07)) is None
    assert PR.kd03_distance_of(np.r_[np.full(15, -0.2), np.full(15, 0.1)]) is None


def test_a_subentry_at_many_energies_in_a_slot_gets_one_range_label():
    few = [_rec("X0001002", E=4.0), _rec("X0001002", E=4.5)]
    many = [_rec("X0002002", E=4.0 + 0.1 * i) for i in range(5)]
    got = P.energy_labels(few + many + [_rec("X0003002", E=4.2)])
    assert [got.get(id(r)) for r in few] == [None, "4–4.5 MeV (2 energies)"]
    assert [got.get(id(r)) for r in many] == [None] * (len(many) - 1) + ["4–4.4 MeV (5 energies)"]
    assert len(got) == 2


# --------------------------------------------------------------------------------------------------------------------
# duplicates, keep lists, consistency links, context, correlated systematics
# --------------------------------------------------------------------------------------------------------------------

def test_duplicates_producer(build):
    """A data set whose x, y and y_err repeat another subentry's is a look on both; runs of one subentry and the
    *_direct copies are not duplicates."""
    d = build / "data" / "elm" / "elastic_diff_xs"
    recs = json.loads((d / "Pb_208.json").read_text())
    copy = _rec("J0005002", E=40.0, norm_group="J0005002")                     # E0001002's points at another energy
    recs.append(copy)
    (d / "Pb_208.json").write_text(json.dumps(recs))
    got = [it for it in I.collect(I.Context(build), ["duplicates"])]
    subs = {it.subentry for it in got}
    assert "J0005002" in subs and "E0001002" in subs and "F0002002" in subs   # every set with these points
    it = next(i for i in got if i.subentry == "J0005002")
    assert it.level == "look" and it.record == "J0005002" and "E0001002" in it.title
    assert PR.fingerprint(_rec("K0006002")) == PR.fingerprint(_rec("K0007002", E=3.0))
    short = _rec("K0006002")
    short["data"] = {"x": [1.0], "y": [1.0], "y_err": [0.1]}
    assert PR.fingerprint(short) is None


def _consistency(tmp_path, keep):
    d = tmp_path / "cons" / "elm" / "neutron_total"
    d.mkdir(parents=True)
    (d / "summary.json").write_text(json.dumps({"keep": keep}))
    (d / "target_Pb_208.png").write_bytes(b"png")
    (tmp_path / "cons" / "elm" / "neutron_total.html").write_text("<html></html>")
    return tmp_path / "cons"


def test_keep_list_and_consistency_links(build, tmp_path):
    cons = _consistency(tmp_path, {"Pb_208": [["10047092", "99999002"], "proposed"]})
    ctx = I.Context(build, [("elm", "Pb_208")])
    D = PG.Dossier(ctx, "elm", "Pb_208", [], build / "review", compute_kd=False, consistency=cons)
    links = dict(D.consistency_links())
    href = links["consistency report (neutron_total)"]
    assert href.endswith("neutron_total.html#Pb_208")
    assert (build / "review" / "elm" / href.split("#")[0]).resolve() == (cons / "elm" / "neutron_total.html").resolve()
    html = D.keep_html()
    assert "keep list (proposed)" in html and "10047092" in html and "not in this system's files" in html
    assert 'href="#row-' in html and "#keep-Pb_208" in html
    assert PG.Dossier(ctx, "elm", "Pb_208", [], build / "review", compute_kd=False).keep_html() == ""


def test_an_isotope_that_is_most_of_its_element_shows_the_element_as_context(build):
    ctx = I.Context(build)
    assert PG.context_stem(ctx, "elm", "Pb_208") is None              # 52 % of natPb
    assert PG.context_stem(ctx, "elm", "Pb_0") is None
    d = build / "data" / "elm_light" / "neutron_total"
    d.mkdir(parents=True)
    for stem in ("C_0", "C_12"):
        (d / f"{stem}.json").write_text(json.dumps([_rec("10884005", "neutron_total", None, target=stem)]))
    assert PG.context_stem(I.Context(build), "elm_light", "C_12") == "C_0"


def test_sigma_tot_terms_and_correlation_on_the_page(build, tmp_path, monkeypatch):
    """The dossier's σ_tot section: a table of the correlated groups with the rows in each, the correlation figure,
    and the trace page of a σ_tot record lists its correlated terms; systematics.html is linked."""
    from nn_corpora.review import systematics as S

    d = build / "data" / "elm" / "neutron_total"
    drift = {"group": "13569/drift", "fraction": 0.0679, "kind": "shape", "form": "linear above E0",
             "mode": "high_energy_drift", "E0_MeV": 50, "E_ref_MeV": 300}
    x = np.geomspace(10, 300, 30).tolist()
    recs = [_rec(s, "neutron_total", None, target="Pb-208", norm_group=s,
                 data={"x": x, "y": [5.0] * 30, "y_err": [0.1] * 30},
                 normalization_components=[{"group": s, "fraction": 0.01, "kind": "scale", "reason": "sample"}, drift])
            for s in ("13569018", "13732002")]
    (d / "Pb_208.json").write_text(json.dumps(recs))
    S._members.cache_clear()
    monkeypatch.setattr(P.kd03, "CACHE", tmp_path / "no_cache")
    ctx = I.Context(build, [("elm", "Pb_208")])
    D = PG.Dossier(ctx, "elm", "Pb_208", [], build / "review", compute_kd=False, sigma_tot=False,
                   window_figures=False)
    D.make_figures()
    html = D.sigma_tot_terms_html()
    assert "13569/drift" in html and "high_energy_drift" in html and "corr_neutron_total.png" in html
    assert (build / "review" / "elm" / "Pb_208" / "corr_neutron_total.png").exists()
    row = next(r for r in D.rows if r.sector == "neutron_total")
    page = (build / "review" / "elm" / D.make_traces(row)).read_text()
    assert "Correlated error terms" in page and "1 other record" in page and "systematics.html" in page


def test_systematics_page_explains_every_term_with_build_examples(tmp_path):
    """systematics.html: the drift amplitude computed from the overlap table (a = Σ d b / Σ b² / √2 = 0.068), the
    self-shielding steps, the τ widening, step terms and implausible errors, with worked examples from the build."""
    from nn_corpora.review import systematics as S

    d = tmp_path / "data" / "elm" / "neutron_total"
    d.mkdir(parents=True)
    table = [{"E_MeV": [100, 150], "deficit": [0.01, 0.03]}, {"E_MeV": [150, 200], "deficit": [0.04, 0.05]},
             {"E_MeV": [200, 250], "deficit": [0.06, 0.09]}, {"E_MeV": [250, 300], "deficit": [0.07, 0.1]}]
    modes = {"modes": {
        "normalisation": {"definition": "one scale term per physical sample", "default_fraction": 0.05},
        "high_energy_drift": {"form": "linear above E0", "E0_MeV": 50.0, "E_ref_MeV": 300.0, "evidence": "Pruitt",
                              "prior": {"amplitude": {"distribution": "half_normal", "scale": 0.0679},
                                        "overlap_table": table},
                              "group_key": "setup", "groups": {"14661/x/drift": {"setup": "LANSCE",
                                                                                  "records": ["14661008 (Ni-0)"]}}},
        "self_shielding_class": {"form": "tabulated", "definition": "u = w tau s", "s_edges_MeV": [1.63, 3.26, 6.5],
                                 "class_s": {"A": [0.04, 0.024, 0.0], "B": [0.02, 0.01, 0.0]},
                                 "element_s": {"20": [0.04, 0.04, 0.01]}, "prior": {"A": "c_A ~ N(1, 1)"},
                                 "cap": 0.3, "evidence": "pairs", "groups": {}},
        "self_shielding_tau": {"group_key": "<subentry>/self_shielding_tau", "records": ["14661008 (Ni-0)"]}}}
    (d.parent / "systematic_modes.json").write_text(json.dumps(modes))
    drift = {"group": "14661/x/drift", "fraction": 0.0679, "kind": "shape", "form": "linear above E0",
             "mode": "high_energy_drift", "E0_MeV": 50, "E_ref_MeV": 300}
    cls = {"group": "self_shielding/class_A", "fraction": 0.0139, "kind": "shape", "form": "tabulated",
           "mode": "self_shielding_class", "class": "A", "class_weight": 1, "s_steps": [0.04, 0.024, 0],
           "s_edges_MeV": [1.63, 3.26, 6.5], "E_MeV": [1.1, 2.7], "fraction_profile": [0.0139, 0.0083],
           "prior_mean_profile": [0.0139, 0.0083], "thickness_atoms_per_b": None}
    tau = {"group": "14661008/self_shielding_tau", "fraction": 0.0173, "kind": "shape", "form": "tabulated",
           "mode": "self_shielding_tau", "E_MeV": [1.1, 2.7], "fraction_profile": [0.0173, 0.0104]}
    x = np.geomspace(0.5, 300, 40).tolist()
    ni = _rec("14661008", "neutron_total", None, target="Ni-0", norm_group="14661008",
              data={"x": x, "y": [3.0] * 40, "y_err": [0.03] * 40},
              normalization_components=[{"group": "14661008", "fraction": 0.01, "kind": "scale"}, drift, cls, tau])
    fin = _rec("13569018", "neutron_total", None, target="Pb-208", norm_group="13569018",
               data={"x": x, "y": [5.0] * 40, "y_err": [0.1] * 40},
               normalization_components=[{"group": "13569018", "fraction": 0.005, "kind": "scale"}],
               implausible_point_errors={"e_range_MeV": [None, 50], "reason": "too small"})
    (d / "Ni_0.json").write_text(json.dumps([ni]))
    (d / "Pb_208.json").write_text(json.dumps([fin]))
    S._members.cache_clear()
    page = S.write_page(tmp_path / "data", tmp_path / "review").read_text()
    assert "<b>0.0679</b>" in page and "0.1575 / 1.64 / √2" in page
    for anchor in ("normalisation", "drift", "self_shielding", "tau", "step", "implausible", "examples"):
        assert f"id={anchor}>" in page
    assert "√(1.6² − 1) = 1.249" in page and "too small" in page
    assert "Pruitt 2020" in page and "natNi" in page and "Finlay 1993" in page
    assert "b(200 MeV) = (200 − 50) / (300 − 50) = 0.60" in page
    assert (tmp_path / "review" / "systematics" / "drift.png").exists()
    import re
    assert not re.search(r"\b(now|newly|previously)\b", page, re.I)
