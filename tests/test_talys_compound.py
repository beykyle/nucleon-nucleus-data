"""scripts/talys_compound.py: TALYS output parsing and the compound-elastic subtraction (no TALYS run needed)."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from nn_corpora import chain

ROOT = Path(__file__).resolve().parents[1]
spec_ = importlib.util.spec_from_file_location("talys_compound", ROOT / "scripts" / "talys_compound.py")
tc = importlib.util.module_from_spec(spec_)
spec_.loader.exec_module(tc)

ANG_N = """# header
#   E-incident [MeV]: 1.000000E+01
##     Angle           xs           Direct        Compound
##     [deg]         [mb/sr]       [mb/sr]       [mb/sr]
   0.000000E+00   4.000000E+03   3.990000E+03   1.000000E+01
   9.000000E+01   2.000000E+01   1.000000E+01   1.000000E+01
   1.800000E+02   3.000000E+01   1.800000E+01   1.200000E+01
"""
ALL_TOT = """# all.tot
##  E   Non-elastic  Elastic  Total  Compound_elast. Shape_elastic Reaction Compound_nonel. Direct Preequilibrium Direct_capture
##  [MeV] [mb] [mb] [mb] [mb] [mb] [mb] [mb] [mb] [mb] [mb]
 1.0E+01 1.9E+03 2.9E+03 4.8E+03 1.0E+02 2.8E+03 2.0E+03 1.5E+03 1.0E+02 3.0E+02 0.0E+00
 2.0E+01 2.0E+03 2.6E+03 4.6E+03 5.0E+01 2.55E+03 2.05E+03 1.4E+03 2.0E+02 4.0E+02 0.0E+00
"""


def test_parse_angular(tmp_path):
    f = tmp_path / "nn0010.000ang.L00"
    f.write_text(ANG_N)
    t = tc.parse_table(f)
    assert np.allclose(t["xs"], t["direct"] + t["compound"])
    assert list(t["angle"]) == [0, 90, 180]


def test_parse_all_tot(tmp_path):
    f = tmp_path / "all.tot"
    f.write_text(ALL_TOT)
    t = tc.parse_all_tot(f)
    assert np.allclose(t["elastic"], t["compound_elastic"] + t["shape_elastic"])
    assert np.allclose(t["reaction"] - t["nonelastic"], t["compound_elastic"])


def test_energy_tag():
    assert tc.energy_tag(10.0) == "0010.000" and tc.energy_tag(9.97) == "0009.970"


def test_ce_interpolation_in_cos_theta():
    table = {10.0: (np.array([0.0, 90.0, 180.0]), np.array([10.0, 10.0, 12.0]), np.array([4e3, 20.0, 30.0]),
                    np.full(3, np.nan))}
    ce = tc.ce_at(table, 10.0, np.array([90.0, 180.0, 120.0]), ratio=False)
    assert ce[0] == pytest.approx(10.0) and ce[1] == pytest.approx(12.0) and 10.0 < ce[2] < 12.0


def test_apply_subtracts_and_inflates_errors(tmp_path, monkeypatch):
    """Synthetic corpus: measured = TALYS xs; direct = measured - CE reproduces TALYS's Direct."""
    data = tmp_path / "data"
    sec = data / "elm" / "elastic_diff_xs"
    sec.mkdir(parents=True)
    tal = tmp_path / "cache" / "elm" / "elastic_diff_xs" / "n_Sn_120"
    tal.mkdir(parents=True)
    (tal / "angular.csv").write_text("E_MeV,angle_cm_deg,xs_mb_sr,direct_mb_sr,compound_mb_sr,ratio_rutherford\n"
                                     "10.000,0,4000,3990,10,nan\n10.000,90,20,10,10,nan\n10.000,180,30,18,12,nan\n")
    (tal / "meta.json").write_text(json.dumps({"talys_commit": "abcdef0"}))
    rec = {"EXFORAccessionNumber": "X0000002", "projectile": "neutron", "energy": 10.0, "y_units": "b/sr",
           "data": {"x": [90.0, 180.0], "y": [0.020, 0.030], "y_err": [0.001, 0.001]}, "notes": []}
    (sec / "Sn_120.json").write_text(json.dumps([rec]))
    monkeypatch.setattr(tc.spec, "DATA_DIR", data)
    monkeypatch.setattr(tc, "CACHE", tmp_path / "cache")
    tc.apply(type("A", (), {"corpus": "elm", "sector": "elastic_diff_xs"})())
    whole = json.loads((data / "elm" / "elastic_diff_xs_direct" / "Sn_120.json").read_text())[0]
    out = whole["data"]
    assert out["y"] == pytest.approx([0.010, 0.018])
    assert chain.compound_elastic(whole) == pytest.approx([0.010, 0.012])
    assert out["y_err"] == pytest.approx(np.hypot([0.001, 0.001], 0.3 * np.array([0.010, 0.012])))
    measured = chain.measured(whole)
    assert measured.y == pytest.approx([0.020, 0.030])
    assert measured.y_err == pytest.approx([0.001, 0.001]) and out["compound_uncertainty"] == 0.3
    assert not {"y_measured", "compound_elastic", "y_err_before_compound"} & set(out)  # schema v2
    assert "schema_version" not in whole and whole["notes"] == []
    # the model fraction uses TALYS's elastic (20, 30 mb/sr), not the measured values
    assert out["talys_model"] == pytest.approx([0.020, 0.030])
    assert out["ce_fraction_model"] == pytest.approx([0.5, 0.4])


def test_apply_to_a_separate_corpus_and_copy(tmp_path, monkeypatch):
    """--out-corpus keeps the sector name and sets the corpus; copy carries uncorrected sectors over unchanged."""
    data = tmp_path / "data"
    sec = data / "kduq_evaluated" / "neutron_elastic"
    sec.mkdir(parents=True)
    (sec / "neutron_elastic.bib").write_text("@misc{x}\n")
    tal = tmp_path / "cache" / "kduq_evaluated" / "neutron_elastic" / "n_Sn_120"
    tal.mkdir(parents=True)
    (tal / "angular.csv").write_text("E_MeV,angle_cm_deg,xs_mb_sr,direct_mb_sr,compound_mb_sr,ratio_rutherford\n"
                                     "10.000,0,4000,3990,10,nan\n10.000,90,20,10,10,nan\n10.000,180,30,18,12,nan\n")
    (tal / "meta.json").write_text(json.dumps({"talys_commit": "abcdef0"}))
    rec = {"EXFORAccessionNumber": "X0000002", "projectile": "neutron", "energy": 10.0, "y_units": "b/sr",
           "corpus": "kduq_evaluated", "sector": "neutron_elastic",
           "data": {"x": [90.0, 180.0], "y": [0.020, 0.030], "y_err": [0.001, 0.001]}, "notes": []}
    (sec / "Sn_120.json").write_text(json.dumps([rec]))
    ay = data / "kduq_evaluated" / "neutron_ay"
    ay.mkdir()
    ay_rec = {**rec, "sector": "neutron_ay", "y_units": "no-dim", "data": {"x": [90.0], "y": [0.1], "y_err": [0.01]}}
    (ay / "Sn_120.json").write_text(json.dumps([ay_rec]))
    monkeypatch.setattr(tc.spec, "DATA_DIR", data)
    monkeypatch.setattr(tc, "CACHE", tmp_path / "cache")

    tc.apply(type("A", (), {"corpus": "kduq_evaluated", "sector": "neutron_elastic",
                            "out_corpus": "kduq_evaluated_direct"})())
    out_dir = data / "kduq_evaluated_direct" / "neutron_elastic"
    out = json.loads((out_dir / "Sn_120.json").read_text())[0]
    assert out["corpus"] == "kduq_evaluated_direct" and out["sector"] == "neutron_elastic"
    assert out["data"]["y"] == pytest.approx([0.010, 0.018])
    assert "derived from the kduq_evaluated corpus" in out["notes"]
    assert (out_dir / "neutron_elastic.bib").exists()
    assert not (data / "kduq_evaluated" / "neutron_elastic_direct").exists()

    tc.copy(type("A", (), {"corpus": "kduq_evaluated", "sector": "neutron_ay",
                           "out_corpus": "kduq_evaluated_direct"})())
    copied = json.loads((data / "kduq_evaluated_direct" / "neutron_ay" / "Sn_120.json").read_text())[0]
    assert copied["corpus"] == "kduq_evaluated_direct" and copied["sector"] == "neutron_ay"
    assert copied["data"] == ay_rec["data"]
    # the source corpus is untouched
    assert json.loads((sec / "Sn_120.json").read_text())[0] == rec


def test_apply_does_not_subtract_twice_where_the_authors_did(tmp_path, monkeypatch):
    """A record of decisions.COMPOUND_SUBTRACTED_BY_AUTHORS keeps its measured values: CE 0, the reason in the step."""
    data = tmp_path / "data"
    sec = data / "kduq_evaluated" / "neutron_elastic"
    sec.mkdir(parents=True)
    tal = tmp_path / "cache" / "kduq_evaluated" / "neutron_elastic" / "n_Mg_0"
    tal.mkdir(parents=True)
    (tal / "angular.csv").write_text("E_MeV,angle_cm_deg,xs_mb_sr,direct_mb_sr,compound_mb_sr,ratio_rutherford\n"
                                     "11.010,0,4000,3990,10,nan\n11.010,90,20,10,10,nan\n11.010,180,30,18,12,nan\n")
    (tal / "meta.json").write_text(json.dumps({"talys_commit": "abcdef0"}))
    rec = {"EXFORAccessionNumber": "10633002", "projectile": "neutron", "energy": 11.01, "y_units": "b/sr",
           "corpus": "kduq_evaluated", "sector": "neutron_elastic",
           "data": {"x": [90.0, 180.0], "y": [0.020, 0.030], "y_err": [0.001, 0.001]}, "notes": []}
    (sec / "Mg_0.json").write_text(json.dumps([rec]))
    monkeypatch.setattr(tc.spec, "DATA_DIR", data)
    monkeypatch.setattr(tc, "CACHE", tmp_path / "cache")
    tc.apply(type("A", (), {"corpus": "kduq_evaluated", "sector": "neutron_elastic",
                            "out_corpus": "kduq_evaluated_direct"})())
    out = json.loads((data / "kduq_evaluated_direct" / "neutron_elastic" / "Mg_0.json").read_text())[0]
    assert out["data"]["y"] == pytest.approx([0.020, 0.030])
    assert out["data"]["y_err"] == pytest.approx([0.001, 0.001])
    assert chain.compound_elastic(out) == pytest.approx([0.0, 0.0])
    assert out["data"]["talys_model"] == pytest.approx([0.020, 0.030])  # TALYS's elastic kept for reference
    assert "the authors already removed compound elastic" in json.dumps(out["chain"])


def test_compound_subtracted_by_authors_covers_exfor_di():
    """Every elastic record whose EXFOR REACTION is the direct-interaction part (SF5 DI) is in the table, and every
    key of the table matches a record (needs the EXFOR database the data were built with)."""
    import re
    from nn_corpora import decisions, x4text
    try:
        x4text.x4_dir()
    except Exception:  # noqa: BLE001
        pytest.skip("no EXFOR database")
    di = re.compile(r"\([^()]*\([^()]*\)[^,()]*,DI,")
    subs = {rec["EXFORAccessionNumber"][:8]
            for path in tc.spec.DATA_DIR.glob("*/*/*.json") if "elastic" in path.parent.name
            for rec in json.loads(path.read_text())}
    missing, used = [], set()
    for sub in sorted(subs):
        try:
            lines = x4text.subentries(sub[:5]).get(sub, ())
        except FileNotFoundError:
            pytest.skip(f"EXFOR entry {sub[:5]} not in the database")
        reaction = " ".join(v for k, v in x4text.bib_fields(lines).items() if k.startswith("REACTION"))
        if decisions.compound_subtracted_by_authors(sub) is not None:
            used.update(k for k in (sub[:8], sub[:5]) if k in decisions.COMPOUND_SUBTRACTED_BY_AUTHORS)
        elif di.search(reaction):
            missing.append(sub)
    assert not missing, f"DI-coded elastic subentries not in COMPOUND_SUBTRACTED_BY_AUTHORS: {missing}"
    assert used == set(decisions.COMPOUND_SUBTRACTED_BY_AUTHORS), "unused keys"


def test_kduq_evaluated_direct_keeps_author_subtracted_values():
    """The 10633 records (compound elastic removed by the authors) are the evaluated values in kduq_evaluated_direct."""
    from nn_corpora import decisions
    src = tc.spec.DATA_DIR / "kduq_evaluated" / "neutron_elastic"
    seen = 0
    for path in sorted(src.glob("*.json")):
        direct = {(r["EXFORAccessionNumber"], r["energy"]): r for r in json.loads(
            (tc.spec.DATA_DIR / "kduq_evaluated_direct" / "neutron_elastic" / path.name).read_text())}
        for rec in json.loads(path.read_text()):
            if decisions.compound_subtracted_by_authors(rec["EXFORAccessionNumber"]) is None:
                continue
            out = direct[(rec["EXFORAccessionNumber"], rec["energy"])]
            assert out["data"]["y"] == rec["data"]["y"] and out["data"]["y_err"] == rec["data"]["y_err"]
            seen += 1
    assert seen > 0


DIRECT = tc.spec.DATA_DIR / "kduq_evaluated_direct"


def test_kduq_evaluated_direct_follows_kduq_evaluated():
    """Same records as kduq_evaluated; corrected sectors start from its evaluated errors, the others are copies."""
    src = tc.spec.DATA_DIR / "kduq_evaluated"
    assert sorted(p.name for p in DIRECT.iterdir() if p.is_dir()) == \
        sorted(p.name for p in src.iterdir() if p.is_dir())
    for sector_dir in sorted(p for p in src.iterdir() if p.is_dir()):
        for path in sorted(sector_dir.glob("*.json")):
            mine = json.loads((DIRECT / sector_dir.name / path.name).read_text())
            theirs = json.loads(path.read_text())
            assert len(mine) == len(theirs), path
            for a, b in zip(mine, theirs):
                assert a["corpus"] == "kduq_evaluated_direct" and a["sector"] == b["sector"]
                assert a["EXFORAccessionNumber"] == b["EXFORAccessionNumber"] and a.get("energy") == b.get("energy")
                da, db = a["data"], b["data"]
                assert da["x"] == db["x"]
                if chain.compound_elastic(a) is not None:  # corrected
                    measured = chain.measured(a)
                    assert measured.y == pytest.approx(db["y"]) and measured.y_err == pytest.approx(db["y_err"])
                    assert np.all(np.asarray(da["y_err"]) >= np.asarray(db["y_err"]) * (1 - 1e-12))
                else:
                    assert sector_dir.name in ("neutron_total", "neutron_ay", "proton_ay"), path
                    assert da == db


def test_natural_rutherford_is_the_isotope_mean():
    """Natural (p,p): sigma_Ruth from the per-isotope tables (xs / ratio), averaged over the isotopes."""
    ruth = np.array([200.0, 20.0])
    tabs = [{"xs": x * ruth, "ratio_rutherford": x * np.ones(2) / s}
            for x, s in ((0.5, 1.0), (0.7, 1.002))]
    assert tc.natural_rutherford(tabs) == pytest.approx(ruth * (1.0 + 1.002) / 2)


def test_the_model_text_names_talys_and_its_settings_not_the_script(tmp_path, monkeypatch):
    """The AddModel step names the TALYS release / commit and the run's input settings; data text names no file."""
    data = tmp_path / "data"
    sec = data / "elm" / "elastic_diff_xs"
    sec.mkdir(parents=True)
    tal = tmp_path / "cache" / "elm" / "elastic_diff_xs" / "n_Sn_120"
    tal.mkdir(parents=True)
    (tal / "angular.csv").write_text("E_MeV,angle_cm_deg,xs_mb_sr,direct_mb_sr,compound_mb_sr,ratio_rutherford\n"
                                     "10.000,0,4000,3990,10,nan\n10.000,90,20,10,10,nan\n10.000,180,30,18,12,nan\n")
    settings = tc.talys_input("neutron", "Sn_120", True).strip().splitlines()
    (tal / "meta.json").write_text(json.dumps({"talys_commit": "abcdef0123", "talys_version": "TALYS-2.26",
                                               "settings": settings}))
    rec = {"EXFORAccessionNumber": "X0000002", "projectile": "neutron", "energy": 10.0, "y_units": "b/sr",
           "data": {"x": [90.0, 180.0], "y": [0.020, 0.030], "y_err": [0.001, 0.001]}, "notes": []}
    (sec / "Sn_120.json").write_text(json.dumps([rec]))
    ay = data / "elm" / "elastic_ay"
    ay.mkdir()
    (ay / "Sn_120.json").write_text(json.dumps([rec]))
    monkeypatch.setattr(tc.spec, "DATA_DIR", data)
    monkeypatch.setattr(tc, "CACHE", tmp_path / "cache")
    tc.apply(type("A", (), {"corpus": "elm", "sector": "elastic_diff_xs"})())
    tc.copy(type("A", (), {"corpus": "elm", "sector": "elastic_ay", "out_corpus": "elm_direct"})())
    out = json.loads((data / "elm" / "elastic_diff_xs_direct" / "Sn_120.json").read_text())[0]
    model = out["chain"][-1]["model"]
    assert model == ("TALYS-2.26 (commit abcdef0) compound elastic; input: default settings plus 'filetotal y', "
                     "'outangle y', 'fileelastic y'")
    copied = json.loads((data / "elm_direct" / "elastic_ay" / "Sn_120.json").read_text())[0]
    for text in [model, out["chain"][-1]["reason"], *copied["notes"]]:
        assert ".py" not in text and "scripts/" not in text, text
