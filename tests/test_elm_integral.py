"""scripts/curate_elm_integral.py: the ELM-only additions to the angle-integrated sectors, and what they wrote."""
import importlib.util
import json
from pathlib import Path

import numpy as np

from nn_corpora import spec

ROOT = Path(__file__).resolve().parents[1]
spec_ = importlib.util.spec_from_file_location("curate_elm_integral", ROOT / "scripts" / "curate_elm_integral.py")
cei = importlib.util.module_from_spec(spec_)
spec_.loader.exec_module(cei)

#: Carlson et al., PRC 49, 3090 (1994), EXFOR C0462004: 48Ca(p,non) sigma (MeV, mb, mb)
C0462004 = np.array([
    (23.0, 1062.0, 42.0), (25.3, 1058.0, 47.0), (30.3, 999.0, 55.0), (35.1, 971.0, 32.0),
    (39.9, 951.0, 31.0), (45.3, 908.0, 34.0), (48.0, 883.0, 20.0),
])


def test_added_rows_are_elm_targets_and_not_in_the_supplements():
    targets = set(spec.elm_targets())
    for sector, rows in cei.ELM_ADDED_ROWS.items():
        listed = {r.subentry for src in cei.SOURCES for r in spec.load_sector(src, sector)}
        for r in rows:
            assert r.sector == sector and r.corpus == "elm"
            assert r.target in targets, r
            assert r.subentry not in listed, f"{r.subentry} is already in a supplement table"
            assert (r.energy_mev, r.energy_hi_mev) == cei.E_RANGE


def test_carlson_48ca_added_and_42_44ca_not():
    subs = {r.subentry: r for r in cei.elm_rows("proton_reaction")}
    assert subs["C0462004"].target == (48, 20)
    # 42Ca and 44Ca: same entry, excluded by beta2 (not ELM targets)
    assert "C0462002" not in subs and "C0462003" not in subs
    assert (42, 20) not in spec.elm_targets() and (44, 20) not in spec.elm_targets()
    # the spec tables of the published corpora are unchanged: no 48Ca proton reaction set
    for src in cei.SOURCES:
        assert all(r.target != (48, 20) for r in spec.load_sector(src, "proton_reaction"))


def _record(sector: str) -> dict:
    recs = json.loads((spec.DATA_DIR / "elm" / sector / "Ca_48.json").read_text())
    (rec,) = [r for r in recs if r["EXFORAccessionNumber"] == "C0462004"]
    return rec


def test_carlson_48ca_record():
    rec = _record("proton_reaction")
    d = rec["data"]
    assert rec["target"] == "Ca-48" and rec["projectile"] == "proton" and rec["y_units"] == "b"
    np.testing.assert_allclose(d["x"], C0462004[:, 0])
    np.testing.assert_allclose(d["y"], C0462004[:, 1] / 1000)
    # EXFOR DATA-ERR (2.3-5.5 %) is above the 2 % floor everywhere: errors as published
    np.testing.assert_allclose(d["y_err"], C0462004[:, 2] / 1000)
    assert "y_err_before_floor" not in d
    # no normalisation stated apart from the per-point total: the default, as for Carlson's O0330 and C0424
    assert d["systematic_normalization_error"] == 0.05


def test_carlson_48ca_direct_copy():
    rec, meas = _record("proton_reaction_direct"), _record("proton_reaction")
    d = rec["data"]
    np.testing.assert_allclose(d["y_measured"], meas["data"]["y"])
    np.testing.assert_allclose(np.asarray(d["y"]) - np.asarray(d["y_measured"]), d["compound_elastic"],
                               rtol=0, atol=1e-12)
    # 23-48 MeV: compound elastic is negligible (TALYS 7629373: < 1e-7 of sigma_R)
    assert max(d["ce_fraction_model"]) < 1e-6
