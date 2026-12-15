"""The odd-A review list (nn_corpora.review.odd_a) on mock records: a review list, never data."""
import json

import pytest

from nn_corpora import composition as C
from nn_corpora.review import dossier, odd_a


def _rec(target, E, status="use", natural=False, comp=None, proj="proton", x=(10.0, 20.0)):
    r = {"EXFORAccessionNumber": "M0000002", "target": target, "projectile": proj, "energy": E,
         "data": {"x": list(x), "y": [1.0] * len(x), "y_err": [0.1] * len(x)}, "curation": {"status": status}}
    if natural:
        r["natural_target"] = True
    if comp is not None:
        r["composition"] = comp
    return r


def _put(root, corpus, sector, stem, recs):
    d = root / corpus / sector
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{stem}.json").write_text(json.dumps(recs))


def test_odd_a_rows_after_the_one_percent_cut(tmp_path):
    nat_ni = {"kind": "natural", "isotopes": C.natural_abundances(28)}
    _put(tmp_path, "elm_light", "elastic_diff_xs", "C_12",
         [_rec("C-12", 20.0, natural=True), _rec("C-12", 30.0, natural=True, status="excluded"), _rec("C-12", 25.0)])
    _put(tmp_path, "elm_light", "elastic_diff_xs_direct", "C_12", [_rec("C-12", 20.0, natural=True)])
    _put(tmp_path, "elm", "neutron_total", "Ni_0",
         [_rec("Ni-0", None, comp=nat_ni, proj="neutron", x=(1.0, 5.0, 9.0))])
    _put(tmp_path, "elm", "proton_reaction", "Al_27", [_rec("Al-27", 30.0, natural=True)])
    rs = {(r.corpus, r.stem, r.sector): r for r in odd_a.rows(tmp_path)}
    assert set(rs) == {("elm_light", "C_12", "elastic_diff_xs"), ("elm", "Ni_0", "neutron_total"),
                       ("elm", "Al_27", "proton_reaction")}     # no *_direct copy, no record on one isotope
    c = rs[("elm_light", "C_12", "elastic_diff_xs")]
    assert set(c.odd) == {13} and c.total == pytest.approx(0.0107, abs=0.001)
    assert (c.records, c.in_use, c.points, c.emin, c.emax) == (2, 1, 2, 20.0, 20.0)
    ni = rs[("elm", "Ni_0", "neutron_total")]
    assert set(ni.odd) == {61} and ni.odd[61] == pytest.approx(0.011399 / (1 - 0.009255), rel=0.02)  # 64Ni cut
    assert (ni.emin, ni.emax, ni.points) == (1.0, 9.0, 3)
    assert rs[("elm", "Al_27", "proton_reaction")].odd == {27: 1.0}
    order = [r.stem for r in odd_a.rows(tmp_path)]
    assert order[0] == "Al_27"
    md = odd_a.markdown(odd_a.rows(tmp_path), "mock")
    assert md.count("| look at |") == 1 and "elastic_diff_xs**" in md


def test_the_dossier_has_the_odd_a_section():
    assert any("S.odd_a()" in c.source for c in dossier.notebook("elm", "Ca_0").cells)
