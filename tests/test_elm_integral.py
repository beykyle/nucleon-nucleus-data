"""The from-scratch integral curation (nn_corpora.integral_curate, decisions in nn_corpora.elm_integral).

Every expected number is read from the EXFOR database in the test (x4i3 tables, BIB text) or comes from a mock; no
EXFOR value is copied into this file. Marked slow: they query the database.
"""
import re

import numpy as np
import pytest

from nn_corpora import elm_integral as D
from nn_corpora import errors, integral_curate as ic, x4text

pytestmark = pytest.mark.slow


def _raw(entry, subentry, pointer=""):
    for k, ds in errors.entry_data_sets(entry).items():
        if k[1] == subentry and k[2].strip() == pointer:
            return ds
    raise KeyError(subentry)


def _col(ds, label, scale=1.0):
    i = list(ds.labels).index(label)
    return np.array([np.nan if r[i] is None else r[i] * scale for r in ds.data], float)


_UNIT = {"B": 1.0, "MB": 1e-3}


@pytest.fixture(scope="module")
def sigtot():
    return ic.curate_sector("neutron_total", targets=[(40, 20), (48, 20), (0, 20), (12, 6), (0, 6), (0, 14),
                                                      (28, 14), (120, 50)])


@pytest.fixture(scope="module")
def sigr():
    return ic.curate_sector("proton_reaction", targets=[(48, 20), (40, 20), (208, 82), (0, 50), (0, 82)])


@pytest.fixture(scope="module")
def lead():
    return ic.curate_sector("neutron_total", targets=[(208, 82), (206, 82), (0, 82)])


@pytest.fixture(scope="module")
def inverse():
    return ic.curate_sector("proton_reaction_inverse")


def _rec(result, sub, pointer=None):
    out = [r.payload for r in result.records if r.payload["EXFORAccessionNumber"] == sub
           and (pointer is None or r.payload.get("pointer", "") == pointer)]
    assert out, f"{sub} not curated"
    return out


def test_values_are_exfor_values(sigr):
    (p,) = _rec(sigr, "C0462004")
    ds = _raw("C0462", "C0462004")
    u = _UNIT[str(ds.units[list(ds.labels).index("DATA")]).upper()]
    np.testing.assert_allclose(p["data"]["y"], _col(ds, "DATA", u))
    np.testing.assert_allclose(p["data"]["x"], _col(ds, "EN"))
    assert p["target"] == "Ca-48" and p["corpus"] == "elm" and p["sector"] == "proton_reaction"


def test_finlay_normalisation_is_read_from_err_analys(sigtot):
    for sub in ("13569010", "13569003"):
        (p,) = _rec(sigtot, sub)
        text = " ".join(x4text.bib_lines(x4text.subentries("13569")[sub]).get("ERR-ANALYS", []))
        stated = float(re.search(r"<\s*([\d.]+)\s*%", text).group(1)) / 100
        assert p["data"]["systematic_normalization_error"] == pytest.approx(stated)
        assert p["norm_group"].startswith("13569/")
        assert p["error_roles"] == {"DATA-ERR": "stat"}


def test_withheld_finlay_sets_are_excluded():
    r = ic.IntegralResult("neutron_total")
    r.sets = [ic.IntegralSet("neutron_total", "13569", "13569006", "", (19, 9), "N,TOT", ("SIG",))]
    ic.apply_exclusions(r)
    assert not r.sets and "withheld" in r.excluded[0]


def test_sio2_is_not_natural_silicon(sigtot):
    assert all(rec.payload["EXFORAccessionNumber"] != "10377008" for rec in sigtot.records)
    why = {k: w for k, _, w in sigtot.screened}.get("10377008", "") + " ".join(sigtot.excluded)
    assert "compound" in why or "10377008" in why


def test_shane_pointers_are_averaged(sigtot):
    (p,) = _rec(sigtot, "14269002")
    a, b = _raw("14269", "14269002", "1"), _raw("14269", "14269002", "2")
    ya, yb = _col(a, "DATA"), _col(b, "DATA")
    ea, eb = _col(a, "ERR-S"), _col(b, "ERR-S")
    ok = np.isfinite(ya) & np.isfinite(yb)
    mean = (ya / ea ** 2 + yb / eb ** 2) / (1 / ea ** 2 + 1 / eb ** 2)
    np.testing.assert_allclose(np.sort(p["data"]["y"]), np.sort(mean[ok]), rtol=1e-12)
    np.testing.assert_allclose(np.sort(p["data"]["y_err_sys_point"]), np.sort(0.5 * np.abs(ya - yb)[ok]), rtol=1e-9)
    assert "pointer" not in p


def test_shane_48ca_enrichment_from_enr_codes(sigtot):
    (p,) = _rec(sigtot, "14269003")
    c = p["composition"]
    sample = x4text.bib_fields(x4text.subentries("14269")["14269003"])["SAMPLE"]
    enr = {int(a): float(f) for a, f in re.findall(r"20-CA-(\d+),ENR=([\d.]+)", sample)}
    assert {a: f for a, _, f in c["isotopes"]} == enr
    assert c["kind"] == ("isotopic" if enr[48] >= D.ISOTOPIC_MIN else "enriched")
    assert p["data"]["systematic_normalization_error"] == D.AUTHOR_NORM["14269003"][0]


def test_natural_calcium_is_kept_as_natural(sigtot):
    (p,) = _rec(sigtot, "14269004")
    assert p["target"] == "Ca-0" and p["natural_target"] and p["composition"]["kind"] == "natural"
    assert sum(f for _, _, f in p["composition"]["isotopes"]) == pytest.approx(1.0)


def test_light_natural_carbon_keyed_by_dominant_isotope(sigtot):
    for p in _rec(sigtot, "13569003"):
        assert p["target"] == "C-12" and p["natural_target"] and p["corpus"] == "elm_light"
        assert p["composition"]["kind"] == "natural"


def test_harper_errors_from_the_paper_and_digitised(sigtot):
    (p,) = _rec(sigtot, "12791004")
    rel = np.asarray(p["data"]["y_err"]) / np.asarray(p["data"]["y"])
    assert p["digitized"] is True
    stated = [frac for _, frac in D.PAPER_ERRORS["12791004"][0]]
    assert np.all((rel >= min(stated) - 1e-12) & (rel <= max(max(stated), 0.02) + 1e-12))


def test_every_record_is_well_formed(sigtot, sigr, inverse):
    for res in (sigtot, sigr, inverse):
        for r in res.records:
            p = r.payload
            assert p["error_model"] and p["norm_err_source"] and p["norm_group"]
            d = p["data"]
            assert len(d["x"]) == len(d["y"]) == len(d["y_err"]) > 0
            assert np.all(np.asarray(d["y_err"]) > 0) and np.all(np.isfinite(np.asarray(d["y"], dtype=float)))
            assert np.all(np.diff(d["x"]) >= 0)
            assert max(d.get("energy_per_nucleon", d["x"])) <= D.E_MAX
            assert 0 < d["systematic_normalization_error"] < 0.5


def test_inverse_kinematics_energies(inverse):
    (p,) = _rec(inverse, "E2794002")
    en = _col(_raw("E2794", "E2794002"), "EN")
    keep = en <= D.E_MAX
    np.testing.assert_allclose(p["data"]["energy_per_nucleon"], en[keep])
    np.testing.assert_allclose(p["data"]["x"], ic.equivalent_proton_energy(en[keep], 17, 9))
    assert p["inverse_kinematics"] and p["nucleus"] == "F-17" and p["measured_quantity"] == "sigma_R"
    assert p["corpus"] == "elm_light" and p["sector"] == "proton_reaction_inverse"
    assert np.all(np.asarray(p["data"]["x"]) > en[keep])  # m_p > M/A for 17F


def test_inverse_scope(inverse):
    entries = {r.payload["EXFORAccessionNumber"][:5] for r in inverse.records}
    assert entries <= set(D.INVERSE_ENTRIES)
    assert {"O1011", "E2616"} <= entries
    xe = [r.payload for r in inverse.records if r.payload["nucleus"] == "Xe-136"]
    assert xe and xe[0]["corpus"] == "elm"
    assert all(why for _, _, why in inverse.screened)


def test_equivalent_energy_is_equal_velocity():
    # mock beam: 1H on a proton at rest has, by symmetry, the proton's energy (to the electron mass)
    t = np.array([50.0, 200.0])
    np.testing.assert_allclose(ic.equivalent_proton_energy(t, 1, 1), t, rtol=1e-6)


def test_quantity_screen_reasons():
    assert ic._quantity_reason(("SIG",)) is None and ic._quantity_reason(("SIG", "EXP")) is None
    assert "average" in ic._quantity_reason(("SIG", "AV"))
    assert "partial" in ic._quantity_reason(("PAR", "SIG"))


# --- review of checkpoint (a) (CURATION_REVIEW_A_20261209) ---------------------------------------------------------


def test_finlay_208pb_is_not_natural_lead(lead):
    """bug 1: 13569018 (radiogenic R208 + natural Pb, coded 208Pb) stays 208Pb."""
    (p,) = _rec(lead, "13569018")
    assert p["target"] == "Pb-208" and not p.get("natural_target")
    assert p["composition"]["kind"] != "natural"


def test_isotope_listing_is_parsed(lead):
    """bug 7: every stated Pb fraction of 10047091/092, from the SAMPLE text."""
    for sub, A in (("10047091", 206), ("10047092", 208)):
        (p,) = _rec(lead, sub)
        sample = x4text.bib_fields(x4text.subentries("10047")[sub])["SAMPLE"]
        stated = {int(a): float(f) / 100 for a, f in re.findall(r"(\d{3})Pb \(([\d.]+)%\)", sample)}
        assert {a: pytest.approx(f) for a, _, f in p["composition"]["isotopes"]} == stated
        assert p["target"] == f"Pb-{A}"


def test_nonpositive_values_are_kept():
    """bug 2: points <= 0 are kept (mock set), only noted."""
    s = ic.IntegralSet("neutron_total", "X0000", "X0000002", "", (90, 40), "N,TOT", ("SIG",),
                       x=np.array([1.0, 2.0, 3.0]), x_err=np.zeros(3), y=np.array([1.0, -0.1, 0.0]))
    s.y_err, s.file_target = np.full(3, 0.1), (90, 40)
    r = ic.IntegralResult("neutron_total")
    r.limits[(90, 40)] = (0.5, "mock", {})
    assert ic._window(s, r) is None and s.n == 3 and any("<= 0 kept" in n for n in s.notes)


def test_raw_file_search_reads_reaction_not_monitor():
    """bug 3: REACTION fields of unindexed subentries are found; MONITOR (C(n,tot) as flux monitor) is not."""
    raw = ic.raw_reactions()
    assert any(p == "N" and proc == "TOT" for _, _, p, proc in raw.get("22451032", []))
    assert not any(proc == "TOT" for _, _, _, proc in raw.get("12742002", []))


def test_inverse_duplicates_dropped(inverse):
    """bug 4: E2350003/004 repeat E2174002/003."""
    subs = {r.payload["EXFORAccessionNumber"] for r in inverse.records}
    assert {"E2174002", "E2174003"} <= subs and not {"E2350003", "E2350004"} & subs


def test_renberg_one_value_per_energy(sigr):
    """bug 5: O0213009/010, one Cu-absorber cut (MISC = 0) per energy."""
    for sub in ("O0213009", "O0213010"):
        (p,) = _rec(sigr, sub)
        x = p["data"]["x"]
        assert len(x) == len(set(x))
        ds = _raw("O0213", sub)
        assert len(x) == sum(1 for r in ds.data if r[list(ds.labels).index("MISC")] == 0.0 and r[0] <= D.E_MAX)


def test_year_from_reference():
    """bug 6: the year of the first reference (YYYYMMDD, YYYYMM, YYMM or a bare year)."""
    for entry in ("14825", "14269", "12791"):
        ref = x4text.bib_fields(x4text.subentries(entry)[entry + "001"])["REFERENCE"]
        first = re.search(r",(\d{4,8})\)", ref).group(1)
        want = first[:4] if len(first) in (6, 8) or first[:2] in ("19", "20") else "19" + first[:2]
        assert ic._year(ref) == want


def test_roles_do_not_depend_on_column_order():
    """bug 8: a constant ERR-n before or after a total DATA-ERR gets the same role."""
    y = np.array([1.0, 2.0, 4.0])
    cols = [("ERR-1", 0.02 * y, np.zeros(3, bool)), ("DATA-ERR", np.array([0.05, 0.12, 0.2]), np.zeros(3, bool))]
    roles = []
    for order in (cols, cols[::-1]):
        s = ic.IntegralSet("neutron_total", "X0000", "X0000002", "", (90, 40), "N,TOT", ("SIG",), y=y,
                           columns=list(order))
        roles.append(ic.default_roles(s))
    assert roles[0] == roles[1] == {"ERR-1": "norm_component", "DATA-ERR": "total"}


def test_xe136_flagged_and_widened(inverse):
    """bug 9: E2616005 is a sum of isotope-production cross sections: flagged, acceptance and charge state added."""
    (p,) = _rec(inverse, "E2616005")
    assert any("lower bound" in f for f in p["selection"]["flags"])
    assert p["data"]["y_err"][0] / p["data"]["y"][0] >= D.ADDED_ERRORS["E2616005"][0]


def test_pointer_average_names_both_pointers(sigtot):
    """bug 10: 'pointers 1, 2', not 'pointers , 2'."""
    (p,) = _rec(sigtot, "14269002")
    assert "pointers 1, 2" in p["error_model"]


def test_low_energy_limits(sigtot, lead):
    """review default b: 1 eV floor everywhere; 12C by the smooth-potential rule; 208Pb by D0 / ENDF."""
    for res in (sigtot, lead):
        for r in res.records:
            assert min(r.payload["data"]["x"]) >= D.E_FLOOR_MEV
    (c,) = [r.payload for r in sigtot.records if r.payload["EXFORAccessionNumber"] == "13569003"]
    assert "smooth potential" in c["regions"]["limit_reason"]
    pb = [r.payload for r in lead.records if r.payload["target"] == "Pb-208"]
    det = pb[0]["regions"]["limit_details"]
    assert det.get("endf_resolved_top_MeV") or det.get("D0_eV")
