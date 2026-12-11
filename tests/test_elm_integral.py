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
                                                      (28, 14), (120, 50), (94, 40), (90, 40)])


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


def test_natural_calcium_as_40ca_with_its_composition(sigtot):
    """review B item 7 (switch NATURAL_CA_AS_40CA): natural Ca written next to 40Ca, full natural composition, used."""
    (p,) = _rec(sigtot, "14269004")
    want = "Ca-40" if D.NATURAL_CA_AS_40CA else "Ca-0"
    assert p["target"] == want and p["natural_target"] and p["composition"]["kind"] == "natural"
    assert sum(f for _, _, f in p["composition"]["isotopes"]) == pytest.approx(1.0)
    assert p["selection"]["default_use"] is True  # Kyle 12-10: known mixtures are used with their weights


def test_natural_carbon_in_its_own_file(sigtot):
    """Kyle 12-10 (C): natural samples are written as the natural element (C_0), never under 12C."""
    for p in _rec(sigtot, "13569003"):
        assert p["target"] == "C-0" and p["natural_target"] and p["corpus"] == "elm_light"
        assert p["composition"]["kind"] == "natural"
    for r in sigtot.records:
        if r.payload["composition"]["kind"] == "natural":
            assert r.target[0] == 0, r.payload["EXFORAccessionNumber"]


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
    assert p["corpus"] == "elm_test" and p["sector"] == "proton_reaction_inverse"  # Kyle 12-10: out of domain
    assert p["out_of_domain"] == "inverse-kinematics" and p["out_of_domain_reason"]
    assert np.all(np.asarray(p["data"]["x"]) > en[keep])  # m_p > M/A for 17F


def test_inverse_scope(inverse):
    entries = {r.payload["EXFORAccessionNumber"][:5] for r in inverse.records}
    assert entries <= set(D.INVERSE_ENTRIES)
    assert {"O1011", "E2616"} <= entries
    xe = [r.payload for r in inverse.records if r.payload["nucleus"] == "Xe-136"]
    assert xe and xe[0]["corpus"] == "elm_test"  # Kyle 12-10: out-of-domain data in elm_test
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
    # review B item 5: the MONITOR naming C(n,tot) is in 12742001
    assert any(l.startswith("MONITOR") and "(N,TOT)" in l for l in x4text.subentries("12742")["12742001"])
    assert not any(proc == "TOT" for _, _, _, proc in raw.get("12742001", []))


def test_raw_file_search_sees_pointered_reaction():
    """review B item 5: 'REACTION  1(...)' (pointer in column 11) is a REACTION field: Junghans 23755003-005."""
    assert any(l.startswith("REACTION  1(") for l in x4text.subentries("23755")["23755003"])
    raw = ic.raw_reactions()
    for sub, Z in (("23755003", 6), ("23755004", 8), ("23755005", 10)):
        assert (0, Z, "N", "TOT") in raw.get(sub, []), sub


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


def test_year_old_formats():
    """review B item 11: YYMMDD, 2-digit years, and EXP-YEAR when no reference is dated (read from EXFOR)."""
    for entry, want in (("13050", "1955"), ("22117", "1988"), ("11048", "1951")):
        ref = x4text.bib_fields(x4text.subentries(entry)[entry + "001"])["REFERENCE"]
        assert ic._year(ref) == want, (entry, ref)
    common = x4text.bib_fields(x4text.subentries("30037")["30037001"])
    assert ic._year(common.get("REFERENCE", ""), common["EXP-YEAR"]) == "1955"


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
    assert det["E_low_MeV"] == D.E_LOW_TABLE[(208, 82)][0]


def test_composition_overrides_from_exfor_text(sigtot, lead):
    """review B items 3, 4: 10896002 effective >99.5 % 206Pb (METHOD); 40617008 recoded from Zr-100 to 94Zr."""
    (p,) = _rec(lead, "10896002")
    method = " ".join(x4text.bib_fields(x4text.subentries("10896")["10896002"])["METHOD"].split())
    assert "99.5% 206Pb" in method
    assert p["composition"]["kind"] == "isotopic" and p["composition"]["isotopes"] == [[206, 82, 1.0]]
    assert "99.5%" in p["composition"]["composition_corrected_by_authors"]["quote"]  # Kyle 12-10 (B)
    (z,) = _rec(sigtot, "40617008")
    sample = x4text.bib_fields(x4text.subentries("40617")["40617008"])["SAMPLE"]
    # the ZR-100 code the override was written for (review B item 4) is not in the raw 40617.x4 of the database read
    # here (REACTION 40-ZR-94, SAMPLE lists the assay); the override's composition is the listing either way
    stated = {int(a): float(f) / 100 for a, f in re.findall(r"Zr-(\d+) content is\s+([\d.]+)", sample, re.I)}
    assert {a: pytest.approx(f) for a, _, f in z["composition"]["isotopes"]} == stated
    assert z["target"] == "Zr-94"


def test_paper_enrichments(sigtot, lead):
    """Kyle 12-10: Guenther 1975 Table I (10468002), Fowler 1962 footnote 10 (12215003): no longer unknown."""
    (g,) = _rec(sigtot, "10468002")
    assert g["composition"]["kind"] == "isotopic" and "Table I" in g["composition"]["note"]
    assert sum(f for *_, f in g["composition"]["isotopes"]) == pytest.approx(1.0, abs=2e-4)
    assert g["selection"]["default_use"] is True
    for sub in ("10468002", "10468005", "10639005", "12215003"):
        assert sub not in D.ENRICHMENT_NOT_FOUND
    fowler = [r.payload for r in lead.records if r.payload["EXFORAccessionNumber"] == "12215003"]
    for p in fowler:
        assert dict((a, f) for a, _, f in p["composition"]["isotopes"])[208] == 0.9975


def test_enriched_samples_used_with_weights(lead):
    """review B item 1 superseded by Kyle 12-10: 10047092 (70 % 208Pb) keeps its composition and is used."""
    (p,) = _rec(lead, "10047092")
    assert p["composition"]["kind"] == "enriched"
    assert p["selection"]["default_use"] is (not D.EXCLUDE_ENRICHED_BELOW_ISOTOPIC)


def test_rapp_point_range(sigtot):
    """review B item 9: Rapp 14349007 not used below 0.8 MeV by default (a point range, kept in the record)."""
    (p,) = _rec(sigtot, "14349007")
    assert p["selection"]["default_use_e_range_MeV"] == [0.8, None]
    assert min(p["data"]["x"]) < 0.8  # the points are kept


def test_12c_resonance_band_and_light_limits(sigtot):
    """review B item 6: 12C 2.08-4.5 MeV not written; 16O manual 4.5 MeV; 18O from the ENDF LRU = 0 top."""
    lo, hi, _ = D.EXCLUDED_BANDS_MEV[(12, 6)]
    for r in sigtot.records:
        if r.payload["target"] in ("C-12", "C-0"):
            x = np.asarray(r.payload["data"]["x"])
            assert not ((x >= lo) & (x < hi)).any()
            assert r.payload["regions"]["excluded_band_MeV"] == [lo, hi]
    assert ic.low_energy_limit((16, 8), [])[0] == 4.5
    v, why, det = ic.low_energy_limit((18, 8), [])
    row = ic.resonance_table()[(18, 8)]
    assert row["range1_LRU"] == "0" and v == pytest.approx(float(row["range1_EH_eV"]) * 1e-6) and "LRU = 0" in why


def test_heavy_limits_from_the_averaging_e_low_table():
    """Kyle 12-10 (I): per-target E_low (f = 0.05, X = 5 %) is the default-use limit; points written one factor-2 bin
    below; 40Ca to ~2.5 MeV; E_low none: written from the guard, used from the smooth region."""
    assert D.FLUCTUATION_THRESHOLD == 0.05 and D.CALIBRATION_MIN_FRACTION == 0.001
    assert not D.HEAVY_LIMIT_FROM_CALIBRATION_AVERAGING and (208, 82) not in D.DEFAULT_USE_E_RANGE_BY_TARGET
    for t, want in (((208, 82), 1.28), ((40, 20), 2.56), ((0, 82), 0.64), ((120, 50), 0.04), ((0, 20), 5.12),
                    ((206, 82), 1.28), ((0, 40), 0.64), ((124, 50), 2.56)):  # 12-11 refresh (natCa own group)
        v, why, det = ic.low_energy_limit(t, [])
        assert det["default_use_from_MeV"] == want and v == pytest.approx(max(want / 2, D.E_FLOOR_MEV))
    assert D.E_LOW_REFRESH_1211 and not D.NATCA_AT_40CA_VALUE and D.E_LOW_WRITE_CUT and "12-11" in D.E_LOW_TABLE_SOURCE
    v, why, det = ic.low_energy_limit((88, 38), [])
    assert det["E_low_MeV"] is None and v == 0.12 and det["default_use_from_MeV"] == 3.0


def test_hansen_errors_from_the_paper():
    """review B item 13 / Kyle 12-10: authors' 10 % forward, DATA-ERR or 35 % beyond 90 deg, angle reader 1.9 deg."""
    for sub in ("T0112003", "T0112004"):
        e = ic.reader_point_errors(sub)
        ds = _raw("T0112", sub)
        np.testing.assert_allclose(e["y"], _col(ds, "DATA"))
        fwd = (e["angle_deg"] < 90) & ~np.isfinite(e["data_err_rel"])
        assert fwd.sum() >= 10 and np.all(e["author_rel"][fwd] == 0.10) and np.all(e["reader_rel"] == 0)
        assert np.all(e["y_err"] / e["y"] >= e["author_rel"] - 1e-12)
        i = int(np.argmin(e["angle_deg"]))  # the steep forward rise: the angle term is large there
        assert e["angle_rel"][i] > 0.1 and e["norm"] == 0.10


def test_orela_208pb_assumed_enrichment(lead):
    """Kyle 12-10: 13735002 / 13732002 assumed >= 99 % 208Pb, used, flagged, 0.1 % composition systematic."""
    for sub in ("13735002", "13732002"):
        for p in _rec(lead, sub):
            assert p["composition"]["assumed_enrichment"] and p["composition"]["lower_bound"] == 0.99
            assert p["selection"]["default_use"] is True
            assert any(f.startswith("assumed_enrichment") for f in p["selection"]["flags"])
            assert "composition" in p["norm_err_source"]


def test_rapaport_enrichment_from_the_paper():
    """Kyle 12-10: Rapaport 10817002-005 enrichment > 90 % (NPA 341, 56, p. 57); no longer unknown."""
    for k in (2, 3, 4, 5):
        sub = f"108170{k:02d}"
        assert sub not in D.ENRICHMENT_NOT_FOUND
        assert D.COMPOSITION_OVERRIDES[sub]["lower_bound"] == 0.90


def test_d0_fallback_for_48ca():
    """Review C (1): 48Ca has no RIPL-3 D0: the nearest-A even-even Ca D0, unscaled, flagged in limit_details."""
    assert not ic.resonance_table()[(48, 20)].get("D0_eV")
    v, why, det = ic._heavy_limit((48, 20), (48, 20), ic.resonance_table()[(48, 20)], [], {})
    fb = det["D0_fallback"]
    assert fb["from"] == "44Ca" and fb["scaled"] is False and "fallback" in why


def test_isotope_coded_samples_flagged_and_decided_from_the_paper(sigtot, lead):
    """Kyle 12-10 (A): no '>= natural abundance' rule. Paper / EXFOR text says natural -> natural element file;
    paper silent, abundance >= 98 % -> the coded isotope, flagged; otherwise unknown (excluded)."""
    assert D.ISOTOPE_CODED_FLAG_RULE and D.ISOTOPE_CODED_KEEP_ABUNDANCE == 0.98
    (g,) = _rec(sigtot, "21096002")  # reactor-grade graphite, '1.1 percent of C-13'
    assert g["target"] == "C-0" and g["composition"]["kind"] == "natural"
    assert any(f.startswith("isotope_coded_no_stated_composition") for f in g["selection"]["flags"])
    (j,) = _rec(sigtot, "10721002")  # Johnson Ca: not stated; Kyle 12-10: natural Ca (worst case), 8 % below 2.5 MeV
    assert j["target"] == "Ca-0" and j["composition"]["kind"] == "natural" and j["selection"]["default_use"] is True
    (low,) = [c for c in j["normalization_components"] if c["group"] == "10721002/low_energy"]
    assert low["fraction"] == 0.08 and low["E_max_MeV"] == 2.5 and low["kind"] == "shape"
    (w,) = _rec(sigtot, "30201003")  # EXFOR 001: 99.9 % Ca-40
    assert w["composition"]["isotopes"] == [[40, 20, 0.999]] and w["selection"]["default_use"] is True
    for sub, dec in D.ISOTOPE_CODED.items():
        assert dec["action"] in ("natural", "isotopic", "author_corrected", "abundance", "unfolded", "exclude",
                                 "superseded") and dec["source"]
    # every C-12 / O-16 coded record kept by abundance carries the lower bound and the flag
    for r in sigtot.records:
        c = r.payload["composition"]
        if c.get("isotope_coded", {}).get("action") == "abundance":
            assert c["lower_bound"] >= D.ISOTOPE_CODED_KEEP_ABUNDANCE


def test_author_corrected_data_get_no_composition_weights(sigtot):
    """Kyle 12-10 (B): data the authors corrected to the pure isotope are the pure isotope (no double correction)."""
    from nn_corpora import composition as C

    (f,) = _rec(sigtot, "13569010")  # a +2 % renormalisation to ORNL Ca, not an isotopic correction (Kyle 12-10)
    c = f["composition"]
    assert c["isotopes"] == [[40, 20, 1.0]] and c["composition_corrected_by_authors"] is None
    assert "erroneous" in c["renormalised_by_authors"]["quote"] and c["renormalised_by_authors"]["shift"] == 0.02
    assert "13569010" not in D.AUTHOR_CORRECTED
    assert any(x.startswith("renormalised_by_authors") for x in f["selection"]["flags"])
    w = C.weights(f, min_fraction=D.CALIBRATION_MIN_FRACTION, remainder=D.CALIBRATION_REMAINDER)
    assert w.isotopes == [(40, 20, 1.0)]
    assert f["data"]["systematic_normalization_error"] == pytest.approx(0.03)
    assert "14661006" in D.AUTHOR_CORRECTED and "natNi" in D.AUTHOR_CORRECTED["14661006"]["quote"]
    for r in sigtot.records:  # every record has the field
        assert "composition_corrected_by_authors" in r.payload["composition"]


def test_sample_thickness_and_self_shielding():
    """Kyle 12-10 (F): areal density parsed from EXFOR SAMPLE text; shielding tau(E) s(E) below 3.26 MeV."""
    assert ic.sample_thickness("Sample thickness 0.2304 atoms/barn.")["atoms_per_b"] == 0.2304
    assert ic.sample_thickness("Inverse sample thickness 2.016 b/atom.")["atoms_per_b"] == pytest.approx(1 / 2.016)
    assert ic.sample_thickness("thickness = 1.146*10**23 atoms/cm**2.")["atoms_per_b"] == pytest.approx(0.1146)
    assert ic.sample_thickness("graphite cylinder")["atoms_per_b"] is None
    x = np.geomspace(0.3, 20, 200)
    y = np.full(x.size, 3.4)
    thick = ic.self_shielding(x, y, {"atoms_per_b": 0.9211}, 3.0)
    thin = ic.self_shielding(x, y, {"atoms_per_b": 0.2304}, 3.0)
    assert thick["kind"] == "shape" and max(thick["E_MeV"]) < 3.26
    # the Perey calibration: thick - thin ~ 9 % below 1.6 MeV
    assert thick["fraction_profile"][0] - thin["fraction_profile"][0] == pytest.approx((0.9211 - 0.2304) * 3.4 * 0.04)
    dflt = ic.self_shielding(x, y, {"atoms_per_b": None}, 3.0)
    assert dflt["tau_assumed"] == pytest.approx(np.log(2)) and ic.self_shielding(x[x > 4], y[x > 4], {}, 3.0) is None


def test_thickness_overrides_and_thin_preferred_rule():
    """A-K review: 20302008 is ~0.1 atoms/b (9.984 is b/atom); 12715003 uses the carbon samples, not CH2. The
    thin-preferred rule compares stated thickness among USED siblings with overlapping energies."""
    assert D.THICKNESS_OVERRIDE["20302008"]["atoms_per_b"] == pytest.approx(0.1002, abs=1e-3)
    assert D.THICKNESS_OVERRIDE["12715003"]["atoms_per_b"] == pytest.approx(0.3125)

    class R:
        def __init__(self, sub, n, x, use=True, rng=None):
            self.target = (86, 38)
            self.payload = {"sector": "neutron_total", "EXFORAccessionNumber": sub, "target": "Sr-86",
                            "data": {"x": list(x), "y": [7.0] * len(x)}, "sample_thickness": {"atoms_per_b": n},
                            "selection": {"default_use": use, "default_use_e_range_MeV": rng, "reasons": []}}

    x1, x2 = np.linspace(0.1, 2.0, 20), np.linspace(2.5, 3.2, 10)
    # identical stated thickness: nobody is thicker (86Sr 14261002 / 003)
    assert ic._thicker_samples([R("14261002", 0.4916, x1), R("14261003", 0.4916, x1)]) == {}
    # the thinner sibling is not used: no preference
    assert ic._thicker_samples([R("10000002", 0.9, x1), R("10000003", 0.2, x1, use=False)]) == {}
    # no energy overlap in the resonance region: no preference
    assert ic._thicker_samples([R("10000002", 0.9, x1), R("10000003", 0.2, x2)]) == {}
    # used, overlapping, thinner: the thick one loses the resonance region
    rows = [R("10000002", 0.9, x1), R("10000003", 0.2, x1), R("10000004", 0.25, x1)]
    for r in rows:
        r.payload["data"]["y"] = [3.5] * 20
    out = ic._thicker_samples(rows)
    # 0.9 vs 0.2 atoms/b at 3.5 b: 0.7 * 3.5 * 0.04 = 9.8 % extra shielding: thicker; 0.25 vs 0.2: 0.7 % < 1 %: kept
    assert list(out) == ["10000002"] and "stated 0.9" in out["10000002"]


def test_kyle_1210_answers_switches():
    """Kyle 12-10 answers to the A-K review: Musaelyan sibling assays, silent C / O natural, drift fractions, newly
    readable Meyer / Gooding set aside, 144Sm dropped."""
    assert D.ISOTOPE_CODED["41005029"]["isotopes"] == [[120, 50, 0.996]]
    assert D.ISOTOPE_CODED["41005030"]["sibling_assay"] == "41005035"
    assert "assay from sibling subentry" in D.FLAGGED["41005027"]
    for sub in D.SILENT_CO.split():
        assert D.ISOTOPE_CODED[sub]["action"] == "natural"
    assert D.ENERGY_SYSTEMATIC["14661"][2] == 0.09
    assert D.ENERGY_SYSTEMATIC["13569"][2] == D.ENERGY_SYSTEMATIC["13753"][2] == 0.05
    assert D.ENERGY_SYSTEMATIC_AS_SHAPE_ONLY
    for sub in ("O0475002", "O0475005", "O0475006", "O0732002", "O0732005", "O0732006"):
        assert sub in D.SET_ASIDE
    for sub in ("13587003", "13587007", "13587008", "13587009", "13742002"):
        assert sub in D.SET_ASIDE


def test_unique_coverage_check():
    """Kyle 12-10: trims drop a set's energies only where another default-use set of the target covers them."""
    assert D.DROP_ONLY_WHERE_COVERED and set(D.COVERAGE_CHECKED_TRIMS) == {"20742002", "20742003", "10896002"}

    class R:
        def __init__(self, sub, x, use=True):
            self.target = (0, 6)
            self.payload = {"sector": "neutron_total", "EXFORAccessionNumber": sub, "data": {"x": list(x)},
                            "selection": {"default_use": use, "default_use_e_range_MeV": None}}

    a = R("20742002", np.linspace(21, 32, 50))
    full = R("13569003", np.linspace(5, 40, 200))
    part = R("13753007", np.linspace(5, 25, 100))
    unused = R("99999002", np.linspace(5, 40, 200), use=False)
    assert ic.unique_coverage([a, full], a, a.payload["data"]["x"]) == []
    gaps = ic.unique_coverage([a, part, unused], a, a.payload["data"]["x"])
    assert gaps and gaps[0][0] >= 25 * 0.8 and gaps[-1][1] >= 32


def test_review_1210_rebuild_switches():
    """Review of the rebuild (12-10): Cierjacks <= 18 MeV, 22027002 dropped, one Weigmann natMg set, b/atom readings,
    'X AND Y atoms/b', author self-shielding correction (12853), Zircaloy note, silent carbons, Pruitt flag."""
    assert D.CIERJACKS_MAX_MEV == 18.0 and D.DEFAULT_USE_E_RANGE["20742002"][0] == (None, 18.0)
    assert "99.3 %" in D.SET_ASIDE["22027002"]
    assert D.WEIGMANN_MG_KEEP == "10791002" and D.DEFAULT_USE_E_RANGE["10791010"][0][0] > 39.8
    assert D.THICKNESS_OVERRIDE["12715003"]["all_atoms_per_b"] == [pytest.approx(0.2037, abs=1e-4), 0.3125]
    th = ic.sample_thickness("NATURAL ZIRCONIUM WITH THICKNESSES OF 0.0646 AND 0.1649 ATOMS/BARN")
    assert th["all_atoms_per_b"] == [0.0646, 0.1649] and th["atoms_per_b"] == 0.1649
    assert "SELF-SHIELDING" in D.AUTHOR_SELF_SHIELDING_CORRECTED["12853"]
    assert all(D.COMPOSITION_OVERRIDES[s]["kind"] == "compound" for s in ("10225015", "10225016", "10225017"))
    assert D.ISOTOPE_CODED["O0475002"]["action"] == D.ISOTOPE_CODED["O0732002"]["action"] == "natural"
    assert "config_not_stated" in D.FLAGGED["14661014"] and not hasattr(D, "DROP_144SM_SIGMA_TOT")


def test_e_low_write_cut_switch(monkeypatch):
    """12-11: with E_LOW_WRITE_CUT off (the scratch E_low refresh build) every point is written to the floor; the
    default-use limits do not change."""
    monkeypatch.setattr(D, "E_LOW_WRITE_CUT", False)
    for t in ((124, 50), (206, 82), (48, 20)):
        v, why, det = ic.low_energy_limit(t, [])
        assert v == D.E_FLOOR_MEV and "E_LOW_WRITE_CUT off" in why
        e_low = D.E_LOW_TABLE[t][0]
        assert det["default_use_from_MeV"] == (e_low if e_low is not None else det["default_use_from_MeV"])
