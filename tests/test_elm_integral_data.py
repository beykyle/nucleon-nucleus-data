"""The written integral sectors carry the stage-4 selection decisions (nn_corpora.decisions), and every decision
key still matches a record (EXFOR renumbering would otherwise silently disable it)."""
import json

import numpy as np
import pytest

from nn_corpora import decisions as D
from nn_corpora import annotate, exclusions, spec

INTEGRAL = ("neutron_total", "proton_reaction", "proton_reaction_inverse")


def records(sectors=INTEGRAL, corpora=spec.ELM_CORPORA):
    for c in corpora:
        for s in sectors:
            for path in sorted((spec.DATA_DIR / c / s).glob("*.json")):
                for r in json.loads(path.read_text()):
                    yield path, r


def test_every_record_has_a_selection_block():
    for path, r in records():
        sel = annotate.selection(r)
        assert sel["default_use"] in (True, False), path  # Kyle 12-10: no "holdout_only"
        if sel["default_use"] is not True:
            assert sel["reasons"], (path, r["EXFORAccessionNumber"])
        if r["composition"]["kind"] == "unknown":
            assert sel["default_use"] is False


def test_flagged_keys_match_records_and_carry_the_flag():
    """Each FLAGGED key names a written record that carries the flag, or a data set left out as a whole by a later
    rule (11460002: every point inside the natMg integral window)."""
    seen = {}
    for _, r in records():
        seen[r["EXFORAccessionNumber"]] = r
    left_out = {e.get("subentry") for c in spec.ELM_CORPORA for s in INTEGRAL
                for e in exclusions.load(c, spec.DATA_DIR)["sectors"].get(s, {}).get("excluded", [])}
    for key, why in D.FLAGGED.items():
        assert key in seen or key in left_out, key
        if key in seen:
            assert why in annotate.selection(seen[key])["flags"]


def _sparse(corpus: str) -> set[str]:
    """The sigma_tot subentries the few-point rule left out (decisions.SPARSE_MIN_POINTS)."""
    doc = json.loads((spec.DATA_DIR / corpus / "excluded.json").read_text())
    return {e["subentry"] for e in doc["sectors"]["neutron_total"]["excluded"]
            if e["chain"][-1].get("register") == "decisions.SPARSE_MIN_POINTS"}


def test_12c_evaluation_set():
    recs = {r["EXFORAccessionNumber"]: r for p, r in records(("neutron_total",), ("elm_light",))
            if p.stem in ("C_12", "C_0")}
    gone = _sparse("elm_light")  # sets of the evaluation set the few-point rule left out
    assert not (set(recs) & gone)
    for sub in D.EVAL_12C_MEMBERS:
        if sub not in gone:
            assert annotate.selection(recs[sub])["evaluation_sets"][D.EVAL_12C]["status"] == "member", sub
    for sub, (rng, _) in D.EVAL_12C_SET_ASIDE.items():
        if sub in gone:
            continue
        st = annotate.selection(recs[sub])["evaluation_sets"][D.EVAL_12C]
        if sub in D.EVAL_12C_MEMBERS:  # review B item 10: a member with a set-aside range (Larson 1980 above 70 MeV)
            assert st["status"] == "member" and st["set_aside_e_range_MeV"] == list(rng), sub
        else:
            assert st["status"] == "set_aside", sub
    # no non-member status starts with "member"; the Kellie / Perey + Clement alternatives are labelled
    for r in recs.values():
        st = annotate.selection(r)["evaluation_sets"][D.EVAL_12C]
        assert st["status"] in ("member", "set_aside", "not_selected")
    for group, alt in D.EVAL_12C_ALTERNATIVES.items():
        for option, subs in alt["options"].items():
            for sub in subs:
                st = annotate.selection(recs[sub])["evaluation_sets"][D.EVAL_12C]
                assert (st["alternative_group"], st["alternative"]) == (group, option)
    # the cyclotron rule is the pre-1980 data (coordinator 12-10): Franz 1988 (22117003, left out by the few-point
    # rule: 8 points, covered by denser natC sets), Gordon 1983 not caught
    assert "22117003" in gone
    assert annotate.selection(recs["12839003"])["evaluation_sets"][D.EVAL_12C]["status"] == "not_selected"
    rules = {s for s, r in recs.items()
             if annotate.selection(r)["evaluation_sets"][D.EVAL_12C]["reason"] in D.EVAL_12C_RULES.values()}
    # every set the two rules catch (single-point 14 MeV; 40-190 MeV cyclotron) is caught, or left out by the few-point
    # rule (fewer than 10 points, covered by denser natC sets); the few-point rule took 22 of the 25
    caught = {"10230003", "10379004", "10379005", "10379006", "11039007", "11041004", "11053004", "11057005",
              "11081005", "11088004", "11146006", "11151003", "11174007", "11177003", "11338002", "12069015",
              "12524007", "12641004", "13038003", "13850002", "20907006", "21257002", "21378003", "22573004", "40709003"}
    assert caught <= rules | gone and rules >= {"11088004", "11338002", "21378003"}
    # no record is both a member and set aside, and none outside 12C carries the set
    for p, r in records(("neutron_total",)):
        if p.stem not in ("C_12", "C_0"):
            assert D.EVAL_12C not in annotate.selection(r)["evaluation_sets"]


def test_actinide_sigtot_in_elm_test():
    """Kyle 12-10: the deformed actinides are elm_test/neutron_total (out_of_domain "deformed"), not an elm sector."""
    assert not (spec.DATA_DIR / "elm" / D.HOLDOUT_SECTOR).exists()
    recs = list(records(("neutron_total",), (D.TEST_CORPUS,)))
    recs = [(p, r) for p, r in recs if r["target"] != "Sm-0"]  # natural Sm: test_natural_sm_sigtot_in_elm_test
    assert {p.stem for p, _ in recs} <= {"Th_232", "U_238", "U_0"} and {"Th_232", "U_238"} <= {p.stem for p, _ in recs}
    subs = {r["EXFORAccessionNumber"] for _, r in recs}
    assert set(D.HOLDOUT_REFERENCE.values()) <= subs and {"13753029", "13753030"} <= subs
    assert not {s for s in subs if s.startswith("14825") and s not in D.HOLDOUT_REFERENCE.values()}  # no Np, 235U
    for _, r in recs:
        x = np.asarray(r["data"]["x"])
        assert x.min() >= D.HOLDOUT_E_MIN and x.max() <= D.E_CAP_EXTENDED
        assert annotate.selection(r)["default_use"] in (True, False) and r["out_of_domain"] == "deformed"
        assert r["corpus"] == D.TEST_CORPUS and r["sector"] == "neutron_total"
        # the neutron_total region keys: the system's windows, written from the hold-out start
        assert set(r["regions"]) == {"windows", "write_from_MeV", "smooth_min_MeV"}
        assert r["regions"]["write_from_MeV"] == D.HOLDOUT_E_MIN
    assert not set(D.HOLDOUT_EXCLUDED) & subs
    # never in elm / elm_light
    for _, r in records(("neutron_total",), ("elm", "elm_light")):
        assert r["target"] not in ("Th-232", "U-238", "Th-0", "U-0")


def test_angular_selection_keys_match_records():
    """The D-7 angular list (applied at the snapshot) points at records that exist (adds: EXFOR subentries)."""
    from nn_corpora import errors

    have = set()
    for c in spec.ELM_CORPORA:
        for s in ("elastic_diff_xs", "charge_exchange"):
            for path in sorted((spec.DATA_DIR / c / s).glob("*.json")):
                for r in json.loads(path.read_text()):
                    have.add((s, r["EXFORAccessionNumber"], r.get("energy")))
    for sector, sub, energy, action, why in D.ANGULAR_SELECTION:
        assert why
        assert action in ("drop", "flag", "elm_test:odd-A"), action  # Kyle 12-10: no "add_holdout"
        if action.startswith("elm_test:"):
            assert D.ANGULAR_OUT_OF_DOMAIN[sub] == action.split(":")[1] and "elm_test" in why
            assert any(k[1] == sub for k in errors.entry_data_sets(sub[:5])), sub
            continue
        assert any(s == sector and r == sub and (energy is None or abs(e - energy) < 1e-6)
                   for s, r, e in have), (sector, sub, energy)


def test_known_compositions_are_used_and_weights_resolve():
    """Kyle 12-10: every known mixture default_use True; only unknown compositions excluded. Every used record's
    weights resolve with the calibration settings (partial listings filled, recorded; never > 1)."""
    from nn_corpora import composition as C

    for path, r in records(("neutron_total", "proton_reaction")):
        kind = r["composition"]["kind"]
        if kind == "unknown":
            assert annotate.selection(r)["default_use"] is False
            continue
        if annotate.selection(r)["default_use"] is True:
            w = C.weights(r, min_fraction=D.CALIBRATION_MIN_FRACTION, remainder="natural")
            assert sum(f for *_, f in w.isotopes) == pytest.approx(1.0), (path, r["EXFORAccessionNumber"])
        if kind in ("natural", "enriched"):  # never excluded for their composition
            assert not any(x.startswith(("natural element", "enriched <")) for x in annotate.selection(r)["reasons"]), \
                (path, r["EXFORAccessionNumber"])


def test_pn_high_energy_records_match_exfor():
    """D-6: every recorded high-energy (p,n) subentry exists; the IAS E-EXC is a value of its table."""
    from nn_corpora import errors

    for sector, sub, energy, action, ex, why in D.PN_HIGH_ENERGY:
        assert why and action in ("add_candidate", "needs_paper")  # Kyle 12-10: no "add_holdout"
        (ds,) = [v for k, v in errors.entry_data_sets(sub[:5]).items() if k[1] == sub]
        labels = list(ds.labels)
        en = labels.index("EN")
        assert all(abs(r[en] - energy) < 1 for r in ds.data), sub
        if ex is not None:
            col = next(i for i, l in enumerate(labels) if l in ("E-EXC", "E-LVL"))
            assert any(abs(r[col] - ex) < 1e-6 for r in ds.data), sub


def test_16o_28si_evaluation_sets_and_pruitt_water_components():
    """Kyle 12-10: 16O / 28Si evaluation labels as for 12C; Pruitt water samples carry the entry and water terms."""
    for spec_ in D.EVAL_SETS.values():
        stem = {(16, 8): ("O_16", "O_0"), (28, 14): ("Si_28", "Si_0")}[spec_["target"]]
        recs = {r["EXFORAccessionNumber"]: r for p, r in records(("neutron_total",), ("elm_light",)) if p.stem in stem}
        for sub in spec_["members"]:
            assert annotate.selection(recs[sub])["evaluation_sets"][spec_["name"]]["status"] == "member", sub
        for sub in spec_["set_aside"]:
            assert annotate.selection(recs[sub])["evaluation_sets"][spec_["name"]]["status"] == "set_aside", sub
        for sub, note in spec_["flags"].items():
            assert note in annotate.selection(recs[sub])["flags"]
    for p, r in records(("neutron_total",)):
        comps = [c for c in r["normalization_components"] if c["kind"] == "scale"]
        assert r["data"]["systematic_normalization_error"] == pytest.approx(
            float(np.sqrt(sum(c["fraction"] ** 2 for c in comps))))
        if r["EXFORAccessionNumber"] in ("14661010", "14661009"):  # (NORM_COMPONENTS also holds Horen's offset term)
            assert [c["group"] for c in comps][1:] == ["14661/water"]
            assert comps[1]["fraction"] == D.WATER_TERM and annotate.selection(r)["default_use"] is True
        elif r["EXFORAccessionNumber"].startswith("14661"):  # the other Pruitt targets: the sample term only
            g = comps[0]["group"]
            assert len(comps) == 1 and (g == r["EXFORAccessionNumber"] or g.startswith("14661/sample/")), g


def test_pruitt_energy_systematic_and_run_configuration():
    """Pruitt 2020: the high-energy drift only as a correlated shape component per run configuration (linear above
    DRIFT_E0, half-normal prior of scale DRIFT_PRIOR_SCALE at DRIFT_E_REF), not in y_err; run configuration metadata."""
    seen = 0
    for p, r in records(("neutron_total",)):
        if not r["EXFORAccessionNumber"].startswith("14661"):
            continue
        seen += 1
        shape = [c for c in r["normalization_components"] if c.get("mode") == "high_energy_drift"]
        assert len(shape) == 1 and shape[0]["kind"] == "shape" and shape[0]["zero_mean"]
        assert (shape[0]["E0_MeV"], shape[0]["E_ref_MeV"]) == (D.DRIFT_E0, D.DRIFT_E_REF)
        assert shape[0]["prior"] == {"amplitude": "half_normal", "scale": D.DRIFT_PRIOR_SCALE}
        rc = r["run_configuration"]
        assert shape[0]["group"] == f"{rc['group']}/drift"
        if r["EXFORAccessionNumber"] in ("14661014", "14661015"):  # C, Pb: a best guess from the energy grid
            assert rc["group"] == "14661/ni_rh" and rc["inferred"] and "best guess" in shape[0]["reason"]
        assert "energy_dependent_systematic" not in r
    assert seen >= 8


def test_review_c_interim_switches():
    """Review C: 208Pb low energies not used by default (below the top of its integral window); Pruitt water samples in
    training (Kyle 12-10, D); Harvey 13766 groups per subentry; Finlay 13569012 used (Kyle 12-10: the only isotopic
    90Zr sigma_tot above 10 MeV) with 3 % (+) 4 % normalisation, not core; 13569010 caveat flagged."""
    for p, r in records(("neutron_total",), ("elm",)):
        sub = r["EXFORAccessionNumber"]
        if p.stem == "Pb_208":
            lo = r["regions"]["windows"]["int"][0][1]
            assert annotate.selection(r)["default_use_e_range_MeV"][0] >= lo
        if sub.startswith("13766"):
            assert r["norm_group"] == sub
        if sub == "13569012":
            assert annotate.selection(r)["default_use"] is True and "shape_only" not in annotate.selection(r)
            assert r["curation"]["status"] == "use" and not r["curation"]["core"]
            assert r["composition"]["kind"] == "isotopic" and r["composition"]["assumed_enrichment"]
            assert r["data"]["systematic_normalization_error"] == pytest.approx(float(np.hypot(0.03, 0.04)))
    for p, r in records(("neutron_total",), ("elm_light",)):
        sub = r["EXFORAccessionNumber"]
        if sub.startswith("13766"):
            assert r["norm_group"] == sub
        if sub in ("14661010", "14661009"):
            assert annotate.selection(r)["default_use"] is True  # Kyle 12-10 (D): the water samples in training
    assert "13569010" in D.FLAGGED


def test_c0136002_missing_stat_errors_rule():
    """Review C (5): the forward points of C0136002 have no ERR-S in EXFOR; the D-7 rule gives them the set's median
    relative ERR-S (flagged)."""
    from nn_corpora import errors

    angles, rule, flag = D.ANGULAR_MISSING_ERRORS["C0136002"]
    (ds,) = [v for k, v in errors.entry_data_sets("C0136").items() if k[1] == "C0136002"]
    lab = list(ds.labels)
    ia, ie, iy = lab.index("ANG"), lab.index("ERR-S"), lab.index("DATA")
    blank = sorted(r[ia] for r in ds.data if not r[ie])
    assert blank == list(angles) and "median" in rule and flag
    rel = [r[ie] / r[iy] for r in ds.data if r[ie]]
    assert len(rel) >= 2 and np.median(rel) > 0


def test_kyle_1210_late_decisions_in_the_written_data():
    """Kyle 12-10 (late): natural targets in X_0 files (C); Pruitt water in training with the 5 % water group (D);
    zero-mean drift modes for Pruitt run configurations and the LANSCE analog family (E); thickness metadata and
    thin-sample preference (F); the per-set low-energy systematic of Harvey 13732002 (H)."""
    for path, r in records(("neutron_total", "proton_reaction")):
        if r["target"].endswith("-0"):
            assert path.stem.endswith("_0"), path
        if r["composition"]["kind"] == "natural" and r["target"] not in ("Th-232",):
            assert r["target"].endswith("-0"), (path, r["EXFORAccessionNumber"])
    groups = {}
    for path, r in records(("neutron_total",)):
        sub = r["EXFORAccessionNumber"]
        assert "sample_thickness" in r and "source" in r["sample_thickness"], (path, sub)
        for c in r["normalization_components"]:
            if c["kind"] == "shape" and c.get("class") not in D.SELF_SHIELDING_SIGNED:
                assert c.get("zero_mean") is True, (sub, c["group"])
                groups.setdefault(c["group"], set()).add(sub[:5])
        if sub in ("14661010", "14661009"):
            assert annotate.selection(r)["default_use"] is True
            assert [c["fraction"] for c in r["normalization_components"] if c["kind"] == "scale"] == [0.01, 0.05]
        if sub == "13732002":
            assert any(c["group"] == "13732002/low_energy" for c in r["normalization_components"])
        assert all("high_energy_drift" not in x for x in r.get("error_model", "").split(";") if "in y_err" in x
                   and "not in y_err" not in x)
    assert groups.get("13569/drift") == {"13569"} and groups.get("13753/drift") == {"13753"}
    assert {g for g in groups if g.startswith("14661/")} >= {"14661/sn_o/drift", "14661/ni_rh/drift"}


def test_integral_records_carry_their_windows():
    """Every neutron_total and proton_reaction record of the ELM family carries its system's windows (final, one
    reason, no history) and nothing below its write cut; a record with points in its integral window's band carries it."""
    n = 0
    for p, r in records(("neutron_total", "proton_reaction")):
        reg = r["regions"]
        assert set(reg["windows"]) == {"ang", "int", "ang_check", "int_check", "reason"}, p
        assert not {"low_energy_limit_MeV", "limit_reason", "limit_details", "excluded_band_MeV"} & set(reg), p
        assert min(r["data"]["x"]) >= reg["write_from_MeV"] - 1e-12, (p, r["EXFORAccessionNumber"])
        x = np.asarray(r["data"]["x"])
        for lo, hi in reg["windows"]["int"]:
            if lo > D.E_FLOOR_MEV and not reg["windows"]["int_check"]:
                assert not ((x >= lo) & (x < hi)).any(), (p, r["EXFORAccessionNumber"])  # a band is not written
        inb = np.zeros(x.size, bool)
        for lo, hi in reg["windows"]["int_check"]:
            inb |= (x >= lo) & (x < hi)
        band = (r.get("selection") or {}).get("band_e_range_MeV")
        assert bool(inb.any()) == (band is not None), (p, r["EXFORAccessionNumber"])  # band points marked
        assert band is None or band in reg["windows"]["int_check"]
        n += 1
    assert n > 100


def test_resonance_table_from_ripl3_nook():
    """Kyle 12-10 (J): D0 from RIPL-3 resonances0.dat at the pinned Nook commit; TALYS value kept for comparison."""
    text = (spec.REPO_ROOT / D.RESONANCE_TABLE).read_text().splitlines()
    assert "beykyle/nook commit 7a911c52ab" in text[0] and "resonances0.dat" in text[0]
    assert text[1].split(",")[:5] == ["Z", "A", "D0_eV", "dD0_eV", "D0_talys_eV"]


def _only_window(sel: dict) -> bool:
    """True if a record is not used only because it lies in its system's resonance window (spec/windows.csv)."""
    return bool(sel["reasons"]) and all("inside the integral window" in x or x.startswith("inside the angular window")
                                        for x in sel["reasons"])


def test_kyle_1210_answers_in_the_written_data():
    """Kyle 12-10 answers to the A-K review and the review's fixes, in the written integral sectors."""
    seen = {}
    for path, r in records(("neutron_total", "proton_reaction")):
        sub = r["EXFORAccessionNumber"]
        sel = annotate.selection(r)
        seen.setdefault(sub, []).append((path, r))
        if sub == "10721002":  # Johnson: natural Ca, 8 % below 2.5 MeV
            assert path.stem == "Ca_0" and r["composition"]["kind"] == "natural" and sel["default_use"] is True
            assert any(c["group"] == "10721002/low_energy" and c["fraction"] == 0.08
                       for c in r["normalization_components"])
        if sub in D.SIBLING_ASSAY:  # Musaelyan: sibling elastic assays, flagged
            sib, a, f = D.SIBLING_ASSAY[sub]
            # used, unless every point lies in the system's integral window (41005031, 124Sn: all below 2.56 MeV)
            assert r["composition"]["isotopes"] == [[a, 50, f]] and (sel["default_use"] is True or _only_window(sel))
            assert any("assay from sibling subentry " + sib in x for x in sel["flags"])
        if sub in D.SILENT_CO.split():  # 98 % rule: silent C / O are natural
            assert path.stem in ("C_0", "O_0") and r["composition"]["kind"] == "natural", (path, sub)
        if r["target"] == "Sm-144" and r["sector"] == "neutron_total":
            assert sel["default_use"] is False
        for c in r["normalization_components"]:
            if c.get("mode") == "high_energy_drift":
                assert c["kind"] == "shape" and (c["E0_MeV"], c["E_ref_MeV"]) == (D.DRIFT_E0, D.DRIFT_E_REF)
                assert c["fraction"] == D.DRIFT_PRIOR_SCALE, (sub, c)
        if sub[:5] in ("O0475", "O0732") or sub in ("22027002", "12886002"):
            assert sel["default_use"] is False, sub
        if sub in ("20742002", "20742003"):  # trimmed above 20 MeV where covered, else kept with a drift step
            kept = any(c["group"].startswith(sub + "/drift_above") for c in r["normalization_components"])
            assert kept or (sel["default_use_e_range_MeV"][1] == D.CIERJACKS_MAX_MEV
                            and any("coverage check" in x for x in sel["reasons"])), sub
        if any(x.startswith("thicker sample") for x in sel["reasons"]):  # thin preference only where covered
            assert "coverage check" in [x for x in sel["reasons"] if x.startswith("thicker sample")][0], sub
        if sub in D.THICKNESS_OVERRIDE:
            assert r["sample_thickness"]["atoms_per_b"] == D.THICKNESS_OVERRIDE[sub]["atoms_per_b"]
        if sub == "13569010":
            assert r["composition"]["composition_corrected_by_authors"] is None
            assert r["composition"]["renormalised_by_authors"]["shift"] == 0.02
            assert r["data"]["systematic_normalization_error"] == 0.03
        # thin-preferred rule fixed: identical stated thickness (86Sr 14261002), Green natNi 10225023 (0.2883 vs 0.2305
        # atoms/b: ~0.8 % extra shielding) are not "thicker"
        if sub in ("14261002", "10225023"):
            assert not any(x.startswith("thicker sample") for x in sel["reasons"]), (sub, sel["reasons"])
    for sub in ("10721002", "41005027", "41005031", "20302008", "13569010", "14261002"):
        assert sub in seen, sub
    assert "12715003" in _sparse("elm_light")  # two points, covered by denser natC sets
    # Perey natNi thin / thick pair: left out as preliminary data (decisions.PRELIMINARY: STATUS (PRELM), no final set)
    assert "10342003" in D.PRELIMINARY and "10342003" not in seen


def test_review_1210_rebuild_in_the_written_data():
    """Review of the rebuild (12-10), in the written data."""
    from nn_corpora import elm_light

    seen = set()
    for path, r in records(("neutron_total",)):
        sub = r["EXFORAccessionNumber"]
        seen.add(sub)
        comps = [c["group"] for c in r["normalization_components"]]
        if sub.startswith("12853"):
            assert not any(g.endswith("/self_shielding") for g in comps), sub
            assert any(f.startswith("self_shielding_corrected_by_authors") for f in annotate.selection(r)["flags"]), sub
            assert not any(x.startswith("thicker sample") for x in annotate.selection(r)["reasons"]), sub
        if sub == "10791010":
            assert annotate.selection(r)["default_use_e_range_MeV"][0] > 39.8
        if sub in ("10225015", "10225016", "10225017"):
            assert r["composition"]["kind"] == "compound" and "Zircaloy" in r["composition"]["note"]
    assert {"12853016", "10791010", "10225017"} <= seen
    n = 0
    for c in ("elm_light",):
        for s in ("elastic_diff_xs", "elastic_diff_xs_direct"):
            for path in sorted((spec.DATA_DIR / c / s).glob("*.json")):
                for r in json.loads(path.read_text()):
                    sub = r["EXFORAccessionNumber"]
                    if sub in elm_light.LAB_FRAME_EXCLUDED:
                        assert annotate.selection(r)["default_use"] is False
                        n += 1
                    if sub in elm_light.LAB_FRAME_USE_FLAGGED:  # Kyle 12-10: E0823003-006 used, flagged
                        assert annotate.selection(r)["default_use"] is True and r["curation"]["status"] == "use"
                        assert annotate.selection(r)["flags"][0].startswith("no same-energy comparison")
                        n += 1
                    if sub.startswith("20007") or sub == "22075177":  # returned after the lab-frame fix (12-10)
                        sel = annotate.selection(r)  # used, unless in the natC(n) angular window (20007032, 2 MeV)
                        assert sel.get("default_use", True) is not False or _only_window(sel), sub
                        assert any(s["op"] == "frame" and s.get("values") for s in r["chain"]), sub  # the Jacobian
    assert n >= 5


def test_horen_206pb_trim_and_offset_term():
    """Kyle deck review 12-10: Horen 10896002 not used above HOREN_206PB_MAX_MEV (covered by Foster / Carlson); the
    steady -8 % offset below carried as a second scale term (switches in decisions, last section)."""
    (r,) = [r for p, r in records(("neutron_total",), ("elm",)) if r["EXFORAccessionNumber"] == "10896002"]
    lo, hi = annotate.selection(r)["default_use_e_range_MeV"]
    assert hi == D.HOREN_206PB_MAX_MEV == 3.25 and lo >= 0.07
    assert any("not used above 3.25 MeV" in x for x in annotate.selection(r)["reasons"])
    assert not any(c["group"].startswith("10896002/drift") for c in r["normalization_components"])  # covered above
    scale = {c["group"]: c["fraction"] for c in r["normalization_components"] if c["kind"] == "scale"}
    assert scale.pop("10896002/offset") == D.HOREN_OFFSET and list(scale.values()) == [D.DEFAULT_NORM]
    assert r["data"]["systematic_normalization_error"] == pytest.approx(float(np.hypot(0.05, D.HOREN_OFFSET)))
    for sub in ("10047091", "11497030"):  # the covering sets stay in use above the cut
        (o,) = [x for p, x in records(("neutron_total",), ("elm",)) if x["EXFORAccessionNumber"] == sub]
        assert annotate.selection(o)["default_use"] is True and annotate.selection(o)["default_use_e_range_MeV"][1] is None


def test_natural_sm_sigtot_in_elm_test():
    """Kyle 12-10: natural Sm sigma_tot (~49 % 152/154Sm) is out of domain ("deformed"), in elm_test/neutron_total."""
    assert not (spec.DATA_DIR / "elm" / "neutron_total" / "Sm_0.json").exists()
    recs = [r for p, r in records(("neutron_total",), (D.TEST_CORPUS,)) if r["target"] == "Sm-0"]
    assert len(recs) + len({"11320009", "11733008"} & _sparse(D.TEST_CORPUS)) >= 5  # (two few-point sets left out)
    assert all(r["out_of_domain"] == "deformed" and r["sector"] == "neutron_total" for r in recs)
    assert all("regions" in r and r["regions"]["write_from_MeV"] < D.HOLDOUT_E_MIN for r in recs)  # main curation


def test_a_normalisation_group_holds_one_fraction():
    """A scale group is one term: every record in it carries the same fraction (sample groups of subentries that state
    different normalisations are split per subentry)."""
    fractions: dict[str, set] = {}
    for p, r in records(("neutron_total",)):
        for c in r["normalization_components"]:
            if c["kind"] == "scale":
                fractions.setdefault(c["group"], set()).add(round(c["fraction"], 6))
    assert {g: f for g, f in fractions.items() if len(f) > 1} == {}
    assert "10791/sample/Mg_0/0.2192" not in fractions  # Weigmann 10791002 (3 %) and 10791010 (5 %): one group each
