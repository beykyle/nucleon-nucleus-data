"""Author-based uncertainties in the evaluated corpora; the static corpora left as published.

- In the evaluated corpora (ELM, sm3, ``*_evaluated``) no data point may rest on EXFOR's data-point reader
  (digitisation) uncertainty alone. Every record whose EXFOR subentry has reader-only points carries an
  ``author_errors`` step (the Read's error rule, a paper's uncertainty, the Doering table) or was dropped
  (``decisions.drop_reason``), or is allowlisted here with a reason.
- The static corpora (KDUQ, CHUQ, Test) reproduce the published corpora and carry no correction.

See docs/METHODS.md.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from nn_corpora import author_errors as ae
from nn_corpora import chain
from nn_corpora import decisions as D
from nn_corpora.spec import DATA_DIR

#: corpora the corrections apply to, and the static ones they must never touch
CORRECTED = sorted(ae.SCOPE)
STATIC = sorted(ae.EVALUATED)

#: subentry -> why its reader-only points are acceptable as they are
ALLOWLIST = {
    "F0733003": "sm3 curates it with the authors' 3 % from ERR-ANALYS (sm3.EXFOR_UNCERTAINTIES)",
    "D0498002": "Daehnick 16O(p,p): DATA-ERR is the authors' random uncertainty (counting statistics etc., ERR-ANALYS); "
                "the reader detector matches its words 'angular readings' (elm_light)",
    "D0049008": "26Mg(p,n) to six 26Al levels at the same angles: the audit (exfor_points) matches by angle across "
                "levels, so the IAS record is compared with ground-state rows; its own DATA-ERR is used (elm_light)",
    "O2048002": "Orihara 18O(p,p): excitation functions at fixed angles, rows 4-6 keV apart; the audit compares the "
                "6.041 MeV record with a neighbouring energy's row; its errors equal EXFOR's DATA-ERR at 6.041 MeV "
                "(the authors' bars read off their figure; checked 2026-11-11) (elm_light)",
    "10573004": "natural Si(n,n) 0.5-3 MeV excitation functions, rows 1 keV apart: the audit compares records with a "
                "neighbouring energy's row; each record equals EXFOR's DATA-ERR at its own energy (checked "
                "2026-11-11) (elm_light)",
}


def records(corpus):
    for path in sorted((DATA_DIR / corpus).rglob("*.json")):
        if path.name in ("manifest.json", "excluded.json", "systematic_modes.json"):  # corpus-level files
            continue
        for rec in json.loads(path.read_text()):
            yield path, rec


def keys(corpus):
    return {(path.parent.name, rec["EXFORAccessionNumber"], rec.get("energy"), rec["type"])
            for path, rec in records(corpus)}


# -- static corpora ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize("corpus", STATIC)
def test_static_corpora_are_not_corrected(corpus):
    bad = [rec["EXFORAccessionNumber"] for _, rec in records(corpus)
           if ae.steps_of(rec) or any(s.get("stage") == "evaluate" for s in rec.get("chain", []))]
    assert not bad, f"{corpus} is static, but records carry author-uncertainty corrections: {bad[:10]}"


@pytest.mark.parametrize("static", STATIC)
def test_evaluated_corpus_is_its_static_corpus_less_the_drops(static):
    from nn_corpora import inelastic
    evaluated = ae.EVALUATED[static]
    flagged = {(path.parent.name, rec["EXFORAccessionNumber"], rec.get("energy"), rec["type"])
               for path, rec in records(static)
               if inelastic.drop_rule(rec.get("inelastic_contamination"), evaluated)}
    kept = {k for k in keys(static) if not D.drop_reason(k[1], evaluated) and k not in flagged}
    assert kept == keys(evaluated)


# -- evaluated corpora -------------------------------------------------------------------------------------------


@pytest.mark.parametrize("corpus", CORRECTED)
def test_no_dropped_record_remains(corpus):
    left = [rec["EXFORAccessionNumber"] for _, rec in records(corpus) if D.drop_reason(rec["EXFORAccessionNumber"], corpus)]
    assert not left, f"{corpus}: dropped subentries still present: {left}"


def author_y_err(rec):
    """The author-error evaluation's y_err: an ELM record may have had it raised by the ELM error floor since."""
    return chain.pre_floor_errors(rec)


def test_doering_is_the_thesis_table():
    table = ae.doering_table()
    seen = 0
    for corpus in ("elm", "sm3"):
        for _, rec in records(corpus):
            sub = rec["EXFORAccessionNumber"][:8]
            if sub in table:
                seen += 1
                rows = table[sub]
                assert rec["data"]["x"] == [a for a, _, _ in rows]
                assert np.allclose(rec["data"]["y"], [1e-3 * v for _, v, _ in rows])
                assert np.allclose(np.asarray(author_y_err(rec)) / np.asarray(rec["data"]["y"]),
                                   [e / 100 for _, _, e in rows])
                assert rec["data"]["systematic_normalization_error"] == pytest.approx(np.hypot(0.10, 0.05))
    assert seen == 24, "12 Doering sets in each of elm and sm3"


def test_author_steps_only_in_evaluated_corpora():
    """The author errors are part of the read and the curation of the evaluated corpora, nowhere else."""
    seen = sum(1 for corpus in CORRECTED for _, rec in records(corpus) if ae.steps_of(rec))
    assert seen


def test_fill_interpolates_and_extrapolates_flat():
    th = np.array([10.0, 20.0, 30.0, 40.0, 50.0])
    filled = ae._fill(th, np.array([np.nan, 0.02, np.nan, 0.04, np.nan]))
    assert np.allclose(filled, [0.02, 0.02, 0.03, 0.04, 0.04])


def test_same_record_same_corrections_in_every_corpus():
    """A corrected record that appears in several evaluated corpora has the same uncertainties in each."""
    seen = {}
    for corpus in CORRECTED:
        for _, rec in records(corpus):
            if not ae.steps_of(rec):
                continue
            key = (rec["EXFORAccessionNumber"], rec.get("energy"), tuple(rec["data"]["x"]), tuple(rec["data"]["y"]))
            d = rec["data"]
            if key in seen:
                other, (y_err, norm) = seen[key]
                assert np.allclose(author_y_err(rec), y_err), f"{key[:2]}: y_err {corpus} vs {other}"
                assert d["systematic_normalization_error"] == pytest.approx(norm), f"{key[:2]}: norm {corpus} vs {other}"
            else:
                seen[key] = (corpus, (author_y_err(rec), d["systematic_normalization_error"]))


def test_analysing_powers_take_only_their_own_normalisation():
    """Cross-section normalisations (NORM) cancel in an analysing power; NORM_AY is the Ay scale."""
    fricke = 0
    for corpus in CORRECTED:
        for _, rec in records(corpus):
            if rec["type"] != "APower":
                continue
            sub = rec["EXFORAccessionNumber"]
            norm = rec["data"]["systematic_normalization_error"]
            if sub[:5] in ae.NORM_AY:
                assert norm == pytest.approx(ae.NORM_AY[sub[:5]][0]), (corpus, sub)
                fricke += 1
            for key in (sub[:8], sub[:5]):
                if key in ae.NORM:
                    assert norm != pytest.approx(ae.NORM[key][0]), f"{corpus} {sub}: Ay with a cross-section norm"
    assert fricke >= 4, "the Fricke Ay sets of elm, kduq_evaluated and chuq_evaluated"


def test_drop_reasons_only_in_scope():
    for sub in D.DROP_FLAGGED:
        for corpus in CORRECTED:
            assert D.drop_reason(sub, corpus)
        for corpus in STATIC:
            assert D.drop_reason(sub, corpus) is None
    assert D.drop_reason("O0211012", "elm") is None, "Fulmer's tables are kept"
    for sub in ("F1127005", "F1127008"):  # entry-level keys of DROP_MISCOMPILED / DROP_INCONSISTENT
        assert D.drop_reason(sub, "elm") and D.drop_reason(sub, STATIC[0]) is None


def test_one_table_compiled_twice_is_used_once():
    """Identical tables in two entries: the later compilation (O0032, Sakaguchi) or the original one (T0108007) is
    written, the other copy dropped, in every sector, and no ELM-family corpus holds both. The 144Sm 65 MeV cross
    section is E0904044 with the uncertainties of O0032069 (elm.UNCERTAINTY_TRANSPLANT)."""
    for drop, keep in (("E0166012", "O0032002"), ("E0166013", "O0032002"), ("E0166028", "O0032021"),
                       ("E1201014", "O0032025"), ("E1201015", "O0032025"), ("E1201012", "O0032065"),
                       ("T0152002", "T0108011"), ("T0152003", "T0108007"), ("T0152007", "T0108008")):
        assert D.drop_rule(drop, "elm")[0] == "decisions.DROP_DUPLICATE_COMPILATION"
        assert keep in D.drop_reason(drop, "elm")
        assert D.drop_reason(keep, "elm") is None
    assert D.drop_reason("E0166013", "kduq_evaluated") is None  # the reproduction corpora keep their selection
    for corpus in D.SPSDD_DROP_CORPORA:
        subs = {rec["EXFORAccessionNumber"][:8] for _, rec in records(corpus)}
        assert not subs & set(D.DROP_DUPLICATE_COMPILATION), corpus
    (sm,) = [r for p, r in records("elm") if p.parent.name == "elastic_diff_xs" and p.stem == "Sm_144"
             and r["EXFORAccessionNumber"].startswith(("E0904", "O0032"))]
    assert sm["EXFORAccessionNumber"] == "E0904044" and min(sm["data"]["y_err"]) > 0


@pytest.mark.slow
def test_fricke_is_reader_plus_authors_column():
    """O0328: at points where EXFOR has the authors' ERR-1, the error is exactly ERR-DIG (+) ERR-1, both at the
    record's points and in its units (``chain.replay_columns``). Checked where ERR-1 is not labelled PER-CENT (the
    analysing powers and O0328014); the PER-CENT-labelled ones are read as absolute (``read_rule``)."""
    checked = 0
    for corpus in CORRECTED:
        for _, rec in records(corpus):
            sub = rec["EXFORAccessionNumber"]
            if not sub.startswith("O0328") or rec["chain"][0]["args"]["errors"]["absolute_factor"] is not None:
                continue
            _, cols = chain.replay_columns(rec)
            has = cols["ERR-1"] > 0
            want = np.hypot(cols["ERR-DIG"], cols["ERR-1"])
            err = chain.pre_floor_errors(rec)  # _direct copies: the error before the compound-elastic step
            assert np.allclose(np.asarray(err)[has], want[has], rtol=1e-6), (corpus, sub)
            checked += 1
    assert checked >= 5


@pytest.mark.slow
@pytest.mark.parametrize("corpus", CORRECTED)
def test_every_reader_only_record_is_corrected(corpus):
    """Audit each record against its EXFOR subentry (author_errors.audit_record): no point without an
    author error, and no point whose error is below the author error EXFOR has for it."""
    bad = []
    for _, rec in records(corpus):
        found = ae.audit_record(rec)
        if found is None or rec["EXFORAccessionNumber"][:8] in ALLOWLIST:
            continue
        if "error" in found:
            bad.append((rec["EXFORAccessionNumber"], found["error"]))
        elif found["author_unused_angles"]:
            bad.append((rec["EXFORAccessionNumber"], rec.get("energy"),
                        f"error below EXFOR's author error at {found['author_unused_angles'][:5]} deg"))
        elif found["n_reader_only"]:
            bad.append((rec["EXFORAccessionNumber"], rec.get("energy"), f"{found['n_reader_only']} reader-only"))
    assert not bad, f"{corpus}: records resting on reader errors: {bad[:10]}"


@pytest.mark.slow
def test_missing_exfor_entry_raises():
    """A missing entry file must not read as an entry without ERR-ANALYS."""
    from nn_corpora import x4text

    with pytest.raises(FileNotFoundError):
        x4text.subentries("Z9999")


# -- data-set selection, the audit, and the scripts --------------------------------------------------------------


class FakeDataSet:
    """The parts of an x4i3 data set that author_errors reads."""

    def __init__(self, labels, units, data, quantity=("DA",)):
        self.labels, self.units, self.data = labels, units, data
        self.reaction = [type("R", (), {"quantity": list(quantity)})()]


def test_ratio_to_rutherford_is_not_a_polarisation():
    """A ratio to Rutherford is dimensionless like an analysing power; the REACTION quantity tells them apart."""
    assert not ae.is_polarisation(FakeDataSet([], [], [], ("DA", "RTH")))
    assert ae.is_polarisation(FakeDataSet([], [], [], ("POL/DA", "ANA")))
