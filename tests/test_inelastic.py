"""Inelastic-contamination flags (nn_corpora.inelastic): the excitation columns, the level table, the D rule, the
evidence quotes, and the records the corpora hold."""
from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from nn_corpora import inelastic, retrieve, spec


class _Nucleus:
    def __init__(self, A, Z):
        self.A, self.Z = A, Z

    def getA(self):
        return self.A

    def getZ(self):
        return self.Z


def data_set(labels, units, rows, A=93, Z=41, products=("SCT",)):
    reaction = SimpleNamespace(targ=_Nucleus(A, Z), products=list(products))
    return SimpleNamespace(labels=list(labels), units=list(units), data=[list(r) for r in rows], reaction=[reaction])


def have_exfor() -> bool:
    from nn_corpora import x4text
    try:
        x4text.x4_dir()
    except Exception:  # noqa: BLE001
        return False
    return True


# --- the excitation columns ------------------------------------------------------------------------------------------

def test_a_single_level_column_is_resolved_not_summed():
    ds = data_set(["E-LVL", "ANG", "DATA"], ["MEV", "ADEG", "MB/SR"], [[0.0, 30, 1.0], [0.0, 40, 0.5]])
    assert inelastic.excitation(ds) is None
    assert retrieve.summed_excitation_bound(ds) is None


def test_repeated_level_columns_are_summed_over_the_levels_listed():
    """45Sc: EXFOR lists E-LVL 0 and 12.4 keV in COMMON (x4i3 keeps both columns): category B, up to 12.4 keV."""
    ds = data_set(["E-LVL", "E-LVL", "ANG", "DATA"], ["KEV", "KEV", "ADEG", "MB/SR"],
                  [[0.0, 12.4, 30, 1.0]], A=45, Z=21)
    exc = inelastic.excitation(ds)
    assert exc["kind"] == "levels" and exc["levels_MeV"] == pytest.approx([0.0, 0.0124])
    assert retrieve.summed_excitation_bound(ds) == pytest.approx(0.0124)


def test_level_numbers_map_to_energies_through_the_level_table():
    """93Nb LVL-NUMB 0 and 1: the ground state and the 30.8 keV level."""
    ds = data_set(["LVL-NUMB", "LVL-NUMB", "ANG", "DATA"], ["NO-DIM", "NO-DIM", "ADEG", "MB/SR"], [[0, 1, 30, 1.0]])
    assert retrieve.summed_excitation_bound(ds) == pytest.approx(0.03077)


def test_an_upper_bound_is_category_a():
    ds = data_set(["E-EXC-MAX", "ANG", "DATA"], ["KEV", "ADEG", "MB/SR"], [[30, 30, 1.0]])
    assert inelastic.excitation(ds)["kind"] == "bound"
    assert retrieve.summed_excitation_bound(ds) == pytest.approx(0.030)
    flag = inelastic.flag("12797003", (93, 41), 2.0, "kduq", ds, "(41-NB-93(N,SCT)41-NB-93,PAR,DA,,AV)")
    # EXFOR's 30 keV bound means 93Nb's 30.8 keV level (inelastic.BOUND_TOLERANCE)
    assert flag["category"] == "A" and flag["levels_MeV"] == pytest.approx([0.03077])


# --- the level table -------------------------------------------------------------------------------------------------

def test_level_table():
    assert inelastic.level_energy(41, 93, 1) == pytest.approx(0.03077)
    assert inelastic.level_energy(45, 103, 1) == pytest.approx(0.039753)
    assert inelastic.level_energy(21, 45, 1) == pytest.approx(0.0124)
    share, desc = inelastic.low_lying(51, 0)  # natSb: 121Sb (57 %) has a 37 keV level, 123Sb none below 150 keV
    assert share == pytest.approx(57.21) and desc[0].startswith("121Sb 37.1 keV")
    assert inelastic.low_lying(82, 208)[0] == 0.0


# --- the D rule ------------------------------------------------------------------------------------------------------

EL = data_set(["EN", "ANG", "DATA", "DATA-ERR"], ["MEV", "ADEG", "MB/SR", "MB/SR"], [[8.0, 30, 1.0, 0.1]],
              products=("EL",))


def test_d_rule():
    code = "(41-NB-93(N,EL)41-NB-93,,DA)"
    flag = inelastic.flag("99999002", (93, 41), 8.0, "kduq", EL, code)
    assert flag["category"] == "D" and flag["levels_MeV"] == pytest.approx([0.03077])
    assert "RIPL-3" in flag["evidence"][1]["source"]
    assert inelastic.flag("99999002", (93, 41), 25.0, "kduq", EL, code) is None  # above D_MAX_ENERGY_MEV
    assert inelastic.flag("99999002", (93, 41), 8.0, "elm", EL, code) is None  # not a tabulated corpus
    assert inelastic.flag("99999002", (93, 41), 8.0, "kduq", EL, "(41-NB-93(P,EL)41-NB-93,,DA)") is None
    assert inelastic.flag("99999002", (208, 82), 8.0, "kduq", EL, "(82-PB-208(N,EL)82-PB-208,,DA)") is None


def test_drop_rule_only_in_kduq_evaluated():
    flag = inelastic.flag("99999002", (93, 41), 8.0, "kduq", EL, "(41-NB-93(N,EL)41-NB-93,,DA)")
    assert inelastic.drop_rule(flag, "kduq") is None
    register, key, reason = inelastic.drop_rule(flag, "kduq_evaluated")
    assert register == inelastic.DROP_REGISTER and key == "D" and reason.startswith("possible inelastic")
    assert inelastic.drop_rule(None, "kduq_evaluated") is None


# --- evidence --------------------------------------------------------------------------------------------------------

@pytest.mark.skipif(not have_exfor(), reason="no EXFOR database")
def test_every_exfor_quote_is_in_the_exfor_text():
    tables = [(s, quotes) for s, (_, _, quotes) in inelastic.CATEGORY_C.items()]
    tables += list(inelastic.EVIDENCE_AB.items()) + list(inelastic.INELASTIC_SUBTRACTED.items())
    for subentry, quotes in tables:
        for source, quote in quotes:
            inelastic.check_quote(subentry, source, quote)  # raises if not found


@pytest.mark.skipif(not have_exfor(), reason="no EXFOR database")
def test_check_quote_rejects_a_misquote():
    with pytest.raises(ValueError):
        inelastic.check_quote("22409002", "EXFOR 001 ANALYSIS", "The elastic cross sections are pure.")


# --- the records -----------------------------------------------------------------------------------------------------

def records(corpus: str, sector: str = "neutron_elastic"):
    for path in sorted((spec.DATA_DIR / corpus / sector).glob("*.json")):
        yield from json.loads(path.read_text())


def key(rec):
    return rec["EXFORAccessionNumber"], rec["energy"]


def test_flagged_kduq_records_carry_the_note_and_evidence():
    flagged = [r for r in records("kduq") if "inelastic_contamination" in r]
    assert {r["inelastic_contamination"]["category"] for r in flagged} == {"A", "B", "C", "D"}
    for r in flagged:
        f = r["inelastic_contamination"]
        assert f["evidence"] and all(e["source"] and e["quote"] for e in f["evidence"])
        assert any(n.startswith("possible inelastic contamination") for n in r["notes"])
        if f["category"] in ("A", "B"):
            assert r["summed_excitation_max_MeV"] > 0


def test_kduq_evaluated_leaves_flagged_records_out():
    flagged = {key(r) for r in records("kduq") if "inelastic_contamination" in r}
    for corpus in ("kduq_evaluated", "kduq_evaluated_direct"):
        held = list(records(corpus))
        assert not [r for r in held if "inelastic_contamination" in r], corpus
        assert not flagged & {key(r) for r in held}, corpus
    excluded = json.loads((spec.DATA_DIR / "kduq_evaluated" / "excluded.json").read_text())
    steps = [e["chain"][-1] for sector in excluded["sectors"].values() for e in sector["excluded"]]
    dropped = [s for s in steps if s.get("op") == "exclude" and s.get("register") == inelastic.DROP_REGISTER]
    assert dropped and {s["key"] for s in dropped} <= {"A", "B", "C", "D"}


def test_natcd_takes_the_elastic_subentry():
    cd = [r for r in records("kduq") if r["EXFORAccessionNumber"].startswith("13585")]
    assert cd and all(r["EXFORAccessionNumber"].startswith("13585003") for r in cd)
    assert all(any("13585002" in n and "13585003" in n for n in r["notes"]) for r in cd if r["energy"] != 7.5)
    (pseudo,) = [r for r in cd if r["energy"] == 7.5]
    assert pseudo["inelastic_contamination"]["category"] == "C"
