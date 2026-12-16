"""Possible inelastic contamination of elastic angular data: the flag, its evidence, and the evaluated drops.

An optical potential describes elastic scattering on the target's ground state. A measurement that could not separate
the ground state from low-lying excited states sums inelastic scattering into its "elastic" data. Four kinds are
flagged, each record with an ``inelastic_contamination`` field and a note (Kyle 12-16):

- **A**: EXFOR codes the data as scattering (``SCT``, "Total scattering (elastic + inelastic)") with an upper bound
  on the residual's excitation (``E-LVL-MAX``, ``E-EXC-MAX``, ...): the ground state plus every level below it.
- **B**: ``SCT`` with several level columns (``LVL-NUMB`` 0 and 1; ``E-LVL`` 0, 39.8, 93 keV): the ground state
  summed with the levels listed. x4i3 keeps the repeated columns; ``retrieve.summed_excitation_bound`` reads them.
- **C**: coded elastic (``EL``), but EXFOR's text (or the corpus supplement) says the data include, or may include,
  inelastic scattering: ``CATEGORY_C``, each quote checked against the EXFOR text when the record is built.
- **D**: coded elastic with no excitation column, at most ``D_MAX_ENERGY_MEV``, on a target whose nuclei mostly
  (``D_MIN_FRACTION``) have a first excited state below ``D_LEVEL_MEV``: fast-neutron time-of-flight experiments do
  not resolve outgoing energies that finely, so scattering to that state is very likely in the data.

The static corpora keep every record (only the flag is added). ``kduq_evaluated`` (and so ``kduq_evaluated_direct``)
leaves the flagged records out (``drop_rule``; Kyle 12-16: drop A-D now, refine later with a TALYS estimate of the
inelastic part). Level energies and abundances: ``spec/levels.csv`` (``scripts/build_level_table.py``,
from the RIPL-3 levels of the TALYS structure database).
"""
from __future__ import annotations

import csv
import re
from functools import lru_cache

from . import spec
from .x4text import TO_MEV

LEVEL_TABLE = spec.SPEC_DIR / "levels.csv"

#: category D: the first-excited-state energy (MeV) below which a fast-neutron scattering experiment is taken not to
#: separate the state from the ground state; the share of the target's nuclei that must have one; the top energy (MeV)
D_LEVEL_MEV = 0.150
D_MIN_FRACTION = 0.5
D_MAX_ENERGY_MEV = 20.0
#: the corpora the D rule and the C table flag (the tabulated corpora and their evaluated copies; ELM-family records
#: carry A and B through elm_curate)
FLAGGED_CORPORA = ("kduq", "chuq", "test", "kduq_evaluated", "chuq_evaluated", "test_evaluated")
#: the corpora that leave flagged records out
DROP_CORPORA = ("kduq_evaluated",)
DROP_REGISTER = "inelastic.DROP_CORPORA"

#: EXFOR's spelling of a level column and of a bound on the excitation
LEVEL_LABELS = ("E-LVL", "E-EXC", "LVL-NUMB")
BOUND_LABELS = ("E-LVL-MAX", "E-LVL-MX-A", "E-EXC-MAX", "E-EXC-MX-A")

_SUPPLEMENT = "Pruitt et al., PRC 107, 014602 (2023), supplemental material B, KDUQ comment on natCd"

#: category C: subentry -> (energies it applies to, or None for all; levels summed (MeV) where the text names them, or
#: None; [(source, quote)]). A source "EXFOR <keyword>" is the subentry's BIB keyword, "EXFOR 001 <keyword>" the entry's
#: common BIB; its quote must occur in that text (whitespace-normalised), or the build stops. Other sources are quoted
#: as published. Found by reading every BIB sentence on inelastic scattering, resolution, levels or admixtures of the
#: tabulated corpora's elastic subentries up to 20 MeV (12-16), plus the supplement's comment.
CATEGORY_C: dict[str, tuple[tuple[float, ...] | None, tuple[float, ...] | None, tuple[tuple[str, str], ...]]] = {
    "22409002": (None, (0.320,), (
        ("EXFOR 001 ANALYSIS", "The elastic cross sections include the inelastic scattering on the 0.320 MeV level."),
        ("EXFOR REACTION", "Admixture of Inelastic Scattering to the 0.32 MeV Level is No More Than 1%"))),
    "11486011": (None, None, (("EXFOR COMMENT", "Some inelastic contribution probable"),)),
    "11486015": (None, None, (("EXFOR COMMENT", "Some inelastic contribution probable"),)),
    "11490003": (None, None, (("EXFOR COMMENT", "INELASTIC CONTRIBUTION LESS THAN 10PERCENT"),)),
    "11490004": (None, None, (("EXFOR COMMENT", "INELASTIC CONTRIBUTION LESS THAN 10PERCENT EXCEPT POSSIBLY UP TO "
                                                "40PERCENT AT SOME MINIMA"),)),
    "40221029": (None, (0.0576,), (
        ("EXFOR CRITIQUE", "Possible inclusion of inelastic scattering below Ex ~1. MeV. First ex.level 0.0576 MeV"),)),
    "40288002": (None, (0.6,), (
        ("EXFOR ANALYSIS", "Small contribution of inelastically scattered neutron as result of excitation of levels "
                           "with energy ~0.6 MeV could not separated, but it was assumed to be negligible"),)),
    "22121012": (None, (0.803,), (
        ("EXFOR 001 COMMENT", "the experiment could not exclude excitation to low-lying levels due to poor energy "
                              "resolution of 0.8 MeV"),
        ("EXFOR COMMENT", "The first excitation level is at 803 keV, close to the neutron energy resolution."))),
    "22121014": (None, (0.896,), (
        ("EXFOR 001 COMMENT", "the experiment could not exclude excitation to low-lying levels due to poor energy "
                              "resolution of 0.8 MeV"),
        ("EXFOR 001 DETECTOR", "The resolution of the neutron detectors is about 800 keV."))),
    "13585003": ((7.5,), (0.650,), (
        (_SUPPLEMENT, "The data set at 7.5 MeV from NP/A 568 221 (1994) is actually the sum of elastic scattering and "
                      "inelastic scattering to the first excited state (this state is low-lying and could not be "
                      "resolved from the ground state in the scattering experiment). This quantity was described as "
                      "\"pseudo-elastic\""),)),
    "13878002": (None, None, (
        ("EXFOR CORRECTION", "Inelastic scattering from low-lying levels was not clearly resolved."),)),
    "13878004": (None, None, (
        ("EXFOR CORRECTION", "Inelastic scattering from low-lying levels was not clearly resolved."),)),
    "13894002": (None, None, (
        ("EXFOR CORRECTION", "Not corrected for inclusion of low-lying levels of gadolinium isotopes above 900 kev "
                             "incident neutron energy."),)),
    "13894004": (None, None, (
        ("EXFOR CORRECTION", "Not corrected for inclusion of low-lying levels, in particular, the excitation of the "
                             "1st two levels of gadolinium even-even isotopes."),)),
}

#: further EXFOR text behind an A or B record (the same check as for CATEGORY_C)
EVIDENCE_AB: dict[str, tuple[tuple[str, str], ...]] = {
    "13547002": (("EXFOR 001 CORRECTION", "Inelastic scattering to 12.4 keV level not resolved from elastic "
                                          "scattering measurements"),),
    "13547003": (("EXFOR 001 CORRECTION", "Inelastic scattering to 12.4 keV level not resolved from elastic "
                                          "scattering measurements"),),
    "12054005": (("EXFOR 001 CORRECTION", "Not corrected for inelastic scattering."),),
}

#: not contamination, but worth saying: inelastic scattering the authors subtracted with a model or another
#: measurement (subentry -> [(source, quote)]); a note only
INELASTIC_SUBTRACTED: dict[str, tuple[tuple[str, str], ...]] = {
    **{s: (("EXFOR 001 METHOD", "Where inelastic peaks could not Be resolved from elastic peaks theoretical "
                                "calculations of inelastic contribution was subtracted."),)
       for s in ("10867002", "10867003", "10867004", "10867005")},
    "22962002": (("EXFOR 001 ANALYSIS", "The elastic scattering could not be separated from inelastic scattering on "
                                        "low-lying levels of all tungsten isotopes."),
                 ("EXFOR COMMENT", "The inelastic cross sections of these nine levels were taken from the ENDF/B-VI "
                                   "evaluation.")),
    "32673002": (("EXFOR ANALYSIS", "Elastic peak in the measured TOF spectra contains the first inelastic "
                                    "scattering of Fe-56 (Q=-0.847 MeV)."),),
}

#: the supplement tabulates a subentry that is not elastic data: tabulated subentry -> why the elastic subentry of the
#: same entry is used instead (the substitution note)
NOT_ELASTIC_TABULATED: dict[str, str] = {
    "13585002": ("the supplement tabulates 13585002 for this energy; EXFOR codes 13585002 as "
                 "((48-CD-0(N,EL)48-CD-0,,DA)+(48-CD-0(N,INL)48-CD-0,PAR,DA)) with E-LVL 0.650 MeV, elastic and "
                 "inelastic scattering to the first excited state summed, so the elastic-only 13585003 (STATUS "
                 "DEP,13585002) is used: taken from 13585003 in the same entry at the same scattering energy"),
}


#: the reason of a tabulated row left out because its subentry is summed, not elastic, and no elastic subentry of the
#: entry has data at its energy (``report.categorize``: ``summed-not-elastic``)
NOT_ELASTIC_PREFIX = "summed, not elastic"


def not_elastic_reason(subentry: str) -> str | None:
    """The unresolved-row reason of a tabulated subentry in ``NOT_ELASTIC_TABULATED``, else None."""
    if subentry[:8] not in NOT_ELASTIC_TABULATED:
        return None
    return (f"{NOT_ELASTIC_PREFIX}: EXFOR codes {subentry[:8]} as elastic plus inelastic scattering summed, and no "
            f"elastic-only subentry of entry {subentry[:5]} has data at this energy")


# ---------------------------------------------------------------------------------------------------------------------
# levels and abundances
# ---------------------------------------------------------------------------------------------------------------------

@lru_cache(maxsize=1)
def _table() -> dict[tuple[int, int], dict]:
    out: dict[tuple[int, int], dict] = {}
    with open(LEVEL_TABLE) as f:
        for row in csv.DictReader(f):
            key = (int(row["Z"]), int(row["A"]))
            iso = out.setdefault(key, {"symbol": row["symbol"], "abundance": float(row["abundance_pct"]),
                                       "levels": []})
            iso["levels"].append((int(row["level"]), float(row["E_MeV"]), float(row["J"]), int(row["parity"])))
    return out


def isotopes(Z: int, A: int) -> list[tuple[int, float]]:
    """(A, share %) of the nuclei of a target: the stable isotopes for a natural one (A = 0), else A alone."""
    if A:
        return [(A, 100.0)]
    return sorted(((a, iso["abundance"]) for (z, a), iso in _table().items() if z == Z), key=lambda t: -t[1])


def levels(Z: int, A: int) -> list[tuple[int, float, float, int]]:
    """(number, E MeV, J, parity) of the lowest levels of one isotope (empty if unknown)."""
    return list(_table().get((Z, A), {}).get("levels", []))


def level_energy(Z: int, A: int, number: int) -> float | None:
    """The energy (MeV) of level ``number`` of the target; for a natural target, of its most abundant isotope."""
    a = A or (isotopes(Z, 0)[0][0] if isotopes(Z, 0) else 0)
    for n, E, _, _ in levels(Z, a):
        if n == number:
            return E
    return None


def _jp(J: float, parity: int) -> str:
    j = f"{int(J)}" if J == int(J) else f"{int(2 * J)}/2"
    return j + ("+" if parity > 0 else "-")


def low_lying(Z: int, A: int, below: float = D_LEVEL_MEV) -> tuple[float, list[str]]:
    """(share % of the target's nuclei with a first excited state below ``below`` MeV, a description of each)."""
    share, desc = 0.0, []
    for a, pct in isotopes(Z, A):
        exc = [lv for lv in levels(Z, a) if lv[0] > 0]
        if exc and exc[0][1] < below:
            share += pct
            sym = _table()[(Z, a)]["symbol"]
            desc.append(f"{a}{sym} {exc[0][1] * 1e3:.1f} keV {_jp(exc[0][2], exc[0][3])}"
                        + (f" ({pct:g} % of the sample)" if not A else ""))
    return share, desc


#: EXFOR rounds a bound to the level it means (E-EXC-MAX 93 keV for the 93.04 keV level of 103Rh, 30 keV for the
#: 30.8 keV level of 93Nb): a level within this fraction above a bound is counted below it
BOUND_TOLERANCE = 0.05


def excited_below(Z: int, A: int, top: float) -> list[float]:
    """The excited-level energies (MeV) of the target's isotopes (>= 1 % of a natural sample) up to ``top`` MeV
    (``BOUND_TOLERANCE`` above it; the level table holds every level up to 1 MeV)."""
    out = set()
    for a, pct in isotopes(Z, A):
        if pct < 1.0:
            continue
        out.update(round(E, 6) for n, E, _, _ in levels(Z, a) if 0 < n and E <= top * (1 + BOUND_TOLERANCE))
    return sorted(out)


# ---------------------------------------------------------------------------------------------------------------------
# the excitation columns of a data set (A and B)
# ---------------------------------------------------------------------------------------------------------------------

def target_of(data_set) -> tuple[int, int] | None:
    try:
        targ = data_set.reaction[0].targ
        A, Z = targ.getA(), targ.getZ()
    except Exception:  # noqa: BLE001 - a reaction combination has no single target
        return None
    return (0 if A in (0, -3000) else A, Z)


def excitation(data_set) -> dict | None:
    """What a data set says about the excitation it covers, when it sums levels; else None.

    ``{"kind": "bound", "bound_MeV", "columns"}`` (category A): an upper bound column; the data are the ground state and
    every level below it. ``{"kind": "levels", "levels_MeV", "bound_MeV", "columns"}`` (category B): two or more level
    columns of one kind (EXFOR repeats ``E-LVL`` or ``LVL-NUMB`` in COMMON, one value each), the levels summed. A single
    level column is one level per row, which exfor_tools' excitation filter selects on, and is not a sum.
    """
    labels, units = list(data_set.labels), list(data_set.units)
    rows = [r for r in data_set.data]

    def values(i):
        return sorted({r[i] for r in rows if r[i] is not None})

    bounds, cols = [], []
    for i, label in enumerate(labels):
        if label in BOUND_LABELS:
            scale = TO_MEV.get(str(units[i]).upper())
            v = values(i)
            if scale is not None and v:
                bounds.append(max(v) * scale)
                cols.append(f"{label} {max(v):g} {units[i]}")
    if bounds:
        return {"kind": "bound", "bound_MeV": max(bounds), "columns": cols}

    for kind in LEVEL_LABELS:
        idx = [i for i, label in enumerate(labels) if label == kind]
        if len(idx) < 2:
            continue
        if kind == "LVL-NUMB":
            target = target_of(data_set)
            nums = sorted({int(v) for i in idx for v in values(i)})
            energies = [level_energy(target[1], target[0], n) if target else None for n in nums]
            if any(e is None for e in energies):
                raise ValueError(f"LVL-NUMB {nums}: no level energy for target {target} in {LEVEL_TABLE.name}")
            cols = [f"LVL-NUMB {n}" for n in nums]
        else:
            scale = TO_MEV.get(str(units[idx[0]]).upper())
            if scale is None:
                continue
            energies = sorted({v * scale for i in idx for v in values(i)})
            cols = [f"{kind} {v / scale:g} {units[idx[0]]}" for v in energies]
        energies = sorted(set(round(e, 9) for e in energies))
        if len(energies) > 1 or energies[0] > 0:
            return {"kind": "levels", "levels_MeV": energies, "bound_MeV": max(energies), "columns": cols}
    return None


# ---------------------------------------------------------------------------------------------------------------------
# evidence: quotes checked against the EXFOR text
# ---------------------------------------------------------------------------------------------------------------------

def _norm(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip().lower()


def check_quote(subentry: str, source: str, quote: str) -> dict:
    """``{"source", "quote"}`` with the source spelled out; raises if an EXFOR quote is not in the EXFOR text."""
    m = re.match(r"EXFOR (001 )?([A-Z-]+)$", source)
    if not m:
        return {"source": source, "quote": quote}
    from . import x4text

    entry = subentry[:5]
    sub = entry + "001" if m.group(1) else subentry[:8]
    fields = x4text.bib_fields(x4text.subentries(entry).get(sub, ()))
    text = " ".join(v for k, v in fields.items() if k.split()[0] == m.group(2))
    if _norm(quote) not in _norm(text):
        raise ValueError(f"{subentry}: quote not in EXFOR {sub} {m.group(2)}: {quote!r}")
    return {"source": f"EXFOR {sub} {m.group(2)}", "quote": quote}


def reaction_text(subentry: str) -> str:
    """The REACTION field of a subentry, as EXFOR writes it (codes and free text)."""
    from . import x4text

    fields = x4text.bib_fields(x4text.subentries(subentry[:5]).get(subentry[:8], ()))
    return " ".join(v for k, v in fields.items() if k.split()[0] == "REACTION")


# ---------------------------------------------------------------------------------------------------------------------
# the flag
# ---------------------------------------------------------------------------------------------------------------------

def _keV(values) -> str:
    return ", ".join(f"{v * 1e3:g}" for v in values) + " keV"


def flag(subentry: str, target: tuple[int, int], energy: float, corpus: str, data_set=None,
         reaction_code: str | None = None) -> dict | None:
    """The ``inelastic_contamination`` field of a record, or None.

    ``target`` is (A, Z), A = 0 for a natural target; ``data_set`` the x4i3 data set the record was read from (for the
    excitation columns and the reaction code); ``reaction_code`` its REACTION text, if known. Categories in order
    A/B (the data set's columns), C (``CATEGORY_C``), D (the level rule)."""
    sub = subentry[:8]
    A, Z = target
    exc = excitation(data_set) if data_set is not None else None
    code = reaction_code if reaction_code is not None else reaction_text(sub)
    if exc is not None:
        evidence = [{"source": f"EXFOR {sub} REACTION", "quote": code.split(")  ")[0].strip()},
                    {"source": f"EXFOR {sub} COMMON/DATA", "quote": "; ".join(exc["columns"])}]
        evidence += [check_quote(sub, s, q) for s, q in EVIDENCE_AB.get(sub, ())]
        if exc["kind"] == "bound":
            lv = excited_below(Z, A, exc["bound_MeV"])
            return {"category": "A", "levels_MeV": lv, "evidence": evidence,
                    "basis": ("EXFOR codes the data as scattering (SCT: elastic + inelastic) summed over every level "
                              f"up to {exc['bound_MeV'] * 1e3:g} keV; the ground state was not separated from "
                              + (f"the levels below it ({_keV(lv)})" if lv
                                 else "any state below it (RIPL-3 tabulates none)"))}
        listed = [e for e in exc["levels_MeV"] if e > 0]
        return {"category": "B", "levels_MeV": listed, "evidence": evidence,
                "basis": ("EXFOR codes the data as scattering (SCT: elastic + inelastic) summed over the levels it "
                          f"lists: the ground state and {_keV(listed)}")}
    if sub in CATEGORY_C:
        energies, lv, quotes = CATEGORY_C[sub]
        if energies is None or any(abs(energy - e) < 1e-6 for e in energies):
            return {"category": "C", "levels_MeV": list(lv) if lv else None,
                    "evidence": [check_quote(sub, s, q) for s, q in quotes],
                    "basis": "coded as elastic scattering, but the text quoted says the data include, or may "
                             "include, inelastic scattering"}
    if sub in INELASTIC_SUBTRACTED:
        return None
    if corpus in FLAGGED_CORPORA and energy <= D_MAX_ENERGY_MEV and data_set is not None and _plain_elastic(code) \
            and not any(label in LEVEL_LABELS + BOUND_LABELS for label in data_set.labels):
        share, desc = low_lying(Z, A)
        if share >= 100 * D_MIN_FRACTION:
            first = [lv for a, _ in isotopes(Z, A) for lv in levels(Z, a) if lv[0] == 1 and lv[1] < D_LEVEL_MEV]
            return {"category": "D", "levels_MeV": sorted({round(lv[1], 6) for lv in first}),
                    "evidence": [{"source": f"EXFOR {sub} REACTION", "quote": code.split(")  ")[0].strip()},
                                 {"source": "RIPL-3 levels (TALYS structure database; spec/levels.csv)",
                                  "quote": "; ".join(desc)}],
                    "basis": (f"coded as elastic scattering with no excitation column, at {energy:g} MeV, on a target "
                              f"{share:.0f} % of whose nuclei have a first excited state below "
                              f"{D_LEVEL_MEV * 1e3:g} keV; fast-neutron time-of-flight measurements resolve outgoing "
                              "energies to about 100 keV or worse at these energies, so scattering to that state is "
                              "very likely in the data")}
    return None


def _plain_elastic(code: str) -> bool:
    """The REACTION codes a single neutron elastic reaction (N,EL), not a sum or scattering (SCT). Proton data are
    not flagged by the D rule: magnetic spectrometers resolve outgoing energies to tens of keV or better."""
    return bool(re.search(r"\(N,EL\)", code)) and "SCT" not in code and ")+(" not in code.replace(" ", "")


def note(field: dict) -> str:
    """The record note of a flag: the category, its basis and the evidence, quoted."""
    quotes = "; ".join(f"{e['source']}: '{e['quote']}'" for e in field["evidence"])
    return (f"possible inelastic contamination (category {field['category']}, docs/METHODS.md#inelastic-"
            f"contamination): {field['basis']}. Evidence: {quotes}")


def subtracted_note(subentry: str) -> str | None:
    """The note of a record whose inelastic part the authors subtracted (``INELASTIC_SUBTRACTED``), or None."""
    quotes = INELASTIC_SUBTRACTED.get(subentry[:8])
    if not quotes:
        return None
    ev = "; ".join(f"{e['source']}: '{e['quote']}'" for e in (check_quote(subentry, s, q) for s, q in quotes))
    return ("inelastic scattering the experiment could not resolve was subtracted by the authors (with a model or "
            f"other data), so the elastic values depend on that subtraction: {ev}")


def drop_rule(field: dict | None, corpus: str) -> tuple[str, str, str] | None:
    """(register, key, reason) that leaves a flagged record out of ``corpus``, or None."""
    if field is None or corpus not in DROP_CORPORA:
        return None
    return (DROP_REGISTER, field["category"],
            f"possible inelastic contamination, category {field['category']}: {field['basis']} (left out of the "
            "evaluated corpus; the static corpus keeps it, flagged)")
