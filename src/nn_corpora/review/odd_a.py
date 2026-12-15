"""Odd-A composition of the natural and composite targets, for the per-system review (never written into records).

ELM models a target as a spin-zero nucleus. A natural or composite sample also holds odd-A isotopes (target spin > 0).
For every record measured on such a sample this module computes the odd-A atom fraction of the calibration's weights
(``composition.weights`` with ``decisions.CALIBRATION_MIN_FRACTION`` and the remainder filled in natural proportions),
and tabulates it per (corpus, system, projectile, sector): the odd-A isotopes, the records and points in use, the
energy range, and how sensitive the sector's observable is to the target spin.

    python scripts/odd_a_review.py [--data DIR] OUT.md
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from .. import composition as C
from .. import decisions as D
from . import common as R

#: rows at or above this odd-A atom fraction are marked "look at"
LOOK_AT = 0.05

#: corpora in ELM's domain (the evaluated and ``*_direct`` copies carry their parent's composition)
CORPORA = ("elm", "elm_light", "elm_test")

#: how much the sector's observable depends on the target spin
SENSITIVITY = {
    "elastic_diff_xs": "dσ/dΩ: the shape-elastic part depends little on target spin (spin-spin terms are small); the "
                       "compound-elastic part, large at low energy, follows the spin statistics and level density of "
                       "the compound nucleus, so odd-A isotopes matter most at low energy",
    "elastic_ay": "A_y: set by the spin-orbit potential; a target spin adds spin-spin terms, and at low energy compound "
                  "elastic (which carries no A_y) dilutes A_y by an amount that differs for an odd-A isotope",
    "neutron_total": "σ_tot: spin enters through the resonance region and spin statistics at low energy (the "
                     "s- and p-wave strength functions come from there); weak in the energy-averaged region above a "
                     "few MeV",
    "proton_reaction": "σ_R: weakly sensitive to target spin well above the Coulomb barrier; near threshold the open "
                       "compound channels of an odd-A isotope differ",
    "proton_reaction_inverse": "σ_R (inverse kinematics): as proton_reaction",
    "charge_exchange": "(p,n) to the IAS: an odd-A target adds spin-flip (Gamow-Teller) parts absent for a 0+ target; "
                       "sensitive",
}


def odd_a_weights(rec: dict) -> dict[int, float] | None:
    """{A: weight} of the odd-A isotopes of a record measured on a natural or composite sample, after the calibration
    cut; None for a record on a single isotope or of unknown composition."""
    comp = rec.get("composition")
    if comp is not None:
        if comp.get("kind") == "unknown":
            return None
        try:
            w = C.weights(rec, min_fraction=D.CALIBRATION_MIN_FRACTION, remainder="natural")
        except C.CompositionUnknown:
            return None
        iso = w.isotopes
    elif rec.get("natural_target") or rec.get("target", "").endswith("-0"):
        Z = R.stem_AZ(rec["target"].replace("-", "_"))[1]
        nat = {"composition": {"kind": "natural", "isotopes": C.natural_abundances(Z)},
               "EXFORAccessionNumber": rec.get("EXFORAccessionNumber")}
        iso = C.weights(nat, min_fraction=D.CALIBRATION_MIN_FRACTION).isotopes
    else:
        return None
    if len(iso) == 1 and (comp or {}).get("kind") == "isotopic":
        return None                       # one isotope
    if len(iso) == 1 and iso[0][0] % 2 == 0:
        return None                       # an even-A element that is one isotope (after the cut)
    return {a: f for a, _, f in iso if a % 2}


@dataclass
class Row:
    corpus: str
    stem: str
    projectile: str
    sector: str
    #: A -> the largest weight among the records
    odd: dict = field(default_factory=dict)
    total: float = 0.0
    totals: set = field(default_factory=set)
    records: int = 0
    in_use: int = 0
    points: int = 0
    emin: float | None = None
    emax: float | None = None

    def add(self, rec: dict, odd: dict[int, float]):
        self.records += 1
        for a, f in odd.items():
            self.odd[a] = max(self.odd.get(a, 0.0), f)
        tot = sum(odd.values())
        self.total = max(self.total, tot)
        self.totals.add(round(tot, 4))
        if R.status(rec) != "use":
            return
        self.in_use += 1
        x = [v for v in rec["data"]["x"] if v is not None]
        self.points += len(x)
        E = R.energy_of(rec)
        lo, hi = (E, E) if E is not None else ((min(x), max(x)) if x else (None, None))
        if lo is not None:
            self.emin = lo if self.emin is None else min(self.emin, lo)
            self.emax = hi if self.emax is None else max(self.emax, hi)


def rows(data: Path = R.DATA, corpora=CORPORA) -> list[Row]:
    """One row per (corpus, system, projectile, sector) with a record on a natural or composite sample, by odd-A
    fraction (largest first)."""
    out: dict[tuple, Row] = {}
    for corpus in corpora:
        for stem, paths in R.corpus_files(corpus, data).items():
            for p in paths:
                sector = p.parent.name
                if sector.endswith("_direct"):
                    continue
                for rec in R.load(p):
                    odd = odd_a_weights(rec)
                    if odd is None:
                        continue
                    proj = "p" if str(rec.get("projectile", "")).startswith("p") else "n"
                    key = (corpus, stem, proj, sector)
                    out.setdefault(key, Row(*key)).add(rec, odd)
    return sorted(out.values(), key=lambda r: (-r.total, r.corpus, R.stem_order(r.stem), r.projectile, r.sector))


def _fmt_odd(r: Row) -> str:
    return ", ".join(f"{a}{r.stem.split('_')[0]} {f:.2%}"
                     for a, f in sorted(r.odd.items(), key=lambda t: -t[1])) or "none"


def table(rs: list[Row]) -> list[str]:
    lines = ["| mark | corpus | system | proj | sector | odd-A isotopes (weight) | odd-A total | records in use / all | "
             "points in use | E range in use (MeV) |", "|---|---|---|---|---|---|---:|---:|---:|---|"]
    for r in rs:
        tot = f"{r.total:.2%}" + (f" (records: {min(r.totals):.2%}-{max(r.totals):.2%})" if len(r.totals) > 1 else "")
        rng = f"{r.emin:.3g}-{r.emax:.3g}" if r.emin is not None else "-"
        lines.append(f"| {'look at' if r.total >= LOOK_AT else ''} | {r.corpus} | {R.stem_plain(r.stem)} | "
                     f"{r.projectile} | {r.sector} | {_fmt_odd(r)} | {tot} | {r.in_use} / {r.records} | {r.points} | "
                     f"{rng} |")
    return lines


def markdown(rs: list[Row], data_label: str) -> str:
    look = [r for r in rs if r.total >= LOOK_AT]
    secs = sorted({r.sector for r in rs})
    return "\n".join([
        "# Odd-A composition of the natural and composite targets (review list)", "",
        f"Data: {data_label}. For Kyle's per-system review; nothing here is written into the records.", "",
        "ELM models each target as a spin-zero nucleus. A natural or composite sample also holds odd-A isotopes "
        "(target spin > 0). For every record measured on such a sample, the odd-A atom fraction is computed from the "
        f"calibration's weights: isotopes below {D.CALIBRATION_MIN_FRACTION:.0%} atom fraction left out, the rest "
        "scaled to 1, a partial listing filled in natural proportions. Records measured on one isotope are not "
        "listed; an odd-A element that is one isotope in nature (27Al, 59Co, ...) is listed with weight 1.", "",
        f"One row per (corpus, system, projectile, sector), sorted by odd-A fraction; rows at {LOOK_AT:.0%} or more "
        f"are marked 'look at' ({len(look)} of {len(rs)}). Corpora: {', '.join(CORPORA)}; the `*_direct` and "
        "evaluated copies carry their parent's composition and are not listed. Isotope weights are the largest "
        "among the row's records; where records differ (enriched samples), the odd-A total gives the range.", "",
        "## Sensitivity to target spin, by sector", "",
        *[f"- **{s}**: {SENSITIVITY.get(s, 'not assessed')}" for s in secs], "",
        "## Rows", "", *table(rs), ""])


def system_rows(corpus: str, stem: str, data: Path = R.DATA) -> list[Row]:
    return [r for r in rows(data, (corpus,)) if r.stem == stem]
