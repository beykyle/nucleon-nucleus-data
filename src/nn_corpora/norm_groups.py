"""Shared normalisation of the angular records (elastic dσ/dΩ and σ/σ_R, A_y, the (p,n) to the IAS) of the ELM
corpora: ``norm_group`` and ``normalization_components``, the fields the σ_tot and σ_R records carry.

The rule (docs/METHODS.md, Normalisation groups):

1. Subentry level, always: every record of one subentry (at any energy) is in one group with that subentry's
   normalisation (``data.systematic_normalization_error``: reported, or the default 5 %). A subentry with both a
   cross section and A_y (pointers) is one unit per observable kind.
2. Entry level, by default: the units of one EXFOR entry share a group when they have the same target (the record's
   target as written: a natural sample by its element row), the same reference (the subentry's REFERENCE, else the
   entry's 001 REFERENCE) and the same observable kind (cross sections, dσ/dΩ, σ/σ_R and (p,n), together; A_y
   apart). Otherwise each unit is its own group.
3. Group amplitude: the shared component has the smallest normalisation of the group's members; a member whose own is
   larger has a remainder component (its own group) so the two in quadrature give its own value.
4. ``decisions.ANGULAR_NORM_GROUP`` (subentry -> (group, reason)) overrides the default either way.

``apply`` runs over a corpus's written angular sectors after the build; ``scripts/talys_compound.py apply``, which runs
after it, copies each parent record (fields included) into its ``*_direct`` copy.
"""
from __future__ import annotations

import json
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from . import decisions as D
from .serialize import record_files

#: the angular sectors (their ``_direct`` copies follow them)
SECTORS = ("elastic_diff_xs", "elastic_ay", "charge_exchange")
CORPORA = ("elm", "elm_light", "elm_test")
KIND_TEXT = {"xs": "cross sections", "ay": "analysing powers"}


def kind(sector: str) -> str:
    """The observable kind of a sector: ``ay`` (A_y) or ``xs`` (dσ/dΩ, σ/σ_R, (p,n))."""
    return "ay" if sector.removesuffix("_direct") == "elastic_ay" else "xs"


def reference(entry: str, subentry: str) -> str:
    """The subentry's REFERENCE, else the entry's 001 REFERENCE (whitespace collapsed); "" if neither."""
    from . import x4text

    subs = x4text.subentries(entry)
    for key in (subentry, f"{entry}001"):
        ref = x4text.bib_fields(subs.get(key, ())).get("REFERENCE", "")
        if ref:
            return re.sub(r"\s+", " ", ref).strip()
    return ""


@dataclass(frozen=True)
class Unit:
    """The records of one subentry and observable kind."""
    subentry: str
    kind: str
    norm: float
    reference: str = ""
    #: the target(s) of its records as written ("Pb-208"; several joined by "+")
    target: str = ""

    @property
    def entry(self) -> str:
        return self.subentry[:5]


def unit_names(units) -> dict[tuple, str]:
    """(subentry, kind) -> the name of its own group: the subentry, or ``subentry/kind`` where the subentry has both
    kinds."""
    kinds = defaultdict(set)
    for u in units:
        kinds[u.subentry].add(u.kind)
    return {(u.subentry, u.kind): u.subentry if len(kinds[u.subentry]) == 1 else f"{u.subentry}/{u.kind}"
            for u in units}


def assign(units, overrides: dict | None = None) -> dict[tuple, tuple[str, list[dict]]]:
    """(subentry, kind) -> (norm_group, normalization_components) of every unit."""
    overrides = D.ANGULAR_NORM_GROUP if overrides is None else overrides
    own = unit_names(units)
    by_key: dict[tuple, list[Unit]] = defaultdict(list)
    forced: dict[tuple, str] = {}
    for u in units:
        if u.subentry in overrides:
            g = overrides[u.subentry][0]
            by_key[("override", g)].append(u)
            forced[("override", g)] = g
        else:
            by_key[(u.entry, u.kind, u.target, u.reference)].append(u)
    # entry-level names: entry/kind/target, and the first member where references split one kind and target
    per_kind = defaultdict(int)
    for key, members in by_key.items():
        if key[0] != "override" and len(members) > 1:
            per_kind[key[:3]] += 1
    out = {}
    for key, members in by_key.items():
        if key in forced:
            name, why = forced[key], overrides[members[0].subentry][1]
        elif len(members) == 1:
            name, why = own[(members[0].subentry, members[0].kind)], ""
        else:
            first = min(m.subentry for m in members)
            name = group_name(key[0], key[1], key[2]) + (f"/{first}" if per_kind[key[:3]] > 1 else "")
            why = ""
        if len(members) == 1:
            u = members[0]
            out[(u.subentry, u.kind)] = (name, [_component(name, u.norm, why or "the subentry's normalisation")])
            continue
        common = min(m.norm for m in members)
        shared = why or (f"shared by the {len(members)} subentries of entry {members[0].entry} with one target and "
                         f"one reference ({KIND_TEXT[members[0].kind]}): the smallest of their normalisations")
        for u in members:
            comps = [_component(name, common, shared)]
            rest = math.sqrt(max(u.norm ** 2 - common ** 2, 0.0))
            if rest > 1e-9:
                comps.append(_component(own[(u.subentry, u.kind)], rest, "the subentry's own normalisation above the "
                                        "shared part (in quadrature with it)"))
            out[(u.subentry, u.kind)] = (name, comps)
    return out


def group_name(entry: str, kind_: str, target: str) -> str:
    """The name of a shared group: ``entry/kind/target``."""
    return f"{entry}/{kind_}/{target}"


def _component(group: str, fraction: float, reason: str) -> dict:
    return {"group": group, "fraction": float(fraction), "reason": reason, "kind": "scale"}


def _norm(rec: dict) -> float:
    return float(rec["data"].get("systematic_normalization_error") or 0.0)


def _files(data: Path, corpus: str) -> list[tuple[str, Path]]:
    """The parent angular sectors' files (the ``*_direct`` copies are written from them afterwards)."""
    return [(sec, p) for sec in SECTORS for p in record_files((Path(data) / corpus / sec).glob("*.json"))]


def units_of(data: Path, corpus: str, ref=reference) -> list[Unit]:
    """The units of a corpus's written angular records (parent sectors; a unit's norm is its records' largest)."""
    norms: dict[tuple, float] = {}
    targets: dict[tuple, set] = defaultdict(set)
    for sector, path in _files(data, corpus):
        for r in json.loads(path.read_text()):
            k = (r["EXFORAccessionNumber"], kind(sector))
            norms[k] = max(norms.get(k, 0.0), round(_norm(r), 9))
            targets[k].add(str(r.get("target", "")))
    return [Unit(s, k, n, ref(s[:5], s), "+".join(sorted(targets[(s, k)]))) for (s, k), n in sorted(norms.items())]


def apply(data: Path, corpus: str, ref=reference, overrides: dict | None = None) -> dict:
    """Write ``norm_group`` and ``normalization_components`` on every angular record of a corpus's parent sectors;
    counts of groups and records."""
    from .serialize import dumps_records

    units = units_of(data, corpus, ref)
    groups = assign(units, overrides)
    counts = defaultdict(int)
    for sector, path in _files(data, corpus):
        recs = json.loads(path.read_text())
        for r in recs:
            name, comps = groups[(r["EXFORAccessionNumber"], kind(sector))]
            r["norm_group"] = name
            r["normalization_components"] = [dict(c) for c in comps]
            counts[f"records {sector}"] += 1
        path.write_text(dumps_records(recs, sector))
    members = defaultdict(set)
    for (s, k), (name, _) in groups.items():
        members[name].add((s, k))
    counts["groups at subentry level"] = sum(1 for m in members.values() if len(m) == 1)
    counts["groups at entry level"] = sum(1 for m in members.values() if len(m) > 1)
    counts["units in entry-level groups"] = sum(len(m) for m in members.values() if len(m) > 1)
    return dict(counts)
