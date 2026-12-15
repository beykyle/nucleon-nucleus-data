#!/usr/bin/env python3
"""The review list of the angular normalisation groups (nn_corpora.norm_groups): every EXFOR entry with more than one
angular subentry in use, per corpus: its subentries, what differs between them (reference, year, institute, facility,
target, energies, observable), and the default grouping with its amplitudes. Entries whose subentries differ in
reference come first. A review list, never data. Reads the EXFOR BIB (X43I_DATAPATH).

    python scripts/norm_groups_review.py [--data DIR] [--label TEXT] OUT.md
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora import norm_groups as NG  # noqa: E402
from nn_corpora import spec, x4text  # noqa: E402
from nn_corpora.integral_curate import _year  # noqa: E402

FIELDS = ("reference", "year", "institute", "facility", "target", "energies", "observable")


def bib(entry: str, subentry: str) -> dict:
    """The subentry's REFERENCE, INSTITUTE and FACILITY, each else the entry's 001; the year of the reference."""
    subs = x4text.subentries(entry)
    own, common = (x4text.bib_fields(subs.get(k, ())) for k in (subentry, f"{entry}001"))
    out = {k.lower(): " ".join((own.get(k) or common.get(k) or "").split()) for k in ("REFERENCE", "INSTITUTE",
                                                                                     "FACILITY")}
    out["year"] = _year(out["reference"], own.get("EXP-YEAR") or common.get("EXP-YEAR", ""))
    return out


def subentries_in_use(data: Path, corpus: str) -> dict:
    """(subentry, kind) -> {targets, energies, observables, records, in use} of the corpus's angular records."""
    out = defaultdict(lambda: {"target": set(), "energies": set(), "observable": set(), "records": 0, "in_use": 0})
    for sector in NG.SECTORS:
        for p in sorted((data / corpus / sector).glob("*.json")):
            for r in json.loads(p.read_text()):
                u = out[(r["EXFORAccessionNumber"], NG.kind(sector))]
                u["records"] += 1
                if (r.get("curation") or {}).get("status", "use") != "use":
                    continue
                u["in_use"] += 1
                u["target"].add(r.get("target", ""))
                u["energies"].add(float(r["energy"]) if r.get("energy") is not None else None)
                u["observable"].add(f"{sector}:{r.get('type', '')}:{r.get('projectile', '')}")
    return out


def _energies(es) -> str:
    es = sorted(e for e in es if e is not None)
    return "-" if not es else (f"{es[0]:g}" if len(es) == 1 else f"{es[0]:g}-{es[-1]:g} ({len(es)})")


def entries(data: Path, corpus: str) -> list[dict]:
    use = subentries_in_use(data, corpus)
    units = NG.units_of(data, corpus)
    groups = NG.assign(units)
    by_entry = defaultdict(list)
    for (sub, k), u in use.items():
        if u["in_use"]:
            by_entry[sub[:5]].append((sub, k))
    out = []
    for entry, keys in sorted(by_entry.items()):
        if len({s for s, _ in keys}) < 2:
            continue
        rows = []
        for sub, k in sorted(keys):
            u, b = use[(sub, k)], bib(entry, sub)
            name, comps = groups[(sub, k)]
            rows.append({"subentry": sub, "kind": k, **b, "target": ", ".join(sorted(u["target"])),
                         "energies": _energies(u["energies"]),
                         "observable": ", ".join(sorted(u["observable"])), "in_use": u["in_use"],
                         "records": u["records"], "group": name,
                         "amplitudes": " (+) ".join(f"{c['group']} {100 * c['fraction']:.3g} %" for c in comps)})
        differ = [f for f in FIELDS if len({r[f] for r in rows}) > 1]
        out.append({"corpus": corpus, "entry": entry, "rows": rows, "differ": differ})
    return out


def markdown(es: list[dict], label: str) -> str:
    es = sorted(es, key=lambda e: ("reference" not in e["differ"], e["corpus"], e["entry"]))
    n_ref = sum("reference" in e["differ"] for e in es)
    lines = ["# Angular normalisation groups: review list", "",
             f"Data: {label}. For Kyle's review; the records carry the grouping the rule gives "
             "(docs/METHODS.md, Normalisation groups of angular records), with no review labels.", "",
             f"Every EXFOR entry with more than one angular subentry in use ({len(es)} entries; {n_ref} with "
             "subentries of different references, listed first). Rule: one group per subentry; the subentries of one "
             "entry share a group when they have one target (as written), one reference (the subentry's REFERENCE, "
             "else the entry's 001) and one observable kind (cross sections dσ/dΩ, σ/σ_R and (p,n) together; A_y apart); a shared group's "
             "component is its members' smallest normalisation, and a member above it has its own remainder in "
             "quadrature. Overrides go in `decisions.ANGULAR_NORM_GROUP`.", "",
             "Columns: kind (xs: cross sections, ay: A_y); reference, year, institute and facility from the EXFOR BIB "
             "(the subentry's, else the entry's 001); target and energies (MeV; count) of the records in use; "
             "observable (sector:type:projectile); records in use / all; the group and its amplitudes (components "
             "in quadrature).", ""]
    for e in es:
        lines += [f"## {e['corpus']} {e['entry']}", "",
                  "Differs: " + (", ".join(e["differ"]) or "nothing listed") + ". Default groups: "
                  + ", ".join(sorted({r["group"] for r in e["rows"]})) + ".", "",
                  "| subentry | kind | reference | year | institute | facility | target | energies | observable | "
                  "in use / all | group | amplitudes |", "|---|---|---|---|---|---|---|---|---|---:|---|---|"]
        for r in e["rows"]:
            lines.append(f"| {r['subentry']} | {r['kind']} | {r['reference']} | {r['year']} | {r['institute']} | "
                         f"{r['facility']} | {r['target']} | {r['energies']} | {r['observable']} | "
                         f"{r['in_use']} / {r['records']} | {r['group']} | {r['amplitudes']} |")
        lines.append("")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--data", type=Path, default=spec.DATA_DIR)
    ap.add_argument("--label", default=None)
    a = ap.parse_args(argv)
    es = [e for c in NG.CORPORA for e in entries(a.data, c)]
    a.out.write_text(markdown(es, a.label or str(a.data)))
    print(f"{len(es)} entries, {sum('reference' in e['differ'] for e in es)} with differing references -> {a.out}")


if __name__ == "__main__":
    main()
