"""Entry-level train / hold-out split (stage-4 item D-2).

Whole normalisation groups go to training or hold-out, per sector, so that no experiment's normalisation is shared
between the two; inside each sector the groups are balanced by stratum (A tier x energy band). The assignment is
deterministic (a seeded hash orders the groups) and is written as a split manifest that travels with the snapshot.

Rules (``assign``):

- unit: the record's ``norm_group`` (integral sectors), else its EXFOR entry (angular sectors: one entry is one
  experiment's normalisation in the ELM corpora);
- records whose ``selection.default_use`` is ``"holdout_only"`` fix their group to hold-out; ``False`` leaves the
  record out of the split (it is listed as ``excluded``); records without a selection block count as usable;
- stratum of a group: (A tier, energy band) of the majority of its points; A tiers ``A_TIERS`` (12C is its own tier,
  D-2), energy bands ``E_BANDS``;
- in each (sector, stratum), groups in seeded-hash order go to hold-out until the hold-out share of the stratum's
  points reaches ``fraction``; a stratum with a single group, or a group that would take the hold-out above
  ``max_fraction`` of the stratum's points, stays in training (so every stratum keeps training data).
"""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

#: (name, A_min, A_max); 12C is its own tier (D-2); natural targets (A = 0) use the element's tier by Z below
A_TIERS = (("12C", 12, 12), ("light", 1, 39), ("Ca", 40, 50), ("Ni-Sr", 51, 99), ("Zr-Sn", 90, 130),
           ("heavy", 131, 260))
#: natural element (A = 0): tier by Z
Z_TIERS = (("12C", 6, 6), ("light", 1, 19), ("Ca", 20, 20), ("Ni-Sr", 21, 39), ("Zr-Sn", 40, 50), ("heavy", 51, 120))
E_BANDS = ((0.0, 10.0), (10.0, 30.0), (30.0, 80.0), (80.0, 1e9))
FRACTION = 0.2
MAX_FRACTION = 0.4
SEED = "s4-2026-12"


def a_tier(A: int, Z: int) -> str:
    if A == 0:
        return next(n for n, lo, hi in Z_TIERS if lo <= Z <= hi)
    if A == 12 and Z == 6:
        return "12C"
    for n, lo, hi in A_TIERS[1:]:
        if lo <= A <= hi and not (n == "Ni-Sr" and Z >= 40):
            return n
    return "heavy"


def e_band(e: float) -> str:
    for lo, hi in E_BANDS:
        if lo <= e < hi:
            return f"{lo:g}-{hi:g}" if hi < 1e9 else f">{lo:g}"
    return "?"


def _energies(r: dict) -> np.ndarray:
    if r.get("energy") is not None:  # angular records: one incident energy, len(x) angles
        return np.full(len(r["data"]["x"]), float(r["energy"]))
    return np.asarray(r["data"]["x"], float)


def group_of(r: dict) -> str:
    return r.get("norm_group") or r["EXFORAccessionNumber"][:5]


def _hash(seed: str, key: str) -> str:
    return hashlib.sha256(f"{seed}/{key}".encode()).hexdigest()


def assign(records, fraction: float = FRACTION, max_fraction: float = MAX_FRACTION, seed: str = SEED) -> dict:
    """records: iterable of (sector, corpus, target (A, Z), payload). Returns the split manifest dict."""
    groups: dict = defaultdict(lambda: {"records": [], "points": defaultdict(int), "fixed": None, "targets": set()})
    excluded = []
    for sector, corpus, (A, Z), r in records:
        sel = r.get("selection", {})
        use = sel.get("default_use", True)
        key = r["EXFORAccessionNumber"] + (f"#{r['pointer']}" if r.get("pointer") else "") + (
            f"@{r['energy']:g}" if r.get("energy") is not None else "")
        if use is False:
            excluded.append(f"{corpus}/{sector}/{key}")
            continue
        g = groups[(sector, corpus, group_of(r))]
        g["records"].append(key)
        g["targets"].add(f"{A}-{Z}")
        tier = a_tier(A, Z)
        for e in _energies(r):
            g["points"][(tier, e_band(e))] += 1
        if use == "holdout_only":
            g["fixed"] = "holdout"
    strata: dict = defaultdict(list)
    for k, g in groups.items():
        g["stratum"] = max(g["points"].items(), key=lambda kv: kv[1])[0]
        g["n_points"] = int(sum(g["points"].values()))
        strata[(k[0], k[1], g["stratum"])].append(k)
    for (sector, corpus, stratum), keys in strata.items():
        free = [k for k in keys if groups[k]["fixed"] is None]
        total = sum(groups[k]["n_points"] for k in free)
        held = 0
        for k in keys:
            if groups[k]["fixed"]:
                groups[k]["split"], groups[k]["why"] = "holdout", "selection.default_use = holdout_only"
        for k in sorted(free, key=lambda k: _hash(seed, "/".join(k))):
            n = groups[k]["n_points"]
            if len(free) > 1 and held < fraction * total and held + n <= max_fraction * total:
                groups[k]["split"], groups[k]["why"] = "holdout", f"stratum {stratum}: seeded draw"
                held += n
            else:
                groups[k]["split"] = "train"
                groups[k]["why"] = ("only group of its stratum" if len(free) == 1 else
                                    f"stratum {stratum}: hold-out share reached" if held >= fraction * total else
                                    f"stratum {stratum}: would exceed max_fraction")
    out_groups: dict = defaultdict(dict)
    counts: dict = defaultdict(lambda: defaultdict(lambda: {"groups": 0, "records": 0, "points": 0}))
    for (sector, corpus, name), g in sorted(groups.items()):
        out_groups[f"{corpus}/{sector}"][name] = {
            "split": g["split"], "why": g["why"], "stratum": list(g["stratum"]), "n_points": g["n_points"],
            "targets": sorted(g["targets"]), "records": sorted(g["records"])}
        c = counts[f"{corpus}/{sector}"][g["split"]]
        c["groups"] += 1
        c["records"] += len(g["records"])
        c["points"] += g["n_points"]
    return {"version": 1, "seed": seed, "fraction": fraction, "max_fraction": max_fraction,
            "rules": __doc__.split("Rules (``assign``):")[1].strip(),
            "a_tiers": [list(t) for t in A_TIERS], "e_bands_MeV": [list(b) for b in E_BANDS],
            "counts": json.loads(json.dumps(counts)), "excluded": sorted(excluded), "groups": dict(out_groups)}


def corpus_records(data_dir: Path, corpora=("elm", "elm_light"), sectors=None):
    """(sector, corpus, (A, Z), payload) for every record of the data tree (derived *_direct sectors skipped)."""
    from .serialize import parse_target_symbol

    for corpus in corpora:
        for sdir in sorted((Path(data_dir) / corpus).iterdir()):
            if not sdir.is_dir() or sdir.name.endswith("_direct") or (sectors and sdir.name not in sectors):
                continue
            for f in sorted(sdir.glob("*.json")):
                for r in json.loads(f.read_text()):
                    yield sdir.name, corpus, parse_target_symbol(r["target"]), r
