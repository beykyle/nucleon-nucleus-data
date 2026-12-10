"""Entry-level train / hold-out split (stage-4 item D-2; revised after review C).

Whole normalisation groups go to training or hold-out, one decision per group across every corpus and sector (an
EXFOR entry measured in several sectors is one experiment), balanced by stratum (sector x A tier x energy band) and
deterministic (a seeded hash orders the groups). The manifest travels with the snapshot.

Rules (``assign``):

- unit: the record's ``norm_group`` (integral sectors: the entry, or entry/target or the subentry where the authors'
  normalisations differ), else its EXFOR entry; one key across corpora and sectors;
- anchors are pinned to training, never drawn: groups containing an entry of ``ANCHOR_ENTRIES`` or a subentry of
  ``anchor_subentries()`` (the 12C / 16O / 28Si evaluation-set members, Finlay 40Ca);
- records whose ``selection.default_use`` is ``"holdout_only"`` fix their group to hold-out; ``False`` leaves the
  record out of the split (listed as ``excluded``); records without a selection block count as usable;
- stratum of a group: (sector, A tier, energy band) of the majority of its points; A tiers ``A_TIERS`` (12C its own
  tier), energy bands ``E_BANDS``;
- the draw counts capped points (``min(points, POINT_CAP)`` per group) so one dense TOF set does not decide a
  stratum: in each stratum, free groups in seeded-hash order go to hold-out until the hold-out share of the capped
  points reaches ``fraction``; a group that would take it above ``max_fraction``, or the only free group, stays in
  training. v4 (Kyle 12-10, ``DRAW = "stratified_hash"``, the default): the free groups of a stratum are ranked by
  their own seeded hash u(group) and taken in that order (the v2 fill, ranked by the same hash); the hold-out set of a
  stratum depends only on that stratum's groups, so adding or removing a group moves only the boundary inside its own
  stratum (tests/test_split.py). v3 (``"per_group_hash"``): each free group independently (hold-out iff u(group) <
  fraction), point shares not targeted. v2 (``"sequential"``): same fill as v4.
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
#: "stratified_hash" (v4, Kyle 12-10): in each stratum, free groups ranked by u(group) go to hold-out until the
#: stratum's capped hold-out share reaches ``fraction`` (a group that would take it above ``max_fraction`` is skipped);
#: roles depend only on the groups of the same stratum. "per_group_hash" (v3): hold-out iff u(group) < fraction.
#: "sequential" (v2): the same fill as v4 (v2 ordered by the hex digest, the same order as u up to 60-bit ties).
DRAW = "stratified_hash"
VERSIONS = {"sequential": 2, "per_group_hash": 3, "stratified_hash": 4}


def _u(seed: str, key: str) -> float:
    return int(_hash(seed, key)[:15], 16) / 16 ** 15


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


#: capped points per group in the draw (review C: the point-weighted draw was dominated by dense ORELA sets)
POINT_CAP = 100
#: entries pinned to training (review C): 14269 Shane (the only 48Ca sigma_tot above 10 MeV; 40Ca above 80 MeV)
#: 14269 (only 48Ca sigma_tot > 10 MeV); 13735 (ORELA 208Pb, Carlton: Kyle 12-10 (I), pinned to training as an anchor)
ANCHOR_ENTRIES = {"14269", "13735"}


def anchor_subentries() -> set[str]:
    """Evaluation-set members (12C, 16O, 28Si) and Finlay 40Ca (13569010): pinned to training (review C)."""
    from . import elm_integral as D

    subs = set(D.EVAL_12C_MEMBERS) | {"13569010"}
    for spec_ in D.EVAL_SETS.values():
        subs |= set(spec_["members"])
    return subs


def assign(records, fraction: float = FRACTION, max_fraction: float = MAX_FRACTION, seed: str = SEED,
           anchors: set[str] | None = None) -> dict:
    """records: iterable of (sector, corpus, target (A, Z), payload). Returns the split manifest dict."""
    anchors = anchor_subentries() if anchors is None else anchors
    groups: dict = defaultdict(lambda: {"records": [], "points": defaultdict(int), "fixed": None, "targets": set(),
                                        "anchor": False, "cs": defaultdict(lambda: [0, 0])})
    excluded = []
    for sector, corpus, (A, Z), r in records:
        sel = r.get("selection", {})
        use = sel.get("default_use", True)
        sub = r["EXFORAccessionNumber"]
        key = sub + (f"#{r['pointer']}" if r.get("pointer") else "") + (
            f"@{r['energy']:g}" if r.get("energy") is not None else "")
        if use is False:
            excluded.append(f"{corpus}/{sector}/{key}")
            continue
        g = groups[group_of(r)]
        g["records"].append(f"{corpus}/{sector}/{key}")
        g["targets"].add(f"{A}-{Z}")
        tier = a_tier(A, Z)
        g["cs"][f"{corpus}/{sector}"][0] += 1
        g["cs"][f"{corpus}/{sector}"][1] += len(r["data"]["x"])
        for e in _energies(r):
            g["points"][(sector, tier, e_band(e))] += 1
        if use == "holdout_only":
            g["fixed"] = "holdout"
        if sub in anchors or sub[:5] in ANCHOR_ENTRIES:
            g["anchor"] = True
    strata: dict = defaultdict(list)
    for k, g in groups.items():
        g["stratum"] = max(g["points"].items(), key=lambda kv: kv[1])[0]
        g["n_points"] = int(sum(g["points"].values()))
        strata[g["stratum"]].append(k)
    for stratum, keys in strata.items():
        label = "/".join(stratum)
        for k in keys:
            if groups[k]["fixed"]:
                groups[k]["split"], groups[k]["why"] = "holdout", "selection.default_use = holdout_only"
            elif groups[k]["anchor"]:
                groups[k]["split"], groups[k]["why"] = "train", "anchor (pinned to training)"
        free = [k for k in keys if groups[k]["fixed"] is None and not groups[k]["anchor"]]
        cap = {k: min(groups[k]["n_points"], POINT_CAP) for k in free}
        total = sum(cap.values()) + sum(min(groups[k]["n_points"], POINT_CAP) for k in keys
                                        if groups[k]["anchor"] and not groups[k]["fixed"])
        held = 0
        if DRAW == "per_group_hash":
            for k in free:
                if len(free) > 1 and _u(seed, k) < fraction and cap[k] <= max_fraction * total:
                    groups[k]["split"], groups[k]["why"] = "holdout", f"stratum {label}: per-group hash draw"
                else:
                    groups[k]["split"] = "train"
                    groups[k]["why"] = ("only free group of its stratum" if len(free) == 1 else
                                        f"stratum {label}: per-group hash draw" if _u(seed, k) >= fraction else
                                        f"stratum {label}: would exceed max_fraction")
            free = []
        rank = (lambda k: (_u(seed, k), _hash(seed, k))) if DRAW == "stratified_hash" else (lambda k: _hash(seed, k))
        draw = "stratified seeded-hash draw" if DRAW == "stratified_hash" else "seeded draw"
        for k in sorted(free, key=rank):
            n = cap[k]
            if len(free) > 1 and held < fraction * total and held + n <= max_fraction * total:
                groups[k]["split"], groups[k]["why"] = "holdout", f"stratum {label}: {draw}"
                held += n
            else:
                groups[k]["split"] = "train"
                groups[k]["why"] = ("only free group of its stratum" if len(free) == 1 else
                                    f"stratum {label}: hold-out share reached" if held >= fraction * total else
                                    f"stratum {label}: would exceed max_fraction")
    out_groups: dict = {}
    counts: dict = defaultdict(lambda: defaultdict(lambda: {"groups": 0, "records": 0, "points": 0}))
    for name, g in sorted(groups.items()):
        out_groups[name] = {"split": g["split"], "why": g["why"], "stratum": list(g["stratum"]),
                            "n_points": g["n_points"], "anchor": g["anchor"], "targets": sorted(g["targets"]),
                            "records": sorted(g["records"])}
        for cs, (nrec, npts) in g["cs"].items():
            c = counts[cs][g["split"]]
            c["groups"] += 1
            c["records"] += nrec
            c["points"] += npts
    return {"version": VERSIONS[DRAW], "draw": DRAW, "seed": seed, "fraction": fraction, "max_fraction": max_fraction, "point_cap": POINT_CAP,
            "anchor_entries": sorted(ANCHOR_ENTRIES), "anchor_subentries": sorted(anchors),
            "rules": __doc__.split("Rules (``assign``):")[1].strip(),
            "a_tiers": [list(t) for t in A_TIERS], "e_bands_MeV": [list(b) for b in E_BANDS],
            "counts": json.loads(json.dumps(counts)), "excluded": sorted(excluded), "groups": out_groups}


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
