#!/usr/bin/env python3
"""Train / hold-out shares of the split manifest (v4) by POINTS, SETS (records) and GROUPS, per corpus x sector x
stratum and per corpus x sector, compared with another manifest (v3) and with the stage-1 calibrations' roles.

    uv run python scripts/split_report.py --manifest docs/split/split_manifest.json \\
        --compare git:3dd5ff5:docs/split/split_manifest.json \\
        --stage1 heavy=<elm_lane_s1/runs/stage1_final> --stage1 light=<elm_lane_light_s1/runs/stage1_final> \\
        --out docs/split/SPLIT_V4_REPORT.md

Every record of the current data tree is counted once, under its own corpus and sector and its group's stratum (the
unit of the draw); the comparison manifest's role is the role of the record's group there ("new" if the group did
not exist). Stage 1: the role of the record's subentry (at its energy, for angular records) in the union over the
stage-1 final runs (``post/pred_{train,holdout}.npz``): train if any run trained on it, else hold-out if any run
predicted it, else "-" (not in stage 1: sector not used, data added since, or not selected).
"""
from __future__ import annotations

import argparse
import glob
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np

from nn_corpora import spec, split

KIND = {"elastic_diff_xs": {"neutron": "nn", "proton": "pp"}, "charge_exchange": {"proton": "pn"},
        "neutron_total": {"neutron": "nt"}, "neutron_total_holdout": {"neutron": "nt"}}


def load(src: str) -> dict:
    if src.startswith("git:"):
        _, rev, path = src.split(":", 2)
        return json.loads(subprocess.check_output(["git", "--no-optional-locks", "show", f"{rev}:{path}"]))
    return json.loads(Path(src).read_text())


def stage1_roles(dirs) -> dict:
    """{(kind, subentry, energy or None): "train" | "holdout"}, union over runs (train wins)."""
    roles: dict = {}
    for d in dirs:
        for run in sorted(glob.glob(f"{d}/*/post")):
            for nm, role in (("pred_holdout.npz", "holdout"), ("pred_train.npz", "train")):
                try:
                    keys = np.unique(np.load(f"{run}/{nm}", allow_pickle=True)["key"])
                except (FileNotFoundError, NotADirectoryError):
                    continue
                for k in keys:
                    kind, _tgt, e, sub = str(k).split("/")[:4]
                    for key in ((kind, sub[:8], None), (kind, sub[:8], round(float(e), 2))):
                        if roles.get(key) != "train":
                            roles[key] = role
    return roles


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default="docs/split/split_manifest.json")
    ap.add_argument("--compare", default="git:3dd5ff5:docs/split/split_manifest.json")
    ap.add_argument("--compare-label", default="v3")
    ap.add_argument("--stage1", action="append", default=[], help="label=dir of stage-1 final runs")
    ap.add_argument("--out", default="docs/split/SPLIT_V4_REPORT.md")
    a = ap.parse_args()
    m, mc = load(a.manifest), load(a.compare)
    s1 = stage1_roles([s.split("=", 1)[1] for s in a.stage1]) if a.stage1 else {}

    # cell -> scheme -> role -> [points, sets, groups(set)]
    cells: dict = defaultdict(lambda: defaultdict(lambda: defaultdict(lambda: [0, 0, set()])))
    moved = defaultdict(int)
    for sector, corpus, (A, Z), r in split.corpus_records(spec.DATA_DIR):
        if r.get("selection", {}).get("default_use", True) is False:
            continue
        g = split.group_of(r)
        if g not in m["groups"]:
            continue
        gm = m["groups"][g]
        st = "/".join(gm["stratum"][1:]) + ("" if gm["stratum"][0] == sector else f" ({gm['stratum'][0]})")
        n = len(r["data"]["x"])
        roles = {"v4": gm["split"], a.compare_label: mc["groups"].get(g, {}).get("split", "new")}
        kind = KIND.get(sector, {}).get(r.get("projectile"))
        if s1 and corpus in ("elm", "elm_light") and kind:
            e = r.get("energy")
            key = (kind, r["EXFORAccessionNumber"][:8], None if e is None else round(float(e), 2))
            roles["stage1"] = s1.get(key, "-")
        elif s1:
            roles["stage1"] = "-"
        for cell in ((corpus, sector, st), (corpus, sector, "ALL"), ("both", sector, "ALL")):
            for scheme, role in roles.items():
                c = cells[cell][scheme][role]
                c[0] += n
                c[1] += 1
                c[2].add(g)
        if roles["v4"] != roles[a.compare_label] and roles[a.compare_label] != "new":
            moved[(corpus, sector, f"{roles[a.compare_label]} -> {roles['v4']}")] += 1

    schemes = ["v4", a.compare_label] + (["stage1"] if s1 else [])

    def fmt(c, scheme):
        t, h = c[scheme].get("train", [0, 0, set()]), c[scheme].get("holdout", [0, 0, set()])
        tot = t[0] + h[0]
        share = f"{100 * h[0] / tot:.0f} %" if tot else "-"
        extra = ""
        for other in ("new", "-"):
            if other in c[scheme]:
                extra = f" (+{c[scheme][other][0]} {'new' if other == 'new' else 'not in stage 1'})"
        return f"{t[0]} / {h[0]} ({share}){extra} | {t[1]} / {h[1]} | {len(t[2])} / {len(h[2])}"

    head = ("| corpus | sector | stratum | " + " | ".join(
        f"{s} points train / hold-out (hold-out share) | {s} sets | {s} groups" for s in schemes) + " |")
    sep = "|" + "---|" * (3 + 3 * len(schemes))
    lines = [f"# Split v4 (stratified hash): train / hold-out by points, sets and groups", "",
             f"Manifest `{a.manifest}` (version {m['version']}, draw {m['draw']}, seed {m['seed']}, fraction "
             f"{m['fraction']}, max {m['max_fraction']}, point cap {m['point_cap']}) compared with "
             f"`{a.compare}` ({a.compare_label}, draw {mc.get('draw', 'sequential')})"
             + (" and the stage-1 final runs (union over runs)." if s1 else "."), "",
             "Each cell: train / hold-out. Points and sets (records) are default-use records of the current data "
             "tree; the comparison applies each scheme's role of the record's group (v3) or subentry (stage 1) to "
             "the same records. Stratum = the group's stratum (A tier / energy band; the stratum's sector in "
             "parentheses when a group is drawn in another sector). Stage-1 roles exist for elm / elm_light "
             "elastic, (p,n) and sigma_tot only (stage 1 used no sigma_R or A_y).", "",
             "## Totals per corpus and sector", "", head, sep]
    for (corpus, sector, st), c in sorted(cells.items()):
        if st == "ALL":
            lines.append(f"| {corpus} | {sector} | **all** | " + " | ".join(fmt(c, s) for s in schemes) + " |")
    lines += ["", "## Per stratum", "", head, sep]
    for (corpus, sector, st), c in sorted(cells.items()):
        if st != "ALL":
            lines.append(f"| {corpus} | {sector} | {st} | " + " | ".join(fmt(c, s) for s in schemes) + " |")
    lines += ["", f"## Records whose role changed from {a.compare_label} to v4", "",
              "| corpus | sector | change | records |", "|---|---|---|---|"]
    lines += [f"| {c} | {s} | {k} | {n} |" for (c, s, k), n in sorted(moved.items())]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text("\n".join(lines) + "\n")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
