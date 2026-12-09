#!/usr/bin/env python3
"""D-5 inventory (read-only): every EXFOR sigma_tot(n) and sigma_R(p) subentry on ELM / ELM-light targets, forward and
inverse kinematics (1-H-1(X,NON|R|ABS|TOT)), with energy range, error columns, sample and corpus status.

    source scripts/setup_exfor_db.sh 2025
    uv run python scripts/survey_elm_integral.py OUTDIR [NND_ROOT] [STAGE1_HEAVY_SNAPSHOT] [STAGE1_LIGHT_SNAPSHOT]

Reads the x4i3 index (index.tbl) beside the database and the entries themselves; writes OUTDIR/integral_inventory.csv.
The stage-1 snapshots (ELM calibrations: heavy corpus_6f9ace3, light corpus_c149506) are optional; without them the
stage1_points column is empty.
"""
import csv, json, sqlite3, sys, re
from collections import defaultdict
from pathlib import Path

import numpy as np
import periodictable
from nn_corpora import errors, spec, x4text

OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
X4 = Path(x4text.x4_dir()).parent
NND = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(spec.DATA_DIR).parent
S1_HEAVY = Path(sys.argv[3]) if len(sys.argv) > 3 else None
S1_LIGHT = Path(sys.argv[4]) if len(sys.argv) > 4 else None
EMAX = 300.0
TO_MEV = {"EV": 1e-6, "KEV": 1e-3, "MEV": 1.0, "GEV": 1e3}


def code(A, Z):
    s = periodictable.elements[Z].symbol.upper()
    return f"{s}-{A}" if A else f"{s}-0"


heavy = {t: b for t, b in spec.BETA2_BY_TARGET.items()}
light = set(spec.ELM_LIGHT_TARGETS) | {(40, 20)}
naturals = {(0, Z) for (_, Z) in list(heavy) + list(light)}
targets = {}
for t, b in heavy.items():
    targets[t] = "heavy" + ("" if b < spec.MAX_BETA2 and t != (148, 62) else " (excluded: beta2/148Sm)")
for t in spec.ELM_LIGHT_TARGETS:
    targets[t] = "light"
for t in naturals:
    targets.setdefault(t, "natural (" + ("light, used as dominant isotope" if t in spec.ELM_LIGHT_NATURAL else "not used") + ")")

db = sqlite3.connect(X4 / "index.tbl")
rows = {}
FWD = {"neutron_total": ("N", ("N,TOT",)), "proton_reaction": ("P", ("P,NON", "P,R", "P,ABS", "P,TOT", "P,INT"))}
for sector, (proj, rxs) in FWD.items():
    for t, dom in targets.items():
        for rx in rxs:
            for sub, ptr, q in db.execute("select distinct subent, pointer, quantity from theworks where projectile=? and "
                                          "target=? and reaction=?", (proj, code(*t), rx)):
                rows.setdefault((sub, ptr.strip()), dict(sector=sector, kin="forward", target=t, domain=dom, rx=rx, q=q))
# inverse kinematics: any projectile A >= 9 on hydrogen (TCC, total charge-changing, is listed but is not sigma_R)
for sub, ptr, rx, pj, q in db.execute("select distinct subent, pointer, reaction, projectile, quantity from theworks where "
                                      "target in ('H-1','H-0') and (reaction like '%,NON' or reaction like '%,R' or reaction "
                                      "like '%,ABS' or reaction like '%,TOT' or reaction like '%,INT' or reaction like '%,TCC')"):
    m = re.match(r"(\d+)-([A-Z]+)-(\d+)", pj)
    if not m or int(m.group(3)) < 9:
        continue
    Z, A = int(m.group(1)), int(m.group(3))
    t = (A, Z)
    dom = targets.get(t, "rare isotope / other (A>=40)" if A >= 40 else "rare isotope / other (A<40)")
    rows.setdefault((sub, ptr.strip()), dict(sector="proton_reaction", kin="inverse", target=t, domain=dom, rx=rx, q=q))


def corpus_sets(root, corpus, sector):
    d = Path(root) / corpus / sector
    out = {}
    for p in sorted(d.glob("*.json")) if d.is_dir() else []:
        for r in json.loads(p.read_text()):
            out.setdefault(r["EXFORAccessionNumber"], 0)
            out[r["EXFORAccessionNumber"]] += len(r["data"]["x"])
    return out


S1 = {s: {**(corpus_sets(S1_HEAVY, "elm", s) if S1_HEAVY else {}),
         **(corpus_sets(S1_LIGHT, "elm_light", s) if S1_LIGHT else {})} for s in ("neutron_total", "proton_reaction")}
MAIN = {s: {**corpus_sets(NND / "data", "elm", s), **corpus_sets(NND / "data", "elm_light", s)} for s in S1}
SPEC = defaultdict(set)
for c in ("kduq", "test"):
    for s in S1:
        for r in spec.load_sector(c, s):
            SPEC[r.subentry].add(c)

out = []
for (sub, ptr), info in sorted(rows.items()):
    entry = sub[:5]
    rec = dict(subentry=sub, pointer=ptr, sector=info["sector"], kinematics=info["kin"], reaction=info["rx"],
               A=info["target"][0], Z=info["target"][1],
               target=(f"{info['target'][0] or 'nat'}{periodictable.elements[info['target'][1]].symbol}"),
               domain=info["domain"])
    try:
        sets = {k: ds for k, ds in errors.entry_data_sets(entry).items() if k[1] == sub and k[2].strip() == ptr}
    except Exception as exc:  # noqa: BLE001
        sets, rec["parse"] = {}, f"x4i3: {type(exc).__name__}"
    ds = next(iter(sets.values()), None)
    if ds is not None:
        rx = ds.reaction[0]
        q = getattr(rx, "quantity", None) or []
        # x4i3 gives a coupled REACTION (several codes for one data set) as the string "Coupled", not a list
        rec["quantity"] = q if isinstance(q, str) else ",".join(q)
        labels, units = list(ds.labels), [str(u).upper() for u in ds.units]
        rec["columns"] = " ".join(f"{l}[{u}]" for l, u in zip(labels, units))
        en = [i for i, l in enumerate(labels) if l in ("EN", "EN-MEAN", "EN-MIN", "EN-MAX", "EN-CM")]
        evals = []
        for i in en:
            u = units[i]
            scale = TO_MEV.get(u.replace("/A", "").replace("/U", ""))
            if scale is None:
                continue
            v = np.array([r[i] for r in ds.data if r[i] is not None], float) * scale
            if info["kin"] == "inverse" and "/A" not in u and "/U" not in u:
                rec["energy_note"] = "EN total -> /A"
                v = v / max(info["target"][0], 1)
            evals.append(v)
        rec["e_units"] = ",".join(units[i] for i in en)
        if evals:
            v = np.concatenate(evals)
            rec["emin_MeV"], rec["emax_MeV"] = float(v.min()), float(v.max())
        rec["points"] = len(ds.data)
        if evals:
            u0 = units[en[0]]
            e0 = np.array([r[en[0]] for r in ds.data], dtype=float) * TO_MEV.get(u0.replace("/A", "").replace("/U", ""),
                                                                                  np.nan)
            if info["kin"] == "inverse" and "/A" not in u0 and "/U" not in u0:
                e0 = e0 / max(info["target"][0], 1)
            rec["points_le_300"] = int(np.sum(e0 <= EMAX))
            rec["points_lt_0.1"] = int(np.sum(e0 < 0.1))
        rec["err_columns"] = " ".join(l for l in labels if "ERR" in l)
        rec["resolution_columns"] = " ".join(l for l in labels if "RSL" in l or "RES" in l)
    try:
        subs = x4text.subentries(entry)
        b1 = x4text.bib_fields(subs.get(f"{entry}001", ()))
        b = x4text.bib_fields(subs.get(sub, ()))
        rec["author"] = (b1.get("AUTHOR", "") or "")[:60]
        rec["reference"] = (b1.get("REFERENCE", "") or "")[:80]
        rec["sample"] = (b.get("SAMPLE") or b1.get("SAMPLE") or "")[:120]
        rec["status"] = (b.get("STATUS") or b1.get("STATUS") or "")[:80]
        ea = x4text.err_analys(sub)
        rec["err_analys"] = "; ".join(f"{k}: {v[:70]}" for k, v in ea.items())[:400]
    except Exception as exc:  # noqa: BLE001
        rec["bib"] = f"{type(exc).__name__}"
    s = info["sector"]
    rec["stage1_points"] = S1[s].get(sub, "")
    rec["main_points"] = MAIN[s].get(sub, "")
    rec["in_spec"] = "+".join(sorted(SPEC.get(sub, ())))
    out.append(rec)

keys = sorted({k for r in out for k in r}, key=lambda k: list(out[0]).index(k) if k in out[0] else 99)
with open(OUT / "integral_inventory.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys)
    w.writeheader()
    w.writerows(out)
print(len(out), "subentries")
