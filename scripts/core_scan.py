"""HELPER ONLY: lists core CANDIDATES by unique coverage; it does not define core (Kyle 12-11).

Core (elm_integral.CORE, criteria elm_integral.CORE_CRITERIA) is a curated, best-judgement list -- "what we don't want
to miss in our model" -- with a reason per subentry; no threshold makes a record core. This script only helps the
curator find candidates: cells = (corpus, sector, target, projectile, energy band, or all bands with LEVEL
"observable"); an EXFOR entry uniquely covers a cell if it is the only used entry with points there, counting only
points inside selection.default_use_e_range_MeV, with at least MIN_POINTS of them. Natural targets (A = 0) are skipped
except natC / natO / natAr (counted as 12C / 16O / 40Ar). Entries with core members are listed too.

usage: core_scan.py DATADIR [MIN_POINTS [band|observable]]    (DATADIR holds elm/, elm_light/)
"""
import json, sys, collections
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nn_corpora import annotate  # noqa: E402
#: natural elements >= 98 % one isotope count for that isotope (natC 98.9 %, natO 99.8 %, natAr 99.6 %)
NAT_AS = {"C-0": "C-12", "O-0": "O-16", "Ar-0": "Ar-40"}
MIN = int(sys.argv[2]) if len(sys.argv) > 2 else 20
cells = collections.defaultdict(lambda: collections.defaultdict(int))
info = collections.defaultdict(set)
for f in Path(sys.argv[1]).glob("elm*/*/*.json"):
    c, s = f.parts[-3], f.parts[-2]
    if s.endswith("_direct") or c == "elm_test":
        continue
    for r in json.loads(f.read_text()):
        if r["curation"]["status"] != "use":
            continue
        tgt = NAT_AS.get(r["target"], r["target"])
        if tgt.endswith("-0"):
            continue
        sel = r.get("selection") or {}
        lo, hi = sel.get("default_use_e_range_MeV") or [None, None]
        g = r["EXFORAccessionNumber"][:5]
        for e in annotate.energies(r):
            if (lo is not None and e < lo) or (hi is not None and e > hi):
                continue
            cells[(c, s, tgt, r["projectile"][0], annotate.e_band(e))][g] += 1
        info[g].add((r["EXFORAccessionNumber"], r["curation"]["core"], (r.get("exfor") or {}).get("author") or r["source"][:25]))
LEVEL = sys.argv[3] if len(sys.argv) > 3 else "band"
if LEVEL == "observable":  # the only used group of (corpus, sector, target, projectile) over all bands
    merged = collections.defaultdict(lambda: collections.defaultdict(int))
    for (c, s, t, p, b), gs in cells.items():
        for g, n in gs.items():
            merged[(c, s, t, p, "all")][g] += n
    cells = merged
uniq = collections.defaultdict(list)
for k, gs in cells.items():
    if len(gs) == 1:
        (g, n), = gs.items()
        if n >= MIN:
            uniq[g].append((k, n))
print(f"MIN_POINTS {MIN}, level {LEVEL}: {len(uniq)} groups")
for g, L in sorted(uniq.items(), key=lambda kv: -sum(n for _, n in kv[1])):
    core = sorted(s for s, cflag, _ in info[g] if cflag)
    auth = sorted({a for _, _, a in info[g]})[0]
    print(g, auth[:22], "core:" + (",".join(core) or "-"), sum(n for _, n in L),
          "; ".join(f"{c}/{s}/{t}/{p}/{b}:{n}" for (c, s, t, p, b), n in L))
