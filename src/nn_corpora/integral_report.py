"""Agreement report for the angle-integrated sectors (design section 8): the from-scratch curation checked against
the kduq and test supplement tables (independent of the search), against earlier corpora (stage-1 snapshots, the
previous main), and within itself (duplicates, outliers). Flags only; nothing is dropped here (decision 8).

Comparisons between data sets are made only over their common energies: pointwise at matched energies, or with the
other set top-hat averaged over +-``WINDOW`` of each energy (truncated, never full-range Lorentz weights: those
created a spurious +2-3 % facility step in the 12C review, light_audit 12-09).
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from . import spec

#: relative half-window (fraction of E) of the top-hat average used to compare two sets at one energy
WINDOW = 0.02
#: energies match pointwise within this relative tolerance
MATCH_RTOL = 1e-4
#: identical values within this relative tolerance count towards a duplicate
IDENTICAL_RTOL = 1e-3
TABLE_CORPORA = ("kduq", "test")


def _sub(p: dict) -> str:
    return str(p["EXFORAccessionNumber"])[:8]


def _key(p: dict) -> str:
    return _sub(p) + (f"#{p['pointer']}" if p.get("pointer") else "")


def load_corpus(root: Path, corpus: str, sector: str) -> list[dict]:
    d = Path(root) / corpus / sector
    out = []
    for path in sorted(d.glob("*.json")) if d.is_dir() else []:
        for p in json.loads(path.read_text()):
            p["_file"] = path.stem
            out.append(p)
    return out


def _arr(p, k):
    return np.asarray(p["data"][k], dtype=float)


def _err_before_floor(p):
    d = p["data"]
    return np.asarray(d.get("y_err_before_floor") or d["y_err"], dtype=float)


def matched(a: dict, b: dict):
    """Indices (ia, ib) of energies common to two records (relative tolerance MATCH_RTOL), one to one: repeated
    energies (e.g. O0213, two sample thicknesses at one energy) pair in order of appearance."""
    xa, xb = _arr(a, "x"), _arr(b, "x")
    used = np.zeros(xb.size, bool)
    ia, ib = [], []
    for i, x in enumerate(xa):
        lo, hi = np.searchsorted(xb, [x - MATCH_RTOL * abs(x), x + MATCH_RTOL * abs(x)], side="left")[0], \
            np.searchsorted(xb, x + MATCH_RTOL * abs(x), side="right")
        for k in range(lo, hi):
            if not used[k]:
                used[k] = True
                ia.append(i)
                ib.append(k)
                break
    return np.asarray(ia, int), np.asarray(ib, int)


def local_ratio(a: dict, b: dict, emin: float = 0.0):
    """(energies, a / <b>) where <b> is b's mean over +-WINDOW*E (truncated top-hat), at a's energies in the common
    range above emin; empty if no overlap."""
    xa, ya = _arr(a, "x"), _arr(a, "y")
    xb, yb = _arr(b, "x"), _arr(b, "y")
    lo, hi = max(xa.min(), xb.min(), emin), min(xa.max(), xb.max())
    out_x, out_r = [], []
    if hi <= lo:
        return np.array([]), np.array([])
    for x, y in zip(xa, ya):
        if x < lo or x > hi:
            continue
        m = np.abs(xb - x) <= WINDOW * x
        if not m.any():
            continue
        out_x.append(x)
        out_r.append(y / yb[m].mean())
    return np.asarray(out_x), np.asarray(out_r)


# ---------------------------------------------------------------------------
# Tables (kduq, test)
# ---------------------------------------------------------------------------


def elm_domain_targets() -> set[tuple[int, int]]:
    t = set(spec.ELM_CANDIDATE_TARGETS) | set(spec.ELM_LIGHT_TARGETS)
    return t | {(0, Z) for _, Z in t}


def table_comparison(new: list[dict], sector: str, data_root: Path, logs: dict[str, str]) -> list[dict]:
    """One row per kduq/test table subentry on an ELM-domain target: in both (with numbers) or only in the tables
    (with the search's reason, or SEARCH BUG)."""
    domain = elm_domain_targets()
    by_sub = defaultdict(list)
    for p in new:
        by_sub[_sub(p)].append(p)
    rows = []
    for corpus in TABLE_CORPORA:
        tab = defaultdict(list)
        for p in load_corpus(data_root, corpus, sector):
            tab[_sub(p)].append(p)
        seen = set()
        for r in spec.load_sector(corpus, sector):
            if r.target not in domain or r.subentry in seen:
                continue
            seen.add(r.subentry)
            row = dict(table=corpus, subentry=r.subentry, table_target=r.target_label)
            tps, nps = tab.get(r.subentry, []), by_sub.get(r.subentry, [])
            if not tps:
                row["status"] = "table row not curated in the static corpus (coverage report)"
            if not nps:
                row["status"] = "ONLY IN TABLE: " + (logs.get(r.subentry) or _unreadable(r) or
                                                     "SEARCH BUG? no reason recorded")
                rows.append(row)
                continue
            if not tps:
                rows.append(row)
                continue
            # compare every table record with the new record(s) of the subentry
            n_match, rel, err_ratio = 0, [], []
            for tp in tps:
                for np_ in nps:
                    ia, ib = matched(tp, np_)
                    if ia.size == 0:
                        continue
                    n_match += ia.size
                    rel.extend((_arr(np_, "y")[ib] / _arr(tp, "y")[ia] - 1).tolist())
                    err_ratio.extend((_err_before_floor(np_)[ib] / _arr(tp, "y_err")[ia]).tolist())
            # table points with no match: below the new record's first energy (low-energy limit), above its last
            # (300 MeV), or within its range (value or energy differs)
            lo = min(min(p["data"]["x"]) for p in nps)
            hi = max(max(p["data"]["x"]) for p in nps)
            xt = np.concatenate([_arr(p, "x") for p in tps])
            n_unmatched = int(xt.size - n_match)
            below, above = int((xt < lo * (1 - MATCH_RTOL)).sum()), int((xt > hi * (1 + MATCH_RTOL)).sum())
            row["unmatched"] = n_unmatched
            if n_unmatched:
                lim = (nps[0].get("regions") or {}).get("low_energy_limit_MeV")
                row["unmatched_why"] = (f"{below} below the new first energy {lo:.4g} MeV"
                                        + (f" (low-energy limit {lim:.4g} MeV)" if lim else "")
                                        + f", {above} above {hi:.4g} MeV, {n_unmatched - below - above} inside")
            tn = tps[0]["data"].get("systematic_normalization_error")
            nn = nps[0]["data"].get("systematic_normalization_error")
            row.update(status="in both", new_target=nps[0]["target"], table_points=sum(len(p["data"]["x"]) for p in tps),
                       new_points=sum(len(p["data"]["x"]) for p in nps), matched=n_match,
                       median_abs_rel_diff=float(np.median(np.abs(rel))) if rel else None,
                       max_abs_rel_diff=float(np.max(np.abs(rel))) if rel else None,
                       median_err_ratio=float(np.median(err_ratio)) if err_ratio else None,
                       table_norm=tn, new_norm=nn,
                       new_norm_source=nps[0].get("norm_err_source", ""))
            if tps and nps and tps[0]["target"] != nps[0]["target"]:
                row["note"] = f"target {tps[0]['target']} in the table corpus, {nps[0]['target']} here"
            rows.append(row)
    return rows


def _unreadable(row) -> str | None:
    """Why a table row cannot come from the EXFOR query at all: no subentry, or an entry x4i3 cannot read."""
    from . import errors

    if not row.subentry:
        return "the table row has no EXFOR subentry (the supplement marks it as not in EXFOR)"
    try:
        errors.entry_data_sets(row.entry)
    except errors.EntryUnavailable:
        return (f"entry {row.entry} is not readable by x4i3 (malformed numbers; errors.EntryUnavailable), so it is "
                "not in the index the query searches; the static corpus does not have it either")
    return None


def only_in_search(new: list[dict], sector: str) -> list[dict]:
    listed = {r.subentry for c in TABLE_CORPORA for r in spec.load_sector(c, sector)}
    rows = {}
    for p in new:
        s = _sub(p)
        if s in listed:
            continue
        rows.setdefault(_key(p), dict(subentry=_key(p), target=p["target"], author=p["exfor"]["author"],
                                      year=p["exfor"]["year"], points=len(p["data"]["x"]),
                                      e_min=min(p["data"]["x"]), e_max=max(p["data"]["x"]),
                                      composition=p["composition"]["kind"]))
    return sorted(rows.values(), key=lambda r: (r["target"], r["subentry"]))


# ---------------------------------------------------------------------------
# Earlier corpora (stage-1 snapshots, previous main)
# ---------------------------------------------------------------------------


def changelog(new: list[dict], old: list[dict], label: str) -> list[dict]:
    """Per set in either: points, energy range, normalisation, and the median ratio new/old at matched energies."""
    nb, ob = defaultdict(list), defaultdict(list)
    for p in new:
        nb[_sub(p)].append(p)
    for p in old:
        ob[_sub(p)].append(p)
    rows = []
    for s in sorted(set(nb) | set(ob)):
        n, o = nb.get(s, []), ob.get(s, [])
        row = dict(against=label, subentry=s,
                   old_target=",".join(sorted({p["target"] for p in o})), new_target=",".join(sorted({p["target"] for p in n})),
                   old_points=sum(len(p["data"]["x"]) for p in o), new_points=sum(len(p["data"]["x"]) for p in n))
        if o:
            xo = np.concatenate([_arr(p, "x") for p in o])
            row.update(old_emin=float(xo.min()), old_emax=float(xo.max()),
                       old_norm=o[0]["data"].get("systematic_normalization_error"))
        if n:
            xn = np.concatenate([_arr(p, "x") for p in n])
            row.update(new_emin=float(xn.min()), new_emax=float(xn.max()),
                       new_norm=n[0]["data"].get("systematic_normalization_error"),
                       new_norm_source=n[0].get("norm_err_source", ""))
        if n:
            sel = [p.get("selection") or {} for p in n]
            off = [x for x in sel if x.get("default_use") is not True]
            if off:
                row["new_default_use"] = ",".join(sorted({str(x.get("default_use")) for x in off}))
                row["excluded_why"] = "; ".join(sorted({r for x in off for r in x.get("reasons", [])}))[:300]
        if n and o:
            rel, er = [], []
            for a in o:
                for b in n:
                    ia, ib = matched(a, b)
                    if ia.size:
                        rel.extend((_arr(b, "y")[ib] / _arr(a, "y")[ia] - 1).tolist())
                        er.extend((_arr(b, "y_err")[ib] / _arr(a, "y_err")[ia]).tolist())
            row.update(matched=len(rel), median_abs_rel_diff=float(np.median(np.abs(rel))) if rel else None,
                       median_err_ratio_after_floor=float(np.median(er)) if er else None)
            row["status"] = "in both"
        else:
            row["status"] = "new" if n else "removed"
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Duplicates and outliers (flags, decision 8)
# ---------------------------------------------------------------------------


def duplicates(records: list[dict], min_matched: int = 3) -> list[dict]:
    """Pairs of sets on one file target sharing >= min_matched energies at which >= 80 % of values are identical
    (relative IDENTICAL_RTOL): the same data compiled twice, or one set re-reported."""
    by = defaultdict(list)
    for p in records:
        by[p["_file"] if "_file" in p else p["target"]].append(p)
    out = []
    for t, ps in by.items():
        for i, a in enumerate(ps):
            for b in ps[i + 1:]:
                ia, ib = matched(a, b)
                # two sets of one or two points each (E2174002 = E2350003, review bug 4) need one common energy
                few = len(a["data"]["x"]) <= 2 and len(b["data"]["x"]) <= 2
                need = 1 if few else min_matched
                if ia.size < need:
                    continue
                same = np.abs(_arr(a, "y")[ia] / _arr(b, "y")[ib] - 1) <= IDENTICAL_RTOL
                if same.mean() >= 0.8:
                    out.append(dict(target=t, a=_key(a), b=_key(b), matched=int(ia.size),
                                    identical=int(same.sum()), a_points=len(a["data"]["x"]),
                                    b_points=len(b["data"]["x"]),
                                    same_entry=_sub(a)[:5] == _sub(b)[:5]))
    return out


def outliers(records: list[dict], emin: float = 0.0, min_points: int = 3, n_sigma: float = 3.0) -> list[dict]:
    """Per set: the median, over the other sets of its file target that overlap it, of the median local ratio
    (set / partner averaged over +-WINDOW). Flagged when it is off 1 by more than n_sigma times the combined
    normalisation uncertainties (median over partners)."""
    by = defaultdict(list)
    for p in records:
        by[p.get("_file", p["target"])].append(p)
    out = []
    for t, ps in by.items():
        for a in ps:
            meds, combs, partners = [], [], []
            for b in ps:
                if b is a or _sub(b) == _sub(a):
                    continue
                x, r = local_ratio(a, b, emin)
                if r.size < min_points:
                    continue
                meds.append(float(np.median(r)))
                na = a["data"].get("systematic_normalization_error") or 0.0
                nb = b["data"].get("systematic_normalization_error") or 0.0
                combs.append(float(np.hypot(na, nb)))
                partners.append(_key(b))
            if not meds:
                continue
            m, c = float(np.median(meds)), float(np.median(combs))
            out.append(dict(target=t, set=_key(a), author=a["exfor"]["author"], year=a["exfor"]["year"],
                            partners=len(meds), median_ratio=m, combined_norm=c,
                            flag=abs(m - 1) > n_sigma * c, partner_list=" ".join(partners[:12])))
    return out


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------


def write_csv(rows: list[dict], path: Path) -> None:
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.3g}"
    return str(v)


def md_table(rows: list[dict], cols: list[str]) -> list[str]:
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    out += ["| " + " | ".join(_fmt(r.get(c)) for c in cols) + " |" for r in rows]
    return out
