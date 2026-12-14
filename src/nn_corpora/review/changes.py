"""The change gate: every difference between two builds of ``data/`` falls into a named category, or the gate fails.

    python scripts/system_changes.py --base c6a8748 [--new DIR] [--allow FILE] [--out LOG] [--check]

A check, not a record: the data and the dossiers state the final curation only; the per-system change report this
module writes is a log for the rebuild's review (``--out``, a path outside the repository's ``data/``), never data.

How a difference is read. Records are matched by (corpus, sector, file, subentry, pointer, energy, excitation
energy, type, occurrence) and exclusion entries (``data/<corpus>/excluded.json``) by their identity. A matched pair
differs in some *aspects* (``ASPECTS``): the points (x set), the values, the uncertainties, their order, the
normalisation, the per-point FLAG arrays, the curation status, the selection / regions / curation block, the chain's
numbers, other numbers, or text only; an unmatched record or entry is added or removed. A *category* (``CATEGORIES``)
allows some aspects for some keys: a system (corpus, target, projectile) or a subentry (``12345002``, or
``12345002#1`` for one pointer). A record is categorised when each of its aspects is allowed by some category that
holds its system or subentry; derived records (``*_direct`` sectors, evaluated corpora) carry the same system and
subentry, so they inherit their parent's category. What no category allows is *uncategorised*, and ``--check``
fails on it.

Categories, in the order they are tried, and their keys (the plan's gate, section 3):

=========================  ==============================================  ===========================================
category                   keys                                            aspects
=========================  ==============================================  ===========================================
FLAG                       subentries carrying EXFOR's FLAG in the new     flag, chain
                           build
finite-error exclusion     subentries left out for no (finite) stated      records and exclusions added / removed /
                           uncertainty in either build, less "new data"    changed, chain
new data                   10685003#1; 13532002, 10342004, 10449003        records added, exclusions removed / changed
stable sort                20391003, 20502002, D0329002, 12972008,         order, chain
                           13735002, 13907002
error column               22847002, 22847003                              errors, status, chain, records and
                                                                           exclusions added / removed / changed
S7 restore                 D0292002                                        records added / removed, status, chain,
                                                                           exclusions
check group                systems with a check band                       status, selection, chain
window                     systems whose window row is new or changed      status, selection, points, chain, records
                           (``spec/windows.csv``)                          and exclusions added / removed / changed
text-only                  any                                             text
=========================  ==============================================  ===========================================

``--allow FILE`` (JSON ``{category: [key, ...]}``) adds keys to a category; the derived lists (FLAG, finite-error)
are printed with their counts so they can be compared with the expected ones.

The window table is read here with ``read_windows`` (the format of ``spec/windows.csv``: ``W_ang``, ``W_int``,
``W_ang_check``, ``W_int_check`` hold bands ``lo-hi`` separated by ``;``, ``lo`` a number or ``floor``).
"""
from __future__ import annotations

import csv
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

# --------------------------------------------------------------------------------------------------------------------
# the window table
# --------------------------------------------------------------------------------------------------------------------

WINDOW_COLUMNS = ("corpus", "target", "projectile", "W_ang", "W_int", "W_ang_check", "W_int_check", "write_from_MeV",
                  "source", "evidence", "reason")
BAND_COLUMNS = ("W_ang", "W_int", "W_ang_check", "W_int_check")
_BAND = re.compile(r"^\s*(floor|\d+(?:\.\d*)?|\.\d+)\s*-\s*(\d+(?:\.\d*)?|\.\d+)\s*$")
_ELEMENT = re.compile(r"^(?:(\d+)|nat)?([A-Z][a-z]?)(?:-?(\d+))?$")


def parse_bands(text: str) -> list[tuple[float | None, float]]:
    """``"floor-10.24;12-20"`` -> [(None, 10.24), (12.0, 20.0)] (``floor``: None); empty -> []."""
    out = []
    for part in filter(None, (p.strip() for p in (text or "").split(";"))):
        m = _BAND.match(part)
        if m is None:
            raise ValueError(f"not a window band: {part!r}")
        lo = None if m[1] == "floor" else float(m[1])
        hi = float(m[2])
        if lo is not None and lo >= hi:
            raise ValueError(f"window band with lo >= hi: {part!r}")
        out.append((lo, hi))
    return out


def format_bands(bands) -> str:
    return ";".join(f"{'floor' if lo is None else f'{lo:g}'}-{hi:g}" for lo, hi in bands)


def stem(target: str) -> str:
    """A target as the file stem of the data (``C_12``; natural ``C_0``): from ``C_12``, ``12C``, ``natC``,
    ``C-12`` or ``C12``."""
    t = str(target).strip()
    if re.fullmatch(r"[A-Z][a-z]?_\d+", t):
        return t
    m = _ELEMENT.match(t.replace("_", "-"))
    if m is None:
        raise ValueError(f"not a target: {target!r}")
    a = m[1] or m[3] or "0"
    return f"{m[2]}_{int(a)}"


def projectile(p: str) -> str:
    """``n`` or ``p`` from ``neutron`` / ``n`` / ``proton`` / ``p``."""
    p = str(p).strip().lower()
    if p in ("n", "neutron"):
        return "n"
    if p in ("p", "proton"):
        return "p"
    raise ValueError(f"not a projectile: {p!r}")


@dataclass(frozen=True)
class WindowRow:
    corpus: str
    target: str            #: file stem
    projectile: str        #: n or p
    W_ang: tuple
    W_int: tuple
    W_ang_check: tuple
    W_int_check: tuple
    write_from_MeV: float | None
    source: str
    evidence: str
    reason: str

    @property
    def system(self) -> tuple[str, str, str]:
        return (self.corpus, self.target, self.projectile)

    @property
    def has_check(self) -> bool:
        return bool(self.W_ang_check or self.W_int_check)

    def bands_text(self) -> dict[str, str]:
        return {c: format_bands(getattr(self, c)) for c in BAND_COLUMNS}


def read_windows(path: Path) -> dict[tuple[str, str, str], WindowRow]:
    """{(corpus, stem, n|p): row} of a window table; {} when the file does not exist (a build before the table)."""
    path = Path(path)
    if not path.exists():
        return {}
    out = {}
    with open(path, newline="") as f:
        rd = csv.DictReader(f)
        missing = [c for c in WINDOW_COLUMNS if c not in (rd.fieldnames or [])]
        if missing:
            raise ValueError(f"{path}: missing columns {missing}")
        for r in rd:
            row = WindowRow(r["corpus"].strip(), stem(r["target"]), projectile(r["projectile"]),
                            *(tuple(parse_bands(r[c])) for c in BAND_COLUMNS),
                            float(r["write_from_MeV"]) if (r["write_from_MeV"] or "").strip() else None,
                            r["source"].strip(), r["evidence"].strip(), r["reason"].strip())
            if row.system in out:
                raise ValueError(f"{path}: two rows for {row.system}")
            out[row.system] = row
    return out


# --------------------------------------------------------------------------------------------------------------------
# reading a build
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Build:
    """The records and exclusion entries of one ``data/`` tree, keyed by identity, and its window table."""
    root: Path
    records: dict = field(default_factory=dict)        #: identity -> record
    exclusions: dict = field(default_factory=dict)     #: identity -> entry
    windows: dict = field(default_factory=dict)


def _r9(v):
    return None if v is None else round(float(v), 9)


def record_identity(corpus: str, sector: str, stem_: str, rec: dict) -> tuple:
    return (corpus, sector, stem_, str(rec.get("EXFORAccessionNumber", "")), str(rec.get("pointer") or ""),
            _r9(rec.get("energy")), _r9(rec.get("ex_energy")), str(rec.get("type", "")))


def exclusion_identity(corpus: str, sector: str, e: dict) -> tuple:
    return (corpus, sector, str(e.get("subentry") or ""), str(e.get("entry") or ""), str(e.get("pointer") or ""),
            str(e.get("target") or ""), str(e.get("projectile") or ""), str(e.get("quantity") or e.get("type") or ""),
            _r9(e.get("energy")), tuple(_r9(x) for x in e.get("energies") or ()), _r9(e.get("ex_energy")))


def load_build(root: Path, windows: Path | None = None) -> Build:
    """Read ``root`` (a ``data/`` tree); ``windows``: its window table (default ``root/../spec/windows.csv``)."""
    root = Path(root)
    b = Build(root, windows=read_windows(windows if windows is not None else root.parent / "spec" / "windows.csv"))
    for f in sorted(root.glob("*/*/*.json")):
        corpus, sector = f.parts[-3], f.parts[-2]
        seen: Counter = Counter()
        for rec in json.loads(f.read_text()):
            ident = record_identity(corpus, sector, f.stem, rec)
            b.records[ident + (seen[ident],)] = rec
            seen[ident] += 1
    for f in sorted(root.glob("*/excluded.json")):
        corpus = f.parts[-2]
        for sector, sec in json.loads(f.read_text()).get("sectors", {}).items():
            seen = Counter()
            for e in sec.get("excluded", []):
                ident = exclusion_identity(corpus, sector, e)
                b.exclusions[ident + (seen[ident],)] = e
                seen[ident] += 1
    return b


# --------------------------------------------------------------------------------------------------------------------
# aspects of a difference
# --------------------------------------------------------------------------------------------------------------------

ASPECTS = ("added", "removed", "points", "values", "errors", "order", "norm", "flag", "status", "selection", "chain",
           "other", "text", "excl_added", "excl_removed", "excl_changed")
_POINT_KEYS = ("x", "y", "y_err")
_NORM = "systematic_normalization_error"
_SELECTION_KEYS = ("selection", "regions")


def skeleton(obj):
    """The object with every string blanked: what is left are its numbers, booleans and structure."""
    if isinstance(obj, str):
        return ""
    if isinstance(obj, dict):
        return {k: skeleton(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [skeleton(v) for v in obj]
    return obj


def _same(a, b) -> bool:
    return json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def _rows(d: dict) -> list[tuple]:
    return list(zip(*(d.get(k) or [] for k in _POINT_KEYS)))


def _close(u, v, rtol=1e-9) -> bool:
    if u is None or v is None:
        return u is v
    if isinstance(u, float) and math.isnan(u):
        return isinstance(v, float) and math.isnan(v)
    return math.isclose(u, v, rel_tol=rtol, abs_tol=0.0)


def point_aspects(a: dict, b: dict) -> set[str]:
    """Aspects of the change of the points: ``order`` (same rows, other order), ``points`` (x set changed),
    ``values`` / ``errors`` (y / y_err changed at an x both have)."""
    ra, rb = _rows(a), _rows(b)
    if len(ra) == len(rb) and all(all(_close(u, v) for u, v in zip(p, q)) for p, q in zip(ra, rb)):
        return set()
    if sorted(ra, key=repr) == sorted(rb, key=repr):
        return {"order"}
    out = set()
    by_x: dict = defaultdict(list)
    for r in rb:
        by_x[_r9(r[0])].append(r)
    if Counter(_r9(r[0]) for r in ra) != Counter(_r9(r[0]) for r in rb):
        out.add("points")
    for r in ra:
        cand = by_x.get(_r9(r[0]))
        if not cand:
            continue
        q = cand.pop(0)
        if not _close(r[1], q[1]):
            out.add("values")
        if not _close(r[2], q[2]):
            out.add("errors")
    return out


def record_aspects(a: dict, b: dict) -> set[str]:
    """Aspects in which record ``a`` (base) and ``b`` (new) differ."""
    da, db = a.get("data", {}), b.get("data", {})
    out = point_aspects(da, db)
    if not _close(da.get(_NORM), db.get(_NORM)):
        out.add("norm")
    rest = lambda d: {k: v for k, v in d.items() if k not in _POINT_KEYS and k != _NORM}  # noqa: E731
    if not _same(skeleton(rest(da)), skeleton(rest(db))):
        out.add("flag")
    ca, cb = a.get("curation") or {}, b.get("curation") or {}
    if ca.get("status", "use") != cb.get("status", "use"):
        out.add("status")
    sel = lambda r, c: skeleton({**{k: r.get(k) for k in _SELECTION_KEYS},  # noqa: E731
                                 "curation": {k: v for k, v in c.items() if k not in ("status", "reasons")}})
    if not _same(sel(a, ca), sel(b, cb)):
        out.add("selection")
    if not _same(skeleton(a.get("chain")), skeleton(b.get("chain"))):
        out.add("chain")
    other = lambda r: skeleton({k: v for k, v in r.items()  # noqa: E731
                                if k not in ("data", "curation", "chain", *_SELECTION_KEYS)})
    if not _same(other(a), other(b)):
        out.add("other")
    if not _same(_strings(a), _strings(b)):
        out.add("text")
    return out


def _strings(obj) -> list[str]:
    if isinstance(obj, str):
        return [obj]
    if isinstance(obj, dict):
        return [s for k in sorted(obj) for s in [k, *_strings(obj[k])]]
    if isinstance(obj, list):
        return [s for v in obj for s in _strings(v)]
    return []


def exclusion_aspects(a: dict, b: dict) -> set[str]:
    if _same(a, b):
        return set()
    return {"excl_changed"} if not _same(skeleton(a), skeleton(b)) or _stage(a) != _stage(b) else {"text"}


def _stage(e: dict) -> str:
    return str((e.get("chain") or [{}])[-1].get("stage", "curate"))


# --------------------------------------------------------------------------------------------------------------------
# categories
# --------------------------------------------------------------------------------------------------------------------

_RECORDS = {"added", "removed", "excl_added", "excl_removed", "excl_changed"}
#: in the order they are tried: the subentry-keyed ones first, so a change of a named data set is reported under its
#: own category rather than under the window of its system
CATEGORIES: dict[str, set[str]] = {
    "FLAG": {"flag", "chain"},
    "finite-error exclusion": {"chain"} | _RECORDS,
    "new data": {"added", "excl_removed", "excl_changed", "chain"},
    "stable sort": {"order", "chain"},
    "error column": {"errors", "status", "chain"} | _RECORDS,
    "S7 restore": {"added", "removed", "status", "chain", "excl_added", "excl_removed", "excl_changed"},
    "check group": {"status", "selection", "chain"},
    "window": {"status", "selection", "points", "chain"} | _RECORDS,
    "text-only": {"text"},
}
#: the categories keyed by subentry, with their fixed keys (the plan's gate); FLAG and finite-error are derived
FIXED_KEYS: dict[str, set[str]] = {
    "new data": {"10685003#1", "13532002", "10342004", "10449003"},
    "stable sort": {"20391003", "20502002", "D0329002", "12972008", "13735002", "13907002"},
    "error column": {"22847002", "22847003"},
    "S7 restore": {"D0292002"},
}
UNCATEGORISED = "uncategorised"
_NO_UNCERTAINTY = re.compile(r"no (?:stated |finite )?uncertaint", re.IGNORECASE)


def _sub_keys(sub: str, pointer: str) -> set[str]:
    return {sub, f"{sub}#{pointer}"} if pointer else {sub}


@dataclass
class Keys:
    """The keys each category allows: systems (window, check group) or subentries (the others)."""
    systems: dict[str, set] = field(default_factory=dict)
    subentries: dict[str, set] = field(default_factory=dict)

    def allows(self, category: str, system: tuple, sub: str, pointer: str) -> bool:
        if category == "text-only":
            return True
        if category in self.systems:
            return system in self.systems[category]
        return bool(_sub_keys(sub, pointer) & self.subentries.get(category, set()))


def _window_systems(base: Build, new: Build) -> tuple[set, set]:
    changed = {s for s, row in new.windows.items() if base.windows.get(s) != row}
    changed |= {s for s in base.windows if s not in new.windows}
    checks = {s for s, row in new.windows.items() if row.has_check}
    return changed, checks


def derive_keys(base: Build, new: Build, allow: dict | None = None) -> Keys:
    """The keys of every category: fixed, derived from the two builds, plus ``allow``."""
    window, check = _window_systems(base, new)
    flag = {str(r.get("EXFORAccessionNumber")) for r in new.records.values()
            if any(k in (r.get("data") or {}) for k in ("flag", "flag_notes"))}
    finite = set()
    for b in (base, new):
        for e in b.exclusions.values():
            if _NO_UNCERTAINTY.search(str((e.get("chain") or [{}])[-1].get("reason", ""))) and e.get("subentry"):
                finite |= _sub_keys(str(e["subentry"]), str(e.get("pointer") or ""))
    finite -= FIXED_KEYS["new data"]
    k = Keys(systems={"window": window, "check group": check},
             subentries={"FLAG": flag, "finite-error exclusion": finite, **{c: set(v) for c, v in FIXED_KEYS.items()}})
    for cat, keys in (allow or {}).items():
        if cat not in CATEGORIES:
            raise KeyError(f"no category {cat!r}")
        if cat in k.systems:
            k.systems[cat] |= {tuple(x) for x in keys}
        else:
            k.subentries.setdefault(cat, set()).update(map(str, keys))
    return k


# --------------------------------------------------------------------------------------------------------------------
# the comparison
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Change:
    kind: str                 #: "record" or "exclusion"
    corpus: str
    sector: str
    system: tuple             #: (corpus, stem, n|p); stem "" where unknown
    sub: str
    pointer: str
    energy: float | None
    aspects: set
    categories: dict          #: aspect -> category ("uncategorised" if none)
    points: int = 0
    training: bool = False    #: a record of status use in either build (a training set of the stage-1 lanes)

    @property
    def uncategorised(self) -> set:
        return {a for a, c in self.categories.items() if c == UNCATEGORISED}


def categorise(aspects: set, keys: Keys, system, sub, pointer) -> dict[str, str]:
    """aspect -> the first category (in ``CATEGORIES`` order: named data sets, then systems) that allows it for this
    system / subentry."""
    out = {}
    for a in sorted(aspects):
        out[a] = next((c for c, allowed in CATEGORIES.items()
                       if a in allowed and keys.allows(c, system, sub, pointer)), UNCATEGORISED)
    return out


def _rec_system(ident: tuple, rec: dict) -> tuple:
    try:
        p = projectile(rec.get("projectile", ""))
    except ValueError:
        p = ""
    return (ident[0], ident[2], p)


def _excl_system(ident: tuple, e: dict) -> tuple:
    try:
        s = stem(str(e.get("target") or "").replace("-", "_")) if e.get("target") else ""
    except ValueError:
        s = ""
    try:
        p = projectile(e.get("projectile", ""))
    except ValueError:
        p = ""
    return (ident[0], s, p)


def compare(base: Build, new: Build, keys: Keys) -> list[Change]:
    """Every record and exclusion entry that differs between the builds, with its aspects and categories."""
    out = []
    for ident in sorted(set(base.records) | set(new.records), key=repr):
        a, b = base.records.get(ident), new.records.get(ident)
        if a is not None and b is not None:
            asp = record_aspects(a, b)
        else:
            asp = {"added"} if a is None else {"removed"}
        if not asp:
            continue
        rec = b if b is not None else a
        system = _rec_system(ident, rec)
        st = {(r.get("curation") or {}).get("status", "use") for r in (a, b) if r is not None}
        npts = max(len((r.get("data") or {}).get("x") or []) for r in (a, b) if r is not None)
        out.append(Change("record", ident[0], ident[1], system, ident[3], ident[4], ident[5], asp,
                          categorise(asp, keys, system, ident[3], ident[4]), npts, "use" in st))
    for ident in sorted(set(base.exclusions) | set(new.exclusions), key=repr):
        a, b = base.exclusions.get(ident), new.exclusions.get(ident)
        if a is not None and b is not None:
            asp = exclusion_aspects(a, b)
        else:
            asp = {"excl_added"} if a is None else {"excl_removed"}
        if not asp:
            continue
        e = b if b is not None else a
        system = _excl_system(ident, e)
        sub = ident[2] or ident[3]
        out.append(Change("exclusion", ident[0], ident[1], system, sub, ident[4], ident[8], asp,
                          categorise(asp, keys, system, sub, ident[4]), int(e.get("count", 1))))
    return out


# --------------------------------------------------------------------------------------------------------------------
# the report (a log, never data)
# --------------------------------------------------------------------------------------------------------------------

def _fmt_system(s: tuple) -> str:
    return f"{s[0]} {s[1] or '?'} ({s[2] or '?'})"


def report(base: Build, new: Build, keys: Keys, changes: list[Change], base_label: str = "base",
           new_label: str = "new") -> str:
    """The per-system change report: derived key counts, a summary table (one row per changed system, a column per
    category and uncategorised), then one block per system."""
    cats = list(CATEGORIES) + [UNCATEGORISED]
    by_sys: dict = defaultdict(list)
    for c in changes:
        by_sys[c.system].append(c)
    lines = [f"# Change report: {base_label} -> {new_label}", "",
             f"{len(changes)} changed records / exclusion entries in {len(by_sys)} systems; "
             f"{sum(1 for c in changes if c.uncategorised)} with an uncategorised aspect.", "",
             "Derived keys: " + "; ".join(f"{c} {len(keys.subentries.get(c, ()))} subentries"
                                         for c in ("FLAG", "finite-error exclusion")) +
             "; " + "; ".join(f"{c} {len(keys.systems[c])} systems" for c in ("window", "check group")), "",
             "## Summary (changed records and entries per category; a change with aspects in several categories "
             "counts in each)", "",
             "| system | " + " | ".join(cats) + " |", "|---|" + "---:|" * len(cats)]
    order = sorted(by_sys, key=lambda s: (-sum(1 for c in by_sys[s] if c.uncategorised), s))
    for s in order:
        n = Counter(cat for c in by_sys[s] for cat in set(c.categories.values()))
        lines.append(f"| {_fmt_system(s)} | " + " | ".join(str(n.get(cat, "")) for cat in cats) + " |")
    for s in order:
        cs = by_sys[s]
        lines += ["", f"## {_fmt_system(s)}", ""]
        old, nw = base.windows.get(s), new.windows.get(s)
        if old or nw:
            bt = lambda r, c: (r.bands_text()[c] or "none") if r else "no row"  # noqa: E731
            lines.append("windows: " + "; ".join(f"{c} {bt(old, c)} -> {bt(nw, c)}" for c in BAND_COLUMNS
                                                  if bt(old, c) != bt(nw, c) or c in ("W_ang", "W_int")))
            if nw:
                lines.append(f"  source {nw.source or '-'}; evidence {nw.evidence or '-'}; write from "
                             f"{nw.write_from_MeV if nw.write_from_MeV is not None else '-'} MeV")
        rows: dict = defaultdict(lambda: [0, 0, Counter()])
        for c in cs:
            for asp, cat in c.categories.items():
                r = rows[(cat, c.sector, c.kind)]
                r[2][asp] += 1
            for cat in set(c.categories.values()):
                rows[(cat, c.sector, c.kind)][0] += 1
                rows[(cat, c.sector, c.kind)][1] += c.points
        lines += ["", "| category | sector | kind | changed | points | aspects |", "|---|---|---|---:|---:|---|"]
        for (cat, sec, kind), (n, p, asp) in sorted(rows.items()):
            lines.append(f"| {cat} | {sec} | {kind} | {n} | {p} | "
                         + ", ".join(f"{a} {k}" for a, k in sorted(asp.items())) + " |")
        train = [c for c in cs if c.training and c.corpus in ("elm", "elm_light")]
        lines.append("")
        lines.append(f"stage-1 training records touched (elm / elm_light, status use in either build): {len(train)}"
                     + (": " + ", ".join(sorted({f"{c.sub}" + (f" {c.energy:g} MeV" if c.energy is not None else "")
                                                  for c in train})[:30]) if train else ""))
        unc = [c for c in cs if c.uncategorised]
        lines.append(f"uncategorised: {len(unc)}")
        for c in unc[:40]:
            lines.append(f"  - {c.kind} {c.sector} {c.sub}" + (f"#{c.pointer}" if c.pointer else "")
                         + (f" {c.energy:g} MeV" if c.energy is not None else "")
                         + f": {', '.join(sorted(c.uncategorised))}")
    return "\n".join(lines) + "\n"
