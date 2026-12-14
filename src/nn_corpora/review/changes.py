"""The change gate: every difference between two builds of ``data/`` falls into a named category, or the gate fails.

    python scripts/system_changes.py --base c6a8748 --allow FILE [--new DIR] [--out LOG] [--check]

A check, not a record: the data and the dossiers state the final curation only; the per-system change report this
module writes is a log for the rebuild's review (``--out``, a path outside the repository's ``data/``), never data.

How a difference is read. Records are matched by (corpus, sector, file, subentry, pointer, energy, excitation
energy, type, occurrence) and exclusion entries (``data/<corpus>/excluded.json``) by their identity. A matched pair
differs in some *aspects* (``ASPECTS``): the points (x set), the values, the uncertainties, their order, the
normalisation, the per-point FLAG arrays, the curation status, the selection / regions / curation block, the chain's
numbers, other numbers, or text only; an unmatched record or entry is added or removed. A *category* (``CATEGORIES``)
allows some aspects for some keys: a system (corpus, target, projectile) or a data set (``SUBENTRY[#POINTER][@MeV]``:
``12345002``, ``10685003#1``, ``D0292002@14.2``; a record or entry whose pointer is not recorded matches any
pointer). A record is categorised when each of its aspects is allowed by some category that holds its system or data
set; derived records (``*_direct`` sectors, evaluated corpora) carry the same system and subentry, so they inherit
their parent's category. What no category allows is *uncategorised*, and ``--check`` fails on it.

Categories, in the order they are tried, and their keys (the plan's gate, section 3). The data sets of the first six
come only from the allow file (``--allow``, JSON ``{category: [key, ...]}``: the gate's exact lists; nothing is
derived from the data); the systems of window band and window from the two builds' window tables:

=========================  ==============================================  ===========================================
category                   keys (the round's allow file)                   aspects
=========================  ==============================================  ===========================================
FLAG                       subentries with a FLAG column                   flag, chain
finite-error exclusion     the broadcast sets left out for no finite       records and exclusions added / removed /
                           uncertainty                                     changed, chain
new data                   10685003#1; 13532002, 10342004, 10449003;       records added, exclusions removed / changed
                           D0292002 at its restored energies
stable sort                20391003, 20502002, D0329002, 12972008,         order, chain
                           13735002, 13907002
error column               22847002, 22847003                              errors, status, chain, records and
                                                                           exclusions added / removed / changed
S7 restore                 D0292002                                        records added / removed, status, chain,
                                                                           exclusions
window band                systems with a window band (the ``*_check``     band (``band.FIELDS``: the band mark of an
                           columns)                                        angular record, the band ranges of an
                                                                           integral one), inside the table's band
window                     systems whose window row is new or changed      status into excluded, selection, points,
                           (``spec/windows.csv``); in the sectors the      chain, records and exclusions added /
                           window rule newly covers (``RULE_SECTORS``:     removed / changed; checked against the new
                           (p,n) to the IAS, proton_reaction(_direct)),    build's table (``WindowCheck``)
                           every system with a row
text-only                  any                                             text
=========================  ==============================================  ===========================================

Status is only ``use`` or ``excluded``: the aspect ``to_excluded`` is a status change into ``excluded``, ``status``
any other. The window category allows only the first; a record that leaves ``excluded`` needs a named data set.
The window categories also check the change against the new build's window table (``WindowCheck``): a status change
into excluded, or an exclusion entry added or changed, only at an energy inside the new W_ang (angular, (p,n)) or
W_int (integral) outside its band; integral points removed only inside the new W_int outside its band or below the
write cut; band fields only inside the table's band. Anything else is uncategorised.

The report lists the allowed data sets under which no change fell (an expected change that did not happen).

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

from . import band as B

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
    def has_band(self) -> bool:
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

ASPECTS = ("added", "removed", "points", "values", "errors", "order", "norm", "flag", "status", "to_excluded", "band",
           "selection", "chain", "other", "text", "excl_added", "excl_removed", "excl_changed")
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
    sa, sb = ca.get("status", "use"), cb.get("status", "use")
    if sa != sb:
        out.add("to_excluded" if sb == "excluded" else "status")
    if not _same(_band(a), _band(b)):
        out.add("band")
    sel = lambda r, c: skeleton({**{k: _unbanded(r.get(k), "selection") for k in _SELECTION_KEYS},  # noqa: E731
                                 "curation": {k: v for k, v in c.items()
                                              if k not in ("status", "reasons") and ("curation", k) not in B.FIELDS}})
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


def _band(rec: dict) -> dict:
    """The record's band fields (``band.FIELDS``)."""
    return {f"{blk}.{k}": (rec.get(blk) or {}).get(k) for blk, k in B.FIELDS}


def _unbanded(block, name: str):
    """A record block without its band fields."""
    if not isinstance(block, dict):
        return block
    return {k: v for k, v in block.items() if (name, k) not in B.FIELDS}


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
    "error column": {"errors", "status", "to_excluded", "chain"} | _RECORDS,
    "S7 restore": {"added", "removed", "status", "to_excluded", "chain", "excl_added", "excl_removed", "excl_changed"},
    "window band": {"band"},
    "window": {"to_excluded", "selection", "points", "chain"} | _RECORDS,
    "text-only": {"text"},
}
UNCATEGORISED = "uncategorised"
#: sectors the window rule newly covers: every system with a window row may change there, its row changed or not
RULE_SECTORS = frozenset({"charge_exchange", "proton_reaction", "proton_reaction_direct"})
#: the categories keyed by data set (their keys come only from the allow file); the others are keyed by system
SUBENTRY_CATEGORIES = ("FLAG", "finite-error exclusion", "new data", "stable sort", "error column", "S7 restore")
_KEY = re.compile(r"^([0-9A-Z]{8})(?:#([^@]+))?(?:@([0-9.eE+-]+))?$")


@dataclass(frozen=True)
class DataSetKey:
    """``SUBENTRY[#POINTER][@ENERGY]``: a data set, one of its pointers, at one incident energy (MeV). A record or
    entry whose pointer is not recorded matches any pointer (exfor_tools does not yet carry the pointer onto a
    measurement)."""
    sub: str
    pointer: str | None = None
    energy: float | None = None

    @classmethod
    def parse(cls, text: str) -> "DataSetKey":
        m = _KEY.match(str(text).strip())
        if m is None:
            raise ValueError(f"not a data-set key: {text!r} (SUBENTRY[#POINTER][@ENERGY])")
        return cls(m[1], m[2], None if m[3] is None else float(m[3]))

    def matches(self, sub: str, pointer: str, energies) -> bool:
        if sub != self.sub or (self.pointer is not None and pointer and pointer != self.pointer):
            return False
        return self.energy is None or any(e is not None and abs(e - self.energy) <= 1e-6 * max(1.0, self.energy)
                                          for e in energies)


@dataclass
class Keys:
    """The keys each category allows: systems (window, window band) or data sets (the others). ``rows``: every system
    with a window row (the window category's systems in ``RULE_SECTORS``)."""
    systems: dict[str, set] = field(default_factory=dict)
    subentries: dict[str, list] = field(default_factory=dict)
    rows: set = field(default_factory=set)

    def allows(self, category: str, system: tuple, sub: str, pointer: str, energies=(), sector: str = "") -> bool:
        if category == "text-only":
            return True
        if category == "window" and sector in RULE_SECTORS and system in self.rows:
            return True
        if category in self.systems:
            return system in self.systems[category]
        return any(k.matches(sub, pointer, energies) for k in self.subentries.get(category, ()))


def _window_systems(base: Build, new: Build) -> tuple[set, set]:
    changed = {s for s, row in new.windows.items() if base.windows.get(s) != row}
    changed |= {s for s in base.windows if s not in new.windows}
    banded = {s for s, row in new.windows.items() if row.has_band}
    return changed, banded


def make_keys(base: Build, new: Build, allow: dict | None) -> Keys:
    """The keys of every category: the window and window-band systems from the two builds' window tables, the data
    sets of the other categories from ``allow`` ({category: [key, ...]}, the gate's exact lists; nothing is derived
    from the data)."""
    window, banded = _window_systems(base, new)
    k = Keys(systems={"window": window, "window band": banded}, subentries={c: [] for c in SUBENTRY_CATEGORIES},
             rows=set(new.windows) | set(base.windows))
    for cat, keys in (allow or {}).items():
        if cat not in CATEGORIES or cat == "text-only":
            raise KeyError(f"no category {cat!r} takes keys")
        if cat in k.systems:
            k.systems[cat] |= {(c, stem(t), projectile(p)) for c, t, p in keys}
        else:
            k.subentries[cat] += [DataSetKey.parse(x) for x in keys]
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
    energies: tuple           #: the incident energies it covers (a grouped exclusion entry: several)
    aspects: set
    categories: dict          #: aspect -> category ("uncategorised" if none)
    points: int = 0
    training: bool = False    #: a record of status use in either build (a training set of the stage-1 lanes)

    @property
    def uncategorised(self) -> set:
        return {a for a, c in self.categories.items() if c == UNCATEGORISED}


def categorise(aspects: set, keys: Keys, system, sub, pointer, energies=(), sector: str = "",
               ok=lambda category, aspect: True) -> dict[str, str]:
    """aspect -> the first category (in ``CATEGORIES`` order: named data sets, then systems) that allows it for this
    system / subentry."""
    out = {}
    for a in sorted(aspects):
        out[a] = next((c for c, allowed in CATEGORIES.items()
                       if a in allowed and keys.allows(c, system, sub, pointer, energies, sector) and ok(c, a)), UNCATEGORISED)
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


#: the angle-integrated sectors (``W_int``); every other sector is angular (``W_ang``; charge_exchange: the (p,n) to
#: the IAS, with the target's proton row)
INTEGRAL_SECTORS = frozenset({"neutron_total", "proton_reaction", "proton_reaction_direct", "proton_reaction_inverse"})


def _inside(E, bands) -> bool:
    """lo <= E < hi for some band (lo None: from the floor)."""
    return E is not None and any((lo is None or E >= lo) and E < hi for lo, hi in bands)


def _range_inside(rng, bands) -> bool:
    lo, hi = rng
    return any((blo is None or lo >= blo - 1e-9) and hi <= bhi + 1e-9 for blo, bhi in bands)


@dataclass
class WindowCheck:
    """Whether a window or window-band change of one record / exclusion entry is what the new build's window table
    (``row``, the system's row; None: no row) makes of it:

    - status into excluded (and an exclusion entry added or changed): its energy inside the new W_ang (angular
      sectors) or W_int (integral; an integral entry without an energy passes), outside the band;
    - integral points removed: every removed energy inside the new W_int outside its band, or below the write cut;
      angular records lose no points to a window;
    - band fields: the angular mark's energy and range inside a W_ang band, the integral ranges inside W_int bands.
    """
    row: WindowRow | None
    sector: str

    @property
    def integral(self) -> bool:
        return self.sector in INTEGRAL_SECTORS

    def _win(self):
        return (self.row.W_int, self.row.W_int_check) if self.integral else (self.row.W_ang, self.row.W_ang_check)

    def write_cut(self) -> float:
        """The integral write cut: ``write_from_MeV`` on a guard row, else half the firm edge of a floor-anchored
        W_int band (the lower edge of its band, else its top), else the floor (as ``windows.Windows.write_from``)."""
        from .. import decisions as D

        floor = D.E_FLOOR_MEV
        first = self.row.W_int[0] if self.row.W_int else None
        if first is None or (first[0] is not None and first[0] > floor):
            return floor
        if self.row.write_from_MeV is not None:
            return max(float(self.row.write_from_MeV), floor)
        firm = next((lo for lo, hi in self.row.W_int_check if lo is not None and (first[0] or 0) <= lo < first[1]),
                    first[1])
        return max(firm / 2, floor)

    def excluded_at(self, E) -> bool:
        win, band = self._win()
        return _inside(E, win) and not _inside(E, band)

    def removed_ok(self, E) -> bool:
        return self.excluded_at(E) or (E is not None and E < self.write_cut())

    def record(self, a: dict | None, b: dict | None):
        def ok(category: str, aspect: str) -> bool:
            if category not in ("window", "window band"):
                return True
            if self.row is None:
                return False
            rec = b if b is not None else a
            E = rec.get("energy")
            xs = [v for v in (rec.get("data") or {}).get("x") or [] if v is not None]
            if aspect == "to_excluded":
                if self.integral and E is None:
                    return bool(xs) and all(self.removed_ok(v) for v in xs)
                return self.excluded_at(E)
            if aspect == "points":
                if not self.integral or a is None or b is None:
                    return False
                gone = Counter(_r9(v) for v in a["data"]["x"]) - Counter(_r9(v) for v in b["data"]["x"])
                return all(self.removed_ok(v) for v in gone.elements())
            if aspect == "band":
                mark, rngs = B.angular_band(b or {}), B.ranges(b or {})
                if self.integral:
                    return all(_range_inside(r, self.row.W_int_check) for r in rngs) and not mark
                if not mark:
                    return not _inside(E, self.row.W_ang_check)
                return _inside(E, self.row.W_ang_check) and all(_range_inside(r, self.row.W_ang_check)
                                                               for r in rngs)
            return True
        return ok

    def exclusion(self, energies):
        def ok(category: str, aspect: str) -> bool:
            if category != "window" or aspect not in ("excl_added", "excl_changed"):
                return True
            if self.row is None:
                return False
            es = [e for e in energies if e is not None]
            if not es:
                return self.integral
            return all(self.removed_ok(e) if self.integral else self.excluded_at(e) for e in es)
        return ok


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
        ok = WindowCheck(new.windows.get(system), ident[1]).record(a, b)
        out.append(Change("record", ident[0], ident[1], system, ident[3], ident[4], ident[5], (ident[5],), asp,
                          categorise(asp, keys, system, ident[3], ident[4], (ident[5],), ident[1], ok), npts,
                          "use" in st))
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
        energies = ident[9] or (ident[8],)
        ok = WindowCheck(new.windows.get(system), ident[1]).exclusion(energies)
        out.append(Change("exclusion", ident[0], ident[1], system, sub, ident[4], ident[8], energies, asp,
                          categorise(asp, keys, system, sub, ident[4], energies, ident[1], ok),
                          int(e.get("count", 1))))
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
             "Keys: " + "; ".join(f"{c} {len(keys.subentries.get(c, ()))} data sets" for c in SUBENTRY_CATEGORIES) +
             "; " + "; ".join(f"{c} {len(keys.systems[c])} systems" for c in ("window", "window band")), "",
             "Allowed data sets with no change in their category (expected a change, found none): "
             + (", ".join(unused_keys(keys, changes)) or "none"), "",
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


def unused_keys(keys: Keys, changes: list[Change]) -> list[str]:
    """``category: key`` of every allowed data set that no change was put under that category."""
    out = []
    for cat, ks in keys.subentries.items():
        hit = [c for c in changes if cat in c.categories.values()]
        for k in ks:
            if not any(k.matches(c.sub, c.pointer, c.energies) for c in hit):
                out.append(f"{cat}: {k.sub}" + (f"#{k.pointer}" if k.pointer else "")
                           + (f"@{k.energy:g}" if k.energy is not None else ""))
    return out
