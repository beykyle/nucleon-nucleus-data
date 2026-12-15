"""The change gate: every difference between two builds of ``data/`` falls into a named category, or the gate fails.

    python scripts/system_changes.py --base c6a8748 --allow FILE [--new DIR] [--out LOG] [--check]

A check, not a record: the data and the dossiers state the final curation only; the per-system change report this
module writes is a log for the rebuild's review (``--out``, a path outside the repository's ``data/``), never data.

How a difference is read. Records are matched by (corpus, sector, file, subentry, pointer, energy, excitation
energy, type, run, occurrence) and exclusion entries (``data/<corpus>/excluded.json``) by their identity. A matched pair
differs in some *aspects* (``ASPECTS``): the points (x set), the values, the uncertainties, their order, the
normalisation, the per-point FLAG arrays, the curation status, the selection / regions / curation block, the chain's
numbers, other numbers, or text only; an unmatched record or entry is added or removed. A *category* (``CATEGORIES``)
allows some aspects for some keys: a system (corpus, target, projectile) or a data set (``SUBENTRY[#POINTER][@MeV]``:
``12345002``, ``10685003#1``, ``D0292002@14.2``; a record or entry whose pointer is not recorded matches any
pointer). A record is categorised when each of its aspects is allowed by some category that holds its system or data
set; derived records (``*_direct`` sectors, evaluated corpora) carry the same system and subentry, so they inherit
their parent's category. What no category allows is *uncategorised*, and ``--check`` fails on it.

Categories, in the order they are tried, and their keys (the plan's gate, section 3). The subentries of flag split
come from the new build's flag table; the data sets of the next seven and the entries of the one after come only
from the allow file (``--allow``, JSON ``{category: [key, ...]}``: the
gate's exact lists; nothing is derived from the data); the systems of window band and window from the two builds'
window tables:

=========================  ==============================================  ===========================================
category                   keys (the round's allow file)                   aspects
=========================  ==============================================  ===========================================
flag split                 the subentries the new build's flag table       records removed / added and exclusions
                           (``spec/flags.csv``) splits into runs           added / removed as the split makes them:
                                                                           the same points, written as runs
                                                                           (``SplitCheck``)
FLAG                       subentries with a FLAG column                   flag, chain
preliminary data           the preliminary sets left out                   records removed, exclusions added
                           (``decisions.PRELIMINARY``)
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
newly readable (v1.4)      entries the base could not read that            records added (status excluded); exclusions
                           exfor_tools 1.4 reads (the re-read scan; EXFOR  added / changed with a reason not of the
                           entries, ``12345``, not data sets)              read stage, removed as the read failure or
                                                                           regrouped (``ReadCheck``)
normalisation groups       any angular record (no keys)                    norm_groups (``norm_group``,
                                                                           ``normalization_components`` of an angular
                                                                           record), as ``nn_corpora.norm_groups`` makes
                                                                           them of the new build (``NormCheck``)
window band                systems with a window band (the ``*_check``     band (``band.FIELDS``: the band mark of an
                           columns)                                        angular record, the band ranges of an
                                                                           integral one), inside the table's band
window                     systems with a row in the new build's window    status into excluded, selection, points,
                           table (``spec/windows.csv``)                    chain, records and exclusions added /
                                                                           removed / changed: each only as the new
                                                                           row's rule makes it (``WindowCheck``)
text-only                  any                                             text
=========================  ==============================================  ===========================================

Status is only ``use`` or ``excluded``: the aspect ``to_excluded`` is a status change into ``excluded``, ``status``
any other. The window category allows only the first; a record that leaves ``excluded`` needs a named data set.
The window categories check each change against the new build's window row (``WindowCheck``), never against the
base's table: angular sectors change only status (into excluded inside W_ang outside its band) and the band mark;
integral sectors lose points only below the write cut or in a firm part, and their selection, regions and chain
change only as the row makes them. The per-point arrays (``data.flag``, ``x_err``, ``energy_resolution``, ...)
follow the points; ``flag`` is ``data.flag`` and ``flag_notes`` only. Text is the free-text fields only
(``TEXT_KEYS``); units, quantity, projectile, target, frame and flag labels are data. Anything else is
uncategorised.

The report lists the allowed data sets under which no change fell (an expected change that did not happen).

The window tables are read with ``nn_corpora.windows`` (``read_windows``: ``windows.parse``); the write cut is
``windows.Windows.write_from``.
"""
from __future__ import annotations

import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from .. import windows
from . import band as B
from . import common as R

# --------------------------------------------------------------------------------------------------------------------
# the window table
# --------------------------------------------------------------------------------------------------------------------

def projectile(p: str) -> str:
    """``n`` or ``p`` from ``neutron`` / ``n`` / ``proton`` / ``p``."""
    p = str(p).strip().lower()
    if p in ("n", "neutron"):
        return "n"
    if p in ("p", "proton"):
        return "p"
    raise ValueError(f"not a projectile: {p!r}")


def read_windows(path: Path) -> dict:
    """{(corpus, stem, n|p): ``windows.Windows``} of a window table (``nn_corpora.windows.parse``: the one reader,
    checked); {} when the file does not exist (a build before the table)."""
    from .. import windows

    path = Path(path)
    return dict(windows.parse(path).rows) if path.exists() else {}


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
    #: the subentries its flag table splits into runs (``nn_corpora.flags``; ``spec/flags.csv`` beside ``data/``)
    flags: frozenset = frozenset()


def read_flags(path: Path) -> frozenset:
    """The subentries a flag table splits (``flags.split_subentries``); empty when the file does not exist."""
    from .. import flags

    path = Path(path)
    return frozenset(flags.split_subentries(flags.parse(path))) if path.exists() else frozenset()


def _r9(v):
    return None if v is None else round(float(v), 9)


def record_identity(corpus: str, sector: str, stem_: str, rec: dict) -> tuple:
    """(corpus, sector, file, subentry, pointer, energy, excitation energy, type, run)."""
    return (corpus, sector, stem_, str(rec.get("EXFORAccessionNumber", "")), str(rec.get("pointer") or ""),
            _r9(rec.get("energy")), _r9(rec.get("ex_energy")), str(rec.get("type", "")), str(rec.get("run") or ""))


def exclusion_identity(corpus: str, sector: str, e: dict) -> tuple:
    return (corpus, sector, str(e.get("subentry") or ""), str(e.get("entry") or ""), str(e.get("pointer") or ""),
            str(e.get("target") or ""), str(e.get("projectile") or ""), str(e.get("quantity") or e.get("type") or ""),
            _r9(e.get("energy")), tuple(_r9(x) for x in e.get("energies") or ()), _r9(e.get("ex_energy")),
            str(e.get("run") or ""))


def load_build(root: Path, windows: Path | None = None) -> Build:
    """Read ``root`` (a ``data/`` tree); ``windows``: its window table (default ``root/../spec/windows.csv``)."""
    root = Path(root)
    b = Build(root, windows=read_windows(windows if windows is not None else root.parent / "spec" / "windows.csv"),
              flags=read_flags(root.parent / "spec" / "flags.csv"))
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

ASPECTS = ("added", "removed", "points", "values", "errors", "order", "norm", "shape", "flag", "status", "to_excluded",
           "band", "selection", "chain", "norm_groups", "other", "text", "excl_added", "excl_removed", "excl_changed")
#: the shared-normalisation fields (``nn_corpora.norm_groups``); on an angular record their change is ``norm_groups``
_NORM_GROUP_FIELDS = ("norm_group", "normalization_components")
_POINT_KEYS = ("x", "y", "y_err")
_NORM = "systematic_normalization_error"
_FLAG = "flag"                 #: ``data.flag``: the FLAG column's per-point values
_FLAG_NOTES = "flag_notes"     #: the record's FLAG notes (top level)
_SELECTION_KEYS = ("selection", "regions")
#: the normalisation components derived from the set's energies (a tabulated shape mode: its energies and profile):
#: they follow the points (aspect ``shape``)
_SHAPE_FIELDS = ("E_MeV", "fraction_profile", "fraction")
#: the free-text fields: a string under one of these keys (or in a list under one) is text; every other string
#: (units, quantity, type, projectile, target, frame, out-of-domain label, curation flag labels, chain fields) is
#: data-bearing and compared as it is
TEXT_KEYS = frozenset({
    "reason", "reasons", "note", "notes", "source", "quote", "reference", "evidence", "sign", "model",
    "core_reason", "limit_reason", "excluded_band_reason", "default_use_reason", "set_aside_reason", "alternative_note",
    "out_of_domain_reason", "error_model", "value_frame_unresolved", "energy_resolution_source", "bin_width_source",
    "energy_per_nucleon_source", "self_shielding_corrected_by_authors", "author", "institute", "facility"})
#: lists of flags ``label: text``: the label is data-bearing, the text after it free text
FLAG_LIST_KEYS = frozenset({"flags"})
_LABEL = re.compile(r"^([a-z][a-z0-9_]*):")


def _flag_label(text) -> str:
    m = _LABEL.match(text) if isinstance(text, str) else None
    return m[1] if m else ""


def skeleton(obj, key: str | None = None):
    """The object with its free text blanked (``TEXT_KEYS``; a flag list keeps its labels): what is left are its
    numbers, booleans, data-bearing strings and structure."""
    if isinstance(obj, str):
        return "" if key in TEXT_KEYS else obj
    if isinstance(obj, dict):
        return {k: skeleton(v, k) for k, v in obj.items()}
    if isinstance(obj, list):
        if key in FLAG_LIST_KEYS:
            return [_flag_label(v) if isinstance(v, str) else skeleton(v) for v in obj]
        return [skeleton(v, key) for v in obj]
    return obj


def _strings(obj, key: str | None = None) -> list[str]:
    """The free text of an object (what ``skeleton`` blanks), in order."""
    if isinstance(obj, str):
        return [obj] if key in TEXT_KEYS or key in FLAG_LIST_KEYS else []
    if isinstance(obj, dict):
        return [s for k in sorted(obj) for s in _strings(obj[k], k)]
    if isinstance(obj, list):
        return [s for v in obj for s in _strings(v, key)]
    return []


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


def _same_value(u, v) -> bool:
    num = (int, float)
    if isinstance(u, num) and isinstance(v, num) and not isinstance(u, bool) and not isinstance(v, bool):
        return _close(float(u), float(v))
    return _same(u, v)


def align(xa, xb) -> list[tuple[int, int]]:
    """(i, j): the points of ``xa`` and ``xb`` at the same energy (in order of occurrence): the kept points."""
    by_x: dict = defaultdict(list)
    for j, v in enumerate(xb):
        by_x[_r9(v)].append(j)
    out = []
    for i, v in enumerate(xa):
        cand = by_x.get(_r9(v))
        if cand:
            out.append((i, cand.pop(0)))
    return out


def point_aspects(a: dict, b: dict) -> set[str]:
    """Aspects of the change of the points: ``order`` (same rows, other order), ``points`` (x set changed),
    ``values`` / ``errors`` (y / y_err changed at an x both have)."""
    ra, rb = _rows(a), _rows(b)
    if len(ra) == len(rb) and all(all(_close(u, v) for u, v in zip(p, q)) for p, q in zip(ra, rb)):
        return set()
    if sorted(ra, key=repr) == sorted(rb, key=repr):
        return {"order"}
    out = set()
    if Counter(_r9(r[0]) for r in ra) != Counter(_r9(r[0]) for r in rb):
        out.add("points")
    for i, j in align([r[0] for r in ra], [r[0] for r in rb]):
        if not _close(ra[i][1], rb[j][1]):
            out.add("values")
        if not _close(ra[i][2], rb[j][2]):
            out.add("errors")
    return out


def data_aspects(da: dict, db: dict) -> set[str]:
    """Aspects of a change of the ``data`` block. The per-point arrays besides x / y / y_err (``flag``, ``x_err``,
    ``energy_resolution``, ``bin_width``, ``y_err_stat``, ...) follow the points: a point removed or added takes its
    entries with it (the ``points`` aspect); a change at a kept point is ``flag`` (``data.flag``), ``errors`` (an
    error array) or ``values``. An array that appears, disappears or is not per-point in both builds: ``flag`` for
    ``data.flag``, else ``other``."""
    out = point_aspects(da, db)
    if not _close(da.get(_NORM), db.get(_NORM)):
        out.add("norm")
    xa, xb = da.get("x") or [], db.get("x") or []
    kept = align(xa, xb)
    for k in sorted((set(da) | set(db)) - {*_POINT_KEYS, _NORM}):
        u, v = da.get(k), db.get(k)
        name = "flag" if k == _FLAG else "errors" if "err" in k else "values"
        if isinstance(u, list) and isinstance(v, list) and len(u) == len(xa) and len(v) == len(xb):
            if any(not _same_value(u[i], v[j]) for i, j in kept):
                out.add(name)
        elif not _same(skeleton(u, k), skeleton(v, k)):
            out.add("flag" if k == _FLAG else "other")
    return out


def record_aspects(a: dict, b: dict) -> set[str]:
    """Aspects in which record ``a`` (base) and ``b`` (new) differ."""
    out = data_aspects(a.get("data", {}), b.get("data", {}))
    if not _same(a.get(_FLAG_NOTES), b.get(_FLAG_NOTES)):
        out.add("flag")
    ca, cb = a.get("curation") or {}, b.get("curation") or {}
    sa, sb = ca.get("status", "use"), cb.get("status", "use")
    if sa != sb:
        out.add("to_excluded" if sb == "excluded" else "status")
    if not _same(_band(a), _band(b)):
        out.add("band")
    if not _same(_selection(a), _selection(b)):
        out.add("selection")
    if not _same(skeleton(a.get("chain")), skeleton(b.get("chain"))):
        out.add("chain")
    grouped = _angular(a) or _angular(b)
    if grouped and not _same(skeleton({k: a.get(k) for k in _NORM_GROUP_FIELDS}),
                             skeleton({k: b.get(k) for k in _NORM_GROUP_FIELDS})):
        out.add("norm_groups")
    skip = _NORM_GROUP_FIELDS if grouped else ()
    other = lambda r: skeleton({k: v for k, v in r.items()  # noqa: E731
                                if k not in ("data", "curation", "chain", _FLAG_NOTES, *_SELECTION_KEYS, *skip)})
    if not _same(other(a), other(b)):
        out.add("shape" if _same(other(_unshaped(a)), other(_unshaped(b))) else "other")
    if not _same(_strings(a), _strings(b)):
        out.add("text")
    return out


def _angular(r: dict) -> bool:
    from .. import norm_groups

    return str(r.get("sector", "")).removesuffix("_direct") in norm_groups.SECTORS


def _unshaped(r: dict) -> dict:
    """The record with the energy-derived fields of its shape components blanked (``_SHAPE_FIELDS``)."""
    comps = r.get("normalization_components")
    if not isinstance(comps, list):
        return r
    return {**r, "normalization_components": [
        {k: v for k, v in c.items() if not (c.get("kind") == "shape" and k in _SHAPE_FIELDS)} if isinstance(c, dict)
        else c for c in comps]}


def _selection(r: dict) -> dict:
    """The record's selection / regions / curation block without status, reasons and band fields (skeleton)."""
    c = r.get("curation") or {}
    return skeleton({**{k: _unbanded(r.get(k), "selection") for k in _SELECTION_KEYS},
                     "curation": {k: v for k, v in c.items()
                                  if k not in ("status", "reasons") and ("curation", k) not in B.FIELDS}})


def _band(rec: dict) -> dict:
    """The record's band fields (``band.FIELDS``)."""
    return {f"{blk}.{k}": (rec.get(blk) or {}).get(k) for blk, k in B.FIELDS}


def _unbanded(block, name: str):
    """A record block without its band fields."""
    if not isinstance(block, dict):
        return block
    return {k: v for k, v in block.items() if (name, k) not in B.FIELDS}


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
    "flag split": {"added", "removed", "excl_added", "excl_removed"},
    "FLAG": {"flag", "chain"},
    "preliminary data": {"removed", "excl_added"},
    "finite-error exclusion": {"chain"} | _RECORDS,
    "new data": {"added", "excl_removed", "excl_changed", "chain"},
    "stable sort": {"order", "chain"},
    "error column": {"errors", "status", "to_excluded", "chain"} | _RECORDS,
    "S7 restore": {"added", "removed", "status", "to_excluded", "chain", "excl_added", "excl_removed", "excl_changed"},
    "newly readable (v1.4)": {"added", "excl_added", "excl_removed", "excl_changed"},
    "normalisation groups": {"norm_groups"},
    "window band": {"band"},
    "window": {"to_excluded", "selection", "points", "shape", "chain"} | _RECORDS,
    "text-only": {"text"},
}
UNCATEGORISED = "uncategorised"
FLAG_SPLIT = "flag split"
#: the categories keyed by data set (their keys come only from the allow file); the others are keyed by system
SUBENTRY_CATEGORIES = ("FLAG", "preliminary data", "finite-error exclusion", "new data", "stable sort", "error column", "S7 restore")
#: the categories keyed by EXFOR entry (keys from the allow file only)
ENTRY_CATEGORIES = ("newly readable (v1.4)",)
NEWLY_READABLE = "newly readable (v1.4)"
NORM_GROUPS = "normalisation groups"
_ENTRY = re.compile(r"^[0-9A-Z]{5}$")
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
    """The keys each category allows: systems (window, window band), EXFOR entries (newly readable) or data sets
    (the others)."""
    systems: dict[str, set] = field(default_factory=dict)
    subentries: dict[str, list] = field(default_factory=dict)
    entries: dict[str, set] = field(default_factory=dict)

    #: the subentries of the new build's flag table that split into runs (``flag split``)
    flags: frozenset = frozenset()

    def allows(self, category: str, system: tuple, sub: str, pointer: str, energies=()) -> bool:
        if category in ("text-only", NORM_GROUPS):     # no keys: the check is the rule's (``NormCheck``)
            return True
        if category == FLAG_SPLIT:
            return sub in self.flags
        if category in self.systems:
            return system in self.systems[category]
        if category in self.entries:
            return sub[:5] in self.entries[category]
        return any(k.matches(sub, pointer, energies) for k in self.subentries.get(category, ()))


def make_keys(base: Build, new: Build, allow: dict | None) -> Keys:
    """The keys of every category: the window systems are those with a row in the new build's window table (what a
    change may be is then the row's rule: ``WindowCheck``), the window-band systems those whose row has a band; the
    data sets of the other categories come from ``allow`` ({category: [key, ...]}, the gate's exact lists; nothing is
    derived from the data). The base build's table is not used: a base without one is no reason to pass a change."""
    banded = {s for s, row in new.windows.items() if row.ang_check or row.int_check}
    k = Keys(systems={"window": set(new.windows), "window band": banded},
             subentries={c: [] for c in SUBENTRY_CATEGORIES}, entries={c: set() for c in ENTRY_CATEGORIES},
             flags=new.flags)
    for cat, keys in (allow or {}).items():
        if cat not in CATEGORIES or cat in ("text-only", NORM_GROUPS, FLAG_SPLIT):
            raise KeyError(f"no category {cat!r} takes keys")
        if cat in k.systems:
            k.systems[cat] |= {(c, R.excluded_stem(t), projectile(p)) for c, t, p in keys}
        elif cat in k.entries:
            bad = [x for x in keys if not _ENTRY.match(str(x))]
            if bad:
                raise ValueError(f"not EXFOR entries ({cat}): {bad}")
            k.entries[cat] |= set(keys)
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


def categorise(aspects: set, keys: Keys, system, sub, pointer, energies=(),
               ok=lambda category, aspect: True) -> dict[str, str]:
    """aspect -> the first category (in ``CATEGORIES`` order: named data sets, then systems) that allows it for this
    system / subentry and whose check (``ok``) passes."""
    out = {}
    for a in sorted(aspects):
        out[a] = next((c for c, allowed in CATEGORIES.items()
                       if a in allowed and keys.allows(c, system, sub, pointer, energies) and ok(c, a)),
                      UNCATEGORISED)
    return out


def _rec_system(ident: tuple, rec: dict) -> tuple:
    try:
        p = projectile(rec.get("projectile", ""))
    except ValueError:
        p = ""
    return (ident[0], ident[2], p)


def _row_system(system: tuple, rec: dict) -> tuple:
    """The window row a record uses: its system's, or its element's ``_0`` row when it was measured on a natural
    sample and written as its dominant isotope (``natural_target``)."""
    if rec.get("natural_target") and system[1]:
        return (system[0], system[1].split("_")[0] + "_0", system[2])
    return system


def _excl_system(ident: tuple, e: dict) -> tuple:
    try:
        s = R.excluded_stem(e["target"]) if e.get("target") else ""
    except (ValueError, KeyError):
        s = ""
    try:
        p = projectile(e.get("projectile", ""))
    except ValueError:
        p = ""
    return (ident[0], s, p)


#: the angle-integrated sectors (``W_int``); every other sector is angular (``W_ang``; charge_exchange: the (p,n) to
#: the IAS, with the target's proton row)
INTEGRAL_SECTORS = frozenset({*windows.INTEGRAL_SECTORS, "proton_reaction_direct", "proton_reaction_inverse"})


def _inside(E, bands) -> bool:
    """``windows.in_bands`` (lo <= E < hi; a band from the floor holds every energy below its top); False for None."""
    from .. import windows

    return E is not None and windows.in_bands(float(E), bands)


def _range_inside(rng, bands) -> bool:
    from .. import decisions as D

    lo, hi = rng
    return any((blo <= D.E_FLOOR_MEV or lo >= blo - 1e-9) and hi <= bhi + 1e-9 for blo, bhi in bands)


@dataclass
class WindowCheck:
    """Whether a window or window-band change of one record / exclusion entry is what the new build's window row
    (``row``, the system's; None: no row, nothing passes) makes of it. ``written``: (corpus, sector, subentry) of every
    record of the new build.

    Angular sectors (W_ang; the window sets status only): status into excluded at an energy inside W_ang outside its
    band; the band mark inside its band. No record, exclusion entry, point, selection or chain change.

    Integral sectors (W_int):

    - points removed only below the write cut or inside a firm part above the floor (``Windows.drop_bands``); points
      added only at or above the write cut;
    - a record removed only if every point of it is so; added only if all its points are at or above the write cut
      and one lies inside W_int (a set the window now writes);
    - status into excluded only if every point lies inside W_int outside its band (nothing in the default-use range);
    - an exclusion entry added or changed only with the window's own reason (every point below the write cut, or
      inside a firm part), removed only if the new build writes the set;
    - selection only in the window's fields, each what the row makes: ``regions`` = {windows: ``Windows.to_json``,
      write_from_MeV: ``Windows.write_from``[, smooth_min_MeV]}, ``default_use_e_range_MeV`` from ``use_from`` (or
      as before), no other field;
    - chain only for a record with a point inside W_int or below the write cut (base or new);
    - band ranges inside the band.
    """
    row: object  #: ``windows.Windows`` or None
    sector: str
    written: frozenset = frozenset()

    @property
    def integral(self) -> bool:
        return self.sector in INTEGRAL_SECTORS

    def _win(self):
        return (self.row.int_, self.row.int_check) if self.integral else (self.row.ang, self.row.ang_check)

    def excluded_at(self, E) -> bool:
        """Inside the window's clear part: in W_ang / W_int, outside its band."""
        win, band = self._win()
        return _inside(E, win) and not _inside(E, band)

    def removed_ok(self, E) -> bool:
        """An integral point the window does not write: below the write cut or inside a firm part above the floor."""
        return E is not None and (E < self.row.write_from or _inside(E, self.row.drop_bands))

    def _affected(self, *recs) -> bool:
        xs = [v for r in recs if r is not None for v in (r.get("data") or {}).get("x") or [] if v is not None]
        return any(_inside(v, self.row.int_) or _inside(v, self.row.int_check) or v < self.row.write_from for v in xs)

    def _row_steps(self, a: dict, b: dict) -> bool:
        """Every chain step that differs is a window / band-drop step of this row (the cut or a firm part): the
        row's steps, even where they removed only points the record never kept."""
        ca, cb = a.get("chain") or [], b.get("chain") or []
        if len(ca) != len(cb):
            return False
        cut, drops = self.row.write_from, [list(d) for d in self.row.drop_bands]
        for u, v in zip(ca, cb):
            if _same(skeleton(u), skeleton(v)):
                continue
            if not ((v.get("op") == "drop" and v.get("kind") == "band" and v.get("band") in drops)
                    or (v.get("op") == "window" and v.get("lo") == cut)) or u.get("op") != v.get("op"):
                return False
        return True

    def _points_changed(self, a: dict, b: dict) -> bool:
        xs = lambda r: Counter(_r9(v) for v in (r.get("data") or {}).get("x") or [])  # noqa: E731
        return xs(a) != xs(b)

    def _selection_ok(self, a: dict, b: dict) -> bool:
        from .. import decisions as D

        sa, sb = _selection(a), _selection(b)
        ra, rb = sa.pop("regions") or {}, sb.pop("regions") or {}
        sel_a, sel_b = dict(sa.pop("selection") or {}), dict(sb.pop("selection") or {})
        for sel in (sel_a, sel_b):      # remarks (text): the window's remark comes and goes with the row
            sel.pop("reasons", None)
        if self._points_changed(a, b):  # the record's strata count its points
            for c in (sa["curation"], sb["curation"]):
                c.pop("stratum", None)
        if not _same(sa, sb):           # the curation block (flags, core, group, stratum): not the window's
            return False
        rng = "default_use_e_range_MeV"
        lo_a, lo_b = (sel_a.pop(rng, None) or [None, None]), (sel_b.pop(rng, None) or [None, None])
        if not _same(sel_a, sel_b):
            return False
        if not _same(lo_a, lo_b) and (lo_b[1] != lo_a[1] or lo_b[0] not in (self.row.use_from, lo_a[0])):
            return False
        if _same(ra, rb):
            return True
        # the write cut: the row's, or a higher one the record's own chain makes (the hold-out's start)
        cuts = {self.row.write_from} | {float(st["lo"]) for st in b.get("chain") or []
                                         if st.get("op") == "window" and st.get("lo") is not None}
        rest = {k: v for k, v in rb.items() if k not in ("smooth_min_MeV", "write_from_MeV")}
        return (rest == {"windows": skeleton(self.row.to_json())} and rb.get("write_from_MeV") in cuts
                and ("smooth_min_MeV" not in rb or rb["smooth_min_MeV"] in (
                    ra.get("smooth_min_MeV"), rb.get("write_from_MeV"), D.SMOOTH_MIN_DEFAULT.get(self.row.corpus))))

    def record(self, a: dict | None, b: dict | None):
        def ok(category: str, aspect: str) -> bool:
            if category not in ("window", "window band"):
                return True
            if self.row is None:
                return False
            rec = b if b is not None else a
            E = rec.get("energy")
            xs = lambda r: [v for v in (r.get("data") or {}).get("x") or [] if v is not None]  # noqa: E731
            if aspect == "band":
                mark, rngs = B.angular_band(b or {}), B.ranges(b or {})
                if self.integral:
                    return all(_range_inside(r, self.row.int_check) for r in rngs) and not mark
                if not mark:
                    return not _inside(E, self.row.ang_check)
                return _inside(E, self.row.ang_check) and all(_range_inside(r, self.row.ang_check) for r in rngs)
            if not self.integral:
                return aspect == "to_excluded" and self.excluded_at(E)
            if aspect == "to_excluded":
                return bool(xs(rec)) and all(self.excluded_at(v) for v in xs(rec))
            if aspect == "removed":
                return bool(xs(a)) and all(self.removed_ok(v) for v in xs(a))
            if aspect == "added":
                return bool(xs(b)) and all(v >= self.row.write_from for v in xs(b)) and any(
                    _inside(v, self.row.int_) for v in xs(b))
            if aspect == "points":
                if a is None or b is None:
                    return False
                ca, cb = Counter(_r9(v) for v in xs(a)), Counter(_r9(v) for v in xs(b))
                return (all(self.removed_ok(v) for v in (ca - cb).elements())
                        and all(v >= self.row.write_from for v in (cb - ca).elements()))
            if aspect == "selection":
                return a is not None and b is not None and self._selection_ok(a, b)
            if aspect == "chain":
                return self._affected(a, b) or (a is not None and b is not None and self._row_steps(a, b))
            if aspect == "shape":   # the shape mode's energies follow the points the window removed
                return a is not None and b is not None and self._points_changed(a, b) and ok("window", "points")
            return False
        return ok

    def exclusion(self, a: dict | None, b: dict | None, corpus: str, sub: str):
        def ok(category: str, aspect: str) -> bool:
            if category != "window":
                return True
            if self.row is None or not self.integral:
                return False
            if aspect == "excl_removed":
                return (corpus, self.sector, sub) in self.written
            if aspect in ("excl_added", "excl_changed"):
                return self.window_reason(_reason(b))
            return False
        return ok

    def window_reason(self, reason: str) -> bool:
        """The integral window's own reason for leaving a whole set out (``integral_curate._integral_window``)."""
        heads = [f"every point below {self.row.write_from:.4g} MeV ("]
        heads += [f"every point inside {lo:g}-{hi:g} MeV (" for lo, hi in self.row.drop_bands]
        return any(reason.startswith(h) for h in heads)


def _reason(e: dict | None) -> str:
    return str(((e or {}).get("chain") or [{}])[-1].get("reason", ""))


#: a read-stage reason that an entry did not parse
READ_FAILURES = ("does not parse", "could not broadcast", "Ambiguous")


def _corpus_of(corpus: str) -> str:
    """The corpus a derived (evaluated) corpus reads its entries in."""
    return corpus.removesuffix("_evaluated")


def read_failure(corpus: str, e: dict) -> bool:
    """An exclusion entry that says its EXFOR entry did not parse: a read-stage failure, or an entry left out as a
    whole by an ELM register (``exclusions.entry_level``: written only for an entry that did not parse)."""
    last = ((e or {}).get("chain") or [{}])[-1]
    if last.get("stage") == "read":
        return any(t in str(last.get("reason", "")) for t in READ_FAILURES)
    return corpus in ("elm", "elm_light") and not e.get("subentry") and not last.get("stage")


def _entry(e: dict) -> str:
    return str(e.get("entry") or e.get("subentry") or "")[:5]


@dataclass
class ReadCheck:
    """Whether a change of an entry the base could not read is what reading it does (``newly readable (v1.4)``):
    the base build has a read failure (``read_failure``) for the entry in the corpus; a record is added with status
    excluded (a record in use needs a ``new data`` key); an exclusion entry is added or changed with a reason not of
    the read stage; one is removed if it is the read failure, or the new build states its reason for the same entry,
    target and projectile in the sector (the same exclusion regrouped: an entry-level one by subentry, or by other
    energies)."""
    failed: frozenset = frozenset()   #: (corpus, entry) with a read failure in the base build
    stated: frozenset = frozenset()   #: (corpus, sector, entry, target, projectile, reason) of the new build

    @classmethod
    def of(cls, base: Build, new: Build) -> "ReadCheck":
        failed = frozenset((_corpus_of(i[0]), _entry(e)) for i, e in base.exclusions.items() if read_failure(i[0], e))
        stated = frozenset((i[0], i[1], _entry(e), str(e.get("target") or ""), str(e.get("projectile") or ""),
                            _reason(e)) for i, e in new.exclusions.items())
        return cls(failed, stated)

    def record(self, corpus: str, entry: str, b: dict | None):
        def ok(aspect: str) -> bool:
            return ((_corpus_of(corpus), entry) in self.failed and aspect == "added"
                    and (b.get("curation") or {}).get("status") == "excluded")
        return ok

    def exclusion(self, corpus: str, sector: str, a: dict | None, b: dict | None):
        def ok(aspect: str) -> bool:
            e = b if b is not None else a
            if (_corpus_of(corpus), _entry(e)) not in self.failed:
                return False
            if aspect in ("excl_added", "excl_changed"):
                return _stage(b) != "read"
            if aspect == "excl_removed":
                return read_failure(corpus, a) or (corpus, sector, _entry(a), str(a.get("target") or ""),
                                                   str(a.get("projectile") or ""), _reason(a)) in self.stated
            return False
        return ok


@dataclass
class NormCheck:
    """Whether the shared-normalisation fields of an angular record are what ``nn_corpora.norm_groups`` makes of the
    new build: every record of a unit (subentry and observable kind, ``*_direct`` copies included) carries the same
    fields; a group of one unit is named for it (the subentry, or ``subentry/kind``) with one component, its
    normalisation; a group of several is of one entry, one kind and one target (``entry/kind/target[/first
    member]``), its shared
    component the smallest of the members' normalisations, and a member's remainder component (its own name) makes
    up its own value in quadrature; a group of ``decisions.ANGULAR_NORM_GROUP`` may take any members. Whether the
    members share a reference is EXFOR's (not checked here)."""
    fields: dict = field(default_factory=dict)    #: (corpus, unit) -> {json of the fields}
    members: dict = field(default_factory=dict)   #: (corpus, group) -> {unit: normalisation}
    targets: dict = field(default_factory=dict)   #: (corpus, unit) -> its records' targets as written

    @classmethod
    def of(cls, new: Build) -> "NormCheck":
        from .. import norm_groups as NG

        fields, members, targets = defaultdict(set), defaultdict(dict), defaultdict(set)
        for ident, r in new.records.items():
            if not _angular(r) or r.get("norm_group") is None:   # a record without them is not checked here
                continue
            unit = (ident[3], NG.kind(ident[1]))
            fields[(ident[0], unit)].add(json.dumps([r.get(k) for k in _NORM_GROUP_FIELDS], sort_keys=True))
            if not ident[1].endswith("_direct"):
                n = round(float((r.get("data") or {}).get(_NORM) or 0.0), 9)
                g = members[(ident[0], r.get("norm_group"))]
                g[unit] = max(g.get(unit, 0.0), n)
                targets[(ident[0], unit)].add(str(r.get("target", "")))
        return cls(dict(fields), dict(members), dict(targets))

    def record(self, corpus: str, sector: str, b: dict | None):
        from .. import decisions as D
        from .. import norm_groups as NG

        def ok(aspect: str) -> bool:
            if aspect != "norm_groups" or b is None or not _angular(b):
                return False
            unit = (str(b.get("EXFORAccessionNumber", "")), NG.kind(sector))
            group, comps = b.get("norm_group"), b.get("normalization_components")
            if len(self.fields.get((corpus, unit), ())) != 1 or not group or not isinstance(comps, list) or not comps:
                return False
            if any(c.get("kind") != "scale" for c in comps):
                return False
            members = self.members.get((corpus, group), {})
            if unit not in members:
                return False
            norm = float((b.get("data") or {}).get(_NORM) or 0.0)
            if not math.isclose(math.hypot(*(c["fraction"] for c in comps)), norm, rel_tol=1e-6, abs_tol=1e-9):
                return False
            subs = {u[0] for u in members}
            own = unit[0] if len(self.kinds(corpus, unit[0])) == 1 else f"{unit[0]}/{unit[1]}"
            overridden = group in {g for g, _ in D.ANGULAR_NORM_GROUP.values()}
            if len(members) == 1:
                return (overridden or group == own) and len(comps) == 1 and comps[0]["group"] == group
            if not overridden:
                kinds = {u[1] for u in members}
                tgts = {"+".join(sorted(self.targets.get((corpus, u), ()))) for u in members}
                if len({x[:5] for x in subs}) != 1 or len(kinds) != 1 or len(tgts) != 1:
                    return False
                base = NG.group_name(unit[0][:5], unit[1], tgts.pop())
                if group not in (base, f"{base}/{min(subs)}"):
                    return False
            common = min(members.values())
            if comps[0]["group"] != group or not math.isclose(comps[0]["fraction"], common, rel_tol=1e-6,
                                                               abs_tol=1e-9):
                return False
            return len(comps) == 1 or (len(comps) == 2 and comps[1]["group"] == own)
        return ok

    def kinds(self, corpus: str, subentry: str) -> set:
        """The observable kinds of a subentry's units in a corpus."""
        return {u[1] for (c, _), ms in self.members.items() if c == corpus for u in ms if u[0] == subentry}


@dataclass
class SplitCheck:
    """Whether a record or exclusion entry of a subentry the flag table splits changed as the split makes it (``flag
    split``): a data set (corpus, sector, file, subentry, pointer, energy, excitation energy, type) written as one
    record in the base is written as its runs (``run``) in the new build, with the same points: the base's rows (x, y,
    y_err) are the runs' rows, and the base's count is the runs' plus the whole repeated rows the split removed (a
    ``drop`` of kind ``duplicate``). An exclusion entry is added for a run, or removed where the new build has the
    data set's runs (written or left out)."""
    groups: dict = field(default_factory=dict)   #: data set -> [base rows, new rows, repeated rows removed, runs]
    runs_of: frozenset = frozenset()             #: (corpus, sector, subentry, energy) with runs in the new build

    @staticmethod
    def _rows(r: dict) -> Counter:
        return Counter(tuple(_r9(v) for v in row) for row in _rows(r.get("data") or {}))

    @classmethod
    def of(cls, base: Build, new: Build) -> "SplitCheck":
        groups: dict = defaultdict(lambda: [Counter(), Counter(), 0, 0])
        runs_of = set()
        for ident, r in base.records.items():
            if ident[3] in new.flags:
                groups[ident[:8]][0] += cls._rows(r)
        for ident, r in new.records.items():
            if ident[3] in new.flags:
                g = groups[ident[:8]]
                g[1] += cls._rows(r)
                g[2] += sum(len(st.get("removed") or []) if isinstance(st.get("removed"), list)
                            else len(_unruns(st.get("removed"))) for st in r.get("chain") or []
                            if st.get("op") == "drop" and st.get("kind") == "duplicate")
                g[3] += bool(ident[8])
                if ident[8]:
                    runs_of.add((ident[0], ident[1], ident[3], ident[5]))
        for ident, e in new.exclusions.items():
            if ident[11]:
                for E in ident[9] or (ident[8],):
                    runs_of.add((ident[0], ident[1], ident[2] or ident[3], E))
        return cls(dict(groups), frozenset(runs_of))

    def balanced(self, ident: tuple) -> bool:
        base, new, dup, runs = self.groups.get(ident[:8], (Counter(), Counter(), 0, 0))
        return runs > 0 and set(base) == set(new) and sum(base.values()) == sum(new.values()) + dup

    def record(self, ident: tuple, b: dict | None):
        def ok(aspect: str) -> bool:
            if aspect == "added":
                return bool(ident[8]) and self.balanced(ident)
            if aspect == "removed":
                return not ident[8] and self.balanced(ident)
            return False
        return ok

    def exclusion(self, ident: tuple, a: dict | None, b: dict | None):
        def ok(aspect: str) -> bool:
            if aspect == "excl_added":
                return bool(ident[11])
            if aspect == "excl_removed":
                return not ident[11] and all((ident[0], ident[1], ident[2] or ident[3], E) in self.runs_of
                                             for E in ident[9] or (ident[8],))
            return False
        return ok


def _unruns(text) -> list:
    from ..chain import unruns

    return unruns(text) if isinstance(text, str) else []


def _both(window, read, norm=lambda aspect: False, split=lambda aspect: False):
    """One check for ``categorise``: the read check for newly readable, the rule's for normalisation groups, the
    split's for flag split, the window check for the others."""
    def ok(category, aspect):
        if category == NEWLY_READABLE:
            return read(aspect)
        if category == NORM_GROUPS:
            return norm(aspect)
        if category == FLAG_SPLIT:
            return split(aspect)
        return window(category, aspect)
    return ok


def compare(base: Build, new: Build, keys: Keys) -> list[Change]:
    """Every record and exclusion entry that differs between the builds, with its aspects and categories."""
    out = []
    written = frozenset((i[0], i[1], i[3]) for i in new.records)
    reads = ReadCheck.of(base, new)
    norms = NormCheck.of(new)
    splits = SplitCheck.of(base, new)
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
        ok = _both(WindowCheck(new.windows.get(_row_system(system, rec)), ident[1], written).record(a, b),
                   reads.record(ident[0], ident[3][:5], b), norms.record(ident[0], ident[1], b),
                   splits.record(ident, b))
        out.append(Change("record", ident[0], ident[1], system, ident[3], ident[4], ident[5], (ident[5],), asp,
                          categorise(asp, keys, system, ident[3], ident[4], (ident[5],), ok), npts, "use" in st))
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
        ok = _both(WindowCheck(new.windows.get(system), ident[1], written).exclusion(a, b, ident[0], sub),
                   reads.exclusion(ident[0], ident[1], a, b), split=splits.exclusion(ident, a, b))
        out.append(Change("exclusion", ident[0], ident[1], system, sub, ident[4], ident[8], energies, asp,
                          categorise(asp, keys, system, sub, ident[4], energies, ok), int(e.get("count", 1))))
    return out


# --------------------------------------------------------------------------------------------------------------------
# the report (a log, never data)
# --------------------------------------------------------------------------------------------------------------------

def _fmt_system(s: tuple) -> str:
    return f"{s[0]} {s[1] or '?'} ({s[2] or '?'})"


#: the window fields of ``windows.Windows`` the report prints
BAND_FIELDS = ("ang", "int_", "ang_check", "int_check")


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
             "; " + "; ".join(f"{c} {len(keys.entries.get(c, ()))} entries" for c in ENTRY_CATEGORIES) +
             f"; {FLAG_SPLIT} {len(keys.flags)} subentries" +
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
            bt = lambda r, c: windows.fmt(getattr(r, c)) if r else "no row"  # noqa: E731
            lines.append("windows: " + "; ".join(f"W_{c.rstrip('_')} {bt(old, c)} -> {bt(nw, c)}" for c in BAND_FIELDS
                                                  if bt(old, c) != bt(nw, c) or c in ("ang", "int_")))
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


def to_json(changes: list[Change], base_label: str = "base", new_label: str = "new") -> dict:
    """The changes as JSON (a log, never data): what ``review.producers.gate`` turns into review items."""
    return {"base": base_label, "new": new_label,
            "changes": [dict(kind=c.kind, corpus=c.corpus, sector=c.sector, system=list(c.system), sub=c.sub,
                             pointer=c.pointer, energy=c.energy, aspects=sorted(c.aspects),
                             categories=dict(sorted(c.categories.items())), points=c.points, training=c.training)
                        for c in changes]}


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
