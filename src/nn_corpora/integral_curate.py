"""Curation of the ELM angle-integrated sectors from scratch: sigma_tot(n), sigma_R(p), sigma_R(p) in inverse kinematics.

The ELM-notebook route (design ``docs/ELM_INTEGRAL_CURATION_DESIGN.md``): an EXFOR query over every ELM and ELM-light
target and its natural element (and, for the inverse sector, every rare-isotope beam on hydrogen in
``elm_integral.INVERSE_ENTRIES``), then the judgements of :mod:`nn_corpora.elm_integral` applied in order, each one
reported. The functions are re-exported by :mod:`nn_corpora.elm_curate`; the notebooks
``notebooks/elm/{neutron_total,proton_reaction,proton_reaction_inverse}.ipynb`` call them.

Order (one ``IntegralResult`` collects what each step did):

1. ``query_integral`` / ``query_inverse``: candidate subentries from the EXFOR index (forward codes N,TOT; P,NON,
   P,R, P,ABS, P,INT; inverse 1-H-1(beam,NON|R|ABS|INT)), each data set read from x4i3 (one per pointer), screened
   by reaction and quantity (only SIG and SIG,,EXP), parsed with *every* error column kept and labelled.
2. ``apply_exclusions``: ``elm_integral.EXCLUDED`` and targets the ELM evaluation excludes.
3. ``classify_errors``: each column gets a role (stat, sys_point, total, norm, norm_component, component, reader),
   from the label, the ERR-ANALYS text and ``elm_integral.ERROR_ROLES``; the per-point error, statistical part,
   per-point systematic and normalisation follow, with a one-line ``error_model``.
4. ``average_pointers``: ``elm_integral.POINTER_AVERAGE``.
5. ``assign_composition``: the ``composition`` block (design 7.1) from EXFOR SAMPLE / ENR= codes, or natural
   abundances (periodictable: CIAAW abundances, AME2020 masses).
6. ``to_records``: units b and lab MeV (inverse: the equal-velocity proton energy, with the energy per nucleon kept),
   sorted, energy window, point cuts, regions (sigma_tot), normalisation group, serialised.

No value is rescaled. Nothing is dropped without a reason in the result.
"""
from __future__ import annotations

import re
import sqlite3
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from . import elm_integral as D
from . import errors, serialize, x4text

M_PROTON = 938.27208816  # MeV (CODATA 2018)
U_MEV = 931.49410242  # MeV per u
M_ELECTRON = 0.51099895  # MeV

# ---------------------------------------------------------------------------
# Containers
# ---------------------------------------------------------------------------


@dataclass(eq=False)
class IntegralSet:
    """One EXFOR data set (subentry, pointer) on its way to a record."""

    sector: str
    entry: str
    subentry: str
    pointer: str
    #: EXFOR's target (forward; A = 0 natural) or the beam nucleus (inverse)
    nucleus: tuple[int, int]
    reaction: str
    quantity: tuple[str, ...]
    kinematics: str = "forward"
    x: np.ndarray | None = None  # MeV (forward) or MeV per nucleon (inverse)
    x_err: np.ndarray | None = None
    y: np.ndarray | None = None  # b
    #: [(label, values in b, blank mask)] in EXFOR column order
    columns: list = field(default_factory=list)
    roles: dict = field(default_factory=dict)
    energy_resolution: np.ndarray | None = None  # half width, MeV
    energy_resolution_source: str | None = None
    bin_width: np.ndarray | None = None  # full width, MeV
    bin_width_source: str | None = None
    sample: str = ""
    status: str = ""
    history: str = ""
    err_analys: dict = field(default_factory=dict)
    err_analys_text: str = ""
    citation: str = ""
    author: str = ""
    year: str = ""
    institute: str = ""
    facility: str = ""
    # filled by classify_errors
    y_err: np.ndarray | None = None
    y_err_stat: np.ndarray | None = None
    y_err_sys_point: np.ndarray | None = None
    norm_err: float | None = None
    norm_err_source: str = ""
    error_model: str = ""
    digitized: bool = False
    # filled by assign_composition
    composition: dict | None = None
    file_target: tuple[int, int] | None = None
    natural_target: bool = False
    notes: list = field(default_factory=list)

    @property
    def key(self) -> str:
        return self.subentry + (f"#{self.pointer}" if self.pointer else "")

    @property
    def n(self) -> int:
        return 0 if self.x is None else int(self.x.size)

    def select(self, keep: np.ndarray) -> None:
        keep = np.asarray(keep, bool)
        for attr in ("x", "x_err", "y", "energy_resolution", "bin_width", "y_err", "y_err_stat", "y_err_sys_point"):
            v = getattr(self, attr)
            if v is not None:
                setattr(self, attr, np.asarray(v)[keep])
        self.columns = [(lab, v[keep], b[keep]) for lab, v, b in self.columns]


@dataclass
class IntegralResult:
    sector: str
    sets: list[IntegralSet] = field(default_factory=list)
    #: (subentry#pointer, target, reason) for index rows not taken (quantity, reaction, target, energy units, ...)
    screened: list[tuple[str, str, str]] = field(default_factory=list)
    excluded: list[str] = field(default_factory=list)
    dropped: list[str] = field(default_factory=list)
    repaired: list[str] = field(default_factory=list)
    flagged: list[str] = field(default_factory=list)
    records: list[serialize.Record] = field(default_factory=list)
    bibtex: dict = field(default_factory=dict)

    def summary(self) -> str:
        n_pts = sum(len(r.payload["data"]["x"]) for r in self.records)
        lines = [f"{self.sector}: {len(self.records)} records, {n_pts} points, "
                 f"{len({r.target for r in self.records})} files; {len(self.screened)} index rows screened, "
                 f"{len(self.excluded)} excluded, {len(self.dropped)} dropped"]
        for label, items in (("excluded", self.excluded), ("dropped", self.dropped), ("repaired", self.repaired),
                             ("flagged", self.flagged)):
            if items:
                lines.append(f"  {label} ({len(items)})")
                lines.extend(f"    {i}" for i in items)
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# 1. Query
# ---------------------------------------------------------------------------


def _index() -> sqlite3.Connection:
    return sqlite3.connect(Path(x4text.x4_dir()).parent / "index.tbl")


def _code(A: int, Z: int) -> str:
    import periodictable

    return f"{periodictable.elements[Z].symbol.upper()}-{A}"


def _label(t: tuple[int, int]) -> str:
    return serialize.target_filename(tuple(t))


def index_candidates(sector: str, targets) -> dict[tuple[str, str], dict]:
    """{(subentry, pointer): info} from the EXFOR index for a forward sector, plus compound-target codes of the same
    elements (screened later with a reason)."""
    proj, reactions = D.FORWARD_REACTIONS[sector]
    db = _index()
    out: dict[tuple[str, str], dict] = {}
    for t in targets:
        code = _code(*t)
        for rx in reactions:
            for sub, ptr, q in db.execute("select distinct subent, pointer, quantity from theworks where projectile=? "
                                          "and target=? and reaction=?", (proj, code, rx)):
                out.setdefault((sub, ptr.strip()), dict(target=tuple(t), reaction=rx, index_quantity=q))
    # compound / chemical target codes of the same elements (e.g. SI-OXI): not the element (exfor_tools X6)
    elements = {_code(0, Z).split("-")[0] for (_, Z) in targets}
    for el in elements:
        for sub, ptr, rx, tg, q in db.execute("select distinct subent, pointer, reaction, target, quantity from theworks "
                                              "where projectile=? and target like ?", (proj, f"{el}-%")):
            suffix = tg.split("-", 1)[1]
            if rx in reactions and not suffix.isdigit():
                out.setdefault((sub, ptr.strip()), dict(target=None, reaction=rx, index_quantity=q, compound=tg))
    return out


def inverse_candidates() -> dict[tuple[str, str], dict]:
    """{(subentry, pointer): info} for heavy beams (A >= 9) on hydrogen, any reaction-like code (TCC listed)."""
    db = _index()
    out = {}
    for sub, ptr, rx, pj, q in db.execute(
            "select distinct subent, pointer, reaction, projectile, quantity from theworks where target in "
            "('H-1','H-0') and (reaction like '%,NON' or reaction like '%,R' or reaction like '%,ABS' or reaction "
            "like '%,INT' or reaction like '%,TOT' or reaction like '%,TCC')"):
        m = re.match(r"(\d+)-([A-Z]+)-(\d+)$", pj)
        if not m or int(m.group(3)) < 9:
            continue
        out.setdefault((sub, ptr.strip()), dict(target=(int(m.group(3)), int(m.group(1))), reaction=rx,
                                                index_quantity=q))
    return out


def _data_set(entry: str, subentry: str, pointer: str):
    for key, ds in errors.entry_data_sets(entry).items():
        if key[1] == subentry and key[2].strip() == pointer:
            return ds
    return None


def _members(ds) -> list:
    from exfor_tools.reaction import candidate_reactions

    return candidate_reactions(ds)


def _AZ(particle) -> tuple[int, int]:
    A, Z = particle.getA(), particle.getZ()
    return (0, Z) if A in (0, -3000) else (A, Z)


def _match_member(ds, sector: str, nucleus: tuple[int, int]):
    """(member, process) of the data set's reaction that is this sector's reaction on this nucleus, else (None, why)."""
    members = _members(ds)
    if not members:
        return None, "a reaction combination (ratio, sum), not one reaction"
    for r in members:
        if type(r.targ).__name__ == "X4ChemicalCompound":
            continue
        try:
            targ, proj = _AZ(r.targ), _AZ(r.proj)
        except Exception:  # noqa: BLE001
            continue
        prod = r.products[0] if r.products else None
        process = prod.upper() if isinstance(prod, str) else None
        if sector == "proton_reaction_inverse":
            if targ in ((1, 1), (0, 1)) and proj == tuple(nucleus):
                return (r, process), ""
        else:
            want = (1, 0) if sector == "neutron_total" else (1, 1)
            if proj == want and targ == tuple(nucleus):
                return (r, process), ""
    return None, "no reaction member on this target and projectile"


def _quantity(member) -> tuple[str, ...]:
    q = [str(x) for x in (getattr(member, "quantity", None) or []) if str(x)]
    return tuple(q)


def _quantity_reason(q: tuple[str, ...]) -> str | None:
    if q in D.ACCEPTED_QUANTITIES:
        return None
    for mod in q:
        for key, why in D.QUANTITY_REASONS.items():
            if key in mod.split("/"):
                return f"quantity {','.join(q)}: {why}"
    return f"quantity {','.join(q)}: not the measured cross section (only SIG and SIG,,EXP are taken)"


#: EXFOR data-error labels (errors of the data column; MISC-ERR, TEMP-ERR, ANG-ERR and EN-* are other columns')
_DATA_ERR = re.compile(r"^([+-]?DATA-ERR\d*|[+-]?ERR-T|ERR-S|ERR-SYS|ERR-DIG|ERR-\d+)$")
_EN_UNITS = {"EV": 1e-6, "KEV": 1e-3, "MEV": 1.0, "GEV": 1e3, "MILLI-EV": 1e-9}


def _bib(entry: str, subentry: str) -> dict:
    subs = x4text.subentries(entry)
    common = x4text.bib_fields(subs.get(f"{entry}001", ()))
    own = x4text.bib_fields(subs.get(subentry, ()))
    raw_ea = " ".join(" ".join(x4text.bib_lines(subs.get(k, ())).get("ERR-ANALYS", []))
                      for k in (f"{entry}001", subentry))
    return {"common": common, "own": own, "err_analys_text": re.sub(r"\s+", " ", raw_ea).strip()}


def _first_author(text: str) -> str:
    m = re.match(r"\(?\s*([^,)]+)", text or "")
    return m.group(1).strip() if m else ""


def _year(reference: str) -> str:
    m = re.search(r",(\d{2})(\d{2})(\d{2})?\)?\s*$", reference or "") or re.search(r",(\d{4})\d*\)", reference or "")
    if not m:
        return ""
    g = m.group(1)
    if len(g) == 4:
        return g
    yy = int(g)
    return str(1900 + yy if yy > 30 else 2000 + yy)


def _energy_columns(ds, x_mev: np.ndarray):
    """(resolution half width, label) and (bin full width, label) per point from the raw EN-RSL / EN-RES / EN-MIN /
    EN-MAX columns, in MeV (forward kinematics only)."""
    labels, units = list(ds.labels), [str(u).upper() for u in ds.units]

    def col(i):
        u = units[i]
        v = np.array([np.nan if r[i] is None else float(r[i]) for r in ds.data])
        if u == "PER-CENT":
            return None  # relative to EN; handled by caller
        return v * _EN_UNITS[u] if u in _EN_UNITS else None

    res, res_lab = None, None
    for lab, factor in (("EN-RSL-HW", 1.0), ("EN-RSL", 0.5), ("EN-RSL-FW", 0.5), ("EN-RES", 0.5)):
        if lab in labels:
            i = labels.index(lab)
            if units[i] == "PER-CENT":
                en = labels.index("EN") if "EN" in labels else None
                if en is None:
                    continue
                e = np.array([np.nan if r[en] is None else float(r[en]) for r in ds.data]) * _EN_UNITS.get(units[en], np.nan)
                v = e * np.array([np.nan if r[i] is None else float(r[i]) for r in ds.data]) / 100.0
            else:
                v = col(i)
            if v is not None:
                res, res_lab = factor * v, f"{lab}{' (full width, halved)' if factor != 1.0 else ' (half width)'}"
                break
    width, width_lab = None, None
    if "EN-MIN" in labels and "EN-MAX" in labels:
        lo, hi = col(labels.index("EN-MIN")), col(labels.index("EN-MAX"))
        if lo is not None and hi is not None:
            width, width_lab = hi - lo, "EN-MAX - EN-MIN"
    return res, res_lab, width, width_lab


def read_set(sector: str, entry: str, subentry: str, pointer: str, nucleus, reaction: str,
             result: IntegralResult) -> IntegralSet | None:
    """Read one data set from x4i3 with every data-error column, or record why not."""
    from exfor_tools.parsing import parse_energy_dependent_xs, parse_inc_energy

    key = subentry + (f"#{pointer}" if pointer else "")
    tlabel = "?" if nucleus is None else _label(nucleus)
    try:
        ds = _data_set(entry, subentry, pointer)
    except errors.EntryUnavailable as exc:
        result.screened.append((key, tlabel, f"entry not readable by x4i3: {exc}"))
        return None
    if ds is None:
        result.screened.append((key, tlabel, "index row with no x4i3 data set under this (subentry, pointer) "
                                             "(design issue X10)"))
        return None
    match, why = _match_member(ds, sector, nucleus)
    if match is None:
        result.screened.append((key, tlabel, why))
        return None
    member, process = match
    if process not in D.CURATED_PROCESSES[sector]:
        result.screened.append((key, tlabel, f"reaction {reaction}: process {process} is not curated "
                                             "(P,TOT: widths/attenuation; TCC: charge-changing)"))
        return None
    q = _quantity(member)
    why = _quantity_reason(q)
    if why is not None and subentry in D.QUANTITY_EXCEPTIONS:
        why = None
    if why is not None:
        result.screened.append((key, tlabel, why))
        return None
    labels = list(ds.labels)
    err_labels = [lab for lab in labels if _DATA_ERR.match(lab)]
    try:
        x, x_err, x_units = parse_inc_energy(ds)
        y, errs, _ = parse_energy_dependent_xs(ds, data_error_columns=err_labels)
    except Exception as exc:  # noqa: BLE001 - reported, not raised
        result.screened.append((key, tlabel, f"parse failed: {type(exc).__name__}: {exc}"))
        return None
    want_units = "MEV/A" if sector == "proton_reaction_inverse" else "MeV"
    if x_units != want_units:
        result.screened.append((key, tlabel, f"incident energy in {x_units!r}, expected {want_units}"))
        return None
    x, x_err, y = (np.asarray(a, dtype=float) for a in (x, x_err, y))
    # blank cells of each error column (x4i3 reads them as 0): from the raw table, occurrence by occurrence
    columns, seen = [], {}
    for lab, v in zip(err_labels, errs):
        occ = seen.get(lab, 0)
        seen[lab] = occ + 1
        idx = [i for i, l in enumerate(labels) if l == lab][occ]
        blank = np.array([r[idx] is None for r in ds.data])
        columns.append((lab, np.abs(np.asarray(v, dtype=float)), blank))
    s = IntegralSet(sector=sector, entry=entry, subentry=subentry, pointer=pointer, nucleus=tuple(nucleus),
                    reaction=reaction, quantity=q, kinematics="inverse" if sector.endswith("inverse") else "forward",
                    x=x, x_err=x_err, y=y, columns=columns)
    if s.kinematics == "forward":
        res, res_lab, width, width_lab = _energy_columns(ds, x)
        s.energy_resolution, s.energy_resolution_source = res, res_lab
        s.bin_width, s.bin_width_source = width, width_lab
    bib = _bib(entry, subentry)
    s.sample = " ".join(t for t in (bib["common"].get("SAMPLE", ""), bib["own"].get("SAMPLE", "")) if t)
    s.status = " ".join(t for t in (bib["common"].get("STATUS", ""), bib["own"].get("STATUS", "")) if t)
    s.history = " ".join(t for t in (bib["common"].get("HISTORY", ""), bib["own"].get("HISTORY", "")) if t)
    s.err_analys = x4text.err_analys(subentry)
    s.err_analys_text = bib["err_analys_text"]
    s.author = _first_author(bib["common"].get("AUTHOR", ""))
    s.year = _year(bib["common"].get("REFERENCE", ""))
    s.institute = bib["common"].get("INSTITUTE", "")
    s.facility = bib["common"].get("FACILITY", "")
    s.citation = _citation(entry)
    if subentry in D.QUANTITY_EXCEPTIONS:
        s.notes.append(f"quantity {','.join(q)} taken: {D.QUANTITY_EXCEPTIONS[subentry]}")
    return s


@lru_cache(maxsize=None)
def _meta(entry: str):
    from exfor_tools.db import __EXFOR_DB__

    try:
        sub = __EXFOR_DB__.retrieve(ENTRY=entry)[entry][entry + "001"]
        return sub["BIB"].meta(entry + "001")
    except Exception:  # noqa: BLE001
        return None


def _citation(entry: str) -> str:
    m = _meta(entry)
    try:
        return m.citation() if m is not None else ""
    except Exception:  # noqa: BLE001
        return ""


def bibtex(entry: str) -> str | None:
    from exfor_tools.bibtex import bibtex_article_from_x4bibmetadata

    m = _meta(entry)
    try:
        return bibtex_article_from_x4bibmetadata(m) if m is not None else None
    except Exception:  # noqa: BLE001
        return None


def query_integral(sector: str, targets=None, result: IntegralResult | None = None) -> IntegralResult:
    """Every candidate data set of a forward sector on the ELM / ELM-light targets and their natural elements."""
    result = result or IntegralResult(sector)
    targets = list(targets or D.query_targets())
    for (sub, ptr), info in sorted(index_candidates(sector, targets).items()):
        if info.get("target") is None:
            result.screened.append((sub + (f"#{ptr}" if ptr else ""), info["compound"],
                                    f"compound/chemical target code {info['compound']} (e.g. SiO2), not the element"))
            continue
        s = read_set(sector, sub[:5], sub, ptr, info["target"], info["reaction"], result)
        if s is not None:
            result.sets.append(s)
    return result


def query_inverse(result: IntegralResult | None = None) -> IntegralResult:
    """Every inverse-kinematics data set (beam on hydrogen) of the entries in elm_integral.INVERSE_ENTRIES; the other
    index rows are screened with the reason."""
    result = result or IntegralResult("proton_reaction_inverse")
    for (sub, ptr), info in sorted(inverse_candidates().items()):
        key = sub + (f"#{ptr}" if ptr else "")
        if sub[:5] not in D.INVERSE_ENTRIES:
            rx = info["reaction"]
            why = ("TCC: total charge-changing, not sigma_R" if rx.endswith(",TCC") else
                   "not in the inverse-kinematics scope (elm_integral.INVERSE_ENTRIES, decision 1)")
            result.screened.append((key, _label(info["target"]), why))
            continue
        s = read_set("proton_reaction_inverse", sub[:5], sub, ptr, info["target"], info["reaction"], result)
        if s is not None:
            result.sets.append(s)
    return result


# ---------------------------------------------------------------------------
# 2. Exclusions
# ---------------------------------------------------------------------------


def apply_exclusions(result: IntegralResult) -> None:
    keep, used = [], set()
    for s in result.sets:
        why = None
        for key in (s.key, s.subentry, s.entry):
            if key in D.EXCLUDED:
                why, _ = D.EXCLUDED[key], used.add(key)
                break
        if why is None and s.kinematics == "forward":
            why = D.excluded_target(s.nucleus)
        if why is not None:
            result.excluded.append(f"{s.key} ({_label(s.nucleus)}): {why}")
        else:
            keep.append(s)
    result.sets = keep


# ---------------------------------------------------------------------------
# 3. Errors
# ---------------------------------------------------------------------------

_STAT = re.compile(r"statist|counting", re.I)
_NOT_ONLY_STAT = re.compile(r"systemat|total|includ|normali|thickness|uncertaint(?:y|ies) (?:in|of|due)", re.I)


def _is_constant_relative(v: np.ndarray, y: np.ndarray, blank: np.ndarray) -> float | None:
    m = ~blank & (y != 0) & np.isfinite(y)
    if m.sum() < 1:
        return None
    rel = v[m] / np.abs(y[m])
    if m.sum() == 1:
        return None
    return float(np.median(rel)) if np.ptp(rel) <= 1e-3 * max(np.max(rel), 1e-12) + 1e-9 else None


def default_roles(s: IntegralSet) -> dict[str, str]:
    """Role of each error column from its label and ERR-ANALYS text, overridden by elm_integral.ERROR_ROLES."""
    labels = [lab for lab, _, _ in s.columns]
    has_total = any(lab in ("ERR-T", "+ERR-T", "-ERR-T") for lab in labels)
    roles: dict[str, str] = {}
    for lab, v, blank in s.columns:
        desc = s.err_analys.get(lab, "")
        if lab == "ERR-DIG" or x4text.READER.search(desc):
            role = "reader"
        elif lab in ("ERR-T", "+ERR-T", "-ERR-T"):
            role = "total"
        elif lab == "ERR-S":
            role = "stat"
        elif lab.lstrip("+-").startswith("DATA-ERR"):
            if _STAT.search(desc) and not _NOT_ONLY_STAT.search(desc):
                role = "stat"
            else:
                role = "total"
                has_total = True
        else:  # ERR-SYS, ERR-n
            const = _is_constant_relative(v, s.y, blank)
            if _STAT.search(desc) and not _NOT_ONLY_STAT.search(desc):
                role = "stat"
            elif const is not None:
                role = "norm_component" if has_total else "norm"
            else:
                role = "component" if has_total else "sys_point"
        roles[lab] = role
    for key in (s.entry, s.subentry, s.key):
        roles.update({k: r for k, r in D.ERROR_ROLES.get(key, {}).items() if k in roles})
    # a DATA-ERR that EXFOR alone carries is total; with ERR-S beside it, ERR-S is the statistical part
    return roles


_NORM_TEXT = re.compile(r"normali[sz]ation (?:uncertainty|error) (?:is |of )?(?:about |approx\.? |< ?|less than )?"
                        r"(\d+(?:\.\d+)?) ?%", re.I)


def stated_norm(s: IntegralSet) -> tuple[float, str] | None:
    """A normalisation uncertainty the subentry's ERR-ANALYS states as a number ('normalization uncertainty is <3%')."""
    m = _NORM_TEXT.search(s.err_analys_text)
    if m is None:
        return None
    return float(m.group(1)) / 100.0, f"EXFOR ERR-ANALYS ({s.subentry}): '{m.group(0)}'"


def classify_errors(result: IntegralResult) -> None:
    """Roles, per-point error, statistical part, per-point systematic, normalisation and error model of every set;
    sets with no usable per-point uncertainty are dropped, points without one are removed (each reported)."""
    keep = []
    for s in result.sets:
        why = _classify(s)
        if why is not None:
            result.dropped.append(f"{s.key} ({_label(s.nucleus)}): {why}")
            continue
        keep.append(s)
    result.sets = keep


def _hypot(arrs, n):
    if not arrs:
        return None
    return np.sqrt(np.sum([a ** 2 for a in arrs], axis=0)) if len(arrs) > 1 else arrs[0].copy()


def _classify(s: IntegralSet) -> str | None:
    # blank values: rows of another pointer of the subentry, or empty rows
    blank_y = ~np.isfinite(s.y)
    if blank_y.any():
        s.select(~blank_y)
        s.notes.append(f"removed {int(blank_y.sum())} row(s) with a blank value")
    if s.n == 0:
        return "no values"
    s.roles = default_roles(s)
    s.digitized = bool(re.search(r"CURVE", s.status)) or "reader" in s.roles.values() or \
        bool(re.search(r"digiti[sz]", s.history, re.I))
    n, y = s.n, s.y
    by_role: dict[str, list] = {r: [] for r in D.ROLES + ("component",)}
    blanks: dict[str, list] = {r: [] for r in by_role}
    asym = [c for c in s.columns if c[0] in ("+ERR-T", "-ERR-T", "+DATA-ERR", "-DATA-ERR")]
    for lab, v, blank in s.columns:
        if lab in ("-ERR-T", "-DATA-ERR"):
            continue
        if lab in ("+ERR-T", "+DATA-ERR") and len(asym) == 2:
            other = [c for c in asym if c[0] == lab.replace("+", "-")][0]
            v, blank = 0.5 * (v + other[1]), blank & other[2]
        r = s.roles[lab]
        by_role[r].append(v)
        blanks[r].append(blank)
    paper = D.PAPER_ERRORS.get(s.subentry)
    parts = []
    if paper is not None:
        rules, cite = paper
        rel = np.empty(n)
        lo = -np.inf
        for hi, frac in rules:
            rel[(s.x > lo) & (s.x <= hi)] = frac
            lo = hi
        per_point, stat = rel * np.abs(y), None
        s.roles = {lab: "ignore" for lab in s.roles}
        parts.append(f"per-point error from the paper: {cite}")
        missing = np.zeros(n, bool)
    else:
        stat = _hypot(by_role["stat"], n)
        sysp = _hypot(by_role["sys_point"], n)
        total = _hypot(by_role["total"], n)
        reader = _hypot(by_role["reader"], n)
        if total is None and stat is None and sysp is None and (by_role["norm"] or by_role["norm_component"]):
            # the only stated error is constant (e.g. 11151003: COMMON ERR-SYS 1 %; the counting error ERR-ANALYS
            # names is not tabulated): used as the per-point error, the normalisation then takes its default
            for lab, r in list(s.roles.items()):
                if r in ("norm", "norm_component"):
                    s.roles[lab] = "sys_point"
            sysp = _hypot(by_role["norm"] + by_role["norm_component"], n)
            by_role["sys_point"], blanks["sys_point"] = by_role["norm"] + by_role["norm_component"], \
                blanks["norm"] + blanks["norm_component"]
            by_role["norm"], by_role["norm_component"] = [], []
            parts.append("the only stated error is constant: used per point (no statistical error tabulated)")
        if total is None and stat is None and sysp is None:
            if reader is not None:
                return "only a reader (digitisation) error: no author uncertainty (docs/AUTHOR_UNCERTAINTIES.md)"
            return "no stated uncertainty"
        if total is not None:
            missing = np.all(blanks["total"], axis=0)
            per_point = total
            parts.append("per-point = " + " (+) ".join(l for l, r in s.roles.items() if r == "total") + " (total)")
            nc = [_is_constant_relative(v, y, b) for v, b in zip(by_role["norm_component"], blanks["norm_component"])]
            if nc and all(c is not None for c in nc):
                ncrel = float(np.sqrt(np.sum(np.square(nc))))
                names = ", ".join(l for l, r in s.roles.items() if r == "norm_component")
                inside = (ncrel * np.abs(y) < total) | missing
                if inside.all():
                    per_point = np.sqrt(np.maximum(total ** 2 - (ncrel * y) ** 2,
                                                   (stat if stat is not None else 0.0 * total) ** 2))
                    parts.append(f"constant component(s) {names} ({100 * ncrel:.2g} %) removed in quadrature into the "
                                 "normalisation")
                else:
                    # the constant columns exceed the total somewhere (O0341003: 4.5 % > ERR-T at 6 of 17 points):
                    # the total does not contain them; they are the normalisation, the total stays per point
                    parts.append(f"constant component(s) {names} ({100 * ncrel:.2g} %) exceed the total at "
                                 f"{int((~inside).sum())} point(s), so are not part of it: normalisation, total "
                                 "unchanged")
        else:
            cols = [a for a in (stat, sysp, reader) if a is not None]
            per_point = _hypot(cols, n)
            missing = np.all(blanks["stat"] + blanks["sys_point"] + blanks["reader"], axis=0)
            parts.append("per-point = " + " (+) ".join(l for l, r in s.roles.items() if r in ("stat", "sys_point",
                                                                                               "reader")))
        s.y_err_sys_point = sysp
    bad = missing | ~np.isfinite(per_point) | (per_point <= 0)
    if bad.all():
        return "no point carries an uncertainty"
    if bad.any():
        s.notes.append(f"removed {int(bad.sum())} of {n} point(s) without an uncertainty")
        keep = ~bad
        s.select(keep)
        per_point = per_point[keep]
        stat = None if stat is None else stat[keep]
        if s.y_err_sys_point is not None and s.y_err_sys_point.size == n:
            s.y_err_sys_point = s.y_err_sys_point[keep]
    s.y_err, s.y_err_stat = per_point, stat
    # normalisation: the authors' (table), else stated in ERR-ANALYS, else EXFOR's constant columns, else default
    norm, src = None, ""
    for key in (s.key, s.subentry, s.entry):
        if key in D.AUTHOR_NORM:
            norm, src = D.AUTHOR_NORM[key][0], f"author: {D.AUTHOR_NORM[key][1]}"
            break
    if norm is None:
        st = stated_norm(s)
        if st is not None:
            norm, src = st[0], f"author: {st[1]}"
    if norm is None:
        consts = [_is_constant_relative(lab_v, s.y, b) for lab, lab_v, b in s.columns
                  if s.roles.get(lab) in ("norm", "norm_component")]
        consts = [c for c in consts if c is not None]
        if consts:
            norm = float(np.sqrt(np.sum(np.square(consts))))
            src = "author: EXFOR constant column(s) " + ", ".join(
                lab for lab, _, _ in s.columns if s.roles.get(lab) in ("norm", "norm_component"))
    if norm is None:
        norm, src = D.DEFAULT_NORM, f"default {100 * D.DEFAULT_NORM:g} % (none stated)"
    s.norm_err, s.norm_err_source = norm, src
    if s.subentry in D.NORM_IN_POINT_ERROR:
        before = s.y_err.copy()
        floor = np.minimum(before, 0.02 * np.abs(s.y))
        s.y_err = np.maximum(np.sqrt(np.maximum(before ** 2 - (norm * s.y) ** 2, 0.0)), floor)
        parts.append(f"the stated {100 * norm:g} % normalisation removed from the combined per-point error in "
                     f"quadrature, not below min(published error, 2 % of the value) (resulting median "
                     f"{np.median(s.y_err / s.y):.2%})")
        if s.y_err_stat is None:
            s.y_err_stat = s.y_err.copy()
    roles = ", ".join(f"{lab}: {r}" for lab, r in s.roles.items())
    s.error_model = (f"{'; '.join(parts)}; normalisation {100 * norm:.3g} % ({src}); roles {{{roles}}}"
                     + ("; digitised (EXFOR STATUS CURVE or reader column)" if s.digitized else ""))
    return None


# ---------------------------------------------------------------------------
# 4. Pointers measured on several samples
# ---------------------------------------------------------------------------


def average_pointers(result: IntegralResult) -> None:
    groups: dict[str, list[IntegralSet]] = {}
    for s in result.sets:
        if s.subentry in D.POINTER_AVERAGE:
            groups.setdefault(s.subentry, []).append(s)
    for sub, sets in groups.items():
        if len(sets) < 2:
            result.flagged.append(f"{sub}: POINTER_AVERAGE names it but only {len(sets)} pointer(s) were read")
            continue
        sets.sort(key=lambda s: s.pointer)
        base = sets[0]
        common = base.x
        for o in sets[1:]:
            if o.x.size != base.x.size or not np.allclose(o.x, base.x, rtol=1e-9, atol=0):
                common = np.intersect1d(common, o.x)
        ys, ws = [], []
        for o in sets:
            idx = np.searchsorted(o.x, common)
            ys.append(o.y[idx])
            ws.append(1.0 / o.y_err[idx] ** 2)
        ys, ws = np.array(ys), np.array(ws)
        mean = np.sum(ws * ys, axis=0) / np.sum(ws, axis=0)
        stat = 1.0 / np.sqrt(np.sum(ws, axis=0))
        half_spread = 0.5 * (ys.max(axis=0) - ys.min(axis=0))
        idx = np.searchsorted(base.x, common)
        base.select(np.isin(np.arange(base.n), idx))
        base.y = mean
        base.y_err_stat = stat
        base.y_err_sys_point = half_spread
        base.y_err = np.hypot(stat, half_spread)
        base.columns = []
        base.pointer = ""
        base.error_model = (f"weighted mean of pointers {', '.join(o.pointer for o in sets)} (two samples, one run); "
                            f"per-point = statistical (+) half the difference of the pointers (median "
                            f"{np.median(half_spread / mean):.2%}); normalisation {100 * base.norm_err:.3g} % "
                            f"({base.norm_err_source})")
        base.notes.append(f"{D.POINTER_AVERAGE[sub]}; {common.size} common energies")
        result.repaired.append(f"{sub}: pointers {', '.join(o.pointer for o in sets)} averaged at {common.size} "
                               f"energies (median |difference|/2 = {np.median(half_spread / mean):.2%})")
        merged = {id(o) for o in sets[1:]}
        result.sets = [s for s in result.sets if id(s) not in merged]


# ---------------------------------------------------------------------------
# 5. Composition (design 7.1; decision 7)
# ---------------------------------------------------------------------------

_ENR = re.compile(r"\((\d+)-([A-Z]+)-(\d+),ENR=([\d.]+)(?:,ERR=([\d.]+))?\)")
_PCT_ISO = re.compile(r"(\d+(?:\.\d+)?)\s*(?:%|per\s*-?\s*cent|percent)\s*(?:of\s*)?(\d{1,3})\s*-?\s*([A-Z][a-zA-Z]?)\b",
                      re.I)
_ISO_PCT = re.compile(r"\b(\d{1,3})\s*-?\s*([A-Z][a-z]?)\s*(?:\(|:|=|to|is)?\s*(\d+(?:\.\d+)?)\s*(?:%|per\s*-?\s*cent|"
                      r"percent)", re.I)
_ENRICH_PCT = re.compile(r"enrich\w*\s*(?:to|in|of)?\s*(?:\w+\s+)?(\d+(?:\.\d+)?)\s*(?:%|per\s*-?\s*cent|percent)", re.I)
_NATURAL = re.compile(r"natur|NAT=|radiogenic", re.I)
#: not plain "isotopic": "natural isotopic composition" (22072001) is a natural sample
_ENRICHED = re.compile(r"enrich|ENR=|isotopically (?:pure|separated|enriched)|separated isotope", re.I)
_COMPOUND = re.compile(r"oxide|\b[A-Z][a-z]?\d?O\d\b|\bO2\b|H2O|water|D2O|CO2|carbonate|teflon|nitride|fluoride|"
                       r"chloride|zircaloy|alloy|compound|powder", re.I)
NATURAL_SOURCE = None  # filled lazily: periodictable version and table


def natural_abundances(Z: int) -> list[list]:
    """[[A, Z, atom fraction], ...] of the natural element (periodictable: CIAAW representative abundances)."""
    from periodictable import elements

    el = elements[Z]
    iso = [[int(A), int(Z), float(el[A].abundance) / 100.0] for A in el.isotopes if el[A].abundance > 0]
    tot = sum(f for _, _, f in iso)
    return [[A, z, f / tot] for A, z, f in iso]


def natural_source() -> str:
    import periodictable

    return (f"IUPAC/CIAAW representative isotopic abundances as tabulated by periodictable {periodictable.__version__} "
            "(centre of the CIAAW range; Pb and Ar per periodictable's notes)")


def _symbol(Z: int) -> str:
    from periodictable import elements

    return elements[Z].symbol


def composition(s: IntegralSet) -> dict:
    """The composition block of a forward set (inverse sets: the beam nucleus, isotopic by construction)."""
    A, Z = s.nucleus
    if s.kinematics == "inverse":
        return {"kind": "isotopic", "isotopes": [[A, Z, 1.0]], "fraction_err": None,
                "source": "inverse kinematics: a separated secondary beam of one nucleus", "other_elements": "",
                "note": "the target is hydrogen (CH2 or H2): the authors' carbon subtraction, if any, as published"}
    override = D.COMPOSITION_OVERRIDES.get(s.subentry)
    text = s.sample
    compound = _COMPOUND.search(text)
    other = ("compound or chemical sample ('" + compound.group(0) + "' in EXFOR SAMPLE); the other elements' "
             "contribution as subtracted by the authors") if compound else ""
    if override is not None:
        block = {"kind": override["kind"], "fraction_err": None, "source": "EXFOR SAMPLE (read by hand)",
                 "other_elements": override.get("other_elements", other), "note": override.get("note", "")}
        block["isotopes"] = natural_abundances(Z) if override.get("element_natural") else override["isotopes"]
        return block
    if A == 0:
        return {"kind": "natural", "isotopes": natural_abundances(Z), "fraction_err": None,
                "source": natural_source(), "other_elements": other, "note": ""}
    enr = [(int(m.group(3)), int(m.group(1)), float(m.group(4)), m.group(5)) for m in _ENR.finditer(text)]
    enr = [e for e in enr if e[1] == Z]
    if enr:
        iso = [[a, z, f] for a, z, f, _ in enr]
        errs = [None if e is None else float(e) for *_, e in enr]
        mine = sum(f for a, _, f in iso if a == A)
        kind = "isotopic" if mine >= D.ISOTOPIC_MIN else "enriched"
        rest = max(0.0, 1.0 - sum(f for _, _, f in iso))
        return {"kind": kind, "isotopes": iso, "fraction_err": errs if any(e is not None for e in errs) else None,
                "source": "EXFOR SAMPLE (ENR= codes)", "other_elements": other,
                "note": (f"{A}{_symbol(Z)} {mine:.4g}" + (f"; {rest:.2g} of the element not itemised" if rest > 1e-3
                                                          else ""))}
    frac = None
    for m in _PCT_ISO.finditer(text):
        if int(m.group(2)) == A and m.group(3).lower() == _symbol(Z).lower():
            frac = float(m.group(1)) / 100.0
    if frac is None:
        for m in _ISO_PCT.finditer(text):
            if int(m.group(1)) == A and m.group(2).lower() == _symbol(Z).lower():
                frac = float(m.group(3)) / 100.0
    if frac is None:
        m = _ENRICH_PCT.search(text)
        if m:
            frac = float(m.group(1)) / 100.0
    if frac is not None and 0 < frac <= 1:
        kind = "isotopic" if frac >= D.ISOTOPIC_MIN else "enriched"
        return {"kind": kind, "isotopes": [[A, Z, frac]], "fraction_err": None,
                "source": "EXFOR SAMPLE text", "other_elements": other,
                "note": f"{A}{_symbol(Z)} {frac:.4g}; the remainder not itemised"}
    if _NATURAL.search(text) and not _ENRICHED.search(text):
        return {"kind": "natural", "isotopes": natural_abundances(Z), "fraction_err": None, "source": natural_source(),
                "other_elements": other, "note": f"EXFOR codes the sample as {A}{_symbol(Z)}; SAMPLE says natural",
                "recoded_from": [A, Z]}
    nat = {a: f for a, _, f in natural_abundances(Z)}.get(A, 0.0)
    if nat >= D.ISOTOPIC_MIN:
        return {"kind": "isotopic", "isotopes": [[A, Z, None]], "fraction_err": None,
                "source": f"none stated; natural abundance of {A}{_symbol(Z)} is {nat:.4g} ({natural_source()})",
                "other_elements": other, "lower_bound": nat,
                "note": (f"EXFOR codes {A}{_symbol(Z)} and states no composition; natural or enriched, the sample is "
                         f"at least {nat:.1%} {A}{_symbol(Z)}, so isotopic by the >= {D.ISOTOPIC_MIN:.0%} rule "
                         "(decision 7)")}
    if _ENRICHED.search(text):
        return {"kind": "unknown", "isotopes": [[A, Z, None]], "fraction_err": None, "source": "EXFOR SAMPLE text",
                "other_elements": other, "note": "enriched sample, enrichment not stated in EXFOR"}
    return {"kind": "unknown", "isotopes": [[A, Z, None]], "fraction_err": None, "source": "none stated",
            "other_elements": other, "note": "isotopic code, no enrichment or composition stated in EXFOR"}


def assign_composition(result: IntegralResult) -> None:
    for s in result.sets:
        s.composition = composition(s)
        A, Z = s.nucleus
        natural = s.composition["kind"] == "natural" or (s.composition["kind"] == "compound" and A == 0)
        if s.kinematics == "inverse":
            s.file_target = s.nucleus
        elif natural and (0, Z) in D.LIGHT_NATURAL_AS_ISOTOPE:
            s.file_target, s.natural_target = D.LIGHT_NATURAL_AS_ISOTOPE[(0, Z)][0], True
        elif natural:
            s.file_target, s.natural_target = (0, Z), True
        else:
            s.file_target = s.nucleus
        if s.natural_target:
            el = _symbol(Z)
            iso = s.file_target
            s.notes.append(f"measured on a natural {el} target" + (
                f"; treated as {iso[0]}{el} (natural abundance >= 90 %; composition block gives the isotopes)"
                if iso[0] else "; kept as the natural element (composition block gives the isotopes)"))
        if "recoded_from" in s.composition:
            result.repaired.append(f"{s.key}: EXFOR codes {A}{_symbol(Z)}, SAMPLE says natural: recoded as natural "
                                   f"{_symbol(Z)} (file {_label(s.file_target)})")
        if s.composition["kind"] == "unknown":
            result.flagged.append(f"{s.key} ({_label(s.nucleus)}): composition unknown "
                                  f"({s.composition['note']}); kept, excluded by default (decision 7)")


# ---------------------------------------------------------------------------
# 6. Records
# ---------------------------------------------------------------------------


def equivalent_proton_energy(e_per_nucleon: np.ndarray, A: int, Z: int) -> np.ndarray:
    """Lab proton energy (MeV) on the nucleus at rest with the same velocity as the beam nucleus at ``e_per_nucleon``
    (MeV per nucleon, EXFOR MEV/A) on a proton at rest: T_p = m_p (gamma - 1), gamma - 1 = A t / M (nuclear mass from
    periodictable's AME2020 atomic mass less Z electrons)."""
    from periodictable import elements

    try:
        M = float(elements[Z][A].mass) * U_MEV - Z * M_ELECTRON
    except Exception:  # noqa: BLE001 - no tabulated mass: A u
        M = A * U_MEV
    return M_PROTON * A * np.asarray(e_per_nucleon, dtype=float) / M


def region_of(target: tuple[int, int], corpus: str, x: np.ndarray) -> np.ndarray:
    res = D.RESOLVED_MAX_MEV.get(tuple(target), (0.0, ""))[0]
    smooth = D.SMOOTH_MIN_MEV.get(tuple(target), D.SMOOTH_MIN_DEFAULT[corpus])
    return np.where(x < res, "resolved", np.where(x < smooth, "unresolved", "smooth"))


def norm_group(s: IntegralSet) -> str:
    if s.entry in D.NORM_GROUP_BY_TARGET:
        return f"{s.entry}/{_label(s.nucleus)}"
    return s.entry


def to_records(result: IntegralResult) -> None:
    """Energy window, point cuts, regions, and the JSON records (not yet evaluated or written)."""
    result.records = []
    for s in result.sets:
        why = _window(s, result)
        if why is not None:
            result.dropped.append(f"{s.key} ({_label(s.nucleus)}): {why}")
            continue
        result.records.append(_record(s))
        if s.entry not in result.bibtex:
            result.bibtex[s.entry] = bibtex(s.entry)


def _window(s: IntegralSet, result: IntegralResult) -> str | None:
    keep = s.x <= D.E_MAX
    if not keep.any():
        return f"no point at or below {D.E_MAX:g} MeV{'/u' if s.kinematics == 'inverse' else ''}"
    if not keep.all():
        s.notes.append(f"{int((~keep).sum())} of {s.n} point(s) above {D.E_MAX:g} MeV"
                       f"{' per nucleon' if s.kinematics == 'inverse' else ''} removed")
        s.select(keep)
    if s.subentry in D.POINT_ENERGY_MAX:
        emax, why = D.POINT_ENERGY_MAX[s.subentry]
        k = s.x <= emax
        if not k.any():
            return f"no point below {emax:g} MeV: {why}"
        if not k.all():
            s.notes.append(f"points above {emax:g} MeV removed ({int((~k).sum())} of {s.n}): {why}")
            result.repaired.append(f"{s.key}: {int((~k).sum())} of {s.n} points above {emax:g} MeV removed")
            s.select(k)
    pos = s.y > 0
    if not pos.all():
        if not pos.any():
            return "no positive value"
        s.notes.append(f"{int((~pos).sum())} of {s.n} point(s) <= 0 removed (transmission data at resonance minima)")
        s.select(pos)
    if s.sector == "neutron_total":
        corpus = D.corpus_of(s.file_target)
        reg = region_of(s.file_target, corpus, s.x)
        res = reg == "resolved"
        if res.all():
            return (f"every point in the resolved-resonance region (below "
                    f"{D.RESOLVED_MAX_MEV[tuple(s.file_target)][0]:g} MeV): feeds the fluctuation / boundary "
                    f"estimates only (decision 3)")
        if res.any():
            s.notes.append(f"{int(res.sum())} of {s.n} point(s) below {D.RESOLVED_MAX_MEV[tuple(s.file_target)][0]:g}"
                           f" MeV removed: resolved-resonance region (decision 3; "
                           f"{D.RESOLVED_MAX_MEV[tuple(s.file_target)][1]})")
            s.select(~res)
    order = np.argsort(s.x, kind="stable")
    if np.any(np.diff(s.x) < 0):
        for attr in ("x", "x_err", "y", "energy_resolution", "bin_width", "y_err", "y_err_stat", "y_err_sys_point"):
            v = getattr(s, attr)
            if v is not None:
                setattr(s, attr, np.asarray(v)[order])
        s.columns = [(lab, v[order], b[order]) for lab, v, b in s.columns]
    return None


def _list(v):
    return None if v is None else [None if not np.isfinite(a) else float(a) for a in np.asarray(v, dtype=float)]


def _record(s: IntegralSet) -> serialize.Record:
    sector = s.sector
    projectile = "neutron" if sector == "neutron_total" else "proton"
    data: dict = {"x": _list(s.x), "y": _list(s.y), "y_err": _list(s.y_err)}
    if s.kinematics == "inverse":
        A, Z = s.nucleus
        data["energy_per_nucleon"] = _list(s.x)
        data["x"] = _list(equivalent_proton_energy(s.x, A, Z))
        if s.x_err is not None and np.any(np.isfinite(s.x_err)) and np.nanmax(s.x_err) > 0:
            data["x_err"] = _list(equivalent_proton_energy(np.nan_to_num(s.x_err), A, Z))
    elif s.x_err is not None and np.any(np.isfinite(s.x_err)) and np.nanmax(np.abs(np.nan_to_num(s.x_err))) > 0:
        data["x_err"] = _list(np.nan_to_num(s.x_err))
    if s.y_err_stat is not None:
        data["y_err_stat"] = _list(s.y_err_stat)
    if s.y_err_sys_point is not None:
        data["y_err_sys_point"] = _list(s.y_err_sys_point)
    data["systematic_normalization_error"] = float(s.norm_err)
    if s.energy_resolution is not None and np.any(np.isfinite(s.energy_resolution)):
        data["energy_resolution"] = _list(s.energy_resolution)
    if s.bin_width is not None and np.any(np.isfinite(s.bin_width)):
        data["bin_width"] = _list(s.bin_width)
    elif s.entry in D.AUTHOR_BIN_WIDTH:
        kind, val, _ = D.AUTHOR_BIN_WIDTH[s.entry]
        data["bin_width"] = _list(val * s.x if kind == "relative" else np.full(s.n, val))
    corpus = D.corpus_of(s.file_target)
    payload = {
        "type": "CS", "EXFORAccessionNumber": s.subentry, "source": s.citation, "x_units": "MeV", "y_units": "b",
        "data": data, "corpus": corpus, "sector": sector, "projectile": projectile,
        "target": serialize.get_exfor_particle_symbol(*s.file_target),
        "notes": list(s.notes),
    }
    if s.pointer:
        payload["pointer"] = s.pointer
    payload["error_model"] = s.error_model
    payload["error_roles"] = dict(s.roles)
    payload["norm_err_source"] = s.norm_err_source
    payload["norm_group"] = norm_group(s)
    payload["composition"] = s.composition
    payload["digitized"] = bool(s.digitized)
    payload["exfor"] = {"reaction": s.reaction, "quantity": ",".join(s.quantity), "author": s.author,
                        "year": s.year, "institute": s.institute, "facility": s.facility,
                        "exfor_target": serialize.get_exfor_particle_symbol(*s.nucleus)}
    if s.energy_resolution_source:
        payload["energy_resolution_source"] = s.energy_resolution_source
    if s.bin_width_source or s.entry in D.AUTHOR_BIN_WIDTH:
        payload["bin_width_source"] = s.bin_width_source or D.AUTHOR_BIN_WIDTH[s.entry][2]
    if sector == "neutron_total":
        t = tuple(s.file_target)
        res = D.RESOLVED_MAX_MEV.get(t, (0.0, "no resolved-resonance limit set for this target"))
        smooth = D.SMOOTH_MIN_MEV.get(t, D.SMOOTH_MIN_DEFAULT[corpus])
        payload["regions"] = {"resolved_max_MeV": res[0], "smooth_min_MeV": smooth,
                              "note": ("points below resolved_max_MeV are not written (decision 3); between it and "
                                       "smooth_min_MeV the data are unresolved resonances or fluctuations, to be "
                                       "energy-averaged with the residual fluctuation as an uncertainty "
                                       "(nn_corpora.fluctuation); above, smooth. Limit: " + res[1])}
    if s.natural_target:
        payload["natural_target"] = True
    if s.kinematics == "inverse":
        process = s.reaction.split(",")[-1]
        payload["inverse_kinematics"] = True
        payload["nucleus"] = serialize.get_exfor_particle_symbol(*s.nucleus)
        payload["measured_quantity"] = D.INVERSE_MEASURED.get(process, "unknown")
        payload["energy_per_nucleon_source"] = "EXFOR incident energy per nucleon (MEV/A, or the total beam energy " \
                                               "divided by A; exfor_tools.parsing.parse_inc_energy)"
        payload["notes"].append("x is the equal-velocity proton energy on the nucleus at rest; the beam energy per "
                                "nucleon is in data.energy_per_nucleon")
    return serialize.Record(target=tuple(s.file_target), payload=payload)


# ---------------------------------------------------------------------------
# Whole sector, plots
# ---------------------------------------------------------------------------


def curate_sector(sector: str, targets=None) -> IntegralResult:
    """Every step in order (the notebooks run them one by one)."""
    result = query_inverse() if sector == "proton_reaction_inverse" else query_integral(sector, targets)
    apply_exclusions(result)
    classify_errors(result)
    average_pointers(result)
    assign_composition(result)
    to_records(result)
    return result


def records_by_corpus(result: IntegralResult) -> dict[str, list[serialize.Record]]:
    out: dict[str, list] = {"elm": [], "elm_light": []}
    for r in result.records:
        out[r.payload["corpus"]].append(r)
    return out


def plot_records(records, per_figure: int = 1, show_resolved: bool = False):
    """One figure per file target, every record drawn; returns the number of records plotted."""
    import matplotlib.pyplot as plt

    by: dict = {}
    for r in records:
        by.setdefault((r.payload["corpus"], tuple(r.target)), []).append(r.payload)
    n = 0
    for (corpus, t), payloads in sorted(by.items(), key=lambda kv: (kv[0][1][1], kv[0][1][0])):
        fig, ax = plt.subplots(figsize=(8, 4.5))
        for p in sorted(payloads, key=lambda p: (p["data"]["x"][0], p["EXFORAccessionNumber"])):
            d = p["data"]
            ax.errorbar(d["x"], d["y"], d["y_err"], fmt=".", ms=2, lw=0.5,
                        label=f"{p['EXFORAccessionNumber']}{'#' + p['pointer'] if p.get('pointer') else ''} "
                              f"{p['exfor']['author']} {p['exfor']['year']}")
            n += 1
        ax.set_xscale("log")
        ax.set_xlabel("lab energy (MeV)")
        ax.set_ylabel("cross section (b)")
        ax.set_title(f"{corpus}: {payloads[0]['sector']} on {payloads[0]['target']} ({len(payloads)} data sets)")
        if len(payloads) <= 30:
            ax.legend(fontsize=5, ncol=2)
        fig.tight_layout()
    return n
