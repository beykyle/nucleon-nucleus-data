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
from . import errors, serialize, spec, x4text
from .chain import Chain, Combine, Drop, ErrorAdd, ErrorSet, Frame, Norm, Points, Read, Sort, Window
from .fluctuation import log_bins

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
    #: [(group, fraction, reason)]: normalisation contributions; groups shared across records are correlated
    norm_components: list = field(default_factory=list)
    #: the arguments of read_set that read this set (the chain's Read), and the chain of steps
    read_args: dict = field(default_factory=dict)
    chain: Chain = field(default_factory=Chain)

    @property
    def key(self) -> str:
        return self.subentry + (f"#{self.pointer}" if self.pointer else "")

    @property
    def n(self) -> int:
        return 0 if self.x is None else int(self.x.size)

    def points(self) -> Points:
        return Points(self.x, self.y, self.y_err, self.norm_err or 0.0)

    def apply(self, step) -> None:
        """Apply a step that changes values, uncertainties or the normalisation, and append it to the chain."""
        p = step.apply(self.points())
        self.y, self.y_err, self.norm_err = p.y, p.y_err, p.norm
        self.chain.append(step)

    def cut(self, keep: np.ndarray, step) -> None:
        """Keep the points ``keep`` (``select``) and append the Drop or Window ``step`` that records it."""
        self.chain.append(step)
        self.select(keep)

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
    #: sigma_tot: file target -> (low-energy limit MeV, reason, details) (low_energy_limit)
    limits: dict = field(default_factory=dict)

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


_RAW_RX = re.compile(r"\((\d+)-([A-Z]+)-(\d+)(?:-[A-Z]+)?\(([A-Z]),(TOT|NON|R|ABS|INT)\)")


@lru_cache(maxsize=1)
def raw_reactions() -> dict[str, list[tuple[int, int, str, str]]]:
    """{subentry: [(A, Z, projectile, process), ...]} from the REACTION fields of every raw .x4 file (design section 9
    step 5): catches subentries the x4i3 index does not list. Only REACTION (not MONITOR, which often names C(n,tot))."""
    out: dict[str, list] = {}
    for path in sorted(Path(x4text.x4_dir()).glob("*/*.x4")):
        sub, in_rx = None, False
        for line in path.read_text(errors="replace").splitlines():
            if line.startswith("SUBENT"):
                sub = line[14:22].strip()
                continue
            key = line[:10].strip()  # columns 1-10; column 11 is the pointer (review B item 5)
            if key:
                in_rx = key == "REACTION"
            if not in_rx or sub is None or line.startswith(("ENDBIB", "NOCOMMON", "COMMON", "DATA")):
                continue
            for m in _RAW_RX.finditer(line[11:66]):
                out.setdefault(sub, []).append((int(m.group(3)), int(m.group(1)), m.group(4), m.group(5)))
    return out


@lru_cache(maxsize=64)
def raw_entry_data_sets(entry: str) -> dict:
    """Every data set of an entry read from its .x4 file (x4i3's retrieve returns only subentries its index lists)."""
    from x4i3.exfor_entry import x4EntryFactory

    return dict(x4EntryFactory(entry, customDBPath=str(x4text.x4_dir())).getDataSets())


def raw_only_candidates(sector: str, targets, indexed: set[str]) -> list[tuple[str, tuple[int, int], str]]:
    """(subentry, target, reaction code) of REACTION fields on the targets that the index search did not find."""
    proj, reactions = D.FORWARD_REACTIONS[sector]
    procs = {rx.split(",")[1] for rx in reactions if rx.split(",")[1] in D.CURATED_PROCESSES[sector]}
    want = {tuple(t) for t in targets}
    out = []
    for sub, rows in raw_reactions().items():
        if sub in indexed:
            continue
        for A, Z, p, proc in rows:
            if p == proj and proc in procs and (A, Z) in want:
                out.append((sub, (A, Z), f"{p},{proc}"))
                break
    return sorted(out)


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


def _year(reference: str, exp_year: str = "") -> str:
    """Year of the first reference. EXFOR dates closing a reference code: YYYYMMDD, YYYYMM, a bare YYYY, and in old
    entries YYMMDD, YYMM or YY (review B item 11: 551207, 88, 65). Without a dated reference, the EXP-YEAR field."""
    m = re.search(r",(\d{8}|\d{6}|\d{4}|\d{2})\)", reference or "")
    if m:
        d = m.group(1)
        if len(d) == 8 or (len(d) in (4, 6) and d[:2] in ("19", "20")):  # YYYYMMDD, YYYYMM, YYYY
            return d[:4]
        return "19" + d[:2]  # YYMMDD, YYMM, YY: two-digit years are pre-2000 EXFOR codes
    m = re.search(r"(19|20)\d\d", exp_year or "")
    return m.group(0) if m else ""


def _energy_columns(ds, x_mev: np.ndarray):
    """(resolution half width, label) and (bin full width, label) per point from the raw EN-RSL / EN-RES / EN-MIN /
    EN-MAX columns, in MeV (forward kinematics only)."""
    labels, units = list(ds.labels), [str(u).upper() for u in ds.units]

    def col(i):
        u = units[i]
        v = np.array([np.nan if r[i] is None else float(r[i]) for r in ds.data])
        if u == "PER-CENT":
            return None  # relative to EN; handled by caller
        return v * x4text.TO_MEV[u] if u in x4text.TO_MEV else None

    res, res_lab = None, None
    for lab, factor in (("EN-RSL-HW", 1.0), ("EN-RSL", 0.5), ("EN-RSL-FW", 0.5), ("EN-RES", 0.5)):
        if lab in labels:
            i = labels.index(lab)
            if units[i] == "PER-CENT":
                en = labels.index("EN") if "EN" in labels else None
                if en is None:
                    continue
                e = np.array([np.nan if r[en] is None else float(r[en]) for r in ds.data]) * x4text.TO_MEV.get(units[en], np.nan)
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
             result: IntegralResult, raw: bool = False) -> IntegralSet | None:
    """Read one data set from x4i3 with every data-error column, or record why not."""
    from exfor_tools.parsing import parse_energy_dependent_xs, parse_inc_energy

    key = subentry + (f"#{pointer}" if pointer else "")
    tlabel = "?" if nucleus is None else _label(nucleus)
    try:
        ds = _data_set(entry, subentry, pointer)
    except errors.EntryUnavailable:
        ds = None
    if ds is None and raw:
        try:
            ds = next((v for k, v in raw_entry_data_sets(entry).items()
                       if k[1] == subentry and k[2].strip() == pointer), None)
        except Exception as exc:  # noqa: BLE001 - reported
            result.screened.append((key, tlabel, f"not in the x4i3 index and its .x4 file does not parse "
                                                 f"({type(exc).__name__}: {str(exc)[:80]}); found by the raw-file "
                                                 "search (design section 9 step 5), to report to x4i3 / the NRDC"))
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
    if subentry in D.ROW_SELECT:  # rows chosen by a column value (review bug 5: O0213 absorber cuts)
        col, val, why = D.ROW_SELECT[subentry]
        i = labels.index(col)
        keep = np.array([r[i] is not None and abs(float(r[i]) - val) < 1e-9 for r in ds.data])
        s.select(keep)
        s.notes.append(f"{int((~keep).sum())} of {keep.size} rows removed, {col} = {val:g} kept: {why}")
        result.repaired.append(f"{key}: rows with {col} = {val:g} kept ({int(keep.sum())} of {keep.size})")
    if s.kinematics == "forward":
        res, res_lab, width, width_lab = _energy_columns(ds, s.x if subentry in D.ROW_SELECT else x)
        if subentry in D.ROW_SELECT:
            res = None if res is None else res[keep]
            width = None if width is None else width[keep]
        s.energy_resolution, s.energy_resolution_source = res, res_lab
        s.bin_width, s.bin_width_source = width, width_lab
    bib = _bib(entry, subentry)
    s.sample = " ".join(t for t in (bib["common"].get("SAMPLE", ""), bib["own"].get("SAMPLE", "")) if t)
    s.status = " ".join(t for t in (bib["common"].get("STATUS", ""), bib["own"].get("STATUS", "")) if t)
    s.history = " ".join(t for t in (bib["common"].get("HISTORY", ""), bib["own"].get("HISTORY", "")) if t)
    s.err_analys = x4text.err_analys(subentry)
    s.err_analys_text = bib["err_analys_text"]
    s.author = _first_author(bib["common"].get("AUTHOR", ""))
    s.year = _year(bib["common"].get("REFERENCE", ""), bib["common"].get("EXP-YEAR", ""))
    s.institute = bib["common"].get("INSTITUTE", "")
    s.facility = bib["common"].get("FACILITY", "")
    s.citation = _citation(entry)
    if subentry in D.QUANTITY_EXCEPTIONS:
        s.notes.append(f"quantity {','.join(q)} taken: {D.QUANTITY_EXCEPTIONS[subentry]}")
    s.read_args = {"sector": sector, "entry": entry, "subentry": subentry, "pointer": pointer,
                   "nucleus": list(nucleus), "reaction": reaction, "raw": raw}
    return s


def read_integral(sector, entry, subentry, pointer, nucleus, reaction, raw) -> Points:
    """Replay of an integral set's Read: ``read_set`` and the per-point uncertainty (``_per_point``)."""
    result = IntegralResult(sector)
    s = read_set(sector, entry, subentry, pointer, tuple(nucleus), reaction, result, raw=raw)
    if s is None or _per_point(s)[0] is not None:
        raise LookupError(f"{subentry}#{pointer}: not readable now ({result.screened})")
    return s.points()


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
    # design section 9 step 5: REACTION fields of the raw files that the index does not list
    indexed = {sub for sub, _ in index_candidates(sector, targets)}
    for sub, t, rx in raw_only_candidates(sector, targets, indexed):
        try:
            sets = {k: v for k, v in raw_entry_data_sets(sub[:5]).items() if k[1] == sub}
        except Exception as exc:  # noqa: BLE001
            result.screened.append((sub, _label(t), f"not in the x4i3 index and its .x4 file does not parse "
                                                    f"({type(exc).__name__}: {str(exc)[:80]}); found by the raw-file "
                                                    "search (design section 9 step 5), to report to x4i3 / the NRDC"))
            continue
        if not sets:
            result.screened.append((sub, _label(t), "raw-file REACTION match, but x4i3 returns no data set"))
            continue
        for (_, _, ptr) in sets:
            s = read_set(sector, sub[:5], sub, ptr.strip(), t, rx, result, raw=True)
            if s is not None:
                s.notes.append("not listed in the x4i3 index; read from the raw .x4 file (raw-file search, design "
                               "section 9 step 5)")
                result.repaired.append(f"{s.key} ({_label(t)}): found by the raw-file search, read from the .x4 file")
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
        if why is None:  # review F: EXFOR errors and EXFOR STATUS SPSDD, before any selection sees the set
            why = D.drop_reason(s.subentry, D.TEST_CORPUS if s.kinematics == "inverse" else D.corpus_of(s.nucleus))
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
    def data_err_is_stat(lab):
        desc = s.err_analys.get(lab, "")
        return bool(_STAT.search(desc)) and not _NOT_ONLY_STAT.search(desc)

    labels = [lab for lab, _, _ in s.columns]
    # first pass, so that the roles do not depend on the column order (review bug 8: 11876, 32825003)
    has_total = any(lab in ("ERR-T", "+ERR-T", "-ERR-T") for lab in labels) or any(
        lab.lstrip("+-").startswith("DATA-ERR") and not data_err_is_stat(lab) and not
        (lab == "ERR-DIG" or x4text.READER.search(s.err_analys.get(lab, ""))) for lab in labels)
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
            role = "stat" if data_err_is_stat(lab) else "total"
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
    why, parts = _per_point(s)
    if why is not None:
        return why
    s.chain = Chain([Read(source="integral_set", args=s.read_args, reason=parts[0] if parts else "")])
    return _evaluate_errors(s, parts)


def _per_point(s: IntegralSet) -> tuple[str | None, list[str]]:
    """(why the set has no usable uncertainty, or None; the error-model parts): the rows with a value, the roles of the
    error columns, the per-point uncertainty they make (or the paper's, PAPER_ERRORS) and its statistical part, and the
    points without one removed. Together with read_set, the set as read (its chain's Read)."""
    # blank values: rows of another pointer of the subentry, or empty rows
    blank_y = ~np.isfinite(s.y)
    if blank_y.any():
        s.select(~blank_y)
        s.notes.append(f"removed {int(blank_y.sum())} row(s) with a blank value")
    if s.n == 0:
        return "no values", []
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
                return "only a reader (digitisation) error: no author uncertainty (docs/AUTHOR_UNCERTAINTIES.md)", []
            return "no stated uncertainty", []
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
        return "no point carries an uncertainty", []
    if bad.any():
        s.notes.append(f"removed {int(bad.sum())} of {n} point(s) without an uncertainty")
        keep = ~bad
        s.select(keep)
        per_point = per_point[keep]
        stat = None if stat is None else stat[keep]
        if s.y_err_sys_point is not None and s.y_err_sys_point.size == n:
            s.y_err_sys_point = s.y_err_sys_point[keep]
    s.y_err, s.y_err_stat = per_point, stat
    return None, parts


def _evaluate_errors(s: IntegralSet, parts: list[str]) -> None:
    """The normalisation and the per-point terms beyond the columns, as chain steps; the error model text."""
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
    s.norm_components = [(norm_group(s), norm, "the set's normalisation")]
    if s.subentry in D.NORM_COMPONENTS:  # Kyle 12-10: separate, correlatable contributions (Pruitt water samples)
        s.norm_components = list(D.NORM_COMPONENTS[s.subentry])
        norm = float(np.sqrt(sum(f * f for _, f, _ in s.norm_components)))
        src = "components: " + "; ".join(f"{g} {100 * f:g} % ({w})" for g, f, w in s.norm_components)
    if s.subentry in D.COMPOSITION_NORM:  # assumed enrichment (Kyle 12-10): a scale-type composition systematic
        frac, why = D.COMPOSITION_NORM[s.subentry]
        norm, src = float(np.hypot(norm, frac)), f"{src} (+) {100 * frac:g} % composition: {why}"
        s.norm_components = [(norm_group(s), float(np.hypot(s.norm_components[0][1], frac)), src)]
    s.apply(Norm(to=norm, before=0.0, default=src.startswith("default"), reason=src))
    s.norm_err_source = src
    if s.subentry in D.NORM_IN_POINT_ERROR:
        before = s.y_err.copy()
        floor = np.minimum(before, 0.02 * np.abs(s.y))
        s.apply(ErrorSet(idx=list(range(s.n)), before=before.tolist(), source="published error (-) normalisation",
                         values=np.maximum(np.sqrt(np.maximum(before ** 2 - (norm * s.y) ** 2, 0.0)), floor).tolist(),
                         reason="the stated normalisation is inside the published per-point error"))
        parts.append(f"the stated {100 * norm:g} % normalisation removed from the combined per-point error in "
                     f"quadrature, not below min(published error, 2 % of the value) (resulting median "
                     f"{np.median(s.y_err / s.y):.2%})")
        if s.y_err_stat is None:
            s.y_err_stat = s.y_err.copy()
    if s.subentry in D.ADDED_ERRORS:  # review bug 9
        frac, why = D.ADDED_ERRORS[s.subentry]
        s.apply(ErrorAdd(idx=list(range(s.n)), frac=frac, before=s.y_err.tolist(), stage="curate", reason=why))
        parts.append(f"{100 * frac:.3g} % added in quadrature per point: {why}")
    if s.entry in D.ENERGY_SYSTEMATIC:  # Pruitt above 100 MeV (12-10): energy-dependent, correlated within the set
        e0, e1, f1, why = D.ENERGY_SYSTEMATIC[s.entry]
        frac = f1 * np.clip((s.x - e0) / (e1 - e0), 0.0, None)
        if np.any(frac > 0):  # review C: a shape component only, not in y_err
            if s.entry in D.DRIFT_GROUP:  # Kyle 12-10 (E): one mode shared by the LANSCE analog family
                grp = D.DRIFT_GROUP[s.entry]
            else:
                grp = D.RUN_CONFIGURATION.get(s.subentry, {}).get("group", f"{s.entry}/config_not_stated")
                grp += "/high_energy_drift"
            s.norm_components.append((grp, f1, why, {
                "kind": "shape", "form": "linear above E0", "E0_MeV": e0, "E1_MeV": e1, "fraction_at_E1": f1,
                "zero_mean": True}))
            parts.append(f"energy-dependent drift above {e0:g} MeV (linear to {100 * f1:g} % at {e1:g} MeV) carried "
                         f"only as the correlated zero-mean shape component {grp} (not in y_err)")
    if s.subentry in D.LOW_E_SET_SYSTEMATIC and np.any(s.x < D.LOW_E_SET_SYSTEMATIC[s.subentry][0]):  # (H)
        emax, f, why = D.LOW_E_SET_SYSTEMATIC[s.subentry]
        s.norm_components.append((f"{s.subentry}/low_energy", f, why, {
            "kind": "shape", "form": "step below E_max", "E_max_MeV": emax, "zero_mean": True}))
        parts.append(f"set-specific low-energy systematic {100 * f:g} % below {emax:g} MeV as a zero-mean shape "
                     f"component {s.subentry}/low_energy (not in y_err)")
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
        avg, keep = Combine.average([o.points() for o in sets])
        base.chain = Chain([Combine(how="average", inputs=[o.chain.to_json() for o in sets],
                                    reason=D.POINTER_AVERAGE[sub])])
        base.select(keep)
        base.y, base.y_err = avg.y, avg.y_err
        base.y_err_stat, base.y_err_sys_point = avg.aligned["y_err_stat"], avg.aligned["y_err_sys_point"]
        mean, half_spread, common = avg.y, avg.aligned["y_err_sys_point"], avg.x
        base.columns = []
        pointers = ", ".join(o.pointer for o in sets)
        base.pointer = ""
        base.error_model = (f"weighted mean of pointers {pointers} (two samples, one run); "
                            f"per-point = statistical (+) half the difference of the pointers (median "
                            f"{np.median(half_spread / mean):.2%}); normalisation {100 * base.norm_err:.3g} % "
                            f"({base.norm_err_source})")
        base.notes.append(f"{D.POINTER_AVERAGE[sub]}; {common.size} common energies")
        result.repaired.append(f"{sub}: pointers {pointers} averaged at {common.size} "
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
_NATURAL = re.compile(r"natur|NAT=", re.I)  # not "radiogenic" (13569018, review bug 1)
#: not plain "isotopic": "natural isotopic composition" (22072001) is a natural sample
_ENRICHED = re.compile(r"enrich|ENR=|isotopically (?:pure|separated|enriched)|separated isotope", re.I)
_COMPOUND = re.compile(r"oxide|\b[A-Z][a-z]?\d?O\d\b|\bO2\b|H2O|water|D2O|CO2|carbonate|teflon|nitride|fluoride|"
                       r"chloride|zircaloy|alloy|compound|powder", re.I)
NATURAL_SOURCE = None  # filled lazily: periodictable version and table


def natural_abundances(Z: int) -> list[list]:
    """[[A, Z, atom fraction], ...] of the natural element (periodictable: CIAAW representative abundances)."""
    from periodictable import elements

    if Z in D.NATURAL_ABUNDANCE_SUPPLEMENT:
        return [[A, Z, f] for A, f in D.NATURAL_ABUNDANCE_SUPPLEMENT[Z][0]]
    el = elements[Z]
    iso = [[int(A), int(Z), float(el[A].abundance) / 100.0] for A in el.isotopes if el[A].abundance > 0]
    tot = sum(f for _, _, f in iso)
    return [[A, z, f / tot] for A, z, f in iso]


def natural_source(Z: int | None = None) -> str:
    import periodictable

    if Z in D.NATURAL_ABUNDANCE_SUPPLEMENT:
        return D.NATURAL_ABUNDANCE_SUPPLEMENT[Z][1]
    return (f"IUPAC/CIAAW representative isotopic abundances as tabulated by periodictable {periodictable.__version__} "
            "(centre of the CIAAW range; Pb and Ar per periodictable's notes)")


def _symbol(Z: int) -> str:
    from periodictable import elements

    return elements[Z].symbol


_LIST_ITEM = re.compile(r"\b(\d{1,3})\s*-?\s*([A-Z][A-Za-z]?)\s*\(\s*<?\s*(\d+(?:\.\d+)?)\s*%?\s*\)")


def isotope_listing(text: str, Z: int, A: int) -> list | None:
    """[[A, Z, fraction], ...] from an isotopic-composition listing in SAMPLE ('206Pb (92.4%), 207Pb (7.6%)'): the
    items of element Z, split into one listing per sample where the mass number restarts (13569018 lists R206, R208 and
    natural Pb); the listing with the largest fraction of the coded isotope A. None without a listing of A."""
    sym = _symbol(Z).lower()
    items = [(int(m.group(1)), float(m.group(3)) / 100.0) for m in _LIST_ITEM.finditer(text)
             if m.group(2).lower() == sym]
    runs, cur = [], []
    for a, f in items:
        if cur and a <= cur[-1][0]:
            runs.append(cur)
            cur = []
        cur.append((a, f))
    if cur:
        runs.append(cur)
    runs = [r for r in runs if any(a == A for a, _ in r)]
    if not runs:
        return None
    best = max(runs, key=lambda r: dict(r)[A])
    return [[a, Z, f] for a, f in best]


def composition(s: IntegralSet) -> dict:
    """The composition block of a forward set (inverse sets: the beam nucleus, isotopic by construction)."""
    A, Z = s.nucleus
    if s.kinematics == "inverse":
        return {"kind": "isotopic", "isotopes": [[A, Z, 1.0]], "fraction_err": None,
                "source": "inverse kinematics: a separated secondary beam of one nucleus", "other_elements": "",
                "note": "the target is hydrogen (CH2 or H2): the authors' carbon subtraction, if any, as published"}
    block = _composition(s)
    block.setdefault("composition_corrected_by_authors", None)
    corr = D.AUTHOR_CORRECTED.get(s.subentry)
    if corr is not None:  # Kyle 12-10 (B): the authors' pure-isotope values, never composition-weighted
        block["measured_sample_isotopes"] = corr.get("measured") or block.get("isotopes")
        block.update(kind="isotopic", isotopes=[[A, Z, 1.0]], fraction_err=None,
                     composition_corrected_by_authors={k: corr[k] for k in ("quote", "source", "systematic")},
                     note=(f"corrected to pure {A}{_symbol(Z)} by the authors ({corr['source']}): no composition "
                           "weights (elm_integral.AUTHOR_CORRECTED)" + (f"; {corr['note']}" if corr.get("note") else "")))
        block.pop("lower_bound", None)
        if "isotope_coded" in block:
            block["isotope_coded"] = {"action": "author_corrected", "source": corr["source"]}
    ren = D.AUTHOR_RENORMALISED.get(s.subentry)
    if ren is not None:  # Kyle 12-10: an author renormalisation (Finlay 13569010), not an isotopic correction
        block.update(kind="isotopic", isotopes=[[A, Z, 1.0]], fraction_err=None, composition_corrected_by_authors=None,
                     renormalised_by_authors={k: ren[k] for k in ("quote", "source", "shift", "reference")},
                     source=ren["source"], note=ren["note"])
        for k in ("lower_bound", "isotope_coded", "recoded_from"):
            block.pop(k, None)
    return block


def _isotope_coded(s: IntegralSet, other: str) -> dict | None:
    """Kyle 12-10 (A): the paper / EXFOR-text decision for an isotope-coded sample (elm_integral.ISOTOPE_CODED)."""
    A, Z = s.nucleus
    dec = D.ISOTOPE_CODED.get(s.subentry)
    if dec is None:
        return None
    act, src = dec["action"], dec["source"]
    base = {"fraction_err": None, "other_elements": other, "isotope_coded": {"action": act, "source": src}}
    if act == "natural":
        return {**base, "kind": "natural", "isotopes": natural_abundances(Z), "source": natural_source(Z),
                "note": f"EXFOR codes {A}{_symbol(Z)}; natural sample ({src})", "recoded_from": [A, Z]}
    if act == "isotopic":
        iso = dec["isotopes"]
        if iso == "exfor_listing":
            iso = isotope_listing(s.sample, Z, A)
        mine = sum(f for a, _, f in iso if a == A)
        return {**base, "kind": "isotopic" if mine >= D.ISOTOPIC_MIN else "enriched", "isotopes": iso,
                "source": src, "note": f"{A}{_symbol(Z)} {mine:.4g} ({src})"}
    if act in ("abundance", "unfolded", "author_corrected"):
        nat = {a: f for a, _, f in natural_abundances(Z)}.get(A, 0.0)
        out = {**base, "kind": "isotopic", "isotopes": [[A, Z, None]], "source": src,
               "note": f"isotope-coded, composition not stated; kept as {A}{_symbol(Z)}: {src}"}
        if act == "abundance":
            out["lower_bound"] = nat
            out["note"] += (f" (natural abundance {nat:.4g} >= {D.ISOTOPE_CODED_KEEP_ABUNDANCE:.0%}, "
                            "ISOTOPE_CODED_KEEP_ABUNDANCE)")
        return out
    return {**base, "kind": "unknown", "isotopes": [[A, Z, None]], "source": src,
            "note": f"isotope-coded, composition not established ({act}): {src}"}


def _composition(s: IntegralSet) -> dict:
    A, Z = s.nucleus
    override = D.COMPOSITION_OVERRIDES.get(s.subentry)
    text = s.sample
    compound = _COMPOUND.search(text)
    other = ("compound or chemical sample ('" + compound.group(0) + "' in EXFOR SAMPLE); the other elements' "
             "contribution as subtracted by the authors") if compound else ""
    coded = _isotope_coded(s, other) if override is None and A != 0 else None
    if coded is not None:
        return coded
    if override is not None:
        block = {"kind": override["kind"], "fraction_err": override.get("fraction_err"),
                 "other_elements": override.get("other_elements", other), "note": override.get("note", "")}
        block["isotopes"] = natural_abundances(Z) if override.get("element_natural") else override["isotopes"]
        for k in ("lower_bound", "assumed_enrichment"):
            if k in override:
                block[k] = override[k]
        block["source"] = override.get("source", "EXFOR SAMPLE / METHOD text, read by hand "
                                                 "(elm_integral.COMPOSITION_OVERRIDES)")
        return block
    if A == 0:
        return {"kind": "natural", "isotopes": natural_abundances(Z), "fraction_err": None,
                "source": natural_source(Z), "other_elements": other, "note": ""}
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
    listing = isotope_listing(text, Z, A)
    if listing:
        mine = next(f for a, _, f in listing if a == A)
        kind = "isotopic" if mine >= D.ISOTOPIC_MIN else "enriched"
        return {"kind": kind, "isotopes": listing, "fraction_err": None,
                "source": "EXFOR SAMPLE text (isotopic composition listed)", "other_elements": other,
                "note": f"{A}{_symbol(Z)} {mine:.4g}; the listing with the largest {A}{_symbol(Z)} fraction"}
    for key in (s.subentry, s.entry):
        if key in D.ENRICHMENT:
            low, src = D.ENRICHMENT[key]
            return {"kind": "isotopic" if low >= D.ISOTOPIC_MIN else "enriched", "isotopes": [[A, Z, None]],
                    "fraction_err": None, "source": src, "other_elements": other, "lower_bound": low,
                    "note": f"{A}{_symbol(Z)} at least {low:.0%} (elm_integral.ENRICHMENT)"}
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
        return {"kind": "natural", "isotopes": natural_abundances(Z), "fraction_err": None, "source": natural_source(Z),
                "other_elements": other, "note": f"EXFOR codes the sample as {A}{_symbol(Z)}; SAMPLE says natural",
                "recoded_from": [A, Z]}
    nat = {a: f for a, _, f in natural_abundances(Z)}.get(A, 0.0)
    if D.ISOTOPE_CODED_FLAG_RULE:  # Kyle 12-10 (A): no ">= natural abundance" rule; decided per record from its paper
        return {"kind": "unknown", "isotopes": [[A, Z, None]], "fraction_err": None, "source": "none stated",
                "other_elements": other, "isotope_coded": {"action": "not_reviewed", "source": ""},
                "note": (f"EXFOR codes {A}{_symbol(Z)} and states no composition (natural abundance {nat:.4g}); not in "
                         "elm_integral.ISOTOPE_CODED: unknown until its paper is read")}
    if nat >= D.ISOTOPIC_MIN:
        return {"kind": "isotopic", "isotopes": [[A, Z, None]], "fraction_err": None,
                "source": f"none stated; natural abundance of {A}{_symbol(Z)} is {nat:.4g} ({natural_source(Z)})",
                "other_elements": other, "lower_bound": nat,
                "note": (f"EXFOR codes {A}{_symbol(Z)} and states no composition; natural or enriched, the sample is "
                         f"at least {nat:.1%} {A}{_symbol(Z)}, so isotopic by the >= {D.ISOTOPIC_MIN:.0%} rule "
                         "(decision 7)")}
    if _ENRICHED.search(text):
        return {"kind": "unknown", "isotopes": [[A, Z, None]], "fraction_err": None, "source": "EXFOR SAMPLE text",
                "other_elements": other, "note": "enriched sample, enrichment not stated in EXFOR"}
    return {"kind": "unknown", "isotopes": [[A, Z, None]], "fraction_err": None, "source": "none stated",
            "other_elements": other, "note": "isotopic code, no enrichment or composition stated in EXFOR"}



# ---------------------------------------------------------------------------
# Sample thickness and resonance-region self-shielding (Kyle 12-10, F)
# ---------------------------------------------------------------------------

_NUM = r"(\d+(?:\.\d*)?|\.\d+)"
_THICK_N = re.compile(_NUM + r"\s*(?:\+-?\s*[\d.]+\s*)?(?:atoms?|nuclei|nucleii|at\.?)\s*/\s*(?:b\b|barn)", re.I)
_THICK_AND = re.compile(_NUM + r"\s+AND\s+" + _NUM + r"\s*(?:atoms?|nuclei|nucleii|at\.?)\s*/\s*(?:b\b|barn)", re.I)
_THICK_INV = re.compile(_NUM + r"\s*(?:\+-?\s*[\d.]+\s*)?b(?:arns?)?\s*/\s*(atoms?|at\b|molecules?)", re.I)
_THICK_CM2 = re.compile(_NUM + r"\s*[x*]\s*10\s*\*\*\s*\(?(\d+)\)?\s*(?:atoms?|nuclei|nucleii)\s*/\s*"
                        r"(?:sq\.?\s*cm|cm\s*\*?\*?\s*2)", re.I)


def sample_thickness(text: str) -> dict:
    """Areal density (atoms/b) stated in an EXFOR SAMPLE text: "x atoms/b", "inverse thickness x b/atom", "x*10**N
    atoms/cm2". Several samples: all values, the largest used for the shielding estimate. {"atoms_per_b": None,
    "source": "not stated"} otherwise (g/cm2 and lengths are not converted)."""
    vals = []
    for m in _THICK_AND.finditer(text):  # "X AND Y ATOMS/BARN" (two samples, one unit)
        vals.append(float(m.group(1)))
    for m in _THICK_N.finditer(text):
        vals.append(float(m.group(1)))
    for m in _THICK_INV.finditer(text):
        v = float(m.group(1))
        if v > 0:
            vals.append(1.0 / v)
    for m in _THICK_CM2.finditer(text):
        vals.append(float(m.group(1)) * 10.0 ** (int(m.group(2)) - 24))
    vals = [v for v in vals if 0 < v < 100]
    if not vals:
        return {"atoms_per_b": None, "all_atoms_per_b": [], "source": "not stated in EXFOR SAMPLE (atoms/b)"}
    return {"atoms_per_b": max(vals), "all_atoms_per_b": vals, "source": "EXFOR SAMPLE text"
            + (" (several samples: the largest)" if len(vals) > 1 else "")}


def _shielding_s(E: np.ndarray) -> np.ndarray:
    out = np.zeros_like(E, dtype=float)
    lo = 0.0
    for emax, sv in D.SELF_SHIELDING_S:
        out[(E >= lo) & (E < emax)] = sv
        lo = emax
    return out


def self_shielding(x, y, thickness: dict, e_max: float) -> dict | None:
    """The shape component of the resonance-region self-shielding (elm_integral section F), or None above it."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = (x < min(e_max, D.SELF_SHIELDING_S[-1][0])) & np.isfinite(y)
    if not m.any():
        return None
    edges = log_bins(max(x[m].min(), 1e-6), x[m].max() * (1 + 1e-9), 1.25)
    E, frac = [], []
    n = thickness.get("atoms_per_b")
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = m & (x >= lo) & (x < hi)
        if not k.any():
            continue
        e = float(np.sqrt(lo * hi))
        tau = n * float(np.median(y[k])) if n else D.SELF_SHIELDING_DEFAULT_TAU
        E.append(e)
        frac.append(float(min(D.SELF_SHIELDING_CAP, tau * _shielding_s(np.array([e]))[0])))
    if not frac or max(frac) <= 0:
        return None
    return {"fraction": max(frac), "kind": "shape", "form": "tabulated", "E_MeV": E, "fraction_profile": frac,
            "zero_mean": True, "thickness_atoms_per_b": n,
            "tau_assumed": None if n else D.SELF_SHIELDING_DEFAULT_TAU,
            "sign": "transmission data are biased low by the shielding; carried as a zero-mean 1-sigma mode of this size",
            "source": D.SELF_SHIELDING_SOURCE}


def assign_composition(result: IntegralResult) -> None:
    for s in result.sets:
        s.composition = composition(s)
        A, Z = s.nucleus
        natural = s.composition["kind"] == "natural" or (s.composition["kind"] == "compound" and A == 0)
        if s.kinematics == "inverse":
            s.file_target = s.nucleus
        elif natural and (0, Z) in D.natural_as_isotope():
            s.file_target, s.natural_target = D.natural_as_isotope()[(0, Z)][0], True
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
        if "isotope_coded" in s.composition:  # Kyle 12-10 (A): every isotope-coded record without a stated composition
            ic_ = s.composition["isotope_coded"]
            result.flagged.append(f"{s.key} ({_label(s.nucleus)}): isotope-coded, no composition in EXFOR: "
                                  f"{ic_['action']} ({ic_['source']})")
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


def norm_group(s: IntegralSet) -> str:
    if s.entry in D.NORM_GROUP_BY_SUBENTRY:
        return s.subentry
    if s.entry in D.NORM_GROUP_BY_TARGET:
        return f"{s.entry}/{_label(s.nucleus)}"
    return s.entry


@lru_cache(maxsize=1)
def resonance_table() -> dict[tuple[int, int], dict]:
    """{(A, Z): row} of external/resonance_limits.csv (D0 and the first ENDF/B-VIII.1 resonance range)."""
    import csv

    path = Path(spec.REPO_ROOT) / D.RESONANCE_TABLE
    rows = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    out = {}
    for r in csv.DictReader(rows):
        out[(int(r["A"]), int(r["Z"]))] = r
    return out


def low_energy_limit(target: tuple[int, int], sets) -> tuple[float, str, dict]:
    """(limit MeV, reason, details) below which a target's sigma_tot points are not written (review default b):
    the floor (elm_integral.E_FLOOR_MEV: 1 eV, or 10 keV with RAISE_E_FLOOR_TO_10KEV); then, unless the target is a smooth-potential case (12C), the lower of (a) the energy where the
    averaging width AVERAGING_FRACTION * E covers LEVEL_SPACINGS s-wave spacings D0 (RIPL-3) and (b) the top of the
    evaluated resolved-resonance range (ENDF/B-VIII.1, LRU = 1), whichever exist; then fluctuation.boundary on the data
    above that, if it is higher. A natural target uses its most abundant isotope. Manual overrides:
    elm_integral.RESOLVED_MAX_MEV."""
    from . import fluctuation

    t = tuple(target)
    det: dict = {"floor_MeV": D.E_FLOOR_MEV}
    if t in D.RESOLVED_MAX_MEV:
        v, why = D.RESOLVED_MAX_MEV[t]
        return max(v, D.E_FLOOR_MEV), f"manual: {why}", {**det, "manual_MeV": v}
    if t in D.E_LOW_TABLE:  # Kyle 12-10 (I): the averaging diagnostic's per-target limits, +-1 factor-2 bin
        e_low, guard, note = D.E_LOW_TABLE[t]
        smooth = D.SMOOTH_MIN_MEV.get(t, D.SMOOTH_MIN_DEFAULT[D.corpus_of(t if t[0] else (1, t[1]))])
        if not D.E_LOW_WRITE_CUT:  # diagnostic build (E_low refresh): every point to the floor, limits unchanged
            cut = D.E_FLOOR_MEV
            use = smooth if e_low is None else e_low
            why = (f"E_low refresh build (elm_integral.E_LOW_WRITE_CUT off): written from the floor "
                   f"{D.E_FLOOR_MEV:g} MeV, used by default from {use:g} MeV")
        elif e_low is None:
            cut, use = max(guard, D.E_FLOOR_MEV), smooth
            why = (f"no usable low-energy average at f = {D.AVERAGING_FRACTION:g} ({note}): written from the "
                   f"I <= 0.3 E guard {guard:g} MeV, used by default from the smooth region {smooth:g} MeV")
        else:
            cut, use = max(e_low / 2, D.E_FLOOR_MEV), e_low
            why = (f"E_low = {e_low:g} MeV (f = {D.AVERAGING_FRACTION:g}, X = {D.FLUCTUATION_THRESHOLD:.0%}"
                   + (f"; {note}" if note else "") + f"): written from E_low / 2 = {cut:.4g} MeV (one factor-2 bin "
                   "below), used by default from E_low")
        det.update(E_low_MeV=e_low, guard_MeV=guard, default_use_from_MeV=use, default_use_reason=why,
                   source=D.E_LOW_TABLE_SOURCE)
        return cut, why, det
    if t in D.SMOOTH_POTENTIAL:
        base, why = D.E_FLOOR_MEV, D.SMOOTH_POTENTIAL[t]
    else:
        A, Z = t
        if A == 0:
            A = max(natural_abundances(Z), key=lambda r: r[2])[0]
            det["isotope_used"] = f"{A}{_symbol(Z)} (most abundant)"
        row = resonance_table().get((A, Z), {})
        if D.corpus_of((A, Z)) == "elm" and D.HEAVY_LIMIT_FROM_CALIBRATION_AVERAGING:
            return _heavy_limit(t, (A, Z), row, sets, det)
        cands = []
        if row.get("D0_eV"):
            e_d0 = D.LEVEL_SPACINGS * float(row["D0_eV"]) * 1e-6 / D.AVERAGING_FRACTION
            det.update(D0_eV=float(row["D0_eV"]), level_spacing_MeV=e_d0)
            cands.append((e_d0, f"{D.AVERAGING_FRACTION:.0%}-of-E averaging covers {D.LEVEL_SPACINGS:g} D0 "
                                f"(D0 = {float(row['D0_eV']):.4g} eV, RIPL-3)"))
        if row.get("range1_LRU") == "1" and row.get("range1_EH_eV"):
            e_rr = float(row["range1_EH_eV"]) * 1e-6
            det["endf_resolved_top_MeV"] = e_rr
            cands.append((e_rr, f"top of the ENDF/B-VIII.1 resolved-resonance range ({e_rr:.4g} MeV)"))
        elif (row.get("range1_LRU") == "0" and row.get("range1_EH_eV") and D.LRU0_AS_STRUCTURE
              and D.corpus_of(t if t[0] else (A, Z)) == "elm_light"):
            # review B item 6: a light evaluation's LRU = 0 range (no parameters, tabulated structure)
            e0 = float(row["range1_EH_eV"]) * 1e-6
            det["endf_lru0_top_MeV"] = e0
            if e0 <= D.LRU0_MAX_MEV:
                cands.append((e0, f"top of the ENDF/B-VIII.1 LRU = 0 range ({e0:.4g} MeV): structure present, "
                                  "light target (review B)"))
        if cands:
            base, why = min(cands)
        else:
            base, why = D.E_FLOOR_MEV, f"no D0 and no evaluated resolved range: the {D.E_FLOOR_MEV * 1e6:g} eV floor"
        base = max(base, D.E_FLOOR_MEV)
    above = []
    for s in sets:
        m = s.x >= base
        if m.sum() >= 30:
            above.append((s.key, s.x[m], s.y[m], s.y_err[m]))
    thr = D.FLUCTUATION_THRESHOLD if D.corpus_of(t if t[0] else (1, t[1])) == "elm" else 0.25
    b, bwhy = fluctuation.boundary(above, threshold=thr) if above else (None, "no dense set above the limit")
    det.update(base_MeV=base, boundary_MeV=b, fluctuation_threshold=thr)
    if b is not None and b > base and thr == D.FLUCTUATION_THRESHOLD:  # heavy, not in E_LOW_TABLE (Kyle 12-10, I)
        use = f"fluctuation above X = {thr:.0%} up to {b:.4g} MeV: {bwhy}"
        det.update(default_use_from_MeV=b, default_use_reason=use)
        return base, f"{why}; used by default from {b:.4g} MeV ({use})", det
    if b is not None and b > base:
        return b, f"fluctuation.boundary above {base:.4g} MeV ({why}): {bwhy}", det
    return base, why, det


def _heavy_limit(t, iso, row, sets, det) -> tuple[float, str, dict]:
    """Heavy targets (Kyle 12-10): the level-spacing criterion with the calibration's own averaging width
    (elm_integral.HEAVY_AVERAGING_WIDTH_MEV, I = 0.5 MeV): points are cut only where that width covers fewer than
    LEVEL_SPACINGS s-wave spacings D0 (none of the heavy targets: D0 <= 90 keV), never below the global floor. The
    ENDF resolved-range top and fluctuation.boundary are recorded as region flags in limit_details, not cuts."""
    from . import fluctuation

    width = D.HEAVY_AVERAGING_WIDTH_MEV
    det["calibration_averaging_width_MeV"] = width
    base, why = D.E_FLOOR_MEV, (f"global floor {D.E_FLOOR_MEV * 1e3:g} keV: the calibration's averaging width "
                                f"I = {width:g} MeV covers >= {D.LEVEL_SPACINGS:g} D0")
    if row.get("D0_eV"):
        d0 = float(row["D0_eV"]) * 1e-6
        det.update(D0_eV=float(row["D0_eV"]), spacings_in_width=width / d0)
        why += f" (D0 = {d0 * 1e3:.4g} keV, RIPL-3: {width / d0:.1f} spacings)"
        if width < D.LEVEL_SPACINGS * d0:  # the width does not average the resonances: the 5 %-of-E energy
            base = max(D.E_FLOOR_MEV, D.LEVEL_SPACINGS * d0 / D.AVERAGING_FRACTION)
            why = (f"I = {width:g} MeV covers fewer than {D.LEVEL_SPACINGS:g} D0 (D0 = {d0 * 1e3:.4g} keV): the "
                   f"{D.AVERAGING_FRACTION:.0%}-of-E criterion")
    else:
        why += " (no RIPL-3 D0)"
        if D.D0_FALLBACK_NEAREST_EVEN_EVEN:  # review C: nearest-A even-even isotope of the element, unscaled, flagged
            A, Z = iso
            cands = [(abs(a - A), a) for (a, z), r in resonance_table().items()
                     if z == Z and a % 2 == 0 and Z % 2 == 0 and r.get("D0_eV")]
            if cands:
                a = min(cands)[1]
                d0 = float(resonance_table()[(a, Z)]["D0_eV"]) * 1e-6
                det.update(D0_fallback={"from": f"{a}{_symbol(Z)}", "D0_eV": d0 * 1e6, "scaled": False},
                           spacings_in_width=width / d0)
                why += f"; D0 fallback {a}{_symbol(Z)} ({d0 * 1e3:.4g} keV, unscaled): {width / d0:.1f} spacings"
                if width < D.LEVEL_SPACINGS * d0:
                    base = max(D.E_FLOOR_MEV, D.LEVEL_SPACINGS * d0 / D.AVERAGING_FRACTION)
    if row.get("range1_LRU") == "1" and row.get("range1_EH_eV"):
        det["endf_resolved_top_MeV"] = float(row["range1_EH_eV"]) * 1e-6  # flag only
    above = [(s.key, s.x[s.x >= base], s.y[s.x >= base], s.y_err[s.x >= base]) for s in sets
             if (s.x >= base).sum() >= 30]
    b, bwhy = fluctuation.boundary(above) if above else (None, "no dense set above the limit")
    det.update(base_MeV=base, boundary_MeV=b, boundary_reason=bwhy, flags_not_cuts=(
        "endf_resolved_top_MeV and boundary_MeV are region flags (Kyle 12-10): the calibration's averaging handles "
        "the region below them, with the residual fluctuation as an uncertainty"))
    return base, why, det


def compute_low_energy_limits(result: IntegralResult) -> list[str]:
    """result.limits for every sigma_tot file target; lines for the log."""
    by: dict = {}
    for s in result.sets:
        by.setdefault(tuple(s.file_target), []).append(s)
    lines = []
    for t, ss in sorted(by.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        result.limits[t] = low_energy_limit(t, ss)
        v, why, _ = result.limits[t]
        lines.append(f"{_label(t):8s} {v:.4g} MeV: {why}")
    return lines


def to_records(result: IntegralResult) -> None:
    """Energy window, point cuts, regions, and the JSON records (not yet evaluated or written)."""
    result.records = []
    if result.sector == "neutron_total" and not result.limits:
        result.repaired += [f"low-energy limit {line}" for line in compute_low_energy_limits(result)]
    for s in result.sets:
        why = _window(s, result)
        if why is not None:
            result.dropped.append(f"{s.key} ({_label(s.nucleus)}): {why}")
            continue
        result.records.append(_record(s, result.limits))
        if s.entry not in result.bibtex:
            result.bibtex[s.entry] = bibtex(s.entry)


def _window(s: IntegralSet, result: IntegralResult) -> str | None:
    units = "MeV/u" if s.kinematics == "inverse" else "MeV"
    keep = s.x <= D.E_MAX
    if not keep.any():
        return f"no point at or below {D.E_MAX:g} MeV{'/u' if s.kinematics == 'inverse' else ''}"
    if not keep.all():
        s.notes.append(f"{int((~keep).sum())} of {s.n} point(s) above {D.E_MAX:g} MeV"
                       f"{' per nucleon' if s.kinematics == 'inverse' else ''} removed")
        s.cut(keep, Window(hi=D.E_MAX, removed=np.flatnonzero(~keep).tolist(), units=units,
                           reason="the curated energy range (elm_integral.E_MAX)"))
    if s.subentry in D.POINT_ENERGY_MAX:
        emax, why = D.POINT_ENERGY_MAX[s.subentry]
        k = s.x <= emax
        if not k.any():
            return f"no point below {emax:g} MeV: {why}"
        if not k.all():
            s.notes.append(f"points above {emax:g} MeV removed ({int((~k).sum())} of {s.n}): {why}")
            result.repaired.append(f"{s.key}: {int((~k).sum())} of {s.n} points above {emax:g} MeV removed")
            s.cut(k, Window(hi=emax, removed=np.flatnonzero(~k).tolist(), units=units, reason=why))
    nonpos = s.y <= 0
    if nonpos.any():
        # kept (review bug 2): dropping them biases energy averages upward; the likelihood is Gaussian in sigma
        s.notes.append(f"{int(nonpos.sum())} of {s.n} point(s) <= 0 kept (transmission data at resonance minima; "
                       "removing them would bias an energy average upward)")
    if s.sector == "neutron_total":  # (the hold-out sector starts at HOLDOUT_E_MIN)
        limit, why, _ = result.limits.get(tuple(s.file_target), (D.E_FLOOR_MEV, "floor", {}))
        low = s.x < limit
        if low.all():
            return f"every point below the low-energy limit {limit:.4g} MeV ({why})"
        if low.any():
            s.notes.append(f"{int(low.sum())} of {s.n} point(s) below {limit:.4g} MeV removed: {why}")
            s.cut(~low, Window(lo=limit, removed=np.flatnonzero(low).tolist(), reason=why))
        band = D.EXCLUDED_BANDS_MEV.get(tuple(s.file_target))
        if band is not None:  # review B item 6: resonances between smooth regions (12C 2.08-4.5 MeV)
            lo, hi, bwhy = band
            inb = (s.x >= lo) & (s.x < hi)
            if inb.all():
                return f"every point in the excluded band {lo:g}-{hi:g} MeV ({bwhy})"
            if inb.any():
                s.notes.append(f"{int(inb.sum())} of {s.n} point(s) in {lo:g}-{hi:g} MeV removed: {bwhy}")
                s.cut(~inb, Drop(removed=np.flatnonzero(inb).tolist(), rule=f"band {lo:g}-{hi:g} MeV", reason=bwhy))
    order = np.argsort(s.x, kind="stable")
    if np.any(np.diff(s.x) < 0):
        s.chain.append(Sort(order=order.tolist()))
        for attr in ("x", "x_err", "y", "energy_resolution", "bin_width", "y_err", "y_err_stat", "y_err_sys_point"):
            v = getattr(s, attr)
            if v is not None:
                setattr(s, attr, np.asarray(v)[order])
        s.columns = [(lab, v[order], b[order]) for lab, v, b in s.columns]
    return None


def _list(v):
    return None if v is None else [None if not np.isfinite(a) else float(a) for a in np.asarray(v, dtype=float)]


def _record(s: IntegralSet, limits: dict | None = None) -> serialize.Record:
    sector = s.sector
    projectile = "neutron" if sector.startswith("neutron") else "proton"
    data: dict = {"x": _list(s.x), "y": _list(s.y), "y_err": _list(s.y_err)}
    chain = Chain(s.chain)
    if s.kinematics == "inverse":
        A, Z = s.nucleus
        data["energy_per_nucleon"] = _list(s.x)
        data["x"] = _list(chain.record(Frame(kind="inverse_to_forward", target=[A, Z]), s.points()).x)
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
    out_of_domain = "inverse-kinematics" if s.kinematics == "inverse" else (
        "deformed" if sector == D.HOLDOUT_SECTOR or tuple(s.file_target) in D.DEFORMED_TARGETS else None)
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
    payload["normalization_components"] = [
        {"group": c[0], "fraction": float(c[1]), "reason": c[2], **(c[3] if len(c) > 3 else {"kind": "scale"})}
        for c in (s.norm_components or [(norm_group(s), s.norm_err, "")])]
    payload["composition"] = s.composition
    if s.subentry in D.RUN_CONFIGURATION:
        payload["run_configuration"] = dict(D.RUN_CONFIGURATION[s.subentry])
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
        lim, why, det = (limits or {}).get(t, (D.E_FLOOR_MEV, "floor", {}))
        smooth = D.SMOOTH_MIN_MEV.get(t, D.SMOOTH_MIN_DEFAULT[corpus])
        payload["regions"] = {"low_energy_limit_MeV": lim, "smooth_min_MeV": smooth, "limit_reason": why,
                              "limit_details": det,
                              **({"excluded_band_MeV": list(D.EXCLUDED_BANDS_MEV[t][:2]),
                                  "excluded_band_reason": D.EXCLUDED_BANDS_MEV[t][2]}
                                 if t in D.EXCLUDED_BANDS_MEV else {}),
                              "note": ("points below low_energy_limit_MeV are not written (decision 3, review default b); "
                                       "between it and smooth_min_MeV the data are resonances or fluctuations to be "
                                       "energy-averaged with the residual fluctuation as an uncertainty "
                                       "(nn_corpora.fluctuation); above, smooth")}
    if sector in ("neutron_total", D.HOLDOUT_SECTOR):  # Kyle 12-10 (F): thickness metadata and self-shielding
        th = dict(D.THICKNESS_OVERRIDE[s.subentry]) if s.subentry in D.THICKNESS_OVERRIDE else sample_thickness(s.sample)
        payload["sample_thickness"] = th
        smooth = (payload.get("regions") or {}).get("smooth_min_MeV", 3.0)
        ss_corr = D.AUTHOR_SELF_SHIELDING_CORRECTED.get(s.entry)
        if ss_corr:
            payload["self_shielding_corrected_by_authors"] = ss_corr
        ss = self_shielding(s.x, s.y, th, smooth) if D.SELF_SHIELDING and not ss_corr else None
        if ss is not None:
            payload["normalization_components"].append({"group": f"{s.subentry}/self_shielding", "reason": (
                "resonance-region self-shielding: tau(E) s(E)" + ("" if th["atoms_per_b"] else
                                                                   " (thickness not stated: tau = ln 2 assumed)")), **ss})
    if s.natural_target:
        payload["natural_target"] = True
    payload["corpus"], ood = D.route(out_of_domain, corpus)  # Kyle 12-10: out-of-domain data in elm_test (switch)
    if ood:
        payload["out_of_domain"] = ood
        payload["out_of_domain_reason"] = D.OUT_OF_DOMAIN[ood]
    if s.kinematics == "inverse":
        process = s.reaction.split(",")[-1]
        payload["inverse_kinematics"] = True
        payload["nucleus"] = serialize.get_exfor_particle_symbol(*s.nucleus)
        payload["measured_quantity"] = D.INVERSE_MEASURED.get(process, "unknown")
        payload["energy_per_nucleon_source"] = "EXFOR incident energy per nucleon (MEV/A, or the total beam energy " \
                                               "divided by A; exfor_tools.parsing.parse_inc_energy)"
        payload["notes"].append("x is the equal-velocity proton energy on the nucleus at rest; the beam energy per "
                                "nucleon is in data.energy_per_nucleon")
    payload["chain"] = chain.to_json()
    return serialize.Record(target=tuple(s.file_target), payload=payload)


# ---------------------------------------------------------------------------
# 7. Selection flags (stage-4 items 3-4): travel with the records, nothing removed here
# ---------------------------------------------------------------------------


def _in_range(x, rng):
    return rng is None or (min(x) >= rng[0] - 1e-9 and max(x) <= rng[1] + 1e-9)


def eval_12c_status(payload: dict) -> dict:
    """Membership of a 12C sigma_tot record in the accepted 12C evaluation set (elm_integral.EVAL_12C_*).

    status: "member" (with e_range_MeV, optional set_aside_e_range_MeV and the alternative group it belongs to),
    "set_aside" or "not_selected" (review B item 10: no status of a non-member starts with "member")."""
    sub = payload["EXFORAccessionNumber"]
    x = payload["data"]["x"]
    if sub in D.EVAL_12C_MEMBERS:
        rng, note = D.EVAL_12C_MEMBERS[sub]
        out = {"status": "member", "e_range_MeV": list(rng) if rng else None, "reason": note}
        if sub in D.EVAL_12C_SET_ASIDE and D.EVAL_12C_SET_ASIDE[sub][0] is not None:
            srng, why = D.EVAL_12C_SET_ASIDE[sub]
            out.update(set_aside_e_range_MeV=list(srng), set_aside_reason=why)
        for group, alt in D.EVAL_12C_ALTERNATIVES.items():
            for option, subs in alt["options"].items():
                if sub in subs:
                    out.update(alternative_group=group, alternative=option, alternative_note=alt["note"])
        return out
    if sub in D.EVAL_12C_SET_ASIDE:
        rng, why = D.EVAL_12C_SET_ASIDE[sub]
        return {"status": "set_aside", "e_range_MeV": list(rng) if rng else None, "reason": why}
    year = int(payload["exfor"].get("year") or 0)
    old = year == 0 or year < 1970
    if old and len(x) <= 3 and _in_range(x, (13.5, 15.0)):
        return {"status": "set_aside", "e_range_MeV": None, "reason": D.EVAL_12C_RULES["single_point_14MeV"]}
    fac = (payload["exfor"].get("facility") or "").upper()
    if (year == 0 or year < D.EVAL_12C_CYCLOTRON_BEFORE) and len(x) <= 30 and min(x) >= 20.0 and max(x) >= 40.0 \
            and min(x) <= 190.0 and ("CYCLO" in fac or "SYNCY" in fac or not fac):
        return {"status": "set_aside", "e_range_MeV": None, "reason": D.EVAL_12C_RULES["cyclotron_40_190"]}
    return {"status": "not_selected", "e_range_MeV": None, "reason": "not in the accepted 12C evaluation set"}


def _eval_status(payload: dict, spec_: dict) -> dict:
    sub = payload["EXFORAccessionNumber"]
    if sub in spec_["members"]:
        rng, note = spec_["members"][sub]
        return {"status": "member", "e_range_MeV": list(rng) if rng else None, "reason": note}
    if sub in spec_["set_aside"]:
        rng, why = spec_["set_aside"][sub]
        return {"status": "set_aside", "e_range_MeV": list(rng) if rng else None, "reason": why}
    return {"status": "not_selected", "e_range_MeV": None, "reason": f"not in {spec_['name']}"}


def _resonance_span(p: dict) -> tuple[float, float] | None:
    """The record's default-use energy span inside the resonance region (below the last self-shielding step)."""
    x = np.asarray(p["data"]["x"], float)
    lo_u, hi_u = (p.get("selection", {}).get("default_use_e_range_MeV") or [None, None])
    m = x < D.SELF_SHIELDING_S[-1][0]
    if lo_u is not None:
        m &= x >= lo_u
    if hi_u is not None:
        m &= x <= hi_u
    return (float(x[m].min()), float(x[m].max())) if m.sum() >= 2 else None


def _thicker_samples(records) -> dict[str, str]:
    """subentry -> reason, for sigma_tot sets with a thinner sibling (Kyle 12-10, F; fixed after the A-K review):
    siblings are sets of the same entry and target that are themselves used by default, compared by their STATED
    thickness (atoms/b in EXFOR SAMPLE or elm_integral.THICKNESS_OVERRIDE; never a thickness derived from sigma), and
    only when their default-use spans overlap in the resonance region. A set is "thicker" when its stated thickness
    exceeds the thinner sibling's by more than elm_integral.THIN_PREFERRED_MIN_RATIO."""
    groups: dict = {}
    for r in records:
        p = r.payload
        if p["sector"] != "neutron_total" or p.get("selection", {}).get("default_use") is not True:
            continue
        if p["EXFORAccessionNumber"][:5] in D.AUTHOR_SELF_SHIELDING_CORRECTED:  # review 12-10: authors corrected it
            continue
        th = p.get("sample_thickness") or {}
        n = th.get("atoms_per_b")
        if not n or th.get("stated") is False:
            continue
        span = _resonance_span(p)
        if span is None:
            continue
        groups.setdefault((p["EXFORAccessionNumber"][:5], tuple(r.target)), []).append((n, span, p))
    out = {}
    s1 = float(_shielding_s(np.array([1.0]))[0])
    for (entry, t), rows in groups.items():
        for n, (a, b), p in rows:
            thinner = []
            for n2, (a2, b2), q in rows:
                lo, hi = max(a, a2), min(b, b2)
                if q is p or n <= D.THIN_PREFERRED_MIN_RATIO * n2 or hi <= lo:
                    continue
                xq, yq = np.asarray(q["data"]["x"], float), np.asarray(q["data"]["y"], float)
                k = (xq >= lo) & (xq <= hi)
                sig = float(np.median(yq[k])) if k.any() else float(np.median(yq))
                excess = (n - n2) * sig * s1  # extra shielding at 1 MeV from the stated thicknesses
                if excess > D.THIN_PREFERRED_MIN_EXCESS:
                    thinner.append((n2, q, excess))
            if thinner:
                n2, q, excess = min(thinner, key=lambda v: v[0])
                out[p["EXFORAccessionNumber"]] = (
                    f"thicker sample of entry {entry} (stated {n:.4g} atoms/b vs {n2:.4g} for the used, overlapping "
                    f"{q['EXFORAccessionNumber']}; extra shielding ~{100 * excess:.1f} % at 1 MeV): thin samples "
                    "preferred in the resonance region (Kyle 12-10)")
    return out


def _used_x(p: dict) -> np.ndarray:
    """The default-use energies of a record (empty unless default_use is True)."""
    sel = p.get("selection") or {}
    x = np.asarray(p["data"]["x"], float)
    if sel.get("default_use") is not True:
        return x[:0]
    a, b = sel.get("default_use_e_range_MeV") or [None, None]
    m = np.ones(x.size, bool)
    if a is not None:
        m &= x >= a
    if b is not None:
        m &= x <= b
    return x[m]


def unique_coverage(records, rec, lost: np.ndarray) -> list[list[float]]:
    """Energy bins (factor D.COVERAGE_BIN_RATIO) holding points of ``rec`` in ``lost`` that NO other default-use
    record of the same sector and target covers (Kyle 12-10: drop a set's range only where others cover it)."""
    lost = np.sort(np.asarray(lost, float))
    if not lost.size:
        return []
    p0 = rec.payload
    others = np.concatenate([_used_x(r.payload) for r in records
                             if r is not rec and tuple(r.target) == tuple(rec.target)
                             and r.payload["sector"] == p0["sector"]
                             and r.payload["EXFORAccessionNumber"] != p0["EXFORAccessionNumber"]] or [np.zeros(0)])
    edges = log_bins(lost[0], lost[-1] * (1 + 1e-9), D.COVERAGE_BIN_RATIO)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        if ((lost >= lo) & (lost < hi)).any() and not ((others >= lo) & (others < hi)).any():
            out.append([float(lo), float(hi)])
    return out


def _apply_thin_preferred(records, log: list[str]) -> None:
    thick = _thicker_samples(records)
    emax = D.SELF_SHIELDING_S[-1][0]
    for r in records:
        p = r.payload
        sub = p["EXFORAccessionNumber"]
        if sub not in thick:
            continue
        sel = p["selection"]
        key = sub + (f"#{p['pointer']}" if p.get("pointer") else "")
        x = _used_x(p)
        gaps = unique_coverage(records, r, x[x < emax]) if D.DROP_ONLY_WHERE_COVERED else []
        if gaps:  # unique coverage: keep the set; its self-shielding shape component carries the thickness
            sel["flags"].append(f"thicker sample kept for unique coverage {gaps} MeV: {thick[sub]}; the "
                                "self-shielding component carries the thickness difference")
            log.append(f"thick sample {key} ({p['target']}): kept, unique coverage in {gaps} MeV")
            continue
        old = sel.get("default_use_e_range_MeV") or [None, None]
        sel["default_use_e_range_MeV"] = [max(emax, old[0]) if old[0] is not None else emax, old[1]]
        sel["reasons"].append(thick[sub] + "; the range below is covered by other default-use sets (coverage check)")
        log.append(f"thick sample {key} ({p['target']}): not used below {emax:g} MeV by default (covered): {thick[sub]}")


def _apply_coverage_checked_trims(records, log: list[str]) -> None:
    """Range trims of D.COVERAGE_CHECKED_TRIMS hold only where other default-use sets cover the trimmed energies; where
    they do not, the set is kept there with a zero-mean shape systematic sized from the observed drift (Kyle 12-10)."""
    for r in records:
        p = r.payload
        sub = p["EXFORAccessionNumber"]
        if sub not in D.COVERAGE_CHECKED_TRIMS or p["sector"] != "neutron_total":
            continue
        e_cut, frac, why = D.COVERAGE_CHECKED_TRIMS[sub]
        x = np.asarray(p["data"]["x"], float)
        gaps = unique_coverage(records, r, x[x > e_cut])
        sel = p["selection"]
        if gaps:
            rng = sel.get("default_use_e_range_MeV") or [None, None]
            sel["default_use_e_range_MeV"] = [rng[0], None]
            p["normalization_components"].append({"group": f"{sub}/drift_above_{e_cut:g}MeV", "fraction": frac,
                                                  "kind": "shape", "form": "step above E_min", "E_min_MeV": e_cut,
                                                  "zero_mean": True, "reason": why})
            sel["flags"].append(f"kept above {e_cut:g} MeV for unique coverage {gaps} MeV with a {100 * frac:g} % "
                                f"shape systematic: {why}")
            log.append(f"coverage-checked trim {sub} ({p['target']}): kept, unique coverage {gaps} MeV")
        else:
            sel["reasons"].append(f"above {e_cut:g} MeV covered by other default-use sets (coverage check): not used "
                                  "there by default")
            log.append(f"coverage-checked trim {sub} ({p['target']}): above {e_cut:g} MeV fully covered: trimmed")


def apply_selection(records) -> list[str]:
    """``payload["selection"]``: default_use (with reasons), review flags, evaluation-set membership. Returns lines
    for the curation log."""
    log = []
    for r in records:
        p = r.payload
        sub = p["EXFORAccessionNumber"]
        key = sub + (f"#{p['pointer']}" if p.get("pointer") else "")
        sel = {"default_use": True, "reasons": [], "flags": [], "evaluation_sets": {}}
        # out-of-domain records (elm_test) carry payload["out_of_domain"]; their selection is the same quality status
        # as any other record's (Kyle 12-10: no hold-out-only value)
        if p["composition"]["kind"] == "unknown" and D.EXCLUDE_UNKNOWN_COMPOSITION:
            sel["default_use"] = False
            sel["reasons"].append("composition unknown (decision 7; elm_integral.EXCLUDE_UNKNOWN_COMPOSITION)")
        if p["composition"]["kind"] == "enriched" and D.EXCLUDE_ENRICHED_BELOW_ISOTOPIC:
            sel["default_use"] = False if sel["default_use"] is True else sel["default_use"]
            sel["reasons"].append(f"enriched < {D.ISOTOPIC_MIN:.0%}; composite model needed (review B item 1; "
                                  "elm_integral.EXCLUDE_ENRICHED_BELOW_ISOTOPIC)")
            log.append(f"enriched < {D.ISOTOPIC_MIN:.0%} {key} ({p['target']}): {p['composition'].get('note', '')}; "
                       "not used by default")
        if p["target"].endswith("-0") and D.EXCLUDE_NATURAL_ELEMENT:
            sel["default_use"] = False if sel["default_use"] is True else sel["default_use"]
            sel["reasons"].append("natural element: needs a composite-target model (D-8, "
                                  "docs/RXMC_COMPOSITE_TARGET_DESIGN.md); excluded by default until it exists")
        if sub in D.DEFAULT_USE_E_RANGE:  # review B item 9: a point range, applied by the reader
            (lo, hi), why = D.DEFAULT_USE_E_RANGE[sub]
            prev = sel.get("default_use_e_range_MeV") or [None, None]
            lo = max(v for v in (lo, prev[0]) if v is not None) if (lo, prev[0]) != (None, None) else None
            sel["default_use_e_range_MeV"] = [lo, hi]
            sel["reasons"].append(why)
            x = np.asarray(p["data"]["x"])
            out = np.zeros(x.size, bool)
            if lo is not None:
                out |= x < lo
            if hi is not None:
                out |= x > hi
            log.append(f"point range {key} ({p['target']}): default use only in [{lo}, {hi}] MeV ({int(out.sum())} of "
                       f"{x.size} points outside): {why}")
        rng = D.DEFAULT_USE_E_RANGE_BY_TARGET.get(tuple(r.target))
        if rng is not None and p["sector"] == "neutron_total":  # review C (1): 208Pb below 1.5 MeV
            (lo, hi), why = rng
            old = sel.get("default_use_e_range_MeV")
            if old:
                lo = max(x for x in (lo, old[0]) if x is not None) if (lo is not None or old[0] is not None) else None
                hi = min(x for x in (hi, old[1]) if x is not None) if (hi is not None or old[1] is not None) else None
            sel["default_use_e_range_MeV"] = [lo, hi]
            sel["reasons"].append(why)
        if sub in D.QUALITY_EXCLUDED:  # Kyle 12-10: quality cases are excluded, never held out
            sel["default_use"] = False
            sel["reasons"].append(D.QUALITY_EXCLUDED[sub])
            log.append(f"excluded {key} ({p['target']}): {D.QUALITY_EXCLUDED[sub]}")
        if sub in D.SET_ASIDE:
            sel["default_use"] = False
            sel["reasons"].append(D.SET_ASIDE[sub])
            log.append(f"set aside {key} ({p['target']}): {D.SET_ASIDE[sub]}")
        ic_ = p["composition"].get("isotope_coded")
        if ic_ is not None:  # Kyle 12-10 (A): flag every isotope-coded record without a stated composition
            sel["flags"].append(f"isotope_coded_no_stated_composition: {ic_['action']} ({ic_['source']}); "
                                "docs/S4_ISOTOPE_CODED_REPORT.md")
            if ic_["action"] == "superseded":
                sel["default_use"] = False
                sel["reasons"].append(f"superseded: {ic_['source']}")
        corr = p["composition"].get("composition_corrected_by_authors")
        if corr:
            sel["flags"].append(f"composition_corrected_by_authors: {corr['source']}: '{corr['quote']}'")
        if p.get("self_shielding_corrected_by_authors"):
            sel["flags"].append(f"self_shielding_corrected_by_authors: {p['self_shielding_corrected_by_authors']}")
        ren = p["composition"].get("renormalised_by_authors")
        if ren:
            sel["flags"].append(f"renormalised_by_authors: {ren['source']}: '{ren['quote']}'")
        det = (p.get("regions") or {}).get("limit_details") or {}
        if det.get("default_use_from_MeV") is not None and p["sector"] == "neutron_total":  # Kyle 12-10 (I)
            lo = det["default_use_from_MeV"]
            old = sel.get("default_use_e_range_MeV") or [None, None]
            sel["default_use_e_range_MeV"] = [max(lo, old[0]) if old[0] is not None else lo, old[1]]
            sel["reasons"].append(f"low-energy default limit {lo:g} MeV ({det.get('default_use_reason', '')})")
        for k in (key, sub):
            if k in D.FLAGGED:
                sel["flags"].append(D.FLAGGED[k])
                log.append(f"flag {key} ({p['target']}): {D.FLAGGED[k]}")
                break
        for spec_ in D.EVAL_SETS.values():  # 16O, 28Si (Kyle 12-10): labels as for 12C
            if p["sector"] == "neutron_total" and tuple(r.target) in D.same_element_targets(spec_["target"]):
                sel["evaluation_sets"][spec_["name"]] = st = _eval_status(p, spec_)
                if sub in spec_["flags"]:
                    sel["flags"].append(spec_["flags"][sub])
                if st["status"] != "not_selected":
                    log.append(f"{spec_['name']} {key} ({p['exfor']['author']} {p['exfor']['year']}): {st['status']}")
        if p["sector"] == "neutron_total" and tuple(r.target) in D.same_element_targets(D.C12):
            st = eval_12c_status(p)
            sel["evaluation_sets"][D.EVAL_12C] = st
            if st["status"] != "not_selected":
                log.append(f"{D.EVAL_12C} {key} ({p['exfor']['author']} {p['exfor']['year']}): {st['status']}")
        p["selection"] = sel
    _apply_thin_preferred(records, log)  # Kyle 12-10 (F): prefer thin samples among USED siblings
    _apply_coverage_checked_trims(records, log)  # Kyle 12-10: drop only where others cover
    return log


# ---------------------------------------------------------------------------
# 8. Actinide sigma_tot hold-out (Kyle 12-09)
# ---------------------------------------------------------------------------


def curate_holdout() -> IntegralResult:
    """232Th and 238U sigma_tot (and their natural elements, >= 99 % one isotope), 10-300 MeV, the reference set and
    the dense sets that agree with it over their common energies; sector elm_integral.HOLDOUT_SECTOR."""
    from . import integral_report as R

    result = IntegralResult(D.HOLDOUT_SECTOR)
    targets = list(D.HOLDOUT_TARGETS) + list(D.HOLDOUT_NATURAL_AS_ISOTOPE) + list(D.HOLDOUT_NATURAL_OWN_FILE)
    query_integral("neutron_total", targets, result)
    apply_exclusions(result)
    classify_errors(result)
    for s in result.sets:
        s.sector = D.HOLDOUT_SECTOR
    assign_composition(result)
    result.repaired = [r for r in result.repaired if "recoded as natural" not in r]  # written as the isotope below
    for s in result.sets:  # natural Th / U written as the isotope (>= 99 %)
        if s.nucleus in D.HOLDOUT_NATURAL_AS_ISOTOPE:
            s.file_target, s.natural_target = D.HOLDOUT_NATURAL_AS_ISOTOPE[s.nucleus], True
            s.notes = [n for n in s.notes if not n.startswith("measured on a natural")]
            A = s.file_target[0]
            frac = {a: f for a, _, f in s.composition["isotopes"]}.get(A, 0.0)
            s.notes.append(f"measured on a natural {_symbol(s.nucleus[1])} target; treated as {A}"
                           f"{_symbol(s.nucleus[1])} ({frac:.2%} abundant; composition block gives the isotopes)")
        elif s.nucleus in D.HOLDOUT_NATURAL_OWN_FILE:  # Kyle 12-10 (C): natural U in U_0
            s.file_target, s.natural_target = s.nucleus, True
        else:
            s.file_target = s.nucleus
    keep = []
    refs = {}
    for s in result.sets:
        m = (s.x >= D.HOLDOUT_E_MIN) & (s.x <= D.E_MAX)
        if s.subentry in D.HOLDOUT_REFERENCE.values():
            refs[tuple(s.file_target)] = {"EXFORAccessionNumber": s.subentry,
                                          "data": {"x": s.x[m].tolist(), "y": s.y[m].tolist()}}
    for s in result.sets:
        m = (s.x >= D.HOLDOUT_E_MIN) & (s.x <= D.E_MAX)
        t = tuple(s.file_target)
        t = D.HOLDOUT_NATURAL_OWN_FILE.get(t, t)  # the reference of a natural element: its dominant isotope's
        if s.subentry in D.HOLDOUT_EXCLUDED:
            result.excluded.append(f"{s.key} ({_label(t)}): {D.HOLDOUT_EXCLUDED[s.subentry]}")
            continue
        if s.subentry == D.HOLDOUT_REFERENCE.get(t):
            s.notes.append(f"reference set (Lisowski et al. 2024); {D.HOLDOUT_E_MIN_REASON}")
        else:
            if m.sum() < D.HOLDOUT_MIN_POINTS:
                result.dropped.append(f"{s.key} ({_label(t)}): {int(m.sum())} point(s) in {D.HOLDOUT_E_MIN:g}-"
                                      f"{D.E_MAX:g} MeV, fewer than {D.HOLDOUT_MIN_POINTS} (not dense)")
                continue
            a = {"EXFORAccessionNumber": s.subentry, "data": {"x": s.x[m].tolist(), "y": s.y[m].tolist()}}
            _, ratio = R.local_ratio(a, refs[t])
            if ratio.size < 3:
                result.dropped.append(f"{s.key} ({_label(t)}): fewer than 3 energies overlap the reference")
                continue
            med = float(np.median(ratio))
            if abs(med - 1) > D.HOLDOUT_AGREEMENT:
                result.dropped.append(f"{s.key} ({_label(t)}): median local ratio to {D.HOLDOUT_REFERENCE[t]} "
                                      f"{med:.4f} over {ratio.size} common energies, outside +-"
                                      f"{100 * D.HOLDOUT_AGREEMENT:g} %")
                continue
            s.notes.append(f"agrees with the reference {D.HOLDOUT_REFERENCE[t]}: median local ratio {med:.4f} over "
                           f"{ratio.size} common energies (+-2 % windows, overlap only)")
            result.repaired.append(f"{s.key} ({_label(t)}): taken, median ratio to the reference {med:.4f} "
                                   f"({ratio.size} energies)")
        s.cut(m, Window(lo=D.HOLDOUT_E_MIN, hi=D.E_MAX, removed=np.flatnonzero(~m).tolist(),
                        reason=D.HOLDOUT_E_MIN_REASON))
        s.notes.append(f"restricted to {D.HOLDOUT_E_MIN:g}-{D.E_MAX:g} MeV: {D.HOLDOUT_E_MIN_REASON}")
        keep.append(s)
    result.sets = keep
    to_records(result)
    for r in result.records:  # the neutron_total keys (review B item 12)
        r.payload["regions"] = {"low_energy_limit_MeV": D.HOLDOUT_E_MIN, "smooth_min_MeV": D.HOLDOUT_E_MIN,
                                "limit_reason": D.HOLDOUT_E_MIN_REASON,
                                "limit_details": {"holdout_e_min_MeV": D.HOLDOUT_E_MIN, "floor_MeV": D.E_FLOOR_MEV},
                                "note": f"the actinide window starts at {D.HOLDOUT_E_MIN:g} MeV"}
    result.flagged += apply_selection(result.records)
    for r in result.records:  # elm_test keeps elm's sector structure: the actinide sigma_tot is sector neutron_total
        r.payload["sector"] = "neutron_total"
    return result


def deformed_from_main(sector: str = "neutron_total") -> tuple[list[serialize.Record], dict[str, str], list[str]]:
    """(records, bibtex, log) of the deformed targets of the main query (elm_integral.DEFORMED_TARGETS: natural Sm),
    curated exactly as the main sector (curate_sector), routed by D.route: the elm_test notebook writes those that go to
    elm_test; the main notebook skips them."""
    res = curate_sector(sector, list(D.DEFORMED_TARGETS))
    recs = [r for r in res.records if r.payload["corpus"] == D.TEST_CORPUS]
    return recs, dict(res.bibtex), list(res.flagged)


def deformed_in_domain() -> tuple[list[serialize.Record], dict[str, str]]:
    """(records, bibtex) of the actinide sigma_tot routed to elm (OUT_OF_DOMAIN_TO_TEST["deformed"] False), for the elm
    neutron_total notebook to write with its sector; nothing while the switch sends them to elm_test (no query then)."""
    if D.OUT_OF_DOMAIN_TO_TEST["deformed"]:
        return [], {}
    res = curate_holdout()
    return [r for r in res.records if r.payload["corpus"] != D.TEST_CORPUS], dict(res.bibtex)


# ---------------------------------------------------------------------------
# 9. Errors of scanned angular hold-out sets (review B item 13; applied at D-7)
# ---------------------------------------------------------------------------


def reader_point_errors(subentry: str) -> dict:
    """Per-point errors of a figure scan in elm_integral.ANGULAR_ERRORS (Hansen T0112003/004), from the EXFOR table:
    the authors' uncertainty (DATA-ERR where tabulated, the larger of -/+; else the paper's forward / backward
    statement), the reader uncertainty only where there is none, in quadrature with the angle-reader error propagated
    through the angular distribution (|dsigma/dtheta| x angle_err_deg, central differences on the tabulated points);
    plus the stated normalisation. Values are EXFOR's (mb/sr, deg c.m.)."""
    cfg = D.ANGULAR_ERRORS[subentry]
    ds = _data_set(subentry[:5], subentry, "")
    labels, units = list(ds.labels), list(ds.units)

    def col(lab):
        i = labels.index(lab)
        return np.array([np.nan if r[i] is None else float(r[i]) for r in ds.data])

    ang, y = col("ANG-CM"), col("DATA")
    assert units[labels.index("DATA")].upper() == "MB/SR" and units[labels.index("ANG-CM")].upper() == "ADEG"
    errs = [col(lab) / 100.0 for lab in labels if lab.lstrip("+-") == "DATA-ERR"]
    assert all(units[labels.index(lab)].upper() == "PER-CENT" for lab in labels if lab.lstrip("+-") == "DATA-ERR")
    data_err = np.fmax.reduce(np.vstack(errs), axis=0) if errs else np.full(y.size, np.nan)
    order = np.argsort(ang)
    slope = np.empty_like(y)
    slope[order] = np.gradient(y[order], ang[order])
    angle_rel = np.abs(slope) * cfg["angle_err_deg"] / y
    # the authors' uncertainty (Kyle 12-10): DATA-ERR where tabulated, else the paper's forward / backward statement;
    # the reader uncertainty only where neither applies
    author = np.where(np.isfinite(data_err), data_err,
                      np.where(ang < cfg["back_from_deg"], cfg["author_forward"], cfg["author_back"]))
    reader = np.where(np.isfinite(author), 0.0, cfg["reader"])
    rel = np.sqrt(np.nan_to_num(author) ** 2 + reader ** 2 + angle_rel ** 2)
    return {"angle_deg": ang, "y": y, "y_err": rel * y, "author_rel": author, "reader_rel": reader,
            "angle_rel": angle_rel, "data_err_rel": data_err, "norm": cfg["norm"], "source": cfg["source"]}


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
    result.flagged += apply_selection(result.records)
    return result


def records_by_corpus(result: IntegralResult) -> dict[str, list[serialize.Record]]:
    out: dict[str, list] = {"elm": [], "elm_light": [], D.TEST_CORPUS: []}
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
