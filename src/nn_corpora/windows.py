"""Per-system energy windows: ``spec/windows.csv``, one row per (corpus, target, projectile).

Two windows per system, in incident lab energy (MeV), each a list of bands ``lo <= E < hi``:

- ``W_ang``: angular records (``elastic_diff_xs``, its ``_direct`` copy and ``elastic_ay``, neutrons and protons;
  ``charge_exchange``, the (p,n) to the isobaric analogue state, with the target's proton row) whose energy lies in
  it are not used (curation status ``"excluded"``); those in its band ``W_ang_check`` keep status ``"use"`` and are
  marked (``curation.window_band``; ``elm_evaluation.window_status``);
- ``W_int``: points of the angle-integrated sectors (``neutron_total``, ``proton_reaction``) in it are not used; those
  in its band ``W_int_check`` are written, used by default and marked (``selection.band_e_range_MeV``;
  ``integral_curate._integral_window``, ``apply_selection``). Where the energy average of the data cannot reduce the
  resonance structure to the model's level, the energy-averaged optical model and compound elastic do not describe
  the data.

The ``*_check`` columns hold the band between the edge of clear structure and the outer edge of possible structure:
a band lies inside a band of its window and ends at that band's top edge. Below it (the band's "firm" part, the
clear structure) the data are not used; in it the data are what they are, marked, and a calibration decides whether
it trains on them, checks with them or holds them out. For a neutron row ``W_int`` lies inside ``W_ang``; for a
proton row the two are the same (with the same band). Evidence for every row: ``evidence/windows.md`` (the
``evidence`` column's anchor).

What the integral curation writes (``Windows.write_from``, ``use_from``, ``drop_bands``):

- a ``W_int`` band starting at the floor: written from ``write_from_MeV`` where the row gives it (the guard rows: no
  usable low-energy average, written from where the averaging interval is still an energy average), else from
  max(floor, firm edge / 2), one factor-2 bin below its firm edge, so a refresh of the table can move the edge down;
  used by default from its firm edge (``selection.default_use_e_range_MeV``), the band above it marked;
- a band starting above the floor (12C): its firm part is not written (``Drop`` kind ``band``);
- below the floor (``decisions.E_FLOOR_MEV``, 10 keV) nothing is written for any system.

Table format. Columns, in this order: ``corpus, target, projectile, W_ang, W_int, W_ang_check, W_int_check,
write_from_MeV, source, evidence, reason``.

- ``corpus``: ``elm``, ``elm_light`` or ``elm_test``: the corpus the records are written to;
- ``target``: the ``data/`` file stem, element symbol and mass number joined by ``_``, mass number 0 for a natural
  sample (``C_12``, ``Ca_0``; ``target_key``). An angular record measured on a natural sample and written as its
  dominant isotope (``natural_target``) uses its element's ``_0`` row, as its sigma_tot does;
- ``projectile``: ``n`` or ``p``;
- a window: ``lo-hi`` with ``lo`` a number or the word ``floor``; bands separated by ``;``; empty: no window;
- ``write_from_MeV``: empty except on the guard rows;
- ``source``: ``data``, ``model``, ``default`` or ``data end``; ``evidence``: ``evidence/windows.md#<anchor>``;
  ``reason``: one self-contained phrase.

``load`` checks the table (``TableError``); ``lookup`` raises ``MissingRow`` for a system without a row: there is no
computed fallback. Code that applies the windows takes an optional ``table`` (default: ``spec/windows.csv``), so a
test can run it on a fixture table.
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from . import decisions as D
from . import spec

TABLE = spec.SPEC_DIR / "windows.csv"
COLUMNS = ("corpus", "target", "projectile", "W_ang", "W_int", "W_ang_check", "W_int_check", "write_from_MeV",
           "source", "evidence", "reason")
SOURCES = ("data", "model", "default", "data end")
EVIDENCE = "evidence/windows.md#"
PROJECTILES = {"n": "neutron", "p": "proton"}
#: angular sectors the angular window applies to (A_y follows dsigma/dOmega; the (p,n) to the isobaric analogue state
#: uses the target's proton row)
ANGULAR_SECTORS = ("elastic_diff_xs", "elastic_diff_xs_direct", "elastic_ay", "charge_exchange")
#: angle-integrated sectors the integral window applies to (proton_reaction_direct: a copy of proton_reaction)
INTEGRAL_SECTORS = ("neutron_total", "proton_reaction")
#: the band mark of an angular record: ``curation.window_band`` = {window, range_MeV, reason, evidence} (the evaluation
#: writes it to ``selection``, ``annotate`` moves it to ``curation``)
ANGULAR_BAND = "window_band"
#: the band of an integral record: ``selection.band_e_range_MeV`` = [lo, hi] (its points with lo <= x < hi)
INTEGRAL_BAND = "band_e_range_MeV"

Band = tuple[float, float]
_KEY = re.compile(r"^([A-Z][a-z]?)_(\d+)$")


class TableError(ValueError):
    """``spec/windows.csv`` breaks a rule of the table format."""


class MissingRow(KeyError):
    """A system with data has no row in the table."""


def target_key(target) -> str:
    """``(12, 6)`` -> ``"C_12"``, ``(0, 20)`` -> ``"Ca_0"``; a key is returned as it is."""
    if isinstance(target, str):
        return target
    import periodictable

    A, Z = (int(v) for v in target)
    return f"{periodictable.elements[Z].symbol}_{A}"


def fmt(bands) -> str:
    """Bands as the table writes them, ``floor`` for the floor: ``"floor-10.24"``, ``"2-10.24"``; ``"none"``."""
    if not bands:
        return "none"
    return ";".join(f"{'floor' if lo <= D.E_FLOOR_MEV else f'{lo:g}'}-{hi:g}" for lo, hi in bands)


def in_bands(E: float, bands) -> bool:
    """lo <= E < hi for one of the bands; a band from the floor holds every energy below its top."""
    return any((lo <= D.E_FLOOR_MEV or lo <= E) and E < hi for lo, hi in bands)


@dataclass(frozen=True)
class Windows:
    """One row of the table, parsed (energies in MeV, the floor as ``decisions.E_FLOOR_MEV``)."""

    corpus: str
    target: str
    projectile: str
    ang: tuple[Band, ...]
    int_: tuple[Band, ...]
    ang_check: tuple[Band, ...]
    int_check: tuple[Band, ...]
    write_from_MeV: float | None
    source: str
    evidence: str
    reason: str

    @property
    def label(self) -> str:
        """"12C(n)", "natCa(p)"."""
        sym, A = self.target.split("_")
        return f"{'nat' if A == '0' else A}{sym}({self.projectile})"

    def angular_status(self, energy: float) -> tuple[str, Band] | None:
        """(``"band"``, the band) inside ``W_ang_check``, (``"excluded"``, the window band) inside the rest of
        ``W_ang``, else None."""
        for kind, bands in (("band", self.ang_check), ("excluded", self.ang)):
            hit = next((b for b in bands if in_bands(energy, (b,))), None)
            if hit is not None:
                return kind, hit
        return None

    @staticmethod
    def firm_edge(band: Band, checks) -> float:
        """Where the window band's ``*_check`` band starts (its top if it has none): below it the data are not
        used."""
        return next((lo for lo, hi in checks if band[0] <= lo < band[1]), band[1])

    @property
    def _floor_band(self) -> Band | None:
        """The ``W_int`` band that starts at the floor, if any (the first)."""
        return self.int_[0] if self.int_ and self.int_[0][0] <= D.E_FLOOR_MEV else None

    @property
    def write_from(self) -> float:
        """The integral write cut (MeV): ``write_from_MeV`` on a guard row, else max(floor, firm edge / 2) of a
        floor-anchored ``W_int`` band, else the floor. ``decisions.WINDOW_WRITE_CUT`` off: the floor."""
        band = self._floor_band
        if not D.WINDOW_WRITE_CUT or band is None:
            return D.E_FLOOR_MEV
        if self.write_from_MeV is not None:
            return max(self.write_from_MeV, D.E_FLOOR_MEV)
        return max(self.firm_edge(band, self.int_check) / 2, D.E_FLOOR_MEV)

    @property
    def use_from(self) -> float | None:
        """The default-use start of the integral points (the firm edge of a floor-anchored ``W_int`` band), or
        None."""
        band = self._floor_band
        return None if band is None else self.firm_edge(band, self.int_check)

    @property
    def drop_bands(self) -> tuple[Band, ...]:
        """The firm parts of the ``W_int`` bands above the floor: not written. ``decisions.WINDOW_WRITE_CUT`` off:
        none."""
        if not D.WINDOW_WRITE_CUT:
            return ()
        return tuple((lo, self.firm_edge((lo, hi), self.int_check)) for lo, hi in self.int_
                     if lo > D.E_FLOOR_MEV and self.firm_edge((lo, hi), self.int_check) > lo)

    def edges(self) -> list[float]:
        """Sorted edges of ``W_int`` and its band ``W_int_check`` above the floor (data edges): no energy average
        crosses one
        (``averaging.averages``)."""
        return sorted({e for band in self.int_ + self.int_check for e in band if e > D.E_FLOOR_MEV})

    def why(self) -> str:
        """The row's reason line, with its evidence anchor."""
        return f"{self.reason} ({self.evidence})"

    def to_json(self) -> dict:
        """``regions.windows`` of a record: the windows (``[lo, hi]`` MeV, the floor as its value) and one reason."""
        def bands(b):
            return [[float(lo), float(hi)] for lo, hi in b]

        return {"ang": bands(self.ang), "int": bands(self.int_), "ang_check": bands(self.ang_check),
                "int_check": bands(self.int_check), "reason": self.why()}


@dataclass(frozen=True)
class Table:
    path: Path
    rows: dict  # (corpus, target key, projectile) -> Windows

    def lookup(self, corpus: str, target, projectile: str, natural: bool = False) -> Windows:
        """The row of a system. ``target``: (A, Z) or a key; ``natural``: the element's ``_0`` row (a record measured
        on a natural sample, written as its dominant isotope); ``projectile``: ``n``, ``p``, ``neutron`` or
        ``proton``."""
        key = target_key(target)
        if natural:
            key = key.split("_")[0] + "_0"
        proj = {"neutron": "n", "proton": "p"}.get(projectile, projectile)
        try:
            return self.rows[(corpus, key, proj)]
        except KeyError:
            raise MissingRow(f"{self.path}: no row for ({corpus}, {key}, {proj}): every system with data needs one "
                             "(no computed fallback)") from None


def _bands(text: str, where: str) -> tuple[Band, ...]:
    text = text.strip()
    if not text:
        return ()
    out = []
    for part in text.split(";"):
        m = re.fullmatch(r"\s*(floor|[0-9.eE+]+)\s*-\s*([0-9.eE+]+)\s*", part)
        if m is None:
            raise TableError(f"{where}: {part!r} is not lo-hi (lo a number or 'floor')")
        if m.group(1) == "floor" and out:
            raise TableError(f"{where}: 'floor' only as the first band's lower edge")
        lo = D.E_FLOOR_MEV if m.group(1) == "floor" else float(m.group(1))
        hi = float(m.group(2))
        if lo < D.E_FLOOR_MEV:
            raise TableError(f"{where}: lower edge {lo:g} below the floor {D.E_FLOOR_MEV:g} MeV (write 'floor')")
        if not lo < hi:
            raise TableError(f"{where}: band {part!r} is empty or reversed")
        if out and lo < out[-1][1]:
            raise TableError(f"{where}: bands not ascending and non-overlapping ({fmt(out)}; {part})")
        out.append((lo, hi))
    return tuple(out)


def _inside(inner, outer) -> bool:
    return all(any(o[0] <= lo and hi <= o[1] for o in outer) for lo, hi in inner)


def _check(w: Windows, where: str) -> None:
    for name, checks, win in (("W_ang_check", w.ang_check, w.ang), ("W_int_check", w.int_check, w.int_)):
        for lo, hi in checks:
            if not any(b[0] <= lo and hi == b[1] for b in win):
                raise TableError(f"{where}: {name} band {lo:g}-{hi:g} not inside a band of its window ending at that "
                                 f"band's top edge ({fmt(win)})")
    if w.projectile == "n" and not _inside(w.int_, w.ang):
        raise TableError(f"{where}: W_int {fmt(w.int_)} not inside W_ang {fmt(w.ang)}")
    if w.projectile == "p" and (w.int_ != w.ang or w.int_check != w.ang_check):
        raise TableError(f"{where}: a proton row needs W_int == W_ang and W_int_check == W_ang_check")
    for lo, hi in w.int_:  # a W_int_check band inside a band above the floor: a gap the record cannot carry
        if lo > D.E_FLOOR_MEV and any(lo <= c < hi for c, _ in w.int_check):
            raise TableError(f"{where}: W_int_check inside a band above the floor ({lo:g}-{hi:g}) is not supported")
    if w.write_from_MeV is not None:
        band = w.int_[0] if w.int_ and w.int_[0][0] <= D.E_FLOOR_MEV else None
        if band is None:
            raise TableError(f"{where}: write_from_MeV needs a W_int band starting at the floor")
        if not D.E_FLOOR_MEV <= w.write_from_MeV < Windows.firm_edge(band, w.int_check):
            raise TableError(f"{where}: write_from_MeV {w.write_from_MeV:g} not between the floor and the band's "
                             "firm edge")


def parse(path: Path) -> Table:
    """The table at ``path``, checked (``TableError`` on the first rule broken)."""
    import periodictable

    path = Path(path)
    with open(path, newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader, None)
        if tuple(h.strip() for h in header or ()) != COLUMNS:
            raise TableError(f"{path}: header {header} is not {','.join(COLUMNS)}")
        rows: dict = {}
        for n, raw in enumerate(reader, start=2):
            if not raw or all(not c.strip() for c in raw):
                continue
            where = f"{path.name}:{n}"
            if len(raw) != len(COLUMNS):
                raise TableError(f"{where}: {len(raw)} columns, expected {len(COLUMNS)}")
            r = dict(zip(COLUMNS, (c.strip() for c in raw)))
            if r["corpus"] not in spec.ELM_CORPORA:
                raise TableError(f"{where}: corpus {r['corpus']!r} not one of {spec.ELM_CORPORA}")
            m = _KEY.match(r["target"])
            if m is None:
                raise TableError(f"{where}: target {r['target']!r} is not a data/ file stem (C_12, Ca_0)")
            try:
                periodictable.elements.symbol(m.group(1))
            except ValueError:
                raise TableError(f"{where}: {m.group(1)!r} is not an element") from None
            if r["projectile"] not in PROJECTILES:
                raise TableError(f"{where}: projectile {r['projectile']!r} is not n or p")
            if r["source"] not in SOURCES:
                raise TableError(f"{where}: source {r['source']!r} not one of {SOURCES}")
            if not r["evidence"].startswith(EVIDENCE) or len(r["evidence"]) == len(EVIDENCE):
                raise TableError(f"{where}: evidence {r['evidence']!r} is not an anchor {EVIDENCE}<anchor>")
            if not r["reason"]:
                raise TableError(f"{where}: no reason")
            try:
                wf = float(r["write_from_MeV"]) if r["write_from_MeV"] else None
            except ValueError:
                raise TableError(f"{where}: write_from_MeV {r['write_from_MeV']!r} is not a number") from None
            w = Windows(corpus=r["corpus"], target=r["target"], projectile=r["projectile"],
                        ang=_bands(r["W_ang"], f"{where} W_ang"), int_=_bands(r["W_int"], f"{where} W_int"),
                        ang_check=_bands(r["W_ang_check"], f"{where} W_ang_check"),
                        int_check=_bands(r["W_int_check"], f"{where} W_int_check"),
                        write_from_MeV=wf, source=r["source"], evidence=r["evidence"], reason=r["reason"])
            _check(w, where)
            key = (w.corpus, w.target, w.projectile)
            if key in rows:
                raise TableError(f"{where}: second row for {key}")
            rows[key] = w
    return Table(path, rows)


@lru_cache(maxsize=None)
def _load(path: str) -> Table:
    return parse(Path(path))


def load(path: Path | str | None = None) -> Table:
    """The checked table (``spec/windows.csv`` by default; cached per path)."""
    return _load(str(Path(path or TABLE).resolve()))


def lookup(corpus: str, target, projectile: str, natural: bool = False, table: Table | None = None) -> Windows:
    """``Table.lookup`` on ``table`` (default ``spec/windows.csv``)."""
    return (table or load()).lookup(corpus, target, projectile, natural)
