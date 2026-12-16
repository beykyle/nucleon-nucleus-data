"""Read corpus records back: the reader to ``serialize``'s writer.

Works on this repository's ``data/`` directory and on a snapshot directory (``nn_corpora.snapshot``) alike: both
hold ``<corpus>/<sector>/<Target>.json``. Selection beyond corpus, sector, target and projectile (energy windows,
compound-elastic cuts, minimum point counts, normalisation grouping) is the calibration's choice and is not made
here.

    from nn_corpora import read
    snap = read.Snapshot.open("my_run/corpus")                   # verifies every file against the manifest
    for m in snap.load("elm", "neutron_total", targets=[(208, 82)]):
        print(m.subentry, m.x.size, m.norm_err)
    records = read.load(spec.DATA_DIR, "elm", "charge_exchange")  # the working tree's data/
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import periodictable

from . import snapshot as _snapshot


#: a sector directory's files that are not record lists: the correlated-systematic mode definitions of the sigma_tot
#: sectors (``integral_curate.systematic_modes``)
MODES_FILE = "systematic_modes.json"


def record_files(paths) -> list:
    """The record files among ``paths`` (a glob of a sector, corpus or data directory), sorted: every ``*.json`` but
    ``MODES_FILE``."""
    return sorted(p for p in paths if p.name != MODES_FILE)


#: top-level record keys mapped to Measurement fields; every other top-level key goes to ``extra``
_MAPPED = {"type", "energy", "energy_err", "energy_units", "EXFORAccessionNumber", "source", "x_units", "y_units", "data",
           "corpus", "sector", "projectile", "target", "notes", "ex_energy", "ex_energy_err", "ex_energy_units"}
_DATA_MAPPED = {"x", "y", "y_err", "x_err", "systematic_normalization_error"}
#: sectors whose x is the incident energy (one record = an excitation function) rather than an angle
INTEGRAL_SECTORS = ("neutron_total", "proton_reaction", "proton_reaction_direct")


def parse_target(label: str) -> tuple[int, int]:
    """``"Ca-48"`` (record) or ``"Ca_48"`` (file stem) -> (48, 20); ``"Fe-0"`` -> (0, 26), a natural target."""
    symbol, A = label.replace("_", "-").rsplit("-", 1)
    return int(A), periodictable.elements.symbol(symbol).number


@dataclass
class Measurement:
    """One record: a data set of one EXFOR subentry (pointer), as written by ``serialize``."""

    corpus: str
    sector: str
    subentry: str
    target: tuple[int, int]
    projectile: str
    type: str
    x: np.ndarray
    y: np.ndarray
    y_err: np.ndarray
    x_err: np.ndarray | None
    x_units: str
    y_units: str
    #: fractional normalisation uncertainty as written (the default where the authors give none; see notes); None if
    #: the record has no normalisation field -- callers must handle None (``norm_err_or(default)``)
    norm_err: float | None
    #: incident energy (MeV) of an angular record; None for an excitation function
    energy: float | None
    energy_err: float | None
    #: residual excitation energy (MeV) where the record carries one (charge exchange)
    ex_energy: float | None
    notes: list[str]
    source: str
    #: everything else on the record: per-point ``data`` arrays (numpy), other ``data`` values as stored, and every
    #: unmapped top-level key (e.g. natural_target, summed_excitation_max_MeV, and future norm_group, composition,
    #: inverse_kinematics). "Per-point" is decided by length alone: a ``data`` list of numbers/None whose length
    #: equals ``len(x)`` becomes a float array (None -> NaN); any other value, or a list of another length or with
    #: non-numeric entries, is passed through as stored. A non-per-point numeric list that happens to have
    #: ``len(x)`` entries is therefore converted too.
    extra: dict = field(default_factory=dict)
    #: the record as stored
    payload: dict = field(default_factory=dict, repr=False)

    @property
    def entry(self) -> str:
        return self.subentry[:5]

    @property
    def is_integral(self) -> bool:
        return self.sector in INTEGRAL_SECTORS

    def get(self, name: str, default=None):
        """An extra field (e.g. ``"ce_fraction_model"``), or ``default`` if the record has none."""
        return self.extra.get(name, default)

    def norm_err_or(self, default: float) -> float:
        """``norm_err``, or ``default`` where the record has no normalisation field (``norm_err`` is None).

        The fallback is the calibration's choice, so it must be stated: ``m.norm_err_or(0.05)``."""
        return default if self.norm_err is None else self.norm_err

    @classmethod
    def from_payload(cls, payload: dict, *, corpus: str | None = None, sector: str | None = None,
                     target: tuple[int, int] | None = None) -> "Measurement":
        d = payload["data"]

        def arr(k):
            return np.asarray(d[k], dtype=float)

        def opt(k):
            v = payload.get(k)
            return None if v is None else float(v)

        n = len(d["x"])
        extra = {}
        for k, v in d.items():
            if k in _DATA_MAPPED:
                continue
            if isinstance(v, list) and len(v) == n and all(isinstance(e, (int, float)) or e is None for e in v):
                extra[k] = np.asarray([np.nan if e is None else e for e in v], dtype=float)
            else:
                extra[k] = v
        extra.update({k: v for k, v in payload.items() if k not in _MAPPED})
        notes = payload.get("notes") or []
        norm = d.get("systematic_normalization_error")
        return cls(
            corpus=payload.get("corpus", corpus), sector=payload.get("sector", sector),
            subentry=str(payload["EXFORAccessionNumber"]),
            target=parse_target(payload["target"]) if "target" in payload else target,
            projectile=payload.get("projectile", ""), type=payload.get("type", ""),
            x=arr("x"), y=arr("y"), y_err=arr("y_err"), x_err=arr("x_err") if "x_err" in d else None,
            x_units=payload.get("x_units", ""), y_units=payload.get("y_units", ""),
            norm_err=None if norm is None else float(norm),
            energy=opt("energy"), energy_err=opt("energy_err"), ex_energy=opt("ex_energy"),
            notes=list(notes) if isinstance(notes, (list, tuple)) else [str(notes)],
            source=payload.get("source", ""), extra=extra, payload=payload)


def sectors(root: str | os.PathLike, corpus: str) -> list[str]:
    """The sectors of ``corpus`` under ``root`` (``data/`` or a snapshot directory)."""
    d = Path(root) / corpus
    return sorted(p.name for p in d.iterdir() if p.is_dir()) if d.is_dir() else []


def corpora(root: str | os.PathLike) -> list[str]:
    return sorted(p.name for p in Path(root).iterdir() if p.is_dir())


def load(root: str | os.PathLike, corpus: str, sector: str, *, targets=None,
         projectile: str | None = None) -> list[Measurement]:
    """Every record of ``corpus/sector`` under ``root``, in file then record order.

    ``targets``: an iterable of (A, Z) to keep (default all); ``projectile``: ``"neutron"`` or ``"proton"`` (the
    ELM elastic files hold both).
    """
    directory = Path(root) / corpus / sector
    if not directory.is_dir():
        raise FileNotFoundError(f"{directory}: no such sector (have: {', '.join(sectors(root, corpus)) or 'none'})")
    wanted = None if targets is None else {tuple(t) for t in targets}
    out = []
    for path in record_files(directory.glob("*.json")):
        file_target = parse_target(path.stem)
        if wanted is not None and file_target not in wanted:
            continue
        for payload in json.loads(path.read_text()):
            m = Measurement.from_payload(payload, corpus=corpus, sector=sector, target=file_target)
            if projectile is not None and m.projectile != projectile:
                continue
            out.append(m)
    return out


@dataclass
class Snapshot:
    """A snapshot directory (``nn_corpora.snapshot``) and its manifest."""

    root: Path
    manifest: dict

    @classmethod
    def open(cls, root: str | os.PathLike, *, verify: bool = True) -> "Snapshot":
        """Open a snapshot directory; with ``verify`` (default) every file must match the manifest."""
        root = Path(root)
        if verify and (problems := _snapshot.verify(root)):
            raise ValueError(f"{root} does not verify: " + "; ".join(problems))
        return cls(root, json.loads((root / _snapshot.MANIFEST).read_text()))

    @property
    def content_hash(self) -> str:
        return self.manifest["content_hash"]

    @property
    def nnd_commit(self) -> str:
        return self.manifest["nnd_commit"]

    def corpora(self) -> list[str]:
        return corpora(self.root)

    def sectors(self, corpus: str) -> list[str]:
        return sectors(self.root, corpus)

    def load(self, corpus: str, sector: str, **kwargs) -> list[Measurement]:
        return load(self.root, corpus, sector, **kwargs)
