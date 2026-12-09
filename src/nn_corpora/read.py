"""Read corpus records back: the reader to ``serialize``'s writer.

Works on this repository's ``data/`` directory and on a snapshot directory (``nn_corpora.snapshot``) alike: both
hold ``<corpus>/<sector>/<Target>.json``. Selection beyond corpus, sector, target and projectile (energy windows,
compound-elastic cuts, minimum point counts, normalisation grouping) is the calibration's choice and is not made
here.

    from nn_corpora import read
    snap = read.Snapshot.open("corpus_6f9ace3.json")            # verifies the content hash first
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

#: per-point arrays a record's ``data`` may carry besides x, y, y_err, x_err (scalars below)
POINT_FIELDS = ("y_measured", "compound_elastic", "ce_fraction", "talys_model", "ce_fraction_model",
                "y_err_before_compound", "y_err_before_floor", "y_err_before_added_error")
#: scalar ``data`` fields besides the normalisation
SCALAR_FIELDS = ("compound_uncertainty", "systematic_offset_error")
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
    #: fractional normalisation uncertainty as written (the default where the authors give none; see notes)
    norm_err: float
    #: incident energy (MeV) of an angular record; None for an excitation function
    energy: float | None
    energy_err: float | None
    #: residual excitation energy (MeV) where the record carries one (charge exchange)
    ex_energy: float | None
    notes: list[str]
    source: str
    #: per-point extras present on the record (POINT_FIELDS) and scalars (SCALAR_FIELDS)
    extra: dict = field(default_factory=dict)
    #: the record as stored
    payload: dict = field(default_factory=dict, repr=False)

    @property
    def entry(self) -> str:
        return self.subentry[:5]

    @property
    def is_integral(self) -> bool:
        return self.sector in INTEGRAL_SECTORS

    @property
    def natural_target(self) -> bool:
        """ELM-light: a natural sample used as its dominant isotope."""
        return bool(self.payload.get("natural_target"))

    @property
    def summed_excitation_max_mev(self) -> float | None:
        """Quasi-elastic records: EXFOR's SCT summed below this excitation (MeV); None for resolved elastic."""
        return self.payload.get("summed_excitation_max_MeV")

    def get(self, name: str, default=None):
        """An extra field (e.g. ``"ce_fraction_model"``), or ``default`` if the record has none."""
        return self.extra.get(name, default)

    @classmethod
    def from_payload(cls, payload: dict, *, corpus: str | None = None, sector: str | None = None,
                     target: tuple[int, int] | None = None) -> "Measurement":
        d = payload["data"]

        def arr(k):
            return np.asarray(d[k], dtype=float)

        def opt(k):
            v = payload.get(k)
            return None if v is None else float(v)

        extra = {k: arr(k) for k in POINT_FIELDS if k in d}
        extra.update({k: float(d[k]) for k in SCALAR_FIELDS if k in d and d[k] is not None})
        notes = payload.get("notes") or []
        return cls(
            corpus=payload.get("corpus", corpus), sector=payload.get("sector", sector),
            subentry=str(payload["EXFORAccessionNumber"]),
            target=parse_target(payload["target"]) if "target" in payload else target,
            projectile=payload.get("projectile", ""), type=payload.get("type", ""),
            x=arr("x"), y=arr("y"), y_err=arr("y_err"), x_err=arr("x_err") if "x_err" in d else None,
            x_units=payload.get("x_units", ""), y_units=payload.get("y_units", ""),
            norm_err=float(d.get("systematic_normalization_error") or 0.0),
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
    for path in sorted(directory.glob("*.json")):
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
    """A verified snapshot directory and its pointer."""

    pointer: _snapshot.Pointer
    root: Path

    @classmethod
    def open(cls, pointer: str | os.PathLike, *, verify: bool = True,
             directory: str | os.PathLike | None = None) -> "Snapshot":
        """Open ``corpus_<sha7>.json`` (the directory beside it, or ``directory``); with ``verify`` (default) the
        directory's content hash must equal the pointer's."""
        p = _snapshot.Pointer.read(pointer)
        root = Path(directory) if directory is not None else p.directory
        if verify:
            result = _snapshot.verify(p, directory=root)
            if not result.ok:
                raise ValueError(f"{root}: {result.message}")
        return cls(p, root)

    @property
    def content_hash(self) -> str:
        return self.pointer.content_hash

    def corpora(self) -> list[str]:
        return corpora(self.root)

    def sectors(self, corpus: str) -> list[str]:
        return sectors(self.root, corpus)

    def load(self, corpus: str, sector: str, **kwargs) -> list[Measurement]:
        return load(self.root, corpus, sector, **kwargs)
