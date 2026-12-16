"""Curation as an explicit chain of steps.

Every change the curation makes to a data set's points (values, uncertainties, which points, their order, the
normalisation uncertainty) is one :class:`Step`. The steps of a record form its :class:`Chain`, written to the record's
``chain`` field, in order, from the :class:`Read` of the EXFOR data set to the last evaluation step. From that list one
can

- read what was done (``str(step)``: "frame lab → CM", "window 2–46 MeV", "error floor 2 %"; ``step.reason``: why);
- rebuild the objects (``Chain.from_json``) and replay them (``Chain.run``; the ``Read`` needs the EXFOR database);
- undo the steps that are invertible (``Step.undo``): every step that changes values or uncertainties stores what it
  needs for that (a factor, the kinematics parameters, or the uncertainties ``before`` it at the points it changed).
  Steps that discard information (``Drop``, ``Window``, ``Combine``) have no inverse; they record what they removed.

Each step's ``apply`` holds the arithmetic the curation uses, so the curation code builds a step and applies it rather
than doing the arithmetic itself (``apply_to_measurement``, ``apply_to_payload``). The stage of a step (``read``,
``convert``, ``curate``, ``evaluate``, ``model``) says what kind of change it is; a review starts after ``convert``
(units, frame, ratio to Rutherford, the default normalisation, the 10-decimal rounding of the JSON writer).

Plain metadata (composition, normalisation components, regions, selection, the curation block) are not steps.
"""

from __future__ import annotations

import json
import re
from dataclasses import MISSING, dataclass, field, fields, replace
from functools import lru_cache
from typing import ClassVar

import numpy as np

STAGES = ("read", "convert", "curate", "evaluate", "model")

#: op -> Step subclass, filled by ``Step.__init_subclass__``; how ``Step.from_dict`` finds the class
STEPS: dict[str, type] = {}


@dataclass
class Points:
    """The points of one data set: x, y, y_err, the normalisation uncertainty, and any other per-point arrays (x_err,
    energy_resolution, EXFOR's ``flag``, ...) that must follow the points through drops and sorts. ``flag`` is a float
    array, NaN where a point has no flag; present only when the data set has a FLAG column."""

    x: np.ndarray
    y: np.ndarray
    y_err: np.ndarray
    norm: float = 0.0
    aligned: dict[str, np.ndarray] = field(default_factory=dict)

    def __post_init__(self):
        self.x, self.y, self.y_err = (np.asarray(a, dtype=float) for a in (self.x, self.y, self.y_err))

    @property
    def n(self) -> int:
        return self.x.size

    def take(self, keep) -> "Points":
        """The points selected by a boolean mask or an index array (in that order)."""
        return replace(self, x=self.x[keep], y=self.y[keep], y_err=self.y_err[keep],
                       aligned={k: np.asarray(v)[keep] for k, v in self.aligned.items()})


#: point-index fields, written as runs ("801-2046,2050") so a window over thousands of points stays one short string
INDEX_FIELDS = ("removed", "order", "idx")


def runs(idx) -> str:
    """"0-3,7,9-10" for [0, 1, 2, 3, 7, 9, 10]: runs of consecutive indices, in the list's order; a descending run
    is written high-low ("5-2" for [5, 4, 3, 2])."""
    out, idx = [], [int(i) for i in idx]
    k = 0
    while k < len(idx):
        j = k
        step = idx[k + 1] - idx[k] if k + 1 < len(idx) and abs(idx[k + 1] - idx[k]) == 1 else 0
        while step and j + 1 < len(idx) and idx[j + 1] == idx[j] + step:
            j += 1
        out.append(str(idx[k]) if j == k else f"{idx[k]}-{idx[j]}")
        k = j + 1
    return ",".join(out)


_RUN = re.compile(r"(-?\d+)(?:-(-?\d+))?")


def unruns(text: str) -> list[int]:
    out = []
    for part in filter(None, text.split(",")):
        m = _RUN.fullmatch(part.strip())
        if m is None:
            raise ValueError(f"not an index run: {part!r}")
        a = int(m[1])
        b = int(m[2]) if m[2] is not None else a
        out += list(range(a, b + 1)) if a <= b else list(range(a, b - 1, -1))
    return out


def _jsonable(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, (np.floating, np.integer)):
        return v.item()
    if isinstance(v, tuple):
        return [_jsonable(x) for x in v]
    if isinstance(v, list):
        return [_jsonable(x) for x in v]
    if isinstance(v, dict):
        return {k: _jsonable(x) for k, x in v.items()}
    return v


@dataclass(kw_only=True)
class Step:
    """One change to the points. Subclasses set ``op`` and ``invertible``, define ``apply`` (and ``undo`` if
    invertible) and ``__str__``. Fields are the step's parameters; ``to_dict`` writes those that differ from their
    defaults."""

    op: ClassVar[str] = ""
    invertible: ClassVar[bool] = True
    stage: str = "curate"
    reason: str = ""

    def __init_subclass__(cls, **kw):
        super().__init_subclass__(**kw)
        if cls.op:
            STEPS[cls.op] = cls

    def apply(self, p: Points) -> Points:
        raise NotImplementedError

    def undo(self, p: Points) -> Points:
        raise TypeError(f"{self.op} discards information and has no inverse")

    def to_dict(self) -> dict:
        out = {"op": self.op}
        for f in fields(self):
            v = getattr(self, f.name)
            default = f.default if f.default is not MISSING else (
                f.default_factory() if f.default_factory is not MISSING else MISSING)
            if default is MISSING or not _same(v, default):
                out[f.name] = runs(v) if f.name in INDEX_FIELDS and v is not None else _jsonable(v)
        return out

    @staticmethod
    def from_dict(d: dict) -> "Step":
        d = {k: unruns(v) if k in INDEX_FIELDS and isinstance(v, str) else v for k, v in d.items()}
        op = d.pop("op")
        return STEPS[op](**_legacy(op, d))

    def describe(self) -> str:
        return str(self) + (f": {self.reason}" if self.reason else "")


def _legacy(op: str, d: dict) -> dict:
    """Step dicts written before the reason / parameter split (Drop ``rule``, Scale ``what``, ErrorSet ``source``):
    the free text joins the reason, so older data still load."""
    for key in {"drop": ("rule",), "scale": ("what",), "error_set": ("source",)}.get(op, ()):
        if key in d:
            text = d.pop(key)
            if key == "what":
                d["units"] = text
            elif text:
                d["reason"] = f"{text}: {d['reason']}" if d.get("reason") else text
    return d


def _same(a, b) -> bool:
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return False
    return type(a) is type(b) and a == b


def _idx(idx, n):
    """Index array of the points a step touches: all of them when ``idx`` is None."""
    return np.arange(n) if idx is None else np.asarray(idx, dtype=int)


class Chain(list):
    """The steps of one record, in order."""

    def record(self, step: Step, p: Points) -> Points:
        """Apply ``step`` to ``p``, append it, return the new points."""
        p = step.apply(p)
        self.append(step)
        return p

    def run(self, p: Points | None = None, start: int = 0, stop: int | None = None) -> Points:
        """Replay steps ``start:stop`` from ``p`` (a chain that starts with its ``Read`` needs no ``p``)."""
        for step in self[start:stop]:
            p = step.apply(p)
        return p

    def undo(self, p: Points, start: int = 0) -> Points:
        """Undo the steps after ``start`` (last first); every one of them must be invertible."""
        for step in reversed(self[start:]):
            p = step.undo(p)
        return p

    def to_json(self) -> list[dict]:
        return [s.to_dict() for s in self]

    @classmethod
    def from_json(cls, items) -> "Chain":
        return cls(Step.from_dict(d) for d in items or [])

    def describe(self, stages=("curate", "evaluate", "model")) -> list[str]:
        """One line per step of the given stages (default: what a review looks at, after read and convert)."""
        return [s.describe() for s in self if s.stage in stages]


# --------------------------------------------------------------------------------------------------------------------
# the steps
# --------------------------------------------------------------------------------------------------------------------

#: Read.source -> function(**args) returning the Points of the data set as read; registered by the modules that read
READERS: dict[str, object] = {}


@dataclass(kw_only=True)
class Read(Step):
    """The head of a chain: which data set was read, and how (``source`` names a reader in ``READERS``, ``args`` its
    keyword arguments: entry, subentry, reaction, quantity, parsing settings, the data set's index in the parse)."""

    op = "read"
    invertible = False
    stage: str = "read"
    source: str = "exfor_entry"
    args: dict = field(default_factory=dict)
    chain_version: int = 1

    def apply(self, p=None) -> Points:
        return READERS[self.source](**self.args)

    def __str__(self):
        return f"read {self.args.get('subentry', '')} ({self.source})"


@dataclass(kw_only=True)
class Drop(Step):
    """Remove the points at ``removed`` (indices into the points as they were). ``kind`` names the rule (``blank``:
    no value; ``bound``: |y| above ``limit``; ``angle``: x below ``limit``; ``downsample``: at most ``limit`` points
    per MeV; ``band``: x inside ``band``; ``point``: points named one by one; ``flag``: points whose EXFOR flag is
    not data, ``nn_corpora.flags``; ``duplicate``: whole rows repeated); the reason says why."""

    op = "drop"
    invertible = False
    removed: list = field(default_factory=list)
    kind: str = ""
    limit: float | None = None
    band: list | None = None

    def apply(self, p):
        keep = np.ones(p.n, dtype=bool)
        keep[np.asarray(self.removed, dtype=int)] = False
        return p.take(keep)

    def __str__(self):
        what = {"blank": "blank value", "bound": f"|y| > {self.limit:g}" if self.limit is not None else "bound",
                "angle": f"x < {self.limit:g} deg" if self.limit is not None else "angle",
                "downsample": f"downsample to {self.limit:g} per MeV" if self.limit is not None else "downsample",
                "band": f"band {self.band[0]:g}-{self.band[1]:g} MeV" if self.band else "band",
                "point": "single points", "flag": "EXFOR flag", "duplicate": "repeated rows"}.get(self.kind, self.kind)
        return f"drop {len(self.removed)} pt" + (f" ({what})" if what else "")


@dataclass(kw_only=True)
class Split(Step):
    """One run of a data set whose EXFOR FLAG marks separate runs (``nn_corpora.flags``): keep the points of run
    ``run``; ``removed``: the points of the other runs (indices into the points as they were)."""

    op = "split"
    invertible = False
    run: str = ""
    removed: list = field(default_factory=list)

    def apply(self, p):
        keep = np.ones(p.n, dtype=bool)
        keep[np.asarray(self.removed, dtype=int)] = False
        return p.take(keep)

    def __str__(self):
        return f"run {self.run} of the data set ({len(self.removed)} pt of other runs left out)"


@dataclass(kw_only=True)
class Window(Step):
    """Keep the points with ``lo <= x <= hi`` (either bound may be None); ``removed`` records which went."""

    op = "window"
    invertible = False
    lo: float | None = None
    hi: float | None = None
    removed: list = field(default_factory=list)
    units: str = "MeV"

    def apply(self, p):
        keep = np.ones(p.n, dtype=bool)
        keep[np.asarray(self.removed, dtype=int)] = False
        return p.take(keep)

    @staticmethod
    def removed_by(x, lo, hi) -> list[int]:
        x = np.asarray(x, dtype=float)
        keep = np.ones(x.size, dtype=bool)
        if lo is not None:
            keep &= x >= lo
        if hi is not None:
            keep &= x <= hi
        return np.flatnonzero(~keep).tolist()

    def __str__(self):
        if self.hi is None:
            return f"window ≥ {self.lo:g} {self.units}"
        if self.lo is None:
            return f"window ≤ {self.hi:g} {self.units}"
        return f"window {self.lo:g}–{self.hi:g} {self.units}"


@dataclass(kw_only=True)
class Sort(Step):
    """Reorder the points: ``order`` is the permutation (new position i takes old point order[i])."""

    op = "sort"
    order: list = field(default_factory=list)
    key: str = "x"

    def apply(self, p):
        return p.take(np.asarray(self.order, dtype=int))

    def undo(self, p):
        return p.take(np.argsort(np.asarray(self.order, dtype=int)))

    def __str__(self):
        return f"sort by {self.key}"


@dataclass(kw_only=True)
class Scale(Step):
    """Multiply values (and, if ``errors``, uncertainties) by ``factor``, at ``idx`` (None: every point); ``units``:
    the unit change the factor makes ("mb/sr → b/sr"), if that is what it is."""

    op = "scale"
    factor: float = 1.0
    idx: list | None = None
    errors: bool = True
    units: str = ""

    def apply(self, p):
        if self.idx is None:
            return replace(p, y=p.y * self.factor, y_err=p.y_err * self.factor if self.errors else p.y_err)
        y, e, i = p.y.copy(), p.y_err.copy(), _idx(self.idx, p.n)
        y[i] *= self.factor
        if self.errors:
            e[i] *= self.factor
        return replace(p, y=y, y_err=e)

    def undo(self, p):
        if self.idx is None:
            return replace(p, y=p.y / self.factor, y_err=p.y_err / self.factor if self.errors else p.y_err)
        y, e, i = p.y.copy(), p.y_err.copy(), _idx(self.idx, p.n)
        y[i] /= self.factor
        if self.errors:
            e[i] /= self.factor
        return replace(p, y=y, y_err=e)

    def __str__(self):
        at = "" if self.idx is None else f" at {len(self.idx)} pt"
        return f"scale ×{self.factor:g}{at}" + (f" (units {self.units})" if self.units else "")


@dataclass(kw_only=True)
class Frame(Step):
    """Change of frame.

    ``kind="lab_to_cm"``: angles lab → CM (if ``angles``) and, for cross sections given in the lab frame (if
    ``values``), values and uncertainties times the solid-angle Jacobian dOmega_lab/dOmega_cm at the CM angle;
    relativistic two-body kinematics at lab energy ``E`` for ``projectile + target -> ejectile + residual(Ex)``.
    ``kind="relabel"``: angles taken as CM without conversion (EXFOR's frame code is wrong; nothing changes).
    ``kind="inverse_to_forward"``: x from beam energy per nucleon (inverse kinematics) to the equal-velocity proton
    energy on the nucleus (A, Z) at rest (``target``).
    """

    op = "frame"
    stage: str = "convert"
    kind: str = "lab_to_cm"
    E: float = 0.0
    target: list | None = None
    projectile: list | None = None
    ejectile: list | None = None
    residual: list | None = None
    Ex: float = 0.0
    angles: bool = True
    values: bool = False

    def _ft(self):
        from . import kinematics as kin

        return kin.frame_transform(tuple(self.target), tuple(self.projectile), float(self.E),
                                   None if self.ejectile is None else tuple(self.ejectile),
                                   None if self.residual is None else tuple(self.residual), float(self.Ex))

    def apply(self, p):
        from . import kinematics as kin

        if self.kind == "relabel":
            return p
        if self.kind == "inverse_to_forward":
            from .integral_curate import equivalent_proton_energy

            return replace(p, x=equivalent_proton_energy(p.x, *self.target))
        x = kin.lab_to_cm_angle(p.x, self._ft()) if self.angles else p.x
        if not self.values:
            return replace(p, x=x)
        J = self.jacobian(x)
        return replace(p, x=x, y=p.y * J, y_err=p.y_err * J)

    def jacobian(self, x_cm):
        """dOmega_lab / dOmega_cm at CM angles ``x_cm``."""
        from . import kinematics as kin

        return kin.dOmega_lab_dOmega_cm(x_cm, self._ft())

    def undo(self, p):
        from . import kinematics as kin

        if self.kind == "relabel":
            return p
        if self.kind == "inverse_to_forward":
            from .integral_curate import equivalent_proton_energy

            return replace(p, x=p.x / equivalent_proton_energy(np.ones(1), *self.target)[0])
        ft = self._ft()
        y, e = p.y, p.y_err
        if self.values:
            J = kin.dOmega_lab_dOmega_cm(p.x, ft)
            y, e = y / J, e / J
        return replace(p, x=kin.cm_to_lab_angle(p.x, ft) if self.angles else p.x, y=y, y_err=e)

    def __str__(self):
        if self.kind == "relabel":
            return "frame: angles taken as CM (EXFOR codes them lab)"
        if self.kind == "inverse_to_forward":
            return "frame: inverse → forward kinematics (equal-velocity proton energy)"
        what = ("angles" if self.angles else "") + (" and values (×J)" if self.values else "")
        return f"frame lab → CM ({what.strip().removeprefix('and ')})"


@dataclass(kw_only=True)
class Ratio(Step):
    """Divide values and uncertainties by the Rutherford cross section (b/sr; semi-relativistic kinematics at lab
    energy ``E``) at each CM angle."""

    op = "ratio"
    stage: str = "convert"
    E: float = 0.0
    target: list | None = None
    projectile: list | None = None

    def _sigma(self, x):
        from . import kinematics as kin

        ch = kin.elastic_kinematics(tuple(self.target), tuple(self.projectile), float(self.E))
        return kin.rutherford_xs_b_per_sr(x, ch)

    def apply(self, p):
        s = self._sigma(p.x)
        return replace(p, y=p.y / s, y_err=p.y_err / s)

    def undo(self, p):
        s = self._sigma(p.x)
        return replace(p, y=p.y * s, y_err=p.y_err * s)

    def __str__(self):
        return "ratio to Rutherford"


class _StoresBefore:
    """Mixin for the uncertainty steps: ``undo`` restores ``before`` at ``idx``."""

    def undo(self, p):
        e = p.y_err.copy()
        e[np.asarray(self.idx, dtype=int)] = self.before
        return replace(p, y_err=e)


@dataclass(kw_only=True)
class ErrorSet(_StoresBefore, Step):
    """Replace the uncertainties at ``idx`` by ``values`` (one value for all, or one per index); ``from_subentry``:
    the data set the values are taken from, if another."""

    op = "error_set"
    idx: list = field(default_factory=list)
    values: list | float = 0.0
    before: list = field(default_factory=list)
    from_subentry: str = ""

    def apply(self, p):
        e = p.y_err.copy()
        e[np.asarray(self.idx, dtype=int)] = self.values
        return replace(p, y_err=e)

    def __str__(self):
        return f"set uncertainty at {len(self.idx)} pt" + (f" (from {self.from_subentry})" if self.from_subentry else "")


@dataclass(kw_only=True)
class ErrorAdd(_StoresBefore, Step):
    """Add an uncertainty in quadrature at ``idx`` (``np.hypot(y_err, added)``): ``added`` absolute (one value, or one
    per index), or ``frac * |y|`` if ``frac`` is given."""

    op = "error_add"
    stage: str = "evaluate"
    idx: list = field(default_factory=list)
    added: list | float | None = None
    frac: float | None = None
    before: list = field(default_factory=list)

    def term(self, p):
        i = np.asarray(self.idx, dtype=int)
        return self.frac * np.abs(p.y[i]) if self.frac is not None else np.asarray(self.added, dtype=float)

    def apply(self, p):
        e, i = p.y_err.copy(), np.asarray(self.idx, dtype=int)
        e[i] = np.hypot(e[i], self.term(p))
        return replace(p, y_err=e)

    def __str__(self):
        what = f"{100 * self.frac:g} %" if self.frac is not None else "absolute"
        return f"add {what} uncertainty in quadrature at {len(self.idx)} pt"


@dataclass(kw_only=True)
class ErrorFloor(_StoresBefore, Step):
    """Raise uncertainties below ``frac * |y|`` to it; ``idx`` / ``before``: the points raised and their uncertainty."""

    op = "error_floor"
    stage: str = "evaluate"
    frac: float = 0.0
    idx: list = field(default_factory=list)
    before: list = field(default_factory=list)

    def apply(self, p):
        floor = self.frac * np.abs(p.y)
        return replace(p, y_err=np.where(p.y_err < floor, floor, p.y_err))

    def __str__(self):
        return f"error floor {100 * self.frac:g} % ({len(self.idx)} pt raised)"


@dataclass(kw_only=True)
class Norm(Step):
    """Set the normalisation uncertainty (fraction) to ``to``; ``before`` is what it was. ``default=True`` marks the
    default assigned where none is reported (a conversion, not a curation decision)."""

    op = "norm"
    to: float = 0.0
    before: float = 0.0
    default: bool = False

    def __post_init__(self):
        if self.default and self.stage == "curate":
            self.stage = "convert"

    def apply(self, p):
        return replace(p, norm=self.to)

    def undo(self, p):
        return replace(p, norm=self.before)

    def __str__(self):
        return f"normalisation {100 * self.to:g} %" + (" (default)" if self.default else "")


@dataclass(kw_only=True)
class AddModel(Step):
    """Add ``sign * values`` (a model prediction at the points, e.g. the TALYS compound-elastic cross section) to the
    values, and ``err_frac * values`` in quadrature to the uncertainties (``sqrt(y_err^2 + (err_frac values)^2)``); ``model`` names the model and its version.
    The stored values are replayed, never recomputed."""

    op = "add_model"
    stage: str = "model"
    values: list = field(default_factory=list)
    sign: float = -1.0
    err_frac: float = 0.0
    model: str = ""
    before: list = field(default_factory=list)

    def apply(self, p):
        v = np.asarray(self.values, dtype=float)
        return replace(p, y=p.y + self.sign * v, y_err=np.sqrt(p.y_err ** 2 + (self.err_frac * v) ** 2))

    def undo(self, p):
        v = np.asarray(self.values, dtype=float)
        return replace(p, y=p.y - self.sign * v, y_err=np.asarray(self.before, dtype=float))

    def __str__(self):
        return f"{'subtract' if self.sign < 0 else 'add'} {self.model}" + (
            f" (± {100 * self.err_frac:g} % of it)" if self.err_frac else "")


@dataclass(kw_only=True)
class Combine(Step):
    """Several data sets become one. ``inputs`` are the chains of the inputs (lists of step dicts), replayed and then
    combined by ``how``: ``merge`` concatenates them and sorts by x (stable), e.g. the pointers of one subentry that
    are one measurement; ``average`` takes the weighted mean on their common x (``Combine.average``), e.g. pointers
    measured on two samples in one run; ``replace`` takes x, y and y_err from its one input (another tabulation of the same data,
    e.g. the authors' thesis table), keeping the normalisation; the record's other per-point arrays (e.g. x_err, the
    EXFOR flag) belong to the replaced points and go with them (the input's own, if it has any, come instead)."""

    op = "combine"
    invertible = False
    how: str = "merge"
    inputs: list = field(default_factory=list)

    def apply(self, p=None):
        parts = [Chain.from_json(c).run() for c in self.inputs]
        if self.how == "merge":
            return self.merge(parts)
        if self.how == "average":
            return self.average(parts)[0]
        if self.how == "replace":
            return replace(p, x=parts[0].x, y=parts[0].y, y_err=parts[0].y_err, aligned=dict(parts[0].aligned))
        raise NotImplementedError(f"combine {self.how!r}")

    @staticmethod
    def average(parts: list[Points]) -> tuple[Points, np.ndarray]:
        """(points, which points of the first part they are): the 1/y_err^2-weighted mean of the parts on the x they
        share, y_err = statistical (+) half the spread of the parts, also kept as the aligned y_err_stat and
        y_err_sys_point; the normalisation and other per-point arrays of the first part, except the EXFOR ``flag``: an
        average has none (NaN), present if any part has one."""
        base = parts[0]
        common = base.x
        for o in parts[1:]:
            if o.x.size != base.x.size or not np.allclose(o.x, base.x, rtol=1e-9, atol=0):
                common = np.intersect1d(common, o.x)
        ys, ws = [], []
        for o in parts:
            idx = np.searchsorted(o.x, common)
            ys.append(o.y[idx])
            ws.append(1.0 / o.y_err[idx] ** 2)
        ys, ws = np.array(ys), np.array(ws)
        mean = np.sum(ws * ys, axis=0) / np.sum(ws, axis=0)
        stat = 1.0 / np.sqrt(np.sum(ws, axis=0))
        half_spread = 0.5 * (ys.max(axis=0) - ys.min(axis=0))
        keep = np.isin(np.arange(base.n), np.searchsorted(base.x, common))
        q = base.take(keep)
        aligned = {**q.aligned, "y_err_stat": stat, "y_err_sys_point": half_spread}
        if any("flag" in o.aligned for o in parts):
            aligned["flag"] = np.full(q.n, np.nan)
        return replace(q, y=mean, y_err=np.hypot(stat, half_spread), aligned=aligned), keep

    @staticmethod
    def merge(parts: list[Points]) -> Points:
        """Concatenate, then sort by x (stable, so equal angles keep the input order). Every per-point array any part
        has is kept, NaN at the points of a part without it (e.g. the EXFOR flag of one pointer of a subentry); such an
        array must be of floats."""
        x = np.concatenate([q.x for q in parts])
        order = np.argsort(x, kind="stable")
        keys = list(dict.fromkeys(k for q in parts for k in q.aligned))

        def column(q, k):
            if k in q.aligned:
                return np.asarray(q.aligned[k])
            if any(not np.issubdtype(np.asarray(o.aligned[k]).dtype, np.floating) for o in parts if k in o.aligned):
                raise ValueError(f"merge: {k!r} is missing from a part and is not a float array")
            return np.full(q.n, np.nan)

        cat = {k: np.concatenate([column(q, k) for q in parts])[order] for k in keys}
        return Points(x[order], np.concatenate([q.y for q in parts])[order],
                      np.concatenate([q.y_err for q in parts])[order], parts[0].norm, cat)

    def __str__(self):
        return f"{self.how} {len(self.inputs)} data sets"


@dataclass(kw_only=True)
class Round(Step):
    """Round every number to ``decimals`` decimal places as the JSON writer of the angular records does (pandas
    ``to_json``, double_precision 10); a hidden side effect of the writer, made visible."""

    op = "round"
    stage: str = "convert"
    decimals: int = 10

    def apply(self, p):
        import pandas as pd

        cols = {"x": p.x.tolist(), "y": p.y.tolist(), "y_err": p.y_err.tolist(), "norm": float(p.norm),
                **{k: np.asarray(v).tolist() for k, v in p.aligned.items()}}
        r = json.loads(pd.DataFrame([{"d": cols}]).to_json(orient="records", double_precision=self.decimals))[0]["d"]
        return Points(r["x"], r["y"], r["y_err"], r["norm"], {k: np.asarray(r[k], dtype=float) for k in p.aligned})

    def undo(self, p):  # rounding is not invertible; within 1e-10 relative, the identity is its inverse
        return p

    def __str__(self):
        return f"round to {self.decimals} decimals (JSON writer)"


@dataclass(kw_only=True)
class Exclude(Step):
    """The whole data set is left out of the corpus: the last step of an entry of ``data/<corpus>/excluded.json``
    (``nn_corpora.exclusions``). ``register`` and ``key``: the decision table that holds the decision and its key,
    where one does (``elm.EXCLUDED_NN``, ``"10817"``); a rule applied to every data set (no uncertainty, too few
    points) has none."""

    op = "exclude"
    invertible = False
    register: str = ""
    key: str = ""

    def apply(self, p):
        return p if p is None else p.take(np.zeros(p.n, dtype=bool))

    def __str__(self):
        where = f" ({self.register}" + (f" {self.key}" if self.key else "") + ")" if self.register else ""
        return "exclude the data set" + where


# --------------------------------------------------------------------------------------------------------------------
# reading: the head of every chain of an EXFOR angular or tabulated-corpus data set
# --------------------------------------------------------------------------------------------------------------------

def _finite(v):
    """JSON-safe settings: numpy scalars to Python, infinite bounds to None (and back in ``_settings``)."""
    v = _jsonable(v)
    if isinstance(v, float) and not np.isfinite(v):
        return None
    if isinstance(v, list):
        return [_finite(x) for x in v]
    if isinstance(v, dict):
        return {k: _finite(x) for k, x in v.items()}
    return v


def _settings(stored: dict) -> dict:
    out = dict(stored)
    for k in ("Einc_range", "Ex_range"):
        if k in out:
            out[k] = [np.inf if b is None else b for b in out[k]]
    return out


def stamp(entry, settings: dict, evaluated: bool = False) -> None:
    """Start the chain of every data set of an ``exfor_tools.ExforEntry`` with its ``Read``: the entry, reaction and
    quantity, the keyword arguments it was parsed with (``settings``: Einc_range, Ex_range, elastic_only,
    parsing_kwargs, filter_kwargs), and which of the parsed data sets it is (subentry, incident energy, and its rank
    among the data sets of that subentry and energy, i.e. the pointer). ``evaluated`` (the evaluated corpora,
    ``author_errors.SCOPE``): the Read also picks the authors' error columns (``author_errors.read``; the rule is
    kept as the Read's ``errors`` argument). A data set whose columns do not fit its rule keeps the message as
    ``m.read_failure``: the entry's other data sets are read, and the curation raises it only if this one is kept
    (``author_errors.check_read``)."""
    from . import author_errors

    r = entry.reaction
    reaction = {k: _finite(getattr(r, k)) for k in ("target", "projectile", "process", "product", "residual")
                if getattr(r, k, None) is not None}
    settings = _finite({k: v for k, v in settings.items() if k not in ("vocal", "disclude")})
    seen: dict = {}
    for m in entry.measurements:
        E = float(m.Einc) if hasattr(m, "Einc") else None
        key = (str(m.subentry), E)
        seen[key] = seen.get(key, -1) + 1
        args = {"entry": entry.entry, "quantity": entry.quantity, "reaction": reaction, "settings": settings,
                "subentry": str(m.subentry), "E": E, "rank": seen[key]}
        rule = None
        if evaluated:
            try:
                rule = author_errors.read(m)
            except ValueError as exc:
                m.read_failure = str(exc)
        if rule is not None:
            args["errors"] = rule
        m.chain = Chain([Read(source="exfor_entry", args=args)])


def read_exfor_entry(entry, quantity, reaction, settings, subentry, E, rank, errors=None) -> Points:
    """Re-parse the data set a ``stamp``ed Read names (needs the EXFOR database), with its error rule if any."""
    p, of = _read_parsed(entry, quantity, reaction, settings, subentry, E, rank)
    if errors is not None:
        from .author_errors import read_errors

        y_err, norm, _ = read_errors(errors, p.x, p.y, p.y_err, p.norm, of, subentry)
        p = replace(p, y_err=np.asarray(y_err, dtype=float), norm=norm)
    return p


def _read_parsed(entry, quantity, reaction, settings, subentry, E, rank) -> tuple[Points, dict]:
    """(points as parsed, exfor_tools' error columns) of the data set a Read names, copies of the cached parse."""
    sets = _parse(entry, quantity, json.dumps(reaction, sort_keys=True), json.dumps(settings, sort_keys=True))
    p, of = [(p, of) for sub, e, p, of in sets if sub == subentry and (E is None or e == E)][rank]
    return (replace(p, x=p.x.copy(), y=p.y.copy(), y_err=p.y_err.copy(),
                    aligned={k: np.array(v, copy=True) for k, v in p.aligned.items()}),
            {k: np.array(v, copy=True) for k, v in of.items()})


@lru_cache(maxsize=64)
def _parse(entry, quantity, reaction: str, settings: str) -> list:
    """[(subentry, incident energy, points, error columns)] of an EXFOR entry parsed as a Read's arguments say (the
    records of one entry share the parse)."""
    from exfor_tools import ExforEntry
    from exfor_tools.reaction import Reaction

    r = Reaction(**{k: tuple(v) if isinstance(v, list) else v for k, v in json.loads(reaction).items()})
    e = ExforEntry(entry, r, quantity, **_settings(json.loads(settings)))
    return [(str(m.subentry), float(m.Einc) if hasattr(m, "Einc") else None, measurement_points(m),
             dict(getattr(m, "other_fields", None) or {})) for m in e.measurements]


def read_doering(subentry, scale) -> Points:
    """Doering's thesis Table 5 for one subentry (``author_errors.doering_table``), in the record's units."""
    from .author_errors import doering_table

    t = doering_table()[subentry]
    return Points([a for a, _, _ in t], [v * scale for _, v, _ in t], [v * scale * e / 100 for _, v, e in t])


def read_integral_set(**args) -> Points:
    """An angle-integrated data set as ``integral_curate`` reads it (``integral_curate.read_integral``)."""
    from .integral_curate import read_integral

    return read_integral(**args)


READERS["exfor_entry"] = read_exfor_entry
READERS["doering"] = read_doering
READERS["integral_set"] = read_integral_set


# --------------------------------------------------------------------------------------------------------------------
# applying steps to the two containers the curation works on
# --------------------------------------------------------------------------------------------------------------------

def measurement_points(m) -> Points:
    """Points of an ``exfor_tools`` distribution (x, x_err, y, statistical_err, systematic_norm_err; the points
    without an EXFOR author column, ``author_blank``, where the Read marked them; EXFOR's ``flag``, NaN where a point
    has none, if the data set has a FLAG column)."""
    aligned = {"x_err": np.asarray(m.x_err)}
    if getattr(m, "author_blank", None) is not None:
        aligned["author_blank"] = np.asarray(m.author_blank)
    if getattr(m, "flag", None) is not None:
        aligned["flag"] = np.asarray(m.flag, dtype=float)
    return Points(m.x, m.y, m.statistical_err, float(m.systematic_norm_err), aligned)


def apply_to_measurement(m, step: Step) -> Points:
    """Apply ``step`` to an ``exfor_tools`` distribution in place and append it to the distribution's ``chain``
    (started if the distribution has none, e.g. in tests). Returns the points before the step."""
    if getattr(m, "chain", None) is None:
        m.chain = Chain()
    old = measurement_points(m)
    new = step.apply(old)
    if new.x is not old.x:
        m.x = new.x
    if new.y is not old.y:
        m.y = new.y
    if new.y_err is not old.y_err:
        m.statistical_err = new.y_err
    if new.aligned.get("x_err") is not old.aligned["x_err"]:
        m.x_err = new.aligned.get("x_err", np.zeros(new.n))
    for key in ("author_blank", "flag"):
        if key in old.aligned:
            setattr(m, key, new.aligned.get(key))
    if new.norm != old.norm:
        m.systematic_norm_err = new.norm
    m.rows = int(new.n)
    m.chain.append(step)
    return old


def payload_points(payload: dict) -> Points:
    """The points of a record's ``data`` (its ``flag``, null where a point has none, as floats with NaN)."""
    d = payload["data"]
    n = len(d["x"])
    aligned = {k: np.asarray(v, dtype=float) if k == "flag" else np.asarray(v) for k, v in d.items()
               if k not in ("x", "y", "y_err") and isinstance(v, list) and len(v) == n}
    return Points(d["x"], d["y"], d["y_err"], float(d.get("systematic_normalization_error", 0.0)), aligned)


def apply_to_payload(payload: dict, step: Step) -> Points:
    """Apply ``step`` to a record's ``data`` in place (only the arrays it changes are rewritten) and append it to the
    record's ``chain``. Returns the points before the step. The record's ``flag_notes`` go with its ``flag``."""
    d = payload["data"]
    old = payload_points(payload)
    new = step.apply(old)
    for key, a, b in (("x", old.x, new.x), ("y", old.y, new.y), ("y_err", old.y_err, new.y_err)):
        if a is not b:
            d[key] = b.tolist()
    for key, a in old.aligned.items():
        if key not in new.aligned:
            del d[key]
        elif new.aligned[key] is not a:
            d[key] = [None if v != v else v for v in new.aligned[key].tolist()] if key == "flag" else \
                new.aligned[key].tolist()
    if "flag" not in d:
        payload.pop("flag_notes", None)
    if new.norm != old.norm:
        d["systematic_normalization_error"] = new.norm
    payload.setdefault("chain", []).append(step.to_dict())
    return old


def _from_record(payload: dict) -> dict:
    """The Read arguments a record already holds: its subentry, entry and incident energy."""
    sub = str(payload.get("EXFORAccessionNumber", ""))
    return {"subentry": sub, "entry": sub[:5], "E": payload.get("energy")}


def slim_reads(payload: dict) -> list:
    """The record's chain as written: the Read's arguments the record already holds are left out (``chain_of`` puts
    them back)."""
    items = list(payload.get("chain") or [])
    if items and items[0].get("op") == "read" and "args" in items[0]:
        derived = _from_record(payload)
        args = {k: v for k, v in items[0]["args"].items() if not (k in derived and v == derived[k])}
        items[0] = {**items[0], "args": args}
    return items


def chain_of(payload: dict) -> Chain:
    """The record's chain as step objects, the Read's arguments completed from the record."""
    items = list(payload.get("chain") or [])
    if items and items[0].get("op") == "read" and "args" in items[0]:
        source = items[0].get("source", "exfor_entry")
        derived = _from_record(payload)
        keys = ("subentry", "entry", "E") if source == "exfor_entry" else ("subentry", "entry")
        items[0] = {**items[0], "args": {**{k: derived[k] for k in keys}, **items[0]["args"]}}
    return Chain.from_json(items)


# --------------------------------------------------------------------------------------------------------------------
# reading a record's history from its chain (schema v2: these replace the fields that copied it)
# --------------------------------------------------------------------------------------------------------------------

def points_before(payload: dict, op: str) -> Points | None:
    """The record's points just before its last ``op`` step (the steps from the end back to and including it
    undone), or None if the chain has no such step. Raises if a step on the way has no inverse."""
    chain = chain_of(payload)
    last = [i for i, s in enumerate(chain) if s.op == op]
    return _undo_to(payload, last[-1]) if last else None


def pre_floor_errors(payload: dict) -> np.ndarray:
    """y_err before the ELM 2 % error floor (and, in the _direct sectors, before the compound-elastic uncertainty
    added after it): schema v1's data.y_err_before_floor. The record's y_err if no floor was applied."""
    p = points_before(payload, "error_floor")
    return np.asarray(payload["data"]["y_err"], dtype=float) if p is None else p.y_err


def errors_before_added_error(payload: dict) -> np.ndarray:
    """y_err before the ELM evaluation's added error (ADDED_ERRORS): schema v1's data.y_err_before_added_error."""
    for i, s in enumerate(chain_of(payload)):
        if s.op == "error_add" and s.stage == "evaluate" and s.frac is not None:
            break
    else:
        return pre_floor_errors(payload)
    return _undo_to(payload, i).y_err


def _undo_to(payload: dict, i: int) -> Points:
    """The record's points before step ``i`` of its chain (the steps from the end back to ``i`` undone)."""
    chain, p = chain_of(payload), payload_points(payload)
    for step in reversed(chain[i:]):
        if isinstance(step, (Drop, Window)):
            raise ValueError(f"{payload.get('EXFORAccessionNumber')}: points removed after step {i}")
        p = step.undo(p)
    return p


def measured(payload: dict) -> Points:
    """The record's points before its model step (TALYS compound elastic): y is schema v1's data.y_measured, y_err
    its data.y_err_before_compound. The record's own points if it has no model step."""
    p = points_before(payload, "add_model")
    return payload_points(payload) if p is None else p


def compound_elastic(payload: dict) -> np.ndarray | None:
    """The TALYS compound elastic the model step subtracted or added (schema v1's data.compound_elastic), or None."""
    for s in reversed(chain_of(payload)):
        if s.op == "add_model":
            return np.asarray(s.values, dtype=float)
    return None


def norm_source(payload: dict) -> str:
    """Why the record has its normalisation uncertainty: the reason of its last Norm step (schema v1's
    norm_err_source), or "". Before a Combine, its first input's."""
    return _norm_reason(payload.get("chain") or [])


def _norm_reason(steps: list) -> str:
    for s in reversed(steps):
        if s.get("op") == "norm":
            return s.get("reason", "")
        if s.get("op") == "combine" and s.get("inputs"):
            return _norm_reason(s["inputs"][0])
    return ""


def has_step(payload: dict, op: str) -> bool:
    """Whether the record's chain has an ``op`` step (e.g. "ratio": divided by the Rutherford cross section, with the
    semi-relativistic kinematics of ``kinematics.rutherford_xs_b_per_sr``)."""
    return any(s.get("op") == op for s in payload.get("chain") or [])


def mark(payload: dict, name: str) -> None:
    """Record that the evaluation ``name`` (e.g. "author-errors v4") has seen the record: its ``evaluations`` list.
    An evaluation that changes nothing leaves no step, so the chain alone cannot say it ran; the mark keeps an
    evaluation from being applied twice."""
    marks = payload.setdefault("evaluations", [])
    if name not in marks:
        marks.append(name)


def unmark(payload: dict, name: str) -> None:
    marks = [m for m in payload.get("evaluations") or [] if m != name]
    if marks:
        payload["evaluations"] = marks
    else:
        payload.pop("evaluations", None)


def replay_columns(payload: dict) -> tuple[Points, dict] | None:
    """(the record's points, {label: EXFOR error column at those points, in the record's units}): the chain replayed
    from its Read once per error column of the data set, that column as the uncertainty and the steps that change
    only uncertainties (error_set, error_add, error_floor, add_model) skipped, so each point keeps its own EXFOR row
    and the column is scaled as the values were. None if the chain does not start with an EXFOR Read or replaces the
    points (Combine)."""
    chain = chain_of(payload)
    if not chain or not isinstance(chain[0], Read) or chain[0].source != "exfor_entry":
        return None
    if any(isinstance(s, Combine) for s in chain):
        return None
    a = chain[0].args
    p, of = _read_parsed(a["entry"], a["quantity"], a["reaction"], a["settings"], a["subentry"], a["E"], a["rank"])
    keep = [s for s in chain[1:] if not isinstance(s, (ErrorSet, ErrorAdd, ErrorFloor, AddModel))]
    out = {}
    for label, col in of.items():
        q = replace(p, y_err=np.abs(np.nan_to_num(np.asarray(col, dtype=float))))
        for step in keep:
            q = step.apply(q)
        out[label] = q.y_err
    return chain.run(), out


def implausible_error_mask(payload: dict, x=None) -> np.ndarray:
    """Points whose reported errors the record flags as implausible (``implausible_point_errors``: lo <= x < hi, None
    open); all False otherwise. Such points take the per-point floor and stay out of reported-error statistics."""
    x = np.asarray(payload["data"]["x"] if x is None else x, dtype=float)
    flag = payload.get("implausible_point_errors")
    if not flag:
        return np.zeros(x.shape, bool)
    lo, hi = flag["e_range_MeV"]
    return (x >= (-np.inf if lo is None else lo)) & (x < (np.inf if hi is None else hi))
