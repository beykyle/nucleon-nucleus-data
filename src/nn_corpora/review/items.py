"""Review items: every note a review tool makes about a system or a data set, in one file per build.

An item says one thing about one place: a system (``corpus``, ``system``), one of its subentries, or one data set (a
record key, ``common.set_key``: ``SUBENTRY[#POINTER][ run R]``). Its ``level`` says what Kyle does with it:

- ``decide``: a decision is open; the dossier lists these first, each linked to its row;
- ``look``: worth a look while reviewing the row;
- ``info``: context.

Items never go into records (records state the final curation only); they live in ``review_items.json`` next to the
dossiers (``scripts/review.py``), outside ``data/``.

Producers. A producer is a function ``f(ctx: Context) -> Iterable[Item]`` registered with ``@producer("name")``
(``nn_corpora.review.producers`` holds the built-in ones). ``collect`` runs every registered producer (or the ones
named) and stamps each item's ``source`` with the producer's name. Adding a tool means writing and registering one
function; nothing else changes. A producer that needs an input outside the build (a manual-notes file, a census)
reads its path from ``ctx.inputs`` and yields nothing when it is not given.

Hand notes say what no producer and no record says: ``collect`` refuses a note that repeats a fact of its records
(``producers.note_repeats``).
"""
from __future__ import annotations

import json
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field, fields
from functools import cached_property
from pathlib import Path
from typing import Callable, Iterable

from . import common as R

#: what Kyle does with an item, in the order the dossier shows them
LEVELS = ("decide", "look", "info")
#: the corpora the review covers, heavy to light (the index's order)
CORPORA = ("elm", "elm_light", "elm_test")


@dataclass(frozen=True)
class Item:
    corpus: str
    system: str                 #: the target file stem ("Pb_208", "C_0")
    kind: str                   #: what the item is about ("window", "odd-A", "normalisation group", ...)
    level: str                  #: one of LEVELS
    title: str
    text: str = ""
    subentry: str = ""          #: the EXFOR subentry (8 characters), or "" for a system item
    record: str = ""            #: a data set of the subentry (``common.set_key``), or "" for every data set of it
    projectile: str = ""        #: "n" / "p" where the item is about one projectile's rules
    evidence: str = ""          #: where the evidence is (a file, a figure, an anchor)
    source: str = ""            #: the producer
    sector: str = ""            #: the sector of the data set where the subentry has data sets in several sectors

    def __post_init__(self):
        if self.level not in LEVELS:
            raise ValueError(f"item level {self.level!r} not in {LEVELS}: {self.title!r}")
        if not self.corpus or not self.system or not self.kind or not self.title:
            raise ValueError(f"an item needs corpus, system, kind and title: {self}")
        if self.record and not self.subentry:
            raise ValueError(f"an item about a data set names its subentry: {self}")
        if self.record and not self.record.startswith(self.subentry):
            raise ValueError(f"record {self.record!r} is not a data set of subentry {self.subentry!r}")

    @property
    def key(self) -> tuple[str, str]:
        return self.corpus, self.system

    def to_dict(self) -> dict:
        return {k: v for k, v in asdict(self).items() if v != "" or k in ("corpus", "system", "kind", "level", "title")}

    @staticmethod
    def from_dict(d: dict) -> "Item":
        names = {f.name for f in fields(Item)}
        unknown = set(d) - names
        if unknown:
            raise ValueError(f"unknown item fields {sorted(unknown)}: {d}")
        return Item(**d)


# --------------------------------------------------------------------------------------------------------------------
# what a producer sees
# --------------------------------------------------------------------------------------------------------------------

@dataclass
class Context:
    """A build (a directory holding ``data/`` and ``spec/``), the systems to cover, and the inputs of the producers
    that read files outside the build (``inputs``: name -> path)."""

    build: Path
    systems: list[tuple[str, str]] | None = None      #: (corpus, stem) to cover; None: every system of the build
    inputs: dict = field(default_factory=dict)
    #: what the producers could not place (printed by the CLI)
    warnings: list = field(default_factory=list)

    def __post_init__(self):
        self.build = Path(self.build)
        self.inputs = {k: Path(v) for k, v in (self.inputs or {}).items() if v}

    @property
    def data(self) -> Path:
        return self.build / "data"

    @property
    def windows_csv(self) -> Path:
        return self.build / "spec" / "windows.csv"

    @property
    def flags_csv(self) -> Path:
        return self.build / "spec" / "flags.csv"

    @cached_property
    def all_systems(self) -> list[tuple[str, str]]:
        """Every (corpus, stem) of the build, heavy corpora first, then by Z and A."""
        return [(c, s) for c in CORPORA for s in R.targets(c, self.data)]

    def covered(self) -> list[tuple[str, str]]:
        return list(self.systems) if self.systems is not None else self.all_systems

    def covers(self, corpus: str, stem: str) -> bool:
        return self.systems is None or (corpus, stem) in self.systems

    def records(self, corpus: str, stem: str) -> dict[str, list[dict]]:
        """{sector: records} of one system (cached)."""
        key = (corpus, stem)
        if key not in self._records:
            self._records[key] = R.system_records(corpus, stem, self.data)
        return self._records[key]

    def excluded(self, corpus: str, stem: str) -> list[dict]:
        """The system's entries of ``data/<corpus>/excluded.json`` (``common.excluded_entries``)."""
        return R.excluded_entries(corpus, stem, self.data)

    @cached_property
    def _records(self) -> dict:
        return {}

    @cached_property
    def subentry_systems(self) -> dict[str, list[tuple[str, str]]]:
        """subentry -> the (corpus, stem) whose files or exclusion entries hold it (every system of the build)."""
        out: dict = defaultdict(list)
        for c, s in self.all_systems:
            for sub in {str(r["EXFORAccessionNumber"])[:8] for recs in self.records(c, s).values() for r in recs}:
                out[sub].append((c, s))
        for c in CORPORA:
            for e in R.excluded_entries(c, None, self.data):
                sub = e["subentry"][:8]
                stem = R.excluded_stem(e["target"]) if e.get("target") else ""
                if sub and stem and (c, stem) not in out[sub]:
                    out[sub].append((c, stem))
        return dict(out)


# --------------------------------------------------------------------------------------------------------------------
# producers
# --------------------------------------------------------------------------------------------------------------------

Producer = Callable[[Context], Iterable[Item]]
PRODUCERS: dict[str, Producer] = {}


def producer(name: str):
    """Register ``f(ctx) -> Iterable[Item]`` under ``name`` (its items' ``source``)."""
    def wrap(f: Producer) -> Producer:
        if name in PRODUCERS and PRODUCERS[name] is not f:
            raise ValueError(f"producer {name!r} registered twice")
        PRODUCERS[name] = f
        return f
    return wrap


def collect(ctx: Context, names: Iterable[str] | None = None) -> list[Item]:
    """The items of the producers named (default: every registered one) for the context's systems, each stamped with
    its producer, in a stable order."""
    from . import producers  # noqa: F401  (registers the built-in producers)

    out = []
    for name in (list(names) if names is not None else list(PRODUCERS)):
        if name not in PRODUCERS:
            raise KeyError(f"no producer {name!r}; registered: {sorted(PRODUCERS)}")
        for it in PRODUCERS[name](ctx):
            if ctx.covers(it.corpus, it.system):
                out.append(Item(**{**asdict(it), "source": name}))
    out = sort(dedupe(out))
    repeats = producers.note_repeats(ctx, out)
    if repeats:
        raise ValueError("notes that repeat what the records or the producers state (drop or shorten them):\n"
                         + "\n".join(repeats))
    return sort(mark(ctx, out))


def mark(ctx: Context, items: list[Item]) -> list[Item]:
    """A note without text marks the items of other producers of its kind at its place (same system, the projectile
    if the note names one, subentry, data set): they take the note's level, its title leads theirs and its evidence is
    added; the note itself is then left out. A marking note that finds nothing stays, with a warning."""
    notes_ = [it for it in items if it.source == "notes" and not it.text]
    if not notes_:
        return items
    out = [it for it in items if it not in notes_]
    for n in notes_:
        hit = False
        for i, it in enumerate(out):
            if it.source == "notes" or it.kind != n.kind or (it.corpus, it.system) != (n.corpus, n.system):
                continue
            if (n.projectile and it.projectile != n.projectile) or it.subentry != n.subentry or it.record != n.record:
                continue
            out[i] = Item(**{**asdict(it), "level": n.level, "title": f"{n.title}: {it.title}",
                             "evidence": "; ".join(filter(None, (it.evidence, n.evidence)))})
            hit = True
        if not hit:
            out.append(n)
            ctx.warnings.append(f"note {n.title!r} ({n.corpus}/{n.system}) marks no {n.kind!r} item; kept as a note")
    return out


def dedupe(items: Iterable[Item]) -> list[Item]:
    seen, out = set(), []
    for it in items:
        if it not in seen:
            seen.add(it)
            out.append(it)
    return out


def sort(items: Iterable[Item]) -> list[Item]:
    order = {c: i for i, c in enumerate(CORPORA)}
    return sorted(items, key=lambda it: (order.get(it.corpus, 9), R.stem_order(it.system) if "_" in it.system else
                                         ("", 0), LEVELS.index(it.level), it.subentry, it.record, it.source, it.title))


# --------------------------------------------------------------------------------------------------------------------
# the file
# --------------------------------------------------------------------------------------------------------------------

def write(items: list[Item], path: Path, build: Path | None = None) -> None:
    doc = {"build": str(build) if build else "", "levels": list(LEVELS),
           "counts": counts(items), "items": [it.to_dict() for it in items]}
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")


def read(path: Path) -> list[Item]:
    return [Item.from_dict(d) for d in json.loads(Path(path).read_text())["items"]]


def counts(items: Iterable[Item]) -> dict:
    """{"by_level": {...}, "by_source": {source: {level: n}}}."""
    by_src: dict = defaultdict(Counter)
    for it in items:
        by_src[it.source][it.level] += 1
    return {"by_level": dict(Counter(it.level for it in items)),
            "by_source": {s: dict(c) for s, c in sorted(by_src.items())}}


# --------------------------------------------------------------------------------------------------------------------
# merge by record
# --------------------------------------------------------------------------------------------------------------------

def of_system(items: Iterable[Item], corpus: str, stem: str) -> list[Item]:
    return [it for it in items if it.corpus == corpus and it.system == stem]


def attach(items: Iterable[Item], rows: Iterable[tuple]) -> tuple[dict[str, list[Item]], list[Item]]:
    """Merge items onto a system's rows. ``rows``: (row id, set key[, sector]) tuples. An item with a ``record`` goes to
    the rows of that data set, one with only a ``subentry`` to every row of the subentry, either only in its
    ``sector`` where it names one; the rest (system items, and items
    whose data set has no row) are returned apart. Returns ({row id: items}, system items)."""
    rows = list(rows)
    by_row: dict[str, list[Item]] = {row[0]: [] for row in rows}
    apart = []
    for it in items:
        hit = []
        if it.subentry:
            for rid, key, *sector in rows:
                if it.sector and sector and sector[0] != it.sector:
                    continue
                sub = key.split("#")[0].split(" ")[0][:8]
                if it.record:
                    if key == it.record:
                        hit.append(rid)
                elif sub == it.subentry:
                    hit.append(rid)
        for rid in hit:
            by_row[rid].append(it)
        if not hit:
            apart.append(it)
    return by_row, apart


#: words that carry no fact (for ``repeats``)
_STOP = frozenset("the and for with from this that are was were not its into than then their there which when where "
                  "has have had but all any one per its also only been being".split())


def words(text: str) -> set[str]:
    """The content words of a text (lower case, 3 or more characters, numbers kept)."""
    return {w for w in re.findall(r"[a-z0-9][a-z0-9.-]*[a-z0-9]|[a-z0-9]", str(text).lower())
            if (len(w) >= 3 or w[0].isdigit()) and w not in _STOP}


def repeats(text: str, fact: str, share: float = 0.7, least: int = 5) -> bool:
    """True if ``text`` mostly restates ``fact``: at least ``share`` of its content words (and at least ``least``
    of them) are in ``fact``."""
    a = words(text)
    return len(a) >= least and len(a & words(fact)) >= share * len(a)


def level_counts(items: Iterable[Item]) -> dict[str, int]:
    c = Counter(it.level for it in items)
    return {lv: c.get(lv, 0) for lv in LEVELS}


# --------------------------------------------------------------------------------------------------------------------
# the markdown index (replaces the separate review lists)
# --------------------------------------------------------------------------------------------------------------------

def markdown(items: list[Item], title: str = "Review items", sources: Iterable[str] | None = None) -> str:
    """An index of the items (of the producers named), one section per producer, one row per item, by system."""
    srcs = list(sources) if sources is not None else sorted({it.source for it in items})
    lines = [f"# {title}", "", "Generated by `scripts/review.py` from `review_items.json`; levels: decide (open "
             "decision), look (worth a look), info (context). Records never carry these.", ""]
    for src in srcs:
        sel = [it for it in items if it.source == src]
        c = level_counts(sel)
        lines += [f"## {src} ({len(sel)} items: " + ", ".join(f"{v} {k}" for k, v in c.items()) + ")", "",
                  "| level | corpus | system | data set | kind | title | text |", "|---|---|---|---|---|---|---|"]
        for it in sel:
            cell = lambda s: " ".join(str(s).split()).replace("|", "\\|")  # noqa: E731
            lines.append(f"| {it.level} | {it.corpus} | {R.stem_plain(it.system) if '_' in it.system else it.system}"
                         f"{' (' + it.projectile + ')' if it.projectile else ''} | {it.record or it.subentry} | "
                         f"{it.kind} | {cell(it.title)} | {cell(it.text)} |")
        lines.append("")
    return "\n".join(lines)
