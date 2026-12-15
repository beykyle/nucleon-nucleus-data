"""Shared helpers of the review tools: finding records, naming data sets, fixed colours, status.

Everything here reads the curated JSON only (``data/<corpus>/<sector>/<Target>.json``).
"""
from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
DATA = REPO / "data"

#: sectors that are angle-integrated (x = lab energy, MeV)
INTEGRAL_SECTORS = ("neutron_total", "proton_reaction", "proton_reaction_direct", "proton_reaction_inverse")
#: angular sectors in plotting order; *_direct copies are the same sets with TALYS compound elastic subtracted
ANGULAR_SECTORS = ("elastic_diff_xs", "elastic_diff_xs_direct", "elastic_ay", "charge_exchange")
SECTORS = ANGULAR_SECTORS[:1] + ANGULAR_SECTORS[2:] + ("neutron_total", "proton_reaction", "proton_reaction_inverse",
                                                         "elastic_diff_xs_direct", "proton_reaction_direct")

#: qualitative colours assigned to data sets in a fixed order per target (``Palette``), never cycled within a figure:
#: matplotlib's tab10, then 22 further hand-picked colours distinct from it and from each other; a group with more sets
#: takes evenly spaced colours of a perceptual map, interleaved so neighbours in the order differ
_EXTRA = ["#000000", "#e6194b", "#3cb44b", "#b8860b", "#4363d8", "#f58231", "#911eb4", "#42d4f4", "#f032e6",
          "#bfef45", "#469990", "#9a6324", "#800000", "#808000", "#000075", "#708090", "#cd5c5c", "#6a5acd",
          "#a9a9a9", "#556b2f", "#20b2aa", "#ff1493"]


def _base_colours() -> list:
    from matplotlib import colormaps
    from matplotlib.colors import to_hex

    return [to_hex(colormaps["tab10"](i)) for i in range(10)] + _EXTRA


def corpus_files(corpus: str, data: Path = DATA) -> dict[str, list[Path]]:
    """{target stem: [files]} of a corpus (every sector)."""
    out: dict[str, list[Path]] = {}
    for p in sorted((Path(data) / corpus).glob("*/*.json")):
        out.setdefault(p.stem, []).append(p)
    return out


def targets(corpus: str, data: Path = DATA) -> list[str]:
    """The corpus's systems (file stems), ordered by Z then A (natural element first)."""
    return sorted(corpus_files(corpus, data), key=stem_order)


def stem_order(stem: str):
    sym, A = stem.split("_")
    return (_z(sym), int(A))


@lru_cache(None)
def _z(sym: str) -> int:
    import periodictable

    return int(periodictable.elements.symbol(sym).number)


def stem_AZ(stem: str) -> tuple[int, int]:
    sym, A = stem.split("_")
    return int(A), _z(sym)


def stem_label(stem: str) -> str:
    """"Pb_208" -> "208Pb" (mathtext superscript), "Ca_0" -> "natCa"."""
    sym, A = stem.split("_")
    return rf"$^{{\rm nat}}${sym}" if A == "0" else rf"$^{{{A}}}${sym}"


def stem_plain(stem: str) -> str:
    sym, A = stem.split("_")
    return f"nat{sym}" if A == "0" else f"{A}{sym}"


def load(path) -> list[dict]:
    return [r for r in json.loads(Path(path).read_text()) if isinstance(r, dict) and "data" in r]


def system_records(corpus: str, stem: str, data: Path = DATA) -> dict[str, list[dict]]:
    """{sector: records} of one system."""
    return {p.parent.name: load(p) for p in corpus_files(corpus, data).get(stem, [])}


_COMPOUND = re.compile(r"^([A-Z][A-Za-z]?)-(OXI|CMP|ALY)$")


def excluded_stem(target: str) -> str:
    """The file stem an ``excluded.json`` target belongs to: "Ca-40" and "Ca_40" -> "Ca_40"; a compound, oxide or
    alloy sample of an element ("ZR-OXI") -> the natural element's stem ("Zr_0")."""
    m = _COMPOUND.match(str(target))
    if m:
        return f"{m.group(1).title()}_0"
    return str(target).replace("-", "_")


def excluded_entries(corpus: str, stem: str | None = None, data: Path = DATA) -> list[dict]:
    """Rows of ``data/<corpus>/excluded.json`` (of one system, if ``stem``): sector, data set, energy, and the stage,
    decision table (``register`` / ``key``) and reason of the entry's ``exclude`` step."""
    path = Path(data) / corpus / "excluded.json"
    if not path.exists():
        return []
    rows = []
    for sec, section in json.loads(path.read_text()).get("sectors", {}).items():
        for e in section.get("excluded", []):
            if stem is not None and excluded_stem(e.get("target", "")) != stem:
                continue
            step = (e.get("chain") or [{}])[-1]
            if "energies" in e:
                en = e["energies"]
                energy = f"{min(en):g}-{max(en):g} ({e.get('count', len(en))} energies)"
            else:
                energy = "" if e.get("energy") is None else f"{e['energy']:g}"
            sub = str(e.get("subentry") or e.get("entry") or "") + (f"#{e['pointer']}" if e.get("pointer") else "")
            rows.append(dict(sector=sec, subentry=sub, target=e.get("target", ""), E_MeV=energy,
                             stage=step.get("stage", "curate"),
                             table=" ".join(filter(None, (step.get("register", ""), str(step.get("key", ""))))),
                             reason=step.get("reason", "")))
    return rows


# --------------------------------------------------------------------------------------------------------------------
# naming
# --------------------------------------------------------------------------------------------------------------------

def author_year(rec: dict) -> tuple[str, str]:
    """(first author's surname, year): from the record's ``exfor`` block (integral records) or its ``source`` line."""
    ex = rec.get("exfor") or {}
    if ex.get("author"):
        name = ex["author"].split(",")[0].strip()
        name = re.sub(r"\s+(JR|SR|II|III)\.?$", "", name, flags=re.I)
        sur = name.split(".")[-1].strip().title()
        return sur, str(ex.get("year", ""))[:4]
    src = str(rec.get("source", ""))
    first = src.split(",")[0].strip()
    sur = first.split(".")[-1].strip() if first else ""
    m = re.search(r"\((\d{4})\)", src)
    return sur, (m.group(1) if m else "")


def set_key(rec: dict) -> str:
    """Identifies a data set within a target: subentry, the pointer (integral sets) and the run (a data set split by
    its EXFOR flags, ``nn_corpora.flags``): "10277005 run 1"."""
    p, r = rec.get("pointer"), rec.get("run")
    return str(rec["EXFORAccessionNumber"]) + (f"#{p}" if p else "") + (f" run {r}" if r else "")


def set_label(rec: dict) -> str:
    """"10047102 Foster 1971" (subentry, first author, year)."""
    a, y = author_year(rec)
    return f"{set_key(rec)} {a} {y}".strip()


def status(rec: dict) -> str:
    """"use", "excluded" or "out-of-domain"."""
    if rec.get("out_of_domain"):
        return "out-of-domain"
    return (rec.get("curation") or {}).get("status", "use")


def status_reasons(rec: dict) -> list[str]:
    c = rec.get("curation") or {}
    out = list(c.get("reasons") or [])
    if rec.get("out_of_domain"):
        out.insert(0, f"out of domain: {rec.get('out_of_domain_reason', '')}")
    return out


def is_open(rec: dict) -> bool:
    """Drawn with open markers: excluded or out of domain."""
    return status(rec) != "use"


def window_edges(rec: dict) -> list[float]:
    """The edges no energy average of an integral record may cross (``averaging.averages(..., edges=)``): its
    system's integral window and its band (``regions.windows``), above the floor (``windows.Windows.edges``)."""
    from .. import decisions as D

    win = (rec.get("regions") or {}).get("windows") or {}
    return sorted({float(v) for band in (win.get("int") or []) + (win.get("int_check") or []) for v in band
                   if v > D.E_FLOOR_MEV})


def energy_of(rec: dict) -> float | None:
    e = rec.get("energy")
    return None if e is None else float(e)


def arrays(rec: dict):
    d = rec["data"]
    return (np.asarray(d["x"], float), np.asarray(d["y"], float), np.asarray(d["y_err"], float))


#: record type -> observable: "dsdo" (elastic dsigma/dOmega, b/sr), "ratio" (sigma / sigma_Rutherford), "ay",
#: "pn" ((p,n) to the IAS, b/sr), "integral" (sigma_tot, sigma_R; b)
OBSERVABLES = {"ECS": "dsdo", "ECS_Rutherford": "ratio", "APower": "ay", "CS": "integral"}


def observable(rec: dict) -> str:
    if rec["sector"] == "charge_exchange":
        return "pn"
    return OBSERVABLES.get(rec.get("type", ""), "dsdo")


# --------------------------------------------------------------------------------------------------------------------
# colours: one per normalisation group, fixed per target
# --------------------------------------------------------------------------------------------------------------------

#: sectors whose sets share one colour sequence (a set and its *_direct copy keep one colour)
PALETTE_GROUPS = (("elastic_diff_xs", "elastic_diff_xs_direct"), ("elastic_ay",), ("charge_exchange",),
                  ("neutron_total",), ("proton_reaction", "proton_reaction_direct"), ("proton_reaction_inverse",))


def colour_key(rec: dict) -> str:
    """What a colour stands for: the record's normalisation group (``norm_group``), else its own data set (subentry and
    pointer; the runs of a split subentry share it)."""
    p = rec.get("pointer")
    return str(rec.get("norm_group") or (str(rec["EXFORAccessionNumber"]) + (f"#{p}" if p else "")))


class Palette:
    """Colour of each data set of one target: one colour per normalisation group (``colour_key``), so the same colour
    means a shared normalisation. Within each group of sectors (``PALETTE_GROUPS``: the sets that can share a figure)
    the normalisation groups are numbered in a fixed order (the lowest energy of their records, then the group name)
    and take the qualitative colours in that order: a group keeps its colour in every figure of the target, and no
    two groups of a figure share one. ``Palette.of(rec)``."""

    def __init__(self, records_by_sector: dict[str, list[dict]]):
        self.colour = {}
        self.keys = []
        for group in PALETTE_GROUPS + tuple((s,) for s in records_by_sector if not any(s in g for g in PALETTE_GROUPS)):
            first: dict = {}
            for sec in group:
                for r in records_by_sector.get(sec, []):
                    k = (group[0], colour_key(r))
                    first[k] = min(first.get(k, np.inf), energy_of(r) or 0.0)
            keys = sorted(first, key=lambda k: (first[k], k[1]))
            self.keys += keys
            self.colour.update(zip(keys, _colours(len(keys))))
        self._group = {s: g[0] for g in PALETTE_GROUPS for s in g}

    def of(self, rec: dict):
        return self.colour.get(self._key(rec), "k")

    def legend(self) -> list[tuple[str, str, str]]:
        """(sector group, normalisation group, colour) in the fixed order."""
        return [(g, k, self.colour[(g, k)]) for g, k in self.keys]

    def _key(self, rec: dict) -> tuple[str, str]:
        sec = rec.get("sector", "")
        return self._group.get(sec, sec), colour_key(rec)

    def crowded(self, records) -> bool:
        """Whether the records' sector groups hold more normalisation groups than there are qualitative colours (the
        colours then come from the turbo map and neighbours look alike)."""
        groups = {self._key(r)[0] for r in records}
        return any(sum(g == k[0] for k in self.keys) > len(_base_colours()) for g in groups)

    def for_figure(self, records) -> "Palette":
        """The palette of one figure: this one where the target's groups fit the qualitative colours (a group keeps
        its colour in every figure), else the figure's own groups, in the fixed order, take the qualitative colours
        (distinct within the figure; a group's colour may differ between figures)."""
        if not self.crowded(records):
            return self
        keys = sorted({self._key(r) for r in records}, key=lambda k: self.keys.index(k) if k in self.keys else 10**9)
        local = Palette({})
        local._group, local.keys = self._group, keys
        local.colour = dict(zip(keys, _colours(len(keys))))
        return local


def _colours(n: int) -> list:
    base = _base_colours()
    if n <= len(base):
        return base[:n]
    from matplotlib import colormaps

    cmap = colormaps["turbo"]
    cols = [cmap(0.05 + 0.9 * i / max(n - 1, 1)) for i in range(n)]
    half = (n + 1) // 2
    return [cols[(i // 2) + (half if i % 2 else 0)] for i in range(n)]
