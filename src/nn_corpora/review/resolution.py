"""Energy and angle uncertainties and resolutions the authors report (a review aid for B2's resolution and shift
nuisances): the EXFOR columns (COMMON and DATA of the subentry and of the entry's 001) and the BIB text that
mentions them, read with ``nn_corpora.x4text``.

Columns: energy EN-RSL, EN-RSL-FW, EN-RSL-HW, EN-RES, EN-ERR (and their E-/-DIG variants); angle ANG-ERR, ANG-ERR-D,
ANG-RSL (and -CM / -FW / -HW variants). Kind: "resolution" (RSL, RES) or "uncertainty" (ERR); width: "FW", "HW" or
"not stated" (plain EN-RSL: the curation halves it, ``integral_curate._energy_columns``).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from .. import x4text

_LABEL = re.compile(r"^(EN|E|ANG)-(RSL|RES|ERR)(-[A-Z0-9-]+)?$")
TEXT_KEYS = ("ERR-ANALYS", "INC-SOURCE", "METHOD", "FACILITY", "DETECTOR", "INC-SPECT", "ANALYSIS", "COMMENT",
             "CORRECTION", "SAMPLE")
_TEXT = re.compile(r"(energy|angular|angle)[^.;]{0,40}(resolution|spread|uncertaint|accuracy|error|width)|"
                   r"(resolution|spread|uncertaint|accuracy)[^.;]{0,25}(energy|angle|angular)|EN-RSL|EN-ERR|ANG-ERR|"
                   r"ANG-RSL|time resolution|timing", re.I)


def _float(s: str) -> float | None:
    s = s.strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        m = re.match(r"^([+-]?[\d.]+)([+-]\d+)$", s)            # EXFOR's implied exponent: 1.23+4
        return float(f"{m.group(1)}e{m.group(2)}") if m else None


def _fields(line: str, n: int) -> list[str]:
    return [line[11 * i:11 * (i + 1)] for i in range(n)]


def _section(lines, i):
    """(labels, units, rows) of the COMMON or DATA section whose header is lines[i]; rows of floats / None."""
    ncol, nrow = int(lines[i][11:22]), int(lines[i][22:33]) if lines[i].startswith("DATA") else 1
    per = -(-ncol // 6)
    lab = sum((_fields(lines[i + 1 + k], 6) for k in range(per)), [])[:ncol]
    uni = sum((_fields(lines[i + 1 + per + k], 6) for k in range(per)), [])[:ncol]
    rows = []
    j = i + 1 + 2 * per
    for _ in range(nrow):
        vals = sum((_fields(lines[j + k], 6) for k in range(per)), [])[:ncol]
        rows.append([_float(v) for v in vals])
        j += per
    return [s[:10].strip() for s in lab], [s.strip() for s in uni], rows


def sections(lines):
    """[(kind "COMMON"/"DATA", labels, units, rows)] of one subentry's lines."""
    out = []
    for i, line in enumerate(lines):
        head = line[:11].strip() in ("COMMON", "DATA")
        if head and line[11:22].strip().isdigit() and line[22:33].strip().isdigit():
            out.append((line[:6].strip(), *_section(lines, i)))
    return out


@dataclass
class Item:
    quantity: str           #: "energy" or "angle"
    kind: str               #: "resolution" or "uncertainty"
    width: str              #: "FW", "HW" or "not stated"
    label: str
    source: str             #: "COMMON column", "DATA column", "001 COMMON column"
    frame: str              #: "lab", "cm" or "not stated"
    abs_lo: float = np.nan  #: MeV or degrees
    abs_med: float = np.nan
    abs_hi: float = np.nan
    rel_med: float = np.nan  #: energy: ΔE / E (median over the rows in range)
    E: np.ndarray = field(default_factory=lambda: np.array([]))     #: the rows' energies (MeV)
    rel: np.ndarray = field(default_factory=lambda: np.array([]))   #: ΔE / E per row


def _describe(label: str):
    m = _LABEL.match(label)
    q = "energy" if m.group(1) in ("EN", "E") else "angle"
    kind = "uncertainty" if m.group(2) == "ERR" else "resolution"
    suf = m.group(3) or ""
    width = "FW" if "FW" in suf else ("HW" if "HW" in suf else "not stated")
    frame = "cm" if "CM" in suf else ("lab" if q == "energy" else "not stated")
    return q, kind, width, frame


def columns(subentry: str, x_range=None) -> list[Item]:
    """The energy and angle uncertainty / resolution columns of a subentry (its own COMMON and DATA, and the entry's
    001 COMMON); per-row values limited to incident energies in ``x_range`` (MeV) when the energy is known."""
    subs = x4text.subentries(subentry[:5])
    out = []
    for sub, where in ((f"{subentry[:5]}001", "001 "), (subentry[:8], "")):
        for sec, labels, units, rows in sections(subs.get(sub, ())):
            en = next((i for i, l in enumerate(labels) if l in ("EN", "E")), None)
            for i, lab in enumerate(labels):
                if not _LABEL.match(lab):
                    continue
                q, kind, width, frame = _describe(lab)
                u = units[i].upper()
                v = np.array([np.nan if r[i] is None else r[i] for r in rows], float)
                E = np.array([np.nan if (en is None or r[en] is None) else r[en] * x4text.TO_MEV.get(units[en].upper(),
                              np.nan) for r in rows], float)
                if q == "energy":
                    if u == "PER-CENT":
                        rel, a = v / 100.0, v / 100.0 * E
                    else:
                        a = v * x4text.TO_MEV.get(u, np.nan)
                        rel = a / E
                else:
                    a = v if u.startswith("ADEG") or u == "DEG" else np.full(v.shape, np.nan)
                    rel = np.full(v.shape, np.nan)
                if x_range is not None and np.isfinite(E).any():
                    m = (E >= x_range[0]) & (E <= x_range[1])
                    a, rel, E = a[m], rel[m], E[m]
                ok = np.isfinite(a)
                if not ok.any() and not np.isfinite(rel).any():
                    continue
                out.append(Item(q, kind, width, lab, f"{where}{sec} column", frame,
                                *(float(np.nanpercentile(a, p)) if ok.any() else np.nan for p in (0, 50, 100)),
                                float(np.nanmedian(rel)) if np.isfinite(rel).any() else np.nan, E, rel))
    return out


def text_mentions(subentry: str) -> list[str]:
    """BIB sentences (the subentry's and the entry's 001) that mention energy or angle resolution / uncertainty, as
    "KEYWORD: text"."""
    subs = x4text.subentries(subentry[:5])
    out = []
    for sub in (f"{subentry[:5]}001", subentry[:8]):
        for key, text in x4text.bib_fields(subs.get(sub, ())).items():
            if key not in TEXT_KEYS:
                continue
            for sent in re.split(r"(?<=\.)\s+", text):
                if _TEXT.search(sent):
                    out.append(f"{key}: {sent.strip()[:240]}")
    return list(dict.fromkeys(out))


def of_set(sd) -> tuple[list[Item], list[str]]:
    """(columns, text mentions) of a ``consistency.SetData`` (its used energy range; all rows if none is used)."""
    sub = str(sd.rec.get("EXFORAccessionNumber", sd.key))[:8]
    x = sd.x[sd.used] if sd.used.any() else sd.x
    try:
        return columns(sub, (x.min() * 0.999, x.max() * 1.001)), text_mentions(sub)
    except FileNotFoundError:
        return [], ["EXFOR entry not in the database"]
    except (ValueError, IndexError) as exc:              # a table this reader does not follow: said, not hidden
        return [], [f"EXFOR tables not read ({type(exc).__name__}: {exc})"]
