"""Cross-check corpus records against their EXFOR entries -> papers/exfor_crosscheck_generated.md (hand summary: papers/notes_from_exfor.md).

    uv run python scripts/exfor_crosscheck.py [--entries O0178 O0328 ...] [--data-rev REV]

The entries default to those in papers/INDEX.md. The corpus records are those at git revision ``--data-rev``
(default ``DATA_REV``, the records as curated before the author-uncertainty corrections, which the report and its
summary describe); ``--data-rev ""`` uses data/ as it is.

For each entry, from the local X4 database (the same entries the IAEA EXFOR website shows; the website itself sits
behind a browser challenge and cannot be scripted):
- the bibliography: TITLE, AUTHOR, every REFERENCE code, each mapped to a DOI through Crossref (accepted only when
  volume and first page match), compared with the DOI in papers/INDEX.md;
- STATUS (TABLE vs CURVE = digitised), HISTORY (relabelled columns, re-digitisation dates), ERR-ANALYS of subentry 001
  and of each used subentry, and COMMON systematic errors;
- for every corpus record of the entry, the EXFOR column(s) its per-point uncertainty reproduces (single columns,
  or quadrature pairs, matched within 2 % relative at ≥ 90 % of the points), its normalisation error against the
  systematic errors EXFOR states, and the points left with reader/digitisation error only.
Flags are listed at the top of each section; a summary table at the top of the file.
"""

from __future__ import annotations

import argparse
import itertools
import json
import os
import re
import subprocess
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

from nn_corpora import author_errors, serialize
from nn_corpora.x4text import bib_fields, subentries

ROOT = Path(__file__).resolve().parent.parent
#: the corpus records before the author-uncertainty corrections (scripts/apply_author_errors.py BASELINE)
DATA_REV = "8d2e300"
JOURNAL = {"PR/C": "Physical Review C", "PR/D": "Physical Review D", "PR": "Physical Review", "NP/A": "Nuclear Physics A", "NP": "Nuclear Physics",
           "PL/B": "Physics Letters B", "PL": "Physics Letters", "JPJ": "Journal of the Physical Society of Japan", "JPJ/S": "Journal of the Physical Society of Japan",
           "JP/G": "Journal of Physics G", "JPG": "Journal of Physics G", "IZV": "Izvestiya Akademii Nauk SSSR Seriya Fizicheskaya"}


# -- X4 text ------------------------------------------------------------------------------------------------------


def common_block(lines: list[str]) -> dict[str, str]:
    for i, line in enumerate(lines):
        if line.startswith("COMMON"):
            labels = [lines[i + 1][j:j + 11].strip() for j in range(0, 66, 11)]
            units = [lines[i + 2][j:j + 11].strip() for j in range(0, 66, 11)]
            vals = [lines[i + 3][j:j + 11].strip() for j in range(0, 66, 11)]
            return {l: f"{v} {u}" for l, v, u in zip(labels, vals, units) if l}
    return {}


# -- DOIs ---------------------------------------------------------------------------------------------------------


def reference_codes(text: str) -> list[tuple]:
    """(type, journal, volume, page, year) from REFERENCE text like '(J,PR/C,12,378,75)'."""
    out = []
    for m in re.finditer(r"\(([A-Z]),([A-Z/]+),(\d+)(?:,\(\d+\))?,(\d+),(\d{2,4})\)", text or ""):
        y = int(m.group(5))
        year = y if y > 1900 else (1900 + y if y > 30 else 2000 + y)
        out.append((m.group(1), m.group(2), m.group(3), m.group(4), year))
    return out


_DOI_CACHE: dict = {}
APS = {"PR": "PhysRev", "PR/C": "PhysRevC", "PR/D": "PhysRevD", "PRL": "PhysRevLett"}


def _get(url):
    # Crossref asks for a contact address ("polite pool"); taken from the environment, never stored in the repo
    mailto = os.environ.get("CROSSREF_MAILTO")
    agent = "nn-corpora-crosscheck" + (f" (mailto:{mailto})" if mailto else "")
    req = urllib.request.Request(url, headers={"User-Agent": agent})
    for attempt in range(4):  # Crossref drops or throttles requests now and then
        try:
            return json.load(urllib.request.urlopen(req, timeout=30))["message"]
        except urllib.error.HTTPError as e:
            if e.code == 404 or attempt == 3:
                raise
        except (urllib.error.URLError, TimeoutError):
            if attempt == 3:
                raise
        time.sleep(2 ** attempt)


def _journal_ok(journal: str, container: str) -> bool:
    """The Crossref container title must be the journal of the EXFOR code (letter section included)."""
    want, got = JOURNAL.get(journal, journal).lower(), (container or "").lower()
    if journal in ("PR", "NP", "PL"):  # unsectioned old series: exact title (not 'Physical Review C', etc.)
        return got in (want, want + "s") or got.startswith(want + " (")
    return got.startswith(want)


def crossref_doi(journal: str, vol: str, page: str, year: int) -> str | None:
    """DOI for a journal REFERENCE code: APS DOIs are constructed and checked; others searched. Accepted only when
    the journal title, the volume and the first page match."""
    key = (journal, vol, page)
    if key in _DOI_CACHE:
        return _DOI_CACHE[key]
    doi = None
    try:
        if journal in APS:
            m = _get(f"https://api.crossref.org/works/10.1103/{APS[journal]}.{vol}.{page}")
            if str(m.get("volume")) == vol and str(m.get("page", "")).split("-")[0] == page:
                doi = m["DOI"].lower()
        if doi is None:
            q = urllib.parse.quote(f"{vol} {page} {year}")
            cq = urllib.parse.quote(JOURNAL.get(journal, journal))
            items = _get(f"https://api.crossref.org/works?rows=20&select=DOI,volume,page,container-title"
                         f"&query.bibliographic={q}&query.container-title={cq}")["items"]
            q2 = urllib.parse.quote(f"{JOURNAL.get(journal, journal)} {vol} {page} {year}")
            items += _get(f"https://api.crossref.org/works?rows=20&select=DOI,volume,page,container-title"
                          f"&query.bibliographic={q2}")["items"]
            for it in items:
                if (str(it.get("volume", "")) == vol and str(it.get("page", "")).split("-")[0] == page
                        and _journal_ok(journal, (it.get("container-title") or [""])[0])):
                    doi = it["DOI"].lower()
                    break
    except Exception:  # noqa: BLE001
        doi = None
    time.sleep(0.25)
    _DOI_CACHE[key] = doi
    return doi


# -- corpus records vs EXFOR columns -------------------------------------------------------------------------------


@lru_cache(maxsize=None)
def _corpus_index(data_dir: Path) -> dict[str, list[tuple[str, str, dict]]]:
    """EXFOR entry -> (corpus, sector/file, record) for every record under ``data_dir`` (read once)."""
    out = defaultdict(list)
    for f in sorted(data_dir.glob("*/*/*.json")):
        if f.name == "manifest.json" or f.parts[-3] == "test":
            continue
        try:
            recs = json.loads(f.read_text())
        except Exception:  # noqa: BLE001
            continue
        for r in recs if isinstance(recs, list) else []:
            if isinstance(r, dict) and r.get("EXFORAccessionNumber"):
                out[str(r["EXFORAccessionNumber"])[:5]].append((f.parts[-3], f"{f.parts[-2]}/{f.name}", r))
    return out


def corpus_records(entry: str, data_dir: Path = ROOT / "data") -> list[tuple[str, str, dict]]:
    return _corpus_index(data_dir).get(entry, [])


def data_at(rev: str, dest: Path) -> Path:
    """Extract data/ as it was at git revision ``rev`` into ``dest``; returns ``dest / "data"``."""
    archive = subprocess.run(["git", "archive", rev, "data"], cwd=ROOT, capture_output=True, check=True).stdout
    subprocess.run(["tar", "-x", "-C", str(dest)], input=archive, check=True)
    return dest / "data"


def infer_columns(rec: dict, sub: str) -> dict:
    """Which EXFOR error column(s) reproduce the corpus per-point uncertainty (within 2 %).

    The data set, the angle matching, the units and the reader/author split are those of
    ``nn_corpora.author_errors``, so this report and ``scripts/audit_reader_errors.py`` agree.
    """
    is_ay = rec.get("type") == "APower"
    x = np.asarray(rec["data"]["x"], dtype=float)
    found = author_errors.best_data_set(sub, rec.get("energy"), x, is_ay)
    if found is None:
        return dict(note="EXFOR subentry not readable, or not an angular distribution")
    ds, p = found
    labels = list(ds.labels)
    errs = [lab for lab in labels if "ERR" in lab and not lab.startswith(("ANG", "EN", "E-"))]
    idx = author_errors.match(x, p.angles)
    hit = idx >= 0
    if not hit.any():
        return dict(note="corpus points not matched to EXFOR angles")
    idx = idx[hit]
    y = np.asarray(rec["data"]["y"], dtype=float)[hit]
    ye = np.asarray(rec["data"]["y_err"], dtype=float)[hit]
    rows = author_errors.rows_at(ds, rec.get("energy"))
    # each column as an absolute error in the record's units (per-cent converted; b/sr vs mb/sr, ratio to Rutherford):
    # scaled by the point's own ratio of values, so a value the curation rescaled is compared with its error rescaled
    with np.errstate(divide="ignore", invalid="ignore"):
        own = np.abs(y / p.data[idx])
    factor = np.where(np.isfinite(own) & (own > 0) & (not is_ay), own, author_errors.unit_factor(p, idx, y, is_ay, rec, x[hit])[0])
    cols = {lab: author_errors._absolute(ds, lab, rows, p.data)[idx] * factor for lab in errs}
    tol = np.maximum(0.02 * ye, 2e-4 if is_ay else 0.0)
    best = ((), 0)
    for k in (1, 2):
        for combo in itertools.combinations(errs, k):
            ok = int(np.sum(np.abs(np.sqrt(sum(cols[lab] ** 2 for lab in combo)) - ye) <= tol))
            if ok > best[1]:
                best = (combo, ok)
    reader, author, _ = author_errors.classify(sub, ds)
    audit = author_errors.audit_record(rec)
    ro = audit["reader_only_angles"] if audit and "error" not in audit else []
    return dict(columns=best[0], frac=best[1] / len(idx), n=len(idx), errs=errs, reader=reader,
                author=author, reader_only=ro, status_cols=dict(zip(labels, ds.units)))


# -- report -------------------------------------------------------------------------------------------------------


def entry_section(entry: str, index_doi: str | None, data_dir: Path = ROOT / "data"):
    subs = subentries(entry)
    b001 = bib_fields(subs.get(f"{entry}001", []))
    refs = reference_codes(b001.get("REFERENCE", ""))
    dois = []
    for t, j, v, p, y in refs:
        dois.append(((t, j, v, p, y), crossref_doi(j, v, p, y) if t == "J" else None))
    flags = []
    jdois = [d for (r, d) in dois if d]
    if index_doi and jdois and index_doi.lower() not in jdois:
        flags.append(f"DOI mismatch: INDEX {index_doi} vs EXFOR REFERENCE {jdois}")
    if not jdois and index_doi:
        flags.append("EXFOR REFERENCE gave no Crossref DOI (INDEX DOI kept)")
    L = [f"## {entry}: {b001.get('AUTHOR', '')}", "",
         f"- **Title:** {b001.get('TITLE', '')}",
         f"- **REFERENCE:** {b001.get('REFERENCE', '')}"]
    for (t, j, v, p, y), d in dois:
        L.append(f"  - ({t},{j},{v},{p},{y}) → " + (f"[{d}](https://doi.org/{d})" if d else "no DOI found"))
    L.append(f"- **INDEX DOI:** {index_doi or '—'}")
    if b001.get("ERR-ANALYS"):
        L.append(f"- **ERR-ANALYS (001):** {b001['ERR-ANALYS']}")
    c001 = common_block(subs.get(f"{entry}001", []))
    if c001:
        L.append(f"- **COMMON (001):** {c001}")
    if b001.get("HISTORY"):
        L.append(f"- **HISTORY (001):** {b001['HISTORY']}")
    recs = corpus_records(entry, data_dir)
    by_sub = defaultdict(list)
    for corpus, path, r in recs:
        by_sub[str(r["EXFORAccessionNumber"])[:8]].append((corpus, path, r))
    for sub, items in sorted(by_sub.items()):
        bs = bib_fields(subs.get(sub, []))
        cs = common_block(subs.get(sub, []))
        st = bs.get("STATUS", b001.get("STATUS", ""))
        L += ["", f"### {sub}: {bs.get('REACTION', '')[:90]}",
              f"- STATUS: {st or '—'}" + ("  ← digitised from a figure" if "CURVE" in st else ""),
              f"- ERR-ANALYS: {bs.get('ERR-ANALYS', '—')}", f"- COMMON: {cs or '—'}"]
        if bs.get("HISTORY"):
            L.append(f"- HISTORY: {bs['HISTORY']}")
            if re.search(r"->|re-?digiti", bs["HISTORY"], re.I):
                flags.append(f"{sub}: EXFOR relabelled columns / re-digitised ({bs['HISTORY'][:120]})")
        for corpus, path, r in items:
            inf = infer_columns(r, sub)
            norm = r["data"].get("systematic_normalization_error")
            line = f"- **{corpus}** `{path}` E = {r.get('energy')} MeV, norm err {norm}: "
            if "columns" in inf:
                line += (f"per-point error = {' ⊕ '.join(inf['columns']) or '?'} "
                         f"({100 * inf['frac']:.0f} % of {inf['n']} points); reader columns {inf['reader'] or '—'}; "
                         f"reader-only points: {len(inf['reader_only'])}")
                if inf["frac"] < 0.9:
                    flags.append(f"{sub} {corpus}: corpus errors not reproduced by any EXFOR column combination "
                                 f"({100 * inf['frac']:.0f} % match)")
                if inf["reader_only"]:
                    flags.append(f"{sub} {corpus}: {len(inf['reader_only'])} reader-only points")
                if inf["columns"] and all(c in inf["reader"] for c in inf["columns"]):
                    flags.append(f"{sub} {corpus}: per-point error is reader/digitisation only")
            else:
                line += inf.get("note", "")
            L.append(line)
    stated_sys = " ".join(f"{k}={v}" for k, v in c001.items() if re.match(r"ERR-\d", k))
    return L, flags, dict(entry=entry, refs=len(refs), dois=jdois, flags=len(flags), sys=stated_sys)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--entries", nargs="*")
    ap.add_argument("--out", type=Path, default=ROOT / "papers" / "exfor_crosscheck_generated.md")
    ap.add_argument("--data-rev", default=DATA_REV,
                    help='git revision of the corpus records (default %(default)s); "" for data/ as it is')
    a = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        data_dir = data_at(a.data_rev, Path(tmp)) if a.data_rev else ROOT / "data"
        report(a, data_dir)


def report(a, data_dir: Path):
    index = (ROOT / "papers" / "INDEX.md").read_text()
    idx = {}
    for line in index.splitlines():
        m = re.match(r"\| \d+ \| ([A-Z0-9]{5}) \|.*?\| (?:\[([^\]]+)\]|—)", line)
        if m:
            idx[m.group(1)] = m.group(2)
    entries = a.entries or list(idx)
    body, summary = [], []
    for e in entries:
        L, flags, s = entry_section(e, idx.get(e), data_dir)
        body += L[:1] + [""] + (["> **Flags:** " + "; ".join(flags)] if flags else ["> No flags."]) + [""] + L[1:] + [""]
        summary.append((s, flags))
        print(e, len(flags), "flags", flush=True)
    head = ["# Notes from EXFOR: cross-check of the corpus records against their EXFOR entries", "",
            "Generated by `scripts/exfor_crosscheck.py` from "
            + (f"the corpus records **as curated before the author-uncertainty corrections** (git revision {a.data_rev}; "
               "see `docs/AUTHOR_UNCERTAINTIES.md`)" if a.data_rev == DATA_REV else
               f"the corpus records at git revision {a.data_rev}" if a.data_rev else "the corpus records in `data/`")
            + f", compared with their entries in the local X4 database (release {serialize.exfor_database_tag()}; the same "
            "entries the IAEA EXFOR website shows, which cannot be scripted)."
            + (" The flags describe those uncorrected records." if a.data_rev == DATA_REV else "")
            + " DOIs come from each entry's REFERENCE codes through Crossref (volume and first page must match). "
            "Summary: `papers/notes_from_exfor.md`.", "",
            "| entry | REFERENCE codes | DOI(s) from EXFOR | INDEX DOI agrees | flags |", "|---|---|---|---|---|"]
    for s, flags in summary:
        agree = "yes" if (idx.get(s["entry"]) or "").lower() in s["dois"] else ("— (no DOI)" if not s["dois"] else "**no**")
        head.append(f"| {s['entry']} | {s['refs']} | {', '.join(s['dois']) or '—'} | {agree} | {len(flags)} |")
    a.out.write_text("\n".join(head + ["", "---", ""] + body))
    print("wrote", a.out)


if __name__ == "__main__":
    main()
