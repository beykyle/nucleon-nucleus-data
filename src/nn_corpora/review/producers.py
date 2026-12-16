"""The built-in review-item producers (``items.producer``). Each reads the build, or one input named in
``Context.inputs``, and yields ``items.Item``; none writes anything.

==================  =====================================================================  ==========================
producer            what                                                                   input (``ctx.inputs``)
==================  =====================================================================  ==========================
windows             the rows of ``spec/windows.csv`` with a window band (an edge that is   the build
                    borderline), with the evidence anchor; per system the
                    final σ_tot use (``sigma_tot_use``)
kd03_distance       a used σ_tot / σ_R set far from KD03 (|mean| > 25 %) or offset as      the build; KD03 (cache or
                    a whole (median > 5 %, 75 % on one side): look; a review aid           jitr at the pinned rev)
odd_a               odd-A fractions of 5 % or more (``odd_a``): per system and sector,     the build
                    and per record in an isotope's file
norm_groups         an entry's angular subentries in separate groups by reference          the build, EXFOR BIB
duplicates          a data set whose (x, y, y_err) repeat another subentry's in the build   the build
flags               the EXFOR FLAG rows of ``spec/flags.csv`` and the records' FLAG notes  the build
flag_census         census categories (unclear, drop) the flag table does not settle       ``census`` (JSON)
preliminary         EXFOR STATUS (PRELM) and BIB mentions of preliminary data              the EXFOR database
notes               hand-written notes (YAML)                                              ``notes``
==================  =====================================================================  ==========================
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict

from .. import decisions as D
from . import common as R
from .items import Context, Item, producer

ANGULAR = ("elastic_diff_xs", "elastic_ay", "charge_exchange")


def _proj(rec) -> str:
    return "p" if str(rec.get("projectile", "")).startswith("p") else "n"


def _plain(stem: str, proj: str = "") -> str:
    return R.stem_plain(stem) + (f"({proj})" if proj else "")


def _systems_of(ctx: Context, sub: str) -> list[tuple[str, str]]:
    return [cs for cs in ctx.subentry_systems.get(sub[:8], []) if ctx.covers(*cs)]


# --------------------------------------------------------------------------------------------------------------------
# windows
# --------------------------------------------------------------------------------------------------------------------

@producer("windows")
def windows(ctx: Context):
    """A row of ``spec/windows.csv`` with a window band (an edge that is borderline): look. The rows themselves are
    the system's rules, shown in the dossier's window table."""
    from .. import windows as W
    from . import plots as P

    if not ctx.windows_csv.exists():
        return
    for (corpus, stem, proj), w in W.load(ctx.windows_csv).rows.items():
        if not ctx.covers(corpus, stem):
            continue
        band = [f"{n} band {W.fmt(b)} MeV" for n, b in (("W_ang", w.ang_check), ("W_int", w.int_check)) if b]
        if not band:
            continue
        yield Item(corpus, stem, "window", "look", f"{w.label}: {', '.join(band)}",
                   f"{P.window_title(w)}. The edge is borderline: the band's data stay in use, marked; the run "
                   "decides.", projectile=proj, evidence=w.evidence)
    yield from sigma_tot_use(ctx)


#: a system whose σ_tot use is below this share of its written points (or that has records without a point in use)
#: is a look
SIGMA_USE_LOOK = 0.5


def _below_write_from(ctx: Context, corpus: str, stem: str, write_from) -> list[str]:
    """The σ_tot data sets of a system left unwritten because every point is below ``write_from``."""
    if write_from is None:
        return []
    head = f"every point below {write_from:g} MeV (written from"
    return sorted({e["subentry"][:8] for e in ctx.excluded(corpus, stem)
                   if e["sector"] == "neutron_total" and e["reason"].startswith(head)})


def _ids(ids: list[str]) -> str:
    return ", ".join(ids[:6]) + (", …" if len(ids) > 6 else "")


def _records_phrase(n: int, what: str) -> str:
    return f"{n} record{'s' if n > 1 else ''} {what[0] if n > 1 else what[1]}"


def sigma_tot_use(ctx: Context):
    """Per system with σ_tot data and an n row: the final use of its σ_tot, from the build ("written from X, used from
    Y: N of M written points in use; K records have no point from Y and are excluded"; data sets that end below X are
    counted, not written). Look where under half of the written points are in use or records are left without a point
    in use, else info. Kind ``σ_tot use`` (a note of that kind without text marks it as a decision, ``items.mark``)."""
    import numpy as np

    from .. import windows as W

    if not ctx.windows_csv.exists():
        return
    table = W.load(ctx.windows_csv).rows
    systems, built = list(ctx.covered()), set(ctx.all_systems)
    if ctx.systems is None:
        systems += [(c, s) for (c, s, p) in table if p == "n" and (c, s) not in systems]
    for corpus, stem in systems:
        w = table.get((corpus, stem, "n"))
        if w is None:
            continue
        recs = ctx.records(corpus, stem).get("neutron_total", []) if (corpus, stem) in built else []
        unwritten = _below_write_from(ctx, corpus, stem, w.write_from)
        if not recs and not unwritten:
            continue
        use_from = w.use_from if w.use_from is not None else w.write_from
        written = used = 0
        empty = []
        for r in recs:
            x = np.asarray(r["data"]["x"], float)
            written += x.size
            if use_from is not None and x.size and x.max() < use_from:
                empty.append(str(r["EXFORAccessionNumber"])[:8])
            if R.status(r) not in ("use", "out-of-domain"):
                continue
            lo, hi = (r.get("selection") or {}).get("default_use_e_range_MeV") or (use_from, None)
            lo = (use_from or 0.0) if lo is None else lo
            used += int(((x >= lo) & (x <= (np.inf if hi is None else hi))).sum())
        empty = sorted(set(empty))
        head = (f"Written from {w.write_from:g} MeV" if w.write_from is not None else "Written in full")
        head += f", used from {use_from:g}" if use_from is not None else ""
        if w.drop_bands:
            head += f", not written inside {W.fmt(w.drop_bands)} MeV"
        if written:
            text = f"{head}: {used} of {written} written points in use"
            if recs and all(R.status(r) == "out-of-domain" for r in recs):
                text += " (as test data: the system is out of the calibration domain)"
            title = f"{w.label} σ_tot: {used} of {written} points in use" + (
                f", from {use_from:g} MeV" if use_from is not None else "")
        else:
            text = f"{head}: no σ_tot point is written"
            title = f"{w.label} σ_tot: no point written"
        if empty:
            text += (f"; {_records_phrase(len(empty), ('have', 'has'))} no point from {use_from:g} MeV and "
                     f"{'are' if len(empty) > 1 else 'is'} excluded ({_ids(empty)})")
        if unwritten:
            text += (f"; {_records_phrase(len(unwritten), ('end', 'ends'))} below {w.write_from:g} MeV and "
                     f"{'are' if len(unwritten) > 1 else 'is'} not written ({_ids(unwritten)})")
        look = bool(empty) or not written or used < SIGMA_USE_LOOK * written
        yield Item(corpus, stem, "σ_tot use", "look" if look else "info", title, text + ".", projectile="n",
                   evidence=w.evidence)


# --------------------------------------------------------------------------------------------------------------------
# distance from KD03 (a review aid; KD03 is never a curation input)
# --------------------------------------------------------------------------------------------------------------------

#: a used integral set is a look when its points in use, d = sigma / sigma_KD03 - 1, are (A) far on average:
#: |mean d| > KD03_FAR, or (B) offset as a whole: at least KD03_MIN_POINTS points, |median d| > KD03_OFFSET and at
#: least KD03_SAME_SIDE of them on one side of KD03
KD03_FAR = 0.25
KD03_OFFSET = 0.05
KD03_MIN_POINTS = 20
KD03_SAME_SIDE = 0.75
KD03_SECTORS = {"neutron_total": "n", "proton_reaction": "p"}


def kd03_distance_of(d) -> str | None:
    """Which rule a set's deviations ``d`` from KD03 meet: "far", "offset" or None."""
    import numpy as np

    d = np.asarray(d, float)
    if not d.size:
        return None
    if abs(d.mean()) > KD03_FAR:
        return "far"
    same = max((d > 0).mean(), (d < 0).mean())
    if d.size >= KD03_MIN_POINTS and abs(np.median(d)) > KD03_OFFSET and same >= KD03_SAME_SIDE:
        return "offset"
    return None


@producer("kd03_distance")
def kd03_distance(ctx: Context):
    """A used σ_tot or σ_R set whose points in use (outside W_int; window-band points count) are far from KD03 or
    offset from it as a whole (``kd03_distance_of``): look. A review aid, never a curation input. Only where KD03 is
    cached or computable and every isotope of the target is in KD03's fit range (A 24-209); angular data are not
    tested (KD03 misses their minima and back angles by more than any useful threshold)."""
    import numpy as np

    from .. import windows as W
    from . import kd03
    from . import plots as P

    table = W.load(ctx.windows_csv).rows if ctx.windows_csv.exists() else {}
    compute = kd03.available()
    for corpus, stem in ctx.covered():
        A, Z = R.stem_AZ(stem)
        try:
            if not all(kd03.in_fit_range(a) for a, _, _ in P._natural_weights(A, Z)):
                continue
        except Exception:  # noqa: BLE001
            continue
        recs_by = ctx.records(corpus, stem)
        for sector, proj in KD03_SECTORS.items():
            recs = [r for r in recs_by.get(sector, []) if R.status(r) == "use"]
            if not recs:
                continue
            kd = P.kd_integral(stem, "neutron" if proj == "n" else "proton", compute)
            if kd is None:
                continue
            E, s = (np.asarray(v, float) for v in kd)
            row = table.get((corpus, stem, proj))
            for r in recs:
                x, y, _ = R.arrays(r)
                m = (x >= E.min()) & (x <= E.max()) & np.isfinite(y)
                if row is not None:
                    m &= ~P.in_bands(x, row.int_) | P.in_bands(x, row.int_check)
                d = y[m] / np.interp(np.log(x[m]), np.log(E), s) - 1.0 if m.any() else np.array([])
                rule = kd03_distance_of(d)
                if rule is None:
                    continue
                n = int(m.sum())
                rng = f"{x[m].min():.3g} MeV" if n == 1 else f"{x[m].min():.3g}–{x[m].max():.3g} MeV"
                if rule == "far":
                    title = f"{R.set_label(r)}: {d.mean():+.0%} from KD03 on average"
                    why = f"mean of σ/σ_KD03 − 1 is {d.mean():+.0%} (look beyond ±{KD03_FAR:.0%})"
                else:
                    same = max((d > 0).mean(), (d < 0).mean())
                    title = f"{R.set_label(r)}: offset {np.median(d):+.0%} from KD03"
                    why = (f"median of σ/σ_KD03 − 1 is {np.median(d):+.0%} with {same:.0%} of the points on one side "
                           f"(look beyond ±{KD03_OFFSET:.0%} with {KD03_SAME_SIDE:.0%}, {KD03_MIN_POINTS}+ points)")
                yield Item(corpus, stem, "KD03 distance", "look", title,
                           f"Its {n} point{'s' if n > 1 else ''} in use ({rng}): {why}. A review aid: KD03 is not "
                           "a curation input.",
                           subentry=str(r["EXFORAccessionNumber"])[:8], record=R.set_key(r), projectile=proj)


# --------------------------------------------------------------------------------------------------------------------
# composition
# --------------------------------------------------------------------------------------------------------------------

@producer("odd_a")
def odd_a(ctx: Context):
    """Odd-A fractions of ``odd_a.LOOK_AT`` or more: per system and sector, and per record in an isotope's file (a
    smaller fraction is in the dossier's composition table and the row's chain summary)."""
    from . import odd_a as O

    corpora = sorted({c for c, _ in ctx.covered()})
    for r in O.rows(ctx.data, corpora):
        if not ctx.covers(r.corpus, r.stem) or r.total < O.LOOK_AT:
            continue
        yield Item(r.corpus, r.stem, "odd-A", "look", f"{r.sector}: odd-A fraction {r.total:.1%} ({O._fmt_odd(r)})",
                   f"After the {D.CALIBRATION_MIN_FRACTION:.0%} composition cut; records in use {r.in_use} of "
                   f"{r.records}, {r.points} points. {O.SENSITIVITY.get(r.sector, '')}.", projectile=r.projectile)
    for corpus, stem in ctx.covered():
        A, _ = R.stem_AZ(stem)
        if A == 0:
            continue                       # the natural element's file: the system item above covers it
        for sec, recs in ctx.records(corpus, stem).items():
            if sec.endswith("_direct"):
                continue
            for rec in recs:
                odd = O.odd_a_weights(rec)
                if not odd or sum(odd.values()) < O.LOOK_AT:
                    continue
                tot = sum(odd.values())
                sym = stem.split("_")[0]
                yield Item(corpus, stem, "odd-A", "look",
                           f"sample odd-A fraction {tot:.1%} ("
                           + ", ".join(f"{a}{sym} {f:.1%}" for a, f in sorted(odd.items(), key=lambda t: -t[1])) + ")",
                           f"{(rec.get('composition') or {}).get('kind', 'natural')} sample in the {R.stem_plain(stem)} "
                           f"file; after the {D.CALIBRATION_MIN_FRACTION:.0%} cut.",
                           subentry=str(rec["EXFORAccessionNumber"])[:8], record=R.set_key(rec), projectile=_proj(rec))


# --------------------------------------------------------------------------------------------------------------------
# normalisation groups
# --------------------------------------------------------------------------------------------------------------------

@producer("norm_groups")
def norm_groups(ctx: Context):
    """An EXFOR entry whose angular subentries in use (one observable kind) fall into more than one normalisation
    group because their references differ: look (the same experiment cited twice would share a normalisation;
    ``decisions.ANGULAR_NORM_GROUP`` overrides). A shared group is the rule applied: the dossier's table shows it."""
    from .. import norm_groups as NG

    for corpus, stem in ctx.covered():
        by: dict = defaultdict(lambda: defaultdict(set))            # (entry, kind) -> group -> subentries
        proj: dict = {}
        for sec in ANGULAR:
            for r in ctx.records(corpus, stem).get(sec, []):
                if R.status(r) != "use" or not r.get("norm_group"):
                    continue
                sub = str(r["EXFORAccessionNumber"])[:8]
                by[(sub[:5], NG.kind(sec))][r["norm_group"]].add(sub)
                proj.setdefault((sub[:5], NG.kind(sec)), _proj(r))
        for (entry, kind), groups in sorted(by.items()):
            if len(groups) < 2:
                continue
            subs = sorted(s for g in groups.values() for s in g)
            try:
                refs = {s: NG.reference(entry, s) for s in subs}
            except FileNotFoundError:
                continue
            if len(set(refs.values())) < 2:
                continue
            what = "cross sections" if kind == "xs" else "analysing powers"
            yield Item(corpus, stem, "normalisation group", "look",
                       f"entry {entry} ({what}): {len(subs)} subentries in {len(groups)} normalisation groups, "
                       "references differ",
                       " | ".join(f"{s}: {refs[s] or 'no REFERENCE'}" for s in subs)
                       + ". One group per reference (docs/METHODS.md); the same experiment cited twice would share one.",
                       projectile=proj[(entry, kind)], evidence="EXFOR BIB REFERENCE")


# --------------------------------------------------------------------------------------------------------------------
# duplicate data
# --------------------------------------------------------------------------------------------------------------------

#: a data set repeats another when every point's x, y and y_err agree to this many significant digits
DUPLICATE_DIGITS = 6
#: data sets with fewer points are not compared (one or two points can agree by chance)
DUPLICATE_MIN_POINTS = 3


def fingerprint(rec: dict):
    """The record's points (x, y, y_err rounded to ``DUPLICATE_DIGITS`` significant digits, sorted), with its
    observable; None below ``DUPLICATE_MIN_POINTS`` points."""
    x, y, e = R.arrays(rec)
    if x.size < DUPLICATE_MIN_POINTS:
        return None
    pts = sorted(zip(*(tuple(float(f"{v:.{DUPLICATE_DIGITS}g}") for v in a) for a in (x, y, e))))
    return R.observable(rec), tuple(pts)


@producer("duplicates")
def duplicates(ctx: Context):
    """A data set whose (x, y, y_err) points repeat those of a data set of another subentry anywhere in the build (the
    same measurement compiled twice, or copied into another subentry): look, on each of them. The ``*_direct``
    copies (the same sets with the TALYS step) are not compared."""
    seen: dict = defaultdict(list)
    for corpus, stem in ctx.all_systems:
        for sec, recs in ctx.records(corpus, stem).items():
            if sec.endswith("_direct"):
                continue
            for r in recs:
                fp = fingerprint(r)
                if fp is not None:
                    seen[fp].append((corpus, stem, sec, r))
    for group in seen.values():  # a data set is (sector, subentry): the same subentry in two sectors is two sets
        if len({str(r["EXFORAccessionNumber"])[:8] for *_, r in group}) < 2:
            continue
        for corpus, stem, sec, r in group:
            if not ctx.covers(corpus, stem):
                continue
            sub = str(r["EXFORAccessionNumber"])[:8]
            other = [o for o in group if str(o[3]["EXFORAccessionNumber"])[:8] != sub]
            names = "; ".join(f"{R.set_label(o)} ({c}/{s} {sc}{'' if R.energy_of(o) is None else f', {R.energy_of(o):g} MeV'})"
                              for c, s, sc, o in other)
            yield Item(corpus, stem, "duplicate data", "look",
                       f"{sec}: points repeat {', '.join(sorted({str(o[3]['EXFORAccessionNumber']) for o in other}))}",
                       f"Its {len(r['data']['x'])} {sec} points (x, y, y_err to {DUPLICATE_DIGITS} significant digits) are "
                       f"those of {names}. Status here ({sec}): {R.status(r)}; there: "
                       + ", ".join(sorted({R.status(o) for *_, o in other})) + ".",
                       subentry=sub, record=R.set_key(r), projectile=_proj(r), sector=sec)


# --------------------------------------------------------------------------------------------------------------------
# EXFOR FLAG
# --------------------------------------------------------------------------------------------------------------------

def flag_rows(path) -> dict[str, list[dict]]:
    """subentry -> its rows of ``spec/flags.csv``."""
    out: dict = defaultdict(list)
    if path.exists():
        with open(path) as f:
            for row in csv.DictReader(f):
                out[row["subentry"]].append(row)
    return out


@producer("flags")
def flags(ctx: Context):
    table = flag_rows(ctx.flags_csv)
    for corpus, stem in ctx.covered():
        notes: dict = {}
        proj: dict = {}
        for sec, recs in ctx.records(corpus, stem).items():
            if sec.endswith("_direct"):
                continue
            for r in recs:
                sub = str(r["EXFORAccessionNumber"])[:8]
                proj.setdefault(sub, _proj(r))
                if r.get("flag_notes"):
                    notes.setdefault(sub, {}).update({str(k): v for k, v in r["flag_notes"].items()})
        for sub in sorted(set(notes) | {s for s in table if s in proj}):
            rows = table.get(sub, [])
            kinds = Counter(r["kind"] for r in rows)
            if rows:
                title = "EXFOR FLAG: " + ", ".join(f"{n} {k}" for k, n in sorted(kinds.items()))
                text = "; ".join(f"flag {r['flag']}: {r['kind']} ({r['reason']})" for r in rows)
            else:
                title = "EXFOR FLAG notes (no row in spec/flags.csv: the points are kept as data)"
                text = "; ".join(f"flag {k}: {v}" for k, v in sorted(notes[sub].items()))
            yield Item(corpus, stem, "flag", "info", title, text, subentry=sub, projectile=proj.get(sub, ""),
                       evidence="spec/flags.csv" if rows else "")


@producer("flag_census")
def flag_census(ctx: Context):
    path = ctx.inputs.get("census")
    if path is None:
        return
    doc = json.loads(path.read_text())
    table = flag_rows(ctx.flags_csv)
    for sub, s in doc.get("subentries", {}).items():
        cat = s.get("category") or {}
        if not isinstance(cat, dict):
            continue                       # one category for the whole subentry (resonance parameters: out of scope)
        cats = {str(k): v for k, v in cat.items()}
        open_ = {k: v for k, v in cats.items() if v in ("unclear", "drop")}
        if not open_:
            continue
        settled = {r["flag"] for r in table.get(sub, [])}
        left = {k: v for k, v in open_.items() if k not in settled}
        if not left:
            continue
        for corpus, stem in _systems_of(ctx, sub):
            yield Item(corpus, stem, "flag", "look",
                       "FLAG census: " + ", ".join(f"flag {k} {v}" for k, v in sorted(left.items()))
                       + " (no row in spec/flags.csv)",
                       "; ".join(f"flag {k}: {(s.get('notes') or {}).get(k, '')}" for k in sorted(left)),
                       subentry=sub[:8], evidence=str(path))


# --------------------------------------------------------------------------------------------------------------------
# preliminary data
# --------------------------------------------------------------------------------------------------------------------

#: BIB keywords whose text can say that data are preliminary
PRELIM_KEYS = ("TITLE", "REFERENCE", "STATUS", "REL-REF", "HISTORY")
_PRELIM = re.compile(r"prelim", re.I)


def preliminary_mentions(subentry: str) -> list[str]:
    """The BIB lines (own subentry and the entry's 001) that mention preliminary data, as "KEYWORD: text"."""
    from .. import x4text

    subs = x4text.subentries(subentry[:5])
    out = []
    for sub in (f"{subentry[:5]}001", subentry[:8]):
        for key, lines in x4text.bib_lines(subs.get(sub, ())).items():
            if key in PRELIM_KEYS and _PRELIM.search(" ".join(lines)):
                out.append(f"{key}: " + " ".join(" ".join(lines).split()))
    return out


@producer("preliminary")
def preliminary(ctx: Context):
    from .. import x4text

    for corpus, stem in ctx.covered():
        recs = [r for v in ctx.records(corpus, stem).values() for r in v]
        subs = {str(r["EXFORAccessionNumber"])[:8] for r in recs}
        in_use = {str(r["EXFORAccessionNumber"])[:8] for r in recs if R.status(r) == "use"}
        subs |= {e["subentry"][:8] for e in ctx.excluded(corpus, stem) if len(e.get("subentry", "")) >= 8}
        for sub in sorted(subs):
            try:
                prelm = x4text.preliminary(sub)
                said = preliminary_mentions(sub)
            except FileNotFoundError:
                yield Item(corpus, stem, "preliminary", "look", "not checked for preliminary data",
                           "The entry is not in the EXFOR database the review reads.", subentry=sub)
                continue
            registered = sub in D.PRELIMINARY
            if prelm and not registered:
                use = sub in in_use
                yield Item(corpus, stem, "preliminary", "decide" if use else "info",
                           "EXFOR STATUS (PRELM), not in decisions.PRELIMINARY" + ("" if use else " (not in use)"),
                           "EXFOR codes the set as preliminary data. "
                           + ("Exclude it (final data not in EXFOR), or name the final data. " if use else "")
                           + " | ".join(said), subentry=sub)
            elif registered:
                yield Item(corpus, stem, "preliminary", "info", "preliminary data (decisions.PRELIMINARY)",
                           D.preliminary_reason(D.PRELIMINARY[sub]) + ". " + " | ".join(said), subentry=sub)
            elif said:
                yield Item(corpus, stem, "preliminary", "info", "the EXFOR BIB mentions preliminary data",
                           " | ".join(said), subentry=sub)


# --------------------------------------------------------------------------------------------------------------------
# hand-written notes
# --------------------------------------------------------------------------------------------------------------------

#: the fields of a note in the notes file (``notes``: a YAML list)
NOTE_FIELDS = ("system", "subentry", "subentries", "record", "projectile", "level", "kind", "title", "text",
               "evidence")
#: the longest note text (characters); a longer argument goes to ``evidence`` (a file, a section)
MAX_NOTE_TEXT = 300
MAX_NOTE_TITLE = 120


def read_notes(path) -> list[dict]:
    """The notes file: a YAML list of mappings. Each note targets a system (``system``: "elm/Pb_0"), a subentry
    (``subentry`` / ``subentries``: placed in every system whose files hold them) or a data set (``record``: a set key,
    "10277005 run 1"); it has a ``level`` and a ``title``, optional ``kind``, ``text`` (at most ``MAX_NOTE_TEXT``
    characters), ``evidence``, ``projectile``. Two notes with one target and one title are refused."""
    import yaml

    doc = yaml.safe_load(path.read_text()) or []
    if not isinstance(doc, list):
        raise ValueError(f"{path}: the notes file is a YAML list")
    seen = set()
    for i, n in enumerate(doc):
        where = f"{path} note {i}"
        if not isinstance(n, dict):
            raise ValueError(f"{where}: a note is a mapping")
        bad = set(n) - set(NOTE_FIELDS)
        if bad:
            raise ValueError(f"{where}: unknown fields {sorted(bad)}")
        if not n.get("title") or not n.get("level"):
            raise ValueError(f"{where}: title and level are required")
        if n["level"] not in ("decide", "look", "info"):
            raise ValueError(f"{where}: level {n['level']!r} is not decide, look or info")
        if not (n.get("system") or n.get("subentry") or n.get("subentries") or n.get("record")):
            raise ValueError(f"{where}: give its target: system, subentry, subentries or record")
        if len(" ".join(str(n.get("text", "")).split())) > MAX_NOTE_TEXT:
            raise ValueError(f"{where} ({n['title']}): text over {MAX_NOTE_TEXT} characters; put the argument in "
                             "evidence")
        if len(str(n["title"])) > MAX_NOTE_TITLE:
            raise ValueError(f"{where}: title over {MAX_NOTE_TITLE} characters")
        rec = str(n.get("record", ""))
        if rec and n.get("subentry") and not rec.startswith(str(n["subentry"])):
            raise ValueError(f"{where}: record {rec} is not a data set of subentry {n['subentry']}")
        target = (n.get("system"), str(n.get("subentry", "")), tuple(map(str, n.get("subentries") or ())), rec)
        if (target, n["title"]) in seen:
            raise ValueError(f"{where}: a second note with this target and title ({n['title']})")
        seen.add((target, n["title"]))
    return doc


@producer("notes")
def notes(ctx: Context):
    path = ctx.inputs.get("notes")
    if path is None:
        return
    for i, n in enumerate(read_notes(path)):
        rec = str(n.get("record", ""))
        subs = [str(s) for s in (n.get("subentries") or ([n["subentry"]] if n.get("subentry") else
                                                         [rec[:8]] if rec else [""]))]
        for sub in subs:
            if n.get("system"):
                places = [tuple(n["system"].split("/"))]
            else:
                places = ctx.subentry_systems.get(sub[:8], [])
            if not places:
                ctx.warnings.append(f"{path.name} note {i} ({n['title']}): subentry {sub} is in no system of the "
                                    "build; not placed")
            for corpus, stem in places:
                yield Item(corpus, stem, n.get("kind", "note"), n["level"], n["title"],
                           " ".join(str(n.get("text", "")).split()), subentry=sub[:8], record=rec,
                           projectile=str(n.get("projectile", "")), evidence=str(n.get("evidence", "")))


def record_texts(rec: dict) -> list[str]:
    """What a record states in words: its chain's reasons, notes, curation reasons and FLAG notes."""
    from .. import chain as C

    out = [s.reason for s in C.chain_of(rec) if getattr(s, "reason", "")]
    out += list(rec.get("notes") or []) + list((rec.get("curation") or {}).get("reasons") or [])
    out += [str(v) for v in (rec.get("flag_notes") or {}).values()]
    return [str(t) for t in out if t]


def note_repeats(ctx: Context, items: list[Item]) -> list[str]:
    """The notes (items of the ``notes`` producer) whose title and text mostly restate a fact their records or
    another producer's items already state (``items.repeats``): one line each."""
    from .items import repeats

    notes_ = [it for it in items if it.source == "notes"]
    if not notes_:
        return []
    others = [it for it in items if it.source != "notes"]
    flags_ = flag_rows(ctx.flags_csv)
    out = []
    for it in notes_:
        said = f"{it.title} {it.text}"
        facts = [f"{o.title} {o.text}" for o in others
                 if (o.corpus, o.system) == (it.corpus, it.system) and (not it.subentry or o.subentry in ("", it.subentry))]
        if it.subentry:
            for recs in ctx.records(it.corpus, it.system).values():
                for r in recs:
                    if str(r["EXFORAccessionNumber"])[:8] == it.subentry:
                        facts += record_texts(r)
            facts += [r["reason"] for r in flags_.get(it.subentry, [])]
        hit = next((f for f in facts if repeats(said, f)), None)
        if hit is not None:
            out.append(f"{it.corpus}/{it.system} {it.subentry or 'system'}: {it.title!r} repeats {hit[:120]!r}")
    return out
