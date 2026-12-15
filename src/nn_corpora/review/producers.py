"""The built-in review-item producers (``items.producer``). Each reads the build, or one input named in
``Context.inputs``, and yields ``items.Item``; none writes anything.

==================  =====================================================================  ==========================
producer            what                                                                   input (``ctx.inputs``)
==================  =====================================================================  ==========================
windows             each system's rows of ``spec/windows.csv`` (look where a window band   the build; figures from
                    makes an edge borderline), with the evidence anchor and figure         ``window_figures`` (a dir)
window_impact       per system, what the window table changes in σ_tot / σ_R use against   ``window_impact`` (JSON)
                    the previous corpus (a log)
odd_a               the odd-A fraction of natural and composite samples (``odd_a``):       the build
                    per system and sector, and per record in an isotope's file
norm_groups         angular subentries sharing a normalisation group                       the build
flags               the EXFOR FLAG rows of ``spec/flags.csv`` and the records' FLAG notes  the build
flag_census         census categories (unclear, drop) the flag table does not settle       ``census`` (JSON)
preliminary         EXFOR STATUS (PRELM) and BIB mentions of preliminary data              the EXFOR database
gate                the change gate's categories per data set (a log, never data)          ``gate`` (JSON,
                                                                                           ``changes.to_json``)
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

def window_figure(ctx: Context, corpus: str, stem: str, proj: str):
    d = ctx.inputs.get("window_figures")
    if d is None:
        return None
    f = d / f"{corpus}_{stem}_{proj}.png"
    return f if f.exists() else None


@producer("windows")
def windows(ctx: Context):
    from .. import windows as W
    from . import plots as P

    if not ctx.windows_csv.exists():
        return
    for (corpus, stem, proj), w in W.load(ctx.windows_csv).rows.items():
        if not ctx.covers(corpus, stem):
            continue
        band = [f"{n} band {W.fmt(b)} MeV" for n, b in (("W_ang", w.ang_check), ("W_int", w.int_check)) if b]
        use = (f"; σ written from {w.write_from:g} MeV, used from {w.use_from:g} MeV" if w.use_from is not None
               else "")
        fig = window_figure(ctx, corpus, stem, proj)
        yield Item(corpus, stem, "window", "look" if band else "info", f"{w.label} window row: {P.window_title(w)}",
                   f"{w.reason} (source: {w.source}{use})."
                   + (f" The edge is borderline: {', '.join(band)} (status use, marked; the run decides)." if band
                      else ""),
                   projectile=proj, evidence="; ".join(filter(None, (w.evidence, str(fig) if fig else ""))))


@producer("window_impact")
def window_impact(ctx: Context):
    path = ctx.inputs.get("window_impact")
    if path is None:
        return
    for o in json.loads(path.read_text()):
        corpus, stem, proj = o["key"].split("/")
        if not ctx.covers(corpus, stem):
            continue
        changed = (o["old_used"] != o["new_used"] or o["old_written"] != o["new_written"] or o["new_band"]
                   or o["newly_excluded"] or o["old_from"] != o["new_from"])
        if not changed:
            continue
        what = "σ_tot" if proj == "n" else "σ_R"
        fmt = lambda v: "–" if v is None else f"{v:g}"  # noqa: E731
        text = (f"Previous corpus: written {o['old_written']} / used {o['old_used']} points, used from "
                f"{fmt(o['old_from'])} MeV. With the window table: written {o['new_written']}"
                f"{'+' if o.get('lower_cut') else ''} / used {o['new_used']}, written from {fmt(o['write_from'])}, "
                f"used from {fmt(o['new_from'])} MeV")
        if o.get("drops"):
            text += "; not written: " + ", ".join(f"{lo:g}–{hi:g} MeV" for lo, hi in o["drops"])
        if o["new_band"]:
            text += f"; {o['new_band']} points in the band " + ", ".join(f"{lo:g}–{hi:g}" for lo, hi in o["band"])
        if o["newly_excluded"]:
            text += "; records excluded (no point from the use start): " + ", ".join(o["newly_excluded"])
        yield Item(corpus, stem, "window impact (log)", "info",
                   f"{_plain(stem, proj)} {what} use against the previous corpus: used {o['old_used']} → "
                   f"{o['new_used']} points", text + ".", projectile=proj, evidence=str(path))
        for sub in o["newly_excluded"]:
            yield Item(corpus, stem, "window impact (log)", "info", "excluded by the window table (it was in use)",
                       f"No point at or above the use start {fmt(o['use_from'])} MeV.", subentry=sub[:8],
                       projectile=proj, evidence=str(path))


# --------------------------------------------------------------------------------------------------------------------
# composition
# --------------------------------------------------------------------------------------------------------------------

@producer("odd_a")
def odd_a(ctx: Context):
    from . import odd_a as O

    corpora = sorted({c for c, _ in ctx.covered()})
    for r in O.rows(ctx.data, corpora):
        if not ctx.covers(r.corpus, r.stem):
            continue
        yield Item(r.corpus, r.stem, "odd-A", "look" if r.total >= O.LOOK_AT else "info",
                   f"{r.sector}: odd-A fraction {r.total:.1%} ({O._fmt_odd(r)})",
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
                if not odd:
                    continue
                tot = sum(odd.values())
                comp = rec.get("composition") or {}
                sym = stem.split("_")[0]
                yield Item(corpus, stem, "odd-A", "look" if tot >= O.LOOK_AT else "info",
                           f"sample odd-A fraction {tot:.1%} ("
                           + ", ".join(f"{a}{sym} {f:.1%}" for a, f in sorted(odd.items(), key=lambda t: -t[1])) + ")",
                           f"{comp.get('kind', 'natural')} sample" + (f": {comp['note']}" if comp.get("note") else "")
                           + f"; after the {D.CALIBRATION_MIN_FRACTION:.0%} cut.",
                           subentry=str(rec["EXFORAccessionNumber"])[:8], record=R.set_key(rec), projectile=_proj(rec))


# --------------------------------------------------------------------------------------------------------------------
# normalisation groups
# --------------------------------------------------------------------------------------------------------------------

@producer("norm_groups")
def norm_groups(ctx: Context):
    for corpus, stem in ctx.covered():
        recs = ctx.records(corpus, stem)
        members: dict = defaultdict(set)
        comps: dict = {}
        for sec in ANGULAR:
            for r in recs.get(sec, []):
                g = r.get("norm_group")
                if not g:
                    continue
                members[g].add(str(r["EXFORAccessionNumber"]))
                comps.setdefault((g, str(r["EXFORAccessionNumber"])), (r.get("normalization_components") or [],
                                                                       _proj(r)))
        for g, subs in members.items():
            if len(subs) < 2:
                continue
            cs0, proj0 = comps[(g, min(subs))]
            yield Item(corpus, stem, "normalisation group", "look",
                       f"normalisation group {g} shared by {len(subs)} subentries",
                       f"Members: {', '.join(sorted(subs))}. " + (cs0[0].get("reason", "") if cs0 else ""),
                       projectile=proj0)
            for sub in sorted(subs):
                cs, proj = comps[(g, sub)]
                amp = " ⊕ ".join(f"{c.get('group')} {100 * float(c.get('fraction') or 0):.3g} %" for c in cs)
                others = sorted(subs - {sub})
                yield Item(corpus, stem, "normalisation group", "info",
                           f"shares normalisation group {g} with {len(others)} other subentr"
                           f"{'y' if len(others) == 1 else 'ies'}",
                           f"Members: {', '.join(sorted(subs))}. This subentry's components: {amp}. "
                           + (cs[0].get("reason", "") if cs else ""), subentry=sub[:8], projectile=proj)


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
# the change gate (a log)
# --------------------------------------------------------------------------------------------------------------------

@producer("gate")
def gate(ctx: Context):
    path = ctx.inputs.get("gate")
    if path is None:
        return
    doc = json.loads(path.read_text())
    by: dict = defaultdict(lambda: [Counter(), Counter(), set(), ""])
    for c in doc["changes"]:
        corpus, stem, proj = c["system"]
        if not stem or not ctx.covers(corpus, stem):
            continue
        sub = str(c["sub"])[:8]
        b = by[(corpus, stem, sub)]
        for cat in set(c["categories"].values()):
            b[0][cat] += 1
        for asp in c["aspects"]:
            b[1][asp] += 1
        b[2].add(c["sector"])
        b[3] = proj or b[3]
    for (corpus, stem, sub), (cats, aspects, secs, proj) in sorted(by.items()):
        if set(cats) <= {"text-only"}:
            continue
        yield Item(corpus, stem, "change (log)", "info",
                   "changed against the base build: " + ", ".join(sorted(c for c in cats if c != "text-only")),
                   f"{doc.get('base', 'base')} → {doc.get('new', 'new')}; changed records / entries per category: "
                   + ", ".join(f"{k} {v}" for k, v in sorted(cats.items())) + "; aspects: "
                   + ", ".join(f"{k} {v}" for k, v in sorted(aspects.items())) + f"; sectors {', '.join(sorted(secs))}.",
                   subentry=sub, projectile=proj or "", evidence=str(path))


# --------------------------------------------------------------------------------------------------------------------
# hand-written notes
# --------------------------------------------------------------------------------------------------------------------

#: the fields of a note in the notes file (``notes``: a YAML list)
NOTE_FIELDS = ("system", "subentry", "subentries", "record", "projectile", "level", "kind", "title", "text",
               "evidence")


def read_notes(path) -> list[dict]:
    """The notes file: a YAML list of mappings with ``title`` and ``level`` and either ``system`` ("elm/Pb_0") or
    ``subentry`` / ``subentries`` (placed in every system whose files hold them), optional ``record``, ``kind``,
    ``text``, ``evidence``, ``projectile``."""
    import yaml

    doc = yaml.safe_load(path.read_text()) or []
    if not isinstance(doc, list):
        raise ValueError(f"{path}: the notes file is a YAML list")
    for i, n in enumerate(doc):
        bad = set(n) - set(NOTE_FIELDS)
        if bad:
            raise ValueError(f"{path} note {i}: unknown fields {sorted(bad)}")
        if not n.get("title") or not n.get("level"):
            raise ValueError(f"{path} note {i}: title and level are required")
        if not (n.get("system") or n.get("subentry") or n.get("subentries")):
            raise ValueError(f"{path} note {i}: give system, subentry or subentries")
    return doc


@producer("notes")
def notes(ctx: Context):
    path = ctx.inputs.get("notes")
    if path is None:
        return
    for i, n in enumerate(read_notes(path)):
        subs = [str(s) for s in (n.get("subentries") or ([n["subentry"]] if n.get("subentry") else [""]))]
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
                           " ".join(str(n.get("text", "")).split()), subentry=sub[:8],
                           record=str(n.get("record", "")), projectile=str(n.get("projectile", "")),
                           evidence=str(n.get("evidence", "")))
