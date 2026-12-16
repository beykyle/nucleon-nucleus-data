"""Data hygiene: every text in the public data stands on its own.

``tests/test_reason_hygiene.py`` checks the reasons; this test checks every other string a record or an exclusion
entry carries (notes, flags, frame texts, composition notes, read arguments, manifests): no local or repository file
paths, no dates of the curation's own history, no user names, no code identifiers (``kinematics.SOME_NAME``) and no
paper file names (``*.pdf``). Those mean nothing to a reader of the data, and the files they name come and go.

Exceptions, as in the reason check: quoted text ('...', EXFOR's or a paper's own words) and the names of the sigma_tot
evaluation sets, which carry the date they were fixed; and the anchors of ``evidence/*.md`` a text cites (documents
in the repository, checked by ``tests/test_docs.py``).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from nn_corpora.serialize import record_files

REPO = Path(__file__).resolve().parents[1]
DATA_DIR = REPO / "data"

_MODULES = ("decisions", "elm_evaluation", "integral_curate", "elm_curate", "elm_light", "elm", "author_errors",
            "kinematics", "composition", "fluctuation", "munge", "overrides", "errors", "spec", "rotor", "serialize",
            "annotate", "corpus", "read", "x4text", "chain", "exclusions", "windows", "averaging", "nn_corpora")

BANNED = {
    "path": re.compile(r"(?:^|[\s(\[,;'\"])(?:/|~/)[\w.-]+/|\b(?:build|docs|scripts|src|notebooks|external)/[\w./-]*"
                       r"|\b[\w-]+\.(?:py|tsv|csv|ipynb|sh|slurm)\b"),
    "pdf": re.compile(r"\b[\w.-]+\.pdf\b", re.IGNORECASE),
    #: a date of the curation's own history: ISO, a month-day closing a parenthesis ("(12-10)", "(design, 12-10)"),
    #: or a month-day after a word of the history ("fix 12-10", "review 12-10"). A bare "10-30" is not banned: energy
    #: bands, Z-A pairs and page ranges look the same
    "date": re.compile(r"\b20\d\d-[01]\d-[0-3]\d\b|\([^()]*\b(?:1[0-2]|0?[1-9])-[0-3]\d\)"
                       r"|\b(?:Kyle|refreshed|reviewed|review|decided|accepted|checked|fix|fixed|since|on) "
                       r"(?:1[0-2]|0?[1-9])-[0-3]\d\b(?![.\d])(?! ?(?:MeV|keV|eV|deg|%))"),
    #: the curation's history and internal labels: what was fixed or read when, review rounds, lanes
    "history": re.compile(r"\bnewly readable\b|\bx4i3 fix\b|\blab-frame fix\b|\bstage[- ]1\b"
                          r"|\([^()]*\breview\b[^()]*\)"),
    #: the owner's login and first name, and the cluster's file systems (spelled in pieces: tests/test_docs.py scans
    #: this file for them)
    "user": re.compile(r"\b(?:" + "|".join(("beyer" + "kyl", "Kyle", "ufs" + "18", "gs" + "21",
                                              "reactiontheory" + "initiative")) + r")\b"),
    "identifier": re.compile(r"\b(?:" + "|".join(_MODULES) + r")\.[A-Za-z_][A-Za-z0-9_]*\b"
                             r"|\b[A-Z][A-Z0-9]*_[A-Z][A-Z0-9_]+\b"),
}

#: quoted text and evaluation-set names (see the module docstring); evidence anchors are documents of the repository
_QUOTED = re.compile(r"'[^']*'")
_EVALUATION_SET = re.compile(r"\b\w+-sigtot-evaluation-\d{4}-\d\d-\d\d\b")
_EVIDENCE = re.compile(r"\bevidence/[\w-]+\.md(?:#[\w-]+)?")


def _clean(text: str) -> str:
    return _EVIDENCE.sub("<evidence>", _EVALUATION_SET.sub("<set>", _QUOTED.sub("''", text)))


def offences(text: str) -> list[tuple[str, str]]:
    """(kind, match) of every banned pattern in a text."""
    t = _clean(text)
    return [(kind, m.group(0).strip()) for kind, pat in BANNED.items() for m in pat.finditer(t)]


def _strings(obj, path):
    """(where, text) of every string under ``obj``, except the point arrays of ``data``, the ``register`` of an
    exclude step (the decision table that holds the decision, by design a code name) and a manifest's
    ``provenance`` (the EXFOR database release and the build's commit)."""
    if path.endswith(".register") or path == ".provenance":
        return
    if isinstance(obj, str):
        yield path, obj
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if path.endswith("data") and k in ("x", "y", "y_err"):
                continue
            yield from _strings(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for v in obj:
            yield from _strings(v, path + "[]")


def data_strings(root: Path = DATA_DIR):
    """(file, where, text) of every string in the JSON files under ``root``."""
    for f in record_files(root.rglob("*.json")):
        doc = json.loads(f.read_text())
        for where, text in _strings(doc, ""):
            yield f.relative_to(root), where, text


def test_pattern():
    for kind, bad in (("path", "see build/s4/scripts_g/clark_grid.py"), ("path", "per evidence/frame_verdicts.tsv"),
                      ("path", "at /opt/x/y"), ("pdf", "O0287_PRC10_307.pdf: p. 3"),
                      ("date", "frame of the values checked (12-10): CM"), ("date", "2026-12-01"),
                      ("user", "contact beyer" + "kyl"), ("user", "Kyle decided"),
                      ("identifier", "(inconsistent coding; kinematics.AMBIGUOUS_DATA_WITH_CM_ANGLES)"),
                      ("identifier", "see EXCLUDED_POINTS"), ("date", "agree in the CM frame, lab-frame fix 12-10"),
                      ("date", "set quality (review 12-10)"), ("history", "(review B item 9)"),
                      ("history", "newly readable with the x4i3 fix"), ("history", "after the lab-frame fix"),
                      ("history", "used as 28Si in the stage-1 light corpus"), ("date", "(design, 12-10)")):
        assert kind in [k for k, _ in offences(bad)], (kind, bad)
    for good in ("10-14 MeV", "(10-14 MeV)", "angles 15-30 deg", "Finlay et al., PRC 47, 237 (1993), p. 241",
                 "EXFOR ERR-ANALYS: 'NORMALIZATION UNCERTAINTY IS <0.5%'", "evidence/composition.md#o16-water",
                 "member (12C-sigtot-evaluation-2026-12-09): Finlay", "C_12 n elastic_diff_xs 1.3 MeV",
                 "dXS/dA", "b/sr", "MeV/A", "ERR-T (+) ERR-1", "quoted 'see O0287.pdf'",
                 "M.P.Fricke, Physical Review 156, 1207 (1967)", "Nucl. Instrum. Methods 212, (1-3), 173 (1983)",
                 "1-3 / 4-5 / 6-9 % in 100-150 / 150-200 MeV", "10-30"):
        assert not offences(good), (good, offences(good))


def test_data_texts_stand_on_their_own():
    """Every string in data/ (fails on data built before the text fixes at source: the rebuild's gate)."""
    if not any(DATA_DIR.glob("*/*/*.json")):
        pytest.skip("no data")
    bad: dict[tuple[str, str], tuple[str, str]] = {}
    for f, where, text in data_strings():
        for kind, hit in offences(text):
            bad.setdefault((kind, hit), (f"{f} {where}", text))
    lines = [f"[{k}] {h}: {w}: {t[:160]}" for (k, h), (w, t) in sorted(bad.items())]
    assert not bad, f"{len(bad)} distinct offending strings in data/:\n" + "\n".join(lines[:80])


class _LabCodedCM:
    """A measurement coded DATA (lab values) with CM angles and no paper verdict: the ambiguous case."""
    quantity, y_frame, y_label, x_units, subentry = "dXS/dA", "LAB", "DATA", "CM-degrees", "Z9999002"


def test_frame_texts_written_at_source_are_clean():
    """The frame texts kinematics writes into records (notes, value_frame_unresolved, flags) cite no code name, file
    or date (the paper file names in the verdict table's source column are fixed in that table)."""
    from nn_corpora import kinematics as kin

    frame, why = kin.value_frame(_LabCodedCM())
    texts = [why, kin.unresolved_reason("Z9999002", why), kin.unresolved_reason("10263004", why),
             kin.VALUE_FRAME["10263004"][1]]
    assert frame == "CM"
    for t in texts:
        assert not offences(t), (t, offences(t))


#: a citation: a volume, a page and a year in parentheses ("PRC 12, 378 (1975)" or "NPA 249 (1975) 29")
CITATION = re.compile(r"\b\d+(?:, \d+ \(\d{4}\)| \(\d{4}\) \d+)")


def test_author_uncertainty_texts_cite_their_paper():
    """Every reason the authors' uncertainties write names its paper (author, journal, volume, page, year)."""
    from nn_corpora import author_errors as AE

    tables = {"NORM": AE.NORM, "NORM_AY": AE.NORM_AY, "PER_PAPER": AE.PER_PAPER, "TOTAL": AE.TOTAL,
              "SYS_COLUMN": AE.SYS_COLUMN, "PERCENT_ERR": AE.PERCENT_ERR, "COLUMN_AUTHOR_WHY": AE.COLUMN_AUTHOR_WHY}
    bad = [(name, k, v if isinstance(v, str) else v[1]) for name, t in tables.items() for k, v in t.items()
           if not CITATION.search(v if isinstance(v, str) else v[1])]
    assert not bad, bad


def test_point_fixes_state_their_evidence():
    """A rescaled point says which point (its angle) and why (the EXFOR value against its neighbours)."""
    from nn_corpora import elm

    for fix in elm.POINT_FIXES:
        assert re.match(r"\d+(\.\d+)? deg point ", fix.note), fix.note
        assert "slip" in fix.note and len(re.findall(r"\d+(?:\.\d+)? deg", fix.note)) >= 2, fix.note


def test_rotor_reasons_name_no_file():
    from nn_corpora import rotor

    for target in ((0, 62), (152, 62), (151, 62)):
        assert not offences(rotor.reason(target)), rotor.reason(target)


def test_frame_verdict_sources_are_citations():
    """The verdict table's source column (written into records) cites papers, never a file name or path."""
    import csv

    with open(REPO / "evidence" / "frame_verdicts.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    bad = [(r["subentry"], r["source"]) for r in rows
           if re.search(r"\.pdf|\.py\b|scripts|build/", r["source"], re.IGNORECASE)]
    assert rows and not bad, bad


def test_decision_texts_stand_on_their_own():
    """Out-of-domain reasons, the Pruitt core reason, the silent C / O composition and the Finlay 208Pb flag: no file,
    code name or document section; the threshold stated; the clauses separated."""
    from nn_corpora import decisions as D

    texts = [*D.OUT_OF_DOMAIN.values(), D._PRUITT, D.ISOTOPE_CODED["10037011"]["source"], D.FLAGGED["13569018"]]
    for t in texts:
        assert not offences(t), (t, offences(t))
        assert "decisions" not in t and "section" not in t, t
    assert "98 %" in D.ISOTOPE_CODED["10037011"]["source"]
    assert "the 0.5 % normalisation and the evaluation's per-point floor dominate" in D.FLAGGED["13569018"]
    src = (REPO / "src" / "nn_corpora" / "integral_curate.py").read_text()
    assert not re.search(r'f"[^"\n]*\(decisions\.', src)    # no code name in a text written into records


def _source_literals():
    """(file:line, text) of every string literal of the curation's source (``src/nn_corpora``, not the review tools,
    whose texts are logs), docstrings excepted: the texts records and exclusion entries are written from."""
    import ast

    for f in sorted((REPO / "src" / "nn_corpora").rglob("*.py")):
        if "review" in f.relative_to(REPO / "src" / "nn_corpora").parts[:-1]:
            continue
        tree = ast.parse(f.read_text())
        docs = {id(n.body[0].value) for n in ast.walk(tree)
                if isinstance(n, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and n.body
                and isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant)}
        for n in ast.walk(tree):
            if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in docs:
                yield f"{f.relative_to(REPO)}:{n.lineno}", n.value


def test_source_texts_carry_no_history():
    """No string the curation writes states when or in which review round something was fixed or read."""
    bad = [(w, k, h) for w, t in _source_literals() for k, h in offences(t) if k in ("date", "history")]
    assert not bad, "\n".join(f"{w}: [{k}] {h}" for w, k, h in bad)
