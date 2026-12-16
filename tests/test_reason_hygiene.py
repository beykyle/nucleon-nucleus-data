"""Reason hygiene: every reason in the data stands on its own.

A reason says why a step was taken (or a data set left out) in words a reader of the record can check: the paper,
the page, the value, the rule. It does not point at a review round ("review B"), a numbered decision, a dated
conversation ("Kyle 12-10"), a code table (``EXCLUDED_POINTS``) or a document path (``docs/...``): those labels
mean nothing outside the project's history, and the files they name come and go. Longer justifications live in
``evidence/`` and a reason cites them by anchor (``evidence/composition.md#o16-water``).

The texts checked: every chain step's ``reason`` (also inside ``combine`` inputs), every record field whose name
contains ``reason`` (``curation.reasons``, ``regions.limit_reason``, ...), and the chains in
``data/<corpus>/excluded.json``.

The pattern is the plan's ``review [A-Z]|decision \\d|\\d\\d-\\d\\d|docs/|[A-Z_]{8,}``, tuned:

- a date is ``MM-DD`` or ``YYYY-MM-DD`` next to a word that makes it one (Kyle, refreshed, reviewed, ...), or any
  ISO date; plain ranges ("10-14 MeV", "0.32-0.64") are not dates;
- a register name is an upper-case identifier with an underscore (``POINT_FIXES``); upper-case words without one
  (EXFOR keywords such as CORRECTION, quoted EXFOR text such as 'NORMALIZATION UNCERTAINTY IS <0.5%') are allowed;
- a personal name used as an authority ("Kyle:", "(Kyle 12-10)") is not a reason.

Exceptions: quoted text ('...') and the evaluation-set names (``12C-sigtot-evaluation-2026-12-09``), which carry a
date as part of the name; ``ALLOWED`` lists any other (none at present).
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from nn_corpora.serialize import record_files

DATA_DIR = Path(__file__).resolve().parents[1] / "data"

BANNED = re.compile(
    r"\breview [A-Z]\b"                                    # review rounds
    r"|\breview bug \d"                                    # findings of a review round
    r"|\bdecision \d"                                      # numbered decisions
    r"|\bKyle\b"                                           # a person as the authority
    r"|\b20\d\d-[01]\d-[0-3]\d\b"                          # ISO dates
    r"|\b(?:refreshed|reviewed|read|decided|accepted|on|since|from) (?:1[0-2]|0?[1-9])-[0-3]\d\b(?![.\d])(?! ?(?:MeV|keV|eV|deg|%))"
    r"|docs/"                                              # document paths
    r"|\b[A-Z]+_[A-Z][A-Z0-9_]+\b"                          # register names (EXCLUDED_POINTS, E_MAX; not C_12)
)

#: (field, substring) pairs exempt from the check, with why
ALLOWED: tuple[tuple[str, str], ...] = ()


#: the names of the sigma_tot evaluation sets carry the date they were fixed: names, not history
EVALUATION_SET_NAME = re.compile(r"\b\w+-sigtot-evaluation-\d{4}-\d\d-\d\d\b")


def _strip_quotes(text: str) -> str:
    """Quoted EXFOR / paper text is evidence, not the reason's own words; evaluation-set names are names."""
    return EVALUATION_SET_NAME.sub("<set>", re.sub(r"'[^']*'", "''", text))


def _chain_texts(steps, where):
    for s in steps or []:
        if isinstance(s.get("reason"), str) and s["reason"]:
            yield f"{where}.{s['op']}.reason", s["reason"]
        if s.get("op") == "combine":
            for inp in s.get("inputs") or []:
                yield from _chain_texts(inp, where + ".combine")


def _field_texts(obj, path):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in ("chain", "data"):
                continue
            p = f"{path}.{k}"
            if "reason" in k:
                for t in ([v] if isinstance(v, str) else v if isinstance(v, list) else []):
                    if isinstance(t, str):
                        yield p, t
            yield from _field_texts(v, p)
    elif isinstance(obj, list):
        for v in obj:
            yield from _field_texts(v, path + "[]")


def reason_texts(root: Path = DATA_DIR):
    """(corpus, where, text) for every reason in the data under ``root``."""
    for f in record_files(root.glob("*/*/*.json")):
        corpus = f.parts[-3]
        for rec in json.loads(f.read_text()):
            for where, t in _chain_texts(rec.get("chain"), "chain"):
                yield corpus, where, t
            for where, t in _field_texts(rec, ""):
                yield corpus, where, t
    for f in record_files(root.glob("*/excluded.json")):
        corpus = f.parts[-2]
        for sector in json.loads(f.read_text()).get("sectors", {}).values():
            for e in sector.get("excluded", []):
                for where, t in _chain_texts(e.get("chain"), "excluded.chain"):
                    yield corpus, where, t


def offending(text: str) -> str | None:
    m = BANNED.search(_strip_quotes(text))
    return m.group(0) if m else None


def test_pattern():
    for bad in ("review B", "decision 10", "(Kyle 12-10)", "refreshed 12-11: unchanged", "2026-11-11",
                "docs/ELM_CALIBRATION_DATA.md", "(POINT_FIXES)", "review bug 4", "(decisions.E_MAX)"):
        assert offending(bad), bad
    for good in ("10-14 MeV", "0.32-0.64 MeV bin", "EXFOR ERR-ANALYS: 'NORMALIZATION UNCERTAINTY IS <0.5%'",
                 "Pruitt et al., PRC 102, 034601 (2020), p. 6", "start at 10-20 MeV", "from 10-14 MeV",
                 "EXFOR CORRECTION", "angles 15-30 deg", "C_12 n elastic_diff_xs 1.3 MeV",
                 "member (12C-sigtot-evaluation-2026-12-09): Finlay"):
        assert offending(good) is None, good


def test_every_reason_stands_on_its_own():
    if not any(DATA_DIR.glob("*/*/*.json")):
        pytest.skip("no data")
    bad = {}
    for corpus, where, text in reason_texts():
        hit = offending(text)
        if hit and not any(w == where and s in text for w, s in ALLOWED):
            bad.setdefault((where, text), (corpus, hit))
    lines = [f"{c} {w} [{h}]: {t[:160]}" for (w, t), (c, h) in sorted(bad.items())]
    assert not bad, f"{len(bad)} reasons cite labels outside themselves:\n" + "\n".join(lines[:40])
