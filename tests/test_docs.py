"""The documentation covers what the code and the data hold, and links only to what exists.

* every op of ``chain.STEPS`` has a section in docs/CHAIN.md;
* every corpus is named in docs/PIPELINE.md and has its generated views (docs/generated/<corpus>/);
* every top-level record field found in data/ (and every ``data`` field) is in docs/RECORD_SCHEMA.md;
* every ``evidence/`` file and anchor a reason cites exists;
* no tracked document links to a path that does not exist;
* every tracked script and every module of ``nn_corpora.review`` is named in the documentation (docs/PIPELINE.md);
* public safety: no local paths or user names in tracked documents, scripts, code, tests or notebooks.
"""
from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pytest

from nn_corpora import chain, spec
from nn_corpora.serialize import record_files

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
DATA = spec.DATA_DIR
CORPORA = sorted(p.name for p in DATA.iterdir() if p.is_dir() and any(p.glob("*/*.json")))


def _tracked(*patterns) -> list[Path]:
    try:
        out = subprocess.run(["git", "ls-files", "--", *patterns], cwd=ROOT, capture_output=True, text=True,
                             check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return [p for pat in patterns for p in ROOT.glob(pat)]
    return [ROOT / f for f in out.splitlines() if (ROOT / f).exists()]


def _anchor(heading: str) -> str:
    """GitHub's anchor of a markdown heading."""
    h = re.sub(r"[^\w\- ]", "", heading.strip().lower())
    return h.replace(" ", "-")


def anchors(path: Path) -> set[str]:
    return {_anchor(m.group(1)) for m in re.finditer(r"(?m)^#+\s+(.+?)\s*$", path.read_text())}


def test_every_op_has_a_chain_section():
    text = (DOCS / "CHAIN.md").read_text()
    missing = [op for op in chain.STEPS if not re.search(rf"(?m)^### {re.escape(op)}\s*$", text)]
    assert not missing, f"ops without a section in docs/CHAIN.md: {missing}"


@pytest.mark.parametrize("corpus", CORPORA)
def test_every_corpus_has_pipeline_entry_and_views(corpus):
    assert f"`{corpus}`" in (DOCS / "PIPELINE.md").read_text() or corpus.endswith("_direct") and \
        "`kduq_evaluated_direct`" in (DOCS / "PIPELINE.md").read_text(), corpus
    for name in ("DECISIONS.md", "COVERAGE.md"):
        assert (DOCS / "generated" / corpus / name).exists(), f"docs/generated/{corpus}/{name}: run scripts/decision_views.py"


def test_every_record_field_is_documented():
    text = (DOCS / "RECORD_SCHEMA.md").read_text()
    top, data = set(), set()
    for f in record_files(DATA.glob("*/*/*.json")):
        for rec in json.loads(f.read_text()):
            top |= set(rec)
            data |= set(rec.get("data", {}))
    missing = sorted(k for k in top if f"`{k}`" not in text) + sorted(
        f"data.{k}" for k in data if f"`{k}`" not in text and f"`data.{k}`" not in text)
    assert not missing, f"fields not in docs/RECORD_SCHEMA.md: {missing}"


def _reasons():
    from test_reason_hygiene import reason_texts

    return [t for _, _, t in reason_texts(DATA)]


def test_cited_evidence_exists():
    cited = set()
    for text in _reasons():
        cited |= set(re.findall(r"evidence/[\w./-]+(?:#[\w-]+)?", text))
    for doc in _tracked("*.md", "docs/*.md", "evidence/*.md"):
        cited |= set(re.findall(r"evidence/[\w./-]+(?:#[\w-]+)?", doc.read_text()))
    bad = []
    for c in sorted(cited):
        path, _, anchor = c.rstrip(".").partition("#")
        f = ROOT / path
        if not f.exists():
            bad.append(c)
        elif anchor and f.suffix == ".md" and anchor not in anchors(f):
            bad.append(c)
    assert not bad, f"evidence cited but missing: {bad}"


_LINK = re.compile(r"\]\(([^)#\s]+)(?:#[^)]*)?\)")
_PATH = re.compile(r"`((?:docs|evidence|scripts|src|spec|tests|notebooks|data)/[\w./<>*-]+)`")


def test_no_link_to_a_missing_path():
    bad = []
    for doc in _tracked("*.md", "docs/*.md", "evidence/*.md", "data/*/README.md"):
        if "generated" in doc.parts:
            continue
        text = doc.read_text()
        for target in _LINK.findall(text):
            if re.match(r"[a-z]+:", target):
                continue
            if not (doc.parent / target).resolve().exists():
                bad.append(f"{doc.relative_to(ROOT)} -> {target}")
        for target in _PATH.findall(text):
            if any(c in target for c in "<>*"):
                continue
            if not (ROOT / target.rstrip(".")).exists():
                bad.append(f"{doc.relative_to(ROOT)} -> {target}")
    assert not bad, bad


#: what a public document must not contain: local file systems and home directories
UNSAFE = re.compile(r"/mnt/|/home/|/Users/|/scratch/|\bufs18\b|\bgs21\b")


#: text files outside the documents: scripts, code, tests and notebooks (this file names the patterns)
CODE_SUFFIXES = (".py", ".sh", ".slurm", ".toml", ".yml", ".yaml", ".ipynb", ".cfg", ".ini")


def test_public_safety():
    bad = []
    for doc in _tracked("*.md", "docs/**", "evidence/**", "papers/*.md", "data/*/README.md"):
        if doc.suffix in (".md", ".txt", ".tsv", ".csv") and UNSAFE.search(doc.read_text(errors="replace")):
            bad.append(str(doc.relative_to(ROOT)))
    assert not bad, f"local paths or user names in tracked documents: {bad}"


def test_public_safety_of_code():
    me = Path(__file__).resolve()
    bad = []
    for f in _tracked("scripts/**", "src/**", "tests/**", "notebooks/**", "pyproject.toml", ".github/**"):
        if f.suffix in CODE_SUFFIXES and f.resolve() != me and f.name != "tests.yml" and \
                UNSAFE.search(f.read_text(errors="replace")):
            bad.append(str(f.relative_to(ROOT)))
    assert not bad, f"local paths or user names in tracked scripts, code or notebooks: {bad}"


def _documented_text() -> str:
    return "\n".join(p.read_text() for p in _tracked("README.md", "docs/*.md") if "generated" not in p.parts)


def test_every_script_is_documented():
    text = _documented_text()
    missing = [f.name for f in _tracked("scripts/*") if f.is_file() and f"scripts/{f.name}" not in text]
    assert not missing, f"scripts named in no document (docs/PIPELINE.md): {missing}"


def test_review_tools_are_documented():
    """The review modules and their environment are described in docs/PIPELINE.md, Review tools."""
    text = (DOCS / "PIPELINE.md").read_text()
    assert "## Review tools" in text
    review = ROOT / "src" / "nn_corpora" / "review"
    missing = [f"nn_corpora.review.{p.stem}" for p in sorted(review.glob("*.py"))
               if p.stem != "__init__" and f"nn_corpora.review.{p.stem}" not in text]
    missing += [n for n in ("nn_corpora.averaging", "NN_REVIEW_CACHE", "NN_X4DB",
                            "docs/curation/review_log.md", "scripts/review.py") if n not in text and
                n.replace("docs/", "") not in text]
    assert not missing, f"review tooling not in docs/PIPELINE.md: {missing}"
