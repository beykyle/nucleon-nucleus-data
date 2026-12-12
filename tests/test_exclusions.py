"""data/<corpus>/excluded.json: every data set a build reads is written or left out with a reason.

* each corpus-sector on disk has its section, and read = written + excluded + combined + routed_out - routed_in, with
  written equal to the records on disk;
* each entry ends in an ``exclude`` step with a reason, and loads as a chain;
* a decision table's key names a key of that table, and every key of the drop tables is used: a key that matches no
  data set (EXFOR renumbered or re-rounded) fails here rather than silently doing nothing;
* no data set is left out twice in one corpus-sector;
* ``spec/known_missing.csv`` is what ``scripts/refresh_known_missing.py`` generates from the data.
"""
from __future__ import annotations

import importlib
import json
import sys
from collections import Counter
from pathlib import Path

import pytest

from nn_corpora import exclusions, report, spec
from nn_corpora.chain import Exclude

ROOT = Path(__file__).resolve().parents[1]
DATA = spec.DATA_DIR
CORPORA = sorted(p.name for p in DATA.iterdir() if p.is_dir() and any(p.glob("*/*.json")))

#: the drop tables whose every key must exclude at least one data set: (module.attr, corpora it applies to)
DROP_TABLES = {
    "elm.EXCLUDED_NN": ("elm",), "elm.EXCLUDED_PP_ABSOLUTE": ("elm",), "elm.EXCLUDED_PP_RUTHERFORD": ("elm",),
    "elm.EXCLUDED_PP_AY": ("elm",), "elm.EXCLUDED_PN": ("elm",), "elm.SUBENTRY_DROPS": ("elm",),
    "elm_light.EXCLUDED_NN": ("elm_light",), "elm_light.EXCLUDED_PP_ABSOLUTE": ("elm_light",),
    "elm_light.EXCLUDED_PP_RUTHERFORD": ("elm_light",), "elm_light.EXCLUDED_AY": ("elm_light",),
    "elm_light.EXCLUDED_PN": ("elm_light",), "elm_light.EXCLUDED_PN_BY_TARGET": ("elm_light",),
    "elm_light.PN_NOT_IAS_RECORDS": ("elm_light",), "elm_light.MANUAL_DROPS": ("elm_light",),
    "elm_light.MANUAL_RECORD_DROPS": ("elm_light",), "elm_light.VALUE_KEYED_DROPS": ("elm_light",),
    "elm_light.READER_ONLY_DROPS": ("elm_light",), "elm_light.BELOW_AUTHOR_DROPS": ("elm_light",),
    "elm_evaluation.EXCLUDED_SUBENTRIES": ("elm", "elm_light", "elm_test"),
    "elm_evaluation.EXCLUDED_RECORDS": ("elm", "elm_light", "elm_test"),
    "decisions.EXCLUDED": ("elm", "elm_light", "elm_test"),
    "decisions.HOLDOUT_EXCLUDED": ("elm", "elm_test"),
    "sm3.MISSING": ("sm3",),
}
#: keys of the tables above that match no data set now, and why they stay
UNUSED_KEYS_ALLOWED: dict[tuple[str, str], str] = {}


def _docs():
    return {c: exclusions.load(c, DATA) for c in CORPORA}


def _table(register: str):
    module, attr = register.split(".", 1)
    obj = getattr(importlib.import_module(f"nn_corpora.{module}"), attr, None)
    return obj if isinstance(obj, dict) else None


def _key_str(k) -> str:
    return k if isinstance(k, str) else str(k)


@pytest.fixture(scope="module")
def docs():
    return _docs()


@pytest.mark.parametrize("corpus", CORPORA)
def test_every_data_set_accounted_for(corpus, docs):
    doc = docs[corpus]
    for sector_dir in sorted(p for p in (DATA / corpus).iterdir() if p.is_dir()):
        on_disk = sum(len(json.loads(f.read_text())) for f in sector_dir.glob("*.json"))
        if not on_disk:
            continue
        section = doc["sectors"].get(sector_dir.name)
        assert section is not None, f"{corpus}/{sector_dir.name}: no section in excluded.json"
        assert section["written"] == on_disk, (corpus, sector_dir.name, section["written"], on_disk)
        assert section["excluded_count"] == len(section["excluded"])
        assert exclusions.balance(section) == 0, (
            f"{corpus}/{sector_dir.name}: read {section['read']} != written {section['written']} + excluded "
            f"{len(section['excluded'])} + combined {section.get('combined', 0)} + routed out "
            f"{section.get('routed_out', 0)} - routed in {section.get('routed_in', 0)}")


@pytest.mark.parametrize("corpus", CORPORA)
def test_entries_end_in_exclude(corpus, docs):
    for sector, section in docs[corpus]["sectors"].items():
        for e in section["excluded"]:
            chain = exclusions.chain_of(e)
            last = chain[-1]
            assert isinstance(last, Exclude), (corpus, sector, e)
            assert last.reason.strip(), (corpus, sector, e)
            assert e.get("subentry") or e.get("entry") or e.get("target"), (corpus, sector, e)


@pytest.mark.parametrize("corpus", CORPORA)
def test_no_data_set_left_out_twice(corpus, docs):
    fields = ("subentry", "entry", "pointer", "target", "projectile", "quantity", "type", "energy", "ex_energy")
    for sector, section in docs[corpus]["sectors"].items():
        ids = Counter(tuple(json.dumps(e.get(f)) for f in fields) for e in section["excluded"])
        twice = [k for k, n in ids.items() if n > 1]
        assert not twice, (corpus, sector, twice[:5])


def test_register_keys_name_table_keys(docs):
    bad = []
    for corpus, doc in docs.items():
        for sector, section in doc["sectors"].items():
            for e in section["excluded"]:
                step = e["chain"][-1]
                table = _table(step["register"]) if step.get("register") else None
                if table is not None and step.get("key") and step["key"] not in {_key_str(k) for k in table}:
                    bad.append((corpus, sector, step["register"], step["key"]))
    assert not bad, bad[:10]


def test_every_drop_table_key_is_used(docs):
    used = Counter()
    for corpus, doc in docs.items():
        for section in doc["sectors"].values():
            for e in section["excluded"]:
                step = e["chain"][-1]
                if step.get("register"):
                    used[(step["register"], step.get("key", ""))] += 1
    unused = []
    for register, corpora in DROP_TABLES.items():
        if not any(c in docs for c in corpora):
            continue
        for k in _table(register):
            key = (register, _key_str(k))
            if not used[key] and key not in UNUSED_KEYS_ALLOWED:
                unused.append(key)
    assert not unused, f"drop-table keys that exclude no data set: {unused}"


def test_known_missing_is_generated():
    sys.path.insert(0, str(ROOT / "scripts"))
    from refresh_known_missing import rows_from_excluded

    corpora = [c for c in spec.TABULATED if (DATA / c).is_dir()]
    now = {r.key: r for r in rows_from_excluded(corpora)}
    on_disk = {k: r for k, r in report.load_known_missing().items() if k[0] in corpora}
    assert now == on_disk, sorted(set(now.items()) ^ set(on_disk.items()), key=str)[:10]
