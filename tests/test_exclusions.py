"""data/<corpus>/excluded.json: every data set a build reads is written or left out with a reason.

* each corpus-sector on disk has its section, and read = written + excluded + combined, with written equal to the
  records on disk;
* each entry ends in an ``exclude`` step with a reason, and loads as a chain;
* a decision table's key names a key of that table, and every key of the drop tables names a data set the build
  read: a key that matches none (EXFOR renumbered or re-rounded) fails here rather than silently doing nothing;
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
from nn_corpora.serialize import record_files

ROOT = Path(__file__).resolve().parents[1]
DATA = spec.DATA_DIR
CORPORA = sorted(p.name for p in DATA.iterdir() if p.is_dir() and any(p.glob("*/*.json")))

#: the drop tables whose every key must name a data set the build read: (module.attr, corpora it applies to). The
#: hand-curated subentry- and record-keyed tables. The entry-wide tables shared by a corpus family
#: (elm.EXCLUDED_PP_ABSOLUTE and the like, copied into elm_light) list EXFOR entries for every target of the family and
#: are not required to match in each corpus.
DROP_TABLES = {
    "elm.EXCLUDED_NN": ("elm",), "elm.EXCLUDED_PP_ABSOLUTE": ("elm",), "elm.EXCLUDED_PP_AY": ("elm",),
    "elm.EXCLUDED_PN": ("elm",), "elm.SUBENTRY_DROPS": ("elm",),
    "elm_light.EXCLUDED_NN": ("elm_light",), "elm_light.EXCLUDED_PN_BY_TARGET": ("elm_light",),
    "elm_light.PN_NOT_IAS_RECORDS": ("elm_light",), "elm_light.MANUAL_DROPS": ("elm_light",),
    "elm_light.MANUAL_RECORD_DROPS": ("elm_light",), "elm_light.VALUE_KEYED_DROPS": ("elm_light",),
    "elm_light.READER_ONLY_DROPS": ("elm_light",), "elm_light.BELOW_AUTHOR_DROPS": ("elm_light",),
    "elm_evaluation.EXCLUDED_SUBENTRIES": ("elm", "elm_light", "elm_test"),
    "elm_evaluation.EXCLUDED_RECORDS": ("elm", "elm_light", "elm_test"),
    "decisions.EXCLUDED": tuple(CORPORA),
    "decisions.HOLDOUT_EXCLUDED": ("elm", "elm_test"),
    "sm3.MISSING": ("sm3",),
}
#: keys of the tables above that match no data set now, and why they stay
_GUARD = "no corpus reads this data set now; kept so that a corpus whose query adds it still leaves it out"
UNUSED_KEYS_ALLOWED: dict[tuple[str, str], str] = {
    **{("decisions.EXCLUDED", f"13569{k:03d}"): _GUARD for k in (6, 7, 15, 16)},
    ("decisions.EXCLUDED", "O0325005"): _GUARD + " (19F is in no corpus)",
    # exfor_tools' query (curate.remove_duplicates) drops a dXS/dA data set at any energy where the same entry has
    # dXS/dRuth data: O0889002 (a 1-angle excitation function) has 1.877 and 1.887 MeV, so these O0889003 sets are
    # not read. The keys stay for a query that reads them again
    **{("elm_light.READER_ONLY_DROPS", str(("O0889003", E))): _GUARD for E in (1.877, 1.887)},
}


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
        on_disk = sum(len(json.loads(f.read_text())) for f in record_files(sector_dir.glob("*.json")))
        if not on_disk:
            continue
        section = doc["sectors"].get(sector_dir.name)
        assert section is not None, f"{corpus}/{sector_dir.name}: no section in excluded.json"
        assert section["written"] == on_disk, (corpus, sector_dir.name, section["written"], on_disk)
        assert section["excluded_count"] == exclusions.n_excluded(section)
        assert exclusions.balance(section) == 0, (
            f"{corpus}/{sector_dir.name}: read {section['read']} != written {section['written']} + excluded "
            f"{exclusions.n_excluded(section)} + combined {section.get('combined', 0)}")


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
    fields = ("subentry", "entry", "pointer", "run", "target", "projectile", "quantity", "type", "energy", "energies",
              "ex_energy")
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


def _seen(corpora) -> tuple[set, set]:
    """The EXFOR entries/subentries and (subentry, energy) pairs the build read: written or left out."""
    ids, pairs = set(), set()

    def add(sub, entry, energy):
        for x in (sub, entry):
            if x:
                ids.add(str(x))
        if sub and energy is not None:
            pairs.add((str(sub), round(float(energy), 6)))

    for corpus in corpora:
        for e in exclusions.load(corpus, DATA)["sectors"].values():
            for x in e["excluded"]:
                for energy in x.get("energies") or [x.get("energy")]:
                    add(x.get("subentry"), x.get("entry"), energy)
        for f in record_files((DATA / corpus).glob("*/*.json")):
            for r in json.loads(f.read_text()):
                add(r.get("subentry"), r.get("entry"), r.get("energy"))
    return ids, pairs


def _matches(key, ids, pairs) -> bool:
    if isinstance(key, str):
        return any(i == key or i.startswith(key) for i in ids)
    if isinstance(key, tuple) and len(key) == 2 and isinstance(key[0], str) and isinstance(key[1], (int, float)):
        return (key[0], round(float(key[1]), 6)) in pairs
    if isinstance(key, tuple):
        return all(_matches(k, ids, pairs) for k in key if isinstance(k, str))
    return True


def test_every_drop_table_key_is_used(docs):
    """A drop-table key names a data set the build read (written, or left out by this rule or an earlier one: a
    subentry dropped as a whole before a record-level rule, a failed parse, a set already too sparse). A key that
    matches nothing (EXFOR renumbered or re-rounded) fails here rather than silently doing nothing."""
    used = Counter((e["chain"][-1].get("register"), e["chain"][-1].get("key", "")) for doc in docs.values()
                   for section in doc["sectors"].values() for e in section["excluded"])
    unused = []
    for register, corpora in DROP_TABLES.items():
        here = [c for c in corpora if c in docs]
        if not here:
            continue
        ids, pairs = _seen(here)
        for k in _table(register):
            key = (register, _key_str(k))
            if not used[key] and not _matches(k, ids, pairs) and key not in UNUSED_KEYS_ALLOWED:
                unused.append(key)
    assert not unused, f"drop-table keys that match no data set: {unused}"


def test_known_missing_is_generated():
    sys.path.insert(0, str(ROOT / "scripts"))
    from refresh_known_missing import rows_from_excluded

    corpora = [c for c in spec.TABULATED if (DATA / c).is_dir()]
    now = {r.key: r for r in rows_from_excluded(corpora)}
    on_disk = {k: r for k, r in report.load_known_missing().items() if k[0] in corpora}
    assert now == on_disk, sorted(set(now.items()) ^ set(on_disk.items()), key=str)[:10]


# ------------------------------------------------------------------------------------------------------------------
# units (no data)
# ------------------------------------------------------------------------------------------------------------------

class _Measurement:
    subentry, quantity, Einc, Ex = "O0389002", "dXS/dRuth", 12.7, 0.0

    def __init__(self, pointer=None):
        if pointer is not None:
            self.pointer = pointer


def test_measurement_identity_carries_the_pointer():
    assert exclusions.measurement_identity(_Measurement("2"), "Zr-90", "proton")["pointer"] == "2"
    assert exclusions.measurement_identity(_Measurement(" "), "Zr-90", "proton")["pointer"] is None
    assert exclusions.measurement_identity(_Measurement(), "Zr-90", "proton")["pointer"] is None


def _entry(energy=None, sub="12345002"):
    read = {"op": "read", "args": {"subentry": sub, **({"E": energy} if energy is not None else {})}}
    return {"subentry": sub, **({"energy": energy} if energy is not None else {}),
            "chain": [read, {"op": "exclude", "reason": "no uncertainty"}]}


def test_group_raises_on_a_data_set_left_out_twice():
    with pytest.raises(ValueError, match="left out twice"):
        exclusions.group([_entry(), _entry()])
    with pytest.raises(ValueError, match="left out twice"):
        exclusions.group([_entry(10.0), _entry(10.0), _entry(12.0)])
    g = exclusions.group([_entry(10.0), _entry(12.0), _entry(sub="12345003")])
    assert sorted(e.get("count", 1) for e in g) == [1, 2]


def test_counts_are_read_combined_and_split_only():
    """No routing counters: a data set read for another corpus is left to that corpus's build (``scoped``); ``split``
    counts the records a data set's runs add (``nn_corpora.flags``)."""
    assert exclusions.COUNTS == ("read", "combined", "split")
    with pytest.raises(KeyError):
        exclusions.count("x", "y", routed_out=1)
    exclusions.LEDGER.pop(("x", "y"), None)


def test_no_routing_counters_anywhere():
    """read + split = written + excluded + combined: no routed_* counter in the curation or the documents."""
    root = Path(__file__).resolve().parents[1]
    for f in ("src/nn_corpora/integral_curate.py", "docs/CHAIN.md", "docs/METHODS.md", "docs/RECORD_SCHEMA.md"):
        assert "routed_" not in (root / f).read_text(), f
