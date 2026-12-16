"""Data sets a build reads but does not write: ``data/<corpus>/excluded.json``.

Every data set left out of a corpus is one entry: its identity (subentry, target, projectile, quantity, energy, as
far as they are known when it is left out; the data sets of one EXFOR subentry left out at many energies by one
rule are one entry with ``energies`` and ``count``) and a ``chain`` that ends in an ``exclude`` step (``chain.Exclude``: the
stage, the reason, and the decision table and key that hold the decision, if any). Where the data set was read, the
chain starts with its ``read`` and carries the steps applied before it was left out, so ``scripts/trace.py`` and the
generated DECISIONS views read an exclusion as they read a record.

The builders record each exclusion as they make it (``exclude``, ``exclude_measurement``, ``exclude_payload``) and
count what they read and what they merged into another record (``count``); ``serialize.write_sector`` writes a
sector's entries with its records (``flush``). Per corpus-sector the file states

    read + split = written + excluded + combined

where ``combined`` counts data sets merged into another record (pointers of one measurement) and ``split`` the
records a data set's runs add beyond the one it was read as (``nn_corpora.flags``);
``tests/test_exclusions.py`` checks it against the records on disk. A data set one build reads for another corpus
(the out-of-domain routing to elm_test) is left to that corpus's build (``scoped``).

Kept-but-excluded records (curation status "excluded") are records, not exclusions: they stay in the corpus with
their reasons in the ``curation`` block.
"""
from __future__ import annotations

import copy
import json
from contextlib import contextmanager
from pathlib import Path

from .chain import Chain, Exclude

#: (corpus, sector) -> {"read", "combined", "excluded": [entry, ...]}
LEDGER: dict[tuple[str, str], dict] = {}
COUNTS = ("read", "combined", "split")
FILENAME = "excluded.json"


def _sector(corpus: str, sector: str) -> dict:
    return LEDGER.setdefault((corpus, sector), {**{k: 0 for k in COUNTS}, "excluded": []})


def count(corpus: str, sector: str, **n: int) -> None:
    """Add to the counts of a corpus-sector (``read``, ``combined``, ``split``)."""
    s = _sector(corpus, sector)
    for k, v in n.items():
        if k not in COUNTS:
            raise KeyError(k)
        s[k] += int(v)


def _clean(identity: dict) -> dict:
    out = {}
    for k, v in identity.items():
        if v is None or v == "":
            continue
        if hasattr(v, "item"):
            v = v.item()
        out[k] = v
    return out


def exclude(corpus: str, sector: str, reason: str, *, stage: str = "curate", register: str = "", key: str = "",
            chain=None, read: bool = False, **identity) -> dict:
    """Record one data set left out of ``corpus``/``sector``: ``identity`` (subentry, entry, target, projectile,
    quantity, energy, ...), the steps before (``chain``: step objects or dicts) and the reason. ``read=True``: also
    count it as read (a data set the builder's read count does not already include)."""
    steps = [s if isinstance(s, dict) else s.to_dict() for s in (chain or [])]
    steps.append(Exclude(stage=stage, reason=reason, register=register, key=str(key)).to_dict())
    entry = {**_clean(identity), "chain": steps}
    s = _sector(corpus, sector)
    s["excluded"].append(entry)
    if read:
        s["read"] += 1
    return entry


@contextmanager
def scoped(keep, sector: str):
    """Within the block, ledger changes of ``sector`` for corpora other than ``keep`` are undone at exit: a build
    that reads data sets another build writes (the elm neutron_total query reads the deformed targets elm_test
    writes) leaves their accounting to that build."""
    before = {k: copy.deepcopy(v) for k, v in LEDGER.items() if k[1] == sector and k[0] not in keep}
    try:
        yield
    finally:
        for k in [k for k in LEDGER if k[1] == sector and k[0] not in keep]:
            if k in before:
                LEDGER[k] = before[k]
            else:
                del LEDGER[k]


def _target_label(target) -> str | None:
    if target is None:
        return None
    if isinstance(target, str):
        return target
    from .serialize import get_exfor_particle_symbol

    return get_exfor_particle_symbol(*tuple(target))


def measurement_identity(m, target=None, projectile: str | None = None) -> dict:
    """Identity of an ``exfor_tools`` measurement (data set), with its EXFOR pointer where the measurement carries one
    (the data sets of a multi-pointer subentry are told apart by it)."""
    sub = str(getattr(m, "subentry", "") or "")
    energy = getattr(m, "Einc", None)
    pointer = str(getattr(m, "pointer", "") or "").strip()
    return {"subentry": sub, "entry": sub[:5] or None, "pointer": pointer or None, "run": getattr(m, "run", None),
            "target": _target_label(target),
            "projectile": projectile, "quantity": getattr(m, "quantity", None),
            "energy": None if energy is None else round(float(energy), 10),
            "ex_energy": getattr(m, "Ex", None) if getattr(m, "Ex", None) not in (0, 0.0) else None}


def exclude_measurement(corpus: str, sector: str, m, reason: str, *, target=None, projectile: str | None = None,
                        **kw) -> dict:
    """``exclude`` for an ``exfor_tools`` measurement: its identity and the chain it carries (from its Read)."""
    chain = getattr(m, "chain", None)
    return exclude(corpus, sector, reason, chain=list(chain) if chain is not None else None,
                   **measurement_identity(m, target, projectile), **kw)


def payload_identity(p: dict) -> dict:
    sub = str(p.get("EXFORAccessionNumber", ""))
    return {"subentry": sub, "entry": sub[:5], "pointer": p.get("pointer"), "run": p.get("run"),
            "target": p.get("target"),
            "projectile": p.get("projectile"),
            "type": p.get("type"), "energy": p.get("energy"), "ex_energy": p.get("ex_energy")}


def exclude_payload(corpus: str, sector: str, payload: dict, reason: str, **kw) -> dict:
    """``exclude`` for a record built but not written: its identity and its chain."""
    return exclude(corpus, sector, reason, chain=list(payload.get("chain") or []), **payload_identity(payload), **kw)


def entry_level(corpus: str, sector: str, entry_id: str, reason: str, *, target=None, projectile=None,
                quantity=None, **kw) -> dict:
    """An EXFOR entry left out as a whole before its data sets were read (it does not parse, or is excluded by
    entry): one entry, counted as one data set."""
    return exclude(corpus, sector, reason, entry=entry_id, target=_target_label(target), projectile=projectile,
                   quantity=quantity, **kw)


def path(corpus: str, data_dir: Path) -> Path:
    return Path(data_dir) / corpus / FILENAME


def load(corpus: str, data_dir: Path) -> dict:
    f = path(corpus, data_dir)
    return json.loads(f.read_text()) if f.exists() else {"corpus": corpus, "sectors": {}}


def group(entries: list[dict]) -> list[dict]:
    """Entries that differ only in the incident energy (the angular distributions of one EXFOR data set at many
    energies, left out by one rule with one reason) as one entry: ``energies`` (sorted) and ``count`` in place of
    ``energy``, and the read step without its ``E``. A single entry is kept as it is. Two identical entries are one
    data set left out twice: an error (``ValueError``), never silently one."""
    groups: dict[str, list[dict]] = {}
    for e in entries:
        ch = e["chain"]
        args = (ch[0].get("args") or {}) if ch and ch[0].get("op") == "read" else {}
        if "energy" not in e or "E" not in args or e.get("count"):
            key = json.dumps(e, sort_keys=True)
            if key in groups:
                raise ValueError(f"data set left out twice: {key[:300]}")
            groups[key] = [e]
            continue
        head = {**ch[0], "args": {k: v for k, v in args.items() if k != "E"}}
        ident = {k: v for k, v in e.items() if k not in ("chain", "energy")}
        groups.setdefault(json.dumps([ident, head, ch[1:]], sort_keys=True), []).append(e)
    out = []
    for members in groups.values():
        if len(members) == 1:
            out.append(members[0])
            continue
        energies = sorted(m["energy"] for m in members)
        if len(set(energies)) < len(energies):
            raise ValueError(f"data set left out twice: {members[0].get('subentry')} at "
                             f"{[x for x in energies if energies.count(x) > 1][0]} MeV")
        e = members[0]
        ch = e["chain"]
        head = {**ch[0], "args": {k: v for k, v in ch[0]["args"].items() if k != "E"}}
        ident = {k: v for k, v in e.items() if k not in ("chain", "energy")}
        out.append({**ident, "energies": energies, "count": len(members),
                    "chain": [head, *ch[1:]]})
    return out


def n_excluded(section: dict) -> int:
    """The data sets a section leaves out (a grouped entry counts its ``count``)."""
    return sum(int(e.get("count", 1)) for e in section["excluded"])


def _dumps(doc: dict) -> str:
    """The file: one excluded entry a line, so a change to one data set is a one-line diff."""
    lines = ["{", f' "corpus": {json.dumps(doc["corpus"])},', ' "sectors": {']
    sectors = list(doc["sectors"].items())
    for i, (name, sec) in enumerate(sectors):
        head = {k: v for k, v in sec.items() if k != "excluded"}
        lines.append(f"  {json.dumps(name)}: {{")
        lines += [f"   {json.dumps(k)}: {json.dumps(v)}," for k, v in head.items()]
        items = sec["excluded"]
        if not items:
            lines.append('   "excluded": []')
        else:
            lines.append('   "excluded": [')
            lines += [f"    {json.dumps(e, ensure_ascii=False)}{',' if j < len(items) - 1 else ''}"
                      for j, e in enumerate(items)]
            lines.append("   ]")
        lines.append("  }" + ("," if i < len(sectors) - 1 else ""))
    lines += [" }", "}"]
    return "\n".join(lines) + "\n"


def flush(corpus: str, sector: str, written: int, data_dir: Path) -> Path:
    """Write the ledger of ``corpus``/``sector`` into ``data/<corpus>/excluded.json`` (the other sectors' sections are
    kept) and clear it. A sector its builder kept no ledger for is recorded as written = read (a copy)."""
    s = LEDGER.pop((corpus, sector), None)
    if s is None:
        s = {**{k: 0 for k in COUNTS}, "read": int(written), "excluded": []}
    doc = load(corpus, data_dir)
    order = ("subentry", "entry", "target", "projectile", "quantity", "type", "energy", "ex_energy", "run")
    entries = sorted(group(s["excluded"]), key=lambda e: tuple(str(e.get(k, "")) for k in order) + (
        str(e["chain"][-1].get("reason", "")),))
    section = {"read": s["read"], "written": int(written), "excluded_count": 0,
               **{k: s[k] for k in COUNTS[1:] if s[k]}, "excluded": entries}
    section["excluded_count"] = n_excluded(section)
    doc["sectors"][sector] = section
    doc["sectors"] = dict(sorted(doc["sectors"].items()))
    f = path(corpus, data_dir)
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(_dumps(doc))
    return f


def balance(section: dict) -> int:
    """read + split - (written + excluded + combined): 0 when every data set read is accounted for."""
    return section["read"] + section.get("split", 0) - (section["written"] + n_excluded(section)
                                                         + section.get("combined", 0))


def chain_of(entry: dict) -> Chain:
    """The entry's chain as step objects."""
    return Chain.from_json(entry["chain"])
