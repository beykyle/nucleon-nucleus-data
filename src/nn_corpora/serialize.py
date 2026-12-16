"""Write curated measurements to JSON, with bibliography and provenance manifest.

The record schema extends the one ``exfor_tools`` produces via
``Distribution.to_dataframe``, so files remain readable by
``AngularDistribution.from_dataframe`` and ``EnergyDistribution.from_dataframe``.
These fields are added, because the ELM corpus format cannot express them:

``corpus``, ``sector``
    which corpus and sector a record belongs to, so files can be recombined.
``projectile``
    ``"neutron"`` or ``"proton"``. The ELM corpus files key only on the target, so
    (n,n) and (p,p) data for one nucleus are indistinguishable within a file.
``notes``
    every transformation applied during munging, in order.
``chain``
    the steps that made the points from the EXFOR data set, in order (``nn_corpora.chain``).
``summed_excitation_max_MeV``
    present only on the quasi-elastic records: EXFOR writes these as scattering (SCT)
    summed below an upper bound on the residual's excitation rather than as resolved
    elastic scattering, and this is that bound. The supplement counts them as elastic;
    the field is here so a consumer can decide whether to. Also set (since 12-16) when EXFOR lists the levels
    summed in repeated level columns; then it is the highest of them.
``inelastic_contamination``
    present only on records that may sum inelastic scattering (``nn_corpora.inelastic``): ``category`` A-D,
    ``levels_MeV``, ``basis`` and ``evidence`` (source, verbatim quote). The same text is in ``notes``.
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from exfor_tools.reaction import get_exfor_particle_symbol

from .chain import Chain
from .spec import DATA_DIR

#: Corpus-sector -> the ``type`` values its records may carry.
EXPECTED_TYPES = {
    "neutron_elastic": {"ECS"},
    "neutron_ay": {"APower"},
    "neutron_total": {"CS"},
    "proton_elastic": {"ECS_Rutherford"},
    "proton_ay": {"APower"},
    "proton_reaction": {"CS"},
    "proton_reaction_inverse": {"CS"},
    # ELM sectors
    "elastic_diff_xs": {"ECS", "ECS_Rutherford"},
    "elastic_ay": {"APower"},
    "charge_exchange": {"ECS"},
}

#: Corpus-sector -> the ``y_units`` its records may carry.
EXPECTED_UNITS = {
    "neutron_elastic": {"b/sr"},
    "neutron_ay": {"no-dim"},
    "neutron_total": {"b"},
    "proton_elastic": {"no-dim"},
    "proton_ay": {"no-dim"},
    "proton_reaction": {"b"},
    "proton_reaction_inverse": {"b"},
    "elastic_diff_xs": {"b/sr", "no-dim"},
    "elastic_ay": {"no-dim"},
    "charge_exchange": {"b/sr"},
}
#: compound-elastic-corrected copies (scripts/talys_compound.py apply): the types and units of their source sector
for _s in ("elastic_diff_xs", "proton_reaction"):
    EXPECTED_TYPES[f"{_s}_direct"] = EXPECTED_TYPES[_s]
    EXPECTED_UNITS[f"{_s}_direct"] = EXPECTED_UNITS[_s]


def target_filename(target: tuple[int, int]) -> str:
    """``(48, 20)`` -> ``"Ca_48"``, ``(0, 26)`` -> ``"Fe_0"`` for a natural target."""
    return get_exfor_particle_symbol(*target).replace("-", "_")


def parse_target_symbol(symbol: str) -> tuple[int, int]:
    """``"Ca-48"`` -> ``(48, 20)``, ``"Pb-0"`` -> ``(0, 82)``: the inverse of get_exfor_particle_symbol for nuclei."""
    import periodictable

    sym, A = symbol.split("-")
    return int(A), int(periodictable.elements.symbol(sym.capitalize()).number)


def _plain(o):
    """Python numbers and lists for JSON (numpy scalars and arrays converted, NaN as None)."""
    if isinstance(o, dict):
        return {k: _plain(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, np.ndarray)):
        return [_plain(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return None if math.isnan(o) else float(o)
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (int, np.integer)):
        return int(o)
    return o


@dataclass
class Record:
    """One serialized measurement, ready to be written."""

    target: tuple[int, int]
    payload: dict


def to_record(
    measurement,
    *,
    corpus: str,
    sector: str,
    projectile: str,
    target: tuple[int, int],
    citation: str = "",
) -> Record:
    """Build one JSON record from a parsed measurement."""
    frame: pd.DataFrame = measurement.to_dataframe(citation)
    # the values as computed (F1: no 10-decimal rounding; pandas to_json rounded them), NaN written as null
    payload = _plain(frame.to_dict(orient="records")[0])
    # the record's energy stays at 10 decimals (EXFOR's 2.3 MeV, not 2.3000000000000003 from 2300 keV): registers,
    # drop lists and the TALYS tables find a record by its energy; the Read step keeps the parsed E where it differs
    for k in ("energy", "energy_err"):
        if isinstance(payload.get(k), float):
            payload[k] = round(payload[k], 10)

    payload["corpus"] = corpus
    payload["sector"] = sector
    payload["projectile"] = projectile
    payload["target"] = get_exfor_particle_symbol(*target)
    run = getattr(measurement, "run", None)
    if run:  # one run of a data set whose EXFOR flags mark separate runs (nn_corpora.flags)
        payload["run"] = run
    notes = getattr(measurement, "notes", None) or []
    payload["notes"] = list(notes) if isinstance(notes, list) else [notes]
    unresolved = getattr(measurement, "value_frame_unresolved", None)
    if unresolved:  # review F: the value frame could not be resolved; taken as CM (kinematics.unresolved_reason)
        payload["value_frame_unresolved"] = unresolved
    bound = getattr(measurement, "summed_excitation_max_mev", None)
    if bound is not None:
        payload["summed_excitation_max_MeV"] = bound
    contamination = getattr(measurement, "inelastic_contamination", None)
    if contamination is not None:  # nn_corpora.inelastic: may sum inelastic scattering (category A-D, evidence)
        payload["inelastic_contamination"] = contamination
    # the chain of steps that made the points
    payload["chain"] = Chain(list(getattr(measurement, "chain", None) or [])).to_json()

    return Record(target=target, payload=payload)


def evaluate(records: list[Record], corpus: str, sector: str) -> list[Record]:
    """The evaluation stage, applied once to freshly curated records of one corpus-sector; returns the records kept.

    1. ``elm_evaluation.apply``, for the ELM family: excluded targets and records, points, added errors, the relative
       error floor;
    2. ``annotate.apply``: the ELM family's curation block (other corpora carry none).

    (The author-error evaluation is part of the read and the curation: ``author_errors``.)
    """
    from . import annotate, elm_evaluation

    records = elm_evaluation.apply(records, corpus, sector)
    annotate.apply(records, corpus, sector)
    return records


def write_sector(
    records: list[Record],
    *,
    corpus: str,
    sector: str,
    bibtex: dict[str, str] | None = None,
    data_dir: Path = DATA_DIR,
) -> Path:
    """Write one corpus-sector as given: ``<Target>.json`` per target, plus a ``.bib``, and the data sets its build left
    out (``exclusions.flush``: ``data/<corpus>/excluded.json``). Records of the evaluated corpora pass through
    ``evaluate`` first, once, in the driver."""
    out = data_dir / corpus / sector
    out.mkdir(parents=True, exist_ok=True)

    for stale in out.glob("*.json"):
        stale.unlink()

    by_target: dict[tuple[int, int], list[dict]] = {}
    for record in records:
        by_target.setdefault(record.target, []).append(record.payload)

    for target, payloads in sorted(by_target.items()):
        payloads.sort(key=lambda p: (p.get("energy", 0.0), p["EXFORAccessionNumber"]))
        path = out / f"{target_filename(target)}.json"
        path.write_text(dumps_records(payloads, sector))

    if bibtex:
        entries = [b for _, b in sorted(bibtex.items()) if b]
        (out / f"{sector}.bib").write_text("\n".join(entries) + "\n")

    from . import exclusions

    exclusions.flush(corpus, sector, len(records), data_dir)
    return out


#: sectors written with each list of numbers (or strings) on one line: the angle-integrated sectors hold up to tens of
#: thousands of points per record (stage-4 D-5: sigma_tot down to the resolved-resonance limit), where one number per
#: line would multiply the file size; same JSON, same records
COMPACT_SECTORS = {"neutron_total", "proton_reaction", "proton_reaction_inverse"}


#: the record schema written (docs/RECORD_SCHEMA.md); 2 since the chain replaced the fields that copied it. Stated in
#: each corpus's manifest, not in the records
SCHEMA_VERSION = 2


def dumps_records(payloads: list[dict], sector: str) -> str:
    """The text of a data file: the records indented as ``json.dumps(indent=4)`` (lists of numbers on one line in
    ``COMPACT_SECTORS``), each step of a record's ``chain`` on one line, the Read's arguments the record holds left out
    (``chain.slim_reads``; ``chain.chain_of`` puts them back)."""
    from .chain import slim_reads

    steps: list[str] = []

    def mark(p):
        p = {k: v for k, v in p.items() if k != "schema_version"}
        if "chain" not in p:
            return p
        keys = []
        for s in slim_reads(p):
            keys.append(f"@@STEP{len(steps)}@@")
            steps.append(json.dumps(s))
        return {**p, "chain": keys}

    marked = [mark(p) for p in payloads]
    text = dumps_compact_arrays(marked) if sector in COMPACT_SECTORS else json.dumps(marked, indent=4)
    text = re.sub(r'"@@STEP(\d+)@@"', lambda m: steps[int(m.group(1))], text)
    return text + "\n"


def dumps_compact_arrays(obj) -> str:
    """JSON indented like ``json.dumps(obj, indent=4)``, except that lists of scalars stay on one line."""
    placeholders: dict[str, str] = {}

    def walk(o):
        if isinstance(o, dict):
            return {k: walk(v) for k, v in o.items()}
        if isinstance(o, list):
            if (all(v is None or isinstance(v, (int, float, str, bool)) for v in o) and len(o) > 0
                    and not str(o[0]).startswith("@@STEP")):  # chain steps: one per line (dumps_records)
                key = f"@@ARRAY{len(placeholders)}@@"
                placeholders[key] = json.dumps(o, separators=(", ", ": "))
                return key
            return [walk(v) for v in o]
        return o

    text = json.dumps(walk(obj), indent=4)
    for key, val in placeholders.items():
        text = text.replace(f'"{key}"', val, 1)
    return text


def write_manifest(
    corpus: str,
    sectors: dict[str, dict],
    *,
    provenance: dict,
    data_dir: Path = DATA_DIR,
) -> Path:
    """Record how a corpus was produced, alongside its data."""
    path = data_dir / corpus / "manifest.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(
        {"corpus": corpus, "schema_version": SCHEMA_VERSION, "provenance": provenance, "sectors": sectors},
        indent=4, sort_keys=True) + "\n")
    return path


def exfor_database_tag() -> str:
    """Which EXFOR release the database in use is, as ``X4-YYYY-MM-DD``.

    x4i3 names the release in a marker file beside the database. Taking it from the
    directory name instead only works when ``X43I_DATAPATH`` points at a release
    directory built by ``x4i3_tools``; on the snapshot x4i3 downloads for itself the
    database sits in the package's own ``data/`` directory, whose name says nothing.
    """
    import x4i3

    # the downloaded snapshot's marker is the tarball's name, e.g. x4i3_X4-2023-04-29
    return x4i3.dbTagFile.stem.removeprefix("x4i3_")


def provenance() -> dict:
    """Versions and database identity, for reproducibility."""
    import exfor_tools
    import x4i3

    return {
        "exfor_database": exfor_database_tag(),
        "exfor_tools_version": exfor_tools.__version__,
        "x4i3_version": x4i3.__version__,
    }
