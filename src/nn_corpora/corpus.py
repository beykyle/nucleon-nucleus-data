"""End-to-end curation of one corpus-sector: retrieve, correct, munge, serialize.

``scripts/curate_corpus.py`` (``scripts/build.py --corpus kduq chuq test``) drives this module: for each
sector, load its spec, retrieve it, report coverage, write JSON.
"""

from __future__ import annotations

from dataclasses import dataclass, field


from . import author_errors, decisions, exclusions, inelastic, munge, report, retrieve, serialize
from .spec import SECTORS, load_sector

#: Sectors whose data are stored as a ratio to Rutherford, whatever EXFOR reports.
RATIO_SECTORS = {"proton_elastic"}

#: Sectors tabulated over an energy range, which are trimmed and thinned.
INTEGRAL_SECTORS = {"neutron_total", "proton_reaction"}

#: The supplement downsamples neutron total cross sections to one datum per MeV.
NEUTRON_TOTAL_POINTS_PER_MEV = 1.0

@dataclass
class SectorResult:
    """A curated corpus-sector."""

    data: retrieve.SectorData
    #: the corpus written: the spec's, or its evaluated copy (``author_errors.EVALUATED``)
    name: str = ""
    records: list[serialize.Record] = field(default_factory=list)
    #: (spec row, subentry, reason) for measurements retrieved but dropped in cleaning
    dropped: list[tuple] = field(default_factory=list)
    applied_overrides: list[str] = field(default_factory=list)

    @property
    def corpus(self) -> str:
        return self.name or self.data.corpus

    @property
    def sector(self) -> str:
        return self.data.sector

    @property
    def n_points(self) -> int:
        return sum(len(r.payload["data"]["x"]) for r in self.records)

    def summary(self) -> str:
        lines = [report.summarize(self.data)]
        lines.append(f"  serialized             {len(self.records)} measurements, "
                     f"{self.n_points} points")
        if self.applied_overrides:
            lines.append("  overrides applied")
            lines.extend(f"    {a}" for a in self.applied_overrides)
        if self.dropped:
            lines.append("  dropped during cleaning")
            lines.extend(f"    {sub}: {why}" for _, sub, why in self.dropped)
        return "\n".join(lines)


def curate(
    corpus: str,
    sector: str,
    *,
    vocal: bool = False,
    min_num_pts: int = 1,
    min_points_per_distribution: int = 3,
    default_norm_err: float = munge.DEFAULT_SYSTEMATIC_NORM_ERR,
    evaluated: bool = False,
    keep: set | None = None,
) -> SectorResult:
    """Retrieve and clean one corpus-sector. Does not write anything to disk. ``evaluated``: its evaluated copy
    (``author_errors.EVALUATED``): the same spec rows, read with the authors' error columns, the papers' values as
    curate steps (``author_errors.read`` / ``curate``) and the evaluated corpora's drops (``decisions.drop_reason``).
    ``keep``: the (subentry, energy) of the static corpus's records; the evaluated copy holds no other (a set the
    static corpus drops, e.g. for a blank error the authors' column fills, stays out)."""
    data = retrieve.build_sector(load_sector(corpus, sector), vocal=vocal,
                                 min_num_pts=min_num_pts, evaluated=evaluated)
    name = author_errors.EVALUATED[corpus] if evaluated else corpus
    result = SectorResult(data=data, name=name)
    result.applied_overrides = retrieve.apply_overrides(data)
    # every spec row ends as data sets read, or as a row that did not resolve (left out at the read)
    for outcome in data.unresolved:
        row = outcome.row
        exclusions.exclude(name, sector, outcome.reason, stage="read", read=True, subentry=row.subentry,
                           entry=row.subentry[:5], target=_symbol(row), projectile=row.projectile,
                           energy=row.energy_mev, category=report.categorize(outcome.reason),
                           spec_row=row_identity(row))
    exclusions.count(name, sector, read=data.n_measurements)

    for entry_id, measurements in data.measurements.items():
        exfor_entry = data.entries[entry_id]
        citation = exfor_entry.meta.citation() if exfor_entry.meta is not None else ""
        kept = []
        for measurement in measurements:
            dropped_inelastic = inelastic.drop_rule(getattr(measurement, "inelastic_contamination", None), name)
            why = (decisions.drop_reason(str(measurement.subentry), name)
                   or (dropped_inelastic[2] if dropped_inelastic else None)
                   or _munge_one(measurement, sector, default_norm_err, min_points_per_distribution))
            if why is None and keep is not None and record_key(measurement) not in keep:
                why = f"not in the static {corpus} corpus (the evaluated copy holds only its records)"
            if why is not None:
                result.dropped.append((measurement.spec_row, measurement.subentry, why))
                rule = decisions.drop_rule(str(measurement.subentry), name)
                if rule is None and dropped_inelastic and why == dropped_inelastic[2]:
                    rule = dropped_inelastic
                row = measurement.spec_row
                stage = "convert" if rule is None and not why.startswith("not in the static") else "curate"
                exclusions.exclude_measurement(
                    name, sector, measurement, why, target=_symbol(row), projectile=row.projectile, stage=stage,
                    category="dropped-in-cleaning", spec_row=row_identity(row),
                    **({"register": rule[0], "key": rule[1]} if rule else {}))
                continue
            author_errors.check_read(measurement)
            kept.append(measurement)
            rec = serialize.to_record(measurement, corpus=name, sector=sector,
                                      projectile=measurement.spec_row.projectile,
                                      target=getattr(measurement, "target", measurement.spec_row.target),
                                      citation=citation)
            if evaluated:
                rec.payload["notes"].append(f"derived from the {corpus} corpus")
                author_errors.curate(rec.payload, getattr(measurement, "author_blank", None))
            result.records.append(rec)
        data.measurements[entry_id] = kept

    return result


def _symbol(row) -> str:
    return serialize.get_exfor_particle_symbol(row.target_A, row.target_Z)


def row_identity(row) -> dict:
    """The identity of a spec row (its known-missing key fields: the spec's target label)."""
    return {"subentry": row.subentry, "target": row.target_label, "projectile": row.projectile,
            "energy": row.energy_mev, **({"pointer": row.pointer} if row.pointer else {})}


def record_key(measurement) -> tuple:
    """(subentry, incident energy to 9 decimals) of a measurement, or of a written record's payload."""
    if isinstance(measurement, dict):
        return str(measurement["EXFORAccessionNumber"]), round(float(measurement.get("energy") or 0.0), 9)
    return str(measurement.subentry), round(float(getattr(measurement, "Einc", 0.0) or 0.0), 9)


def _munge_one(measurement, sector: str, default_norm_err: float,
               min_points: int = 3) -> str | None:
    """Clean one measurement in place. Returns a reason if it must be dropped."""
    row = measurement.spec_row
    target = getattr(measurement, "target", row.target)

    if sector in INTEGRAL_SECTORS:
        lo = row.energy_mev
        hi = row.energy_hi_mev if row.energy_hi_mev is not None else row.energy_mev
        # A single tabulated energy still needs a window, since EXFOR energies and the
        # supplement's rounding rarely agree exactly.
        if hi <= lo:
            lo, hi = lo - retrieve.ENERGY_ABS_TOL_MEV, hi + retrieve.ENERGY_ABS_TOL_MEV
        if not munge.restrict_to_energy_window(measurement, lo, hi):
            return f"no data in the tabulated energy range {lo}-{hi} MeV"
        if sector == "neutron_total":
            munge.downsample_energy(measurement, NEUTRON_TOTAL_POINTS_PER_MEV)
    return munge.convert(measurement, target, row.projectile_AZ, angular=sector not in INTEGRAL_SECTORS,
                         ratio=sector in RATIO_SECTORS, min_points=min_points, default_norm_err=default_norm_err)


def write(result: SectorResult, *, check: bool = True) -> None:
    """Validate coverage and write a curated sector to ``data/``."""
    if check:
        report.check_coverage(result.data)

    bibtex = {
        entry_id: exfor_entry.bibtex()
        for entry_id, exfor_entry in result.data.entries.items()
        if result.data.measurements.get(entry_id)
    }
    serialize.write_sector(
        result.records, corpus=result.corpus, sector=result.sector, bibtex=bibtex,
    )


def all_sectors(corpus: str) -> list[str]:
    from .spec import available_sectors
    return [s for c, s in available_sectors() if c == corpus]


__all__ = ["SectorResult", "curate", "write", "all_sectors", "SECTORS"]
