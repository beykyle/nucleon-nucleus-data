#!/usr/bin/env python3
"""Curate the ELM-light corpus (data/elm_light; docs/PIPELINE.md).

Sectors, as the ELM corpus (run by scripts/build.py --corpus elm_light):

    elastic_diff_xs   (n,n) dsigma/dOmega and (p,p) ratio to Rutherford, 0-200 MeV, >= 5 angles
    elastic_ay        n and p analysing powers, 0-200 MeV, >= 5 angles
    charge_exchange   (p,n) to the isobaric analog state, 5-200 MeV, IAS +- 0.3 MeV (spec.ELM_LIGHT_EX_IAS)

The angle-integrated sectors (neutron_total, proton_reaction, proton_reaction_inverse) of ELM and ELM-light are
curated together since stage 4 (D-5): scripts/build.py --corpus elm (and elm_test)
(nn_corpora.integral_curate, decisions in nn_corpora.decisions).

on spec.ELM_LIGHT_TARGETS, plus natural C, O, Ne, Si, S and Ar as their dominant isotope (>= 90 %; spec.ELM_LIGHT_NATURAL; other
natural targets are not used). Decisions: nn_corpora.elm_light. Records pass through the author-error and ELM
evaluations (serialize.evaluate). Writes data/elm_light/<sector>/ and the data sets left out
(data/elm_light/excluded.json); prints a curation report (review aids: near duplicates, (p,n) final states, summed
records); with --plots, build/elm_light_plots.pdf (every angular distribution, for review; not committed).

    source scripts/setup_exfor_db.sh 2025
    uv run python scripts/curate_elm_light.py [--sectors ...] [--plots]

Next: scripts/talys_compound.py run/apply --corpus elm_light; scripts/build_manifests.py.
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from nn_corpora import elm_curate, elm_light, serialize, spec  # noqa: E402
from nn_corpora.elm_light import CORPUS, label  # noqa: E402

SECTORS = ("elastic_diff_xs", "elastic_ay", "charge_exchange")
QUERY_TARGETS = list(spec.ELM_LIGHT_TARGETS) + list(spec.ELM_LIGHT_NATURAL)


def finalize_with_natural(data, sector, projectile, result):
    iso, nat = elm_light.split_natural(data)
    elm_curate.finalize(iso, sector, projectile, result, corpus=CORPUS,
                        min_distinct_angles=elm_light.MIN_DISTINCT_ANGLES)
    n0 = len(result.records)
    elm_curate.finalize(nat, sector, projectile, result, corpus=CORPUS,
                        min_distinct_angles=elm_light.MIN_DISTINCT_ANGLES)
    elm_light.mark_natural(result.records[n0:])


def curate_elastic(sector: str):
    result = elm_curate.ElmSectorResult(sector=sector, corpus=CORPUS)
    if sector == "elastic_diff_xs":
        plan = (("neutron", ("dXS/dA",), {"dXS/dA": "EXCLUDED_NN"}),
                ("proton", ("dXS/dA", "dXS/dRuth"), {"dXS/dA": "EXCLUDED_PP_ABSOLUTE",
                                                     "dXS/dRuth": "EXCLUDED_PP_RUTHERFORD"}))
    else:
        plan = (("neutron", ("Ay",), {}), ("proton", ("Ay",), {"Ay": "EXCLUDED_AY"}))
    for proj, quantities, exclusions in plan:
        data = elm_curate.query_elastic(spec.PROJECTILES[proj], quantities, QUERY_TARGETS,
                                        spec.ELM_LIGHT_ELASTIC_EINC_RANGE, spec.ELM_MIN_NUM_PTS, split_quantities=True)
        elm_curate.repair_failed_parses(data, quantities, result)
        elm_light.repair_by_supplement_rule(data, quantities, result)
        result.read_sets(data, proj)
        for q, name in exclusions.items():
            elm_curate.exclude_entries(data, q, getattr(elm_light, name), result, f"elm_light.{name}", proj)
        elm_light.record_failed_parses(data, result, proj)
        finalize_with_natural(data, sector, proj, result)
        result.data.update({t: m for t, m in data.items() if t[0] != 0})
    result.records = elm_light.apply_manual_drops(result.records, result)
    elm_curate.drop_duplicate_records(result)  # after the drops: a set gives way only to a twin that is written
    return result


def curate_pn():
    result = elm_curate.ElmSectorResult(sector="charge_exchange", corpus=CORPUS)
    targets = spec.elm_light_pn_targets()
    pn = elm_curate.query_pn(targets, spec.ELM_LIGHT_PN_EINC_RANGE, spec.ELM_IAS_WINDOW,
                             ex_ias=spec.ELM_LIGHT_EX_IAS)
    elm_curate.repair_failed_parses(pn, ("dXS/dA",), result)
    elm_light.repair_by_supplement_rule(pn, ("dXS/dA",), result)
    result.read_sets(pn, "proton")
    elm_curate.exclude_entries(pn, "dXS/dA", elm_light.EXCLUDED_PN, result, "elm_light.EXCLUDED_PN", "proton")
    elm_light.exclude_pn_by_target(pn, result)
    elm_light.record_failed_parses(pn, result, "proton")
    elm_curate.finalize(pn, "charge_exchange", "proton", result, corpus=CORPUS,
                        min_distinct_angles=elm_light.MIN_DISTINCT_ANGLES)
    result.data = dict(pn)
    result.records = elm_light.drop_pn_not_ias(result.records, result)
    result.records = elm_light.apply_manual_drops(result.records, result)
    elm_curate.drop_duplicate_records(result)
    return result


def _exfor_tools_version() -> str:
    import exfor_tools
    return exfor_tools.__version__


def _exfor_tools_source() -> str:
    """Where exfor_tools was imported from: the vendored submodule (external/exfor_tools) or elsewhere. How blank
    EXFOR cells are read (NaN values, zero errors) depends on it."""
    import exfor_tools
    path = Path(exfor_tools.__file__).resolve()
    try:
        return str(path.parents[1].relative_to(REPO_ROOT))
    except ValueError:
        return str(path.parents[1])


SPARSE = "too sparse to constrain an optical potential"


def compact_summary(res) -> str:
    """res.summary(), with the too-sparse drops (mostly excitation functions at 1-4 angles, one record per energy)
    collapsed to one line per subentry."""
    sparse = Counter(d.split(":")[0] for d in res.dropped if SPARSE in d)
    keep = [d for d in res.dropped if SPARSE not in d]
    dropped, res.dropped = res.dropped, keep
    text = res.summary()
    res.dropped = dropped
    if sparse:
        text += (f"\n  dropped as {SPARSE} (< {spec.ELM_MIN_NUM_PTS} angles): {sum(sparse.values())} measurements of "
                 f"{len(sparse)} subentries\n" + "\n".join(f"    {s}: {n}" for s, n in sorted(sparse.items())))
    return text


def counts_table(results) -> list[str]:
    c = defaultdict(lambda: [0, 0])
    for res in results.values():
        for r in res.records:
            key = {"elastic_diff_xs": "{p}{p}", "elastic_ay": "{p}Ay", "charge_exchange": "pn",
                   "neutron_total": "σtot", "proton_reaction": "σR"}[res.sector].format(p=r.payload["projectile"][0])
            c[(r.target, key)][0] += 1
            c[(r.target, key)][1] += len(r.payload["data"]["x"])
    cols = ["nn", "pp", "nAy", "pAy", "pn", "σtot", "σR"]
    lines = ["| target | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    for t in sorted({t for t, _ in c}, key=lambda t: (t[1], t[0])):
        lines.append(f"| {label(t)} | " + " | ".join(f"{c[(t, k)][0]}/{c[(t, k)][1]}" if (t, k) in c else "—"
                                                     for k in cols) + " |")
    return lines


def plot(records, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    from nn_corpora import plotting

    path.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(path) as pdf:
        for fig, _ in plotting.record_figures(records):
            pdf.savefig(fig)
            plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sectors", nargs="*", default=list(SECTORS), choices=SECTORS)
    ap.add_argument("--plots", action="store_true")
    ap.add_argument("--no-write", action="store_true", help="curate and report only")
    a = ap.parse_args()

    results = {}
    for sector in a.sectors:
        print(f"curating {sector} ...", flush=True)
        if sector in ("elastic_diff_xs", "elastic_ay"):
            results[sector] = curate_elastic(sector)
        else:
            results[sector] = curate_pn()
        res = results[sector]
        n0 = len(res.records)
        elm_light.mark_lab_frame_excluded(res.records)  # review 12-10: new lab-frame sets excluded (quality status)
        res.records = serialize.evaluate(res.records, CORPUS, sector)  # once, before the report counts them
        if len(res.records) < n0:
            res.dropped.append(f"{n0 - len(res.records)} record(s) removed by the ELM evaluation (excluded.json)")
        print(compact_summary(res), flush=True)
        if not a.no_write:
            serialize.write_sector(res.records, corpus=CORPUS, sector=sector, bibtex=res.bibtex)
    report = ["# ELM-light curation report (scripts/curate_elm_light.py)", "",
              f"EXFOR {serialize.exfor_database_tag()}; exfor_tools {_exfor_tools_version()} (from "
              f"{_exfor_tools_source()})", ""]
    report += ["## records / points per target", ""] + counts_table(results) + [""]
    for res in results.values():
        report += [compact_summary(res), ""]
    all_records = [r for res in results.values() for r in res.records]
    dups = elm_light.near_duplicates(all_records)
    report += ["## same target/projectile/sector/energy, different EXFOR entries", ""]
    report += [f"  [{v}] {s}" for v, s in dups if v == "LIKELY DUPLICATE"]
    report += [f"  ({sum(v != 'LIKELY DUPLICATE' for v, _ in dups)} further pairs judged distinct: "
               "elm_light.near_duplicates)"]
    if "charge_exchange" in results:
        report += ["", "## (p,n) records whose final state is not tabulated within 50 keV of the IAS", ""]
        report += elm_light.pn_final_state_report(results["charge_exchange"].records) or ["  none"]
    report += ["", "## summed (quasi-elastic) records", ""]
    for r in all_records:
        b = r.payload.get("summed_excitation_max_mev") or r.payload.get("summed_excitation_max_MeV")
        if b is not None:
            ok = "below" if b < elm_light.FIRST_EXCITED[r.target] else "ABOVE"
            report.append(f"  {label(r.target)} {r.payload['EXFORAccessionNumber']} {r.payload.get('energy')}: bound "
                          f"{b} MeV, {ok} first excited state {elm_light.FIRST_EXCITED[r.target]} MeV")
    n_dup = Counter(v for v, _ in dups)["LIKELY DUPLICATE"]
    report += ["", f"{len(all_records)} records; {n_dup} likely-duplicate pairs to review"]
    print("\n".join(report))
    if a.plots:
        out = REPO_ROOT / "build" / "elm_light_plots.pdf"
        plot(all_records, out)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
