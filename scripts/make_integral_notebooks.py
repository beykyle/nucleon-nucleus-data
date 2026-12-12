#!/usr/bin/env python3
"""Write the angle-integrated ELM notebooks (notebooks/elm/{neutron_total,proton_reaction}.ipynb and the out-of-domain
notebooks/elm_test/{neutron_total,proton_reaction_inverse}.ipynb) with one structure; execute them with

    source scripts/setup_exfor_db.sh 2025
    uv run jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 notebooks/elm/<name>.ipynb

then build the agreement report: ``uv run python scripts/elm_integral_agreement.py``. Regenerating overwrites hand
edits; the judgements live in src/nn_corpora/elm_integral.py, not in the notebooks.

``--no-e-low-write-cut`` writes notebooks for the scratch build that refreshes ``elm_integral.E_LOW_TABLE``: their
setup cell sets ``elm_integral.E_LOW_WRITE_CUT = False`` (every point written down to the floor). Never commit data
built with them; regenerate without the flag afterwards.
"""
import argparse
from pathlib import Path

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]

INTRO = {
    "neutron_total": """# ELM and ELM-light: neutron total cross sections

$\\sigma_\\mathrm{tot}(n)$ on every ELM (Z >= 20) and ELM-light (Z <= 18) target and their natural elements, curated
from scratch from an EXFOR query (stage-4 item D-5; design `docs/ELM_INTEGRAL_CURATION_DESIGN.md`), replacing
`scripts/curate_elm_integral.py` and the integral path of `scripts/curate_elm_light.py`. The judgements are data in
`src/nn_corpora/elm_integral.py`, each with its reason; this notebook applies them in order and shows every one.

Energies: up to 300 MeV (calibration windows stay at 200 MeV until the D-6 checks); down to a per-target low-energy
limit (section below: the global floor `elm_integral.E_FLOOR_MEV`, 10 keV, the level spacing D0 and the evaluated
resolved range, then the data). Above it
the resonances are smoothed by the calibration's Lorentz average and their residual fluctuation is an uncertainty
(`nn_corpora.fluctuation`), not a reason to drop data.""",
    "proton_reaction": """# ELM and ELM-light: proton reaction cross sections

$\\sigma_R(p)$ (EXFOR P,NON, P,R, P,ABS, P,INT) on every ELM and ELM-light target and their natural elements, curated
from scratch from an EXFOR query (stage-4 item D-5; design `docs/ELM_INTEGRAL_CURATION_DESIGN.md`), replacing
`scripts/curate_elm_integral.py` (and its hand-added `ELM_ADDED_ROWS`: Carlson 48Ca C0462004 now comes in through the
query). Up to 300 MeV. Compound elastic for `proton_reaction_direct`: `scripts/talys_compound.py` (TALYS below
50 MeV for stable isotopes, CE = 0 above, decision 10).""",
    "proton_reaction_inverse": """# ELM and ELM-light: proton reaction cross sections in inverse kinematics

$\\sigma_R(p)$ measured with a rare-isotope beam on a hydrogen target (decision 1): de Vismes et al. (GANIL, O1011),
the RIKEN/HIMAC B, Be, C, Li, Ne, F sets and 136Xe at 168 MeV/u. Out of the model's domain (rare isotopes): written
to the `elm_test` corpus, sector `proton_reaction_inverse`, `out_of_domain: "inverse-kinematics"` (Kyle 12-10; an
extrapolation test, never training by default). Each record keeps the beam energy per nucleon (`data.energy_per_nucleon`) and
uses the equal-velocity proton energy on the nucleus at rest as `x`; `measured_quantity` says whether the code is a
reaction (sigma_R) or an interaction (sigma_I) cross section. Up to 300 MeV per nucleon.""",
}


#: appended to the setup cell by --no-e-low-write-cut
NO_E_LOW_WRITE_CUT = ("\nD.E_LOW_WRITE_CUT = False  # scratch E_low refresh build (--no-e-low-write-cut): never commit "
                      "data built with it off")


def cells(sector: str, setup: str = "") -> list:
    md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
    inverse = sector == "proton_reaction_inverse"
    out = [md(INTRO[sector]),
           code("%matplotlib inline\nimport json\nfrom collections import Counter\nfrom pathlib import Path\n\n"
                "import numpy as np\nfrom matplotlib import pyplot as plt\n\n"
                "from nn_corpora import elm_integral as D\nfrom nn_corpora import annotate, chain, fluctuation, "
                "integral_curate as ic, serialize, spec\n\n"
                f"SECTOR = {sector!r}\nresult = ic.IntegralResult(SECTOR)" + setup)]
    if inverse:
        out += [md("## Query\n\nEvery heavy beam (A >= 9) on 1-H-1 / natural H in the EXFOR index; the entries of "
                   "`elm_integral.INVERSE_ENTRIES` are read, the rest screened with the reason (TCC charge-changing, "
                   "WID, out of scope)."),
                code("ic.query_inverse(result)\nprint(len(result.sets), 'data sets read')\n"
                     "print(Counter(why.split(':')[0] for _, _, why in result.screened).most_common())")]
    else:
        out += [md("## Targets\n\nEvery isotope of `spec.ELM_CANDIDATE_TARGETS` (the rotors among them too, to record "
                   "them: `spec.elm_targets` keeps the non-rotors) and of `spec.ELM_LIGHT_TARGETS`, and each natural "
                   "element."),
                code("targets = D.query_targets()\nfor t, role in sorted(targets.items(), key=lambda kv: (kv[0][1], "
                     "kv[0][0])):\n    print(f'  {serialize.target_filename(t):8s} {role}')"),
                md("## Query\n\nEXFOR index rows for the sector's reaction codes on each target, then each data set "
                   "(subentry, pointer) from x4i3 with every data-error column. Screened rows (other quantities, "
                   "compound targets, other processes, unreadable) are listed with their reasons."),
                code("ic.query_integral(SECTOR, targets, result)\nprint(len(result.sets), 'data sets read')\n"
                     "print(Counter(why.split(':')[0] for _, _, why in result.screened).most_common())")]
    out += [code("for key, t, why in result.screened:\n    print(f'  {key:12s} {t:8s} {why}')"),
            md("## Exclusions\n\n`elm_integral.EXCLUDED` (withheld Finlay sets, Dyumin 40585, the SiO2 set 10377008, "
               "the teflon 19F set) and targets the ELM evaluation excludes (`elm_evaluation.EXCLUDED_TARGETS`, none since "
               "the rotor rule)."),
            code("ic.apply_exclusions(result)\nprint('\\n'.join(result.excluded) or 'none')"),
            md("## Errors\n\nEvery error column gets a role (stat, sys_point, total, norm, norm_component, component, "
               "reader) from its label and the ERR-ANALYS text, with the overrides of `elm_integral.ERROR_ROLES`. "
               "Normalisation: the authors' (`AUTHOR_NORM`, or a number stated in ERR-ANALYS), else EXFOR's constant "
               "columns, else 5 %. Sets resting on a reader error alone, or with no uncertainty, are dropped."),
            code("ic.classify_errors(result)\nprint('\\n'.join(result.dropped) or 'nothing dropped')\n"
                 "src = {s.key: chain.norm_source({'chain': s.chain.to_json()}) for s in result.sets}\n"
                 "print(Counter(v.split(':')[0].split(' (')[0] for v in src.values()))\n"
                 "for s in result.sets:\n    if not src[s.key].startswith('default'):\n"
                 "        print(f'  {s.key:12s} {100 * s.norm_err:5.2f} %  {src[s.key][:110]}')"),
            md("## Pointers measured on several samples (decision 2)"),
            code("ic.average_pointers(result)\nprint('\\n'.join(result.repaired) or 'none')"),
            md("## Composition (D-8, decision 7)\n\nFrom EXFOR SAMPLE (ENR= codes, enrichment text, 'natural'), or "
               "natural abundances. Natural light elements >= 90 % are written under the dominant isotope with "
               "`natural_target` (as before); other natural samples keep A = 0. `unknown` is kept and flagged; "
               "calibrations exclude it by default."),
            code("ic.assign_composition(result)\nprint(Counter(s.composition['kind'] for s in result.sets))\n"
                 "print('\\n'.join(result.flagged) or 'no flags')")]
    if sector == "neutron_total":
        out += [md("## Low-energy limits (decision 3; review defaults b and B6)\n\nPer file target: no point below "
                   "the global floor `elm_integral.E_FLOOR_MEV` (10 keV); above that, the lower of "
                   "(a) the energy where a 5 %-of-E average covers 5 s-wave spacings D0 (RIPL-3) and (b) the top of "
                   "the ENDF/B-VIII.1 resolved-resonance range (both from TALYS, `external/resonance_limits.csv`; for a "
                   "light target an LRU = 0 range below 20 MeV counts as structure: 18O 3.15 MeV); manual limits in "
                   "`RESOLVED_MAX_MEV` (16O 4.5 MeV); 12C is smooth potential scattering below 2.08 MeV, keeps the "
                   "floor and loses the 2.08-4.5 MeV resonance band (`EXCLUDED_BANDS_MEV`); then "
                   "`fluctuation.boundary` on the data above, if higher. Points below the limit are not written. "
                   "Each record keeps the limit and its reason in `regions`. Light calibration windows start at "
                   "10-14 MeV, so the light limits are bookkeeping."),
                code("for line in ic.compute_low_energy_limits(result):\n    print(line)")]
    out += [md("## Records\n\nUnits b, lab MeV" + (" (equal-velocity proton energy)" if inverse else "")
               + ", sorted, energy window, point cuts" + (", regions" if sector == "neutron_total" else "")
               + ", normalisation groups."),
            code("ic.to_records(result)\nprint(result.summary())"),
            md("## Selection (stage-4 items 3-4)\n\nNothing is removed here: each record gets `selection` "
               "(`default_use` with reasons, review `flags`, evaluation-set membership) from `elm_integral` "
               "(`FLAGGED`, unknown compositions excluded, `SET_ASIDE`, the evaluation sets)."),
            code("log = ic.apply_selection(result.records)\nresult.flagged += log\nprint('\\n'.join(log) or 'no flags')\n"
                 "print(Counter(str(annotate.default_use(r.payload)) for r in result.records))")]
    if sector == "neutron_total":
        out += [md("## Fluctuation at I = 0.05 E\n\nThe residual relative fluctuation of the Lorentz-averaged data "
                   "about a smooth local reference, per set, for the densest sets of each target: the input an "
                   "energy-dependent likelihood term would use (stage-4 item G). Illustrative; the calibration calls "
                   "`fluctuation.estimate` with its own I(E)."),
                code("for t in sorted({r.target for r in result.records}, key=lambda t: (t[1], t[0])):\n"
                     "    recs = sorted([r.payload for r in result.records if r.target == t], key=lambda p: "
                     "-len(p['data']['x']))[:2]\n"
                     "    for est in fluctuation.estimate(recs, fluctuation.relative_width(0.05)):\n"
                     "        b = [f'{x.e_lo:.3g}-{x.e_hi:.3g}: {x.fluct:.1%}' for x in est.bins if np.isfinite(x.fluct)"
                     " and x.e_lo < 20]\n"
                     "        if b:\n            print(f'{serialize.target_filename(t):8s} {est.label}: ' + '; '.join(b[:8]))")]
    out += [md("## Inspect\n\nEvery record, one figure per file target; the count of plotted records is checked "
               "against the count written."),
            code("n = ic.plot_records(result.records)\nassert n == len(result.records), (n, len(result.records))\n"
                 "print(f'plotted all {n} records')\nplt.show()"),
            md("## Write\n\nThrough `serialize.evaluate` (the ELM evaluation: excluded targets, 2 % floor) and "
               "`serialize.write_sector`, one corpus at a time; the curation log goes to `docs/elm_integral/` for the agreement report."
               + (" The actinide sigma_tot joins elm here only when `OUT_OF_DOMAIN_TO_TEST['deformed']` is off "
                  "(`ic.deformed_in_domain`)." if sector == "neutron_total" else "")),
            code(("recs_, bib_ = ic.deformed_in_domain()\nresult.records += recs_\nresult.bibtex.update(bib_)\n"
                  if sector == "neutron_total" else "") +
                 "for corpus, recs in ic.records_by_corpus(result).items():\n"
                 + ("" if inverse else "    if corpus == D.TEST_CORPUS:  # deformed targets: written by "
                    "notebooks/elm_test/neutron_total.ipynb (ic.deformed_from_main)\n"
                    "        print(f'{len(recs)} records routed to {corpus}: not written here')\n        continue\n")
                 + "    if recs:\n"
                 "        bib = {e: b for e, b in result.bibtex.items() if any(r.payload['EXFORAccessionNumber'][:5] == e "
                 "for r in recs)}\n"
                 "        out = serialize.write_sector(serialize.evaluate(recs, corpus, SECTOR), corpus=corpus, "
                 "sector=SECTOR, bibtex=bib)\n"
                 "        print(f'wrote {len(recs)} records to {out}')\n"
                 "log = Path(spec.REPO_ROOT) / 'docs' / 'elm_integral'\nlog.mkdir(exist_ok=True)\n"
                 "(log / f'{SECTOR}_log.json').write_text(json.dumps({k: getattr(result, k) for k in ('screened', "
                 "'excluded', 'dropped', 'repaired', 'flagged')}, indent=1) + '\\n')")]
    return out


HOLDOUT_INTRO = """# ELM-test: neutron total cross sections of 232Th and 238U (out of domain: deformed)

Deformed actinides, outside the spherical model's domain (Kyle 12-09): curated as every sigma_tot set and written to
the `elm_test` corpus, sector `neutron_total`, `out_of_domain: "deformed"` (Kyle 12-10; an extrapolation test, never
training by default). Reference: Lisowski et al. 2024 (EXFOR 14825; 232Th 14825002, 238U 14825005;
237Np and 235U of the same entry are not queried), with Abfalterer 2001 (13753) and any other dense set (>= 20
points) whose median local ratio to the reference over their common energies is within 3 %. Window 10-300 MeV;
the start is justified by the fluctuation analysis below (`elm_integral.HOLDOUT_E_MIN_REASON`). Per-entry
normalisations as for every sigma_tot set (Lisowski 0.7 %, Bowen 1 %, others 5 % unless stated). Natural Th and U
(>= 99 % one isotope) are written as the isotope with `natural_target`. Actinide elastic and sigma_R(p) are not
curated."""


def holdout_cells(setup: str = "") -> list:
    md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
    return [md(HOLDOUT_INTRO),
            code("%matplotlib inline\nimport json\nfrom pathlib import Path\n\nimport numpy as np\n"
                 "from matplotlib import pyplot as plt\n\nfrom nn_corpora import elm_integral as D\n"
                 "from nn_corpora import fluctuation, integral_curate as ic, serialize, spec" + setup),
            md("## Fluctuations: where can the window start?\n\nResidual fluctuation of the 5 %-of-E Lorentz "
               "average about a smooth local reference, beyond statistics, for every dense set (>= 20 points "
               "between 1 and 300 MeV)."),
            code("for t in [(232, 90), (238, 92), (0, 92)]:\n"
                 "    r = ic.IntegralResult('neutron_total')\n"
                 "    ic.query_integral('neutron_total', [t], r); ic.apply_exclusions(r); ic.classify_errors(r)\n"
                 "    for s in r.sets:\n"
                 "        m = (s.x >= 1) & (s.x <= 300)\n"
                 "        if m.sum() < 20:\n            continue\n"
                 "        est = fluctuation.estimate_set((s.key, s.x[m], s.y[m], s.y_err[m]), "
                 "fluctuation.relative_width(0.05), min_averages=3)\n"
                 "        b = [f'{x.e_lo:.3g}-{x.e_hi:.3g}: {x.fluct:.1%}' for x in est.bins if np.isfinite(x.fluct)]\n"
                 "        print(serialize.target_filename(t), s.key, s.author, s.year, ' | '.join(b))"),
            md("## Curate\n\nReference sets, then the dense sets in agreement with them (overlap only); every "
               "other set is listed with its reason."),
            code("result = ic.curate_holdout()\nprint(result.summary())"),
            md("## Inspect"),
            code("n = ic.plot_records(result.records)\nassert n == len(result.records)\nprint(f'plotted all {n} "
                 "records')\nplt.show()"),
            md("## Write"),
            md("## Deformed targets of the main query\n\nNatural Sm (`elm_integral.DEFORMED_TARGETS`) is curated as "
               "every sigma_tot set (`ic.deformed_from_main`, the same steps as notebooks/elm/neutron_total.ipynb) "
               "and written here."),
            code("recs_m, bib_m, log_m = ic.deformed_from_main()\nresult.records += recs_m\nresult.bibtex.update(bib_m)\n"
                 "result.flagged += log_m\nprint(len(recs_m), 'records:', sorted({r.payload['target'] for r in recs_m}))"),
            code("recs = [r for r in result.records if r.payload['corpus'] == D.TEST_CORPUS]  # the switch: "
                 "OUT_OF_DOMAIN_TO_TEST['deformed']\n"
                 "if recs:\n    out = serialize.write_sector(serialize.evaluate(recs, D.TEST_CORPUS, 'neutron_total'), "
                 "corpus=D.TEST_CORPUS, sector='neutron_total', bibtex=result.bibtex)\n    print(f'wrote {len(recs)} records to {out}')\n"
                 "else:\n    print('deformed actinides routed to elm (written by notebooks/elm/neutron_total.ipynb)')\n"
                 "log = Path(spec.REPO_ROOT) / 'docs' / 'elm_integral'\nlog.mkdir(exist_ok=True)\n"
                 "(log / 'elm_test_neutron_total_log.json').write_text(json.dumps({k: getattr(result, k) for k in "
                 "('screened', 'excluded', 'dropped', 'repaired', 'flagged')}, indent=1) + '\\n')")]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--no-e-low-write-cut", action="store_true",
                    help="notebooks for the scratch E_low refresh build (elm_integral.E_LOW_WRITE_CUT = False)")
    setup = NO_E_LOW_WRITE_CUT if ap.parse_args().no_e_low_write_cut else ""
    nb = nbf.v4.new_notebook()
    nb.cells = holdout_cells(setup)
    nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
    (ROOT / "notebooks" / "elm_test").mkdir(exist_ok=True)
    nbf.write(nb, ROOT / "notebooks" / "elm_test" / "neutron_total.ipynb")
    for sector in INTRO:
        nb = nbf.v4.new_notebook()
        nb.cells = cells(sector, setup)
        nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
        path = ROOT / "notebooks" / ("elm_test" if sector == "proton_reaction_inverse" else "elm") / f"{sector}.ipynb"
        nbf.write(nb, path)
        print("wrote", path)


if __name__ == "__main__":
    main()
