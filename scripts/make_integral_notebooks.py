#!/usr/bin/env python3
"""Write the three angle-integrated ELM notebooks (notebooks/elm/{neutron_total,proton_reaction,
proton_reaction_inverse}.ipynb) with one structure; execute them with

    source scripts/setup_exfor_db.sh 2025
    uv run jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 notebooks/elm/<name>.ipynb

then build the agreement report: ``uv run python scripts/elm_integral_agreement.py``. Regenerating overwrites hand
edits; the judgements live in src/nn_corpora/elm_integral.py, not in the notebooks.
"""
from pathlib import Path

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]

INTRO = {
    "neutron_total": """# ELM and ELM-light: neutron total cross sections

$\\sigma_\\mathrm{tot}(n)$ on every ELM (Z >= 20) and ELM-light (Z <= 18) target and their natural elements, curated
from scratch from an EXFOR query (stage-4 item D-5; design `docs/ELM_INTEGRAL_CURATION_DESIGN.md`), replacing
`scripts/curate_elm_integral.py` and the integral path of `scripts/curate_elm_light.py`. The judgements are data in
`src/nn_corpora/elm_integral.py`, each with its reason; this notebook applies them in order and shows every one.

Energies: up to 300 MeV (calibration windows stay at 200 MeV until the D-6 checks); down to the lowest energy where
the data can be energy-averaged. Points below a target's resolved-resonance limit (isolated resonances) are not
written (decision 3); the limit is proposed from the data below (`fluctuation.boundary`) and recorded in
`elm_integral.RESOLVED_MAX_MEV`. Above it the resonances are smoothed by the calibration's Lorentz average and their
residual fluctuation is an uncertainty (`nn_corpora.fluctuation`), not a reason to drop data.""",
    "proton_reaction": """# ELM and ELM-light: proton reaction cross sections

$\\sigma_R(p)$ (EXFOR P,NON, P,R, P,ABS, P,INT) on every ELM and ELM-light target and their natural elements, curated
from scratch from an EXFOR query (stage-4 item D-5; design `docs/ELM_INTEGRAL_CURATION_DESIGN.md`), replacing
`scripts/curate_elm_integral.py` (and its hand-added `ELM_ADDED_ROWS`: Carlson 48Ca C0462004 now comes in through the
query). Up to 300 MeV. Compound elastic for `proton_reaction_direct`: `scripts/talys_compound.py` (TALYS below
50 MeV for stable isotopes, CE = 0 above, decision 10).""",
    "proton_reaction_inverse": """# ELM and ELM-light: proton reaction cross sections in inverse kinematics

$\\sigma_R(p)$ measured with a rare-isotope beam on a hydrogen target (decision 1): de Vismes et al. (GANIL, O1011),
the RIKEN/HIMAC B, Be, C, Li, Ne, F sets and 136Xe at 168 MeV/u. A separate sector, `proton_reaction_inverse`,
hold-out / extrapolation by default. Each record keeps the beam energy per nucleon (`data.energy_per_nucleon`) and
uses the equal-velocity proton energy on the nucleus at rest as `x`; `measured_quantity` says whether the code is a
reaction (sigma_R) or an interaction (sigma_I) cross section. Up to 300 MeV per nucleon.""",
}


def cells(sector: str) -> list:
    md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
    inverse = sector == "proton_reaction_inverse"
    out = [md(INTRO[sector]),
           code("%matplotlib inline\nimport json\nfrom collections import Counter\nfrom pathlib import Path\n\n"
                "import numpy as np\nfrom matplotlib import pyplot as plt\n\n"
                "from nn_corpora import elm_integral as D\nfrom nn_corpora import fluctuation, integral_curate as ic, "
                "serialize, spec\n\n"
                f"SECTOR = {sector!r}\nresult = ic.IntegralResult(SECTOR)")]
    if inverse:
        out += [md("## Query\n\nEvery heavy beam (A >= 9) on 1-H-1 / natural H in the EXFOR index; the entries of "
                   "`elm_integral.INVERSE_ENTRIES` are read, the rest screened with the reason (TCC charge-changing, "
                   "WID, out of scope)."),
                code("ic.query_inverse(result)\nprint(len(result.sets), 'data sets read')\n"
                     "print(Counter(why.split(':')[0] for _, _, why in result.screened).most_common())")]
    else:
        out += [md("## Targets\n\nEvery isotope of `spec.BETA2_BY_TARGET` (the beta2-excluded 42/44Ca too, to record "
                   "them) and of `spec.ELM_LIGHT_TARGETS`, and each natural element."),
                code("targets = D.query_targets()\nfor t, role in sorted(targets.items(), key=lambda kv: (kv[0][1], "
                     "kv[0][0])):\n    print(f'  {serialize.target_filename(t):8s} {role}')"),
                md("## Query\n\nEXFOR index rows for the sector's reaction codes on each target, then each data set "
                   "(subentry, pointer) from x4i3 with every data-error column. Screened rows (other quantities, "
                   "compound targets, other processes, unreadable) are listed with their reasons."),
                code("ic.query_integral(SECTOR, targets, result)\nprint(len(result.sets), 'data sets read')\n"
                     "print(Counter(why.split(':')[0] for _, _, why in result.screened).most_common())")]
    out += [code("for key, t, why in result.screened:\n    print(f'  {key:12s} {t:8s} {why}')"),
            md("## Exclusions\n\n`elm_integral.EXCLUDED` (withheld Finlay sets, Dyumin 40585, the SiO2 set 10377008, "
               "the teflon 19F set) and targets the ELM evaluation excludes (beta2, 148Sm)."),
            code("ic.apply_exclusions(result)\nprint('\\n'.join(result.excluded) or 'none')"),
            md("## Errors\n\nEvery error column gets a role (stat, sys_point, total, norm, norm_component, component, "
               "reader) from its label and the ERR-ANALYS text, with the overrides of `elm_integral.ERROR_ROLES`. "
               "Normalisation: the authors' (`AUTHOR_NORM`, or a number stated in ERR-ANALYS), else EXFOR's constant "
               "columns, else 5 %. Sets resting on a reader error alone, or with no uncertainty, are dropped."),
            code("ic.classify_errors(result)\nprint('\\n'.join(result.dropped) or 'nothing dropped')\n"
                 "print(Counter(s.norm_err_source.split(':')[0].split(' (')[0] for s in result.sets))\n"
                 "for s in result.sets:\n    if not s.norm_err_source.startswith('default'):\n"
                 "        print(f'  {s.key:12s} {100 * s.norm_err:5.2f} %  {s.norm_err_source[:110]}')"),
            md("## Pointers measured on several samples (decision 2)"),
            code("ic.average_pointers(result)\nprint('\\n'.join(result.repaired) or 'none')"),
            md("## Composition (D-8, decision 7)\n\nFrom EXFOR SAMPLE (ENR= codes, enrichment text, 'natural'), or "
               "natural abundances. Natural light elements >= 90 % are written under the dominant isotope with "
               "`natural_target` (as before); other natural samples keep A = 0. `unknown` is kept and flagged; "
               "calibrations exclude it by default."),
            code("ic.assign_composition(result)\nprint(Counter(s.composition['kind'] for s in result.sets))\n"
                 "print('\\n'.join(result.flagged) or 'no flags')")]
    if sector == "neutron_total":
        out += [md("## Resolved-resonance limits (decision 3)\n\nPer file target, `fluctuation.boundary`: the "
                   "highest energy at which the unaveraged points scatter about a smooth local reference by more "
                   "than 30 % beyond statistics (isolated resonances), with I = 0.05 E. These proposals were "
                   "reviewed into `elm_integral.RESOLVED_MAX_MEV` (shown beside them); the points below are not "
                   "written."),
                code("by = {}\nfor s in result.sets:\n    by.setdefault(tuple(s.file_target), []).append(s)\n"
                     "for t, ss in sorted(by.items(), key=lambda kv: (kv[0][1], kv[0][0])):\n"
                     "    lim, why = fluctuation.boundary([(s.key, s.x, s.y, s.y_err) for s in ss])\n"
                     "    used = D.RESOLVED_MAX_MEV.get(t, (None, ''))[0]\n"
                     "    print(f'{serialize.target_filename(t):8s} proposed {lim if lim is None else round(lim, 4)!s:>8} "
                     "MeV  used {used!s:>8}  {why}')")]
    out += [md("## Records\n\nUnits b, lab MeV" + (" (equal-velocity proton energy)" if inverse else "")
               + ", sorted, energy window, point cuts" + (", regions" if sector == "neutron_total" else "")
               + ", normalisation groups."),
            code("ic.to_records(result)\nprint(result.summary())")]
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
            md("## Write\n\nThrough `serialize.write_sector` (the ELM evaluation: excluded targets, 2 % floor), one "
               "corpus at a time; the curation log goes to `docs/elm_integral/` for the agreement report."),
            code("for corpus, recs in ic.records_by_corpus(result).items():\n"
                 "    if recs:\n"
                 "        bib = {e: b for e, b in result.bibtex.items() if any(r.payload['EXFORAccessionNumber'][:5] == e "
                 "for r in recs)}\n"
                 "        out = serialize.write_sector(recs, corpus=corpus, sector=SECTOR, bibtex=bib)\n"
                 "        print(f'wrote {len(recs)} records to {out}')\n"
                 "log = Path(spec.REPO_ROOT) / 'docs' / 'elm_integral'\nlog.mkdir(exist_ok=True)\n"
                 "(log / f'{SECTOR}_log.json').write_text(json.dumps({k: getattr(result, k) for k in ('screened', "
                 "'excluded', 'dropped', 'repaired', 'flagged')}, indent=1) + '\\n')")]
    return out


def main() -> None:
    for sector in INTRO:
        nb = nbf.v4.new_notebook()
        nb.cells = cells(sector)
        nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
        path = ROOT / "notebooks" / "elm" / f"{sector}.ipynb"
        nbf.write(nb, path)
        print("wrote", path)


if __name__ == "__main__":
    main()
