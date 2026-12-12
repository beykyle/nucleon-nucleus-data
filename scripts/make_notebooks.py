#!/usr/bin/env python3
"""Write the ELM-family notebooks (notebooks/<corpus>/<sector>.ipynb for elm, elm_light, elm_test): views that read
the written data and plot it. They never build data; scripts/build.py does. Run one with

    uv run jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 notebooks/elm/<sector>.ipynb

Each shows the sector's records by curation status, the curation log of the angle-integrated sectors
(docs/elm_integral/<sector>_log.json), and every record, one figure per target (plotting.record_figures).
Regenerating overwrites hand edits.
"""
import json
from pathlib import Path

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]

SECTORS = {
    "elm": ("elastic_diff_xs", "elastic_ay", "charge_exchange", "neutron_total", "proton_reaction"),
    "elm_light": ("elastic_diff_xs", "elastic_ay", "charge_exchange", "neutron_total", "proton_reaction"),
    "elm_test": ("neutron_total", "proton_reaction_inverse"),
}
TITLE = {
    "elastic_diff_xs": "elastic differential cross sections ((n,n) dsigma/dOmega, (p,p) ratio to Rutherford)",
    "elastic_ay": "elastic analysing powers",
    "charge_exchange": "(p,n) charge exchange to the isobaric analog state",
    "neutron_total": "neutron total cross sections",
    "proton_reaction": "proton reaction cross sections",
    "proton_reaction_inverse": "proton reaction cross sections in inverse kinematics (out of domain)",
}
WHERE = {
    "elm": "the ELM angular sectors are curated by `scripts/build.py --corpus elm` (decisions in `nn_corpora.elm`); "
           "the angle-integrated sectors of ELM and ELM-light together, by the same command "
           "(`nn_corpora.integral_curate`, decisions in `nn_corpora.decisions`)",
    "elm_light": "the angular sectors are curated by `scripts/build.py --corpus elm_light` "
                 "(`scripts/curate_elm_light.py`, decisions in `nn_corpora.elm_light`); the angle-integrated sectors "
                 "with ELM's, by `scripts/build.py --corpus elm`",
    "elm_test": "curated by `scripts/build.py --corpus elm_test` (`nn_corpora.integral_curate`, decisions in "
                "`nn_corpora.decisions`); out of the model's domain, `data/elm_test/README.md`",
}


def log_name(corpus: str, sector: str) -> str | None:
    if sector not in ("neutron_total", "proton_reaction", "proton_reaction_inverse"):
        return None
    return "elm_test_neutron_total" if (corpus, sector) == ("elm_test", "neutron_total") else sector


def cells(corpus: str, sector: str) -> list:
    md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
    out = [md(f"# {corpus}: {TITLE[sector]}\n\nA view of `data/{corpus}/{sector}`: it reads the written records and "
              f"plots them, and builds nothing. The data: {WHERE[corpus]}. Record schema: `docs/RECORD_SCHEMA.md`."),
           code("%matplotlib inline\nimport json\nfrom collections import Counter\n\nfrom matplotlib import pyplot as plt\n\n"
                "from nn_corpora import plotting, spec\n\n"
                f"records = plotting.load_records(spec.DATA_DIR / {corpus!r} / {sector!r})\n"
                "print(len(records), 'records,', sum(len(r['data']['x']) for r in records), 'points')\n"
                "print(Counter(r['curation']['status'] for r in records if 'curation' in r))")]
    log = log_name(corpus, sector)
    if log:
        out += [md("## Curation log\n\nWhat the build screened, excluded, dropped, repaired and flagged "
                   f"(`docs/elm_integral/{log}_log.json`, shared by ELM and ELM-light)."),
                code(f"log = json.loads((spec.REPO_ROOT / 'docs' / 'elm_integral' / '{log}_log.json').read_text())\n"
                     "for k, v in log.items():\n    print(f'== {k}: {len(v)}')\n    for line in v:\n        print('  ', line)")]
    out += [md("## Records\n\nEvery record, one figure per target and projectile."),
            code("n = 0\nfor fig, chunk in plotting.record_figures(records):\n    n += len(chunk)\n    plt.show()\n"
                 "assert n == len(records), (n, len(records))")]
    return out


def main() -> None:
    for corpus, sectors in SECTORS.items():
        for sector in sectors:
            nb = nbf.v4.new_notebook()
            nb.cells = cells(corpus, sector)
            nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
            path = ROOT / "notebooks" / corpus / f"{sector}.ipynb"
            path.parent.mkdir(parents=True, exist_ok=True)
            nbf.write(nb, path)
            print("wrote", path.relative_to(ROOT))


if __name__ == "__main__":
    main()
