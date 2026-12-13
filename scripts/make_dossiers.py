#!/usr/bin/env python3
"""System dossiers (nn_corpora.review.dossier): write the notebooks, or execute them and export HTML.

    python scripts/make_dossiers.py write [--corpus elm elm_light elm_test]
        notebooks/review/<corpus>/<stem>.ipynb for every system, and <corpus>/_overview.ipynb (unexecuted; committed)
    python scripts/make_dossiers.py list [--corpus ...]
        the execution tasks, one per line (index corpus stem)
    python scripts/make_dossiers.py run --task I [--out DIR]   or   run --system elm Ca_40 [--out DIR]
        execute one notebook into DIR/<corpus>/<stem>.ipynb and .html (default $NN_DOSSIER_OUT, else build/dossiers;
        never committed)

Run ``run`` in the review environment (scripts/review_py.sh) with the EXFOR database (trace replays);
``scripts/dossiers.slurm`` runs every system as a slurm array.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora.review import common as R  # noqa: E402

CORPORA = ("elm", "elm_light", "elm_test")
NB_DIR = ROOT / "notebooks" / "review"
OUT = Path(os.environ.get("NN_DOSSIER_OUT", ROOT / "build" / "dossiers"))


def systems(corpora) -> list[tuple[str, str]]:
    out = []
    for c in corpora:
        out += [(c, s) for s in R.targets(c)]
        out.append((c, "_overview"))
    return out


def write(corpora) -> None:
    import nbformat

    from nn_corpora.review import dossier

    n = 0
    for c, s in systems(corpora):
        nb = dossier.overview_notebook(c) if s == "_overview" else dossier.notebook(c, s)
        p = NB_DIR / c / f"{s}.ipynb"
        p.parent.mkdir(parents=True, exist_ok=True)
        nbformat.write(nb, p)
        n += 1
    print(f"wrote {n} notebooks under {NB_DIR}")


def run(corpus: str, stem: str, out: Path) -> int:
    import nbformat
    from nbconvert import HTMLExporter
    from nbconvert.preprocessors import CellExecutionError, ExecutePreprocessor

    src = NB_DIR / corpus / f"{stem}.ipynb"
    nb = nbformat.read(src, as_version=4)
    (out / corpus).mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    status = 0
    try:
        ExecutePreprocessor(timeout=4 * 3600, kernel_name="python3").preprocess(nb, {"metadata": {"path": str(ROOT)}})
    except CellExecutionError as exc:
        status = 1
        print(f"FAILED {corpus}/{stem}: {str(exc)[-2000:]}", flush=True)
    nbformat.write(nb, out / corpus / f"{stem}.ipynb")
    html, _ = HTMLExporter().from_notebook_node(nb)
    (out / corpus / f"{stem}.html").write_text(html)
    print(f"{'ok' if status == 0 else 'FAILED'} {corpus}/{stem} {time.time() - t0:.0f} s -> "
          f"{out / corpus / (stem + '.html')}", flush=True)
    return status


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("write", "list", "run"))
    ap.add_argument("--corpus", nargs="+", default=list(CORPORA))
    ap.add_argument("--task", type=int)
    ap.add_argument("--system", nargs=2, metavar=("CORPUS", "STEM"))
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args(argv)
    if a.cmd == "write":
        write(a.corpus)
        return 0
    S = systems(a.corpus)
    if a.cmd == "list":
        for i, (c, s) in enumerate(S):
            print(i, c, s)
        return 0
    c, s = tuple(a.system) if a.system else S[a.task]
    return run(c, s, a.out)


if __name__ == "__main__":
    sys.exit(main())
