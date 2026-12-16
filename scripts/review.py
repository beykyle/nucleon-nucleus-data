#!/usr/bin/env python3
"""Per-system review: collect the review items of a build and write the system dossiers and the index
(nn_corpora.review.items, .producers, .page).

    python scripts/review.py --corpus elm --system Pb_208 [--build DIR] [--out DIR] [--levels decide,look]
                             [--inputs FILE] [--consistency DIR] [--no-kd] [--no-traces]
    python scripts/review.py --all [--dossiers] [--build DIR] [--out DIR] [--inputs FILE] [--consistency DIR]
    python scripts/review.py --merge-verdicts CSV [CSV ...] [--log docs/curation/review_log.md]

``--build``: a directory holding ``data/`` and ``spec/`` (default: this checkout; a partial or full rebuild works the
same). ``--out``: where the review goes (default ``build/review``; never ``data/``): ``review_items.json`` (every item
of every system of the build), ``review_items.md`` (the items as a markdown index, one section per producer),
``index.html``, ``systematics.html`` (the correlated systematics of the sigma_tot records, with
worked examples from the build), and per system ``<corpus>/<stem>.html`` with its figures and traces under ``<corpus>/<stem>/`` and
``<corpus>/<stem>_verdicts.csv``. ``--inputs``: a YAML mapping of the producers' inputs outside the build (``notes``,
``census``; relative paths from the file's directory). ``--consistency``: the consistency report's output directory
(``<corpus>/<sector>/summary.json`` and ``<corpus>/<sector>.html``): each system page links its section and shows
its sigma_tot keep list.
``--levels``: the item levels a dossier shows (default all). ``--all``: the items and the index (with
``--dossiers`` every system's dossier as well). ``--merge-verdicts``: merge filled verdict CSVs into the review log.

Run it in the review environment with the EXFOR database (``scripts/review_py.sh``: the ``preliminary`` producer reads
the BIB, traces replay from EXFOR, KD03 needs jitr unless ``--no-kd``).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nn_corpora.review import items as I  # noqa: E402
from nn_corpora.review import page as PG  # noqa: E402
from nn_corpora.review import systematics as S  # noqa: E402

INPUTS = ("notes", "census")


def read_inputs(path: Path | None) -> dict:
    if path is None:
        return {}
    import yaml

    doc = yaml.safe_load(path.read_text()) or {}
    bad = set(doc) - set(INPUTS)
    if bad:
        raise SystemExit(f"{path}: unknown inputs {sorted(bad)} (known: {', '.join(INPUTS)})")
    return {k: (path.parent / v).resolve() for k, v in doc.items() if v}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--corpus")
    ap.add_argument("--system", nargs="+", help="target file stems (Pb_208 Pb_0)")
    ap.add_argument("--all", action="store_true", help="the items of every system and the index")
    ap.add_argument("--dossiers", action="store_true", help="with --all: every system's dossier too")
    ap.add_argument("--build", type=Path, default=ROOT)
    ap.add_argument("--out", type=Path, default=ROOT / "build" / "review")
    ap.add_argument("--inputs", type=Path)
    ap.add_argument("--levels", default=",".join(I.LEVELS))
    ap.add_argument("--consistency", type=Path, help="the consistency report's output directory")
    ap.add_argument("--no-kd", action="store_true", help="no KD03 curves")
    ap.add_argument("--no-traces", action="store_true", help="no trace pages")
    ap.add_argument("--merge-verdicts", nargs="+", type=Path, metavar="CSV")
    ap.add_argument("--log", type=Path, default=ROOT / "docs" / "curation" / "review_log.md")
    a = ap.parse_args(argv)

    if a.merge_verdicts:
        n = PG.merge_verdicts(a.merge_verdicts, a.log)
        print(f"merged {n} verdicts into {a.log}")
        return 0
    if not a.all and not (a.corpus and a.system):
        ap.error("give --corpus and --system, or --all")
    out = a.out.resolve()
    if out.is_relative_to((a.build / "data").resolve()):
        raise SystemExit("--out: the review is not part of data/")
    levels = tuple(x for x in a.levels.split(",") if x)
    if set(levels) - set(I.LEVELS):
        ap.error(f"--levels: {', '.join(I.LEVELS)}")

    ctx = I.Context(a.build, None, read_inputs(a.inputs))
    items = I.collect(ctx)
    I.write(items, out / "review_items.json", a.build)
    (out / "review_items.md").write_text(I.markdown(items, f"Review items: {a.build}"))
    for w in ctx.warnings:
        print("WARNING:", w)
    c = I.counts(items)
    print(f"{len(items)} items {c['by_level']} -> {out / 'review_items.json'}")
    for src, n in c["by_source"].items():
        print(f"  {src}: {n}")

    systems = ctx.all_systems if (a.all and a.dossiers) else [(a.corpus, s) for s in a.system or []]
    for corpus, stem in systems:
        page = PG.Dossier(ctx, corpus, stem, items, out, levels, compute_kd=not a.no_kd,
                          traces=not a.no_traces, consistency=a.consistency).write()
        print(f"wrote {page}", flush=True)
    print(f"wrote {S.write_page(ctx.data, out)}")
    print(f"wrote {PG.index(ctx, items, out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
