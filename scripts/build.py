#!/usr/bin/env python3
"""Build corpora from EXFOR and write them to data/: the one entry point (the rebuild runs it).

    source scripts/setup_exfor_db.sh 2025
    uv run python scripts/build.py --corpus kduq chuq test elm elm_test elm_light

Corpora, in the order given:

    kduq, chuq, test  the tabulated corpora and their evaluated copies (scripts/curate_corpus.py;
                      --allow-unresolved passed on)
    elm               the ELM angular sectors (elastic_diff_xs, elastic_ay, charge_exchange), then the
                      angle-integrated sectors neutron_total and proton_reaction of ELM *and* ELM-light (one query
                      for both, nn_corpora.integral_curate; decisions in nn_corpora.decisions)
    elm_test          out of domain: proton_reaction_inverse, and neutron_total of the deformed targets
    elm_light         the ELM-light angular sectors (scripts/curate_elm_light.py)

elm and elm_light end with the shared normalisation of their angular records (nn_corpora.norm_groups).

``--sector`` limits elm / elm_test to the sectors named. After it: scripts/elm_integral_agreement.py,
scripts/talys_compound.py run/apply, scripts/curate_sm3.py,
scripts/build_manifests.py, scripts/check_chain.py (README, "Reproducing").

The windows of every system come from ``spec/windows.csv`` (nn_corpora.windows); a system with data and no row stops
the build. ``--no-window-write-cut``: the scratch build that refreshes that table (every integral point written down
to the floor; ``decisions.WINDOW_WRITE_CUT = False``). Never commit data built with it.

The notebooks (notebooks/elm*/) only read and plot what this writes.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from nn_corpora import decisions as D  # noqa: E402
from nn_corpora import elm, elm_curate, exclusions, integral_curate as ic, serialize, spec  # noqa: E402
from nn_corpora import norm_groups as ng  # noqa: E402

TABULATED = tuple(spec.TABULATED)  # kduq, chuq, test and any corpus registered since (docs/PIPELINE.md)
ELM_SECTORS = ("elastic_diff_xs", "elastic_ay", "charge_exchange", "neutron_total", "proton_reaction")
ELM_TEST_SECTORS = ("proton_reaction_inverse", "neutron_total")


def _write_angular(result, sector: str) -> None:
    print(result.summary())
    serialize.write_sector(serialize.evaluate(result.records, "elm", sector), corpus="elm", sector=sector,
                           bibtex=result.bibtex)
    print(f"wrote {len(result.records)} measurements to data/elm/{sector}/")


def elm_elastic_diff_xs() -> None:
    targets = spec.elm_targets()
    kw = dict(targets=targets, einc_range=spec.ELM_ELASTIC_EINC_RANGE, min_num_pts=spec.ELM_MIN_NUM_PTS)
    nn = elm_curate.query_elastic(projectile=spec.PROJECTILES["neutron"], quantities=("dXS/dA",), **kw)
    pp = elm_curate.query_elastic(projectile=spec.PROJECTILES["proton"], quantities=("dXS/dA", "dXS/dRuth"),
                                  split_quantities=True, **kw)
    result = elm_curate.ElmSectorResult(sector="elastic_diff_xs")
    elm_curate.repair_failed_parses(nn, ("dXS/dA",), result)
    elm_curate.repair_failed_parses(pp, ("dXS/dA", "dXS/dRuth"), result)
    result.read_sets(nn, "neutron")
    result.read_sets(pp, "proton")
    elm_curate.exclude_entries(nn, "dXS/dA", elm.EXCLUDED_NN, result, "elm.EXCLUDED_NN", "neutron")
    elm_curate.exclude_entries(pp, "dXS/dA", elm.EXCLUDED_PP_ABSOLUTE, result, "elm.EXCLUDED_PP_ABSOLUTE", "proton")
    elm_curate.exclude_entries(pp, "dXS/dRuth", elm.EXCLUDED_PP_RUTHERFORD, result, "elm.EXCLUDED_PP_RUTHERFORD",
                               "proton")
    # nn and pp are keyed by target: merged, the proton entries would shadow the neutron ones and skip any
    # correction aimed at a neutron entry
    for data in (nn, pp):
        elm_curate.apply_repairs(data, result)
    elm_curate.finalize(nn, "elastic_diff_xs", "neutron", result)
    elm_curate.finalize(pp, "elastic_diff_xs", "proton", result)
    elm_curate.drop_duplicate_records(result)
    _write_angular(result, "elastic_diff_xs")


def elm_elastic_ay() -> None:
    targets = spec.elm_targets()
    kw = dict(quantities=("Ay",), targets=targets, einc_range=spec.ELM_ELASTIC_EINC_RANGE,
              min_num_pts=spec.ELM_MIN_NUM_PTS)
    nn = elm_curate.query_elastic(projectile=spec.PROJECTILES["neutron"], **kw)
    pp = elm_curate.query_elastic(projectile=spec.PROJECTILES["proton"], **kw)
    result = elm_curate.ElmSectorResult(sector="elastic_ay")
    elm_curate.repair_failed_parses(nn, ("Ay",), result)
    elm_curate.repair_failed_parses(pp, ("Ay",), result)
    result.read_sets(nn, "neutron")
    result.read_sets(pp, "proton")
    # 48Ca: E0249 and O0032 are kept for Ay, though excluded from the cross sections, where they duplicate E0166
    elm_curate.exclude_entries(pp, "Ay", elm.EXCLUDED_PP_AY, result, "elm.EXCLUDED_PP_AY", "proton")
    elm_curate.finalize(nn, "elastic_ay", "neutron", result)
    elm_curate.finalize(pp, "elastic_ay", "proton", result)
    _write_angular(result, "elastic_ay")


def elm_charge_exchange() -> None:
    targets = spec.elm_pn_targets()
    pn = elm_curate.query_pn(targets, einc_range=spec.ELM_PN_EINC_RANGE, ias_window=spec.ELM_IAS_WINDOW)
    result = elm_curate.ElmSectorResult(sector="charge_exchange")
    elm_curate.repair_failed_parses(pn, ("dXS/dA",), result)
    readd = (
        ("O0178", [(48, 20), (208, 82), (120, 50), (90, 40)], None,
         "reports the analog state by analog-state number, not excitation energy"),
        ("D0049", [(208, 82), (118, 50), (120, 50), (90, 40)], "wide", elm.WIDE_IAS_WINDOW_ENTRIES["D0049"]),
        ("O0138", [(116, 50), (124, 50)], None, "reports asymmetric +/-ERR-T uncertainties"),
        ("O0090", [(208, 82), (120, 50)], None, elm.LAB_ANGLE_ENTRIES["O0090"]),
    )
    for entry, tgts, window, reason in readd:
        for target in tgts:
            if target not in pn:
                continue
            kw = dict(einc_range=spec.ELM_PN_EINC_RANGE, reason=reason)
            if window:
                ex = spec.ELM_EX_IAS[target]
                kw["ex_range"] = (ex - elm.WIDE_IAS_WINDOW, ex + elm.WIDE_IAS_WINDOW)
            else:
                kw["parsing_kwargs"] = elm.PARSE_RECIPES[entry].parsing_kwargs
            elm_curate.readd_entry(pn, target, entry, result, **kw)
    result.read_sets(pn, "proton")
    elm_curate.exclude_entries(pn, "dXS/dA", elm.EXCLUDED_PN, result, "elm.EXCLUDED_PN", "proton")
    elm_curate.drop_subentries(pn, "dXS/dA", elm.SUBENTRY_DROPS, result, "elm.SUBENTRY_DROPS", "proton")
    elm_curate.apply_repairs(pn, result)
    elm_curate.finalize(pn, "charge_exchange", "proton", result)
    elm_curate.drop_duplicate_records(result)
    _write_angular(result, "charge_exchange")


def integral(sector: str) -> None:
    """neutron_total / proton_reaction of elm and elm_light, or proton_reaction_inverse (elm_test): query, exclusions,
    error roles, pointer averages, composition, records (with the system's windows), selection, write. The data
    sets of the corpora this build does not write (the deformed targets elm_test writes) are accounted for by the
    elm_test build (exclusions.scoped)."""
    keep = {D.TEST_CORPUS} if sector == "proton_reaction_inverse" else {"elm", "elm_light"}
    with exclusions.scoped(keep, sector):
        _integral(sector)


def _integral(sector: str) -> None:
    result = ic.IntegralResult(sector)
    if sector == "proton_reaction_inverse":
        ic.query_inverse(result)
    else:
        ic.query_integral(sector, D.query_targets(), result)
    ic.apply_exclusions(result)
    ic.classify_errors(result)
    ic.split_runs(result)
    ic.average_pointers(result)
    ic.assign_composition(result)
    ic.apply_keep_lists(result)
    ic.to_records(result)
    result.flagged += ic.apply_selection(result.records)
    ic.drop_sparse_sets(result)
    print(result.summary())
    if sector == "neutron_total":
        recs_, bib_ = ic.deformed_in_domain()
        result.records += recs_
        result.bibtex.update(bib_)
    for corpus, recs in ic.records_by_corpus(result).items():
        if corpus == D.TEST_CORPUS and sector != "proton_reaction_inverse":
            print(f"{len(recs)} records routed to {corpus}: written by elm_test (ic.deformed_from_main)")
            continue
        if recs:
            bib = {e: b for e, b in result.bibtex.items()
                   if any(r.payload["EXFORAccessionNumber"][:5] == e for r in recs)}
            recs = serialize.evaluate(recs, corpus, sector)
            out = serialize.write_sector(recs, corpus=corpus, sector=sector, bibtex=bib)
            print(f"wrote {len(recs)} records to {out}")
            if sector == "neutron_total":
                print(f"wrote {ic.write_systematic_modes(recs, corpus)}")


def elm_test_neutron_total() -> None:
    """The deformed actinides (ic.curate_holdout) and the deformed targets of the main query (natural Sm)."""
    with exclusions.scoped({D.TEST_CORPUS}, "neutron_total"):
        _elm_test_neutron_total()


def _elm_test_neutron_total() -> None:
    result = ic.curate_holdout()
    print(result.summary())
    recs_m, bib_m, log_m = ic.deformed_from_main()
    result.records += recs_m
    result.bibtex.update(bib_m)
    result.flagged += log_m
    recs = [r for r in result.records if r.payload["corpus"] == D.TEST_CORPUS]  # OUT_OF_DOMAIN_TO_TEST['deformed']
    if recs:
        recs = serialize.evaluate(recs, D.TEST_CORPUS, "neutron_total")
        out = serialize.write_sector(recs, corpus=D.TEST_CORPUS, sector="neutron_total", bibtex=result.bibtex)
        print(f"wrote {len(recs)} records to {out}")
        print(f"wrote {ic.write_systematic_modes(recs, D.TEST_CORPUS)}")
    else:
        print("deformed actinides routed to elm (written by the elm neutron_total build)")


ELM = {"elastic_diff_xs": elm_elastic_diff_xs, "elastic_ay": elm_elastic_ay, "charge_exchange": elm_charge_exchange,
       "neutron_total": lambda: integral("neutron_total"), "proton_reaction": lambda: integral("proton_reaction")}
ELM_TEST = {"proton_reaction_inverse": lambda: integral("proton_reaction_inverse"),
            "neutron_total": elm_test_neutron_total}


def steps(corpus: str, args) -> list:
    """(name, callable) of a corpus's build, in order."""
    def script(name, argv):
        def run():
            module = __import__(name)
            sys.argv = [f"{name}.py", *argv]
            module.main()
        return run

    if corpus in TABULATED:
        return [(corpus, script("curate_corpus", [corpus] + (["--allow-unresolved"] if args.allow_unresolved else [])))]
    if corpus == "elm_light":
        return [(corpus, script("curate_elm_light", [])), (f"{corpus}/norm_groups", lambda: norm_groups(corpus))]
    table = ELM if corpus == "elm" else ELM_TEST
    out = [(f"{corpus}/{sector}", run) for sector, run in table.items() if not args.sector or sector in args.sector]
    if corpus == "elm" and (not args.sector or set(args.sector) & set(ng.SECTORS)):
        out.append((f"{corpus}/norm_groups", lambda: norm_groups(corpus)))
    return out


def norm_groups(corpus: str) -> None:
    """The shared normalisation of the corpus's angular records (nn_corpora.norm_groups), after its angular sectors."""
    print(ng.apply(spec.DATA_DIR, corpus))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", nargs="+", required=True, choices=(*TABULATED, "elm", "elm_test", "elm_light"))
    ap.add_argument("--sector", nargs="*", help="elm / elm_test: only these sectors")
    ap.add_argument("--allow-unresolved", action="store_true", help="tabulated corpora: write unresolved rows")
    ap.add_argument("--no-window-write-cut", action="store_true",
                    help="scratch window refresh build: every integral point to the floor (never commit)")
    args = ap.parse_args()
    if args.no_window_write_cut:
        D.WINDOW_WRITE_CUT = False
    failed = []
    for corpus in args.corpus:
        for name, run in steps(corpus, args):
            print(f"== {name}", flush=True)
            try:
                run()
            except (Exception, SystemExit) as e:  # noqa: BLE001  (a failed step does not stop the others)
                print(f"FAILED {name}: {type(e).__name__}: {e}", flush=True)
                failed.append(name)
    if failed:
        raise SystemExit(f"failed: {', '.join(failed)}")


if __name__ == "__main__":
    main()
