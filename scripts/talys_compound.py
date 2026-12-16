#!/usr/bin/env python3
"""Compound-elastic corrections from TALYS for a curated corpus sector.

The optical model describes the direct (shape) elastic scattering; measured elastic cross sections also contain
compound-nucleus elastic scattering (CE), which matters at low energy and back angles. This script computes CE with
TALYS (the git submodule external/talys) and writes a "direct-only" copy of a sector, which calibrations use:

    elastic angular data:      direct = measured - CE(theta)
    proton reaction (nonelastic) cross sections:   sigma_R(OM) = sigma_nonel + sigma_CE   (CE is part of the OM
                                                   absorption, but not of the measured nonelastic cross section)
    neutron total cross sections: no correction (sigma_tot = sigma_SE + sigma_R(OM) already contains CE)

Usage::

    uv run python scripts/talys_compound.py build                       # init the submodule, compile, smoke test
    uv run python scripts/talys_compound.py run --sector elastic_diff_xs [--targets Ca_40 ...] [--workers 8]
    uv run python scripts/talys_compound.py apply --sector elastic_diff_xs

    # a separate corrected corpus (same sector names), e.g. kduq_evaluated -> kduq_evaluated_direct
    uv run python scripts/talys_compound.py run   --corpus kduq_evaluated --sector neutron_elastic
    uv run python scripts/talys_compound.py apply --corpus kduq_evaluated --sector neutron_elastic \\
        --out-corpus kduq_evaluated_direct
    uv run python scripts/talys_compound.py copy  --corpus kduq_evaluated --sector neutron_total \\
        --out-corpus kduq_evaluated_direct

``run`` writes TALYS's parsed results per system (projectile, target) to compound_elastic/<corpus>/<sector>/<proj>_<Target>/:
angular.csv (E, angle_cm, xs, direct, compound, ratio_rutherford) and integral.csv (E, compound_elastic,
shape_elastic, reaction, total, nonelastic), plus talys.inp and meta.json (TALYS commit, settings). Raw TALYS output
stays in a scratch directory. ``apply`` reads those and writes data/<corpus>/<sector>_direct/ (same file layout and
records, with data.y the direct-only value and y_err = sqrt(y_err^2 + (CE_UNCERTAINTY * CE)^2), an AddModel step
holding the compound elastic and the measured errors (``chain.measured``, ``chain.compound_elastic``), and
data.ce_fraction (CE / measured), data.talys_model (TALYS's elastic or sigma_R at the data points),
data.ce_fraction_model (CE / talys_model) and data.compound_uncertainty).

TALYS settings: defaults, plus ``outangle y`` and ``fileelastic y`` (elastic angular distributions with the compound
part angle-dependent from Hauser-Feshbach Legendre coefficients, up to 50 MeV; isotropic above) and, for protons,
``cpang y`` (angle-dependent compound elastic for charged particles).
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from nn_corpora import decisions, exclusions, serialize, spec  # noqa: E402
from nn_corpora.chain import AddModel, apply_to_payload  # noqa: E402

#: the TALYS checkout (git submodule); NN_TALYS_DIR points at a built one elsewhere, e.g. another worktree's
TALYS = Path(os.environ.get("NN_TALYS_DIR", REPO_ROOT / "external" / "talys"))
CACHE = REPO_ROOT / "compound_elastic"  # parsed TALYS results, outside data/ (not corpus records)
CE_UNCERTAINTY = 0.30  # fractional uncertainty of the TALYS compound elastic, added in quadrature
#: proton reaction cross sections: compound elastic set to 0 above this energy, TALYS not run there (decision 10, Kyle
#: 12-09). From the TALYS runs in compound_elastic/{elm,elm_light}/proton_reaction (commit 7629373), the largest
#: CE / sigma_R at 50 MeV is 1.3e-5 (12C), 7.5e-7 (16O), <= 1e-8 for A >= 20 and ~1e-10 for Ca-Pb: negligible.
CE_ZERO_ABOVE_MEV = 50.0
PROJ = {"neutron": ("n", "nn"), "proton": ("p", "pp")}
SMOKE = Path(os.environ.get("JITR_TALYS_REGRESSION", Path.home() / "jitr-jax-core/tests/regression/talys"))


# -- build ----------------------------------------------------------------------------------------------------------
def talys_bin() -> Path:
    return TALYS / "bin" / "talys"


def talys_env() -> dict:
    env = dict(os.environ)
    env["TALYS_DIR"] = str(TALYS) + "/"
    env["PATH"] = f"{TALYS / 'bin'}:{env.get('PATH', '')}"
    return env


def build(args) -> None:
    if not (TALYS / "source").exists():
        subprocess.run(["git", "submodule", "update", "--init", "--depth", "1", "external/talys"], cwd=REPO_ROOT,
                       check=True)
    if not talys_bin().exists() or args.rebuild:
        fc = os.environ.get("FC", "gfortran")
        (TALYS / "bin").mkdir(exist_ok=True)
        subprocess.run(["make", f"FC={fc}"], cwd=TALYS / "source", check=True)
    if not (TALYS / "structure" / "abundance" / "H.abun").exists():
        raise SystemExit(f"TALYS structure database missing under {TALYS / 'structure'}")
    print(f"TALYS binary {talys_bin()} (commit {talys_commit()})")
    smoke_test()


def talys_commit() -> str:
    r = subprocess.run(["git", "-C", str(TALYS), "rev-parse", "HEAD"], capture_output=True, text=True)
    return r.stdout.strip()


def talys_version() -> str:
    """The release the TALYS source names (``TALYS-2.26``), or "" if the source does not name one."""
    src = TALYS / "source" / "mainout.f90"
    m = re.search(r"TALYS-[0-9][0-9.]*[0-9]", src.read_text(errors="replace")) if src.exists() else None
    return m.group(0) if m else ""


#: the input keywords that set up a run (the rest of talys.inp is its settings)
_RUN_KEYWORDS = ("projectile", "element", "mass", "energy")


def model_text(meta: dict) -> str:
    """The model of a compound-elastic step: the TALYS release and commit, and the input settings of the run."""
    commit = str(meta.get("talys_commit") or "")[:7]
    version = meta.get("talys_version") or (talys_version() if commit and talys_commit().startswith(commit) else "")
    name = " ".join(x for x in (version or "TALYS", f"(commit {commit})" if commit else "") if x)
    settings = [ln for ln in meta.get("settings", []) if ln.split()[:1] and ln.split()[0] not in _RUN_KEYWORDS]
    return (f"{name} compound elastic; input: default settings"
            + (" plus " + ", ".join(f"'{x}'" for x in settings) if settings else ""))


def smoke_test() -> None:
    """n + 120Sn at 10 MeV with the JLM potential (jitr regression case T1): Direct within 10 % of the stored one."""
    inp = SMOKE / "inputs" / "T1_jlm_elastic.inp"
    ref = SMOKE / "reference" / "T1_jlm_elastic.csv"
    if not inp.exists():
        print(f"smoke test skipped: {inp} not found (set JITR_TALYS_REGRESSION)")
        return
    with tempfile.TemporaryDirectory() as d:
        for f in inp.parent.glob("T1_jlm_elastic.*"):
            shutil.copy(f, d)
        subprocess.run(f"{talys_bin()} < T1_jlm_elastic.inp > talys.out", shell=True, cwd=d, env=talys_env(),
                       check=True)
        ang = parse_table(Path(d) / "nn0010.000ang.L00")
    lines = [l for l in ref.read_text().splitlines() if l.strip() and not l.startswith("#")][1:]  # comments, header
    r = np.loadtxt(lines, delimiter=",", ndmin=2)
    direct = np.interp(r[:, 0], ang["angle"], ang["direct"])
    dev = np.max(np.abs(direct / r[:, 1] - 1))
    print(f"smoke test (jitr T1, n+120Sn 10 MeV JLM): max |Direct/reference - 1| = {dev:.3g}")
    if dev > 0.10:
        raise SystemExit("smoke test FAILED")


# -- TALYS output parsing ---------------------------------------------------------------------------------------------
def parse_table(path: Path) -> dict[str, np.ndarray]:
    """A TALYS YANDF table: the '##' header line names the columns; numeric rows follow."""
    names, rows = None, []
    for line in path.read_text().splitlines():
        s = line.strip()
        if s.startswith("##") and names is None:
            names = [n.lower() for n in s.lstrip("#").split()]
            continue
        if names is None or not s or s.startswith("#"):
            continue
        try:
            rows.append([float(v) for v in s.split()])
        except ValueError:
            continue
    if names is None:
        raise ValueError(f"{path}: no column header")
    a = np.array(rows)
    key = {"angle": "angle", "xs": "xs", "direct": "direct", "compound": "compound", "xs/rutherford": "ratio_rutherford"}
    if "angle" in names:
        return {key.get(n, n): a[:, i] for i, n in enumerate(names[: a.shape[1]])}
    return {n: a[:, i] for i, n in enumerate(names[: a.shape[1]])}


def parse_all_tot(path: Path) -> dict[str, np.ndarray]:
    """all.tot: E, Non-elastic, Elastic, Total, Compound_elast., Shape_elastic, Reaction, ... (mb)."""
    t = parse_table(path)
    cols = list(t)
    want = {"e": 0, "nonelastic": 1, "elastic": 2, "total": 3, "compound_elastic": 4, "shape_elastic": 5, "reaction": 6}
    return {k: t[cols[i]] for k, i in want.items()}


# -- run ------------------------------------------------------------------------------------------------------------
def energy_tag(E: float) -> str:
    return f"{int(E):04d}.{round((E - int(E)) * 1000):03d}"


def systems(corpus: str, sector: str, targets=None) -> dict:
    """{(projectile, target file stem): sorted energies} for the angular records of a corpus sector."""
    out = {}
    for path in sorted((spec.DATA_DIR / corpus / sector).glob("*.json")):
        if targets and path.stem not in targets:
            continue
        for rec in json.loads(path.read_text()):
            if "energy" in rec:
                Es = [float(rec["energy"])]
            else:  # energy distributions: their x
                Es = [float(e) for e in rec["data"]["x"]]
            if sector.startswith("proton_reaction"):
                Es = [e for e in Es if e <= CE_ZERO_ABOVE_MEV]  # CE = 0 above (decision 10)
            if not Es:
                continue
            out.setdefault((rec["projectile"], path.stem), set()).update(round(e, 3) for e in Es if e > 0)
    return {k: sorted(v) for k, v in out.items()}


def talys_input(projectile: str, stem: str, angular: bool) -> str:
    sym, A = stem.split("_")
    p = PROJ[projectile][0]
    lines = [f"projectile {p}", f"element {sym.lower()}", f"mass {int(A)}", "energy energies", "filetotal y"]
    if angular:
        lines += ["outangle y", "fileelastic y"] + (["cpang y"] if p == "p" else [])
    return "\n".join(lines) + "\n"


def talys_dir(corpus: str, sector: str, proj: str, stem: str) -> Path:
    """Parsed TALYS results for one system, per sector (each sector's run has its own energies)."""
    return CACHE / corpus / sector / f"{proj}_{stem}"


def natural_rutherford(isotope_tables) -> np.ndarray:
    """Rutherford cross section for a natural (p,p) target, from TALYS's per-isotope angular tables.

    TALYS (since 7629373) writes the abundance-weighted elastic angular distribution of a natural target, but without
    the xs/Rutherford column; the per-isotope files (``pp....ang.L00.NNN``) keep it. The isotopes' Rutherford cross
    sections differ only through the reduced mass (<= 0.3 %), so their mean is used."""
    return np.mean([t["xs"] / t["ratio_rutherford"] for t in isotope_tables], axis=0)


#: TALYS's limit on incident energies per run (numenin = 600 in source/A0_talys_mod.f90); larger systems run in chunks
MAX_ENERGIES = 500


def _talys_chunk(projectile: str, stem: str, energies, angular: bool, inp: str):
    """One TALYS run: (all.tot table, {energy: angular table}, missing angular energies)."""
    natural_pp = stem.endswith("_0") and projectile == "proton"
    with tempfile.TemporaryDirectory(prefix=f"talys_{stem}_") as d:
        Path(d, "talys.inp").write_text(inp)
        Path(d, "energies").write_text("\n".join(f"{e:.3f}" for e in energies) + "\n")
        r = subprocess.run(f"{talys_bin()} < talys.inp > talys.out", shell=True, cwd=d, env=talys_env())
        if r.returncode != 0 or not (Path(d) / "all.tot").exists():
            return None
        tot = parse_all_tot(Path(d) / "all.tot")
        ang, missing = {}, []
        if angular:
            pref = PROJ[projectile][1]
            for e in energies:
                f = Path(d) / f"{pref}{energy_tag(e)}ang.L00"
                if not f.exists():
                    missing.append(e)
                    continue
                t = parse_table(f)
                if natural_pp:
                    isotopes = sorted(Path(d).glob(f"{f.name}.*"))
                    if not isotopes:
                        raise RuntimeError(f"{stem} {e} MeV: no per-isotope {f.name}.* for the Rutherford ratio")
                    t["ratio_rutherford"] = t["xs"] / natural_rutherford([parse_table(i) for i in isotopes])
                ang[e] = t
        return tot, ang, missing


def run_system(task) -> tuple[str, str]:
    corpus, sector, projectile, stem, energies, angular = task
    out = talys_dir(corpus, sector, PROJ[projectile][0], stem)
    out.mkdir(parents=True, exist_ok=True)
    natural = stem.endswith("_0")  # mass 0: TALYS runs the isotopes and weights them by abundance itself
    inp = talys_input(projectile, stem, angular)
    tot, ang, missing = {}, {}, []
    for i in range(0, len(energies), MAX_ENERGIES):
        res = _talys_chunk(projectile, stem, energies[i:i + MAX_ENERGIES], angular, inp)
        if res is None:
            return stem, f"TALYS failed (energies {energies[i]}-{energies[min(i + MAX_ENERGIES, len(energies)) - 1]})"
        t, a, m = res
        for k, v in t.items():
            tot[k] = np.concatenate([tot[k], v]) if k in tot else v
        ang.update(a)
        missing += m
    with open(out / "integral.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["E_MeV", "compound_elastic_mb", "shape_elastic_mb", "reaction_mb", "total_mb", "nonelastic_mb"])
        for i in range(len(tot["e"])):
            w.writerow([f"{tot['e'][i]:.6g}"] + [f"{tot[k][i]:.6g}" for k in
                       ("compound_elastic", "shape_elastic", "reaction", "total", "nonelastic")])
    if angular:
        with open(out / "angular.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["E_MeV", "angle_cm_deg", "xs_mb_sr", "direct_mb_sr", "compound_mb_sr", "ratio_rutherford"])
            for e in energies:
                if e not in ang:
                    continue
                t = ang[e]
                rr = t.get("ratio_rutherford", np.full_like(t["angle"], np.nan))
                for j in range(len(t["angle"])):
                    w.writerow([f"{e:.3f}", f"{t['angle'][j]:.4g}", f"{t['xs'][j]:.6g}", f"{t['direct'][j]:.6g}",
                                f"{t['compound'][j]:.6g}", f"{rr[j]:.6g}"])
    (out / "talys.inp").write_text(inp)
    meta = dict(talys_commit=talys_commit(), talys_version=talys_version(), projectile=projectile, target=stem, energies=energies,
                settings=inp.strip().splitlines(), missing_angular=missing if angular else [])
    if natural:
        meta["natural"] = True
    (out / "meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    return stem, f"{len(energies)} energies" + (f", missing angular {missing}" if angular and missing else "")


def run(args) -> None:
    if not talys_bin().exists():
        raise SystemExit("no TALYS binary: run  talys_compound.py build  first")
    angular = args.sector != "proton_reaction" and args.sector != "neutron_total"
    sysm = systems(args.corpus, args.sector, args.targets)
    tasks = [(args.corpus, args.sector, proj, stem, Es, angular) for (proj, stem), Es in sysm.items()]
    print(f"{len(tasks)} systems: " + ", ".join(f"{p[0]}+{s} ({len(E)} E)" for (p, s), E in sysm.items()))
    with ProcessPoolExecutor(args.workers) as ex:
        for f in as_completed([ex.submit(run_system, t) for t in tasks]):
            stem, msg = f.result()
            print(f"  {stem}: {msg}", flush=True)


# -- apply ----------------------------------------------------------------------------------------------------------
@lru_cache(maxsize=8)
def load_angular(path: Path) -> dict[float, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    """{E: (angle_deg, compound_mb_sr, xs_mb_sr, ratio_rutherford)}; cached, as apply asks once per record."""
    out: dict = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            e = round(float(row["E_MeV"]), 3)
            out.setdefault(e, []).append([float(row[k]) for k in ("angle_cm_deg", "compound_mb_sr", "xs_mb_sr",
                                                                  "ratio_rutherford")])
    return {e: tuple(np.array(v).T) for e, v in out.items()}


def talys_at(table, E: float, theta_deg: np.ndarray, ratio: bool) -> tuple[np.ndarray, np.ndarray]:
    """(CE, TALYS elastic) at the record angles, interpolated in cos(theta): mb/sr, or as ratios to Rutherford."""
    ang, ce, xs, rr = table[round(E, 3)]
    keep = (ang > 0) & np.isfinite(ce) & (xs < 1e30)
    c = np.cos(np.radians(ang[keep]))[::-1]
    at = np.cos(np.radians(theta_deg))
    out_ce, out_xs = np.interp(at, c, ce[keep][::-1]), np.interp(at, c, xs[keep][::-1])
    if ratio:  # the Rutherford cross section implied by TALYS: xs / (xs/Rutherford)
        ruth = np.interp(at, c, (xs[keep] / rr[keep])[::-1])
        out_ce, out_xs = out_ce / ruth, out_xs / ruth
    return out_ce, out_xs


def ce_at(table, E: float, theta_deg: np.ndarray, ratio: bool) -> np.ndarray:
    """CE at the record angles, interpolated in cos(theta): mb/sr, or as a ratio to Rutherford."""
    return talys_at(table, E, theta_deg, ratio)[0]


def _target_dir(args) -> tuple[Path, str]:
    """Where a corrected sector goes: data/<corpus>/<sector>_direct (ELM), or data/<out_corpus>/<sector>."""
    out = getattr(args, "out_corpus", None)
    if out:
        return spec.DATA_DIR / out / args.sector, args.sector
    return spec.DATA_DIR / args.corpus / f"{args.sector}_direct", f"{args.sector}_direct"


def apply(args) -> None:
    src = spec.DATA_DIR / args.corpus / args.sector
    dst, dst_sector = _target_dir(args)
    out_corpus = getattr(args, "out_corpus", None)
    dst.mkdir(parents=True, exist_ok=True)
    for stale in dst.glob("*.json"):
        stale.unlink()
    n_rec = 0
    for path in sorted(src.glob("*.json")):
        out = []
        for rec in json.loads(path.read_text()):
            proj = PROJ[rec["projectile"]][0]
            base = talys_dir(args.corpus, args.sector, proj, path.stem)
            rec = json.loads(json.dumps(rec))
            d = rec["data"]
            y, e = np.asarray(d["y"], float), np.asarray(d["y_err"], float)
            if args.sector == "proton_reaction":
                x = np.asarray(d["x"], float)
                low = x <= CE_ZERO_ABOVE_MEV
                ce, model = np.zeros_like(x), np.full_like(x, np.nan)
                if low.any():
                    t = np.loadtxt(base / "integral.csv", delimiter=",", skiprows=1, ndmin=2)
                    if x[low].min() < t[:, 0].min() - 1e-6 or x[low].max() > t[:, 0].max() + 1e-6:
                        raise SystemExit(f"{path.stem} {rec['EXFORAccessionNumber']}: energies outside the TALYS run "
                                         f"({t[:, 0].min()}-{t[:, 0].max()} MeV); run  talys_compound.py run  first")
                    ce[low] = np.interp(x[low], t[:, 0], t[:, 1]) / 1000.0  # mb -> b
                    model[low] = np.interp(x[low], t[:, 0], t[:, 3]) / 1000.0  # TALYS sigma_R (OM)
                sign = 1.0
                note = "reaction (OM) = measured nonelastic + TALYS compound elastic"
                if (~low).any():
                    note += (f"; compound elastic set to 0 above {CE_ZERO_ABOVE_MEV:g} MeV ({int((~low).sum())} "
                             f"point(s); CE / sigma_R <= 1.3e-5 there in every TALYS run)")
                if not low.any():
                    note = (f"reaction (OM) = measured nonelastic: every point above {CE_ZERO_ABOVE_MEV:g} MeV, "
                            "compound elastic set to 0 (CE / sigma_R <= 1.3e-5 there in every TALYS run)")
            else:
                table = load_angular(base / "angular.csv") if (base / "angular.csv").exists() else {}
                ratio = str(rec.get("y_units", "")).lower() in ("no-dim", "", "arb-units") and rec["projectile"] == "proton"
                E = float(rec["energy"])
                sign = -1.0
                note = "direct (shape) elastic = measured - TALYS compound elastic"
                top = max(table, default=CE_ZERO_ABOVE_MEV)
                if round(E, 3) not in table and E > max(CE_ZERO_ABOVE_MEV, top):  # above the TALYS run
                    ce, model = np.zeros(len(d["x"])), np.full(len(d["x"]), np.nan)
                    note = (f"direct (shape) elastic = measured: compound elastic set to 0 above {top:g} MeV, the top "
                            f"of the TALYS runs (CE / sigma_R <= 1.3e-5 above {CE_ZERO_ABOVE_MEV:g} MeV in every TALYS "
                            "run)")
                else:
                    ce, model = talys_at(table, E, np.asarray(d["x"], float), ratio)
                    if not ratio:
                        ce, model = ce / 1000.0, model / 1000.0  # mb/sr -> b/sr
                authors = decisions.compound_subtracted_by_authors(rec["EXFORAccessionNumber"])
                if authors is not None:
                    # the measured values are already direct (shape) elastic: no second subtraction; TALYS's elastic
                    # stays as talys_model, for reference
                    ce = np.zeros(len(d["x"]))
                    note = f"direct (shape) elastic = measured: {authors}"
            meta = base / "meta.json"
            if meta.exists():
                model_name = model_text(json.loads(meta.read_text()))
            elif not ce.any():
                model_name = f"none (no TALYS run: compound elastic 0 above {CE_ZERO_ABOVE_MEV:g} MeV)"
            else:
                raise SystemExit(f"{base}: no TALYS run (meta.json); run  talys_compound.py run  first")
            apply_to_payload(rec, AddModel(values=ce.tolist(), sign=sign, err_frac=CE_UNCERTAINTY, before=e.tolist(),
                                           model=model_name, reason=note))
            # the measured values and errors and the compound elastic are the AddModel step's (schema v2:
            # chain.measured, chain.compound_elastic)
            d["ce_fraction"] = (np.abs(ce) / np.abs(y)).tolist()
            # TALYS's own elastic (measured-like: shape + compound) or sigma_R, and CE as a fraction of it: a model
            # quantity, so a cut on it does not select on the measured values (ce_fraction does)
            d["talys_model"] = [None if not np.isfinite(v) else float(v) for v in model]
            d["ce_fraction_model"] = [None if not np.isfinite(v) else float(v) for v in np.abs(ce) / np.abs(model)]
            d["compound_uncertainty"] = CE_UNCERTAINTY
            rec["sector"] = dst_sector
            if out_corpus:
                rec["corpus"] = out_corpus
                rec.setdefault("notes", []).append(f"derived from the {args.corpus} corpus")
            out.append(rec)
            n_rec += 1
        (dst / path.name).write_text(serialize.dumps_records(out, dst_sector))
    for bib in src.glob("*.bib"):
        shutil.copy(bib, dst / f"{dst_sector}.bib")
    exclusions.flush(out_corpus or args.corpus, dst_sector, n_rec, spec.DATA_DIR)  # every source record written
    print(f"wrote {dst} ({n_rec} records)")


def copy(args) -> None:
    """Copy a sector that needs no compound-elastic correction (sigma_tot, Ay) into the corrected corpus."""
    src = spec.DATA_DIR / args.corpus / args.sector
    dst = spec.DATA_DIR / args.out_corpus / args.sector
    dst.mkdir(parents=True, exist_ok=True)
    for stale in dst.glob("*.json"):
        stale.unlink()
    note = (f"copied unchanged from {args.corpus}: no compound-elastic correction (sigma_tot already contains "
            "compound elastic; analysing powers as in ELM)")
    n_rec = 0
    for path in sorted(src.glob("*.json")):
        out = []
        for rec in json.loads(path.read_text()):
            rec["corpus"] = args.out_corpus
            rec.setdefault("notes", []).append(note)
            out.append(rec)
            n_rec += 1
        (dst / path.name).write_text(serialize.dumps_records(out, args.sector))
    for bib in src.glob("*.bib"):
        shutil.copy(bib, dst / bib.name)
    exclusions.flush(args.out_corpus, args.sector, n_rec, spec.DATA_DIR)  # every source record written
    print(f"wrote {dst} ({n_rec} records)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--rebuild", action="store_true")
    for name in ("run", "apply", "copy"):
        p = sub.add_parser(name)
        p.add_argument("--corpus", default="elm")
        p.add_argument("--sector", required=True)
        if name == "run":
            p.add_argument("--targets", nargs="*")
            p.add_argument("--workers", type=int, default=4)
        if name in ("apply", "copy"):
            p.add_argument("--out-corpus", required=name == "copy",
                           help="write data/<out-corpus>/<sector>/ instead of data/<corpus>/<sector>_direct/")
    a = ap.parse_args()
    {"build": build, "run": run, "apply": apply, "copy": copy}[a.cmd](a)


if __name__ == "__main__":
    main()
