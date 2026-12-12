# nucleon_nucleus_data

Curation of corpora of nucleon-nucleus scattering data from
[EXFOR](https://nds.iaea.org/exfor/), as JSON.

| corpus | what it is |
|---|---|
| **ELM** | Elastic nucleon scattering (0–200 MeV), $(p,n)$ charge exchange to the isobaric analog state, and isotopic neutron total and proton reaction cross sections, on near-spherical targets, with compound-elastic-corrected copies from TALYS. Ported from the ELM curation notebooks; the data the ELM calibrations use ([docs/ELM_CALIBRATION_DATA.md](docs/ELM_CALIBRATION_DATA.md)). |
| **ELM-light** | The ELM curation on light even-even targets (12C, 14C, 16O, 18O, 20Ne, 24Mg, 26Mg, 28Si, 30Si, 32S, 34S, 40Ar; natural C, O, Ne, Si, S, Ar as their dominant isotope, ≥ 90 %), deformed or not: elastic, analysing powers, $(p,n)$ to the IAS, $\sigma_\mathrm{tot}$ and $\sigma_R$ from EXFOR, with TALYS compound-elastic copies. Records resting on reader (digitisation) errors are restored from the papers where they state an error, and dropped otherwise. ([docs/ELM_LIGHT_DATA.md](docs/ELM_LIGHT_DATA.md)) |
| **KDUQ** | A reconstruction of the experimental data used in the Koning-Delaroche global optical potential analysis. |
| **CHUQ** | A reconstruction of the experimental data used in the CH89 global optical potential analysis. |
| **Test** | Directly-measured data post-dating the KD and CH89 publications, drawn entirely from EXFOR. |
| **sm3** | The data sets of Danielewicz, Singh & Lee, "Symmetry energy III" (2017): (p,n) to the isobaric analog state and elastic (p,p) and (n,n) on 48Ca, 90Zr, 120Sn and 208Pb. |
| **kduq_evaluated**, **chuq_evaluated**, **test_evaluated** | KDUQ, CHUQ and Test with evaluated uncertainties (below). |
| **kduq_evaluated_direct** | `kduq_evaluated` with compound elastic removed by TALYS, as for ELM: same records and sector names ([docs/ELM_CALIBRATION_DATA.md](docs/ELM_CALIBRATION_DATA.md#kduq_evaluated_direct)). |

KDUQ, CHUQ and Test are specified by the tables of
`supplement_experimentalCorpora.pdf`, part of the supplemental material of 
[Pruitt, et al., *Phys. Rev. C* **107**, 014602 (2023)](https://journals.aps.org/prc/abstract/10.1103/PhysRevC.107.014602) - the paper which introduced CHUQ and KDUQ. 
The ELM corpus is that used in [Beyer et al., arxiv:2603.28599](https://arxiv.org/abs/2603.28599). 

The PDF is not distributed with this repository (it is the journal's supplemental material). To re-run
`scripts/extract_corpus_tables.py` or the spec cross-check test, download it from the paper's supplemental material
and place it at the repository root as `supplement_experimentalCorpora.pdf`.

`supplement_experimentalCorpora.pdf` lists, per corpus and sector, the EXFOR
subentry and scattering energy of every data set. Those tables are transcribed to
`spec/*.csv` and are the ground truth for what belongs in each of the three.

**Static and evaluated corpora.** The *static* corpora, KDUQ, CHUQ and Test, reproduce the
published corpora exactly as the supplement's rules curate them, so use them to reproduce
published fits. The *evaluated* corpora, ELM, sm3 and the *evaluated copies*
`kduq_evaluated`, `chuq_evaluated` and `test_evaluated`, carry our best evaluation of each
record's experimental uncertainty, from the EXFOR entry and the publication, with the
publication taking precedence. Each evaluated copy is its static corpus with that evaluation
applied, so a user can choose either. See
[docs/AUTHOR_UNCERTAINTIES.md](docs/AUTHOR_UNCERTAINTIES.md).

**Snapshots.** Calibrations pin their data with a content-hashed, read-only export of `data/` at a commit, and read
it back with `nn_corpora.read`: [docs/SNAPSHOTS.md](docs/SNAPSHOTS.md).

**Adding a corpus.** A new corpus is a table of EXFOR subentries and energies, curated by the
same pipeline as KDUQ, CHUQ and Test, with an optional evaluated copy:
[docs/ADDING_A_CORPUS.md](docs/ADDING_A_CORPUS.md).

## What is in it

| corpus | sector | measurements | data points | EXFOR entries | coverage |
|---|---|---:|---:|---:|---:|
| elm | charge exchange | 30 | 614 | 7 | — |
| elm | elastic ay | 108 | 3076 | 40 | — |
| elm | elastic diff xs | 580 | 11880 | 91 | — |
| elm | elastic diff xs direct | 580 | 11880 | 91 | — |
| elm | neutron total | 13 | 25799 | 9 | — |
| elm | proton reaction | 16 | 80 | 8 | — |
| elm | proton reaction direct | 16 | 80 | 8 | — |
| elm_light | charge exchange | 14 | 185 | 4 | — |
| elm_light | elastic ay | 505 | 8121 | 73 | — |
| elm_light | elastic diff xs | 4653 | 48706 | 210 | — |
| elm_light | elastic diff xs direct | 4653 | 48706 | 210 | — |
| elm_light | neutron total | 244 | 112879 | 154 | — |
| elm_light | proton reaction | 26 | 240 | 20 | — |
| elm_light | proton reaction direct | 26 | 240 | 20 | — |
| sm3 | charge exchange | 12 | 377 | 1 | — |
| sm3 | elastic diff xs | 34 | 1451 | 18 | — |
| kduq | neutron ay | 30 | 637 | 12 | 96.8% |
| kduq | neutron elastic | 579 | 14888 | 123 | 96.2% |
| kduq | neutron total | 65 | 4497 | 35 | 95.6% |
| kduq | proton ay | 54 | 1606 | 26 | 100.0% |
| kduq | proton elastic | 115 | 4457 | 47 | 91.5% |
| kduq | proton reaction | 62 | 204 | 23 | 67.9% |
| chuq | neutron ay | 11 | 232 | 4 | 100.0% |
| chuq | neutron elastic | 57 | 1540 | 12 | 100.0% |
| chuq | proton ay | 64 | 1950 | 7 | 96.3% |
| chuq | proton elastic | 79 | 2497 | 8 | 92.9% |
| test | neutron ay | 8 | 145 | 2 | 100.0% |
| test | neutron elastic | 192 | 4335 | 19 | 99.5% |
| test | neutron total | 28 | 1393 | 8 | 100.0% |
| test | proton ay | 14 | 390 | 4 | 100.0% |
| test | proton elastic | 11 | 314 | 4 | 91.7% |
| test | proton reaction | 4 | 19 | 1 | 100.0% |
| kduq_evaluated | neutron ay | 30 | 637 | 12 | — |
| kduq_evaluated | neutron elastic | 579 | 14888 | 123 | — |
| kduq_evaluated | neutron total | 65 | 4497 | 35 | — |
| kduq_evaluated | proton ay | 54 | 1606 | 26 | — |
| kduq_evaluated | proton elastic | 100 | 4155 | 40 | — |
| kduq_evaluated | proton reaction | 62 | 204 | 23 | — |
| chuq_evaluated | neutron ay | 11 | 232 | 4 | — |
| chuq_evaluated | neutron elastic | 57 | 1540 | 12 | — |
| chuq_evaluated | proton ay | 63 | 1919 | 6 | — |
| chuq_evaluated | proton elastic | 71 | 2264 | 6 | — |
| test_evaluated | neutron ay | 8 | 145 | 2 | — |
| test_evaluated | neutron elastic | 192 | 4335 | 19 | — |
| test_evaluated | neutron total | 28 | 1393 | 8 | — |
| test_evaluated | proton ay | 14 | 390 | 4 | — |
| test_evaluated | proton elastic | 11 | 314 | 4 | — |
| test_evaluated | proton reaction | 4 | 19 | 1 | — |
| kduq_evaluated_direct | neutron ay | 30 | 637 | 12 | — |
| kduq_evaluated_direct | neutron elastic | 579 | 14888 | 123 | — |
| kduq_evaluated_direct | neutron total | 65 | 4497 | 35 | — |
| kduq_evaluated_direct | proton ay | 54 | 1606 | 26 | — |
| kduq_evaluated_direct | proton elastic | 100 | 4155 | 40 | — |
| kduq_evaluated_direct | proton reaction | 62 | 204 | 23 | — |

Coverage is the fraction of a sector's specification rows that produced data, and is given
for the static corpora. ELM is a query rather than a list of subentries, sm3 a short list of
its own (below), and each evaluated copy holds its static corpus's records less those removed
for want of an author uncertainty.

`sm3` holds the data sets of Danielewicz, Singh & Lee, Nucl. Phys. A 958 (2017) 147: Doering's (p,n) to the isobaric analog state at 25, 35 and 45 MeV and
the paper's elastic (p,p) and (n,n) on 48Ca, 90Zr, 120Sn and 208Pb. It is a table
(`src/nn_corpora/sm3.py`) built by `scripts/curate_sm3.py`, mostly from records of `elm` and
`kduq`, with 208Pb(n,n) at 9.97 MeV (Delaroche et al.) and 90Zr(p,p) at 25.05 MeV (Van der Bijl
et al.) curated from EXFOR. 120Sn(p,p) at 39.6 MeV (Boyd & Greenlees) is not in EXFOR.

Across the three tabulated corpora, 1419 of 1495 specification rows retrieve
successfully. Of the 76 that do not, 49 are entries x4i3 cannot parse and 10 are rows
the supplement itself marks as absent from EXFOR, leaving 17 genuine gaps. A further 46
rows retrieve but are dropped in cleaning, for want of usable uncertainties or of enough
scattering angles. All 122 are listed with reasons in `spec/known_missing.csv`.

## Layout

```
spec/                    the tables of the tabulated corpora (KDUQ, CHUQ and Test transcribed
                         from the supplement), plus the known-missing allowlist
scripts/                 PDF table extraction, EXFOR database setup, the build (build.py), view notebooks,
                         building and adding tabulated corpora, author-uncertainty corrections
src/nn_corpora/          the curation library
notebooks/elm*/          views of the ELM sectors (read and plot data/; scripts/make_notebooks.py)
data/<corpus>/<sector>/  <Target>.json, <sector>.bib, and a per-corpus manifest.json
```

### Data

The curated data are stored in JSON, one file per corpus-sector-target. Each file is a list of
records, each a single measurement with its uncertainties and provenance. The files are
named `<Target>.json` and live in `data/<corpus>/<sector>/`. 

### Record schema

Records extend the schema `exfor_tools` writes via `Distribution.to_dataframe`, so files
stay readable by `AngularDistribution.from_dataframe` and
`EnergyDistribution.from_dataframe`. Six fields are added:

- `corpus`, `sector` — so files can be recombined after being split by target
- `projectile` — `"neutron"` or `"proton"`. The ELM corpus format keys only on the
  target, so $(n,n)$ and $(p,p)$ data for one nucleus are otherwise indistinguishable
- `notes` — every transformation applied to the record, in order
- `chain` — the same transformations as data: the steps (read, frame, window, error repairs, evaluation, model)
  that turn the EXFOR data into the record, each with its parameters and reason, to trace, replay or undo
  (`scripts/trace.py`, `scripts/check_chain.py`; [docs/RECORD_SCHEMA.md](docs/RECORD_SCHEMA.md#chain-how-the-record-was-made-every-corpus))
- `summed_excitation_max_MeV` — present only on the quasi-elastic records. EXFOR writes
  these as scattering, `SCT`, summed below an upper bound on the residual's excitation
  rather than as resolved elastic scattering, and this is that bound. The published
  corpora count them as elastic; the field is there so a consumer can decide whether to.
  See [Quasi-elastic data sets](#quasi-elastic-data-sets).
- ELM family (`elm`, `elm_light`, `elm_test`): a `curation` block (quality status use / excluded with reasons,
  `core`, the split group and stratum), `value_frame_unresolved` where EXFOR's value frame could not be resolved, and
  in `elm_test` the `out_of_domain` reason. nnd assigns no train / hold-out role: see
  [docs/RECORD_SCHEMA.md](docs/RECORD_SCHEMA.md).

```json
{
    "type": "ECS_Rutherford",
    "energy": 65.0,
    "energy_err": 0.0,
    "energy_units": "MeV",
    "EXFORAccessionNumber": "O0032002",
    "source": "...",
    "x_units": "CM-degrees",
    "y_units": "no-dim",
    "data": {
        "x": [...], "y": [...], "y_err": [...],
        "systematic_normalization_error": 0.05
    },
    "corpus": "kduq", "sector": "proton_elastic",
    "projectile": "proton", "target": "Ca-40",
    "notes": ["divided by the Rutherford cross section ..."]
}
```

`y_err` is the overall per-point uncertainty; `systematic_normalization_error` is a
fractional correlated normalisation uncertainty, defaulting to 5% where EXFOR reports
none.

### Conventions

Everything is homogenised, so a consumer never has to ask what units a record is in.

| quantity | stored as | `type` |
|---|---|---|
| neutron differential elastic, $(p,n)$ | b/sr | `ECS` |
| charged-projectile differential elastic | ratio to Rutherford | `ECS_Rutherford` |
| analyzing power | dimensionless | `APower` |
| neutron total, proton reaction | b | `CS` |

Energies are in MeV and angles in CM degrees throughout.

**Charged-projectile elastic data are stored as a ratio to Rutherford whether or not
EXFOR reports them that way.** 

### Quasi-elastic data sets

Not every record in an elastic sector is elastic scattering in the strict sense. EXFOR
compiles some measurements under the scattering code `SCT`, which its dictionary defines
as "Total scattering (elastic + inelastic)", and states separately which residual
excitation the data cover. Twenty-two of the subentries the published corpora place in
elastic sectors are written this way. Ten resolve the excitation to a level and carry
the ground state, so they are elastic outright. The other twelve give only an upper
bound — an `E-LVL-MAX`, `E-EXC-MAX` or `E-EXC-MX-A` column — and are summed over the
ground state together with every level below that bound, which the experiment could not
separate. The bounds run from 30 keV on $^{93}$Nb, just under its 30.8 keV isomer, up to
800 keV.

The supplements count all twenty-two as elastic, and so does this repository: dropping
them would depart from the corpora being reproduced. But the twelve are quasi-elastic
rather than elastic, so each of their records carries `summed_excitation_max_MeV` with
its bound and a note saying so. A consumer fitting an optical potential can filter on
that field if the distinction matters for its purpose.

## Reproducing the curation
Clone the repository and its submodules:
```bash
git clone --recurse-submodules <repo-url>
cd nucleon_nucleus_data
```

Then, install the pinned versions of `exfor_tools` and `x4i3` in a virtual environment:
```bash
uv sync --extra dev                       # environment, incl. the pinned exfor_tools
source scripts/setup_exfor_db.sh 2025     # or 2024; exports X43I_DATAPATH
uv run pytest tests/ -q                   # unit and data-integrity tests
```

To only read corpora and snapshots (`nn_corpora.read`, `nn_corpora.snapshot`, `nnd-snapshot`), the core install
needs numpy and periodictable alone, no submodule: `pip install "nn-corpora @ git+<repo-url>"`. Curation needs
the `curate` extra (exfor_tools, x4i3, pandas, matplotlib), which `--extra dev` includes.

Finally, build the data (section "Reproducing"); the notebooks only read and plot it:
```bash
uv run python scripts/build.py --corpus elm   # e.g. one corpus
uv run jupyter lab notebooks/                 # the views
```

## How the cleaning works

**Uncertainties.** EXFOR data sets often carry several uncertainty columns with no
machine-readable statement of how they relate, and `exfor_tools` refuses to guess. The
supplement states a rule instead — prefer `ERR-T`, then the average of `+DATA-ERR` and
`-DATA-ERR`, then `ERR-S`, `ERR-DIG`, `ERR-SYS` — and `nn_corpora.errors` implements it,
extended with `DATA-ERR` and with quadrature over numbered `DATA-ERRn` partials as the
CHUQ notes direct. It resolves about 92% of subentries automatically; the rest are
handled explicitly in `nn_corpora.overrides` or recorded as unresolved.

**Documented corrections.** The supplement's Comments describe specific corrections —
data sets a factor of 1000 out through a units mismatch, error columns to ignore, a
transcribed uncertainty of 3.0034 that should read 0.0034. These are encoded in
`nn_corpora.overrides`, each citing the note that motivates it. Target reassignments the
Comments describe need no code: the tables already list the corrected target.

**Downsampling.** Neutron total cross sections are trimmed to the tabulated energy range
and thinned to at most one datum per MeV, following the supplement: the cross section
varies slowly enough over this range that the full complement of energy bins — nearly
50,000 for one data set — carries nothing an optical model analysis can use.

**Author uncertainties for digitised data.** Many angular distributions in EXFOR were
read off published figures, and their only per-point uncertainty is the compilers' estimate
of that reading (the "data-point reader" or digitisation uncertainty), not a measurement
error. In the evaluated corpora (ELM, sm3, `*_evaluated`) no point rests on that alone: it is
combined in quadrature with the uncertainty the authors state, the Doering (p,n) data are
taken from the thesis tabulation, and 45 records with no author statement are removed. Where
EXFOR does give the authors' error, a record carries it, with the error columns read from
EXFOR's description of them (ERR-ANALYS) rather than from their labels. The static corpora
keep EXFOR's uncertainties as the supplement's rules select them.
`nn_corpora.author_errors` holds the rules. [docs/AUTHOR_UNCERTAINTIES.md](docs/AUTHOR_UNCERTAINTIES.md)
describes exactly what changed relative to EXFOR, what was removed, and why.

**Sparse data sets.** Angular distributions with too few angles to constrain a potential
are dropped after unrolling. This is the criterion the supplement applies repeatedly when
it excludes data that "included over 100 scattering energies but only a few angles for
each energy".

## Coverage

Every row of every corpus table is accounted for: it either produces data, or it appears
in `spec/known_missing.csv` with a reason. A row that stops resolving fails the build
rather than disappearing quietly. The categories are:

- `absent-from-exfor` — the supplement itself marks the row as not locatable
- `x4i3-parse-failure` — the entry is in EXFOR as a `.x4` file but x4i3 cannot parse it,
  raising `BrokenNumberError` on a malformed numeric field, and so it never reaches the
  index. Affects the 2024 and 2025 databases alike
- `subentry-withdrawn` — EXFOR has renumbered or removed the subentry since the
  supplement was written
- `dropped-in-cleaning` — the data set retrieved, but did not survive cleaning: no
  usable uncertainties, too few scattering angles, or the wrong observable
- `energy-not-found`, `uncertainty-unresolved`

Where a subentry has been renumbered but the data survive elsewhere in the same entry —
the same publication and measurement campaign — retrieval substitutes it, requiring an
unambiguous energy match and recording the substitution in the coverage report and the
record's `notes`.


## Reproducing

```bash
python scripts/extract_corpus_tables.py     # PDF -> spec/*.csv
uv run python scripts/build.py --corpus kduq chuq test elm elm_test elm_light   # every corpus from EXFOR
#   kduq/chuq/test: scripts/curate_corpus.py; elm: ELM angular sectors, then neutron_total / proton_reaction of ELM
#   and ELM-light (one query); elm_test: out of domain (actinide sigma_tot, inverse kinematics); elm_light: the
#   ELM-light angular sectors (scripts/curate_elm_light.py). Record schema: docs/RECORD_SCHEMA.md
python scripts/refresh_known_missing.py     # regenerate the allowlist after review
uv run python scripts/elm_integral_agreement.py   # the integral agreement report
uv run python scripts/talys_compound.py build   # optional: TALYS (submodule, ~9 GB) for the compound elastic
#   or point NN_TALYS_DIR at an existing TALYS build (e.g. another worktree's external/talys)
uv run python scripts/talys_compound.py run --sector elastic_diff_xs   # and --sector proton_reaction
uv run python scripts/talys_compound.py apply --sector elastic_diff_xs # from the cache in compound_elastic/
uv run python scripts/talys_compound.py apply --sector proton_reaction
uv run python scripts/talys_compound.py run --corpus elm_light --sector elastic_diff_xs   # and proton_reaction
uv run python scripts/talys_compound.py apply --corpus elm_light --sector elastic_diff_xs # and proton_reaction
uv run python scripts/apply_author_errors.py  # the *_evaluated corpora (ELM is corrected as it is written)
for s in neutron_elastic proton_elastic proton_reaction; do  # kduq_evaluated_direct, from compound_elastic/
  uv run python scripts/talys_compound.py apply --corpus kduq_evaluated --sector $s --out-corpus kduq_evaluated_direct; done
for s in neutron_total neutron_ay proton_ay; do
  uv run python scripts/talys_compound.py copy --corpus kduq_evaluated --sector $s --out-corpus kduq_evaluated_direct; done
uv run python scripts/curate_sm3.py         # sm3, from ELM and KDUQ records
uv run python scripts/build_manifests.py    # provenance manifests for each corpus
uv run python scripts/check_chain.py --replay --inverse   # every record's chain replays to its data
```

The EXFOR database version is recorded in each corpus's `manifest.json`, alongside the
`exfor_tools` and `x4i3` versions used.
