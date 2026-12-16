# nucleon_nucleus_data

Corpora of nucleon-nucleus scattering data curated from [EXFOR](https://nds.iaea.org/exfor/), as JSON: elastic
cross sections and analysing powers, (p,n) to the isobaric analog state, neutron total and proton reaction cross
sections. Every change made to the EXFOR data is recorded in the record it changes, as a step with its reason, and
every data set left out is recorded with its reason, so the data document themselves.

| corpus | what |
|---|---|
| `kduq`, `chuq` | reconstructions of the data of the KDUQ and CHUQ global optical potentials (Pruitt et al., [PRC 107, 014602 (2023)](https://journals.aps.org/prc/abstract/10.1103/PhysRevC.107.014602)), from the tables of its supplement, curated by its rules |
| `test` | data post-dating the KD and CH89 analyses, from EXFOR |
| `kduq_evaluated`, `chuq_evaluated`, `test_evaluated` | the same records with the authors' uncertainties (from the EXFOR entry and the publication) |
| `kduq_evaluated_direct` | `kduq_evaluated` with the compound elastic subtracted (TALYS) |
| `elm` | the data of the ELM calibrations ([Beyer et al., arXiv:2603.28599](https://arxiv.org/abs/2603.28599)): elastic (0-300 MeV, to 500 MeV within an experiment mostly below 300 MeV), analysing powers, (p,n) to the IAS, σ_tot and σ_R on near-spherical targets (Z ≥ 20), with compound-elastic-subtracted `_direct` sectors |
| `elm_light` | the same curation on light even-even targets (12C to 40Ar; natural targets as their dominant isotope) |
| `elm_test` | out of the model's domain: deformed targets and inverse kinematics, curated the same way |
| `sm3` | the data sets of Danielewicz, Singh & Lee, NPA 958 (2017) 147 |

Counts per corpus and sector: `docs/generated/<corpus>/COVERAGE.md`; every decision that changed or left out data:
`docs/generated/<corpus>/DECISIONS.md`.

The *static* corpora (`kduq`, `chuq`, `test`) reproduce the published corpora as their rules give them: use them
to reproduce published fits. The *evaluated* corpora carry the best evaluation of each record's uncertainty, the
publication taking precedence over EXFOR.

## Use

```python
from nn_corpora import read, spec
nn = read.load(spec.DATA_DIR, "elm", "elastic_diff_xs", projectile="neutron")   # or a snapshot (docs/SNAPSHOTS.md)
```

Each record is one measurement: `data.x`, `data.y`, `data.y_err` (per point), `data.systematic_normalization_error`
(fractional, correlated), its target, projectile, energy, citation, and its `chain`. Energies are in MeV, angles in
CM degrees, cross sections in b or b/sr; charged-particle elastic data are a ratio to Rutherford. Schema:
[docs/RECORD_SCHEMA.md](docs/RECORD_SCHEMA.md). A calibration should read a pinned, content-hashed snapshot of
`data/` ([docs/SNAPSHOTS.md](docs/SNAPSHOTS.md)).

The reader needs only numpy and periodictable: `pip install "nn-corpora @ git+<repo-url>"`.

## Build

```bash
git clone --recurse-submodules <repo-url> && cd nucleon_nucleus_data
uv sync --extra dev
source scripts/setup_exfor_db.sh 2025
uv run python scripts/build.py --corpus kduq chuq test elm elm_test elm_light
uv run pytest tests/
```

The full sequence (TALYS, sm3, manifests, the generated views, the chain checks) is in
[docs/PIPELINE.md](docs/PIPELINE.md).

## Documentation

| | |
|---|---|
| [docs/PIPELINE.md](docs/PIPELINE.md) | how a corpus is built: stages, the build command, the check, diff and trace tools, adding a corpus |
| [docs/CHAIN.md](docs/CHAIN.md) | the steps a record's chain is made of, `excluded.json`, and the reason style |
| [docs/RECORD_SCHEMA.md](docs/RECORD_SCHEMA.md) | every field of a record |
| [docs/METHODS.md](docs/METHODS.md) | the methods the steps implement |
| `docs/generated/<corpus>/` | per corpus, generated from the data: `DECISIONS.md` and `COVERAGE.md` |
| [evidence/](evidence/) | the evidence behind decisions too long for a reason: author uncertainty sources, the energy windows (windows.md), sample compositions, frame verdicts |
| [docs/EXFOR_ERRORS_FOR_NRDC.md](docs/EXFOR_ERRORS_FOR_NRDC.md) | errors found in EXFOR, for the compilers |

## Sources

The KDUQ and CHUQ tables are transcribed from `supplement_experimentalCorpora.pdf`, the supplemental material of
Pruitt et al. (2023), into `spec/*.csv`. The PDF, like every publication, is not distributed with this public
repository; to re-run `scripts/extract_corpus_tables.py` or the spec cross-check test, download it from the paper's
supplemental material and place it at the repository root. CI fails on any tracked PDF.

The EXFOR database version, and the `exfor_tools` and `x4i3` versions used, are recorded in each corpus's
`manifest.json`.
