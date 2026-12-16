# Pipeline: how a corpus is built

Every corpus is built from the local EXFOR database by one command, `scripts/build.py`, through the same stages. What
each stage does to a record is written into the record's `chain` (docs/CHAIN.md); what a build leaves out is written
to `data/<corpus>/excluded.json`; `docs/generated/<corpus>/` holds the views of both.

## Setup

```bash
git clone --recurse-submodules <repo-url> && cd nucleon_nucleus_data
uv sync --extra dev                       # the environment, with the pinned exfor_tools and x4i3
source scripts/setup_exfor_db.sh 2025     # the EXFOR database (or 2024); exports X43I_DATAPATH
uv run pytest tests/ -q
```

Reading corpora and snapshots (`nn_corpora.read`, `nn_corpora.snapshot`) needs only the core install (numpy,
periodictable): `pip install "nn-corpora @ git+<repo-url>"`. Building needs the `curate` extra (exfor_tools, x4i3,
pandas, matplotlib), which `--extra dev` includes. Every process that builds must see the same `X43I_DATAPATH`; the
database version is recorded in each corpus's `manifest.json`.

## Build

```bash
uv run python scripts/build.py --corpus kduq chuq test elm elm_test elm_light   # every corpus from EXFOR
uv run python scripts/refresh_known_missing.py         # spec/known_missing.csv from excluded.json
uv run python scripts/talys_compound.py run --corpus elm --sector proton_reaction    # TALYS, where not cached
uv run python scripts/talys_compound.py apply --corpus elm --sector elastic_diff_xs   # the _direct sectors
uv run python scripts/talys_compound.py apply --corpus elm --sector proton_reaction
#   the same for --corpus elm_light; kduq_evaluated_direct:
for s in neutron_elastic proton_elastic proton_reaction; do
  uv run python scripts/talys_compound.py apply --corpus kduq_evaluated --sector $s --out-corpus kduq_evaluated_direct; done
for s in neutron_total neutron_ay proton_ay; do
  uv run python scripts/talys_compound.py copy --corpus kduq_evaluated --sector $s --out-corpus kduq_evaluated_direct; done
uv run python scripts/curate_sm3.py                    # sm3, from elm and kduq records and EXFOR
uv run python scripts/build_manifests.py               # data/<corpus>/manifest.json
uv run python scripts/decision_views.py                # docs/generated/<corpus>/
uv run python scripts/check_chain.py --replay --inverse
uv run pytest tests/ -q
```

Build on one CPU type: numpy's transcendental functions can differ in the last bit between CPU types, and a value at
a rounding tie then differs between builds. Build a data commit on the CPU type of the build it is compared with (a
fixed slurm `--constraint`), so `scripts/diff_chain.py --numeric` compares like with like.

`--corpus` takes the corpora in the order given; `--sector` limits `elm` / `elm_test` to some sectors. TALYS
(`scripts/talys_compound.py build`, about 9 GB) is only needed for systems not already in `compound_elastic/`; point
`NN_TALYS_DIR` at an existing build to reuse it.

## Corpora

| corpus | built by | what |
|---|---|---|
| `kduq`, `chuq`, `test` | `build.py` → `scripts/curate_corpus.py` | tabulated: the rows of `spec/<corpus>_<sector>.csv` (KDUQ and CHUQ transcribed from the supplement of Pruitt et al., PRC 107, 014602 (2023)), curated by the supplement's rules; static |
| `kduq_evaluated`, `chuq_evaluated`, `test_evaluated` | the same run | the evaluated copies: the same rows read and curated with the authors' uncertainties (`nn_corpora.author_errors`); only the static corpus's records |
| `elm` | `build.py` (angular sectors: `nn_corpora.elm_curate`; `neutron_total`, `proton_reaction`: `nn_corpora.integral_curate`) | a query: elastic, analysing powers, (p,n) to the IAS, sigma_tot and sigma_R on the near-spherical targets (Z ≥ 20); decisions in `nn_corpora.elm` and `nn_corpora.decisions`; `data/<corpus>/systematic_modes.json` (beside the manifest) defines the σ_tot correlated-systematic modes (`integral_curate.systematic_modes`), also for `elm_light` and `elm_test` |
| `elm_light` | `build.py` → `scripts/curate_elm_light.py` (angular); its integral sectors come with `elm`'s | the ELM curation on the light even-even targets (Z ≤ 18), natural targets as their dominant isotope (≥ 90 %); decisions in `nn_corpora.elm_light` |
| `elm_test` | `build.py` | out of the model's domain: deformed targets (the rotor rule) and inverse kinematics; the same curation |
| `*_direct` sectors, `kduq_evaluated_direct` | `scripts/talys_compound.py apply/copy` | compound elastic subtracted with TALYS (`add_model`) |
| `sm3` | `scripts/curate_sm3.py` | the data sets of Danielewicz, Singh & Lee, NPA 958 (2017) 147 (`nn_corpora.sm3`) |

## Stages

Each record is built in stage order; each stage's changes are steps of that stage (docs/CHAIN.md):

1. **read**: the data set from EXFOR (`exfor_tools`, or `integral_curate.read_set` for the integral sectors), with
   the uncertainty columns chosen by `nn_corpora.errors` (tabulated corpora) or by the ERR-ANALYS text
   (`author_errors.read`, evaluated corpora). Rows and entries that cannot be read are left out at this stage.
2. **convert**: units, frames, ratio to Rutherford, the default normalisation; sparse sets and
   blank points (`nn_corpora.munge`).
3. **curate**: the decisions about these data: repairs, author uncertainties (`author_errors.curate`), windows,
   pointer averages, the drop tables (`decisions`, `elm`, `elm_light`).
4. **evaluate**: for the ELM family, `serialize.evaluate` → `elm_evaluation.apply` (excluded records, points, added
   uncertainties, the 2 % floor) and `annotate.apply` (the `curation` block).
5. **model**: the TALYS compound-elastic subtraction of the `_direct` sectors.

Then `serialize.write_sector` writes `data/<corpus>/<sector>/<Target>.json`, the sector's `.bib`, and the sector's
section of `data/<corpus>/excluded.json` (`nn_corpora.exclusions`).

## Checks and tools

| tool | what |
|---|---|
| `scripts/trace.py` | one record's chain, step by step (`describe()` lines) |
| `scripts/check_chain.py --replay --inverse` | replays every record's chain from EXFOR and compares with its data; undoes the invertible steps back to the read |
| `scripts/diff_chain.py OLD NEW [--numeric]` | ordered diff of two data trees; `--numeric` compares only x, y, y_err and the normalisation |
| `scripts/decision_views.py [--check]` | writes (or, in CI, checks) `docs/generated/<corpus>/{DECISIONS,COVERAGE}.md` |
| `scripts/refresh_known_missing.py [--check]` | `spec/known_missing.csv` from the tabulated corpora's `excluded.json` |
| `scripts/elm_integral_agreement.py` | the integral sectors against the tabulated corpora and earlier builds (`docs/elm_integral_agreement.md`) |
| `scripts/build_manifests.py` | per-corpus manifests: versions, counts, coverage |
| `scripts/windows_evidence.py [--validate] [--check] [--json OUT]` | the evidence behind `spec/windows.csv` (σ_tot fluctuation at both averaging widths on factor-2 and quarter-octave bins, the walk edges, the TALYS compound-elastic fraction; [evidence/windows.md](../evidence/windows.md)); `--validate` runs the table's import checks, `--check` also compares the table with the evidence. Outside the build: nothing in `src/` imports it. KD03 from `NN_REVIEW_CACHE`, D(E) from `NN_TALYS_DIR` |
| `tests/` | record schema and integrity, chains, exclusions, reason style, documentation coverage |

Snapshots for calibrations: docs/SNAPSHOTS.md.

Other scripts: `scripts/make_notebooks.py` writes the view notebooks (`notebooks/<corpus>/<sector>.ipynb`, committed
unexecuted); `scripts/snapshot_register.py` dumps the decision tables as text, to show that a cleanup of them changes
no value; `scripts/talys_compound.slurm` runs `talys_compound.py run` on a slurm node (submit from the repository
root, logs to `logs/`).

## Review tools

`nn_corpora.review` reads the written data (and, for a trace, EXFOR); it never builds data.

| tool | what |
|---|---|
| `nn_corpora.review.trace` | `python -m nn_corpora.review.trace KEY [--corpus elm] [--from canonical\|raw] [--plot DIR]`: a record's chain step by step from the canonical (converted) or raw EXFOR points, with the code location of each step and of the names its reason cites, and a figure of each step's changes; records with a `drop`, `window` or `combine` are replayed from EXFOR |
| `nn_corpora.review.plots`, `nn_corpora.review.common` | figures of the curated data: differential per observable and energy slot, integral per sector, sector overviews, the σ_tot averaging per set (`nn_corpora.averaging`); colour = normalisation group |
| `nn_corpora.review.items`, `nn_corpora.review.producers`, `nn_corpora.review.page`, `scripts/review.py` | the per-system review: `python scripts/review.py --corpus elm --system Pb_208 [--build DIR] [--out DIR] [--levels decide,look] [--inputs FILE]` collects the review items of a build (every note a review tool makes about a system or a data set, level `decide` / `look` / `info`) into `<out>/review_items.json` (and `review_items.md`, one section per producer), and writes one HTML dossier per system: the decide items first, the system's rules (window rows with the evidence figure drawn from the build, composition after the 1 % cut, the normalisation groups with their colours, the correlated terms of its σ_tot records with the correlation of their points, and with `--consistency` the consistency report's keep list and links), the curated figures (colour = normalisation group, marker = subentry, lighter fill = a flagged run, open = excluded, a window band a labelled bar, numbered badges on the data sets with notes; σ_tot and σ_R one panel per energy decade; an isotope that is most of its element with the element's data in grey), one row per data set (status, EXFOR → curated from the chain, trace with the record's correlated error terms, items, verdict cell) and the σ_tot averaging (±I and ±3I marked); `systematics.html` explains every correlated systematic with worked examples from the build (`nn_corpora.review.systematics`); `--all` writes the index (`--dossiers`: every dossier). Items never go into records. Verdicts: `<stem>_verdicts.csv`, merged into [docs/curation/review_log.md](curation/review_log.md) by `--merge-verdicts`. See "Review items" below |
| `nn_corpora.review.band` | where a record says it lies in a window band (the field names of `nn_corpora.windows`: `curation.window_band` on angular records, `selection.band_e_range_MeV` on integral records; status is only `use` or `excluded`) |
| `nn_corpora.flags`, `spec/flags.csv` | the EXFOR flags that mark separate runs: one row per (subentry, flag value), kind `run` / `drop` / `keep` with its reason; `elm_curate.split_runs` and `integral_curate.split_runs` write one record per run (docs/METHODS.md, Runs of a data set). The change gate's `flag split` category is keyed on this table |
| `nn_corpora.norm_groups` | the angular normalisation groups: `build.py` writes them after a corpus's angular sectors (docs/METHODS.md); the `norm_groups` review-item producer marks an entry whose subentries fall into separate groups by reference |
| `nn_corpora.review.odd_a` | the odd-A composition of natural and composite samples: the odd-A isotopes and their weight after the calibration's composition cut per (corpus, system, projectile, sector), and how sensitive the sector is to target spin; read by the `odd_a` review-item producer (5 % or more: look) |
| `nn_corpora.review.changes`, `scripts/system_changes.py` | the rebuild's change gate: `python scripts/system_changes.py --base REV --allow FILE [--new DIR] [--out LOG] [--check]` compares two builds of `data/` and puts every difference into a named category (FLAG, finite-error exclusion, new data, stable sort, error column, S7 restore, newly readable (v1.4), normalisation groups, window band, window, text-only) from the exact lists of the allow file and the new build's window table; `--check` fails on anything uncategorised. Its report is a log (never written under `data/`, `docs/`, `notebooks/`, `spec/` or `evidence/`) |
| `nn_corpora.review.kd03`, `scripts/kd03_cache.py` | KD03 curves drawn behind the data (never a curation input), computed with jitr as elm_predict computes them; cached in `NN_REVIEW_CACHE` (default `build/review/kd03_cache`); `scripts/kd03_cache.slurm` fills the cache as a slurm array |
| `nn_corpora.review.consistency`, `nn_corpora.review.sector_report`, `scripts/consistency_report.py` | the error-floor and consistency report of an integral sector (a review aid; it changes no data): `python scripts/consistency_report.py --build DIR --corpus elm --sector neutron_total --out DIR` (or `--all`) writes `<out>/<corpus>/<sector>.html`, its figures and `summary.json` (fits, offsets, proposed keep lists per target); `scripts/review.py --consistency DIR` links the system pages to it |
| `nn_corpora.review.resolution` | the energy and angle resolutions and uncertainties the authors report (EXFOR COMMON / DATA columns and BIB text), for the resolution and shift nuisances |
| `nn_corpora.review.windows_fig` | the window evidence figure of a system, drawn from the build under review (`scripts/windows_evidence.py`'s evidence on its `data/`) |

The KD03 environment: `scripts/review_env.sh [ENV]` builds a venv (default `.venv-review`) with the `review` extra,
which names jitr at its pinned revision, jax-core 18e4975 (KD03 is computed with jitr alone; the core never imports it).
`scripts/review_py.sh` runs that environment's python (`REVIEW_ENV`) with `X43I_DATAPATH` set from `NN_X4DB`, which it
requires: a trace replays from the build's EXFOR database and no other (an `X43I_DATAPATH` from a login profile, which
slurm jobs inherit, may name an older database whose index has rows without data sets). Without jitr everything but
the KD03 curves works.

### Review items

A review item (`nn_corpora.review.items.Item`) says one thing about a system (`corpus`, `system`: the target file
stem), one of its subentries (`subentry`) or one data set (`record`: `common.set_key`, e.g. `10277005 run 1`): `kind`,
`level` (`decide`: an open decision; `look`: worth a look; `info`: context), `title`, `text`, `evidence`, and `source`
(the producer). The dossier puts each item next to the rows of its data set (an item on a subentry goes to every run
of it); system items go to the decisions list or the system's notes. Items live in `review_items.json` next to the
dossiers, never in `data/`.

Producers (`nn_corpora.review.producers`): `windows` (the rows of `spec/windows.csv` with a band, and per system the
final σ_tot use, computed from the build: written from, used from, points in use of the written points, records with
no point in use, data sets that end below the written range; kind `σ_tot use`), `kd03_distance` (a used σ_tot or
σ_R set whose points in use, d = σ/σ_KD03 − 1, are far from KD03, |mean d| over 25 %, or offset as a whole, 20 or
more points with |median d| over 5 % and 75 % on one side: look; a review aid, never a curation input; targets in
KD03's fit range only), `odd_a`, `norm_groups` (shared
angular groups), `duplicates` (a data set whose x, y and y_err repeat another subentry's in the build), `flags`
(`spec/flags.csv` and the records' FLAG notes), `flag_census` (census categories the flag
table does not settle), `preliminary` (EXFOR STATUS (PRELM) and BIB mentions; reads the EXFOR database) and `notes`
(hand-written notes, YAML). Every item states the build as it is: no producer compares with an earlier build (the
change gate, `scripts/system_changes.py`, is a separate tool with its own log). The inputs outside the build are
named in the `--inputs` YAML: `notes`, `census`.

**Adding a producer.** Write one function in `nn_corpora/review/producers.py` (or any module imported before
`items.collect`) and register it; nothing else changes (the CLI, the file, the dossier and the index pick it up):

```python
@producer("my_check")
def my_check(ctx: Context):                 # ctx.build, ctx.records(corpus, stem), ctx.excluded(...), ctx.inputs
    for corpus, stem in ctx.covered():
        for sec, recs in ctx.records(corpus, stem).items():
            for r in recs:
                if looks_odd(r):
                    yield Item(corpus, stem, "my check", "look", "what is odd", "why, with numbers",
                               subentry=r["EXFORAccessionNumber"][:8], record=common.set_key(r))
```

An input outside the build: read `ctx.inputs.get("name")` (yield nothing when it is missing) and add the name to
`INPUTS` in `scripts/review.py`. Test the producer on mock data (`tests/test_review_items.py`).

A notes file is a YAML list (`tests/fixtures/review_notes.yaml` is an example; the real notes are kept outside this
repository): each note targets a system (`system: elm/Pb_0`), a subentry (`subentry`, or `subentries`: placed in
every system whose files hold them) or a data set (`record`: a set key), and has a `level` and a `title`; optional
`kind`, `projectile`, `text` (at most 300 characters; a longer argument goes to `evidence`) and `evidence`. Notes say
what no record and no producer says: `items.collect` refuses a second note with one target and title, and a note
that mostly restates its records' reasons and notes, the flag table or another producer's item. A note without
`text` marks the items of other producers of its `kind` at its place (system, projectile, subentry, data set): they
take its level and its title leads theirs, so a decision on a computed fact (`kind: σ_tot use`, `level: decide`)
carries no numbers that could go stale. A marking note that finds no item stays, with a warning.

The dossier lists the decide and look items; the info items of a row are collapsed under one line, and an info item
that restates the row's chain summary is not shown.

## Coverage of the tabulated corpora

Every row of a spec table either produces data or is an entry of `excluded.json` with a reason and a `category`:

| category | meaning |
|---|---|
| `absent-from-exfor` | the table marks it as not in EXFOR (blank subentry) |
| `x4i3-parse-failure` | the entry is not in x4i3's index or does not parse |
| `subentry-withdrawn` | EXFOR has renumbered or removed the subentry |
| `summed-not-elastic` | the tabulated subentry is elastic plus inelastic scattering summed (`inelastic.NOT_ELASTIC_TABULATED`), and no elastic-only subentry has data at that energy |
| `energy-not-found` | no measurement at that energy within tolerance |
| `uncertainty-unresolved` | several error columns and the preference rule cannot choose |
| `dropped-in-cleaning` | read, but no usable uncertainty, too few angles, or the wrong observable |

`spec/known_missing.csv` is generated from those entries. The build of a tabulated corpus fails when a row is
neither resolved nor listed, so a row that stops resolving (EXFOR revised, a code change) cannot pass unnoticed;
`--allow-unresolved` writes anyway, for a first build. A subentry EXFOR has renumbered within the same entry is
substituted when the energy match is unambiguous, and the substitution is noted in the record.

## Adding a tabulated corpus

A new corpus is a table of EXFOR subentries and energies, curated by the same pipeline as KDUQ, CHUQ and Test, with
an optional evaluated copy.

```bash
uv run python scripts/new_corpus.py NAME --sectors proton_elastic proton_ay   # 1. empty tables spec/NAME_<sector>.csv
#   register NAME in TABULATED in src/nn_corpora/spec.py (the script prints the entry)
#   fill the tables                                                           # 2.
uv run python scripts/build.py --corpus NAME --allow-unresolved               # 3. first build
uv run python scripts/refresh_known_missing.py --corpus NAME                  # 4. after reviewing excluded.json
uv run python scripts/build.py --corpus NAME                                  # 5. checked build (+ NAME_evaluated)
uv run python scripts/build_manifests.py && uv run python scripts/decision_views.py
uv run pytest tests/
```

1. **Register.** The name is lower-case letters and digits, not an existing corpus and not ending in `evaluated`.
   `TabulatedCorpus(name, title, description, source, evaluated_copy=True)`: with `evaluated_copy` the build also
   writes `NAME_evaluated`; `from_supplement` is only for the corpora transcribed from the Pruitt et al. supplement.
   `tests/test_corpus_registry.py` fails on a table of no registered corpus, or a corpus with no table.
2. **Tables.** One row per data set and energy; columns in order: `corpus`, `sector`, `projectile`, `target_A`,
   `target_Z` (`target_A = 0` for a natural target), `target_label` (`208Pb`, `natNi`), `energy_mev` (lab, as the
   source gives it; matched within a tolerance), `energy_hi_mev` (only in `neutron_total` and `proton_reaction`: the
   range's upper end), `subentry` (8 characters; blank if the source lists a set EXFOR lacks), `pointer` (where one
   subentry holds several data sets), `pdf_page` (optional). `spec.validate_sector` checks the header, consistency
   with the file name, targets, energies, formats and duplicates.

   | sector | stored as |
   |---|---|
   | `neutron_elastic` | dσ/dΩ in b/sr against CM angle |
   | `neutron_ay`, `proton_ay` | analysing power against CM angle |
   | `neutron_total` | σ_tot in b against lab energy, trimmed to the tabulated range, at most one point per MeV |
   | `proton_elastic` | ratio to Rutherford against CM angle |
   | `proton_reaction` | σ_R in b against lab energy, trimmed to the tabulated range |
3. **Inspect.** The build prints the rows that did not resolve; `excluded.json` holds them with their reasons.
   `nn_corpora.plotting.record_figures(plotting.load_records("data/NAME/SECTOR"))` plots the records.
4. **Unresolved error columns.** Where `nn_corpora.errors` cannot choose (label preference `ERR-T`, `±DATA-ERR`,
   `DATA-ERR`, `ERR-S`, `ERR-DIG`, `ERR-SYS`), add an `Override` for `(NAME, sector, entry or subentry)` in
   `src/nn_corpora/overrides.py`, citing ERR-ANALYS or the publication (`parsing_kwargs`, `scale_by` or `drop`).
5. **The evaluated copy.** `tests/test_reader_errors.py` audits it: no record may rest on EXFOR's reader
   (digitisation) uncertainty alone. For each record it lists, add the authors' statement as a rule in
   `src/nn_corpora/author_errors.py` (`PER_PAPER` for an uncertainty in the text, `COLUMNS` / `COMMON` for
   mislabelled columns, `NORM` / `NORM_AY` for a normalisation), with its source in
   `evidence/author_uncertainty_sources.md`, or put the subentry in `decisions.DROP_FLAGGED` if the source gives
   nothing usable. The rules apply to every evaluated corpus holding the subentry: rebuild them and compare with
   `scripts/diff_chain.py --numeric`.
6. **Manifests and README.** Add the corpus to the README's table.
