# The chain: how every record was made

Every record carries a `chain`: the list of steps that turn the EXFOR data set into the record, in order, from the
`read` of the data set to the last evaluation or model step. Every data set a build reads but does not write is an
entry of `data/<corpus>/excluded.json` whose chain ends in an `exclude` step. So any change to the data is a step with
its parameters and its reason, and the data document themselves: `docs/generated/<corpus>/DECISIONS.md` lists every
step after `convert` and every exclusion, grouped by reason.

Code: `src/nn_corpora/chain.py` (the step classes, `STEPS`, `Chain`). Tools: `scripts/trace.py` prints a record's
chain; `scripts/check_chain.py --replay --inverse` replays every chain from EXFOR and undoes the invertible steps;
`scripts/diff_chain.py` compares two data trees (docs/PIPELINE.md).

## Steps

A step is a JSON object with its `op`, its `stage`, its `reason` and its parameters. Fields equal to their default are
omitted (the `stage` of most steps, an empty reason, `errors: true`, ...), so a step reads as what is particular to it.
Index lists (`idx`, `removed`, `order`) are written as runs, `"0-4,7,9-12"`. `describe()` is the step's one-line text
followed by its reason; `str(step)` is the text alone.

The stage says what kind of change a step is:

| stage | what | ops |
|---|---|---|
| `read` | the data set as EXFOR gives it | `read` |
| `convert` | units, frame, ratio to Rutherford, the default normalisation, sparse or blank points: no judgement about the data | `frame`, `ratio`, `round`, `scale`, `norm`, `drop` |
| `curate` | decisions about these data: repairs, author uncertainties, windows, selections | most ops |
| `evaluate` | the ELM calibration evaluation applied to the ELM family: added uncertainties, the error floor, points removed | `error_add`, `error_floor`, `drop` |
| `model` | a model prediction added to or subtracted from the data | `add_model` |

A review starts after `convert`.

A step is invertible when `undo` restores the points before it; such a step stores what it needs (a factor, the
kinematics, or the uncertainties `before` it at the points it changed). Steps that discard points or merge data sets
record what they removed and have no inverse.

### read

Stage `read`; not invertible (it is the head). Fields: `source` (the reader: `exfor_entry` for angular data sets
read with exfor_tools, `integral_set` for the integral sectors, `doering` for the thesis tabulation), `args` (entry,
subentry, reaction, quantity, parsing settings, the data set's rank in the parse), `chain_version`. Replaying it
needs the EXFOR database. The reason, where given, names the uncertainty column read.
Example: `read O0032002 (exfor_entry)`.

### drop

Stage `curate` (or `convert` for blank and sparse points, `evaluate` for points the ELM evaluation removes); not
invertible. Fields: `removed` (indices into the points as they were), `kind` (`blank`: no value; `bound`: \|A_y\|
above `limit`; `angle`: x below `limit`; `downsample`: at most `limit` points per MeV; `band`: x inside `band`, the
part of a system's integral energy window above the floor (lo <= x < hi);
`point`: points named one by one; `flag`: points whose EXFOR flag `spec/flags.csv` marks as not data; `duplicate`:
rows repeated in every column, removed from a run after its `split`) and the reason.
Example: `drop 3 pt (single points): ...`, `drop 41 pt (at most 1 per MeV): ...`.

### split

Stage `curate`; not invertible. One run of a data set whose EXFOR flags mark separate runs (`nn_corpora.flags`,
`spec/flags.csv`): keeps the points of run `run` (a flag value, or `main` for the points with no run flag);
`removed` records the points of the other runs. It follows the parent's read (and any read-stage drop), so each run's
chain replays from the parent's read; the record carries the same `run`.
Example: `run 2 of the data set (8 pt of other runs left out): separate measurement: Measurement 2`.

### window

Stage `curate`; not invertible. Keeps the points with `lo <= x <= hi` (either bound may be absent); `removed`
records which went; `units` (MeV, MeV/u, deg). Used for energy ranges, the write cut of a system's integral energy
window (docs/METHODS.md, Energy windows) and the hold-out energy start.
Example: `window ≥ 0.64 MeV: written from 0.64 MeV, one factor-2 bin below the integral window's edge 1.28 MeV, ...`.

### sort

Stage `curate`; invertible. `order` is the permutation (new position i takes old point `order[i]`), `key` the field
sorted by. The integral sectors sort by energy; angular data are put in order by `combine` (merge).
Example: `sort by x`.

### scale

Stage `curate` (`convert` for unit changes); invertible. Multiplies values, and uncertainties if `errors`, by
`factor`, at `idx` (absent: every point); `units` names the unit change the factor makes.
Example: `scale ×0.001 (units mb/sr → b/sr)`, `scale ×0.65 at 1 pt: 50.7 deg point corrected from 286 to 186 mb/sr ...`.

### frame

Stage `convert`; invertible. `kind`: `lab_to_cm` (angles and, if `values`, cross sections with the Jacobian; the
masses of `target`, `projectile`, `ejectile`, `residual` and the energy are stored), `relabel` (angles EXFOR codes
lab that are CM: no arithmetic) or `inverse_to_forward` (beam on hydrogen to the equal-velocity proton energy).
Method: docs/METHODS.md.
Example: `frame lab → CM (angles and values)`.

### ratio

Stage `convert`; invertible. Divides values and uncertainties by the Rutherford cross section at each CM angle
(`E`, `target`, `projectile` stored).
Example: `ratio to Rutherford`.

### round

Stage `convert`; treated as invertible within 1e-10 relative. Rounds every number to `decimals` places, as an earlier
JSON writer of the angular records did. The current writers do not round, so no record built now carries it; it stays
so that older chains load and replay.
Example: `round to 10 decimals (JSON writer)`.

### norm

Stage `curate` (`convert` when `default` is true: the default assigned where EXFOR reports none); invertible. Sets
the fractional normalisation uncertainty to `to`; `before` is what it was.
Example: `normalisation 5 % (default)`, `normalisation 3 %: the authors' stated normalisation (...)`.

### error_set

Stage `curate`; invertible. Replaces the uncertainties at `idx` by `values` (one value for all, or one per index);
`before` holds the old ones; `from_subentry` names the data set the values come from, if another.
Example: `set uncertainty at 12 pt: the authors' total: Wassenaar et al., JPG 15 (1989) 181, p.5`.

### error_add

Stage `evaluate`; invertible. Adds an uncertainty in quadrature at `idx`: `added` (absolute) or `frac * |y|`;
`before` holds the old ones.
Example: `add 3 % uncertainty in quadrature at 20 pt: ...`.

### error_floor

Stage `evaluate`; invertible. Raises uncertainties below `frac * |y|` to it; `idx` and `before` are the points raised
and their old uncertainties. Applied by the ELM evaluation (`nn_corpora.elm_evaluation`); why 2 %: docs/METHODS.md.
Example: `error floor 2 % (5 pt raised): relative error floor for the ELM calibrations: ...`.

### add_model

Stage `model`; invertible. Adds `sign * values` (a model prediction at the points) to the values and `err_frac` of
it in quadrature to the uncertainties; `model` names the model and its version; `before` holds the old
uncertainties. The stored values are replayed, never recomputed.
Example: `subtract TALYS 1a2b3c4 compound elastic (...)`.

### combine

Stage `curate`; not invertible. Several data sets become one. `inputs` are the chains of the inputs (each replayed
first); `how`: `merge` (concatenate, then sort by x: pointers of one subentry that are one measurement), `average`
(the 1/σ²-weighted mean on common x: pointers that measure the same quantity) or `replace` (values taken from another
source, e.g. a thesis tabulation, where the input's own uncertainties come instead).
Example: `average 2 data sets: ...`.

### exclude

Any stage; not invertible; the last step of an entry of `data/<corpus>/excluded.json`, never of a record. The whole
data set is left out of the corpus; `register` and `key` name the decision table and key that hold the decision, where
one does (`elm.EXCLUDED_NN`, `"14317"`); a rule applied to every data set (too few angles, no uncertainty, a parse
failure) has none. The stage says when: `read` (the entry does not parse, or the index row is not a data set of this
sector), `convert` (no usable uncertainty, too few points), `curate` (a decision about these data), `evaluate` (the ELM
evaluation).
Example: `exclude the data set (elm.EXCLUDED_NN 14317): duplicate`.

## excluded.json

One file per corpus, a section per sector:

```json
{"corpus": "elm", "sectors": {"charge_exchange": {
  "read": 42, "written": 32, "excluded_count": 10, "combined": 0,
  "excluded": [{"subentry": "T0162002", "entry": "T0162", "target": "Zr-90", "projectile": "proton",
                "quantity": "dXS/dA", "energy": 200.0,
                "chain": [{"op": "read", ...},
                          {"op": "exclude", "register": "elm.EXCLUDED_PN", "key": "T0162",
                           "reason": "dominated by Gamow-Teller strength, not the isobaric analog state"}]}]}}}
```

Per sector, `read = written + excluded + combined`: `combined` counts the data sets merged into another record
(`combine`); a set is counted in the corpus that writes it. `tests/test_exclusions.py` checks this against the
records on disk, that every key of the hand-curated drop tables names a data set the build read, and that no data set
is left out twice. The data sets of one subentry left out at many incident energies by one rule (a light-target
excitation function read as one-angle distributions) are one entry with `energies` and `count`; `excluded` in the
balance counts data sets. The
tabulated corpora's entries also carry `category` and `spec_row` (the spec table's row); `spec/known_missing.csv` is
generated from them (`scripts/refresh_known_missing.py`).

Records kept in a corpus but not for use (the ELM family's `curation.status: "excluded"`) are records, not
exclusions: their reasons are in the `curation` block (docs/RECORD_SCHEMA.md).

## What is not a step

Metadata that describe the data without changing a number: `composition` and `natural_target`, the target
relabelling of natural samples, `normalization_components`, `regions`, `selection` and `default_use_e_range_MeV`,
`core`, the `curation` block (status, flags, reasons), `out_of_domain`, `summed_excitation_max_MeV`,
`value_frame_unresolved`, `notes`. The curation status set by an energy window (`excluded`) and the band marks
(`curation.window_band`, `selection.band_e_range_MeV`) are among them.
They are documented in docs/RECORD_SCHEMA.md; their methods in docs/METHODS.md.

## Reason style

A reason says why, in a phrase a reader can check without anything else open:

- self-contained: state the fact ("no uncertainty given in EXFOR or the paper"), or cite the publication ("Wassenaar
  et al., JPG 15 (1989) 181, p.5") or an `evidence/` anchor (`evidence/e_low.md#40ca`) for what does not fit in a
  phrase;
- no history: no dates, no review or decision labels, no names of who decided, no "was"/"now";
- no internal names: no decision-table names (the `exclude` step's `register` holds those), no `docs/` paths;
- the parameters go in the step's fields, not the reason (`kind`, `limit`, `units`, `from_subentry`).

`tests/test_reason_hygiene.py` checks every reason in `data/` against these rules.
