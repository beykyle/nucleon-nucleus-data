# Snapshots and the corpus reader

A calibration should read its data from a frozen copy, not from a working tree that moves. `nn_corpora.snapshot`
makes that copy, and `nn_corpora.read` reads it (or `data/` directly). Both need only numpy and periodictable (the
core install, no `curate` extra and no exfor_tools submodule).

## Snapshots

A snapshot is part of `data/` at one commit, exported with `git archive` into a read-only directory
`corpus_<sha7>/`, with a pointer file `corpus_<sha7>.json` beside it:

```json
{
 "ref": "origin/main",
 "commit": "6f9ace30e6472cd7ec8f152d4ca9a5f3c879a574",
 "repo": "/path/to/nucleon_nucleus_data",
 "paths": ["data/elm"],
 "content_hash": "8c5b184ab3789689",
 "files": 85,
 "remote": "https://github.com/beykyle/nucleon-nucleus-data"
}
```

`repo` is the clone the snapshot was made from, `remote` (written by new exports when `origin` is a GitHub URL;
absent in older pointers) the public URL to clone to re-derive the hash elsewhere. Neither enters the hash.

- The leading `data/` is stripped: `corpus_6f9ace3/elm/neutron_total/Ca_40.json` is
  `data/elm/neutron_total/Ca_40.json` at that commit. Several paths can be exported together (e.g. `data/elm` and
  `data/test_evaluated/neutron_total`).
- Paths must lie under `data/` and must not overlap (`data/elm` with `data/elm/neutron_total` is refused).
- Export is atomic: the tree is written to a temporary directory beside the destination and renamed into place, then
  the pointer (also by rename); an interrupted export leaves nothing behind.
- Export reads the object store only. The working tree, and the branch it has checked out, are never read, so a
  checkout on a working branch is safe to export from. The ref must be given.
- **Content hash:** defined on the `git archive` output of the commit, so `.gitattributes` `export-ignore` or
  `export-subst` on these paths would change it (this repository sets neither). It is sha256 of the `sha256sum`-style listing `"<sha256>  ./<relative path>\n"` of every file, in
  path order (path components compared in turn, as `pathlib` orders paths), first 16 hex digits. This is the
  definition the ELM calibrations' `make_corpus_snapshot.py` used. Every pointer they wrote (17 distinct
  commit/path combinations, 2026-10-15 to 2026-12-01) verifies unchanged, both from its directory and re-derived
  from its commit ([tests/test_snapshot.py](../tests/test_snapshot.py)).

```bash
uv run nnd-snapshot export --ref origin/main --path data/elm --dest ../calibrations/my_run   # corpus_<sha7>{,.json}
uv run nnd-snapshot verify ../calibrations/my_run/corpus_<sha7>.json                        # hash the directory
uv run nnd-snapshot verify ../calibrations/my_run/corpus_<sha7>.json --from-git             # re-derive from git
```

If the snapshot already exists, `export` verifies it instead of rewriting it. `--from-git` needs a clone that
contains the commit: `--repo`, else the pointer's `repo` if it is a git repository on this machine, else the
checkout `nn_corpora` runs from. An installed copy outside a checkout has none: clone the pointer's `remote` and pass
`--repo`. A ref that is not in the clone gives a clear error (fetch it first). `verify` exits non-zero on any
mismatch. From Python: `snapshot.export(ref, paths, dest)`, `snapshot.verify(pointer, from_git=False)`,
`snapshot.content_hash(directory)`, `snapshot.git_content_hash(commit, paths)`.

To check pointer files kept elsewhere (e.g. a calibration tree), list their directories in
`NND_SNAPSHOT_POINTERS` (colon-separated) and run `pytest tests/test_snapshot.py`.

## Reader

```python
from nn_corpora import read, spec

snap = read.Snapshot.open("corpus_6f9ace3.json")          # verifies the content hash first
nt = snap.load("elm", "neutron_total", targets=[(208, 82)])
nn = read.load(spec.DATA_DIR, "elm", "elastic_diff_xs_direct", projectile="neutron")   # the working tree
```

Each record becomes a `read.Measurement` with typed fields: `corpus`, `sector`, `subentry` (and `entry`), `target`
(A, Z; A = 0 natural), `projectile`, `type`, `x`, `y`, `y_err`, `x_err`, units, `norm_err` (the fractional
normalisation as written, the default where the authors give none, see `notes`; `None` if the record has no
normalisation field), `energy` and `energy_err` (angular records), `ex_energy` (charge exchange), `notes`, `source`.
Everything else goes to `extra`, unchanged by the reader:
- every per-point `data` array of the record's length, as a float array (blank → NaN); today `y_measured`,
  `compound_elastic`, `ce_fraction`, `ce_fraction_model`, `talys_model`, `y_err_before_compound`,
  `y_err_before_floor`, `y_err_before_added_error`; fields added later (e.g. `y_err_stat`, `y_err_sys_point`,
  `energy_resolution`) arrive the same way; non-numeric per-point lists (e.g. a region flag) stay lists;
- other `data` values as stored: `compound_uncertainty` (the TALYS compound-elastic scale), and
  `systematic_offset_error` (an additive offset uncertainty in y units, part of exfor_tools' schema; written only
  where a source states one, and no record in `data/` carries it today);
- every top-level key the reader does not map (`natural_target`, `summed_excitation_max_MeV`, and later e.g.
  `norm_group`, `composition`).

`payload` is the record as stored.

The reader selects by corpus, sector, target and projectile only. Energy windows, compound-elastic cuts, minimum
point counts and normalisation grouping are a calibration's choices and stay in the calibration.
