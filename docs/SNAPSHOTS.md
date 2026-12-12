# Snapshots and the corpus reader

A calibration should read its data from a frozen copy, not from a working tree that moves. `nn_corpora.snapshot`
makes that copy and `nn_corpora.read` reads it (or `data/` directly). Both need only numpy and periodictable (the
core install, no `curate` extra and no exfor_tools submodule).

## What a snapshot is

A read-only directory holding some `data/` paths at one commit of this repository, with the leading `data/`
stripped (`snap/elm/neutron_total/Ca_40.json` is `data/elm/neutron_total/Ca_40.json`), plus a manifest
`snap/snapshot.json`:

```json
{
 "nnd_commit": "6f9ace30e6472cd7ec8f152d4ca9a5f3c879a574",
 "paths": ["data/elm"],
 "created": "2026-12-09T15:00:00+00:00",
 "content_hash": "<64 hex>",
 "files": {"elm/neutron_total/Ca_40.json": "<sha256>", "...": "..."}
}
```

**What the hash covers.** `files` maps every file in the snapshot except the manifest to its sha256.
`content_hash` is the sha256 of the lines `"<file sha256>  <relative path>\n"`, one per file, sorted by relative
path. It covers file contents and names only: not the commit, the creation time or the permissions. Two snapshots
of the same files have the same hash.

## Export

```bash
uv run nnd-snapshot export --path data/elm --out ../calibrations/my_run/corpus             # HEAD
uv run nnd-snapshot export --ref origin/main --path data/elm --path data/test_evaluated/neutron_total --out DIR
```

From Python: `snapshot.export(ref="HEAD", paths=["data/elm"], out=DIR)`, which returns the manifest. `out` is a
required keyword argument (as `--out` is required on the command line): there is no default directory.

- Files come from the commit (`git archive`), never from the working tree.
- Exporting `HEAD` while the exported paths have uncommitted changes is refused (`--allow-dirty` overrides), so
  that `nnd_commit` names what you meant to export. Commit first.
- `out` must not exist. Export writes a temporary directory beside it and renames it into place, so an interrupted
  export leaves nothing behind.

## Verify

```bash
uv run nnd-snapshot verify DIR [DIR ...]       # exits non-zero on any mismatch
```

`snapshot.verify(DIR)` re-hashes the directory and returns the problems (empty if none): changed, missing or
unexpected files, or a manifest whose `content_hash` does not match its own file list. It needs only the directory,
not git. `verify` only checks the directory against its own manifest, so it cannot detect files tampered with and a
manifest rewritten to match; calibrations should record the snapshot's `content_hash` in their own config and compare
`Snapshot.content_hash` (or `snapshot.json`) to it when they load.

## Read

```python
from nn_corpora import read, spec

snap = read.Snapshot.open("../calibrations/my_run/corpus")   # verifies first; verify=False skips it
nt = snap.load("elm", "neutron_total", targets=[(208, 82)])
nn = read.load(spec.DATA_DIR, "elm", "elastic_diff_xs_direct", projectile="neutron")   # the working tree
```

`snap.content_hash` and `snap.nnd_commit` come from the manifest. Each record becomes a `read.Measurement` with
typed fields: `corpus`, `sector`, `subentry` (and `entry`), `target` (A, Z; A = 0 natural), `projectile`, `type`,
`x`, `y`, `y_err`, `x_err`, units, `norm_err` (the fractional normalisation as written; **`None` if the record has
none**, so handle it, e.g. `m.norm_err_or(0.05)`), `energy` and `energy_err` (angular records), `ex_energy` (charge
exchange), `notes`, `source`. Everything else is passed through unchanged in `extra` (read with `m.get(name)`):
every per-point `data` array as a float array (blank → NaN), other `data` values as stored (e.g.
`compound_uncertainty`), and every unmapped top-level key (e.g. `natural_target`, `summed_excitation_max_MeV`).
Fields added to records later reach users without a reader change. `payload` is the record as stored.

"Per-point" is decided by length alone: a `data` list of numbers (or blanks) whose length equals `len(x)` becomes a
float array; a list of another length, or with non-numeric entries, stays as stored. A numeric list that is not
per-point but happens to have `len(x)` entries is therefore converted too (harmless for the current records; a
future field of that kind should be a dict or sit at the top level).

The reader selects by corpus, sector, target and projectile only. Energy windows, compound-elastic cuts, minimum
point counts and normalisation grouping are a calibration's choices.

Snapshots made before this module (the `corpus_<sha7>.json` pointers of the archived ELM calibrations) use a
different format and hash; those calibrations keep their own `make_corpus_snapshot.py` to check them.
