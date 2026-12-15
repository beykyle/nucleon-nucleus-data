"""Review tooling for the curated corpora (Kyle 12-11/12-12; plan section 2.1-2.3).

- ``trace``: what the curation did to a data set, step by step (``python -m nn_corpora.review.trace``);
- ``plots``: figures of the curated JSON (differential, integral, sector overview, sigma_tot averaging);
- ``kd03``: KD03 curves (jitr / rxmc, as elm_predict computes them; optional, cached);
- ``dossier``: one notebook per system (``scripts/make_dossiers.py``);
- ``items``, ``producers``, ``page``: the review items of a build and the per-system HTML dossiers and index
  (``scripts/review.py``).

Only ``kd03`` needs the review extra (jitr, rxmc: ``scripts/review_env.sh``); everything else reads the JSON.
"""
