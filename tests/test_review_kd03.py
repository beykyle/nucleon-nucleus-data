"""The KD03 overlay (nn_corpora.review.kd03, jitr alone) equals elm_predict's KD03 (rxmc on jitr) at shared points
(review environment: jitr at the review extra's pin, scripts/review_env.sh; the comparison with elm_predict needs its
environment and ELM_PREDICT_DIR, skipped elsewhere)."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pytest

from nn_corpora.review import kd03  # noqa: E402


def test_kd03_needs_jitr_only():
    src = Path(kd03.__file__).read_text()
    assert "import rxmc" not in src and "from rxmc" not in src
    assert not any("rxmc" in line for line in (Path(__file__).resolve().parents[1] / "pyproject.toml").read_text()
                   .splitlines() if not line.lstrip().startswith("#"))


#: the tests that compute KD03 need jitr at the revision of the cache key (review env, scripts/review_env.sh)
pinned = pytest.mark.skipif(not kd03.available(), reason=f"jitr is not at {kd03.JITR_REV[:9]}")

#: the elm repository's calibrations/elm_predict and calibrations/diagnostics_s4/averaging (skipped when unset)
ELM_PREDICT = Path(os.environ.get("ELM_PREDICT_DIR", "/nonexistent"))
DIAG_KD = Path(os.environ.get("NN_AVERAGING_DIAG", "/nonexistent")) / "out" / "kd03_fine.npz"


@pinned
def test_sigma_r_does_not_depend_on_what_was_computed_before():
    """sigma_R in one process equals sigma_R computed first, after angular curves and sigma_tot (relative 1e-10 where
    sigma_R is above 1e-6 b; below that, deep under the Coulomb barrier, sigma_R is round-off of 1 - |S|^2)."""
    E = np.array([1.6, 5.0, 12.0, 30.0, 62.6, 150.0])
    first = kd03.compute_integral("reaction", "p", 208, 82, E)
    kd03.compute_angular("ratio", "p", 208, 82, 21.0, kd03.THETA)
    kd03.compute_angular("dsdo", "n", 12, 6, 14.1, kd03.THETA)
    kd03.compute_integral("total", "n", 208, 82, np.array([0.85, 7.0, 60.0]))
    after = kd03.compute_integral("reaction", "p", 208, 82, E)
    big = first > 1e-6
    assert big.sum() >= 4
    np.testing.assert_allclose(after[big], first[big], rtol=1e-10)
    np.testing.assert_allclose(after, first, rtol=0, atol=1e-12)


@pytest.fixture(scope="module")
def ep():
    if not kd03.available():
        pytest.skip(f"jitr is not at {kd03.JITR_REV[:9]}")
    if not (ELM_PREDICT / "elm_predict" / "observables.py").exists():
        pytest.skip("elm_predict not available")
    pytest.importorskip("rxmc")
    sys.path.insert(0, str(ELM_PREDICT))
    from elm_predict import observables as O  # noqa: E402

    from jitr.optical_potentials import kduq  # noqa: E402

    return O, kduq


@pytest.mark.parametrize("obs,kind,nuc,A,Z,E", [("ratio", "elastic_ruth", "p", 40, 20, 30.0),
                                               ("ratio", "elastic_ruth", "p", 208, 82, 65.0)])
def test_angular_matches_elm_predict(ep, obs, kind, nuc, A, Z, E):
    O, kduq = ep
    th = np.array([10.0, 30.0, 60.0, 90.0, 140.0])
    m = O.make("kduq", kind, nuc, kd03.SETTINGS["elastic"])
    pred, _ = O.bind(m, kind, th, O.meta_for(kind, nuc, A, Z, E, None))
    ref = pred(*kduq.get_kd03((1, 1) if nuc == "p" else (1, 0)))
    np.testing.assert_allclose(kd03.compute_angular(obs, nuc, A, Z, E, th), ref, rtol=1e-12)


@pytest.mark.parametrize("kind,nuc,A,Z", [("total", "n", 208, 82), ("reaction", "p", 40, 20)])
def test_integral_matches_elm_predict(ep, kind, nuc, A, Z):
    O, kduq = ep
    E = np.array([5.0, 12.0, 30.0, 55.0])
    m = O.make("kduq", kind, nuc, kd03.SETTINGS[kind])
    pred, _ = O.bind(m, kind, E, O.meta_for(kind, nuc, A, Z, None, None))
    ref = pred(*kduq.get_kd03((1, 1) if nuc == "p" else (1, 0)))
    np.testing.assert_allclose(kd03.compute_integral(kind, nuc, A, Z, E, split=()), ref, rtol=1e-12)


@pinned
def test_cached_sigma_tot_matches_the_averaging_diagnostic():
    """The cached overlay on the standard grid (two calls, split at 60 MeV) against the averaging diagnostic's KD03
    (jitr directly, fixed 22 fm mesh) at shared energies."""
    if not DIAG_KD.exists():
        pytest.skip("diagnostic KD03 not available")
    r = kd03.integral("n", 208, 82, compute=False)
    if r is None:
        pytest.skip("KD03 cache not filled (scripts/kd03_cache.slurm)")
    E, s = r
    z = np.load(DIAG_KD)
    np.testing.assert_allclose(E[:3000], z["E"], rtol=1e-12)
    np.testing.assert_allclose(s[:3000], z["sig_82_208"], rtol=1e-4)
