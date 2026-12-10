"""nn_corpora.fluctuation on synthetic data (mock cross sections; no EXFOR values)."""
import numpy as np
import pytest

from nn_corpora import fluctuation as fl


def smooth(E):
    return 4.0 + 2.0 / np.sqrt(E)


def ladder(E, spacing, gamma, peak, seed=1):
    """A smooth curve plus a ladder of Lorentzian resonances (spacing and width in MeV, at E = 1 MeV, both scaling
    as sqrt(E)), the kind of structure an averaged optical model does not resolve."""
    rng = np.random.default_rng(seed)
    centres = np.cumsum(rng.exponential(spacing, size=int(4 * E.max() / spacing) + 10))
    y = smooth(E).copy()
    for c in centres[centres < E.max() * 1.1]:
        g = gamma * np.sqrt(c)
        y += peak * g ** 2 / ((E - c) ** 2 + g ** 2) * rng.uniform(0.5, 1.5)
    return y


@pytest.fixture
def grid():
    return np.geomspace(0.05, 20.0, 20000)


def test_lorentz_average_of_a_constant_is_the_constant(grid):
    y = np.full(grid.size, 3.0)
    a, e, n = fl.lorentz_average(grid, y, 0.01 * y, [0.1, 1.0, 10.0], fl.relative_width(0.05))
    np.testing.assert_allclose(a, 3.0, rtol=1e-12)
    assert np.all(n > 10)
    assert np.all(e < 0.01 * 3.0)


def test_truncation_limits_the_window(grid):
    y = np.where(grid > 5.0, 10.0, 1.0)
    a, _, _ = fl.lorentz_average(grid, y, 0.01 * y, [1.0], fl.relative_width(0.05), truncate=3.0)
    assert a[0] == pytest.approx(1.0)  # 4 MeV away: outside +-3 I


def test_smooth_noisy_data_have_no_excess(grid):
    rng = np.random.default_rng(0)
    y0 = smooth(grid)
    err = 0.02 * y0
    y = y0 + rng.normal(0, err)
    est = fl.estimate_set(("mock", grid, y, err), fl.relative_width(0.05))
    f = [b.fluct for b in est.bins if np.isfinite(b.fluct)]
    assert f and max(f) < 0.005


def test_ladder_fluctuation_falls_with_width_and_energy(grid):
    y = ladder(grid, spacing=0.02, gamma=0.002, peak=6.0)
    err = 0.005 * y
    narrow = fl.estimate_set(("mock", grid, y, err), fl.relative_width(0.01))
    wide = fl.estimate_set(("mock", grid, y, err), fl.relative_width(0.1))
    E = np.array([0.2, 1.0])
    fn, fw = narrow.at(E), wide.at(E)
    assert np.all(np.isfinite(fn)) and np.all(np.isfinite(fw))
    assert np.all(fw < fn)  # wider averaging, less residual fluctuation
    assert fn[0] > 0.02


def test_boundary_finds_the_isolated_resonances():
    E = np.geomspace(0.01, 20.0, 30000)
    y = smooth(E)
    low = E < 0.5
    # isolated resonances (spacing 0.1 MeV) below 0.5 MeV, smooth above
    y = y + np.where(low, ladder(E, spacing=0.1, gamma=0.005, peak=40.0) - smooth(E), 0.0)
    limit, why = fl.boundary([("mock", E, y, 0.005 * y)])
    assert limit is not None and 0.1 < limit <= 0.6, why
    none, _ = fl.boundary([("mock", E, smooth(E), 0.005 * smooth(E))])
    assert none is None


def test_records_are_accepted(grid):
    y = smooth(grid)
    rec = {"EXFORAccessionNumber": "mock", "data": {"x": grid.tolist(), "y": y.tolist(), "y_err": (0.01 * y).tolist()}}
    (est,) = fl.estimate([rec], 0.1)
    assert est.label == "mock" and est.bins
