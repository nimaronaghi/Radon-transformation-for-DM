"""The isotropy test: exact maximization, calibration and agreement with the Asimov limit."""

import numpy as np
import pytest

from dm_radon.sky import sky_grid
from dm_radon.statistics import (
    _maximize_mixture,
    asimov_events,
    events_to_reject_isotropy,
    isotropy_test_statistics,
    kl_divergence,
    kl_from_isotropy,
    median_significance,
)


def _dipole(amplitude=0.8, nlon=24, nlat=12):
    grid = sky_grid(nlon, nlat)
    weights = 1.0 + amplitude * grid["directions"][:, 1]
    return weights / weights.sum()


def test_kl_divergence_properties():
    p = _dipole()
    assert kl_divergence(p, p) == pytest.approx(0.0, abs=1e-15)
    assert kl_from_isotropy(p) > 0
    q = p.copy()
    q[0], q[1] = 0.0, q[1] + q[0]
    assert kl_divergence(p, q) == np.inf


def test_isotropic_maps_never_reject():
    p = np.full(288, 1.0 / 288)
    assert asimov_events(p) == np.inf
    assert events_to_reject_isotropy(p) == np.inf
    np.testing.assert_array_equal(isotropy_test_statistics(p, 50, 20, np.random.default_rng(1)), 0.0)


def test_exact_mixture_maximum_matches_a_dense_grid_search():
    rng = np.random.default_rng(11)
    excess = rng.uniform(-1.0, 4.0, size=(25, 40))
    ts, mu = _maximize_mixture(excess)
    grid = np.linspace(0.0, 1.0, 20001)
    brute = 2.0 * np.log1p(grid[None, :, None] * excess[:, None, :]).sum(axis=2)
    np.testing.assert_allclose(ts, brute.max(axis=1), rtol=1e-6, atol=1e-8)
    assert np.all((mu >= 0) & (mu <= 1)) and np.all(ts >= 0)


def test_cell_counts_and_events_give_identical_statistics():
    p = _dipole()
    rng = np.random.default_rng(4)
    cells = rng.choice(p.size, size=(6, 30), p=p)
    excess = p * p.size - 1.0
    by_event, _ = _maximize_mixture(excess[cells])
    counts = np.stack([np.bincount(row, minlength=p.size) for row in cells]).astype(float)
    by_cell, _ = _maximize_mixture(np.broadcast_to(excess, counts.shape), counts)
    np.testing.assert_allclose(by_event, by_cell, rtol=1e-12)


def test_monte_carlo_approaches_the_asimov_count():
    p = _dipole(0.5)
    mc = events_to_reject_isotropy(p, 3.0, n_realizations=3000, seed=7)
    assert mc == pytest.approx(asimov_events(p, 3.0), rel=0.1)
    assert events_to_reject_isotropy(p, 5.0, n_realizations=1000, seed=7) > mc


def test_results_are_reproducible_for_a_fixed_seed():
    p = _dipole(0.3)
    assert (median_significance(p, 40, 500, seed=3) == median_significance(p, 40, 500, seed=3))
    assert (events_to_reject_isotropy(p, 3.0, 500, seed=3)
            == events_to_reject_isotropy(p, 3.0, 500, seed=3))


@pytest.mark.parametrize("probabilities", [[1.0], [0.5, 0.6], [-0.1, 1.1], [np.nan, 1.0]])
def test_invalid_probabilities_are_rejected(probabilities):
    with pytest.raises(ValueError):
        asimov_events(probabilities)


def test_a_single_event_can_be_enough():
    # Every event lands in one of 288 cells: one event gives TS = 2 ln 288, Z = 3.37.
    p = np.zeros(288)
    p[17] = 1.0
    assert events_to_reject_isotropy(p, 3.0, n_realizations=50) == 1
    assert events_to_reject_isotropy(p, 5.0, n_realizations=50) == 3
