"""The isotropy test: exact maximization, calibration and agreement with the Asimov limit."""

from math import comb, log, sqrt
from statistics import NormalDist

import numpy as np
import pytest

from dm_radon.sky import sky_grid
from dm_radon.statistics import (
    _fit_crossing,
    _maximize_mixture,
    asimov_events,
    calibrated_significance,
    events_to_reject_isotropy,
    isotropy_test_statistics,
    isotropy_threshold,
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
    # Every event lands in one of 288 cells: one event gives TS = 2 ln 288, a nominal Z = 3.37.
    p = np.zeros(288)
    p[17] = 1.0
    assert events_to_reject_isotropy(p, 3.0, n_realizations=50) == 1
    assert events_to_reject_isotropy(p, 5.0, n_realizations=50) == 3


def test_null_calibration_recovers_the_exact_single_event_p_value():
    # An isotropic event hits the signal cell with probability 1/288 (2.70 sigma), so the
    # nominal 3.37 sigma overstates this single-event test; the calibration sees it.
    p = np.zeros(288)
    p[17] = 1.0
    nominal, calibrated, p_value = calibrated_significance(p, 1, n_realizations=50,
                                                           n_null=200_000, seed=2)
    assert nominal == pytest.approx(sqrt(2.0 * log(288.0)))
    assert p_value == pytest.approx(1.0 / 288.0, rel=0.08)
    assert calibrated == pytest.approx(NormalDist().inv_cdf(1.0 - 1.0 / 288.0), abs=0.03)


def test_null_distribution_approaches_the_boundary_chernoff_mixture():
    # With mu = 0 on the boundary, TS under isotropy tends to (chi2_0 + chi2_1) / 2.
    template = _dipole(0.3, nlon=48, nlat=24)
    isotropic = np.full_like(template, 1.0 / template.size)
    ts = isotropy_test_statistics(isotropic, 200, 40_000, np.random.default_rng(5),
                                  template=template)
    assert np.mean(ts == 0.0) == pytest.approx(0.5, abs=0.01)
    assert np.mean(ts > 1.0) == pytest.approx(0.1587, abs=0.008)
    assert np.mean(ts > 4.0) == pytest.approx(0.02275, abs=0.003)


def _exact_two_cell_median_z(n_events, p=0.8):
    """Exact median of sqrt(TS) for two cells, from the binomial distribution."""
    excess = 2.0 * p - 1.0              # p * 2 - 1 for the signal cell, minus that for the other
    cumulative = 0.0
    for hits in range(n_events + 1):
        cumulative += comb(n_events, hits) * p**hits * (1 - p) ** (n_events - hits)
        if cumulative >= 0.5:
            mu = min(max((2.0 * hits / n_events - 1.0) / excess, 0.0), 1.0)
            ts = 2.0 * (hits * np.log1p(excess * mu) + (n_events - hits) * np.log1p(-excess * mu))
            return sqrt(max(ts, 0.0))
    raise AssertionError("unreachable")


def test_threshold_is_robust_to_a_nonmonotonic_median():
    # For p = (0.8, 0.2) the exact median significance is 3.10, 3.24, 2.95, 3.10 at
    # N = 22..25: a search for "the first N that crosses" depends on where it lands
    # (the previous bisection returned 25). The fitted crossing must stay inside that
    # window and agree with the same fit to the exact curve. Where the binomial CDF
    # sits within 0.001 of one half (N = 23, 28) even the exact median flips between
    # neighbours, so the agreement is to about one event.
    p = np.array([0.8, 0.2])
    assert _exact_two_cell_median_z(23) > 3.0 > _exact_two_cell_median_z(24)
    for seed in (1, 2, 3):
        result = isotropy_threshold(p, 3.0, n_realizations=20_000, seed=seed)
        counts = result["event_counts"]
        exact, _ = _fit_crossing(counts, np.array([_exact_two_cell_median_z(n) for n in counts]),
                                 3.0)
        assert result["crossing"] == pytest.approx(exact, abs=1.5)
        assert 22.0 <= result["crossing"] <= 25.0
        assert result["events"] == int(np.ceil(result["crossing"]))


@pytest.mark.parametrize("arguments", [{"significance": -3.0}, {"significance": np.nan},
                                       {"max_events": 0}, {"max_events": 2.5}])
def test_invalid_threshold_arguments_are_rejected(arguments):
    with pytest.raises(ValueError):
        events_to_reject_isotropy([0.8, 0.2], **arguments)


def test_event_caps_are_honoured():
    # Z(N) = sqrt(2 N ln 2) for a single occupied cell of two: 3 sigma needs 7 events.
    assert events_to_reject_isotropy([1.0, 0.0], 3.0, 50, max_events=2) == np.inf
    assert events_to_reject_isotropy([1.0, 0.0], 3.0, 50) == 7
    capped = events_to_reject_isotropy([0.8, 0.2], 3.0, 2000, seed=2026, max_events=25)
    assert np.isfinite(capped) and capped <= 25
