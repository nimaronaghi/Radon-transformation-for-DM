"""Physical invariants and independent reference cases for the numerical core."""

import numpy as np
import pytest

from dm_radon.kinematics import minimum_speed
from dm_radon.radon import gaussian_radon, histogram_radon, particle_radon
from dm_radon.sky import directions_from_lb


def test_minimum_speed_numeric_reference_and_energy_scaling():
    # Equal 1 GeV masses give mu=0.5 GeV. A 0.5 keV recoil therefore
    # requires v/c=0.001, a reference independent of the implementation.
    assert minimum_speed(0.5, 1.0, 1.0) == pytest.approx(299.792458)
    energies = np.array([0.0, 0.5, 2.0, 8.0])
    np.testing.assert_allclose(minimum_speed(energies, 1.0, 1.0),
                               [0.0, 299.792458, 599.584916, 1199.169832])
    speeds = minimum_speed([[0.5], [2.0]], [1.0, 3.0], 1.0)
    assert speeds.shape == (2, 2)
    np.testing.assert_allclose(speeds[:, 1], speeds[:, 0] * 2.0 / 3.0)


def test_directions_have_expected_axes_and_broadcast_shape():
    np.testing.assert_allclose(
        directions_from_lb([0, np.pi / 2, 0], [0, 0, np.pi / 2]),
        np.eye(3), atol=1e-15,
    )
    grid = directions_from_lb(np.linspace(-np.pi, np.pi, 7)[None, :],
                              np.linspace(-np.pi / 2, np.pi / 2, 5)[:, None])
    assert grid.shape == (5, 7, 3)
    np.testing.assert_allclose(np.linalg.norm(grid, axis=-1), 1.0, atol=1e-15)
    assert directions_from_lb(0.0, 0.0).shape == (3,)


def test_anisotropic_gaussian_axis_peaks_and_correlated_diagonal():
    covariance = np.array([[100.0, 30.0, 0.0], [30.0, 400.0, 0.0], [0.0, 0.0, 900.0]])
    diagonal = np.array([1.0, 1.0, 0.0]) / np.sqrt(2.0)
    directions = np.vstack((np.eye(3), diagonal))
    # Projected diagonal variance is (100 + 400 + 2*30)/2 = 280.
    expected_sigma = np.sqrt([100.0, 400.0, 900.0, 280.0])
    actual = gaussian_radon(0.0, directions, np.zeros(3), covariance)
    assert actual.shape == (1, 4)
    np.testing.assert_allclose(actual[0], 1.0 / (np.sqrt(2.0 * np.pi) * expected_sigma))
    peak = gaussian_radon(35.0, [1.0, 0.0, 0.0], [35.0, -12.0, 8.0], covariance, 12.0)
    assert peak[0, 0] == pytest.approx(1.0 / np.sqrt(2.0 * np.pi * 244.0))


@pytest.mark.parametrize("estimator", [particle_radon, histogram_radon])
def test_density_normalization_and_inverse_speed_scaling(estimator):
    rng = np.random.default_rng(203)
    velocities = rng.normal(size=(180, 3)) * [80, 130, 50] + [20, -50, 0]
    directions = directions_from_lb([0.0, 1.3, -2.1], [0.1, 0.7, -0.2])
    offsets = np.linspace(-1000.0, 1000.0, 1001)
    weights = rng.uniform(0.0, 4.0, size=len(velocities))
    actual = estimator(velocities, offsets, directions, bandwidth=40.0, weights=weights)
    # Trapezoidal integration is written explicitly for NumPy 1.x/2.x compatibility.
    integral = np.sum((actual[1:] + actual[:-1]) * np.diff(offsets)[:, None] / 2.0, axis=0)
    np.testing.assert_allclose(integral, 1.0, atol=1e-10)
    scaled = estimator(velocities * 3.0, offsets[::100] * 3.0, directions,
                       bandwidth=120.0, weights=weights * 7.0)
    np.testing.assert_allclose(scaled, actual[::100] / 3.0, atol=1e-16, rtol=1e-12)


def test_gaussian_normalization_over_signed_offsets():
    offsets = np.linspace(-1500.0, 1500.0, 3001)
    actual = gaussian_radon(offsets, np.eye(3), [40, -150, 0],
                             np.diag([80.0**2, 120.0**2, 90.0**2]), bandwidth=25.0)
    integral = np.sum((actual[:-1] + actual[1:]) / 2.0, axis=0)
    np.testing.assert_allclose(integral, 1.0, atol=1e-12)


@pytest.mark.parametrize("estimator", [particle_radon, histogram_radon])
def test_parity_and_laboratory_boost(estimator):
    rng = np.random.default_rng(941)
    velocities = rng.normal(size=(150, 3)) * [70.0, 110.0, 90.0]
    directions = directions_from_lb([-0.8, 0.2, 2.4], [0.4, -0.3, 0.7])
    offsets = np.array([-100.0, 0.0, 50.0, 210.0])
    base = estimator(velocities, offsets, directions, bandwidth=35.0)
    np.testing.assert_allclose(
        estimator(velocities, -offsets, -directions, bandwidth=35.0), base,
        atol=1e-17, rtol=1e-12,
    )
    observer_velocity = np.array([35.0, -120.0, 15.0])
    laboratory = estimator(velocities - observer_velocity, offsets, directions, bandwidth=35.0)
    for column, direction in enumerate(directions):
        shifted = estimator(velocities, offsets + observer_velocity @ direction,
                             direction, bandwidth=35.0)
        np.testing.assert_allclose(laboratory[:, column], shifted[:, 0], atol=1e-16, rtol=1e-12)


def test_particle_and_gaussian_rotation_equivariance():
    rng = np.random.default_rng(121)
    velocities = rng.normal(size=(200, 3)) * [40.0, 80.0, 160.0]
    mean = np.array([20.0, -80.0, 40.0])
    covariance = np.array([[1600.0, 80.0, 100.0], [80.0, 6400.0, -50.0], [100.0, -50.0, 25600.0]])
    directions = directions_from_lb([0.0, 0.7, -2.0], [0.0, 1.1, -0.3])
    angle = 0.83
    rotation = np.array([[np.cos(angle), 0, np.sin(angle)], [0, 1, 0],
                         [-np.sin(angle), 0, np.cos(angle)]])
    offsets = np.array([-90.0, 0.0, 100.0])
    np.testing.assert_allclose(
        particle_radon(velocities @ rotation.T, offsets, directions @ rotation.T),
        particle_radon(velocities, offsets, directions), rtol=1e-12, atol=1e-16,
    )
    np.testing.assert_allclose(
        gaussian_radon(offsets, directions @ rotation.T, rotation @ mean,
                       rotation @ covariance @ rotation.T, bandwidth=20.0),
        gaussian_radon(offsets, directions, mean, covariance, bandwidth=20.0),
        rtol=1e-12, atol=1e-16,
    )


def test_weighted_particles_match_repeated_observations_and_chunking():
    velocities = np.array([[20.0, -40.0, 60.0], [80.0, 10.0, -30.0], [-90.0, 20.0, 30.0]])
    weights = np.array([2, 5, 3])
    directions = directions_from_lb(np.linspace(-np.pi, np.pi, 7), 0.3)
    offsets = np.linspace(-180.0, 180.0, 13)
    weighted = particle_radon(velocities, offsets, directions, weights=weights,
                              chunk_size=2, direction_chunk_size=3)
    repeated = particle_radon(np.repeat(velocities, weights, axis=0), offsets, directions)
    np.testing.assert_allclose(weighted, repeated, atol=1e-17, rtol=1e-12)
    np.testing.assert_allclose(
        particle_radon(velocities, offsets, directions, weights=weights * 1e307,
                       chunk_size=1, direction_chunk_size=1), repeated,
        atol=1e-17, rtol=1e-12,
    )


def test_histogram_nonuniform_cell_masses_match_center_particles():
    # Nonuniform widths catch incorrect density-as-mass or extra volume factors.
    edges = [np.array([-4.0, -2.0, 6.0]), np.array([-3.0, 1.0, 3.0]), np.array([-5.0, 5.0])]
    velocities = np.array([[-3.0, -1.0, 0.0], [2.0, -1.0, 0.0], [2.0, 2.0, 0.0]])
    weights = np.array([2.0, 1.0, 7.0])
    directions = directions_from_lb([0.0, 0.4, 1.7], [0.1, -0.4, 0.3])
    offsets = np.linspace(-15.0, 15.0, 41)
    expected = particle_radon(velocities, offsets, directions, bandwidth=1.5, weights=weights)
    actual = histogram_radon(velocities, offsets, directions, bins=edges, bandwidth=1.5,
                              weights=weights, chunk_size=2, direction_chunk_size=2)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-16)


def test_histogram_includes_upper_edges_and_ignores_zero_weight_samples():
    edges = [[-2.0, 0.0, 2.0]] * 3
    velocities = [[-2.0, -2.0, -2.0], [2.0, 2.0, 2.0], [0.5, -0.5, 0.5]]
    offsets = np.linspace(-3.0, 3.0, 21)
    actual = histogram_radon(velocities, offsets, np.eye(3), bins=edges,
                              bandwidth=0.5, weights=[1.0, 3.0, 0.0])
    expected = particle_radon([[-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]],
                               offsets, np.eye(3), bandwidth=0.5, weights=[1.0, 3.0])
    np.testing.assert_allclose(actual, expected, atol=1e-16, rtol=1e-12)


def test_histogram_refinement_converges_toward_particle_projection():
    rng = np.random.default_rng(554)
    velocities = rng.normal(size=(1600, 3)) * [60.0, 110.0, 80.0] + [20.0, -60.0, 0.0]
    offsets = np.linspace(-350.0, 350.0, 31)
    directions = directions_from_lb([0.0, 1.1, 2.5], [0.2, -0.4, 0.8])
    expected = particle_radon(velocities, offsets, directions, bandwidth=35.0)
    coarse = histogram_radon(velocities, offsets, directions, bins=5, bandwidth=35.0)
    fine = histogram_radon(velocities, offsets, directions, bins=45, bandwidth=35.0)
    coarse_error = np.linalg.norm(coarse - expected)
    fine_error = np.linalg.norm(fine - expected)
    assert fine_error < coarse_error / 8.0
    assert fine_error / np.linalg.norm(expected) < 0.015


def test_particle_estimate_matches_smoothed_anisotropic_gaussian():
    rng = np.random.default_rng(703)
    mean = np.array([30.0, -80.0, 15.0])
    covariance = np.array([[6400.0, 1500.0, 0.0], [1500.0, 14400.0, 900.0], [0.0, 900.0, 3600.0]])
    velocities = rng.multivariate_normal(mean, covariance, size=20000)
    directions = directions_from_lb([0.0, 0.9, 2.0], [0.2, -0.5, 0.7])
    offsets = np.linspace(-350.0, 350.0, 25)
    expected = gaussian_radon(offsets, directions, mean, covariance, bandwidth=40.0)
    actual = particle_radon(velocities, offsets, directions, bandwidth=40.0)
    assert np.linalg.norm(actual - expected) / np.linalg.norm(expected) < 0.025


@pytest.mark.parametrize("estimator", [particle_radon, histogram_radon])
def test_scalar_offsets_single_direction_and_identical_particles(estimator):
    actual = estimator(np.zeros((4, 3)), 0.0, [1.0, 0.0, 0.0], bandwidth=2.0)
    assert actual.shape == (1, 1)
    # An odd count puts a constant coordinate at a bin center when NumPy
    # expands a zero-width data range. Test the particle reference separately.
    if estimator is particle_radon:
        assert actual[0, 0] == pytest.approx(1.0 / np.sqrt(8.0 * np.pi))
    else:
        centered = estimator(np.zeros((4, 3)), 0.0, [1.0, 0.0, 0.0], bins=3, bandwidth=2.0)
        assert centered[0, 0] == pytest.approx(1.0 / np.sqrt(8.0 * np.pi))


@pytest.mark.parametrize("energy,dm_mass,nucleus_mass", [
    (-1.0, 1.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, -1.0),
    (np.nan, 1.0, 1.0), (1.0, np.inf, 1.0), ([], 1.0, 1.0),
])
def test_minimum_speed_rejects_invalid_inputs(energy, dm_mass, nucleus_mass):
    with pytest.raises(ValueError):
        minimum_speed(energy, dm_mass, nucleus_mass)


@pytest.mark.parametrize("longitude,latitude", [(np.nan, 0.0), (0.0, np.pi), (0.0, np.inf), ([], [])])
def test_direction_conversion_rejects_invalid_inputs(longitude, latitude):
    with pytest.raises(ValueError):
        directions_from_lb(longitude, latitude)


@pytest.mark.parametrize("estimator", [particle_radon, histogram_radon])
@pytest.mark.parametrize("override", [
    {"velocities": []}, {"velocities": [1.0, 2.0, 3.0]},
    {"velocities": [[1.0, np.nan, 2.0]]}, {"velocities": [[1j, 0, 0]]},
    {"offsets": []}, {"offsets": [[0.0]]}, {"offsets": np.inf},
    {"directions": [0.0, 0.0, 0.0]}, {"directions": [2.0, 0.0, 0.0]},
    {"directions": [[1.0, 0.0]]}, {"directions": []}, {"directions": [np.nan, 0.0, 0.0]},
    {"bandwidth": 0.0}, {"bandwidth": -1.0}, {"bandwidth": np.inf}, {"bandwidth": [1.0]},
    {"weights": [0.0, 0.0]}, {"weights": [-1.0, 2.0]}, {"weights": [1.0]},
    {"weights": [np.nan, 1.0]}, {"weights": [[1.0], [2.0]]},
    {"chunk_size": 0}, {"chunk_size": 1.5}, {"chunk_size": True},
    {"direction_chunk_size": -1}, {"direction_chunk_size": 1.5},
])
def test_numerical_estimators_reject_invalid_inputs(estimator, override):
    arguments = dict(velocities=[[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]],
                     offsets=0.0, directions=[1.0, 0.0, 0.0])
    arguments.update(override)
    with pytest.raises(ValueError):
        estimator(**arguments)


@pytest.mark.parametrize("covariance", [
    np.zeros((3, 3)), np.diag([1.0, -1.0, 1.0]), np.ones((2, 2)),
    [[1.0, 0.4, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    np.diag([1.0, np.nan, 1.0]),
])
def test_gaussian_rejects_invalid_covariance(covariance):
    with pytest.raises(ValueError):
        gaussian_radon(0.0, [1.0, 0.0, 0.0], np.zeros(3), covariance)


@pytest.mark.parametrize("override", [
    {"mean": [0.0, 0.0]}, {"mean": [0.0, 0.0, np.inf]}, {"bandwidth": -1.0},
    {"bandwidth": np.nan}, {"directions": [0.0, 0.0, 0.0]}, {"offsets": [[0.0]]},
])
def test_gaussian_rejects_invalid_queries(override):
    arguments = dict(offsets=0.0, directions=[1.0, 0.0, 0.0],
                     mean=np.zeros(3), covariance=np.eye(3))
    arguments.update(override)
    with pytest.raises(ValueError):
        gaussian_radon(**arguments)


@pytest.mark.parametrize("bins", [
    0, -2, True, 2.5, [2, 2], [2, 0, 2], [2.5, 2, 2],
    [[-1.0, 0.0], [-1.0, 4.0], [-1.0, 4.0]],
    [[-1.0, 2.0, 1.0], [-1.0, 4.0], [-1.0, 4.0]],
    [[-1.0, np.inf], [-1.0, 4.0], [-1.0, 4.0]],
])
def test_histogram_rejects_invalid_bins_or_discarded_probability(bins):
    with pytest.raises(ValueError):
        histogram_radon([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0]], 0.0,
                        [1.0, 0.0, 0.0], bins=bins)
