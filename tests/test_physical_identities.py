"""Independent physical checks beyond pointwise Gaussian reference values.

The angular identity is Gondolo (2002), Eq. (A12):
https://arxiv.org/abs/hep-ph/0209110
Integral_sphere fhat(w, q) dOmega = 2*pi*eta(abs(w)), where eta integrates
f(v)/|v| over |v| >= abs(w). The sky integral is not a probability of one.

For Gaussian-smoothed particles, eta belongs to the three-dimensional
Gaussian KDE, not to the original unsmoothed empirical particle distribution.
The erf reference below follows by integrating a shifted isotropic Gaussian
over speed and angles; it does not call a production transform.
"""

from math import erf

import numpy as np
import pytest

from dm_radon.radon import gaussian_radon, histogram_radon, particle_radon


def _sphere_quadrature():
    """Independent Gauss-Legendre x periodic-azimuth angular quadrature."""
    cosine, cosine_weights = np.polynomial.legendre.leggauss(64)
    azimuth = np.arange(128) * (2.0 * np.pi / 128)
    z, phi = np.meshgrid(cosine, azimuth, indexing="ij")
    radius = np.sqrt(1.0 - z**2)
    directions = np.column_stack(((radius * np.cos(phi)).ravel(),
                                  (radius * np.sin(phi)).ravel(), z.ravel()))
    solid_angles = np.repeat(cosine_weights, azimuth.size) * (2.0 * np.pi / azimuth.size)
    return directions, solid_angles


def _shifted_gaussian_eta(offsets, speed, dispersion):
    """Mean inverse speed for an untruncated shifted isotropic Gaussian."""
    threshold = np.abs(np.asarray(offsets))
    if speed == 0.0:
        return np.sqrt(2.0 / np.pi) / dispersion * np.exp(-threshold**2 / (2.0 * dispersion**2))
    denominator = np.sqrt(2.0) * dispersion
    return np.array([
        (erf((w + speed) / denominator) - erf((w - speed) / denominator)) / (2.0 * speed)
        for w in threshold
    ])


@pytest.mark.parametrize("bandwidth", [0.0, 40.0])
def test_angular_integral_equals_two_pi_mean_inverse_speed_for_shifted_gaussian(bandwidth):
    directions, solid_angles = _sphere_quadrature()
    offsets = np.array([-250.0, 0.0, 80.0, 200.0, 450.0])
    mean = np.array([60.0, -200.0, 80.0])
    dispersion = 130.0
    transform = gaussian_radon(offsets, directions, mean, np.eye(3) * dispersion**2,
                               bandwidth=bandwidth)
    expected_eta = _shifted_gaussian_eta(
        offsets, np.linalg.norm(mean), np.hypot(dispersion, bandwidth)
    )
    np.testing.assert_allclose(transform @ solid_angles, 2.0 * np.pi * expected_eta,
                               rtol=1e-10, atol=1e-13)


@pytest.mark.parametrize("bandwidth", [25.0, 60.0])
def test_weighted_particle_angular_integral_matches_eta_of_smoothed_distribution(bandwidth):
    directions, solid_angles = _sphere_quadrature()
    velocities = np.array([[0.0, 0.0, 0.0], [125.0, -40.0, 60.0],
                           [-70.0, 210.0, 300.0], [310.0, -220.0, -120.0]])
    weights = np.array([1.0, 3.0, 2.0, 5.0])
    offsets = np.array([-250.0, 0.0, 80.0, 200.0, 450.0])
    # Each 3D Gaussian centered on a particle has its own shifted-Maxwell
    # speed distribution. Its eta differs from a sharp empirical threshold.
    component_eta = np.column_stack([
        _shifted_gaussian_eta(offsets, speed, bandwidth)
        for speed in np.linalg.norm(velocities, axis=1)
    ])
    expected_eta = component_eta @ (weights / weights.sum())
    transform = particle_radon(velocities, offsets, directions, bandwidth=bandwidth,
                               weights=weights, chunk_size=2, direction_chunk_size=127)
    np.testing.assert_allclose(transform @ solid_angles, 2.0 * np.pi * expected_eta,
                               rtol=1e-10, atol=1e-13)


def test_gaussian_smoothing_preserves_projected_mean_and_adds_bandwidth_squared():
    velocities = np.array([[20.0, -70.0, 50.0], [180.0, 40.0, -100.0],
                           [-130.0, 80.0, 90.0]])
    weights = np.array([1.0, 2.0, 4.0])
    weights /= weights.sum()
    directions = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                           [1.0, 2.0, -1.0]])
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    bandwidth = 27.0
    projected = velocities @ directions.T
    offsets = np.linspace(projected.min() - 10.0 * bandwidth,
                          projected.max() + 10.0 * bandwidth, 4097)
    transform = particle_radon(velocities, offsets, directions, bandwidth=bandwidth,
                               weights=weights)
    expected_mean = weights @ projected
    expected_second_moment = weights @ (projected**2) + bandwidth**2
    np.testing.assert_allclose(np.trapezoid(transform, offsets, axis=0), 1.0, atol=1e-12)
    np.testing.assert_allclose(
        np.trapezoid(offsets[:, None] * transform, offsets, axis=0),
        expected_mean, rtol=1e-11, atol=1e-10,
    )
    np.testing.assert_allclose(
        np.trapezoid(offsets[:, None]**2 * transform, offsets, axis=0),
        expected_second_moment, rtol=1e-11, atol=1e-9,
    )


def test_cold_stream_recoil_cone_points_along_velocity_not_incoming_sky_direction():
    # Incoming sky direction is -x for particles travelling along +x. The
    # recoil cone instead satisfies q_x = w/speed, on the +x hemisphere.
    speed = 300.0
    cos_angle = np.linspace(-1.0, 1.0, 2001)
    directions = np.column_stack((cos_angle, np.sqrt(1.0 - cos_angle**2),
                                  np.zeros_like(cos_angle)))
    offsets = np.array([0.0, 60.0, 150.0, 240.0, 300.0])
    values = particle_radon([[speed, 0.0, 0.0]], offsets, directions, bandwidth=15.0)
    peak_cosines = cos_angle[np.argmax(values, axis=1)]
    np.testing.assert_allclose(peak_cosines, offsets / speed, atol=5e-4)
    # Ring radius decreases as recoil energy (and therefore w) increases.
    assert np.all(np.diff(np.arccos(peak_cosines)) < 0.0)
    assert np.all(peak_cosines[1:] > 0.0)


def test_histogram_refinement_matches_independent_non_gaussian_top_hat_projection():
    # A uniform distribution in v_x has a top-hat x-projection. The exact
    # convolution with a Gaussian is an erf difference, independent of the
    # velocity distribution along y and z. Midpoint particles give exactly
    # equal histogram masses for every nested binning used below.
    half_width = 200.0
    bandwidth = 30.0
    x = -half_width + (np.arange(4096) + 0.5) * (2.0 * half_width / 4096)
    velocities = np.column_stack((x, np.zeros_like(x), np.zeros_like(x)))
    offsets = np.linspace(-280.0, 280.0, 113)
    denominator = np.sqrt(2.0) * bandwidth
    expected = np.array([
        (erf((half_width - w) / denominator) + erf((half_width + w) / denominator))
        / (4.0 * half_width)
        for w in offsets
    ])
    errors = []
    for count in (16, 32, 64):
        bins = [np.linspace(-half_width, half_width, count + 1), [-1.0, 1.0], [-1.0, 1.0]]
        estimate = histogram_radon(velocities, offsets, [1.0, 0.0, 0.0],
                                    bins=bins, bandwidth=bandwidth)[:, 0]
        errors.append(np.linalg.norm(estimate - expected))
    # This smooth, fixed benchmark enters the midpoint rule's second-order
    # regime; this assertion is not a universal convergence-rate guarantee.
    assert errors[1] < errors[0] / 3.5
    assert errors[2] < errors[1] / 3.5
    np.testing.assert_allclose(estimate, expected, rtol=0.0, atol=2e-6)
