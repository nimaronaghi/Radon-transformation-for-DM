"""Velocity-distribution models: normalization, frames and closed-form halo integrals."""

from math import erf

import numpy as np
import pytest

from dm_radon.halo import (
    GaussianHalo,
    HaloMixture,
    MaxwellianHalo,
    ParticleHalo,
    mean_inverse_speed,
    spherical_to_galactic,
)
from dm_radon.radon import gaussian_radon, maxwellian_radon, particle_radon
from dm_radon.sky import directions_from_lb

DIRECTIONS = directions_from_lb([0.0, 1.2, -2.0, 3.0], [0.1, -0.6, 0.9, 0.0])
LAB = np.array([11.1, 245.0, -9.0])


def sphere_quadrature(n_cos=96, n_phi=192):
    cosine, weights = np.polynomial.legendre.leggauss(n_cos)
    azimuth = np.arange(n_phi) * (2 * np.pi / n_phi)
    z, phi = np.meshgrid(cosine, azimuth, indexing="ij")
    radius = np.sqrt(1 - z**2)
    directions = np.column_stack(((radius * np.cos(phi)).ravel(), (radius * np.sin(phi)).ravel(),
                                  z.ravel()))
    return directions, np.repeat(weights, n_phi) * (2 * np.pi / n_phi)


def test_maxwellian_transform_is_normalized_and_reduces_to_gaussian():
    offsets = np.linspace(-1200.0, 1200.0, 24001)
    mean = np.array([30.0, -200.0, 50.0])
    truncated = maxwellian_radon(offsets, DIRECTIONS, 150.0, 520.0, mean)
    np.testing.assert_allclose(np.trapezoid(truncated, offsets, axis=0), 1.0, atol=1e-6)
    untruncated = maxwellian_radon(offsets[::100], DIRECTIONS, 150.0, np.inf, mean)
    reference = gaussian_radon(offsets[::100], DIRECTIONS, mean, np.eye(3) * 150.0**2)
    np.testing.assert_allclose(untruncated, reference, rtol=1e-12, atol=1e-18)


def test_truncated_transform_vanishes_continuously_at_the_escape_speed():
    direction = np.array([0.0, 0.0, 1.0])
    offsets = np.array([519.999, 520.0, 520.001, 700.0, -520.0])
    values = maxwellian_radon(offsets, direction, 150.0, 520.0)[:, 0]
    assert values[0] == pytest.approx(0.0, abs=1e-9)
    assert np.all(values[1:] == 0.0)


def test_standard_halo_uses_the_one_dimensional_dispersion():
    shm = MaxwellianHalo.standard(220.0, 544.0)
    assert shm.dispersion == pytest.approx(220.0 / np.sqrt(2.0))
    assert shm.most_probable_speed == pytest.approx(220.0)
    samples = shm.sample(200_000, np.random.default_rng(5))
    assert np.max(np.linalg.norm(samples, axis=1)) < 544.0
    z = 544.0 / shm.dispersion
    kernel = np.sqrt(np.pi / 2) * erf(z / np.sqrt(2)) - z * np.exp(-z**2 / 2)
    expected = shm.dispersion**2 * (3 - z**3 * np.exp(-z**2 / 2) / kernel)
    assert np.mean(np.sum(samples**2, axis=1)) == pytest.approx(expected, rel=0.008)


@pytest.mark.parametrize("bulk,lab", [((0, 0, 0), LAB), ((0, -75, 0), LAB),
                                      ((40, 20, -30), (0, 0, 0)), ((0, 0, 0), (0, 0, 0))])
def test_sphere_integral_matches_closed_form_eta(bulk, lab):
    """Gondolo (2002), Eq. A12: integral f_hat dOmega = 2 pi eta(v_min)."""
    halo = MaxwellianHalo.standard(220.0, 544.0, bulk)
    directions, solid_angles = sphere_quadrature()
    vmin = np.array([0.0, 50.0, 150.0, 300.0, 500.0, 700.0, 780.0])
    numeric = mean_inverse_speed(halo, vmin, lab, directions, solid_angles)
    closed = halo.mean_inverse_speed(vmin, lab)
    # Near the kinematic endpoint eta is tiny and its support on the sphere is a
    # small cap, so compare there in absolute terms relative to eta(0).
    np.testing.assert_allclose(numeric, closed, rtol=2e-6, atol=1e-7 * closed[0])


def test_bulk_flow_is_equivalent_to_shifting_the_observer():
    flow = MaxwellianHalo.standard(220.0, 544.0, (10.0, -75.0, 5.0))
    shm = MaxwellianHalo.standard(220.0, 544.0)
    vmin = np.linspace(0.0, 600.0, 13)
    np.testing.assert_allclose(flow.radon(vmin, DIRECTIONS, LAB),
                               shm.radon(vmin, DIRECTIONS, LAB - np.array([10.0, -75.0, 5.0])),
                               rtol=1e-13, atol=1e-18)


def test_spherical_components_follow_the_galactocentric_convention():
    # Counter-rotation (u_phi > 0) is opposite to Galactic rotation (+y).
    np.testing.assert_allclose(spherical_to_galactic(0, 0, 75), [0, -75, 0])
    # Radially outward at the Sun points away from the Galactic centre (-x).
    np.testing.assert_allclose(spherical_to_galactic(10, 0, 0), [-10, 0, 0])
    halo = GaussianHalo.from_spherical((0, 0, 75), (160.0, 150.0, 140.0))
    np.testing.assert_allclose(np.diag(halo.covariance), [160.0**2, 140.0**2, 150.0**2])


def test_gaussian_halo_applies_the_laboratory_boost():
    covariance = np.array([[150.0**2, 900.0, 0.0], [900.0, 130.0**2, 0.0], [0.0, 0.0, 110.0**2]])
    halo = GaussianHalo((20.0, -60.0, 10.0), covariance)
    vmin = np.array([0.0, 120.0, 400.0])
    actual = halo.radon(vmin, DIRECTIONS, LAB)
    for column, direction in enumerate(DIRECTIONS):
        expected = gaussian_radon(vmin + direction @ LAB, direction, halo.mean, covariance)[:, 0]
        np.testing.assert_allclose(actual[:, column], expected, rtol=1e-12)


def test_particle_halo_works_in_the_laboratory_frame():
    rng = np.random.default_rng(3)
    velocities = rng.normal(0.0, 150.0, size=(300, 3))
    halo = ParticleHalo(velocities, bandwidth=30.0)
    vmin = np.array([0.0, 100.0, 250.0])
    np.testing.assert_allclose(halo.radon(vmin, DIRECTIONS, LAB),
                               particle_radon(velocities - LAB, vmin, DIRECTIONS, bandwidth=30.0))


def test_mixture_is_linear_and_normalizes_weights():
    first = MaxwellianHalo.standard(220.0, 544.0)
    second = MaxwellianHalo(20.0, 60.0, (100.0, -300.0, 50.0))
    mixture = HaloMixture(((3.0, first), (1.0, second)))
    vmin = np.array([0.0, 200.0, 500.0])
    expected = 0.75 * first.radon(vmin, DIRECTIONS, LAB) + 0.25 * second.radon(vmin, DIRECTIONS, LAB)
    np.testing.assert_allclose(mixture.radon(vmin, DIRECTIONS, LAB), expected, rtol=1e-14)
    np.testing.assert_allclose(mixture.mean_inverse_speed(vmin, LAB),
                               0.75 * first.mean_inverse_speed(vmin, LAB)
                               + 0.25 * second.mean_inverse_speed(vmin, LAB))
    with pytest.raises(ValueError):
        HaloMixture(((-1.0, first),))


@pytest.mark.parametrize("arguments", [dict(dispersion=0.0), dict(dispersion=np.nan),
                                       dict(dispersion=150.0, escape_speed=-1.0),
                                       dict(dispersion=150.0, bulk_velocity=(1.0, 2.0))])
def test_invalid_halo_parameters_are_rejected(arguments):
    with pytest.raises(ValueError):
        MaxwellianHalo(**arguments)


@pytest.mark.parametrize("offset_km_s", [1e-14, 1e-9, 1e-5, 1e-3])
def test_eta_is_continuous_for_a_nearly_comoving_observer(offset_km_s):
    halo = MaxwellianHalo.standard(220.0, 544.0, (10.0, -75.0, 5.0))
    vmin = np.array([0.0, 100.0, 300.0, 500.0])
    at_rest = halo.mean_inverse_speed(vmin, halo.bulk_velocity)
    nearby = halo.mean_inverse_speed(vmin, np.array(halo.bulk_velocity) + [offset_km_s, 0.0, 0.0])
    np.testing.assert_allclose(nearby, at_rest, rtol=1e-8)


def test_mixtures_without_a_closed_form_use_sky_quadrature():
    gaussian = GaussianHalo((0.0, 0.0, 0.0), np.eye(3) * 150.0**2)
    shm = MaxwellianHalo.standard(220.0, 544.0)
    mixture = HaloMixture(((0.5, shm), (0.5, gaussian)))
    vmin = np.array([50.0, 300.0])
    with pytest.raises(ValueError, match="closed-form"):
        mean_inverse_speed(mixture, vmin, LAB)
    directions, solid_angles = sphere_quadrature()
    expected = 0.5 * shm.mean_inverse_speed(vmin, LAB) + 0.5 * mean_inverse_speed(
        gaussian, vmin, LAB, directions, solid_angles)
    np.testing.assert_allclose(mean_inverse_speed(mixture, vmin, LAB, directions, solid_angles),
                               expected, rtol=1e-6)
