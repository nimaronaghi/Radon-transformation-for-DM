"""Exact identities of directional recoil data (see docs/research-notes.md).

Each test states what an idealized detector can or cannot learn, independently
of statistics: if two velocity distributions give identical recoil data, no
analysis can tell them apart.
"""

import numpy as np
import pytest

from dm_radon.halo import MaxwellianHalo
from dm_radon.kinematics import reduced_mass
from dm_radon.lab import ICRS_TO_GALACTIC, lab_velocity, solar_velocity
from dm_radon.nuclear import FLUORINE, NUCLEI
from dm_radon.rates import DarkMatter, directional_rate
from dm_radon.sky import sky_grid
from dm_radon.studies import mirror_halo

V_LAB = np.array([19.0, 246.8, -16.6])
GRID = sky_grid(24, 12)
DIRECTIONS = GRID["directions"]


def _axial(halo, vmin, velocity):
    return (halo.radon(vmin, DIRECTIONS, velocity) + halo.radon(vmin, -DIRECTIONS, velocity))


def _ecliptic_basis():
    obliquity = np.deg2rad(23.4392911)
    equinox = ICRS_TO_GALACTIC @ np.array([1.0, 0.0, 0.0])
    second = ICRS_TO_GALACTIC @ np.array([0.0, np.cos(obliquity), np.sin(obliquity)])
    return equinox, second


def test_recoil_axes_cannot_distinguish_a_halo_from_its_reflection():
    """Axis-only data measure f_hat(w, q) + f_hat(w, -q), i.e. f(V + v) + f(V - v)."""
    halo = MaxwellianHalo.standard(220.0, 544.0, (30.0, -75.0, 10.0))
    mirror = mirror_halo(halo, V_LAB)
    vmin = np.array([0.0, 60.0, 180.0, 400.0])
    np.testing.assert_allclose(_axial(mirror, vmin, V_LAB), _axial(halo, vmin, V_LAB),
                               rtol=1e-12, atol=1e-20)
    signed_difference = mirror.radon(vmin, DIRECTIONS, V_LAB) - halo.radon(vmin, DIRECTIONS, V_LAB)
    assert np.max(np.abs(signed_difference)) > 1e-4


def test_full_year_axial_data_keep_the_reflection_ambiguity_for_a_circular_orbit():
    """Reflection through the mean lab velocity equals a half-year shift plus folding."""
    halo = MaxwellianHalo.standard(220.0, 544.0)
    mean_velocity = solar_velocity()
    mirror = mirror_halo(halo, mean_velocity)
    first, second = _ecliptic_basis()
    phases = np.arange(24) * 2 * np.pi / 24
    vmin = np.array([40.0, 150.0, 300.0])
    true_maps, mirror_maps = [], []
    for phase in phases:
        velocity = mean_velocity + 29.78 * (-np.sin(phase) * first + np.cos(phase) * second)
        true_maps.append(_axial(halo, vmin, velocity))
        mirror_maps.append(_axial(mirror, vmin, velocity))
    true_maps, mirror_maps = np.array(true_maps), np.array(mirror_maps)
    np.testing.assert_allclose(mirror_maps.mean(axis=0), true_maps.mean(axis=0), rtol=1e-12)
    # Event times break the tie: the mirror modulates with the opposite phase.
    np.testing.assert_allclose(mirror_maps, np.roll(true_maps, 12, axis=0), rtol=1e-12)
    assert np.max(np.abs(mirror_maps - true_maps)) > 1e-5


def test_particle_mass_and_velocity_scale_are_degenerate_at_fixed_boost():
    """Rescaling velocities about V_lab by k = mu/mu' mimics a different mass exactly."""
    light, heavy = 50.0, 200.0
    fluorine = NUCLEI["F"].mass_gev
    k = float(reduced_mass(light, fluorine) / reduced_mass(heavy, fluorine))
    halo = MaxwellianHalo(155.6, 544.0, (0.0, -30.0, 0.0))
    scaled = MaxwellianHalo(k * 155.6, k * 544.0,
                            tuple(V_LAB + k * (np.array(halo.bulk_velocity) - V_LAB)))
    energies = np.geomspace(0.5, 20.0, 9)

    def rates(mass, model, velocity):
        return directional_rate(energies, DIRECTIONS, halo=model, target=FLUORINE,
                                dark_matter=DarkMatter(mass), lab_velocity=velocity)

    first, second = rates(light, halo, V_LAB), rates(heavy, scaled, V_LAB)
    support = first > 1e-12 * first.max()
    ratio = second[support] / first[support]
    assert np.ptp(ratio) / ratio.mean() < 1e-9
    # A different boost (another season) breaks the degeneracy.
    shifted = V_LAB + np.array([0.0, 15.0, -25.0])
    first, second = rates(light, halo, shifted), rates(heavy, scaled, shifted)
    support = first > 1e-6 * first.max()
    ratio = second[support] / first[support]
    assert np.ptp(ratio) / ratio.mean() > 1e-2


def test_slow_populations_are_invisible_above_threshold_all_year():
    """|u_helio| + v_earth < v_min hides a population from every recoil above threshold."""
    stream = MaxwellianHalo(2.0, 6.0, tuple(solar_velocity() + np.array([5.0, -8.0, 3.0])))
    days = np.arange("2026-01-01", "2027-01-01", 7, dtype="datetime64[D]")
    for velocity in lab_velocity(days):
        visible = directional_rate([0.05], DIRECTIONS, halo=stream, target=FLUORINE,
                                   dark_matter=DarkMatter(100.0), lab_velocity=velocity)
        hidden = directional_rate([0.7, 2.0], DIRECTIONS, halo=stream, target=FLUORINE,
                                  dark_matter=DarkMatter(100.0), lab_velocity=velocity)
        assert visible.max() > 0
        assert np.all(hidden == 0.0)


def _hemisphere_rates(halo, vmin, velocity, axis, n_cos=48, n_phi=96):
    """Integrals of f_hat over q.axis > 0 and < 0 using a quadrature aligned with ``axis``."""
    helper = np.array([1.0, 0.0, 0.0]) if abs(axis[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(axis, helper)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    nodes, weights = np.polynomial.legendre.leggauss(n_cos)
    azimuth = np.arange(n_phi) * 2 * np.pi / n_phi
    out = []
    for sign in (1.0, -1.0):
        z = sign * (nodes + 1.0) / 2.0          # Gauss-Legendre on each half
        cz, ph = np.meshgrid(z, azimuth, indexing="ij")
        radius = np.sqrt(1.0 - cz**2)
        directions = ((radius * np.cos(ph))[..., None] * e1 + (radius * np.sin(ph))[..., None] * e2
                      + cz[..., None] * axis).reshape(-1, 3)
        solid = np.repeat(weights / 2.0, n_phi) * 2 * np.pi / n_phi
        out.append(float(halo.radon([vmin], directions, velocity)[0] @ solid))
    return out


@pytest.mark.parametrize("vmin", [40.0, 180.0, 350.0])
def test_annual_dark_matter_recoils_split_equally_about_the_sun_direction(vmin):
    """Circular orbit, any stationary heliocentric halo: outward = inward over a year."""
    halo = MaxwellianHalo.standard(220.0, np.inf, (25.0, -40.0, 15.0))
    first, second = _ecliptic_basis()
    outward = inward = 0.0
    for phase in np.arange(64) * 2 * np.pi / 64:
        radial = np.cos(phase) * first + np.sin(phase) * second
        velocity = solar_velocity() + 29.78 * (-np.sin(phase) * first + np.cos(phase) * second)
        out, inn = _hemisphere_rates(halo, vmin, velocity, radial)
        outward += out
        inward += inn
    assert outward / (outward + inward) == pytest.approx(0.5, abs=1e-10)
