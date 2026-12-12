"""Directional rates: absolute normalization and consistency with the standard spectrum."""

import numpy as np
import pytest

from dm_radon.constants import RATE_UNIT_TONNE_YEAR_KEV
from dm_radon.halo import MaxwellianHalo
from dm_radon.nuclear import HE_CF4, XENON
from dm_radon.rates import (
    DarkMatter,
    directional_rate,
    energy_grid,
    energy_integrated_rate,
    recoil_spectrum,
    sky_probabilities,
)
from dm_radon.sky import sky_grid
from test_halo import sphere_quadrature

LAB = np.array([19.0, 246.8, -16.6])


def test_rate_unit_reproduces_the_published_normalization():
    # Reynoso-Cordova, Bozorgnia & Piro (2026), Eq. 16: 0.048 events / (t yr keV sr)
    # multiplies rho_0.3 sigma_48 / (4 pi m mu^2) sum C A^2 F^2 f_hat, with f_hat in s/km.
    assert RATE_UNIT_TONNE_YEAR_KEV * 0.3 * 1e-48 == pytest.approx(0.048, rel=0.01)


@pytest.mark.parametrize("mass", [5.0, 30.0, 100.0, 1000.0])
@pytest.mark.parametrize("bulk", [(0.0, 0.0, 0.0), (0.0, -75.0, 0.0)])
def test_sky_integral_of_directional_rate_equals_recoil_spectrum(mass, bulk):
    halo = MaxwellianHalo.standard(220.0, 544.0, bulk)
    dark_matter = DarkMatter(mass, 1e-46)
    directions, solid_angles = sphere_quadrature()
    energies = np.geomspace(0.25, 30.0, 9)
    directional = directional_rate(energies, directions, halo=halo, target=HE_CF4,
                                   dark_matter=dark_matter, lab_velocity=LAB)
    spectrum = recoil_spectrum(energies, halo=halo, target=HE_CF4, dark_matter=dark_matter,
                               lab_velocity=LAB)
    np.testing.assert_allclose(directional @ solid_angles, spectrum, rtol=2e-6,
                               atol=1e-7 * spectrum.max())


def test_rates_scale_with_density_cross_section_and_coherence():
    halo = MaxwellianHalo.standard()
    directions = sky_grid(8, 4)["directions"]
    base = directional_rate([1.0, 5.0], directions, halo=halo, target=HE_CF4,
                            dark_matter=DarkMatter(100.0, 1e-46, 0.3), lab_velocity=LAB)
    scaled = directional_rate([1.0, 5.0], directions, halo=halo, target=HE_CF4,
                              dark_matter=DarkMatter(100.0, 3e-46, 0.6), lab_velocity=LAB)
    np.testing.assert_allclose(scaled, 6.0 * base, rtol=1e-13)
    parts = directional_rate([1.0, 5.0], directions, halo=halo, target=HE_CF4,
                             dark_matter=DarkMatter(100.0), lab_velocity=LAB, per_nucleus=True)
    np.testing.assert_allclose(sum(parts.values()),
                               directional_rate([1.0, 5.0], directions, halo=halo, target=HE_CF4,
                                                dark_matter=DarkMatter(100.0), lab_velocity=LAB))
    assert parts["F"].sum() > parts["C"].sum() > parts["He"].sum() > 0


def test_xenon_spectrum_order_of_magnitude():
    # A 100 GeV, 1e-45 cm^2 WIMP gives about 16 events per tonne-year-keV at 1 keV
    # in xenon for the SHM, the familiar order of magnitude (e.g. Lewin & Smith 1996).
    spectrum = recoil_spectrum([1.0, 10.0, 50.0], halo=MaxwellianHalo.standard(),
                               target=XENON, dark_matter=DarkMatter(100.0, 1e-45),
                               lab_velocity=LAB)
    assert 1.0 < spectrum[0] < 20.0
    assert spectrum[0] > spectrum[1] > spectrum[2] > 0


def test_energy_integrated_map_matches_the_integrated_spectrum():
    halo = MaxwellianHalo.standard()
    dark_matter = DarkMatter(100.0)
    directions, solid_angles = sphere_quadrature(64, 128)
    integrated = energy_integrated_rate((0.25, 10.0), directions, halo=halo, target=HE_CF4,
                                        dark_matter=dark_matter, lab_velocity=LAB, n_energy=400)
    energies = energy_grid((0.25, 10.0), 400)
    spectrum = recoil_spectrum(energies, halo=halo, target=HE_CF4, dark_matter=dark_matter,
                               lab_velocity=LAB)
    assert integrated @ solid_angles == pytest.approx(np.trapezoid(spectrum, energies), rel=1e-6)


def test_sky_probabilities_are_normalized_per_cell():
    grid = sky_grid(12, 6)
    rate = energy_integrated_rate((1.0, 5.0), grid["directions"], halo=MaxwellianHalo.standard(),
                                  target=HE_CF4, dark_matter=DarkMatter(50.0), lab_velocity=LAB)
    probabilities = sky_probabilities(rate, grid["solid_angle_sr"])
    assert probabilities.sum() == pytest.approx(1.0)
    with pytest.raises(ValueError):
        sky_probabilities(np.zeros_like(rate), grid["solid_angle_sr"])
