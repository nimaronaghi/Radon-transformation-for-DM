"""Spin-independent directional and non-directional recoil rates.

For a target with nuclear mass fractions C_i (Gondolo 2002; Reynoso-Cordova,
Bozorgnia & Piro 2026, Eq. 2),

    d2R / dE_R dOmega = rho sigma_p / (4 pi m_chi mu_p^2)
                        * sum_i C_i A_i^2 F_i^2(E_R) f_hat(v_min,i(E_R), q)

and integrating over the sky, using integral f_hat dOmega = 2 pi eta(v_min),
gives the familiar dR/dE_R = rho sigma_p / (2 m_chi mu_p^2) sum_i C_i A_i^2 F_i^2 eta.
Rates are events per tonne-year per keV (per steradian for directional rates).
"""

from dataclasses import dataclass

import numpy as np

from ._validation import finite_array, positive_scalar
from .constants import PROTON_MASS_GEV, RATE_UNIT_TONNE_YEAR_KEV
from .halo import mean_inverse_speed
from .kinematics import minimum_speed, reduced_mass


@dataclass(frozen=True)
class DarkMatter:
    """Particle and local-density parameters for spin-independent scattering."""

    mass_gev: float
    cross_section_cm2: float = 1e-46
    local_density_gev_cm3: float = 0.3

    def __post_init__(self):
        positive_scalar(self.mass_gev, "mass_gev")
        positive_scalar(self.cross_section_cm2, "cross_section_cm2")
        positive_scalar(self.local_density_gev_cm3, "local_density_gev_cm3")

    def nucleus_coefficient(self, nucleus, mass_fraction, energies_kev):
        """Per-energy factor multiplying eta/2 (or f_hat/(4 pi)) for one nucleus."""
        mu_p = float(reduced_mass(self.mass_gev, PROTON_MASS_GEV))
        number_density = self.local_density_gev_cm3 / self.mass_gev
        return (RATE_UNIT_TONNE_YEAR_KEV * number_density * self.cross_section_cm2
                * mass_fraction * nucleus.mass_number**2
                * nucleus.helm_form_factor_squared(energies_kev) / mu_p**2)

    def describe(self):
        return {"mass_gev": self.mass_gev, "cross_section_cm2": self.cross_section_cm2,
                "local_density_gev_cm3": self.local_density_gev_cm3}


def _energies(energies_kev):
    energies = finite_array(energies_kev, "energies_kev")
    if energies.ndim > 1 or energies.size == 0 or np.any(energies < 0):
        raise ValueError("energies_kev must be a nonempty 1D array of nonnegative values")
    return energies.reshape(-1)


def directional_rate(energies_kev, directions, *, halo, target, dark_matter, lab_velocity,
                     per_nucleus=False):
    """d2R/dE dOmega in events / (tonne yr keV sr), shape (n_energy, n_direction).

    With ``per_nucleus=True`` returns a dict of contributions keyed by
    :meth:`Target.labels` (the element symbol unless isotopes share one).
    """
    energies = _energies(energies_kev)
    parts = {}
    for label, (nucleus, fraction) in zip(target.labels(), target.components, strict=True):
        vmin = minimum_speed(energies, dark_matter.mass_gev, nucleus.mass_gev)
        transform = halo.radon(vmin, directions, lab_velocity)
        coefficient = dark_matter.nucleus_coefficient(nucleus, fraction, energies)
        parts[label] = coefficient[:, None] * transform / (4.0 * np.pi)
    return parts if per_nucleus else sum(parts.values())


def recoil_spectrum(energies_kev, *, halo, target, dark_matter, lab_velocity,
                    directions=None, solid_angles=None):
    """Non-directional dR/dE in events / (tonne yr keV) from the halo integral eta.

    Uses the closed-form eta of truncated Maxwellians (and mixtures of them) unless
    a sky quadrature is supplied; with ``directions`` and ``solid_angles`` it
    integrates the Radon transform over the sky, which works for every halo model.
    """
    energies = _energies(energies_kev)
    total = np.zeros_like(energies)
    for nucleus, fraction in target.components:
        vmin = minimum_speed(energies, dark_matter.mass_gev, nucleus.mass_gev)
        eta = mean_inverse_speed(halo, vmin, lab_velocity, directions, solid_angles)
        total += dark_matter.nucleus_coefficient(nucleus, fraction, energies) * eta / 2.0
    return total


def energy_grid(energy_range_kev, n_energy=200):
    """Logarithmic grid spanning [E_low, E_high] for trapezoidal integration."""
    low, high = (positive_scalar(e, "energy bound") for e in energy_range_kev)
    if not low < high:
        raise ValueError("energy range must satisfy E_low < E_high")
    if n_energy < 2:
        raise ValueError("n_energy must be at least 2")
    return np.geomspace(low, high, int(n_energy))


def energy_integrated_rate(energy_range_kev, directions, *, halo, target, dark_matter,
                           lab_velocity, n_energy=200):
    """Directional rate integrated over recoil energy, events / (tonne yr sr)."""
    energies = energy_grid(energy_range_kev, n_energy)
    rate = directional_rate(energies, directions, halo=halo, target=target,
                            dark_matter=dark_matter, lab_velocity=lab_velocity)
    return np.trapezoid(rate, energies, axis=0)


def sky_probabilities(rate_map, solid_angles):
    """Normalize a rate map per steradian into per-cell event probabilities."""
    rates = finite_array(rate_map, "rate_map")
    cells = finite_array(solid_angles, "solid_angles").reshape(-1)
    if np.any(rates < 0) or np.any(cells <= 0) or rates.shape[-1] != cells.size:
        raise ValueError("rates must be nonnegative with one positive solid angle per cell")
    weights = rates * cells
    total = weights.sum(axis=-1, keepdims=True)
    if np.any(total <= 0):
        raise ValueError("rate map has no events in the selected window")
    return weights / total
