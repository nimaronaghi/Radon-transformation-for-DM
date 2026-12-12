"""Elastic, nonrelativistic dark-matter--nucleus scattering kinematics.

Energies are recoil energies in keV, masses are in GeV/c^2 and speeds in km/s.
Inputs broadcast according to NumPy rules.
"""

import numpy as np

from ._validation import finite_array
from .constants import SPEED_OF_LIGHT_KM_S


def _masses(*values, names):
    arrays = [finite_array(value, name) for value, name in zip(values, names, strict=True)]
    if any(array.size == 0 for array in arrays):
        raise ValueError("energy and mass inputs must not be empty")
    if any(np.any(array <= 0) for array in arrays):
        raise ValueError("masses must be positive")
    return arrays


def reduced_mass(mass_a_gev, mass_b_gev):
    """Return m_a m_b / (m_a + m_b) without overflow for very unequal masses."""
    mass_a, mass_b = _masses(mass_a_gev, mass_b_gev, names=("mass_a_gev", "mass_b_gev"))
    smaller = np.minimum(mass_a, mass_b)
    larger = np.maximum(mass_a, mass_b)
    return smaller / (1.0 + smaller / larger)


def minimum_speed(energy_kev, dm_mass_gev, nucleus_mass_gev):
    """Return the elastic-scattering minimum speed in km/s.

    Uses v_min = c sqrt(m_N E_R / (2 mu^2)) (Gondolo 2002, Eq. 18), converting
    keV to GeV. Energy must be nonnegative and both masses positive. The
    nonrelativistic expression does not impose an escape-speed cutoff.
    """
    energy = finite_array(energy_kev, "energy_kev")
    dm_mass, nucleus_mass = _masses(dm_mass_gev, nucleus_mass_gev,
                                    names=("dm_mass_gev", "nucleus_mass_gev"))
    if energy.size == 0:
        raise ValueError("energy and mass inputs must not be empty")
    if np.any(energy < 0):
        raise ValueError("energy_kev must be nonnegative")
    energy, dm_mass, nucleus_mass = np.broadcast_arrays(energy, dm_mass, nucleus_mass)
    mu = reduced_mass(dm_mass, nucleus_mass)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        speed = (SPEED_OF_LIGHT_KM_S * np.sqrt(energy * 1e-6 / 2.0)
                 * np.sqrt(nucleus_mass) / mu)
    if not np.all(np.isfinite(speed)):
        raise ValueError("energy and masses produce a nonfinite minimum speed")
    return speed


def maximum_recoil_energy(speed_km_s, dm_mass_gev, nucleus_mass_gev):
    """Largest recoil energy (keV) a particle of the given lab speed can deposit.

    This is the head-on limit E_max = 2 mu^2 v^2 / m_N, the inverse of
    :func:`minimum_speed`.
    """
    speed = finite_array(speed_km_s, "speed_km_s")
    if speed.size == 0 or np.any(speed < 0):
        raise ValueError("speed_km_s must be nonempty and nonnegative")
    dm_mass, nucleus_mass = _masses(dm_mass_gev, nucleus_mass_gev,
                                    names=("dm_mass_gev", "nucleus_mass_gev"))
    mu = reduced_mass(dm_mass, nucleus_mass)
    beta = speed / SPEED_OF_LIGHT_KM_S
    return 2.0 * mu**2 * beta**2 / nucleus_mass * 1e6


def momentum_transfer(energy_kev, nucleus_mass_gev):
    """Momentum transfer q = sqrt(2 m_N E_R) in GeV/c."""
    energy = finite_array(energy_kev, "energy_kev")
    (nucleus_mass,) = _masses(nucleus_mass_gev, names=("nucleus_mass_gev",))
    if np.any(energy < 0):
        raise ValueError("energy_kev must be nonnegative")
    return np.sqrt(2.0 * nucleus_mass * energy * 1e-6)
