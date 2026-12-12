"""Elastic kinematics against analytic limits and published benchmark values."""

import numpy as np
import pytest

from dm_radon.kinematics import (
    maximum_recoil_energy,
    minimum_speed,
    momentum_transfer,
    reduced_mass,
)
from dm_radon.nuclear import NUCLEI


def test_reduced_mass_limits_and_symmetry():
    assert reduced_mass(1.0, 1.0) == pytest.approx(0.5)
    assert reduced_mass(2.0, 3.0) == pytest.approx(1.2)
    assert reduced_mass(3.0, 2.0) == pytest.approx(1.2)
    # Very unequal masses: mu -> the lighter mass without overflow or cancellation.
    assert reduced_mass(1e-6, 1e6) == pytest.approx(1e-6, rel=1e-11)


@pytest.mark.parametrize("dm_mass,energy,symbol,expected", [
    (5.0, 3.0, "He", 332.0), (5.0, 3.0, "F", 396.0),
    (100.0, 0.25, "He", 57.0), (100.0, 0.25, "F", 30.0),
])
def test_minimum_speed_matches_published_cygno_like_values(dm_mass, energy, symbol, expected):
    # Reynoso-Cordova, Bozorgnia & Piro (2026), Sec. 6.1, quoted to 1 km/s.
    speed = minimum_speed(energy, dm_mass, NUCLEI[symbol].mass_gev)
    assert speed == pytest.approx(expected, abs=0.6)


def test_maximum_recoil_energy_inverts_minimum_speed():
    energies = np.array([0.0, 0.5, 3.0, 40.0])
    speeds = minimum_speed(energies, 50.0, 17.7)
    np.testing.assert_allclose(maximum_recoil_energy(speeds, 50.0, 17.7), energies,
                               rtol=1e-12, atol=1e-15)


def test_momentum_transfer_reference_value():
    # q = sqrt(2 m_N E): 2 * 10 GeV * 5e-6 GeV = 1e-4 GeV^2.
    assert momentum_transfer(5.0, 10.0) == pytest.approx(0.01)


@pytest.mark.parametrize("arguments", [(-1.0, 1.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, np.nan)])
def test_invalid_kinematic_inputs_are_rejected(arguments):
    with pytest.raises(ValueError):
        minimum_speed(*arguments)
    with pytest.raises(ValueError):
        maximum_recoil_energy(*arguments)
