"""Nuclear form factors and target compositions against independent references."""

import numpy as np
import pytest

from dm_radon.constants import ATOMIC_MASS_UNIT_GEV, HBAR_C_GEV_FM
from dm_radon.nuclear import HE_CF4, NUCLEI, Target, parse_formula


def test_helm_form_factor_is_one_at_zero_momentum_and_decreases():
    for nucleus in NUCLEI.values():
        assert nucleus.helm_form_factor_squared(0.0) == pytest.approx(1.0)
    values = NUCLEI["F"].helm_form_factor_squared(np.linspace(0.0, 50.0, 101))
    assert np.all(np.diff(values) < 0)


def test_helm_small_momentum_expansion():
    # F^2 ~ 1 - q^2 (r_n^2 / 5 + s^2) for small q (Lewin & Smith 1996, Eq. 4.7).
    nucleus = NUCLEI["Xe"]
    energy = 0.01
    q = np.sqrt(2 * nucleus.mass_gev * energy * 1e-6) / HBAR_C_GEV_FM
    c = 1.23 * 132 ** (1 / 3) - 0.60
    radius_squared = c**2 + 7 / 3 * np.pi**2 * 0.52**2 - 5 * 0.9**2
    expected = 1 - q**2 * (radius_squared / 5 + 0.9**2)
    assert nucleus.helm_form_factor_squared(energy) == pytest.approx(expected, rel=1e-6)


def test_helm_first_zero_follows_the_spherical_bessel_zero():
    nucleus = NUCLEI["Xe"]
    c = 1.23 * 132 ** (1 / 3) - 0.60
    radius = np.sqrt(c**2 + 7 / 3 * np.pi**2 * 0.52**2 - 5 * 0.9**2)
    q_zero = 4.493409457909064 / radius * HBAR_C_GEV_FM       # first zero of j1(x)
    energy_zero = q_zero**2 / (2 * nucleus.mass_gev) * 1e6
    energies = np.linspace(energy_zero - 5, energy_zero + 5, 2001)
    values = nucleus.helm_form_factor_squared(energies)
    assert energies[np.argmin(values)] == pytest.approx(energy_zero, abs=0.01)
    assert values.min() < 1e-9


def test_he_cf4_mass_fractions_follow_from_the_molar_mixture():
    helium, carbon, fluorine = 4.00260325, 12.0, 18.99840316
    total = 0.6 * helium + 0.4 * (carbon + 4 * fluorine)
    fractions = HE_CF4.mass_fractions()
    assert fractions["He"] == pytest.approx(0.6 * helium / total)
    assert fractions["C"] == pytest.approx(0.4 * carbon / total)
    assert fractions["F"] == pytest.approx(1.6 * fluorine / total)
    assert NUCLEI["F"].mass_gev == pytest.approx(fluorine * ATOMIC_MASS_UNIT_GEV)


@pytest.mark.parametrize("formula,expected", [
    ("He", {"He": 1}), ("CF4", {"C": 1, "F": 4}), ("SF6", {"S": 1, "F": 6}),
    ("C4H10", {"C": 4, "H": 10}), ("CHF3", {"C": 1, "H": 1, "F": 3}),
])
def test_formula_parser(formula, expected):
    assert parse_formula(formula) == expected


@pytest.mark.parametrize("formula", ["", "cf4", "Cf4", "CF-4", "Zz"])
def test_formula_parser_rejects_unknown_input(formula):
    with pytest.raises(ValueError):
        parse_formula(formula)


def test_target_rejects_fractions_that_do_not_sum_to_one():
    with pytest.raises(ValueError):
        Target("bad", ((NUCLEI["F"], 0.5),))
    with pytest.raises(ValueError):
        Target.from_molar_composition("empty", {})
