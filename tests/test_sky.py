"""Sky grids and the directional-readout response (head--tail and angular resolution)."""

import numpy as np
import pytest

from dm_radon.sky import Readout, antipodal_index, directions_from_lb, lb_from_directions, sky_grid, smear


def _dipole(grid, amplitude=0.6):
    weights = 1.0 + amplitude * grid["directions"][:, 1]
    return weights / weights.sum()


def test_antipodal_index_maps_each_cell_to_its_antipode():
    grid = sky_grid(24, 12)
    index = antipodal_index(24, 12)
    np.testing.assert_allclose(grid["directions"][index], -grid["directions"], atol=1e-12)
    np.testing.assert_array_equal(index[index], np.arange(index.size))
    with pytest.raises(ValueError):
        antipodal_index(25, 12)


def test_longitude_latitude_round_trip():
    longitude = np.array([0.1, 1.5, 3.0, 4.5, 6.2])
    latitude = np.array([-1.2, -0.3, 0.0, 0.7, 1.4])
    lon, lat = lb_from_directions(directions_from_lb(longitude, latitude))
    np.testing.assert_allclose(lon, longitude, atol=1e-12)
    np.testing.assert_allclose(lat, latitude, atol=1e-12)


@pytest.mark.parametrize("readout", [Readout(0.5), Readout(0.8, 20.0), Readout(1.0, 45.0)])
def test_readout_preserves_probability_and_isotropy(readout):
    grid = sky_grid(24, 12)
    isotropic = np.full(288, 1.0 / 288)
    np.testing.assert_allclose(readout.apply(isotropic, grid), isotropic, rtol=1e-12)
    observed = readout.apply(_dipole(grid), grid)
    assert observed.sum() == pytest.approx(1.0)
    assert np.all(observed >= 0)


def test_head_tail_mixing_and_axial_symmetry():
    grid = sky_grid(24, 12)
    p = _dipole(grid)
    mirror = p[antipodal_index(24, 12)]
    np.testing.assert_allclose(Readout(0.7).apply(p, grid), 0.7 * p + 0.3 * mirror)
    axial = Readout(0.5).apply(p, grid)
    np.testing.assert_allclose(axial, axial[antipodal_index(24, 12)])
    np.testing.assert_allclose(axial, np.full_like(p, 1.0 / p.size), rtol=1e-12)  # a pure dipole vanishes


def test_von_mises_fisher_smearing_has_the_expected_mean_cosine():
    grid = sky_grid(144, 72)
    point = np.zeros(grid["directions"].shape[0])
    target = np.argmax(grid["directions"] @ np.array([1.0, 0.0, 0.0]))
    point[target] = 1.0
    sigma = np.deg2rad(20.0)
    spread = smear(point, grid["directions"], 20.0)
    mean_cosine = spread @ (grid["directions"] @ grid["directions"][target])
    kappa = 1.0 / sigma**2
    assert mean_cosine == pytest.approx(1.0 / np.tanh(kappa) - 1.0 / kappa, abs=2e-3)


@pytest.mark.parametrize("arguments", [dict(head_tail_efficiency=0.4), dict(head_tail_efficiency=1.2),
                                       dict(angular_resolution_deg=-1.0)])
def test_invalid_readouts_are_rejected(arguments):
    with pytest.raises(ValueError):
        Readout(**arguments)
