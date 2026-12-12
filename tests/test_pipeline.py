"""End-to-end contracts: frames, coordinates, weights, products, and provenance."""

import hashlib
import json
import subprocess
import sys

import numpy as np
import pytest

from dm_radon.cli import main
from dm_radon.radon import gaussian_radon, particle_radon
from dm_radon.data import VelocityData, read_velocities, synthetic_data
from dm_radon.pipeline import _validation_products, run_analysis
from dm_radon.sky import sky_grid


def write_input(path, velocities, frame="lab", weights=None, **extra):
    metadata = dict(schema_version=1, velocity_unit="km/s", frame=frame,
                    axes="galactic-cartesian", kind="synthetic", source="Test fixture")
    metadata.update(extra)
    arrays = dict(velocities=velocities, metadata=json.dumps(metadata))
    if weights is not None:
        arrays["weights"] = weights
    np.savez(path, **arrays)


def test_grid_area_orientation_and_isotropic_reference():
    grid = sky_grid(48, 24)
    assert grid["solid_angle_sr"].sum() == pytest.approx(4 * np.pi)
    np.testing.assert_allclose(np.linalg.norm(grid["directions"], axis=1), 1)
    iso = gaussian_radon(100., grid["directions"], [0, 0, 0], np.eye(3) * 100**2)
    np.testing.assert_allclose(iso, iso[0, 0])
    # A beam travelling in +y recoils toward l=90 deg, on the LEFT of the image.
    beam = gaussian_radon(300., grid["directions"], [0, 300, 0], np.eye(3) * 10**2)[0]
    row, col = np.unravel_index(beam.argmax(), grid["longitude_rad"].shape)
    assert col < 24
    assert np.rad2deg(grid["longitude_rad"][row, col]) == pytest.approx(90., abs=4)
    assert abs(grid["latitude_rad"][row, col]) < 0.05
    lon = grid["longitude_edges_rad"]
    lat = grid["latitude_edges_rad"]
    actual_areas = np.diff(np.sin(lat))[:, None] * -np.diff(lon)[None, :]
    np.testing.assert_allclose(actual_areas, grid["solid_angle_sr"])


def test_equivalent_frames_preserve_weights_and_metadata(tmp_path, monkeypatch):
    # Numerical integration test; figure generation is exercised separately below.
    monkeypatch.setattr("dm_radon.pipeline.plot_maps", lambda *args: None)
    velocities = np.array([[30., -150., 40.], [100., -230., 20.], [-80., -100., -60.]])
    boost = np.array([11., 232., 7.])
    weights = np.array([1., 4., 2.])
    gal = tmp_path / "gal.npz"
    lab = tmp_path / "lab.npz"
    write_input(gal, velocities + boost, frame="galactic", weights=weights)
    write_input(lab, velocities, weights=weights, lab_velocity_km_s=boost.tolist())
    gal_data = read_velocities(gal, boost)
    lab_data = read_velocities(lab)
    np.testing.assert_allclose(gal_data.velocities, lab_data.velocities)
    np.testing.assert_allclose(gal_data.weights, weights / weights.sum())
    assert lab_data.metadata["lab_velocity_km_s"] == boost.tolist()
    assert lab_data.metadata["applied_lab_velocity_km_s"] is None
    assert gal_data.metadata["applied_lab_velocity_km_s"] == boost.tolist()
    assert gal_data.metadata["input_sha256"] == hashlib.sha256(gal.read_bytes()).hexdigest()
    outputs = [tmp_path / "gal-map", tmp_path / "lab-map"]
    for data, output in zip([gal_data, lab_data], outputs, strict=True):
        report = run_analysis(data, output, energies=[5, 20], nlon=np.int64(12), nlat=np.int64(8))
        assert report["parameters"]["weighting"] == "normalized input weights"
        saved_report = json.loads((output / "report.json").read_text(encoding="utf-8"))
        assert saved_report["parameters"]["nlon"] == 12
    with np.load(outputs[0] / "sky_maps.npz") as one, np.load(outputs[1] / "sky_maps.npz") as two:
        np.testing.assert_allclose(one["radon_s_per_km"], two["radon_s_per_km"])
        expected = particle_radon(velocities, two["vmin_km_s"], two["directions"], weights=weights)
        np.testing.assert_allclose(two["radon_s_per_km"].reshape(2, -1), expected)


@pytest.mark.parametrize("metadata", [
    {"frame": "unknown"}, {"velocity_unit": "m/s"}, {"axes": "unknown"},
    {"kind": "unknown"}, {"source": ""}, {"schema_version": 2},
])
def test_bad_metadata_rejected(tmp_path, metadata):
    source = tmp_path / "bad.npz"
    write_input(source, np.zeros((2, 3)), **metadata)
    with pytest.raises(ValueError):
        read_velocities(source)


@pytest.mark.parametrize("velocities,weights", [
    (np.zeros((2, 4)), None), (np.empty((0, 3)), None), ([[np.nan, 0, 0]], None),
    ([[1 + 2j, 0, 0]], None), ([["1", "0", "0"]], None),
    (np.zeros((2, 3)), [0, 0]), (np.zeros((2, 3)), [-1, 2]),
    (np.zeros((2, 3)), [1 + 1j, 1]), (np.zeros((2, 3)), [1]),
])
def test_invalid_particles_rejected(tmp_path, velocities, weights):
    source = tmp_path / "bad.npz"
    write_input(source, velocities, weights=weights)
    with pytest.raises(ValueError):
        read_velocities(source)


def test_explicit_frame_conversion_and_safe_loading(tmp_path):
    source = tmp_path / "velocities.npz"
    write_input(source, np.zeros((3, 3)), frame="galactic")
    with pytest.raises(ValueError, match="requires --lab-velocity"):
        read_velocities(source)
    with pytest.raises(ValueError, match="real numbers"):
        read_velocities(source, [1j, 0, 0])
    write_input(source, np.zeros((3, 3)))
    with pytest.raises(ValueError, match="second time"):
        read_velocities(source, [0, 0, 0])
    np.savez(source, velocities=np.array([{}], dtype=object), metadata=json.dumps({}))
    with pytest.raises(ValueError):
        read_velocities(source)


def test_weighted_validation_uses_same_particles(tmp_path, monkeypatch):
    monkeypatch.setattr("dm_radon.pipeline.plot_validation", lambda *args: None)
    sample = synthetic_data(100, 9)
    weights = np.linspace(0., 2., 100)
    data = VelocityData(sample.velocities, weights, sample.metadata)
    _validation_products(data, 30., tmp_path)
    with np.load(tmp_path / "validation.npz") as arrays:
        expected = particle_radon(data.velocities, arrays["offsets_km_s"], arrays["direction"],
                                  bandwidth=30., weights=weights)[:, 0]
        np.testing.assert_allclose(expected, arrays["particle_s_per_km"])


def test_reproducible_demo_exports_and_refuses_mixed_reuse(tmp_path):
    one = synthetic_data(200, 32)
    two = synthetic_data(200, 32)
    np.testing.assert_array_equal(one.velocities, two.velocities)
    out = tmp_path / "demo"
    report = run_analysis(one, out, energies=[5.], reference=True, nlon=12, nlat=8)
    assert report["validation"]["signed_projection_integral"] == pytest.approx(1, abs=1e-8)
    for name, digest in report["outputs_sha256"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    for name in ["sky_maps", "validation"]:
        assert (out / f"{name}.pdf").read_bytes().startswith(b"%PDF")
        assert (out / f"{name}.png").read_bytes().startswith(b"\x89PNG")
        assert "<svg" in (out / f"{name}.svg").read_text(encoding="utf-8")
    with pytest.raises(FileExistsError):
        run_analysis(two, out, nlon=8, nlat=4)
    with pytest.raises(ValueError, match="separate analysis folder"):
        run_analysis(two, out, nlon=8, nlat=4, overwrite=True)


def test_underflow_comparison_rejected_before_output(tmp_path):
    output = tmp_path / "underflow"
    with pytest.raises(ValueError, match="underflows"):
        run_analysis(synthetic_data(10), output, energies=[1e12], reference=True, nlon=8, nlat=4)
    assert not output.exists()


def test_cli_errors_are_actionable(tmp_path, capsys):
    with pytest.raises(SystemExit) as error:
        main(["demo", "--samples", "0", "--output", str(tmp_path / "bad")])
    assert error.value.code == 2
    assert "samples must be a positive integer" in capsys.readouterr().err
    assert not (tmp_path / "bad").exists()


def test_library_import_preserves_callers_plotting_backend():
    result = subprocess.run(
        [sys.executable, "-c", "import matplotlib; matplotlib.use('svg'); "
         "import dm_radon.pipeline; assert matplotlib.get_backend().lower() == 'svg'"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("arguments", [
    {"energies": [5 + 1j]}, {"dm_mass": [100.]}, {"nucleus_mass": [26.16]},
])
def test_invalid_analysis_parameters_rejected_before_output(tmp_path, arguments):
    output = tmp_path / "invalid"
    with pytest.raises(ValueError):
        run_analysis(synthetic_data(10), output, nlon=8, nlat=4, **arguments)
    assert not output.exists()


def test_zero_signal_analysis_exports_finite_report(tmp_path):
    report = run_analysis(synthetic_data(10), tmp_path / "zero", energies=[1e12], nlon=8, nlat=4)
    assert report["numerically_zero_map_energies_kev"] == [1e12]
    with np.load(tmp_path / "zero" / "sky_maps.npz") as maps:
        assert np.all(maps["radon_s_per_km"] == 0)
