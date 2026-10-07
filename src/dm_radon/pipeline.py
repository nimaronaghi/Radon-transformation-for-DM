"""Reproducible analysis products with coordinates, units, and source hashes."""

import hashlib
import json
from pathlib import Path
import platform

import matplotlib
import numpy as np

from . import __version__
from .core import directions_from_lb, histogram_radon, minimum_speed, particle_radon
from .data import mixture_radon
from .plotting import plot_maps, plot_validation


def sky_grid(nlon=144, nlat=72):
    """Equal-solid-angle rectangular cells; longitude increases left on the map.

    Uniform sin(latitude), rather than latitude, gives equal cell solid angles.
    Evaluate at each cell's longitude and sin(latitude) midpoint.
    """
    for name, value in (("nlon", nlon), ("nlat", nlat)):
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < 4:
            raise ValueError(f"{name} must be an integer >= 4")
    lon_edges = np.linspace(np.pi, -np.pi, nlon + 1)
    sin_edges = np.linspace(-1, 1, nlat + 1)
    lat_edges = np.arcsin(sin_edges)
    lon = (lon_edges[:-1] + lon_edges[1:]) / 2
    lat = np.arcsin((sin_edges[:-1] + sin_edges[1:]) / 2)
    longitude, latitude = np.meshgrid(lon, lat)
    return {
        "longitude_edges_rad": lon_edges, "latitude_edges_rad": lat_edges,
        "longitude_rad": longitude, "latitude_rad": latitude,
        "solid_angle_sr": np.full((nlat, nlon), 4 * np.pi / (nlon * nlat)),
        "directions": directions_from_lb(longitude, latitude).reshape(-1, 3),
    }


def _source_hashes():
    return {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted(Path(__file__).parent.glob("*.py"))}


def run_analysis(data, output, *, energies=(5., 20., 40.), dm_mass=100.,
                 nucleus_mass=26.16, bandwidth=25., nlon=144, nlat=72,
                 reference=False, overwrite=False):
    """Calculate lab-frame recoil maps. A synthetic analytical reference is opt-in."""
    if np.asarray(energies).dtype.kind not in "iuf":
        raise ValueError("recoil energies must contain real numbers")
    energies = np.asarray(energies, dtype=float)
    if energies.ndim != 1 or not 1 <= energies.size <= 6:
        raise ValueError("provide between 1 and 6 recoil energies")
    if np.ndim(dm_mass) != 0 or np.ndim(nucleus_mass) != 0:
        raise ValueError("analysis masses must be scalars")
    thresholds = minimum_speed(energies, dm_mass, nucleus_mass)
    grid = sky_grid(nlon, nlat)
    nlon, nlat = int(nlon), int(nlat)
    if data.metadata.get("frame") != "lab":
        raise ValueError("run_analysis requires lab-frame velocities")
    if reference and data.metadata.get("kind") != "synthetic":
        raise ValueError("analytical comparison is available only for the synthetic demo")
    output = Path(output)
    if output.exists() and any(output.iterdir()) and not overwrite:
        raise FileExistsError("output folder is not empty; choose a new folder or pass --overwrite")
    if not reference and output.exists() and any(output.glob("validation.*")):
        raise ValueError("folder contains synthetic validation products; choose a separate analysis folder")
    estimates = particle_radon(data.velocities, thresholds, grid["directions"],
                               bandwidth=bandwidth, weights=data.weights)
    estimates = estimates.reshape(len(energies), nlat, nlon)
    analytical = None
    if reference:
        analytical = mixture_radon(thresholds, grid["directions"], data.metadata, bandwidth)
        analytical = analytical.reshape(estimates.shape)
        if np.any(np.max(analytical, axis=(1, 2)) == 0):
            raise ValueError("analytical map underflows at a requested energy; lower the recoil energy")
    output.mkdir(parents=True, exist_ok=True)
    arrays = dict(grid, energies_kev=energies, vmin_km_s=thresholds, radon_s_per_km=estimates)
    if reference:
        arrays["analytical_smoothed_s_per_km"] = analytical
    np.savez_compressed(output / "sky_maps.npz", **arrays)
    plot_maps(grid, energies, estimates, output, analytical, data.metadata["kind"])
    report = {
        "schema_version": 1, "package_version": __version__, "data": data.metadata,
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "matplotlib": matplotlib.__version__},
        "source_sha256": _source_hashes(),
        "parameters": {
            "dm_mass_gev": float(dm_mass), "nucleus_mass_gev": float(nucleus_mass),
            "energies_kev": energies.tolist(), "vmin_km_s": thresholds.tolist(),
            "kernel_bandwidth_km_s": float(bandwidth), "samples": len(data.velocities),
            "nlon": nlon, "nlat": nlat,
            "weighting": "equal" if data.weights is None else "normalized input weights",
        },
        "numerically_zero_map_energies_kev": energies[np.max(estimates, axis=(1, 2)) == 0].tolist(),
        "conventions": {
            "quantity": "Gaussian-regularized velocity Radon transform, not an event rate",
            "unit": "(km/s)^-1", "frame": "lab", "axes": "Galactic Cartesian",
            "direction": "nuclear recoil momentum; longitude increases to the left",
            "grid": "equal solid angle in longitude and sin(latitude); midpoint samples",
        },
    }
    if reference:
        peak = np.max(analytical, axis=(1, 2))
        report["validation"] = {
            "sky_rms_error_over_analytical_peak": (
                np.sqrt(np.mean((estimates - analytical)**2, axis=(1, 2))) / peak
            ).tolist(),
            "sky_max_error_over_analytical_peak": (
                np.max(np.abs(estimates - analytical), axis=(1, 2)) / peak
            ).tolist(),
            "comparison": "Same kernel applied to analytical model; errors include sampling noise",
        }
        report["validation"].update(_validation_products(data, bandwidth, output))
    report["outputs_sha256"] = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(output.iterdir())
        if path.is_file() and path.name in {
            "sky_maps.npz", "sky_maps.pdf", "sky_maps.svg", "sky_maps.png",
            "validation.npz", "validation.csv", "validation.pdf", "validation.svg", "validation.png"
        } and (reference or not path.name.startswith("validation"))
    }
    (output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                      encoding="utf-8", newline="\n")
    return report


def _validation_products(data, bandwidth, output):
    stream_mean = np.asarray(data.metadata["means_lab_km_s"][1])
    direction = stream_mean / np.linalg.norm(stream_mean)
    offsets = np.linspace(-1200, 1200, 401)
    particle = particle_radon(data.velocities, offsets, direction, bandwidth=bandwidth,
                             weights=data.weights)[:, 0]
    smooth = mixture_radon(offsets, direction, data.metadata, bandwidth)[:, 0]
    exact = mixture_radon(offsets, direction, data.metadata)[:, 0]
    comparison_grid = sky_grid(12, 4)
    comparison_offsets = [0., 150., 300.]
    baseline = particle_radon(data.velocities, comparison_offsets, comparison_grid["directions"],
                              bandwidth=bandwidth, weights=data.weights)
    convergence = []
    for bins in (8, 16, 32, 64):
        histogram = histogram_radon(data.velocities, comparison_offsets, comparison_grid["directions"],
                                    bins=bins, bandwidth=bandwidth, weights=data.weights)
        convergence.append([bins, float(np.sqrt(np.mean((histogram - baseline)**2)) / baseline.max())])
    convergence = np.array(convergence)
    with (output / "validation.csv").open("w", encoding="utf-8", newline="\n") as table:
        np.savetxt(table, convergence, delimiter=",", comments="",
                   header="bins_per_axis,rms_error_over_particle_peak", fmt=["%d", "%.12g"])
    np.savez_compressed(output / "validation.npz", offsets_km_s=offsets,
                        direction=direction, particle_s_per_km=particle,
                        analytical_smoothed_s_per_km=smooth, analytical_exact_s_per_km=exact,
                        histogram_convergence=convergence)
    plot_validation(offsets, particle, smooth, exact, convergence, output)
    return {
        "signed_projection_integral": float(np.trapezoid(particle, offsets)),
        "projection_integration_range_km_s": [float(offsets[0]), float(offsets[-1])],
        "histogram_rms_error_over_particle_peak": convergence[:, 1].tolist(),
        "histogram_bins_per_axis": convergence[:, 0].astype(int).tolist(),
    }
