"""Three-dimensional velocity Radon transforms in the laboratory frame.

Velocities, signed plane offsets, and Gaussian bandwidths are in km/s.
Every transform returns a density in (km/s)**-1, indexed by offset first
and direction second. A direction must be a unit vector in the same frame
as the velocities. These are normalized velocity projections, not complete
detector event rates.

The conventions follow Gondolo (2002), Eqs. 18, 19, 22, 23, and 34:
https://arxiv.org/abs/hep-ph/0209110.
"""

from numbers import Integral

import numpy as np


SPEED_OF_LIGHT_KM_S = 299792.458
_SQRT_TWO_PI = np.sqrt(2.0 * np.pi)


def _finite_array(value, name):
    """Convert real numeric input without silently discarding complex parts."""
    try:
        raw = np.asarray(value)
        if raw.dtype.kind not in "iuf":
            raise ValueError(f"{name} must contain real numbers")
        array = np.asarray(raw, dtype=float)
    except (TypeError, OverflowError, ValueError) as exc:
        raise ValueError(f"{name} must contain real numbers") from exc
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values")
    return array


def _bandwidth(value, *, allow_zero=False):
    array = _finite_array(value, "bandwidth")
    if array.ndim != 0 or array < 0 or (not allow_zero and array == 0):
        qualifier = "nonnegative" if allow_zero else "positive"
        raise ValueError(f"bandwidth must be a finite {qualifier} scalar")
    return float(array)


def _positive_integer(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral) or value <= 0:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def _query(offsets, directions):
    offsets = _finite_array(offsets, "offsets")
    if offsets.ndim > 1 or offsets.size == 0:
        raise ValueError("offsets must be a scalar or nonempty one-dimensional array")
    offsets = offsets.reshape(-1)
    directions = _finite_array(directions, "directions")
    if directions.shape == (3,):
        directions = directions.reshape(1, 3)
    if directions.ndim != 2 or directions.shape[1] != 3 or directions.shape[0] == 0:
        raise ValueError("directions must have shape (3,) or (M, 3), with M > 0")
    with np.errstate(over="ignore"):
        norms = np.linalg.norm(directions, axis=1)
    if not np.allclose(norms, 1.0, rtol=1e-7, atol=1e-10):
        raise ValueError("directions must be unit vectors")
    return offsets, directions


def _sample(velocities, weights):
    velocities = _finite_array(velocities, "velocities")
    if velocities.ndim != 2 or velocities.shape[1] != 3 or velocities.shape[0] == 0:
        raise ValueError("velocities must have shape (N, 3), with N > 0")
    if weights is None:
        masses = np.full(velocities.shape[0], 1.0 / velocities.shape[0])
    else:
        masses = _finite_array(weights, "weights")
        if masses.shape != (velocities.shape[0],):
            raise ValueError("weights must have shape (N,) matching velocities")
        if np.any(masses < 0) or not np.any(masses > 0):
            raise ValueError("weights must be nonnegative with positive total weight")
        # Rescale first to avoid overflow when summing large, valid weights.
        masses = masses / np.max(masses)
        masses = masses / np.sum(masses)
    return velocities, masses


def minimum_speed(energy_kev, dm_mass_gev, nucleus_mass_gev):
    """Return the elastic-scattering minimum speed in km/s.

    Inputs broadcast according to NumPy rules. Energy is a nonnegative
    recoil energy in keV; both masses must be positive and are in GeV/c^2.
    Uses c * sqrt(M * E / (2 * mu**2)), converting keV to GeV.
    This nonrelativistic expression does not impose an escape-speed cutoff.
    """
    energy = _finite_array(energy_kev, "energy_kev")
    dm_mass = _finite_array(dm_mass_gev, "dm_mass_gev")
    nucleus_mass = _finite_array(nucleus_mass_gev, "nucleus_mass_gev")
    if energy.size == 0 or dm_mass.size == 0 or nucleus_mass.size == 0:
        raise ValueError("energy and mass inputs must not be empty")
    if np.any(energy < 0):
        raise ValueError("energy_kev must be nonnegative")
    if np.any(dm_mass <= 0) or np.any(nucleus_mass <= 0):
        raise ValueError("masses must be positive")
    energy, dm_mass, nucleus_mass = np.broadcast_arrays(energy, dm_mass, nucleus_mass)
    smaller = np.minimum(dm_mass, nucleus_mass)
    larger = np.maximum(dm_mass, nucleus_mass)
    reduced_mass = smaller / (1.0 + smaller / larger)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        speed = (SPEED_OF_LIGHT_KM_S * np.sqrt(energy * 1e-6 / 2.0)
                 * np.sqrt(nucleus_mass) / reduced_mass)
    if not np.all(np.isfinite(speed)):
        raise ValueError("energy and masses produce a nonfinite minimum speed")
    return speed


def directions_from_lb(longitude_rad, latitude_rad):
    """Convert broadcast longitude/latitude in radians to (..., 3) vectors.

    Longitude is periodic; latitude must lie in [-pi/2, pi/2]. The x axis
    points toward (l, b) = (0, 0), the y axis toward (pi/2, 0), and the z
    axis toward the north pole. No velocity-frame conversion is performed.
    """
    longitude = _finite_array(longitude_rad, "longitude_rad")
    latitude = _finite_array(latitude_rad, "latitude_rad")
    if longitude.size == 0 or latitude.size == 0:
        raise ValueError("longitude and latitude inputs must not be empty")
    if np.any(np.abs(latitude) > np.pi / 2.0):
        raise ValueError("latitude_rad must lie in [-pi/2, pi/2]")
    longitude, latitude = np.broadcast_arrays(longitude, latitude)
    cos_latitude = np.cos(latitude)
    return np.stack((cos_latitude * np.cos(longitude),
                     cos_latitude * np.sin(longitude), np.sin(latitude)), axis=-1)


def gaussian_radon(offsets, directions, mean, covariance, bandwidth=0.0):
    """Analytic Radon transform of a normalized 3D Gaussian.

    ``mean`` has shape (3,) in km/s and ``covariance`` is a symmetric,
    positive-definite (3, 3) matrix in (km/s)^2. Optional nonnegative
    Gaussian smoothing adds bandwidth**2 to each projected variance.
    The result always has shape (number of offsets, number of directions).
    """
    offsets, directions = _query(offsets, directions)
    mean = _finite_array(mean, "mean")
    covariance = _finite_array(covariance, "covariance")
    bandwidth = _bandwidth(bandwidth, allow_zero=True)
    if mean.shape != (3,):
        raise ValueError("mean must have shape (3,)")
    if covariance.shape != (3, 3):
        raise ValueError("covariance must have shape (3, 3)")
    scale = np.max(np.abs(covariance))
    if not np.allclose(covariance, covariance.T, rtol=1e-12, atol=scale * 1e-12):
        raise ValueError("covariance must be symmetric")
    covariance = covariance / 2.0 + covariance.T / 2.0
    try:
        factor = np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError as exc:
        raise ValueError("covariance must be positive definite") from exc
    with np.errstate(over="ignore", invalid="ignore"):
        projected_mean = directions @ mean
        projected_factor = directions @ factor
        sigma = np.hypot(np.hypot(projected_factor[:, 0], projected_factor[:, 1]),
                         projected_factor[:, 2])
        sigma = np.hypot(sigma, bandwidth)
    if not np.all(np.isfinite(projected_mean)) or not np.all(np.isfinite(sigma)):
        raise ValueError("mean or covariance produces nonfinite projections")
    with np.errstate(over="ignore", under="ignore"):
        residual = (offsets[:, None] - projected_mean[None, :]) / sigma[None, :]
        result = np.exp(-0.5 * residual**2) / sigma[None, :] / _SQRT_TWO_PI
    if not np.all(np.isfinite(result)):
        raise ValueError("covariance and bandwidth produce a nonfinite density")
    return result


def _kernel_projection(points, masses, offsets, directions, bandwidth,
                       chunk_size, direction_chunk_size):
    result = np.zeros((offsets.size, directions.shape[0]), dtype=float)
    for direction_start in range(0, directions.shape[0], direction_chunk_size):
        direction_stop = direction_start + direction_chunk_size
        direction_block = directions[direction_start:direction_stop]
        for point_start in range(0, points.shape[0], chunk_size):
            point_stop = point_start + chunk_size
            projections = points[point_start:point_stop] @ direction_block.T
            if not np.all(np.isfinite(projections)):
                raise ValueError("velocities produce nonfinite projections")
            point_masses = masses[point_start:point_stop]
            # One offset at a time bounds workspace by the two chunk sizes,
            # independently of the number of requested offsets.
            for index, offset in enumerate(offsets):
                with np.errstate(over="ignore", under="ignore"):
                    kernel = (projections - offset) / bandwidth
                    np.square(kernel, out=kernel)
                    kernel *= -0.5
                    np.exp(kernel, out=kernel)
                result[index, direction_start:direction_stop] += point_masses @ kernel
    result /= bandwidth
    result /= _SQRT_TWO_PI
    if not np.all(np.isfinite(result)):
        raise ValueError("bandwidth produces a nonfinite density")
    return result


def particle_radon(velocities, offsets, directions, bandwidth=25.0, weights=None,
                   chunk_size=2048, direction_chunk_size=64):
    """Gaussian-smoothed Radon transform of weighted velocity particles.

    Each particle contributes a normalized one-dimensional Gaussian at
    its projected speed. ``velocities`` has shape (N, 3); optional (N,)
    nonnegative weights are normalized internally and must sum positively.
    ``bandwidth`` must be positive. The smoothing is part of the estimator,
    so compare against ``gaussian_radon(..., bandwidth=bandwidth)``.

    Points and directions are independently chunked. Kernel workspace is
    O(chunk_size * direction_chunk_size), without an offsets-by-particles-
    by-directions allocation. Normalizing weights also requires O(N) storage.
    """
    velocities, masses = _sample(velocities, weights)
    offsets, directions = _query(offsets, directions)
    bandwidth = _bandwidth(bandwidth)
    chunk_size = _positive_integer(chunk_size, "chunk_size")
    direction_chunk_size = _positive_integer(direction_chunk_size, "direction_chunk_size")
    return _kernel_projection(velocities, masses, offsets, directions, bandwidth,
                              chunk_size, direction_chunk_size)


def _histogram_bins(bins, velocities):
    if isinstance(bins, Integral):
        return _positive_integer(bins, "bins")
    try:
        axes = list(bins)
    except TypeError as exc:
        raise ValueError("bins must be a positive integer or three axis specifications") from exc
    if len(axes) != 3:
        raise ValueError("bins must specify exactly three axes")
    validated = []
    for axis, specification in enumerate(axes):
        if isinstance(specification, Integral):
            validated.append(_positive_integer(specification, "bins"))
            continue
        edges = _finite_array(specification, "bin edges")
        if edges.ndim != 1 or edges.size < 2 or np.any(edges[1:] <= edges[:-1]):
            raise ValueError("bin edges must be one-dimensional and strictly increasing")
        if edges[0] > np.min(velocities[:, axis]) or edges[-1] < np.max(velocities[:, axis]):
            raise ValueError("bin edges must cover all velocities; probability cannot be discarded")
        validated.append(edges)
    return validated


def histogram_radon(velocities, offsets, directions, bins=24, bandwidth=25.0,
                    weights=None, chunk_size=2048, direction_chunk_size=64):
    """Midpoint approximation to the smoothed velocity Radon transform.

    Histogram cell *probability masses* are placed at the actual edge
    midpoints, then evaluated with the same Gaussian kernel as particles.
    This is a midpoint approximation, not an exact plane/voxel integral.
    Cell widths should be small relative to bandwidth for good accuracy.
    The masses already include cell volumes; no density normalization or
    additional volume factor is needed.

    ``bins`` can be a positive integer, three positive counts, or three
    arrays of strictly increasing finite edges. Explicit edges must cover
    every particle. Empty cells are skipped. Normalized weights, output
    shape, units, and evaluation chunks follow :func:`particle_radon`.
    Histogram storage itself grows with the product of the three counts.
    """
    velocities, masses = _sample(velocities, weights)
    offsets, directions = _query(offsets, directions)
    bandwidth = _bandwidth(bandwidth)
    chunk_size = _positive_integer(chunk_size, "chunk_size")
    direction_chunk_size = _positive_integer(direction_chunk_size, "direction_chunk_size")
    bins = _histogram_bins(bins, velocities)
    histogram, edges = np.histogramdd(velocities, bins=bins, weights=masses, density=False)
    occupied = np.nonzero(histogram)
    centers = [edge[:-1] / 2.0 + edge[1:] / 2.0 for edge in edges]
    points = np.column_stack([centers[axis][occupied[axis]] for axis in range(3)])
    cell_masses = histogram[occupied]
    return _kernel_projection(points, cell_masses, offsets, directions, bandwidth,
                              chunk_size, direction_chunk_size)
