"""Three-dimensional velocity Radon transforms.

For a normalized velocity distribution f(v), the Radon transform

    f_hat(w, q) = integral f(v) delta(v . q - w) d^3v

integrates f over the plane with unit normal q and signed offset w. For
elastic scattering in the laboratory frame, w = v_min and q is the nuclear
recoil direction (Gondolo 2002, Eqs. 18, 19, 22, 23 and 34:
https://arxiv.org/abs/hep-ph/0209110).

Velocities, signed offsets and Gaussian bandwidths are in km/s. Every
transform returns a density in (km/s)^-1 indexed by offset first and direction
second. Directions must be unit vectors in the same frame as the velocities.
These are normalized velocity projections, not detector event rates; see
:mod:`dm_radon.rates` for those.
"""

from math import erf
from numbers import Integral

import numpy as np

from ._validation import (
    bandwidth as _bandwidth,
    finite_array as _finite_array,
    positive_integer as _positive_integer,
    positive_scalar,
    query as _query,
    sample as _sample,
    vector3,
)

_SQRT_TWO_PI = np.sqrt(2.0 * np.pi)


def maxwellian_normalization(dispersion, escape_speed):
    """Fraction of an isotropic 3D Gaussian inside |v| < escape_speed.

    N_esc = erf(z/sqrt2) - sqrt(2/pi) z exp(-z^2/2) with z = v_esc / sigma,
    where sigma is the one-dimensional dispersion.
    """
    sigma = positive_scalar(dispersion, "dispersion")
    v_esc = positive_scalar(escape_speed, "escape_speed", allow_inf=True)
    if np.isinf(v_esc):
        return 1.0
    z = v_esc / sigma
    return erf(z / np.sqrt(2.0)) - np.sqrt(2.0 / np.pi) * z * np.exp(-z**2 / 2.0)


def maxwellian_radon(offsets, directions, dispersion, escape_speed=np.inf, mean=(0.0, 0.0, 0.0)):
    """Analytic Radon transform of a truncated isotropic Maxwellian.

    The distribution is f(v) ∝ exp(-|v - mean|^2 / (2 sigma^2)) for
    |v - mean| < escape_speed and zero outside, normalized to one. ``dispersion``
    is the ONE-dimensional dispersion sigma; for a Standard Halo Model with most
    probable speed v0, sigma = v0 / sqrt(2) (not the 3D dispersion sqrt(3/2) v0).
    The transform is

        [exp(-u^2 / (2 sigma^2)) - exp(-v_esc^2 / (2 sigma^2))] / (N_esc sqrt(2 pi) sigma)

    for |u| < v_esc with u = w - q . mean, and zero otherwise.
    """
    offsets, directions = _query(offsets, directions)
    sigma = positive_scalar(dispersion, "dispersion")
    v_esc = positive_scalar(escape_speed, "escape_speed", allow_inf=True)
    mean = vector3(mean, "mean")
    norm = maxwellian_normalization(sigma, v_esc)
    u = offsets[:, None] - (directions @ mean)[None, :]
    floor = 0.0 if np.isinf(v_esc) else np.exp(-v_esc**2 / (2.0 * sigma**2))
    with np.errstate(under="ignore"):
        values = (np.exp(-u**2 / (2.0 * sigma**2)) - floor) / (norm * _SQRT_TWO_PI * sigma)
    if not np.isinf(v_esc):
        values = np.where(np.abs(u) < v_esc, values, 0.0)
    return np.maximum(values, 0.0)


def covariance_matrix(covariance):
    """Validate a (3, 3) symmetric positive-definite covariance; return it and its Cholesky factor."""
    covariance = _finite_array(covariance, "covariance")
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
    return covariance, factor


def gaussian_radon(offsets, directions, mean, covariance, bandwidth=0.0):
    """Analytic Radon transform of a normalized, untruncated 3D Gaussian.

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
    covariance, factor = covariance_matrix(covariance)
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
