"""Shared input validation. Every public function rejects, rather than repairs, bad input."""

from numbers import Integral

import numpy as np


def finite_array(value, name):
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


def positive_scalar(value, name, *, allow_zero=False, allow_inf=False):
    """Return a float scalar that is positive (or nonnegative) and finite unless allowed."""
    try:
        raw = np.asarray(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a real scalar") from exc
    if raw.dtype.kind not in "iuf" or raw.ndim != 0:
        raise ValueError(f"{name} must be a real scalar")
    number = float(raw)
    if np.isnan(number) or (np.isinf(number) and not allow_inf):
        raise ValueError(f"{name} must be finite")
    if number < 0 or (number == 0 and not allow_zero):
        qualifier = "nonnegative" if allow_zero else "positive"
        raise ValueError(f"{name} must be {qualifier}")
    return number


def bandwidth(value, *, allow_zero=False):
    array = finite_array(value, "bandwidth")
    if array.ndim != 0 or array < 0 or (not allow_zero and array == 0):
        qualifier = "nonnegative" if allow_zero else "positive"
        raise ValueError(f"bandwidth must be a finite {qualifier} scalar")
    return float(array)


def positive_integer(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral) or value <= 0:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def vector3(value, name):
    vector = finite_array(value, name)
    if vector.shape != (3,):
        raise ValueError(f"{name} must have shape (3,)")
    return vector


def unit_directions(directions):
    """Validate (3,) or (M, 3) unit vectors and return them as (M, 3)."""
    directions = finite_array(directions, "directions")
    if directions.shape == (3,):
        directions = directions.reshape(1, 3)
    if directions.ndim != 2 or directions.shape[1] != 3 or directions.shape[0] == 0:
        raise ValueError("directions must have shape (3,) or (M, 3), with M > 0")
    with np.errstate(over="ignore"):
        norms = np.linalg.norm(directions, axis=1)
    if not np.allclose(norms, 1.0, rtol=1e-7, atol=1e-10):
        raise ValueError("directions must be unit vectors")
    return directions


def offsets_1d(offsets):
    offsets = finite_array(offsets, "offsets")
    if offsets.ndim > 1 or offsets.size == 0:
        raise ValueError("offsets must be a scalar or nonempty one-dimensional array")
    return offsets.reshape(-1)


def query(offsets, directions):
    return offsets_1d(offsets), unit_directions(directions)


def sample(velocities, weights):
    velocities = finite_array(velocities, "velocities")
    if velocities.ndim != 2 or velocities.shape[1] != 3 or velocities.shape[0] == 0:
        raise ValueError("velocities must have shape (N, 3), with N > 0")
    if weights is None:
        masses = np.full(velocities.shape[0], 1.0 / velocities.shape[0])
    else:
        masses = finite_array(weights, "weights")
        if masses.shape != (velocities.shape[0],):
            raise ValueError("weights must have shape (N,) matching velocities")
        if np.any(masses < 0) or not np.any(masses > 0):
            raise ValueError("weights must be nonnegative with positive total weight")
        # Rescale first to avoid overflow when summing large, valid weights.
        masses = masses / np.max(masses)
        masses = masses / np.sum(masses)
    return velocities, masses
