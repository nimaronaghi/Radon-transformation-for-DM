"""Explicit input contracts and a reproducible, unrestricted synthetic example."""

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np

from .radon import gaussian_radon


@dataclass(frozen=True)
class VelocityData:
    velocities: np.ndarray
    weights: np.ndarray | None
    metadata: dict


def _validate(velocities, weights):
    if np.asarray(velocities).dtype.kind not in "iuf":
        raise ValueError("velocities must contain real numbers")
    velocities = np.asarray(velocities, dtype=float)
    if velocities.ndim != 2 or velocities.shape[1] != 3 or not len(velocities):
        raise ValueError("velocities must have shape (N, 3), with N > 0")
    if not np.isfinite(velocities).all():
        raise ValueError("velocities must be finite")
    if weights is not None:
        if np.asarray(weights).dtype.kind not in "iuf":
            raise ValueError("weights must contain real numbers")
        weights = np.asarray(weights, dtype=float)
        if weights.shape != (len(velocities),):
            raise ValueError("weights must have shape (N,)")
        if not np.isfinite(weights).all() or (weights < 0).any() or not (weights > 0).any():
            raise ValueError("weights must be finite, nonnegative, and have positive total")
        # Scaling first avoids overflow when all weights are large.
        weights = weights / weights.max()
        weights = weights / weights.sum()
    return velocities, weights


def read_velocities(path, lab_velocity=None):
    """Read a safe NPZ; convert Galactic-rest velocities only with an explicit boost.

    Required metadata: schema_version=1, velocity_unit='km/s', frame='lab' or
    'galactic', axes='galactic-cartesian', kind and a nonempty source description.
    No object arrays, guessed columns, or implicit unit/frame conversions.
    """
    path = Path(path)
    with np.load(path, allow_pickle=False) as archive:
        if not {"velocities", "metadata"}.issubset(archive.files):
            raise ValueError("NPZ must contain velocities and scalar JSON metadata")
        encoded = archive["metadata"]
        if encoded.shape != () or encoded.dtype.kind != "U":
            raise ValueError("metadata must be a scalar JSON Unicode string")
        metadata = json.loads(str(encoded.item()))
        velocities, weights = _validate(
            archive["velocities"], archive["weights"] if "weights" in archive.files else None
        )
    if not isinstance(metadata, dict):
        raise ValueError("metadata must be a JSON object")
    expected = {"schema_version": 1, "velocity_unit": "km/s", "axes": "galactic-cartesian"}
    for key, value in expected.items():
        if metadata.get(key) != value:
            raise ValueError(f"metadata {key} must be {value!r}")
    if metadata.get("kind") not in {"synthetic", "simulation", "observational"}:
        raise ValueError("metadata kind must be synthetic, simulation, or observational")
    if not isinstance(metadata.get("source"), str) or not metadata["source"].strip():
        raise ValueError("metadata source must describe the data provenance")
    frame = metadata.get("frame")
    if frame == "lab":
        if lab_velocity is not None:
            raise ValueError("lab-frame input must not be boosted a second time")
    elif frame == "galactic":
        if lab_velocity is None:
            raise ValueError("Galactic-rest input requires --lab-velocity VX VY VZ (km/s)")
        if np.asarray(lab_velocity).dtype.kind not in "iuf":
            raise ValueError("lab velocity must contain real numbers")
        boost = np.asarray(lab_velocity, dtype=float)
        if boost.shape != (3,) or not np.isfinite(boost).all():
            raise ValueError("lab velocity must be three finite components in km/s")
        velocities = velocities - boost
    else:
        raise ValueError("metadata frame must be lab or galactic")
    metadata = dict(metadata, input_frame=frame, frame="lab")
    metadata["applied_lab_velocity_km_s"] = None if lab_velocity is None else list(map(float, lab_velocity))
    if lab_velocity is not None:
        metadata["lab_velocity_km_s"] = list(map(float, lab_velocity))
    metadata["input_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    metadata["input_filename"] = path.name
    return VelocityData(velocities, weights, metadata)


def synthetic_data(samples=16000, seed=2026):
    """Two untruncated Gaussians in Galactic Cartesian axes, already lab-frame.

    This deliberately illustrative mixture is not a fitted Milky Way model or an
    institutional dataset. The second component creates a visible recoil ring.
    """
    if isinstance(samples, bool) or not isinstance(samples, (int, np.integer)) or samples < 1:
        raise ValueError("samples must be a positive integer")
    rng = np.random.default_rng(seed)
    boost = np.array([11.0, 232.0, 7.0])
    means = np.array([[0., 0., 0.], [200., 80., -250.]]) - boost
    sigmas = [150., 30.]
    fractions = [0.85, 0.15]
    component = rng.choice(2, size=samples, p=fractions)
    velocities = np.empty((samples, 3))
    for i in range(2):
        mask = component == i
        velocities[mask] = rng.normal(means[i], sigmas[i], size=(mask.sum(), 3))
    metadata = {
        "schema_version": 1, "velocity_unit": "km/s", "frame": "lab",
        "axes": "galactic-cartesian", "kind": "synthetic",
        "source": "Seeded untruncated Gaussian mixture; illustrative parameters, not observations",
        "seed": int(seed), "samples": int(samples),
        "fractions": fractions, "means_lab_km_s": means.tolist(),
        "sigma_km_s": sigmas, "lab_velocity_km_s": boost.tolist(),
        "velocity_sha256": hashlib.sha256(velocities.astype('<f8').tobytes()).hexdigest(),
    }
    return VelocityData(velocities, None, metadata)


def mixture_radon(offsets, directions, metadata, bandwidth=0.0):
    """Analytical reference for the specified synthetic mixture only."""
    result = None
    for fraction, mean, sigma in zip(
        metadata["fractions"], metadata["means_lab_km_s"], metadata["sigma_km_s"], strict=True
    ):
        term = fraction * gaussian_radon(
            offsets, directions, mean, np.eye(3) * sigma**2, bandwidth=bandwidth
        )
        result = term if result is None else result + term
    return result
