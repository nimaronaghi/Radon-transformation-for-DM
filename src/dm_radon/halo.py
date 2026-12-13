"""Local dark-matter velocity distributions with laboratory-frame Radon transforms.

Every model describes Galactic-rest-frame velocities u along Galactic Cartesian
axes (+x toward the Galactic centre, +y along Galactic rotation, +z toward the
north Galactic pole). A detector moving with velocity V_lab sees v = u - V_lab,
so its Radon transform is the Galactic one evaluated at w = v_min + q . V_lab
(Gondolo 2002, Eq. 23). Each model implements

    radon(vmin, directions, lab_velocity) -> (n_vmin, n_directions) in s/km

and :func:`mean_inverse_speed` gives the non-directional halo integral eta.
"""

from dataclasses import dataclass, field
from math import erf, sqrt

import numpy as np

from ._validation import finite_array, offsets_1d, positive_scalar, unit_directions, vector3
from .radon import covariance_matrix, maxwellian_normalization, particle_radon


_erf_array = np.vectorize(erf, otypes=[float])


def _lab_offsets(vmin, directions, lab_velocity):
    vmin = offsets_1d(vmin)
    if np.any(vmin < 0):
        raise ValueError("vmin must be nonnegative")
    directions = unit_directions(directions)
    lab_velocity = vector3(lab_velocity, "lab_velocity")
    return vmin, directions, lab_velocity


@dataclass(frozen=True)
class MaxwellianHalo:
    """Isotropic Maxwell--Boltzmann distribution, sharply truncated, with a bulk flow.

    ``dispersion`` is the one-dimensional velocity dispersion sigma (km/s). The
    distribution is truncated at ``escape_speed`` in the rest frame of the bulk
    flow and moves with ``bulk_velocity`` relative to the Galactic rest frame.
    :meth:`standard` builds the Standard Halo Model (SHM), sigma = v0 / sqrt(2).
    """

    dispersion: float
    escape_speed: float = np.inf
    bulk_velocity: tuple = (0.0, 0.0, 0.0)

    def __post_init__(self):
        positive_scalar(self.dispersion, "dispersion")
        positive_scalar(self.escape_speed, "escape_speed", allow_inf=True)
        object.__setattr__(self, "bulk_velocity",
                           tuple(float(c) for c in vector3(self.bulk_velocity, "bulk_velocity")))

    @classmethod
    def standard(cls, v0=220.0, escape_speed=544.0, bulk_velocity=(0.0, 0.0, 0.0)):
        """SHM with most probable speed v0 (one-dimensional sigma = v0/sqrt2)."""
        v0 = positive_scalar(v0, "v0")
        return cls(v0 / sqrt(2.0), escape_speed, bulk_velocity)

    @property
    def most_probable_speed(self):
        return sqrt(2.0) * self.dispersion

    def radon(self, vmin, directions, lab_velocity=(0.0, 0.0, 0.0)):
        vmin, directions, lab_velocity = _lab_offsets(vmin, directions, lab_velocity)
        # Galactic offset w = vmin + q.V; a bulk flow shifts the plane by -q.u_b.
        relative = lab_velocity - np.asarray(self.bulk_velocity)
        offsets = vmin[:, None] + (directions @ relative)[None, :]
        return _maxwellian_pointwise(offsets, self.dispersion, self.escape_speed)

    def mean_inverse_speed(self, vmin, lab_velocity=(0.0, 0.0, 0.0)):
        """Closed-form eta(v_min) = <Theta(v - v_min)/v> in s/km.

        Standard result for a sharply truncated, shifted Maxwellian (e.g.
        Savage, Freese & Gondolo 2006, Appendix B; McCabe 2010). When the
        observer outruns the escape speed every particle is faster than
        v_e - v_esc and, by Newton's shell theorem, eta = 1 / v_e there.
        """
        vmin = offsets_1d(vmin)
        if np.any(vmin < 0):
            raise ValueError("vmin must be nonnegative")
        relative = vector3(lab_velocity, "lab_velocity") - np.asarray(self.bulk_velocity)
        v0 = self.most_probable_speed
        x = vmin / v0
        y = float(np.linalg.norm(relative)) / v0
        z = self.escape_speed / v0
        if np.isinf(z):
            if y < 1e-6:
                return 2.0 / (np.sqrt(np.pi) * v0) * np.exp(-x**2)
            return (_erf_array(x + y) - _erf_array(x - y)) / (2.0 * v0 * y)
        norm = erf(z) - 2.0 / np.sqrt(np.pi) * z * np.exp(-z**2)
        tail = np.exp(-z**2)
        if y < 1e-6:
            # Co-moving observer: the y -> 0 limit, accurate to O(y^2) and free of the
            # cancellation in [erf(x + y) - erf(x - y)] / y.
            eta = 2.0 / (np.sqrt(np.pi) * v0 * norm) * (np.exp(-x**2) - tail)
            return np.where(x < z, eta, 0.0)
        low = (_erf_array(x + y) - _erf_array(x - y) - 4.0 / np.sqrt(np.pi) * y * tail)
        mid = erf(z) - _erf_array(x - y) - 2.0 / np.sqrt(np.pi) * (z + y - x) * tail
        eta = np.where(x < z + y, mid, 0.0)
        eta = np.where(x < z - y, low, eta)
        # Clip the O(1e-19) negative round-off left by cancellation near the endpoint.
        eta = np.maximum(eta / (2.0 * norm * v0 * y), 0.0)
        return np.where(x < y - z, 1.0 / (v0 * y), eta)

    def sample(self, size, rng):
        """Draw Galactic-frame velocities (km/s) by rejection from the Gaussian."""
        chunks, needed = [], int(size)
        while needed > 0:
            draw = rng.normal(0.0, self.dispersion, size=(max(2 * needed, 64), 3))
            if np.isfinite(self.escape_speed):
                draw = draw[np.linalg.norm(draw, axis=1) < self.escape_speed]
            chunks.append(draw[:needed])
            needed -= len(chunks[-1])
        return np.concatenate(chunks) + np.asarray(self.bulk_velocity)

    def describe(self):
        return {"model": "truncated Maxwellian", "dispersion_km_s": self.dispersion,
                "most_probable_speed_km_s": self.most_probable_speed,
                "escape_speed_km_s": self.escape_speed,
                "bulk_velocity_km_s": list(self.bulk_velocity)}


def _maxwellian_pointwise(offsets, dispersion, escape_speed):
    """Evaluate the isotropic truncated-Maxwellian transform at per-direction offsets."""
    norm = maxwellian_normalization(dispersion, escape_speed)
    floor = 0.0 if np.isinf(escape_speed) else np.exp(-escape_speed**2 / (2.0 * dispersion**2))
    with np.errstate(under="ignore"):
        values = (np.exp(-offsets**2 / (2.0 * dispersion**2)) - floor) \
            / (norm * np.sqrt(2.0 * np.pi) * dispersion)
    if np.isfinite(escape_speed):
        values = np.where(np.abs(offsets) < escape_speed, values, 0.0)
    return np.maximum(values, 0.0)


def spherical_to_galactic(radial, polar, azimuthal):
    """Map (u_r, u_theta, u_phi) at the Sun to Galactic Cartesian (u_x, u_y, u_z).

    Uses a Galactocentric frame with x toward the Galactic centre (the Sun on
    the -x axis) and theta measured from the north pole, so at the Sun
    r_hat = -x_hat, theta_hat = -z_hat and phi_hat = -y_hat. Negative u_phi is
    corotation with the disc, as in Reynoso-Cordova, Bozorgnia & Piro (2026).
    """
    return np.array([-float(radial), -float(azimuthal), -float(polar)])


@dataclass(frozen=True)
class GaussianHalo:
    """Untruncated multivariate Gaussian with arbitrary mean and covariance."""

    mean: tuple
    covariance: tuple

    def __post_init__(self):
        mean = vector3(self.mean, "mean")
        covariance, _ = covariance_matrix(self.covariance)
        object.__setattr__(self, "mean", tuple(map(float, mean)))
        object.__setattr__(self, "covariance", tuple(tuple(map(float, row)) for row in covariance))

    @classmethod
    def from_spherical(cls, mean=(0.0, 0.0, 0.0), dispersions=(155.6, 155.6, 155.6)):
        """Build from Sun-centred spherical components (u_r, u_theta, u_phi), km/s."""
        sigma_r, sigma_theta, sigma_phi = (positive_scalar(s, "dispersion") for s in dispersions)
        return cls(tuple(spherical_to_galactic(*mean)),
                   tuple(map(tuple, np.diag([sigma_r**2, sigma_phi**2, sigma_theta**2]))))

    def radon(self, vmin, directions, lab_velocity=(0.0, 0.0, 0.0)):
        vmin, directions, lab_velocity = _lab_offsets(vmin, directions, lab_velocity)
        covariance = np.asarray(self.covariance)
        sigma = np.sqrt(np.einsum("ij,jk,ik->i", directions, covariance, directions))
        center = directions @ (np.asarray(self.mean) - lab_velocity)
        residual = (vmin[:, None] - center[None, :]) / sigma[None, :]
        with np.errstate(under="ignore"):
            return np.exp(-0.5 * residual**2) / (np.sqrt(2.0 * np.pi) * sigma[None, :])

    def sample(self, size, rng):
        return rng.multivariate_normal(np.asarray(self.mean), np.asarray(self.covariance), size=size)

    def describe(self):
        return {"model": "Gaussian", "mean_km_s": list(self.mean),
                "covariance_km2_s2": [list(row) for row in self.covariance]}


@dataclass(frozen=True, eq=False)
class ParticleHalo:
    """Simulation particles in the Galactic rest frame, smoothed with a Gaussian kernel.

    ``velocities`` has shape (N, 3) in km/s with optional nonnegative weights.
    The kernel ``bandwidth`` (km/s) regularizes the transform; compare against
    analytic models smoothed by the same width (see :func:`radon.gaussian_radon`).
    """

    velocities: np.ndarray
    weights: np.ndarray | None = None
    bandwidth: float = 25.0
    label: str = field(default="particles")

    def radon(self, vmin, directions, lab_velocity=(0.0, 0.0, 0.0)):
        vmin, directions, lab_velocity = _lab_offsets(vmin, directions, lab_velocity)
        return particle_radon(np.asarray(self.velocities) - lab_velocity, vmin, directions,
                              bandwidth=self.bandwidth, weights=self.weights)

    def describe(self):
        return {"model": "particles", "label": self.label, "count": int(len(self.velocities)),
                "kernel_bandwidth_km_s": float(self.bandwidth)}


@dataclass(frozen=True)
class HaloMixture:
    """Positive mixture of velocity distributions, sum_i w_i f_i with sum w_i = 1."""

    components: tuple

    def __post_init__(self):
        if not self.components:
            raise ValueError("a mixture needs at least one component")
        weights = finite_array([w for w, _ in self.components], "mixture weights")
        if np.any(weights < 0) or weights.sum() <= 0:
            raise ValueError("mixture weights must be nonnegative with positive sum")
        normalized = tuple((float(w) / float(weights.sum()), halo)
                           for w, halo in self.components)
        object.__setattr__(self, "components", normalized)

    def radon(self, vmin, directions, lab_velocity=(0.0, 0.0, 0.0)):
        return sum(weight * halo.radon(vmin, directions, lab_velocity)
                   for weight, halo in self.components)

    @property
    def has_closed_form_eta(self):
        return all(_has_closed_form_eta(halo) for _, halo in self.components)

    def mean_inverse_speed(self, vmin, lab_velocity=(0.0, 0.0, 0.0)):
        if not self.has_closed_form_eta:
            raise ValueError("a mixture component has no closed-form eta; pass a sky quadrature "
                             "to dm_radon.halo.mean_inverse_speed")
        return sum(weight * halo.mean_inverse_speed(vmin, lab_velocity)
                   for weight, halo in self.components)

    def describe(self):
        return {"model": "mixture",
                "components": [dict(weight=w, **h.describe()) for w, h in self.components]}


def _has_closed_form_eta(halo):
    if isinstance(halo, HaloMixture):
        return halo.has_closed_form_eta
    return hasattr(halo, "mean_inverse_speed")


def mean_inverse_speed(halo, vmin, lab_velocity, directions=None, solid_angles=None):
    """Halo integral eta(v_min) in s/km for any model.

    Without a sky quadrature, uses the model's closed form (truncated Maxwellians
    and mixtures of them). With ``directions`` and ``solid_angles`` it instead uses
    the angular identity integral f_hat(v_min, q) dOmega = 2 pi eta(v_min)
    (Gondolo 2002, Eq. A12), which works for every model.
    """
    if directions is None and solid_angles is None:
        if not _has_closed_form_eta(halo):
            raise ValueError("this halo has no closed-form eta; pass directions and solid_angles")
        return halo.mean_inverse_speed(vmin, lab_velocity)
    if directions is None or solid_angles is None:
        raise ValueError("directions and solid_angles are required for numerical eta")
    directions = unit_directions(directions)
    weights = finite_array(solid_angles, "solid_angles").reshape(-1)
    if weights.size != directions.shape[0] or np.any(weights < 0):
        raise ValueError("solid_angles must be nonnegative, one per direction")
    return halo.radon(vmin, directions, lab_velocity) @ weights / (2.0 * np.pi)
