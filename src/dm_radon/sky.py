"""Sky directions, equal-area grids and directional-readout response.

Directions are unit vectors along Galactic Cartesian axes: +x toward
(l, b) = (0, 0), +y toward (90 deg, 0) and +z toward the north Galactic pole.
A direction describes nuclear-recoil momentum, not the arrival direction of
the dark-matter particle.
"""

from dataclasses import dataclass

import numpy as np

from ._validation import finite_array, positive_integer, unit_directions


def directions_from_lb(longitude_rad, latitude_rad):
    """Convert broadcast longitude/latitude in radians to (..., 3) unit vectors.

    Longitude is periodic; latitude must lie in [-pi/2, pi/2].
    """
    longitude = finite_array(longitude_rad, "longitude_rad")
    latitude = finite_array(latitude_rad, "latitude_rad")
    if longitude.size == 0 or latitude.size == 0:
        raise ValueError("longitude and latitude inputs must not be empty")
    if np.any(np.abs(latitude) > np.pi / 2.0):
        raise ValueError("latitude_rad must lie in [-pi/2, pi/2]")
    longitude, latitude = np.broadcast_arrays(longitude, latitude)
    cos_latitude = np.cos(latitude)
    return np.stack((cos_latitude * np.cos(longitude),
                     cos_latitude * np.sin(longitude), np.sin(latitude)), axis=-1)


def lb_from_directions(directions):
    """Return Galactic (longitude, latitude) in radians, longitude in [0, 2 pi)."""
    directions = unit_directions(directions)
    longitude = np.mod(np.arctan2(directions[:, 1], directions[:, 0]), 2.0 * np.pi)
    latitude = np.arcsin(np.clip(directions[:, 2], -1.0, 1.0))
    return longitude, latitude


def sky_grid(nlon=144, nlat=72):
    """Equal-solid-angle rectangular cells; longitude decreases along columns.

    Cells are uniform in longitude and sin(latitude), so each has solid angle
    4 pi / (nlon nlat). Values are evaluated at each cell's longitude and
    sin(latitude) midpoint. Plotting x = -l puts longitude increasing to the
    left. With an even ``nlon`` every cell's antipode is also a cell.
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


def antipodal_index(nlon, nlat):
    """Flat index of each cell's antipode on a :func:`sky_grid` of even ``nlon``."""
    nlon = positive_integer(nlon, "nlon")
    nlat = positive_integer(nlat, "nlat")
    if nlon % 2:
        raise ValueError("antipodes are grid cells only for even nlon")
    rows, cols = np.meshgrid(np.arange(nlat), np.arange(nlon), indexing="ij")
    return ((nlat - 1 - rows) * nlon + (cols + nlon // 2) % nlon).reshape(-1)


@dataclass(frozen=True)
class Readout:
    """Directional response of a recoil detector, applied to sky probabilities.

    ``head_tail_efficiency`` is the probability of reconstructing the correct
    recoil sense: 1 for full head--tail recognition and 0.5 for an axial
    (sense-blind) detector. ``angular_resolution_deg`` is the small-angle RMS
    width per axis of a von Mises--Fisher kernel, kappa = 1/sigma^2. Both are
    energy-independent approximations; isotropy is preserved exactly.
    """

    head_tail_efficiency: float = 1.0
    angular_resolution_deg: float = 0.0

    def __post_init__(self):
        if not 0.5 <= float(self.head_tail_efficiency) <= 1.0:
            raise ValueError("head_tail_efficiency must lie in [0.5, 1]")
        if not 0.0 <= float(self.angular_resolution_deg) < 180.0:
            raise ValueError("angular_resolution_deg must lie in [0, 180)")

    @property
    def label(self):
        sense = ("signed" if self.head_tail_efficiency == 1.0 else
                 "axial" if self.head_tail_efficiency == 0.5 else
                 f"{100 * self.head_tail_efficiency:g}% head-tail")
        blur = "" if self.angular_resolution_deg == 0 else f", {self.angular_resolution_deg:g} deg"
        return sense + blur

    def apply(self, probabilities, grid):
        """Return observed cell probabilities for true cell probabilities.

        ``probabilities`` has shape (..., ncell) on ``grid`` cells and sums to
        one along the last axis; the output has the same shape and sum.
        """
        nlat, nlon = grid["longitude_rad"].shape
        values = finite_array(probabilities, "probabilities")
        if values.shape[-1] != nlat * nlon:
            raise ValueError("probabilities must have one value per grid cell")
        if self.angular_resolution_deg > 0:
            values = smear(values, grid["directions"], self.angular_resolution_deg)
        if self.head_tail_efficiency < 1.0:
            mirror = values[..., antipodal_index(nlon, nlat)]
            values = self.head_tail_efficiency * values + (1 - self.head_tail_efficiency) * mirror
        return values


def smear(probabilities, directions, resolution_deg, chunk=1024, tolerance=1e-13,
          max_iterations=500):
    """Convolve equal-area cell probabilities with a von Mises--Fisher kernel.

    The symmetric kernel K_ij = exp(kappa (q_i . q_j - 1)) is balanced to a
    doubly stochastic matrix D K D (symmetric Sinkhorn scaling), so the total
    probability is conserved and an isotropic map stays exactly isotropic on
    any equal-area grid. The kernel is evaluated in blocks to bound memory.
    """
    directions = unit_directions(directions)
    values = np.asarray(probabilities, dtype=float)
    kappa = 1.0 / np.deg2rad(resolution_deg) ** 2

    def kernel_times(x):
        out = np.empty_like(x)
        for start in range(0, len(directions), chunk):
            block = np.exp(kappa * (directions[start:start + chunk] @ directions.T - 1.0))
            out[start:start + chunk] = block @ x
        return out

    scale = 1.0 / np.sqrt(kernel_times(np.ones(len(directions))))
    for _ in range(max_iterations):
        updated = np.sqrt(scale / kernel_times(scale))
        converged = np.max(np.abs(updated / scale - 1.0)) < tolerance
        scale = updated
        if converged:
            break
    flat = values.reshape(-1, values.shape[-1]).T
    smeared = scale[:, None] * kernel_times(scale[:, None] * flat)
    return smeared.T.reshape(values.shape)
