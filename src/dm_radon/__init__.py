"""dm-radon: directional dark-matter signals from velocity-space Radon transforms.

Velocities are in km/s, masses in GeV/c^2, recoil energies in keV, and rates in
events per tonne-year (per keV, per steradian where applicable).
"""

from .halo import GaussianHalo, HaloMixture, MaxwellianHalo, ParticleHalo, mean_inverse_speed
from .kinematics import maximum_recoil_energy, minimum_speed, reduced_mass
from .lab import LNGS, Location, earth_orbital_velocity, lab_velocity, solar_velocity
from .nuclear import HE_CF4, HE_SF6, NUCLEI, Nucleus, Target
from .radon import gaussian_radon, histogram_radon, maxwellian_radon, particle_radon
from .rates import (
    DarkMatter,
    directional_rate,
    energy_integrated_rate,
    recoil_spectrum,
    sky_probabilities,
)
from .sky import Readout, directions_from_lb, sky_grid
from .statistics import (asimov_events, calibrated_significance, events_to_reject_isotropy,
                         isotropy_threshold, kl_from_isotropy)

__version__ = "0.3.0"

__all__ = [
    "DarkMatter", "GaussianHalo", "HE_CF4", "HE_SF6", "HaloMixture", "LNGS", "Location",
    "MaxwellianHalo", "NUCLEI", "Nucleus", "ParticleHalo", "Readout", "Target",
    "asimov_events", "calibrated_significance", "directional_rate", "directions_from_lb",
    "earth_orbital_velocity", "energy_integrated_rate", "events_to_reject_isotropy",
    "gaussian_radon", "histogram_radon", "isotropy_threshold", "kl_from_isotropy",
    "lab_velocity", "maximum_recoil_energy",
    "maxwellian_radon", "mean_inverse_speed", "minimum_speed", "particle_radon",
    "recoil_spectrum", "reduced_mass", "sky_grid", "sky_probabilities", "solar_velocity",
]
