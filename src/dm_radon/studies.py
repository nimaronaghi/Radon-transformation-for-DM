"""Reproducible studies behind the committed figures.

The benchmark follows the CYGNO-like setup of Reynoso-Cordova, Bozorgnia &
Piro (2026, arXiv:2606.12535): a 100 GeV particle, He:CF4 (60:40) at LNGS,
recoil energies 0.25--10 keV and 2 June 2026. Their Auriga Milky Way--LMC
analogue shows a local dark-matter azimuthal velocity distribution peaking near
u_phi ~ +75 km/s (counter-rotating). Here that feature is isolated in a
controlled model: the Standard Halo Model (SHM) translated by a bulk flow whose
mean azimuthal velocity is set to the simulated peak. The model is axisymmetric
about the effective wind and uses no simulation data.
"""

from dataclasses import dataclass, field, replace
from math import ceil

import numpy as np

from .halo import MaxwellianHalo, spherical_to_galactic
from .lab import LNGS, Location, lab_velocity
from .nuclear import HE_CF4, Target
from .rates import DarkMatter, directional_rate, energy_grid, energy_integrated_rate, sky_probabilities
from .sky import Readout, antipodal_index, lb_from_directions, sky_grid
from .statistics import asimov_events, calibrated_significance, isotropy_threshold, kl_divergence


@dataclass(frozen=True)
class Benchmark:
    """Physical and numerical settings shared by every study."""

    dm_mass_gev: float = 100.0
    cross_section_cm2: float = 1e-48
    local_density_gev_cm3: float = 0.3
    target: Target = HE_CF4
    energy_range_kev: tuple = (0.25, 10.0)
    date: str = "2026-06-02T12:00"
    location: Location = LNGS
    v0_km_s: float = 220.0
    escape_speed_km_s: float = 544.0
    flow_u_phi_km_s: float = 75.0
    nlon: int = 96
    nlat: int = 48
    n_energy: int = 160
    n_realizations: int = 4000
    seed: int = 2026
    grid: dict = field(default=None, compare=False, repr=False)

    def __post_init__(self):
        if self.grid is None:
            object.__setattr__(self, "grid", sky_grid(self.nlon, self.nlat))

    def dark_matter(self, mass_gev=None):
        return DarkMatter(self.dm_mass_gev if mass_gev is None else mass_gev,
                          self.cross_section_cm2, self.local_density_gev_cm3)

    def lab_velocity(self, date=None):
        return lab_velocity(self.date if date is None else date, circular_speed=self.v0_km_s,
                            location=self.location)

    def shm(self):
        return MaxwellianHalo.standard(self.v0_km_s, self.escape_speed_km_s)

    def flow_halo(self, u_phi_km_s=None):
        """SHM moving with mean azimuthal velocity u_phi (positive = counter-rotating)."""
        u_phi = self.flow_u_phi_km_s if u_phi_km_s is None else u_phi_km_s
        return MaxwellianHalo.standard(self.v0_km_s, self.escape_speed_km_s,
                                       tuple(spherical_to_galactic(0.0, 0.0, u_phi)))

    def sky_probabilities(self, halo, mass_gev=None, velocity=None, readout=None,
                          energy_range_kev=None):
        rate = energy_integrated_rate(
            self.energy_range_kev if energy_range_kev is None else energy_range_kev,
            self.grid["directions"], halo=halo, target=self.target,
            dark_matter=self.dark_matter(mass_gev),
            lab_velocity=self.lab_velocity() if velocity is None else velocity,
            n_energy=self.n_energy)
        probabilities = sky_probabilities(rate, self.grid["solid_angle_sr"])
        return probabilities if readout is None else readout.apply(probabilities, self.grid)

    def describe(self):
        return {
            "dm_mass_gev": self.dm_mass_gev, "cross_section_cm2": self.cross_section_cm2,
            "local_density_gev_cm3": self.local_density_gev_cm3,
            "target": self.target.describe(), "energy_range_kev": list(self.energy_range_kev),
            "date_utc": self.date, "location": vars(self.location),
            "lab_velocity_km_s": self.lab_velocity().round(4).tolist(),
            "shm": self.shm().describe(), "flow_halo": self.flow_halo().describe(),
            "sky_grid": {"nlon": self.nlon, "nlat": self.nlat,
                         "cell_solid_angle_sr": 4 * np.pi / (self.nlon * self.nlat)},
            "n_energy": self.n_energy, "n_realizations": self.n_realizations, "seed": self.seed,
        }


SIGNED = Readout(1.0)
AXIAL = Readout(0.5)

# Log-spaced masses plus a dense window that resolves the axial blind spot near 20 GeV.
MASS_SCAN_GEV = tuple(float(m) for m in np.unique(np.concatenate(
    [np.geomspace(5.0, 1000.0, 41), np.geomspace(14.0, 32.0, 37)])))
FLOW_SCAN_KM_S = tuple(float(u) for u in np.arange(-150.0, 200.1, 12.5))
HEAD_TAIL_SCAN = tuple(float(e) for e in np.round(np.linspace(0.5, 1.0, 21), 4))
ANNUAL_ENERGY_EDGES_KEV = tuple(float(e) for e in np.geomspace(0.25, 10.0, 9))
ENERGY_WINDOWS_KEV = ((0.25, 5.0), (0.25, 10.0), (0.25, 20.0))
ENERGY_BIN_COUNTS = (1, 2, 4, 8, 16)


def _threshold(benchmark, probabilities, significance, n_realizations=None):
    """Monte Carlo threshold: integer requirement, fitted crossing and its uncertainty."""
    result = isotropy_threshold(probabilities, significance,
                                n_realizations or benchmark.n_realizations, benchmark.seed)
    if not np.isfinite(result["crossing"]):
        return {"events": None, "crossing": None, "uncertainty": None}
    return {"events": int(result["events"]), "crossing": round(result["crossing"], 3),
            "uncertainty": round(result["uncertainty"], 3)}


def _crossing(benchmark, probabilities, n_realizations=2000):
    """Fitted Monte Carlo N_3sigma for scan points (None when out of reach)."""
    return _threshold(benchmark, probabilities, 3.0, n_realizations)["crossing"]


def _fraction_above_escape(halo, escape_speed):
    """Fraction of a translated, truncated Maxwellian faster than ``escape_speed``.

    Speeds are measured in the Galactic frame, where the flow moves with
    ``halo.bulk_velocity``; integrates over the truncation sphere analytically
    in angle and by Gauss--Legendre quadrature in speed.
    """
    shift = float(np.linalg.norm(halo.bulk_velocity))
    if shift == 0.0 or not np.isfinite(halo.escape_speed):
        return 0.0
    nodes, weights = np.polynomial.legendre.leggauss(512)
    w = 0.5 * halo.escape_speed * (nodes + 1.0)
    density = 0.5 * halo.escape_speed * weights * w**2 * np.exp(-w**2 / (2 * halo.dispersion**2))
    cosine = np.clip((escape_speed**2 - w**2 - shift**2) / (2.0 * w * shift), -1.0, 1.0)
    return float(density @ (0.5 * (1.0 - cosine)) / density.sum())


def study_maps(benchmark, energies_kev=(1.0, 5.0), nlon=144, nlat=72):
    """Directional rate maps for the SHM and the counter-rotating flow."""
    fine = replace(benchmark, nlon=nlon, nlat=nlat, grid=None)
    velocity = fine.lab_velocity()
    halos = {"shm": fine.shm(), "flow": fine.flow_halo()}
    result = {"grid": fine.grid, "energies_kev": list(energies_kev), "lab_velocity_km_s": velocity}
    for name, halo in halos.items():
        rates = directional_rate(energies_kev, fine.grid["directions"], halo=halo,
                                 target=fine.target, dark_matter=fine.dark_matter(),
                                 lab_velocity=velocity)
        integrated = energy_integrated_rate(fine.energy_range_kev, fine.grid["directions"],
                                            halo=halo, target=fine.target,
                                            dark_matter=fine.dark_matter(),
                                            lab_velocity=velocity, n_energy=fine.n_energy)
        result[name] = {"rates": rates, "integrated": integrated}
    cells = fine.grid["solid_angle_sr"].reshape(-1)
    wind = -velocity / np.linalg.norm(velocity)
    toward_motion = fine.grid["directions"] @ -wind > 0
    ratios = dict(zip((f"{e:g}_kev" for e in energies_kev),
                      result["flow"]["rates"] / result["shm"]["rates"], strict=True))
    ratios["integrated"] = result["flow"]["integrated"] / result["shm"]["integrated"]
    summary = {"flow_over_shm_range": {key: [float(r.min()), float(r.max())]
                                       for key, r in ratios.items()}}
    for name, halo in halos.items():
        integrated = result[name]["integrated"]
        p = integrated * cells / np.sum(integrated * cells)
        dipole = p @ fine.grid["directions"]
        relative = velocity - np.asarray(halo.bulk_velocity)
        l, b = lb_from_directions(dipole / np.linalg.norm(dipole))
        summary[name] = {
            "effective_wind_speed_km_s": float(np.linalg.norm(relative)),
            "max_over_min": float(integrated.max() / integrated.min()),
            "mean_recoil_direction_length": float(np.linalg.norm(dipole)),
            "mean_recoil_direction_lb_deg": [float(np.rad2deg(l[0])), float(np.rad2deg(b[0]))],
            "angle_to_minus_vlab_deg": float(np.rad2deg(np.arccos(
                np.clip(dipole @ wind / np.linalg.norm(dipole), -1, 1)))),
            "rate_tonne_year": float(np.sum(integrated * cells)),
            "fraction_toward_lab_motion": float(np.sum(p[toward_motion])),
        }
    result["summary"] = summary
    return result


def study_isotropy(benchmark, flow_scan=FLOW_SCAN_KM_S,
                   masses=MASS_SCAN_GEV, mc_flows=(-75.0, 0.0, 75.0, 150.0),
                   mc_masses=(10.0, 30.0, 100.0, 300.0, 1000.0), energy_bins=4,
                   energy_windows=ENERGY_WINDOWS_KEV, calibration_null=1_000_000):
    """Events needed to reject isotropy: headline numbers, bulk-flow and mass scans.

    Monte Carlo thresholds are fitted median crossings (see
    :func:`dm_radon.statistics.isotropy_threshold`); scan points use 2,000
    pseudo-experiments, headline numbers ``benchmark.n_realizations``. The
    nominal 3 sigma headline values are also calibrated on simulated isotropic
    experiments. Exposures follow from the integrated rates at the benchmark
    cross section.
    """
    readouts = {"signed": SIGNED, "axial": AXIAL}
    halos = {"shm": benchmark.shm(), "flow": benchmark.flow_halo()}
    grid, cells = benchmark.grid, benchmark.grid["solid_angle_sr"].reshape(-1)
    velocity = benchmark.lab_velocity()
    headline, rates = {}, {}
    for name, halo in halos.items():
        rate = energy_integrated_rate(benchmark.energy_range_kev, grid["directions"], halo=halo,
                                      target=benchmark.target, dark_matter=benchmark.dark_matter(),
                                      lab_velocity=velocity, n_energy=benchmark.n_energy)
        rates[name] = float(rate @ cells)
        base = sky_probabilities(rate, grid["solid_angle_sr"])
        for readout_name, readout in readouts.items():
            p = readout.apply(base, grid)
            three, five = _threshold(benchmark, p, 3.0), _threshold(benchmark, p, 5.0)
            nominal, calibrated, p_value = calibrated_significance(
                p, three["events"], benchmark.n_realizations,
                n_null=calibration_null if three["events"] < 100 else calibration_null // 5,
                seed=benchmark.seed)
            headline[f"{name}_{readout_name}"] = {
                "mc_3sigma": three, "mc_5sigma": five,
                "asimov_3sigma": asimov_events(p, 3.0), "asimov_5sigma": asimov_events(p, 5.0),
                "exposure_tonne_year_3sigma": three["crossing"] / rates[name],
                "null_calibration_3sigma": {"events": three["events"], "nominal_z": nominal,
                                            "calibrated_z": calibrated, "null_p_value": p_value}}
    for readout_name in readouts:
        gain = (headline[f"shm_{readout_name}"]["mc_3sigma"]["crossing"]
                / headline[f"flow_{readout_name}"]["mc_3sigma"]["crossing"])
        headline[f"gain_{readout_name}_3sigma"] = {
            "events": gain, "exposure": gain * rates["flow"] / rates["shm"]}

    windows = {}
    for window in energy_windows:
        bases = {name: benchmark.sky_probabilities(halo, energy_range_kev=window)
                 for name, halo in halos.items()}
        entry = {}
        for readout_name, readout in readouts.items():
            counts = {name: asimov_events(readout.apply(p, grid), 3.0) for name, p in bases.items()}
            entry[readout_name] = {"asimov_3sigma": counts, "gain": counts["shm"] / counts["flow"]}
        windows[f"{window[0]:g}-{window[1]:g}"] = entry

    flows = np.asarray(flow_scan, dtype=float)
    effective_speed = [float(np.linalg.norm(velocity - spherical_to_galactic(0, 0, u)))
                       for u in flows]
    flow_curves = {name: [] for name in readouts}
    flow_mc = {name: [] for name in readouts}
    escape = {}
    for u_phi in flows:
        halo = benchmark.flow_halo(u_phi)
        escape[f"{u_phi:g}"] = _fraction_above_escape(halo, benchmark.escape_speed_km_s)
        base = benchmark.sky_probabilities(halo)
        for readout_name, readout in readouts.items():
            p = readout.apply(base, grid)
            flow_curves[readout_name].append(asimov_events(p, 3.0))
            if u_phi in mc_flows:
                flow_mc[readout_name].append([float(u_phi), _crossing(benchmark, p)])
    mass_values = np.asarray(masses, dtype=float)
    binned = f"axial_{energy_bins}_energy_bins"
    keys = [f"{h}_{r}" for h in halos for r in (*readouts, binned)]
    mass_curves = {key: [] for key in keys}
    mass_mc = {f"{h}_{r}": [] for h in halos for r in readouts}
    for mass in np.unique(np.concatenate([mass_values, mc_masses])):
        on_curve = bool(np.any(np.isclose(mass, mass_values)))
        for name, halo in halos.items():
            base = benchmark.sky_probabilities(halo, mass_gev=mass)
            for readout_name, readout in readouts.items():
                p = readout.apply(base, grid)
                key = f"{name}_{readout_name}"
                if on_curve:
                    mass_curves[key].append([float(mass), asimov_events(p, 3.0)])
                if np.any(np.isclose(mass, mc_masses)):
                    mass_mc[key].append([float(mass), _crossing(benchmark, p)])
            if on_curve:
                mass_curves[f"{name}_{binned}"].append(
                    [float(mass), _energy_binned_asimov(benchmark, halo, mass, energy_bins)])
    blind_spot = {name: _blind_spot(benchmark, halo) for name, halo in halos.items()}
    return {
        "headline": headline,
        "rates_tonne_year": rates,
        "energy_windows": windows,
        "axial_blind_spot": blind_spot,
        "flow_scan": {"u_phi_km_s": flows.tolist(), "effective_wind_speed_km_s": effective_speed,
                      "lab_velocity_km_s": velocity.tolist(),
                      "fraction_above_galactic_escape": escape,
                      "asimov_3sigma": flow_curves, "mc_3sigma": flow_mc},
        "mass_scan": {"asimov_3sigma": mass_curves, "mc_3sigma": mass_mc,
                      "energy_bins": energy_bins},
    }


def _wind_cosines(benchmark, halo):
    relative = benchmark.lab_velocity() - np.asarray(halo.bulk_velocity)
    return benchmark.grid["directions"] @ (relative / np.linalg.norm(relative))


def _axial_quadrupole(benchmark, halo, mass_gev):
    """<P2(q . w)> of the recoil distribution about the wind axis, and the axial Asimov count."""
    p = benchmark.sky_probabilities(halo, mass_gev=mass_gev)
    cosine = _wind_cosines(benchmark, halo)
    return float(p @ (1.5 * cosine**2 - 0.5)), asimov_events(AXIAL.apply(p, benchmark.grid), 3.0)


def _energy_binned_asimov(benchmark, halo, mass_gev, n_bins, readout=AXIAL, significance=3.0):
    """Asimov count when recoil energies are kept in ``n_bins`` logarithmic bins.

    The null hypothesis is isotropic in direction with the signal's own energy
    spectrum, so only directional information contributes; ``n_bins = 1``
    reproduces the energy-integrated map.
    """
    edges = np.geomspace(*benchmark.energy_range_kev, n_bins + 1)
    grid, cells = benchmark.grid, benchmark.grid["solid_angle_sr"].reshape(-1)
    joint = []
    for low, high in zip(edges[:-1], edges[1:], strict=True):
        energies = energy_grid((low, high), max(8, benchmark.n_energy // n_bins))
        rate = directional_rate(energies, grid["directions"], halo=halo, target=benchmark.target,
                                dark_matter=benchmark.dark_matter(mass_gev),
                                lab_velocity=benchmark.lab_velocity())
        weights = np.trapezoid(rate, energies, axis=0) * cells
        joint.append(readout.apply(weights / weights.sum(), grid) * weights.sum())
    joint = np.array(joint) / np.sum(joint)
    null = np.repeat(joint.sum(axis=1, keepdims=True) / joint.shape[1], joint.shape[1], axis=1)
    return asimov_events(joint.ravel(), significance, reference=null.ravel())


def _blind_spot(benchmark, halo, search_gev=(5.0, 100.0), n_coarse=16):
    """Where the energy-integrated axial quadrupole vanishes, and the event-count peak.

    <P2> is tabulated on a coarse log-mass grid; every sign change is refined by
    bisection. Around the first zero the axial Asimov count is maximized by
    golden-section search, and the peak is reported only if it is interior.
    At the peak the count is recomputed with recoil energies kept in bins, and
    <P2> is tabulated against recoil energy. Absent features are ``None``.
    """
    masses = np.geomspace(*search_gev, n_coarse)
    quadrupole = [_axial_quadrupole(benchmark, halo, m)[0] for m in masses]
    zeros = []
    for i in range(n_coarse - 1):
        if quadrupole[i] * quadrupole[i + 1] < 0:
            low, high = np.log(masses[i]), np.log(masses[i + 1])
            for _ in range(24):
                middle = 0.5 * (low + high)
                same = _axial_quadrupole(benchmark, halo, np.exp(middle))[0] * quadrupole[i] > 0
                low, high = (middle, high) if same else (low, middle)
            zeros.append(float(np.exp(0.5 * (low + high))))
    result = {"p2_zeros_gev": zeros, "p2_zero_mass_gev": zeros[0] if zeros else None,
              "peak_mass_gev": None, "peak_axial_asimov_3sigma": None,
              "axial_asimov_3sigma_at_100_gev": _axial_quadrupole(benchmark, halo, 100.0)[1]}
    if not zeros:
        return result

    def count(log_mass):
        return _axial_quadrupole(benchmark, halo, np.exp(log_mass))[1]

    golden = (np.sqrt(5.0) - 1.0) / 2.0
    a, b = np.log(zeros[0] / 1.3), np.log(zeros[0] * 1.3)
    edge_counts = (count(a), count(b))
    c, d = b - golden * (b - a), a + golden * (b - a)
    count_c, count_d = count(c), count(d)
    for _ in range(30):
        if count_c > count_d:
            b, d, count_d = d, c, count_c
            c = b - golden * (b - a)
            count_c = count(c)
        else:
            a, c, count_c = c, d, count_d
            d = a + golden * (b - a)
            count_d = count(d)
    peak = float(np.exp(0.5 * (a + b)))
    peak_count = count(np.log(peak))
    if peak_count <= 1.001 * max(edge_counts):
        return result
    energies = np.geomspace(*benchmark.energy_range_kev, 25)
    rates = directional_rate(energies, benchmark.grid["directions"], halo=halo,
                             target=benchmark.target, dark_matter=benchmark.dark_matter(peak),
                             lab_velocity=benchmark.lab_velocity())
    per_energy = sky_probabilities(rates, benchmark.grid["solid_angle_sr"])
    legendre = 1.5 * _wind_cosines(benchmark, halo) ** 2 - 0.5
    result.update({
        "peak_mass_gev": peak, "peak_axial_asimov_3sigma": peak_count,
        "energy_bins_axial_asimov_3sigma": {
            str(n): _energy_binned_asimov(benchmark, halo, peak, n) for n in ENERGY_BIN_COUNTS},
        "p2_vs_energy_at_peak": {"energies_kev": energies.tolist(),
                                 "p2": (per_energy @ legendre).tolist()}})
    return result


def study_readout(benchmark, efficiencies=HEAD_TAIL_SCAN,
                  resolutions_deg=(0.0, 15.0, 30.0, 45.0),
                  mc_points=((1.0, 0.0), (0.75, 0.0), (0.5, 0.0), (1.0, 30.0), (0.75, 30.0), (0.5, 30.0))):
    """Events to reject isotropy versus head--tail efficiency and angular resolution."""
    halos = {"shm": benchmark.shm(), "flow": benchmark.flow_halo()}
    bases = {name: benchmark.sky_probabilities(halo) for name, halo in halos.items()}
    asimov = {name: {} for name in halos}
    mc = {name: [] for name in halos}
    for resolution in resolutions_deg:
        smeared = {name: Readout(1.0, resolution).apply(p, benchmark.grid) for name, p in bases.items()}
        for name, p in smeared.items():
            curve = []
            for efficiency in efficiencies:
                q = Readout(efficiency).apply(p, benchmark.grid)
                curve.append(asimov_events(q, 3.0))
                if (float(efficiency), float(resolution)) in mc_points:
                    mc[name].append([float(efficiency), float(resolution),
                                     _crossing(benchmark, q)])
            asimov[name][f"{resolution:g}"] = curve
    return {"head_tail_efficiency": list(map(float, efficiencies)),
            "angular_resolution_deg": list(map(float, resolutions_deg)),
            "asimov_3sigma": asimov, "mc_3sigma": mc}


def _year(benchmark, n_times):
    start = np.datetime64(benchmark.date[:4] + "-01-01T00:00")
    step = np.timedelta64(int(round(365.25 * 86400 / n_times)), "s")
    return np.array([start + i * step + step // 2 for i in range(n_times)])


def mirror_halo(halo, center):
    """Reflect a Maxwellian halo through ``center``: f*(u) = f(2 center - u)."""
    center = np.asarray(center, dtype=float)
    return replace(halo, bulk_velocity=tuple(2.0 * center - np.asarray(halo.bulk_velocity)))


def study_annual(benchmark, n_times=52, energy_edges_kev=ANNUAL_ENERGY_EDGES_KEV):
    """Annual variation of the isotropy test and the head--tail mirror ambiguity.

    Without head--tail recognition, recoil axes cannot distinguish a halo from
    its reflection through the observer's mean velocity: for a circular orbit
    and full-year exposure the axial data are identical. Earth's orbital
    motion breaks the tie only through the time dependence of the signal.
    """
    times = _year(benchmark, n_times)
    velocities = np.array([benchmark.lab_velocity(t) for t in times])
    mean_velocity = velocities.mean(axis=0)
    halos = {"shm": benchmark.shm(), "flow": benchmark.flow_halo()}
    grid, cells = benchmark.grid, benchmark.grid["solid_angle_sr"].reshape(-1)
    antipode = antipodal_index(benchmark.nlon, benchmark.nlat)
    seasonal = {}
    mirror = {}
    for name, halo in halos.items():
        maps = np.array([energy_integrated_rate(
            benchmark.energy_range_kev, grid["directions"], halo=halo, target=benchmark.target,
            dark_matter=benchmark.dark_matter(), lab_velocity=v, n_energy=benchmark.n_energy)
            for v in velocities]) * cells
        per_time = maps / maps.sum(axis=1, keepdims=True)
        year = maps.sum(axis=0) / maps.sum()
        seasonal[name] = {
            "signed_asimov_3sigma": [asimov_events(p, 3.0) for p in per_time],
            "axial_asimov_3sigma": [asimov_events(AXIAL.apply(p, grid), 3.0) for p in per_time],
            "year_signed_asimov_3sigma": asimov_events(year, 3.0),
            "year_axial_asimov_3sigma": asimov_events(AXIAL.apply(year, grid), 3.0),
            "relative_rate": (maps.sum(axis=1) / maps.sum(axis=1).mean()).tolist(),
        }
        reflected = mirror_halo(halo, mean_velocity)
        mirror[name] = _mirror_information(benchmark, halo, reflected, velocities, antipode,
                                           energy_edges_kev)
        mirror[name]["mirror_bulk_speed_km_s"] = float(np.linalg.norm(reflected.bulk_velocity))
        mirror[name]["mirror_fraction_above_galactic_escape"] = _fraction_above_escape(
            reflected, benchmark.escape_speed_km_s)
    return {"times_utc": [str(t) for t in times], "lab_velocity_km_s": velocities.tolist(),
            "mean_lab_velocity_km_s": mean_velocity.tolist(),
            "energy_edges_kev": list(map(float, energy_edges_kev)),
            "seasonal": seasonal, "mirror": mirror}


def _binned_rates(benchmark, halo, velocities, edges):
    """Rates per (time, energy bin, cell): shape (n_time, n_bins, n_cell)."""
    grid = benchmark.grid
    cells = grid["solid_angle_sr"].reshape(-1)
    out = []
    for velocity in velocities:
        per_bin = []
        for low, high in zip(edges[:-1], edges[1:], strict=True):
            energies = energy_grid((low, high), max(8, benchmark.n_energy // (len(edges) - 1)))
            rate = directional_rate(energies, grid["directions"], halo=halo, target=benchmark.target,
                                    dark_matter=benchmark.dark_matter(), lab_velocity=velocity)
            per_bin.append(np.trapezoid(rate, energies, axis=0) * cells)
        out.append(per_bin)
    return np.array(out)


def _mirror_information(benchmark, halo, mirrored, velocities, antipode, edges):
    true_rates = _binned_rates(benchmark, halo, velocities, np.asarray(edges))
    mirror_rates = _binned_rates(benchmark, mirrored, velocities, np.asarray(edges))

    def fold(rates):
        return 0.5 * (rates + rates[..., antipode])

    def info(p, q):
        p, q = np.ravel(p), np.ravel(q)
        divergence = kl_divergence(p / p.sum(), q / q.sum())
        # Below 1e-14 nats per event the maps agree to double-precision round-off.
        exact = divergence < 1e-14
        return {"kl_per_event": divergence, "identical_to_precision": bool(exact),
                "events_3sigma": None if exact else int(ceil(9.0 / (2.0 * divergence)))}

    # Single-day comparisons use the benchmark date itself. On one day the exact
    # degeneracy is the reflection through that day's lab velocity.
    day = benchmark.lab_velocity()[None, :]
    one_true = _binned_rates(benchmark, halo, day, np.asarray(edges))[0].sum(axis=0)
    one_mirror = _binned_rates(benchmark, mirrored, day, np.asarray(edges))[0].sum(axis=0)
    instant = _binned_rates(benchmark, mirror_halo(halo, day[0]), day,
                            np.asarray(edges))[0].sum(axis=0)
    return {
        "signed_one_day": info(one_true, one_mirror),
        "axial_one_day_instantaneous_mirror": info(fold(one_true), fold(instant)),
        "axial_year_time_integrated": info(fold(true_rates.sum(axis=(0, 1))),
                                           fold(mirror_rates.sum(axis=(0, 1)))),
        "axial_year_time_resolved": info(fold(true_rates.sum(axis=1)), fold(mirror_rates.sum(axis=1))),
        "axial_year_time_energy_resolved": info(fold(true_rates), fold(mirror_rates)),
        "energy_only_year_time_resolved": info(true_rates.sum(axis=2), mirror_rates.sum(axis=2)),
        "signed_year_time_resolved": info(true_rates.sum(axis=1), mirror_rates.sum(axis=1)),
    }


def study_validation(benchmark, n_particles=1_000_000, bandwidth=5.0,
                     event_counts=(4, 6, 9, 13, 18, 26, 37, 52, 74)):
    """Independent checks shown in the validation figure."""
    from .radon import particle_radon
    from .rates import recoil_spectrum
    from .statistics import isotropy_test_statistics, kl_from_isotropy

    rng = np.random.default_rng(benchmark.seed)
    velocity = benchmark.lab_velocity()
    shm = benchmark.shm()
    wind = -velocity / np.linalg.norm(velocity)
    across = np.cross(wind, [0.0, 0.0, 1.0])
    across /= np.linalg.norm(across)
    vmin = np.linspace(0.0, 700.0, 141)
    sample = shm.sample(n_particles, rng) - velocity
    particles = particle_radon(sample, vmin, np.array([wind, across]), bandwidth=bandwidth)
    analytic = shm.radon(vmin, np.array([wind, across]), velocity)
    radon = {"vmin": vmin.tolist(), "n_particles": int(n_particles), "bandwidth": bandwidth,
             "rms_relative": float(np.sqrt(np.mean((particles - analytic) ** 2)) / analytic.max())}
    for index, key in enumerate(("along", "across")):
        radon[f"analytic_{key}"] = analytic[:, index].tolist()
        radon[f"particles_{key}"] = particles[:, index].tolist()

    cosines, weights = np.polynomial.legendre.leggauss(96)
    azimuth = np.arange(192) * 2.0 * np.pi / 192
    z, phi = np.meshgrid(cosines, azimuth, indexing="ij")
    radius = np.sqrt(1.0 - z**2)
    sphere = np.column_stack(((radius * np.cos(phi)).ravel(), (radius * np.sin(phi)).ravel(), z.ravel()))
    solid = np.repeat(weights, azimuth.size) * 2.0 * np.pi / azimuth.size
    energies = np.geomspace(*benchmark.energy_range_kev, 41)
    spectrum = {"energies_kev": energies.tolist(), "closed_form": {}, "sphere_integral": {}}
    worst = 0.0
    for nucleus, fraction in benchmark.target.components:
        single = Target(nucleus.symbol, ((nucleus, 1.0),))
        closed = recoil_spectrum(energies, halo=shm, target=single,
                                 dark_matter=benchmark.dark_matter(), lab_velocity=velocity) * fraction
        numeric = directional_rate(energies, sphere, halo=shm, target=single,
                                   dark_matter=benchmark.dark_matter(), lab_velocity=velocity) @ solid
        numeric *= fraction
        worst = max(worst, float(np.max(np.abs(numeric / closed - 1.0))))
        spectrum["closed_form"][nucleus.symbol] = closed.tolist()
        spectrum["sphere_integral"][nucleus.symbol] = numeric.tolist()
    spectrum["max_relative_difference"] = worst

    days = np.arange(0, 365, 2)
    start = np.datetime64(benchmark.date[:4] + "-01-01T12:00")
    times = np.array([start + np.timedelta64(int(d), "D") for d in days])
    velocities = np.array([benchmark.lab_velocity(t) for t in times])
    speeds = np.linalg.norm(velocities, axis=1)
    peak_time, peak_speed = _fastest_moment(benchmark, times[np.argmax(speeds)])
    deviation = None
    try:
        from astropy.coordinates import get_body_barycentric_posvel  # noqa: F401
        deviation = _ephemeris_deviation(
            np.array([start + np.timedelta64(int(d), "D") for d in range(365)]))
    except ImportError:
        pass
    lab = {"day_of_year": days.tolist(), "velocity_km_s": velocities.tolist(),
           "max_speed_utc": str(peak_time), "max_speed_km_s": peak_speed,
           "max_speed_day": float((peak_time - start.astype("datetime64[Y]"))
                                  / np.timedelta64(1, "D")),
           "astropy_erfa_max_deviation_km_s": deviation}

    stats = {}
    for name, halo in (("shm", shm), ("flow", benchmark.flow_halo())):
        p = benchmark.sky_probabilities(halo)
        divergence = kl_from_isotropy(p)
        entry = {"events": list(event_counts), "asimov": [], "median": [], "p16": [], "p84": []}
        for n in event_counts:
            ts = isotropy_test_statistics(p, n, benchmark.n_realizations,
                                          np.random.default_rng([benchmark.seed, n]))
            z = np.sqrt(np.maximum(ts, 0.0))
            entry["asimov"].append(float(np.sqrt(2.0 * n * divergence)))
            entry["median"].append(float(np.median(z)))
            entry["p16"].append(float(np.percentile(z, 16)))
            entry["p84"].append(float(np.percentile(z, 84)))
        stats[name] = entry
    return {"radon": radon, "spectrum": spectrum, "lab": lab, "statistics": stats}


def _fastest_moment(benchmark, around):
    """Time (to the minute) and value of the largest |V_lab| within two days of ``around``.

    Includes Earth's rotation at the benchmark site, whose daily ripple makes
    |V_lab| multimodal; a 5-minute scan is refined on a 10-second grid.
    """
    def speeds(times):
        return np.array([np.linalg.norm(benchmark.lab_velocity(t)) for t in times])

    coarse = around - np.timedelta64(2, "D") + np.arange(4 * 288) * np.timedelta64(5, "m")
    best = coarse[np.argmax(speeds(coarse))]
    fine = best - np.timedelta64(5, "m") + np.arange(61) * np.timedelta64(10, "s")
    values = speeds(fine)
    return fine[np.argmax(values)], float(values.max())


def _ephemeris_deviation(times):
    """Largest |v_orbit - v_Astropy| (km/s) over ``times``.

    The reference is Astropy's default ``builtin`` solar-system ephemeris (the
    ERFA ``epv00`` series), not a JPL DE kernel.
    """
    import astropy.units as u
    from astropy.coordinates import (CartesianRepresentation, Galactic, ICRS,
                                     get_body_barycentric_posvel)
    from astropy.time import Time
    from .lab import earth_orbital_velocity

    columns = []
    for axis in np.eye(3):
        frame = ICRS(CartesianRepresentation(*axis * u.one))
        columns.append(frame.transform_to(Galactic()).cartesian.xyz.value)
    rotation = np.array(columns).T
    moments = Time([str(time) for time in times], scale="utc")
    _, earth = get_body_barycentric_posvel("earth", moments)
    _, sun = get_body_barycentric_posvel("sun", moments)
    reference = (rotation @ (earth - sun).xyz.to(u.km / u.s).value).T
    ours = np.array([earth_orbital_velocity(time) for time in times])
    return float(np.max(np.linalg.norm(ours - reference, axis=1)))
