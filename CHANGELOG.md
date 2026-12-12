# Changelog

All notable changes to this project are documented here. The project follows
[Semantic Versioning](https://semver.org/); before 1.0 the API may change between minor
versions.

## [0.2.0] – 2026-12-12

From velocity projections to directional-detection physics.

### Added
- **Laboratory frame** (`dm_radon.lab`): Earth's orbital velocity with Keplerian
  eccentricity, Earth's rotation and the Sun's motion in Galactic coordinates. Agrees with
  the JPL ephemeris (via astropy) to better than 0.02 km/s.
- **Halo models** (`dm_radon.halo`): truncated Maxwellian (Standard Halo Model) with an
  optional bulk flow, anisotropic Gaussians, simulation particles and mixtures, all with a
  common laboratory-frame Radon-transform interface; closed-form halo integral η(v_min).
- **Targets and rates** (`dm_radon.nuclear`, `dm_radon.rates`): Helm form factors, gas
  mixtures from molar compositions (He:CF₄, He:SF₆), and absolute spin-independent
  directional and non-directional rates in events per tonne-year.
- **Directional readout** (`dm_radon.sky.Readout`): head–tail efficiency and von
  Mises–Fisher angular resolution, balanced so isotropy is preserved exactly.
- **Isotropy statistics** (`dm_radon.statistics`): the Monte Carlo likelihood-ratio test of
  Reynoso-Cordova, Bozorgnia & Piro (2026) with exact maximization over the signal
  fraction, plus the Asimov approximation for fast scans.
- **Studies and figures** (`dm_radon.studies`, `dm-radon reproduce`): a counter-rotating
  dark-matter flow versus the SHM, isotropy event counts versus bulk flow, particle mass,
  head–tail efficiency, angular resolution and season, and the head–tail mirror ambiguity.
- Axial blind-spot search (`studies._blind_spot`): the zero of the folded quadrupole
  ⟨P₂⟩ and the peak of the axial event count, located by bisection and golden-section search.
- Tests for exact identities of directional data (`tests/test_identities.py`), external
  references (published v_min values, rate normalization, JPL ephemeris) and figure
  layout; `ruff` linting; CI on Linux, Windows and macOS for Python 3.11–3.14.
- Journal-style figures: Computer Modern typography via mathtext (no TeX installation
  needed), LaTeX labels, panel letters, colour-blind-safe Okabe–Ito colours, and automated
  checks that no text overlaps.
- Documentation: the key equations in the README, physics conventions, results, research
  notes and validation; `CITATION.cff`; executed tutorial notebook.

### Fixed (from an independent review before release)
- `events_to_reject_isotropy` can return a single event.
- The closed-form halo integral no longer loses precision for an observer nearly at rest
  with respect to the halo.
- Halo mixtures without a closed-form η fall back to sky quadrature instead of failing.

### Changed
- `dm_radon.core` split into `radon` (transforms), `kinematics` and `sky`. Import
  `minimum_speed` from `dm_radon.kinematics` and `directions_from_lb` / `sky_grid` from
  `dm_radon.sky`, or from the package top level.
- Estimator demo outputs moved from `examples/showcase/` to
  `examples/estimator-validation/`.

### Removed
- `requirements.txt` (dependencies are declared in `pyproject.toml`).

## [0.1.0] – 2026-10-07

- Tested particle, histogram and analytic-Gaussian Radon-transform estimators with
  explicit units and frames; equal-area sky maps; reproducible synthetic demo with
  provenance hashes; NPZ input contract for simulation velocities; CI on Linux and Windows.
- Audit and replacement of the original notebook (incorrect histogram binning,
  normalization and recoil kinematics).

## 2024 – original notebook

- Exploratory Colab notebook computing Radon transforms of simulation velocities.
