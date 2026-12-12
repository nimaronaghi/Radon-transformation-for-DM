# Validation

Every physical quantity in the package is checked against something independent of the code
that computes it: an analytic limit, an exact identity, a conservation law or an external
reference. The test suite (`python -m pytest`, 247 tests) runs in CI on Linux, Windows
and macOS for Python 3.11–3.14.

![Physics validation](../figures/physics_validation.png)

**Figure 5.** (a) Analytic Radon transform of the truncated SHM in the laboratory frame (lines)
against a Gaussian-kernel estimate from $`10^6`$ sampled velocities with
$`h = 5\ \mathrm{km\,s^{-1}}`$ (circles), along $`-\hat{\mathbf V}_{\mathrm{lab}}`$ and perpendicular
to it; the RMS difference is 0.29% of the peak. (b) Recoil spectrum of each nucleus in
He:CF$`_4`$ from the closed-form halo integral (lines) and from integrating the directional rate
over the sky (circles); maximum relative difference $`9\times10^{-8}`$. (c) Annual change of the
Galactic-frame laboratory velocity at LNGS in 2026, by component and in magnitude; the dotted
line marks the speed maximum on 2 June. The model agrees with the JPL ephemeris to better than
$`0.02\ \mathrm{km\,s^{-1}}`$. (d) Median significance of the isotropy test from Monte Carlo
pseudo-experiments (circles, 16th–84th percentile bars) against the Asimov approximation
(lines).

## Checks and their outcomes

| Quantity | Independent reference | Agreement | Test |
| --- | --- | --- | --- |
| Elastic kinematics | v_min quoted by Reynoso-Cordova et al. (2026) for He and F at 5 and 100 GeV | ±0.4 km/s (quoted to 1 km/s) | `test_kinematics.py` |
| Earth's orbital velocity | JPL ephemeris via astropy, 2026 | < 0.02 km/s | `test_lab.py` |
| Earth's rotation velocity | astropy `EarthLocation` GCRS velocity | < 0.003 km/s | `test_lab.py` |
| ICRS → Galactic rotation | Galactic pole and centre; astropy frames | 3 × 10⁻⁶; 10⁻⁷ | `test_lab.py` |
| Orbit shape | perihelion/aphelion speeds 30.29/29.29 km/s, ecliptic plane, closed orbit | 0.02 km/s; 10⁻⁷ | `test_lab.py` |
| Helm form factor | small-q expansion; first zero of j₁ | 10⁻⁶; 0.01 keV | `test_nuclear.py` |
| Gas mixture | mass fractions from molar ratios | exact | `test_nuclear.py` |
| Maxwellian Radon transform | normalization over offsets; untruncated Gaussian limit | 10⁻⁶; 10⁻¹² | `test_halo.py` |
| Halo integral η | closed form vs sky integral of the transform (Gondolo 2002, Eq. A12) | 2 × 10⁻⁶ | `test_halo.py` |
| SHM sampler | analytic ⟨v²⟩ of the truncated Maxwellian | 0.8% (2 × 10⁵ samples) | `test_halo.py` |
| Rate normalization | prefactor 0.048 events/(t yr keV sr) of Eq. 16 in the same paper | 1% | `test_rates.py` |
| Directional rate | sky integral equals the non-directional spectrum, 5–1000 GeV | 2 × 10⁻⁶ | `test_rates.py` |
| Readout response | probability conservation; isotropy preserved; vMF mean cosine | 10⁻¹³; 2 × 10⁻³ | `test_sky.py` |
| Isotropy test | dense grid search over μ; Monte Carlo vs Asimov | 10⁻⁶; 10% (typically 2%) | `test_statistics.py` |
| Exact identities | head–tail reflection, annual mirror, mass–velocity scaling, blind window, solar hemisphere | 10⁻⁹ to 10⁻¹² | `test_identities.py` |
| Figures | no overlapping or clipped text; fixed export dimensions | — | `test_figure_layout.py`, `test_studies.py` |

## Numerical estimators for simulation particles

`particle_radon` and `histogram_radon` estimate Radon transforms from simulation velocities.
`dm-radon demo` validates them on a seeded synthetic halo plus a cold stream, against the
analytic transform smoothed by the same kernel. With 16,000 particles and h = 25 km/s the
RMS sky residual is 0.51–0.86% of the analytic peak at 5, 20 and 40 keV; histogram
refinement from 8 to 64 bins per axis reduces the discrepancy from the particle estimator
from 7.4% to 0.15%. The outputs, including a provenance report with source and output hashes,
are in [`examples/estimator-validation/`](../examples/estimator-validation/).

![Estimator validation maps](../examples/estimator-validation/sky_maps.png)

*Particle estimates of a synthetic halo plus a cold stream at $`E_R = 5`$, 20 and 40 keV (left) and
their residuals from the analytic transform smoothed by the same kernel, in per cent of the
analytic peak (right). The companion figure `validation.png` shows the projection along the
stream direction and the histogram refinement, computed with the same particles and kernel
over 48 directions and three plane offsets.*

Kernel smoothing is regularization, not detector resolution: it adds h² to every projected
variance and tails beyond any escape-speed cutoff. Compare particle estimates with models
smoothed by the same h, and vary h, sample size and grid resolution separately before
interpreting a simulation result.

## Reproducing the published figures

```bash
python -m pip install -e ".[dev,validation]"
python -m pytest
dm-radon reproduce --output figures        # about 10 minutes on a laptop
```

`figures/results.json` records every number quoted in the documentation together with the
benchmark parameters, package version and library versions. Monte Carlo event counts use
fixed seeds and are reproducible bit-for-bit on a given platform; across platforms they can
differ by one or two events.
