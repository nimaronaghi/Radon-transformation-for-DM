# Validation

The physics in the package is checked against references independent of the code that
computes it: analytic limits, exact identities, conservation laws, exact or simulated null
distributions and external references. The test suite (`python -m pytest`) also covers input
validation, reproducibility and figure layout. CI runs it on Linux, Windows and macOS for
Python 3.11–3.14, and once more against a clean install of the built wheel.

![Physics validation](../figures/physics_validation.png)

**Figure 5.** (a) Analytic Radon transform of the truncated SHM in the laboratory frame (lines)
against a Gaussian-kernel estimate from $`10^6`$ sampled velocities with
$`h = 5\ \mathrm{km\,s^{-1}}`$ (circles), along $`-\hat{\mathbf V}_{\mathrm{lab}}`$ and perpendicular
to it. The RMS difference, 0.29% of the peak, includes the smoothing bias of the kernel,
since the analytic curve is not smoothed. (b) Recoil spectrum of each nucleus in He:CF$`_4`$
from the closed-form halo integral (lines) and from integrating the directional rate over the
sky (circles); maximum relative difference $`9\times10^{-8}`$. (c) Annual change of the
Galactic-frame laboratory velocity at LNGS in 2026 (Earth's rotation included, sampled every
second day at noon), by component and in magnitude; the dotted line marks the maximum of
$`|\mathbf V_{\mathrm{lab}}|`$, on 1 June at 21:35 UTC. The orbital velocity agrees with
Astropy's default ephemeris (ERFA) to better than $`0.02\ \mathrm{km\,s^{-1}}`$. (d) Median
nominal significance of the isotropy test from Monte Carlo pseudo-experiments (circles)
against the Asimov approximation (lines). Bars span the 16th–84th percentiles of the
pseudo-experiments, i.e. the spread between experiments, not the uncertainty of the median.

## Checks and their outcomes

| Quantity | Independent reference | Agreement | Test |
| --- | --- | --- | --- |
| Elastic kinematics | v_min quoted by Reynoso-Cordova et al. (2026) for He and F at 5 and 100 GeV | ±0.4 km/s (quoted to 1 km/s) | `test_kinematics.py` |
| Earth's orbital velocity | Astropy's default ephemeris (ERFA `epv00`), every 5 days of 2026 | < 0.02 km/s (max 0.017) | `test_lab.py` |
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
| Significance calibration | exact single-event p-value (1/288, 2.70σ); Chernoff ½χ²₀ + ½χ²₁ null | 0.03σ; 0.3–1% in tail probability | `test_statistics.py` |
| Threshold estimator | exact binomial median curve of a two-cell sky, which is not monotonic in N | ±1.5 events | `test_statistics.py` |
| Exact identities | head–tail reflection, annual mirror, mass–velocity scaling, blind window, solar hemisphere | 10⁻⁹ to 10⁻¹² | `test_identities.py` |
| Study internals | unbound fraction of a translated halo vs sampling; blind-spot search with and without a sign change | 4σ; exact | `test_studies.py` |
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

*Particle estimates (16,000 velocities: 85% Gaussian halo with σ = 150 km/s, 15% cold stream
with σ = 30 km/s, laboratory frame; kernel h = 25 km/s) at $`E_R = 5`$, 20 and 40 keV for a
100 GeV particle on a 26.16 GeV nucleus (left), and their residuals from the analytic
transform smoothed by the same kernel, in per cent of the analytic peak (right). The residual
pattern follows the 3° sky grid. The companion figure `validation.png` shows the projection
along the stream direction and the convergence of the histogram estimator towards the
particle estimator, over 48 directions and plane offsets of 0, 150 and 300 km/s.*

Kernel smoothing is regularization, not detector resolution: it adds h² to every projected
variance and tails beyond any escape-speed cutoff. Compare particle estimates with models
smoothed by the same h, and vary h, sample size and grid resolution separately before
interpreting a simulation result.

## Reproducing the published figures

```bash
python -m pip install -e ".[dev,validation]"
python -m pytest
dm-radon reproduce --output figures        # about 15 minutes on a laptop
```

`figures/results.json` records the numbers quoted in the documentation together with the
benchmark parameters, package and library versions, source-file hashes and, when run from a
git checkout, the commit. Monte Carlo thresholds use fixed seeds and are reproducible
bit-for-bit on a given platform; across platforms they can differ by about one event.
