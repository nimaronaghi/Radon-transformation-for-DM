# Checking the calculations

A useful check on a recoil map is to ignore the directions. Integrating the rate
over the sky should give the same energy spectrum as a separate calculation using
the mean inverse speed. For helium, carbon and fluorine at 41 energies from 0.25
to 10 keV, the largest relative difference in the [saved study](../figures/results.json)
was **9.1 × 10⁻⁸**. This comparison tests the integration and normalization for
the Standard Halo Model (SHM) benchmark.

![Particle estimates and analytic velocity projections, two calculations of the energy spectrum, motion of the laboratory and the spread of simulated significances.](../figures/physics_validation.png)

**Figure 5.** The four panels come from [`study_validation`](../src/dm_radon/studies.py).

- **(a) Velocity projections.** A Gaussian kernel of width 5 km/s estimates the
  transform from one million sampled velocities, along and across the wind.
  The root mean square (RMS) difference is 0.29% of the analytic peak. The
  analytic curve is unsmoothed, so this includes kernel bias and sampling noise.
- **(b) Recoil spectra.** The circles show the sky integrals described above.
  The lines show the closed-form reference for each nucleus.
- **(c) Laboratory motion.** The plot samples Gran Sasso every second day at
  noon UTC. A finer search including Earth's rotation places the maximum speed
  near 21:35 UTC on 1 June 2026. A separate daily check of Earth's orbital
  velocity against Astropy's default ephemeris (ERFA `epv00`) gives a maximum
  difference of 0.0168 km/s.
- **(d) Isotropy test.** Circles show median nominal significance and lines show
  the Asimov approximation. Bars span the 16th to 84th percentiles across
  simulated experiments. They show how much individual experiments vary.

## Checking the isotropy test

The [threshold estimator](../src/dm_radon/statistics.py) fits the median
significance near the desired event count. Why fit a curve? On a sky with just
two cells of probabilities 0.8 and 0.2, the exact median significance exceeds
3σ at 23 events, then drops below it at 24. The [statistics tests](../tests/test_statistics.py)
compute those medians from the binomial distribution and compare the fitted
threshold with the Monte Carlo estimate.

The [main comparison](results.md#2-events-to-reject-isotropy) uses a nominal
significance of 3σ. To check this convention, the study simulates uniform skies
with the same event count and applies the same signal template. The fraction of
uniform skies that reach the median signal statistic gives a one-sided p-value.

| Model and readout | Signal events | Uniform trials | p-value | Calibrated significance |
| --- | ---: | ---: | ---: | ---: |
| SHM, signed | 26 | 1,000,000 | 0.001765 | 2.92σ |
| Flow, signed | 18 | 1,000,000 | 0.001706 | 2.93σ |
| SHM, axial | 368 | 200,000 | 0.00155 | 2.96σ |
| Flow, axial | 116 | 200,000 | 0.00110 | 3.06σ |

The saved values are in `isotropy.headline` under `null_calibration_3sigma`.
The study does not calibrate the 5σ counts or the separate mirror-halo comparison.

## Other checks in the test suite

These are selected checks and tolerances from the [tests](../tests/).
The measured differences in Figure 5 apply to one run.

| Test | Comparison |
| --- | --- |
| [Kinematics](../tests/test_kinematics.py) | Minimum speeds for He and F at 5 and 100 GeV against [published values](https://arxiv.org/abs/2606.12535) with a tolerance of 0.6 km/s. |
| [Laboratory motion](../tests/test_lab.py) | Orbital extrema, coordinate rotation and annual modulation. With Astropy, the tolerances are 0.02 km/s for orbital velocity sampled every five days and 0.003 km/s for site rotation. |
| [Nuclear response](../tests/test_nuclear.py) | Low-momentum expansion and first zero of the Helm form factor, plus conversion of molar ratios to mass fractions. |
| [Halo models](../tests/test_halo.py) | Normalization, the Gaussian limit, sampled mean squared speed and the sky integral against the closed form for the mean inverse speed. |
| [Rates](../tests/test_rates.py) | The normalization in Eq. 16 of [Reynoso-Cordova et al.](https://arxiv.org/abs/2606.12535) to 1%, and directional versus integrated spectra at four masses from 5 to 1,000 GeV. |
| [Readout](../tests/test_sky.py) | Total probability, preservation of a uniform sky, cancellation of a dipole for axial readout and mean cosine after angular smoothing. |
| [Statistics](../tests/test_statistics.py) | Likelihood maximization against a dense grid search, exact single-event p-value and large-sample null distribution. |
| [Physical identities](../tests/test_identities.py) | Reflected halos, annual averaging, mass–velocity scaling, slow particles below threshold and the solar hemisphere split. See the [research notes](research-notes.md). |
| [Study outputs](../tests/test_studies.py) and [figure layout](../tests/test_figure_layout.py) | Fraction above escape speed, energy binning, searches for a vanishing quadrupole, text overlap, clipping and export dimensions. |

## Numerical estimators for simulation particles

Run `dm-radon demo --output results/demo` to test the particle and histogram
estimators on a seeded mixture of a broad Gaussian halo (85%) and a cold stream
(15%). The demo smooths the analytic reference with the same 25 km/s Gaussian
kernel as the particles. This makes it possible to assess sampling error separately
from smoothing bias.

![Particle estimates at 5, 20 and 40 keV alongside residuals relative to the peak of the smoothed analytic reference.](../examples/estimator-validation/sky_maps.png)

The [saved report](../examples/estimator-validation/report.json) uses 16,000
particles, a 100 GeV dark matter particle and a 26.16 GeV nucleus. The RMS
residuals are 0.86%, 0.51% and 0.74% of the analytic peak at 5, 20 and 40 keV.
On a separate grid of 48 directions with offsets of 0, 150 and 300 km/s,
the RMS difference between the histogram and particle estimates falls from
7.4% to 0.15% of the particle estimate's peak as the histogram goes from 8 to
64 bins per axis.
See the [projection and convergence plot](../examples/estimator-validation/validation.png)
and [tabulated errors](../examples/estimator-validation/validation.csv).

Smoothing adds the squared kernel width to each projected variance and introduces
tails beyond any escape-speed cutoff. When using [your own velocities](data-format.md),
vary the width, sample size and grid resolution separately before interpreting
small features.

## Reproducing the checks

Run these commands from the repository root in a Python 3.11+ virtual environment.

```bash
python -m pip install -e ".[dev,validation]"
python -m pytest
dm-radon reproduce --output results/full
```

The `validation` extra installs Astropy. Without it, pytest skips the ephemeris
comparison and `validation.astropy_erfa_max_deviation_km_s` is `null`.
[Continuous integration](../.github/workflows/tests.yml) runs the tests, a small
demo and the quick study on Linux, Windows and macOS for Python 3.11–3.14.
A separate Linux job checks an installed wheel.

To compare `results/full/results.json` with the [reference run](../figures/results.json),
check that `quick` is `false` and that `benchmark` and `provenance.source_sha256_16`
match. A documentation change can alter the commit ID without changing the package
sources. Compare `validation` and `isotropy.headline` for the results above.
The seed is fixed, but numerical results can vary by platform. Check
`provenance.runtime` for the Python and library versions.
