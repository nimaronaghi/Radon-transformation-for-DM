# dm-radon

**Directional dark-matter detection, from the velocity distribution to the discovery threshold.**

[![Scientific validation](https://github.com/nimaronaghi/Radon-transformation-for-DM/actions/workflows/tests.yml/badge.svg)](https://github.com/nimaronaghi/Radon-transformation-for-DM/actions/workflows/tests.yml)
![Python 3.11–3.14](https://img.shields.io/badge/python-3.11%E2%80%933.14-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

`dm-radon` is a tested Python package for directional direct-detection phenomenology. It turns
a local dark-matter velocity distribution (an analytic halo model or simulation particles)
into nuclear-recoil sky maps for real detector targets, sites and dates. It then asks what a
directional experiment can establish: how many events it needs to reject isotropy, what
head–tail recognition and angular resolution are worth, and what Earth's motion adds. The
core is the velocity-space Radon transform (Gondolo 2002), validated against analytic results,
exact identities and the JPL ephemeris.

![Directional recoil maps](figures/lmc_flow_maps.png)

*Recoil sky of a 100 GeV dark-matter particle in a CYGNO-like He:CF₄ detector at Gran Sasso on
2 June 2026: the Standard Halo Model (left), the same halo with the counter-rotating flow
induced by the Large Magellanic Cloud (centre), and their ratio (right). Rows: 1 keV, 5 keV and
0.25–10 keV.*

## Highlights: the Large Magellanic Cloud's imprint on directional signals

Reynoso-Cordova, Bozorgnia & Piro (2026) found in an Auriga Milky Way–LMC simulation that the
LMC makes local dark matter counter-rotate, with an azimuthal velocity distribution peaking at
u_φ ≈ +75 km/s. Isolating that flow in a 100 GeV, He:CF₄, 0.25–10 keV benchmark:

- **The flow lowers the cost of discovery.** Rejecting isotropy at 3σ takes 18 instead of 26
  events with full head–tail recognition, and 115 instead of 371 without it. The LMC helps most
  where detectors are weakest.
- **The effective wind speed sets the cost.** Between wind speeds of 100 and 450 km/s the
  requirement falls tenfold for signed recoils and 600-fold for sense-blind (axial) recoils.
- **Axial detectors have a mass blind spot.** Near m_χ ≈ 23 GeV the recoil ring sits where the
  quadrupole anisotropy vanishes, and about 15,000 events are needed instead of a few hundred.
- **A year of data costs 11–35% more events** than the most favourable date (2 June), which is
  what single-epoch forecasts assume.
- **Earth's motion cannot replace head–tail recognition.** Telling which way the wind blows takes
  7 signed events, about 1,400–1,900 axial events with event times, and is impossible for axial
  data without them: a halo and its mirror image give the same axis distribution over a year.

**[Results](docs/results.md)** · **[Research notes](docs/research-notes.md)** ·
**[Physics and conventions](docs/physics.md)** · **[Validation](docs/validation.md)** ·
**[Tutorial](examples/tutorial.ipynb)**

<p align="center"><img src="figures/readout_requirements.png" width="820" alt="Readout requirements"></p>

## The physics in five equations

**1. Directional event rate.** For spin-independent scattering on a target with nuclear mass
fractions $`C_i`$ (Gondolo 2002), every directional signal is the velocity Radon transform
$`\hat f`$ weighted by nuclear physics:

```math
\frac{\mathrm{d}^2R}{\mathrm{d}E_R\,\mathrm{d}\Omega_{\hat{\mathbf q}}}
=\frac{\rho_\chi\,\sigma_p}{4\pi\,m_\chi\,\mu_{\chi p}^2}\sum_i C_i\,A_i^2\,F_i^2(E_R)\;
\hat f\big(v_{\min,i}(E_R),\,\hat{\mathbf q}\big).
```

**2. The Radon transform** integrates the local velocity distribution over the plane of
velocities that can produce a recoil along $`\hat{\mathbf q}`$. Moving to the laboratory only
shifts the plane:

```math
\hat f(w,\hat{\mathbf q})=\int\mathrm{d}^3v\;\delta\big(\mathbf v\cdot\hat{\mathbf q}-w\big)\,f(\mathbf v),
\qquad
\hat f_{\mathrm{lab}}(w,\hat{\mathbf q})=\hat f_{\mathrm{gal}}\big(w+\hat{\mathbf q}\cdot\mathbf V_{\mathrm{lab}},\,\hat{\mathbf q}\big).
```

**3. Elastic kinematics** fixes the plane offset, the minimum speed for a recoil energy
$`E_R`$ on a nucleus of mass $`m_N`$:

```math
v_{\min}=c\,\sqrt{\frac{m_N\,E_R}{2\,\mu_{\chi N}^2}},\qquad \mu_{\chi N}=\frac{m_\chi m_N}{m_\chi+m_N}.
```

**4. The Standard Halo Model** (a Maxwellian of one-dimensional dispersion
$`\sigma=v_0/\sqrt2`$, truncated at $`v_{\mathrm{esc}}`$, optionally moving with a bulk flow
$`\mathbf u_{\mathrm b}`$) has an analytic transform. Integrated over the sky it returns the
familiar halo integral $`\eta`$:

```math
\hat f(v_{\min},\hat{\mathbf q})=\frac{e^{-u^2/2\sigma^2}-e^{-v_{\mathrm{esc}}^2/2\sigma^2}}{N_{\mathrm{esc}}\sqrt{2\pi}\,\sigma},
\quad u=v_{\min}+\hat{\mathbf q}\cdot(\mathbf V_{\mathrm{lab}}-\mathbf u_{\mathrm b}),
\qquad
\oint\mathrm{d}\Omega\;\hat f(v_{\min},\hat{\mathbf q})=2\pi\,\eta(v_{\min}).
```

**5. Rejecting isotropy.** Recoil directions $`\hat{\mathbf q}_k`$ are tested against the
isotropic distribution with a mixture likelihood ratio (Reynoso-Cordova, Bozorgnia & Piro
2026). A detector with head–tail efficiency $`\epsilon_{\mathrm{HT}}`$ records
$`p_{\mathrm{obs}}(\hat{\mathbf q})=\epsilon_{\mathrm{HT}}\,p(\hat{\mathbf q})+(1-\epsilon_{\mathrm{HT}})\,p(-\hat{\mathbf q})`$:

```math
\mathrm{TS}=2\max_{0\le\mu\le1}\sum_{k=1}^{N}\ln\Big[1-\mu+\mu\,\frac{p_{\mathrm{obs}}(\hat{\mathbf q}_k)}{p_{\mathrm{iso}}}\Big],
\qquad
Z=\sqrt{\mathrm{median}\,\mathrm{TS}},
\qquad
N_{3\sigma}\simeq\frac{9}{2\,D_{\mathrm{KL}}\big(p_{\mathrm{obs}}\,\|\,p_{\mathrm{iso}}\big)}.
```

Conventions, units and derivations: [docs/physics.md](docs/physics.md).

## What is inside

| Module | Capability |
| --- | --- |
| `radon` | Velocity Radon transforms: analytic truncated Maxwellian and Gaussian, kernel estimator for particles, histogram estimator |
| `halo` | Standard Halo Model with bulk flows, anisotropic Gaussians, simulation particles, mixtures; closed-form halo integral η(v_min) |
| `lab` | Laboratory velocity in Galactic coordinates: solar motion, Earth's orbit (within 0.02 km/s of the JPL ephemeris), Earth's rotation |
| `nuclear`, `rates` | Helm form factors, gas mixtures from molar ratios, absolute directional and non-directional spin-independent rates |
| `sky` | Equal-area sky grids; head–tail efficiency and angular resolution, balanced to preserve isotropy exactly |
| `statistics` | Monte Carlo likelihood-ratio isotropy test with exact maximization; Asimov approximation for scans |
| `studies`, `figures` | The reproducible case study behind every committed figure (`dm-radon reproduce`) |

## Quick start

```bash
git clone https://github.com/nimaronaghi/Radon-transformation-for-DM.git
cd Radon-transformation-for-DM
python -m pip install -e ".[dev]"
python -m pytest
```

```python
import dm_radon as dr

v_lab = dr.lab_velocity("2026-06-02T12:00", location=dr.LNGS)
shm = dr.MaxwellianHalo.standard(v0=220, escape_speed=544)
flow = dr.MaxwellianHalo.standard(v0=220, escape_speed=544, bulk_velocity=(0, -75, 0))
grid = dr.sky_grid(96, 48)

for name, halo in (("SHM", shm), ("flow", flow)):
    rate = dr.energy_integrated_rate((0.25, 10), grid["directions"], halo=halo,
                                     target=dr.HE_CF4, dark_matter=dr.DarkMatter(100.0),
                                     lab_velocity=v_lab)
    p = dr.sky_probabilities(rate, grid["solid_angle_sr"])
    signed = dr.events_to_reject_isotropy(p, significance=3)
    axial = dr.events_to_reject_isotropy(dr.Readout(0.5).apply(p, grid), significance=3)
    print(name, signed, axial)    # SHM 26 375 / flow 18 114
```

From the command line:

```bash
dm-radon reproduce --output figures        # every committed figure and results.json (~10 min)
dm-radon analyze data/velocities.npz --lab-velocity 11.1 232.24 7.25 --output results/run
dm-radon demo --output results/demo        # validate the particle estimators
```

`analyze` reads simulation velocities through an explicit [input contract](docs/data-format.md)
that requires units, axes and frame. The [tutorial](examples/tutorial.ipynb) walks through the API.

## Validation

247 tests check physics rather than previous output. They cover analytic limits, exact
identities of directional data, published reference values (minimum speeds and the rate
normalization of Reynoso-Cordova et al. 2026), the JPL ephemeris through astropy, and figure
layout. CI runs them on Linux, Windows and macOS for Python 3.11–3.14. Monte Carlo event counts
agree with their Asimov approximations to within 8%, typically 1–3%. Details:
[docs/validation.md](docs/validation.md).

## Repository layout

```
src/dm_radon/      package: radon, halo, lab, nuclear, rates, sky, statistics, studies, figures, CLI
tests/             physics, identity, statistics, pipeline and figure-layout tests
figures/           committed study figures (PDF, PNG) and results.json
docs/              results, research notes, physics conventions, validation, data format
examples/          executed tutorial notebook; estimator-validation outputs with provenance
```

## Scope

This is phenomenology software. Event counts are median signal-only expectations for stated
benchmarks, not detector sensitivity forecasts: energy resolution, efficiencies, thresholds and
backgrounds are not modelled. The counter-rotating flow is a controlled model of one feature of
a simulated Milky Way–LMC halo, not a prediction for the Milky Way. Restricted simulation data
are not distributed; the [input contract](docs/data-format.md) supports analysing them locally.

## Citation and background

If you use this software, please cite it via [CITATION.cff](CITATION.cff), together with
Gondolo (2002) for the Radon-transform formalism and Reynoso-Cordova, Bozorgnia & Piro (2026)
for the Milky Way–LMC directional benchmark.

The project began as part of research at the University of Alberta on how the Large Magellanic
Cloud affects dark-matter direct detection
([Smith-Orlik, Ronaghi, Bozorgnia et al. 2023](https://arxiv.org/abs/2302.04281)).
Developed and maintained by Nima Ronaghi. Released under the [MIT License](LICENSE).
