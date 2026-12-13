# dm-radon

**Directional dark-matter detection, from the velocity distribution to the isotropy test.**

[![Scientific validation](https://github.com/nimaronaghi/Radon-transformation-for-DM/actions/workflows/tests.yml/badge.svg)](https://github.com/nimaronaghi/Radon-transformation-for-DM/actions/workflows/tests.yml)
![Python 3.11–3.14](https://img.shields.io/badge/python-3.11%E2%80%933.14-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

`dm-radon` is a tested Python package for directional direct-detection phenomenology. It turns
a local dark-matter velocity distribution (an analytic halo model or simulation particles)
into nuclear-recoil sky maps for real detector targets, sites and dates. It then asks what a
directional experiment can establish: how many signal events it needs to reject isotropy,
what head–tail recognition and angular resolution are worth, and what Earth's motion adds.
The core is the velocity-space Radon transform (Gondolo 2002), validated against analytic
results, exact identities and an independent solar-system ephemeris. The case study below is
signal-only and uses analytic velocity distributions; the package also reads simulation
particles through an explicit [input contract](docs/data-format.md).

![Directional recoil maps](figures/lmc_flow_maps.png)

*Recoil sky of a 100 GeV dark-matter particle in a CYGNO-like He:CF₄ detector at Gran Sasso on
2 June 2026: the Standard Halo Model (left), the same halo translated by a 75 km/s
counter-rotating bulk flow, a controlled model of the flow found in a simulated Milky Way–LMC
halo (centre), and their ratio (right). Rows: 1 keV, 5 keV and 0.25–10 keV.*

## Highlights: a controlled study of an LMC-like counter-rotating flow

Reynoso-Cordova, Bozorgnia & Piro (2026) found in an Auriga Milky Way–LMC analogue that local
dark matter counter-rotates, with an azimuthal-velocity distribution peaking near
u_φ ≈ +75 km/s. Here that feature is isolated in a controlled model: the Standard Halo Model
translated by a bulk flow with mean u_φ = +75 km/s. For a 100 GeV particle, He:CF₄ and
0.25–10 keV recoils (median significances, signal only):

- **Fewer events to reject isotropy.** At 3σ the flow needs 18 instead of 26 events with full
  head–tail recognition, and 116 instead of 368 without it (axial readout). The flow also
  lowers the total rate by 11%, so the exposure saving is 1.3× and 2.8×. The gain depends on
  the benchmark: it grows with the recoil-energy window and reverses for axial readout near
  15 GeV.
- **The effective wind speed sets the cost.** Between wind speeds of 100 and 450 km/s the
  requirement falls tenfold for signed recoils and about 600-fold for axial recoils.
- **Energy-integrated axial maps hide the anisotropy near 23 GeV.** There the recoil
  quadrupole changes sign across the energy window and cancels in the integrated map, so
  about 15,000 axial events are needed. Keeping recoil energies in four bins brings this back
  to about 320.
- **A year of data costs more than the most favourable date.** Averaged over 2026 the SHM
  needs 11% (signed) and 35% (axial) more events than on 2 June, the epoch single-date
  forecasts assume; for the flow, 8% and 25%.
- **Earth's motion is a poor substitute for head–tail recognition.** Telling a halo from its
  mirror image through the observer's mean velocity takes 8 signed events on one day, but
  about 1,000–2,000 axial events with event times, and of order 10¹² without them.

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
$`\mathbf u_{\mathrm b}`$) has an analytic transform for $`|u|<v_{\mathrm{esc}}`$ (zero
otherwise). Integrated over the sky it returns the familiar halo integral $`\eta`$:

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

$`Z`$ is the nominal asymptotic significance used in the literature; simulated isotropic
experiments calibrate the quoted 3σ counts to 2.9–3.1σ. Conventions, units and derivations:
[docs/physics.md](docs/physics.md).

## What is inside

| Module | Capability |
| --- | --- |
| `radon` | Velocity Radon transforms: analytic truncated Maxwellian and Gaussian, kernel estimator for particles, histogram estimator |
| `halo` | Standard Halo Model with bulk flows, anisotropic Gaussians, simulation particles, mixtures; closed-form halo integral η(v_min) |
| `lab` | Laboratory velocity in Galactic coordinates: solar motion, Earth's orbit (within 0.02 km/s of Astropy's ERFA ephemeris), Earth's rotation |
| `nuclear`, `rates` | Helm form factors, gas mixtures from molar ratios, absolute directional and non-directional spin-independent rates |
| `sky` | Equal-area sky grids; head–tail efficiency and angular resolution, balanced to preserve isotropy exactly |
| `statistics` | Likelihood-ratio isotropy test with exact maximization, fitted Monte Carlo thresholds and null calibration; Asimov approximation for scans |
| `studies`, `figures` | The reproducible case study behind every committed figure (`dm-radon reproduce`) |

## Quick start

```bash
git clone https://github.com/nimaronaghi/Radon-transformation-for-DM.git
cd Radon-transformation-for-DM
python -m pip install -e ".[dev,validation]"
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
                                     lab_velocity=v_lab, n_energy=160)
    p = dr.sky_probabilities(rate, grid["solid_angle_sr"])
    for readout in (dr.Readout(1.0), dr.Readout(0.5)):        # signed, axial
        n = dr.events_to_reject_isotropy(readout.apply(p, grid), significance=3,
                                         n_realizations=4000, seed=2026)
        print(name, readout.label, n)    # SHM: 26 and 368; flow: 18 and 116
```

From the command line:

```bash
dm-radon reproduce --output figures        # every committed figure and results.json
dm-radon analyze data/velocities.npz --lab-velocity 11.1 232.24 7.25 --output results/run
dm-radon demo --output results/demo        # validate the particle estimators
```

`analyze` reads simulation velocities through an explicit [input contract](docs/data-format.md)
that requires units, axes and frame. The [tutorial](examples/tutorial.ipynb) walks through the API.

## Validation

The test suite checks physics against independent references rather than previous output:
analytic limits, exact identities of directional data, published reference values (minimum
speeds and the rate normalization of Reynoso-Cordova et al. 2026), Astropy's solar-system
ephemeris, exact and simulated null distributions of the isotropy test, and figure layout;
further tests cover input validation and reproducibility. CI runs them on Linux, Windows and
macOS for Python 3.11–3.14 and checks a clean wheel install. Details:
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

This is phenomenology software. Event counts are median, signal-only requirements to reject
isotropy for stated benchmarks, not discovery or sensitivity forecasts: energy resolution,
efficiencies, thresholds and backgrounds are not modelled. Counts are independent of the
cross section; the corresponding exposures are not (at σ = 10⁻⁴⁸ cm² the SHM signed
requirement is about 10⁴ tonne-years of ideal He:CF₄ exposure). The counter-rotating flow is
a controlled, axisymmetric model of one feature of a simulated Milky Way–LMC halo, not a
prediction for the Milky Way. Restricted simulation data are not distributed; the
[input contract](docs/data-format.md) supports analysing them locally.

## Citation and background

If you use this software, please cite it via [CITATION.cff](CITATION.cff), together with
Gondolo (2002) for the Radon-transform formalism and Reynoso-Cordova, Bozorgnia & Piro (2026)
for the Milky Way–LMC directional benchmark.

The project began as part of research at the University of Alberta on how the Large Magellanic
Cloud affects dark-matter direct detection
([Smith-Orlik, Ronaghi, Bozorgnia et al. 2023](https://arxiv.org/abs/2302.04281)).
Developed and maintained by Nima Ronaghi. Released under the [MIT License](LICENSE).
