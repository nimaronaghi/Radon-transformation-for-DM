# Physics and conventions

The [benchmark](results.md#benchmark) starts with particle velocities in the Galactic
rest frame. The steps below connect these velocities to a nuclear recoil rate, a
detector response and a test of isotropy. Equation numbers refer to the
[cited papers](#references).

## Frames and units

| Quantity | Unit | Convention |
| --- | --- | --- |
| Velocity | km/s | Galactic Cartesian axes: +x toward the Galactic centre, (l, b) = (0°, 0°); +y along Galactic rotation, (90°, 0°); +z toward the north Galactic pole |
| Recoil direction q̂ | unit vector | direction of the **nuclear recoil momentum**, not the arrival direction of the dark-matter particle |
| Recoil energy E_R | keV | nuclear-recoil energy |
| Masses | GeV/c² | nuclear masses from atomic masses of the most abundant isotope |
| Rates | events / (tonne yr keV [sr]) | per unit detector mass |

Spherical velocity components at the Sun follow Reynoso-Cordova, Bozorgnia & Piro (2026):
θ is measured from the north pole and **negative u_φ is corotation** with the disc. At the
Sun this means u_r = −u_x, u_θ = −u_z and u_φ = −u_y (`dm_radon.halo.spherical_to_galactic`).

## The laboratory velocity

A detector moves through the Galactic rest frame with

```math
\mathbf V_{\rm lab}(t)=\mathbf v_{\rm LSR}+\mathbf v_{\odot,\rm pec}+\mathbf v_\oplus(t)+\mathbf v_{\rm rot}(t),
```

with **v**_LSR = (0, 220, 0) km/s, the solar peculiar velocity (11.1, 12.24, 7.25) km/s
(Schönrich, Binney & Dehnen 2010), Earth's orbital velocity **v**_⊕ and the site's
rotational velocity (≤ 0.47 km/s). `dm_radon.lab` computes **v**_⊕ from the Astronomical
Almanac low-precision solar coordinates with Keplerian eccentricity terms, rotated
ecliptic → ICRS → Galactic with the Hipparcos matrix. In the [daily comparison](validation.md)
with Astropy's default solar-system ephemeris (ERFA `epv00`), the maximum velocity
difference is 0.0168 km/s. Including rotation at Gran Sasso, the modeled laboratory
speed peaks near 21:35 UTC on 1 June 2026 at 248.58 km/s.

## The velocity Radon transform

For a normalized velocity distribution f(**v**) in the laboratory frame,

```math
\hat f(w,\hat{\mathbf q})=\int\delta(\mathbf v\cdot\hat{\mathbf q}-w)\,f(\mathbf v)\,d^3v\qquad[\mathrm{s\,km^{-1}}]
```

(Gondolo 2002, Eq. 19). Properties used throughout and tested in the suite:

* **Normalization:** ∫ f̂(w, q̂) dw = 1 for every q̂.
* **Angular identity:** ∫ f̂(w, q̂) dΩ = 2π η(|w|), with η(v_min) = ∫_{v>v_min} f/v d³v
  (Gondolo 2002, Eq. A12).
* **Boost:** if **v** = **u** − **V**_lab then f̂_lab(w, q̂) = f̂_gal(w + q̂·**V**_lab, q̂) (Eq. 23).
* **Parity:** f̂(w, −q̂) = f̂(−w, q̂). A detector that measures recoil axes but not their sense
  observes f̂(w, q̂) + f̂(w, −q̂), the transform of f(**v**) + f(−**v**).

For elastic scattering the plane offset is the minimum speed

```math
v_{\min}=c\sqrt{\frac{m_N E_R}{2\mu_{\chi N}^2}},\qquad \mu_{\chi N}=\frac{m_\chi m_N}{m_\chi+m_N}.
```

## Velocity distributions

**Standard Halo Model (SHM).** An isotropic Maxwellian with most probable speed v₀,
sharply truncated at the escape speed:

```math
f(\mathbf u)=\frac{\Theta(v_{\rm esc}-|\mathbf u|)}{N_{\rm esc}\,(2\pi\sigma^2)^{3/2}}\,e^{-|\mathbf u|^2/2\sigma^2},\qquad \sigma=\frac{v_0}{\sqrt2},
```

```math
N_{\rm esc}=\mathrm{erf}\!\left(\frac{z}{\sqrt2}\right)-\sqrt{\frac{2}{\pi}}\,z\,e^{-z^2/2},\quad z=\frac{v_{\rm esc}}{\sigma}.
```

Its Radon transform is analytic:

```math
\hat f(w,\hat{\mathbf q})=\frac{e^{-u^2/2\sigma^2}-e^{-v_{\rm esc}^2/2\sigma^2}}{N_{\rm esc}\sqrt{2\pi}\,\sigma}\ \ \text{for }|u|<v_{\rm esc},\qquad u=w+\hat{\mathbf q}\cdot\mathbf V_{\rm lab}.
```

Here σ is the **one-dimensional** dispersion, v₀/√2 ≈ 155.6 km/s for v₀ = 220 km/s. The
three-dimensional dispersion √(3/2) v₀ ≈ 269 km/s describes the same distribution but
does not belong in this formula. The benchmark uses v₀ = 220 km/s and v_esc = 544 km/s.

**Bulk flows.** `MaxwellianHalo(..., bulk_velocity=u_b)` moves the distribution (and its
truncation sphere) with **u**_b; its transform is the SHM evaluated with **V**_lab − **u**_b.
The *counter-rotating flow* of the studies has u_φ = +75 km/s, i.e. **u**_b = (0, −75, 0) km/s.
Reynoso-Cordova et al. (2026) report that the azimuthal-velocity distribution of their Auriga
Milky Way–LMC analogue *peaks* near this value; using it as the *mean* of a translated
Maxwellian is a modelling assumption. The distribution stays axisymmetric about the
relative velocity **V**_lab − **u**_b, so the model cannot reproduce the preferred
azimuths of the simulated maps. Moving the truncation sphere places about 0.5% of
the particles above v_esc in the Galactic frame (3.6% at the 200 km/s end of the scan).

**Other models.** `GaussianHalo` is an untruncated multivariate Gaussian (for example a
triaxial, radially anisotropic halo); `ParticleHalo` wraps simulation velocities and
evaluates a Gaussian-kernel estimator; `HaloMixture` combines components linearly.

**Halo integral.** The non-directional rate needs η(v_min); `MaxwellianHalo` provides the
standard closed form for a truncated, shifted Maxwellian (Savage, Freese & Gondolo 2006;
McCabe 2010), including the regime where the observer outruns the escape speed.

## Directional event rates

For spin-independent, isospin-conserving scattering on a target with nuclear mass
fractions C_i (Reynoso-Cordova et al. 2026, Eq. 2):

```math
\frac{d^2R}{dE_R\,d\Omega}=\frac{\rho_\chi\,\sigma_p}{4\pi\,m_\chi\,\mu_{\chi p}^2}\sum_i C_i A_i^2F_i^2(E_R)\,\hat f\big(v_{\min,i}(E_R),\hat{\mathbf q}\big).
```

Integrating over the sky gives dR/dE_R = ρσ_p/(2 m_χ μ²) Σ C_i A_i² F_i² η.
The [rate tests](../tests/test_rates.py) compare the two calculations for four masses
and two halo velocities. In events/(tonne yr keV sr) the prefactor is
0.048 ρ₀.₃ σ₄₈ /(4π m_χ μ²) with masses in GeV and f̂ in s/km, matching Eq. 16 of
the same paper. Form factors are Helm with the Lewin & Smith (1996) parameters.

**Targets.** `Target.from_molar_composition` converts volume or partial-pressure ratios into
mass fractions. The benchmark gas He:CF₄ (60:40 by volume, CYGNO-like) has mass fractions
He 0.064, C 0.128 and F 0.808; with the A² coherence fluorine supplies ≈94% of the rate.

## Directional readout

`Readout(head_tail_efficiency, angular_resolution_deg)` maps the true distribution of
recoil directions onto what a detector records:

* **Head–tail efficiency** ε: the reconstructed sense is correct with probability ε, so
  p_obs(q̂) = ε p(q̂) + (1 − ε) p(−q̂). ε = 1 is full recognition; ε = 0.5 is an axial detector.
* **Angular resolution**: a von Mises–Fisher kernel exp(κ q̂·q̂′) with κ = 1/σ_θ². The
  discretized kernel is balanced by symmetric Sinkhorn scaling to a doubly stochastic
  matrix. This conserves probability and keeps a uniform sky uniform. The
  [readout tests](../tests/test_sky.py) check the latter to a relative tolerance of 10⁻¹².

σ_θ is the small-angle width *per transverse coordinate*. Other conventions quote larger
numbers for the same kernel, so compare like with like:

| σ_θ (this package) | RMS angular error | 68% containment radius | Mean axis error (axial) |
| ---: | ---: | ---: | ---: |
| 15° | 21.5° | 22.8° | 19.0° |
| 30° | 44.8° | 46.5° | 38.3° |
| 45° | 66.7° | 69.7° | 50.6° |

Both readout effects are energy-independent, illustrative constants rather than detector
response functions. For orientation only: the CYGNUS feasibility study (Vahsen et al. 2020)
quotes the mean recoil-axis mismeasurement (last column) and reports head–tail recognition
near 80% for helium and 55% for fluorine at 20 keV_r in a 755:5 Torr He:SF₆ gas, outside
the 0.25–10 keV window used here.

## Rejecting isotropy

Following Reynoso-Cordova et al. (2026), recoil directions are binned on an equal-area grid
(4,608 cells of ≈ 9 deg², about 3° across). For N events drawn from the signal distribution p, the
alternative is the mixture (1 − μ) p_iso + μ p with 0 ≤ μ ≤ 1 and

```math
\mathrm{TS}=2\Big[\max_{\mu}\ln L(\mu)-\ln L(0)\Big],\qquad Z=\sqrt{\mathrm{median}\ \mathrm{TS}}.
```

The log-likelihood is concave in μ. The [implementation](../src/dm_radon/statistics.py)
checks both endpoints and uses bisection on the derivative for an interior maximum.
It processes trials in batches to limit memory use. For large samples it counts
events in each cell, which gives the same likelihood as summing over tracks.

**Thresholds.** The median of a discrete statistic is not monotonic in N: on a coarse sky,
or for few events, Z(N) can fall below the target after first crossing it. The required
number of events is therefore taken from a least-squares fit Z(N) = a√N + b to Monte Carlo
medians (2,000–4,000 pseudo-experiments each) on about ten event counts around the crossing;
the fit also gives an uncertainty, ±0.1–0.2 events for the signed and ±0.4–3 for the axial
headline counts. The quoted integer is the smallest N at or above the fitted crossing.

**Significance convention.** Z = √(median TS) is the *nominal* significance: it assumes the
asymptotic null distribution of a likelihood ratio whose parameter sits on the boundary
μ = 0, a 50:50 mixture of zero and χ²₁ (Chernoff 1954). `calibrated_significance` checks this
by simulating isotropic experiments analysed with the same template: at the headline 3σ
counts the median test statistic is exceeded by 0.11–0.18% of isotropic experiments, i.e.
2.9–3.1σ one-sided (3σ corresponds to 0.135%). See the
[calibration results](validation.md#checking-the-isotropy-test). The 5σ thresholds
also use Monte Carlo signal samples, but have no separate null calibration.

**Asimov approximation.** The Kullback–Leibler divergence (KL) measures the
expected log-likelihood ratio per event. For scans, TS_A = 2N·KL(p‖p_iso) gives
N_A = Z²/[2 KL]. At 100 GeV the signed 3σ estimates exceed the fitted crossings
by 4.8% for the SHM and 6.4% for the flow. The corresponding differences for
axial readout are 1.2% and 0.5%. These percentages use the continuous crossings
with perfect angular resolution in [the saved results](../figures/results.json).

**Energy information.** The default test uses energy-integrated maps. Keeping recoil
energies in bins replaces p by the joint distribution over (energy bin, direction), with
the null hypothesis isotropic in direction but sharing the signal's energy spectrum, so only
directional information counts: N_A = Z²/[2 Σ_E p(E) KL(p(q̂|E) ‖ p_iso)].

Replacing the uniform reference with the distribution of a second halo gives
the Asimov comparison of [a halo and its reflection](results.md#4-annual-motion).

## References

* P. Gondolo, *Recoil momentum spectrum in directional dark matter detectors*,
  Phys. Rev. D 66, 103513 (2002), [hep-ph/0209110](https://arxiv.org/abs/hep-ph/0209110).
* J. Reynoso-Cordova, N. Bozorgnia, M.-C. Piro, *Directional dark matter signatures of the
  Large Magellanic Cloud* (2026), [arXiv:2606.12535](https://arxiv.org/abs/2606.12535).
* A. Smith-Orlik, N. Ronaghi, N. Bozorgnia et al., *The impact of the Large Magellanic Cloud
  on dark matter direct detection signals* (2023),
  [arXiv:2302.04281](https://arxiv.org/abs/2302.04281).
* N. Bozorgnia, G. Gelmini, P. Gondolo, *Ring-like features in directional dark matter
  detection* (2012), [arXiv:1111.6361](https://arxiv.org/abs/1111.6361).
* S. Vahsen et al., *CYGNUS: feasibility of a nuclear recoil observatory with directional
  sensitivity to dark matter and neutrinos* (2020), [arXiv:2008.12587](https://arxiv.org/abs/2008.12587).
* J. D. Lewin, P. F. Smith, Astropart. Phys. 6, 87 (1996).
* H. Chernoff, *On the distribution of the likelihood ratio*, Ann. Math. Stat. 25, 573 (1954).
* C. Savage, K. Freese, P. Gondolo (2006), [astro-ph/0607121](https://arxiv.org/abs/astro-ph/0607121);
  C. McCabe (2010), [arXiv:1005.0579](https://arxiv.org/abs/1005.0579) (halo integral).
* R. Schönrich, J. Binney, W. Dehnen, MNRAS 403, 1829 (2010),
  [arXiv:0912.3693](https://arxiv.org/abs/0912.3693).
