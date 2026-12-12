# Physics and conventions

This page defines every quantity the package computes, with its units, frame and source.
Equation numbers refer to the cited papers.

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
ecliptic → ICRS → Galactic with the Hipparcos matrix. It agrees with the JPL ephemeris (via
astropy) to better than 0.02 km/s over 2026; |**V**_lab| peaks at the turn of May and June
(1 June, 21 h UTC in 2026) at 248.3 km/s.

## The velocity Radon transform

For a normalized velocity distribution f(**v**) in the laboratory frame,

```math
\hat f(w,\hat{\mathbf q})=\int\delta(\mathbf v\cdot\hat{\mathbf q}-w)\,f(\mathbf v)\,d^3v\qquad[\mathrm{s\,km^{-1}}]
```

(Gondolo 2002, Eq. 18). Properties used throughout and tested in the suite:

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
The *counter-rotating flow* of the studies has u_φ = +75 km/s, i.e. **u**_b = (0, −75, 0) km/s,
the peak of the azimuthal velocity distribution reported for the Auriga Milky Way–LMC
analogue by Reynoso-Cordova et al. (2026).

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

Integrating over the sky gives the familiar dR/dE_R = ρσ_p/(2 m_χ μ²) Σ C_i A_i² F_i² η,
which the tests check to 10⁻⁶ or better. In units of events/(tonne yr keV sr) the prefactor
is 0.048 ρ₀.₃ σ₄₈ /(4π m_χ μ²) with masses in GeV and f̂ in s/km, matching Eq. 16 of the
same paper. Form factors are Helm with the Lewin & Smith (1996) parameters.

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
  matrix, so probability is conserved and an isotropic map stays isotropic to 10⁻¹³.

Both are energy-independent approximations. For orientation, the CYGNUS feasibility study
(Vahsen et al. 2020) reports head–tail recognition near 80% for helium and 55% for fluorine
at 20 keV_r, with fluorine angular resolution diffusion-limited below about 50 keV_r.

## Rejecting isotropy

Following Reynoso-Cordova et al. (2026), recoil directions are binned on an equal-area grid
(4,608 cells of ≈ 9 deg², about 3° across). For N events drawn from the signal distribution p, the
alternative is the mixture (1 − μ) p_iso + μ p with 0 ≤ μ ≤ 1 and

```math
\mathrm{TS}=2\Big[\max_{\mu}\ln L(\mu)-\ln L(0)\Big],\qquad Z=\sqrt{\mathrm{median}\ \mathrm{TS}}.
```

The maximization over μ is exact (the log-likelihood is concave in μ). The required number
of events is the smallest N with Z ≥ 3 (or 5), estimated from 2,000–4,000 pseudo-experiments.
For scans the Asimov approximation TS_A = 2N·KL(p‖p_iso) gives N_A = Z²/[2 KL]; it agrees
with the Monte Carlo counts to within 8% across all benchmarks shown, typically 1–3%, and
slightly overestimates them when only a few tens of events are needed.

The same KL machinery quantifies how well two hypotheses can be told apart, for example a
halo and its mirror image (see the [results](results.md)).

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
* C. Savage, K. Freese, P. Gondolo (2006), [astro-ph/0607121](https://arxiv.org/abs/astro-ph/0607121);
  C. McCabe (2010), [arXiv:1005.0579](https://arxiv.org/abs/1005.0579) (halo integral).
* R. Schönrich, J. Binney, W. Dehnen, MNRAS 403, 1829 (2010),
  [arXiv:0912.3693](https://arxiv.org/abs/0912.3693).
