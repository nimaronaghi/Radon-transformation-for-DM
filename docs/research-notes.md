# What can recoil tracks tell us about dark matter?

A set of tracks can show a preferred axis while leaving the direction of the wind
ambiguous. Notes 1–3 explain that ambiguity and the role of event times. Notes 4–6
cover particle mass, energy thresholds and the direction of the Sun. Notes 7–8
consider energy averaging and local rotation.

**Verified here** refers to the [identity tests](../tests/test_identities.py)
or [numerical studies](../src/dm_radon/studies.py). The
[validation guide](validation.md#reproducing-the-checks) explains how to run them.
**Exploratory** marks ideas from earlier calculations outside this package.

## 1. Recoil axes cannot distinguish a halo from its reflection

**Statement.** At a fixed laboratory velocity, an axial detector assigns the
same track to two opposite recoil directions. Adding their rates gives the
Radon transform of $`f_{\rm lab}(\mathbf v)+f_{\rm lab}(-\mathbf v)`$. Reflecting
the halo through the laboratory velocity leaves this sum unchanged at every
energy and direction.

**Derivation.** Write $`f^*(\mathbf u)=f(2\mathbf V_{\rm lab}-\mathbf u)`$ for
the reflected Galactic distribution. In the laboratory frame,

```math
f^*_{\rm lab}(\mathbf v)=f^*(\mathbf v+\mathbf V_{\rm lab})
=f(\mathbf V_{\rm lab}-\mathbf v)=f_{\rm lab}(-\mathbf v).
```

The reflection exchanges the two terms in the sum. The
[fixed-velocity test](../tests/test_identities.py) checks that the axial maps
agree even when the signed maps differ.

**Ideal uniqueness.** If two distributions give identical complete axial data
at two different laboratory velocities, their difference is odd about two
centres. This makes the difference periodic, so it must vanish for integrable
distributions. Earth's orbit supplies a second velocity. The next two notes
explore how much that helps in practice.

## 2. A full year of axial data keeps the ambiguity

**Statement.** For a circular orbit, uniform exposure and negligible site rotation,
reflecting a halo through the annual mean laboratory velocity shifts the axial
signal by half a year. Averaging over the year removes this difference.

**Derivation.** Write $`\mathbf V_{\rm lab}(t)=\bar{\mathbf V}+\mathbf w(t)`$.
For a circular orbit of period $`T`$, $`\mathbf w(t+T/2)=-\mathbf w(t)`$.
The mirror $`f^*(\mathbf u)=f(2\bar{\mathbf V}-\mathbf u)`$ therefore satisfies

```math
f^*(\mathbf v+\mathbf V_{\rm lab}(t))
=f(\mathbf V_{\rm lab}(t+T/2)-\mathbf v).
```

This is the original distribution half a year later with the velocity reversed.
Folding opposite directions removes that reversal.

**Status.** Verified here for a circular orbit by
`test_full_year_axial_data_keep_the_reflection_ambiguity_for_a_circular_orbit`.
The [annual study](results.md#4-annual-motion) includes orbital eccentricity
and site rotation. With 52 time samples, the residual Kullback–Leibler (KL)
divergence per event is 2.9 × 10⁻¹² for the Standard Halo Model (SHM) and
1.1 × 10⁻¹¹ for the shifted model.

## 3. Event times break the tie, but only weakly

**Result (verified here).** The table compares each halo with its reflection about
the annual mean laboratory velocity for the [100 GeV benchmark](results.md#benchmark).
It shows Asimov estimates of the number of signal events needed for 3σ separation.
Here the reference is a second directional distribution. The earlier
[isotropy test](results.md#2-events-to-reject-isotropy) uses a uniform sky.

| Readout | SHM | Counter-rotating flow |
| --- | ---: | ---: |
| Signed recoils, one day (directions only) | 8 | 6 |
| Axial + time + energy, one year | 1,368 | 785 |
| Axial + time, one year | 1,948 | 992 |
| Energy + time, no directions | 10,946 | 7,299 |
| Axial, time-integrated | ≈ 1.5 × 10¹² | ≈ 4 × 10¹¹ |

The study divides 9 by twice the KL divergence per event and rounds up. For
example, the signed estimates are 7.24 and 5.14 events before rounding. Earth's
projected velocity changes by about ±15 km/s over a year, small compared with
the ≈155 km/s dispersion of the halo. This limits how much the timing of
individual events can tell us about the wind's direction.

**Interpreting the mirror.** The reflected halos move at 465 km/s (SHM) and
540 km/s (flow) in the Galactic frame. About 42% and 60% of their particles,
respectively, exceed the 544 km/s escape speed. They illustrate the reflection
symmetry. Whether two gravitationally bound halos can mimic each other this
closely remains a separate question.

## 4. Particle mass and velocity scale are degenerate at a fixed boost

**Statement.** For one target nucleus, rescaling every laboratory velocity about **V**_lab by
k = μ_χN / μ_χ′N maps a halo for mass m_χ onto a halo for mass m_χ′ that produces exactly the
same energy–direction spectrum up to normalization. Directional information at one epoch and
one target therefore cannot fix the particle mass. A second target or a different lab
velocity (another season) breaks the degeneracy.

**Status.** Verified here: `test_particle_mass_and_velocity_scale_are_degenerate_at_fixed_boost`
(spectral shapes agree to 10⁻⁹; a 30 km/s boost change breaks agreement at the per-cent level).

**Exploratory.** The same affine construction lets a single-mass halo with structured
velocities reproduce, at fixed boost, the directional spectrum of *several* incident
species; only annual motion or a second target can then separate them.

## 5. Slow particles can be invisible all year

**Statement.** A population whose heliocentric speeds stay below v_min − v_⊕,max
(v_⊕,max ≈ 30.3 km/s from the orbit plus up to 0.5 km/s from Earth's rotation) never produces
a recoil above threshold. With the scattering
normalization free, its density is unconstrained by any directional or timing data.
Halo-independent statements are statements about the *detectable* population.

**Status.** Verified here: `test_slow_populations_are_invisible_above_threshold_all_year`.

**Consequence (exploratory).** The same obstruction prevents a sparse subset of high-energy
recoils with measured sense from "calibrating" the low-energy, sense-blind sample: streams
slower than the high-energy threshold contribute only to the latter.

## 6. Dark-matter recoils split evenly about the Sun over a year

**Statement.** For any stationary heliocentric velocity distribution, a circular Earth orbit
and full-year exposure, the annual number of recoils pointing away from the Sun equals the
number pointing toward it, at every recoil energy and for every recoil direction. Solar-
neutrino recoils point away from the Sun, so this is a clean, halo-independent template in
the ideal limit.

**Derivation.** Fix a recoil direction q̂ and let ψ be the Earth's orbital phase measured
from the ecliptic longitude of q̂. On a circular orbit Earth's velocity is perpendicular to
the Sun direction, so the rate depends on ψ only through q̂·**v**_⊕ ∝ sin ψ, while
q̂·ŝ_⊙ ∝ −cos ψ decides the hemisphere. The substitution ψ → π − ψ, which uniform exposure
leaves invariant, keeps the rate and swaps the hemispheres. Earth's rotation is neglected.

**Status.** Verified here to 10⁻¹⁰ for shifted Maxwellians
(`test_annual_dark_matter_recoils_split_equally_about_the_sun_direction`).

**Limits.** The eccentric orbit and solar gravitational focusing of slow particles break
the exact split. The circular-orbit test omits both. A two-hemisphere count alone
cannot distinguish dark matter from an isotropic background. A fuller analysis
can combine this symmetry with energy, direction and timing information.

## 7. Why energy averaging hides a directional signal

**Result (verified here).** Without head–tail recognition the leading anisotropy is the
quadrupole ⟨P₂(q̂·ŵ)⟩ of the folded recoil distribution about the wind direction ŵ. Recoils
cluster along the wind axis (⟨P₂⟩ > 0) when v_min is large compared with the wind speed and
spread into a wide ring (⟨P₂⟩ < 0) when it is small. Within one energy window both happen:
at m_χ ≈ 23 GeV on He:CF₄, ⟨P₂⟩ runs from −0.14 at 0.25 keV to +0.14 at 10 keV, and the two
cancel in the energy-integrated map. An axial analysis of that map then needs
≈ 1.5 × 10⁴ events, against ≈ 370 at 100 GeV; the counter-rotating flow moves the feature
to ≈ 18.4 GeV and lowers it to ≈ 2.6 × 10³ events. Both maxima lie close to the
masses where the integrated ⟨P₂⟩ vanishes (22.5 and 17.9 GeV, respectively).

The cancellation depends on how the analysis groups the recoils. Two logarithmic
energy bins reduce the axial SHM estimate to 571 events and four bins to 323.
These are [Asimov estimates](physics.md#rejecting-isotropy). The comparison
sky has the same energy spectrum as the signal, so the gain comes from the
directional patterns within each bin. Signed tracks retain a dipole across the
window. See [Figure 2 and the binning comparison](results.md#why-keep-the-recoil-energy).

## 8. Can a detector establish the sign of the local rotation?

**Exploratory.** The LMC-induced flow is a statement about the mean azimuthal velocity of
local dark matter. A one-sided statistic built from signed recoils can test for a positive
mean azimuthal velocity of the scattering population without assuming its distribution:
each recoil is weighted so that every stream contributes in proportion to v_φ times a
threshold taper. Its event cost is not evaluated in this package, and no feasibility claim
is made here.

---

## Where these results come from

Entries 1, 2 and 4–6 are exact statements with derivations and tests in this repository;
entries 3 and 7 are computed by its studies. The exploratory remarks in entries 4, 5 and 8
come from work carried out in October–November 2026 on the astrophysical uncertainties of
directional detection, following the Milky Way–LMC studies of Smith-Orlik et al. (2023) and
Reynoso-Cordova, Bozorgnia & Piro (2026). Related literature: Kavanagh &
O'Hare (2016) on empirical directional reconstruction with folded data,
[arXiv:1609.08630](https://arxiv.org/abs/1609.08630); O'Hare, Kavanagh & Green (2017) on
time-integrated directional detection, [arXiv:1708.02959](https://arxiv.org/abs/1708.02959);
Bozorgnia, Gelmini & Gondolo (2012) on annual aberration,
[arXiv:1205.2333](https://arxiv.org/abs/1205.2333); Gelmini, Huh & Witte (2017) on
halo-independent inference, [arXiv:1707.07019](https://arxiv.org/abs/1707.07019).
