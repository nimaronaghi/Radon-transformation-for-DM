# Research notes: what directional data can and cannot establish

Directional detectors are usually motivated by what they *can* do: point at the dark-matter
wind, reject isotropy with few events, separate dark matter from solar neutrinos. These
notes collect the complementary statements developed alongside this package in late 2026:
exact identities that limit what any analysis of recoil data can conclude, and what each
limitation costs in events.

Each entry carries one of two labels:

* **Verified here.** The statement is checked by a named test or computed by a study in this
  repository, and can be rerun with `python -m pytest` or `dm-radon reproduce`.
* **Summarized.** The statement comes from earlier exploratory calculations that are not part
  of this package. Numbers are quoted for completeness and are not reproduced here.

None of these entries is a claim of priority; most build on established results, which are
cited.

---

## 1. Recoil axes cannot distinguish a halo from its reflection

**Statement.** A detector that measures recoil axes but not their sense records
f̂(v_min, q̂) + f̂(v_min, −q̂), the Radon transform of f(**v**) + f(−**v**) in the laboratory
frame. Two Galactic distributions related by a reflection through the lab velocity,
f*(**u**) = f(2**V**_lab − **u**), therefore produce *identical* data at every energy and
direction. An axial detector cannot tell whether the wind comes from Cygnus or from the
opposite direction, no matter how many events it collects.

**Status.** Verified here: `test_recoil_axes_cannot_distinguish_a_halo_from_its_reflection`.

**Ideal uniqueness.** If complete axial data at two *different* lab velocities agree, the
difference of the two distributions is odd about two centres, hence periodic, hence zero for
any integrable distribution. Earth's orbit supplies such a second velocity, which motivates
the next two entries.

## 2. A full year of axial data keeps the ambiguity

**Statement.** For a circular orbit and uniform exposure, reflecting a halo through the
*annual-mean* lab velocity is equivalent to shifting the observation by half a year and then
folding the recoil axes. The time-integrated axial data of the halo and of its mirror are
identical; only the timing of events differs.

**Status.** Verified here for a circular orbit
(`test_full_year_axial_data_keep_the_reflection_ambiguity_for_a_circular_orbit`). With the
real, eccentric Earth orbit the annual study finds a residual per-event KL divergence below
2 × 10⁻¹¹: the symmetry survives to excellent accuracy.

## 3. Event times break the tie, but only weakly

**Result (verified here).** In the benchmark of the [results](results.md) (100 GeV, He:CF₄,
0.25–10 keV), the events needed to tell the wind's sense at 3σ (Asimov) are:

| Readout | SHM | Counter-rotating flow |
| --- | ---: | ---: |
| Signed recoils, one day | 7 | 5 |
| Axial + time + energy, one year | 1,367 | 784 |
| Axial + time, one year | 1,947 | 991 |
| Energy + time, no directions | 10,946 | 7,299 |
| Axial, time-integrated | never | never |

Annual motion turns an impossible measurement into a merely expensive one: 150–270 times
more events than with head–tail recognition. The leverage is Earth's ±15 km/s projected
velocity change against a ≈ 155 km/s dispersion, the same small ratio that controls the
known annual directional aberration (Bozorgnia, Gelmini & Gondolo 2012).

**Summarized.** The mirror image is the *easiest* wrong-sense alternative. An earlier
exploratory calculation allowed any positive, stationary mixture of streams in which at most
half of the selected events come from the wrong hemisphere, with the particle mass also
free. The closest such alternative had a per-event deviance of ≈ 2 × 10⁻⁴, against ≈ 0.1 for
signed recoils (about 5,000 selected events per unit of expected deviance). Annual motion is
not a practical substitute for head–tail recognition.

## 4. Particle mass and velocity scale are degenerate at a fixed boost

**Statement.** For one target nucleus, rescaling every laboratory velocity about **V**_lab by
k = μ_χN / μ_χ′N maps a halo for mass m_χ onto a halo for mass m_χ′ that produces exactly the
same energy–direction spectrum up to normalization. Directional information at one epoch and
one target therefore cannot fix the particle mass. A second target or a different lab
velocity (another season) breaks the degeneracy.

**Status.** Verified here: `test_particle_mass_and_velocity_scale_are_degenerate_at_fixed_boost`
(spectral shapes agree to 10⁻⁹; a 30 km/s boost change breaks agreement at the per-cent level).

**Summarized.** The same affine construction lets a single-mass halo with structured velocities
reproduce, at fixed boost, the directional spectrum of *several* incident species. With annual
motion and ideal directions, the exploratory benchmarks required of order 10⁴–10⁵ selected
events to distinguish them, and a realistic fluorine–xenon pairing supplies too few fluorine
events for the two-target route.

## 5. Slow particles can be invisible all year

**Statement.** A population whose heliocentric speeds stay below v_min − v_⊕,max
(v_⊕,max ≈ 30.3 km/s from the orbit plus up to 0.5 km/s from Earth's rotation) never produces
a recoil above threshold. With the scattering
normalization free, its density is unconstrained by any directional or timing data.
Halo-independent statements are statements about the *detectable* population.

**Status.** Verified here: `test_slow_populations_are_invisible_above_threshold_all_year`.

**Consequence (summarized).** The same exact obstruction prevents a sparse subset of
high-energy recoils with measured sense from "calibrating" the low-energy, sense-blind sample:
streams slower than the high-energy threshold contribute only to the latter. In an
exploratory benchmark, requiring one shared halo across both subsets added just 0.6% to the
discrimination statistic.

## 6. Dark-matter recoils split evenly about the Sun over a year

**Statement.** For any stationary heliocentric velocity distribution, a circular Earth orbit
and full-year exposure, the annual number of recoils pointing away from the Sun equals the
number pointing toward it, at every recoil energy. Solar-neutrino recoils point away from the
Sun, so this is a clean, halo-independent template in the ideal limit.

**Status.** Verified here to 10⁻¹⁰:
`test_annual_dark_matter_recoils_split_equally_about_the_sun_direction`. For an eccentric
orbit the split is restored by weighting events by the inverse square of the Earth–Sun
distance (Kepler's second law; summarized).

**Limits (summarized).** Solar gravitational focusing breaks the exact split for cold
streams nearly aligned with the ecliptic (an extreme example reached 84% outward), although
for halos with dispersions above about 30 km/s the correction is per-cent level and
calculable. More fundamentally, a two-hemisphere count cannot distinguish dark matter from
any isotropic background. The lemma is useful inside a full energy–direction–time likelihood,
not as a standalone discriminator (compare Grothaus, Fairbairn & Monroe 2014; O'Hare et al.
2015).

## 7. Axial detectors have a mass blind spot (new in this work)

**Result (verified here).** Without head–tail recognition the leading anisotropy is the
quadrupole ⟨P₂(q̂·V̂)⟩ of the folded recoil distribution. At low masses (high v_min) recoils
cluster along the wind axis (⟨P₂⟩ > 0); at high masses they spread into a wide ring
(⟨P₂⟩ < 0). In between, the ring sits near the angle where P₂ vanishes and an axial detector
sees an almost isotropic sky. For He:CF₄ at 0.25–10 keV the SHM requires ≈ 1.5 × 10⁴ events
near m_χ ≈ 22.8 GeV, against ≈ 370 at 100 GeV; the counter-rotating flow moves the blind spot
to ≈ 18.4 GeV and lowers it to ≈ 2.6 × 10³ events. The peak positions coincide with the sign
change of ⟨P₂⟩, and the residual sensitivity there is carried by the weaker P₄ moment. Signed readout has no such gap because the dipole never vanishes. See Fig. 2(b)
of the [results](results.md).

## 8. Can a detector establish the sign of the local rotation?

**Summarized.** The LMC-induced flow is a statement about the mean azimuthal velocity of local
dark matter. A one-sided statistic built from signed recoils can establish a positive mean
azimuthal velocity of the scattering population without assuming its distribution: each
recoil is weighted so that every stream contributes in proportion to v_φ times a threshold
taper. The obstacle is the event budget. For a 40 GeV particle and a CYGNUS-1000-like
fluorine exposure, moderate rotation of 35–70 km/s needed roughly 750 to 44,000 signed events
depending on threshold, against roughly 200–270 events allowed by current limits, and
head–tail recognition above about 90% at keV energies. The construction is a methods
result; the measurement is not feasible with planned exposures.

---

## Where these results come from

Entries 1–6 and 8 summarize exploratory work carried out in October–November 2026 on the
astrophysical uncertainties of directional detection, following the Milky Way–LMC studies of
Smith-Orlik et al. (2023) and Reynoso-Cordova, Bozorgnia & Piro (2026). Entry 7 and the
studies in [results](results.md) are new in this repository. Related literature: Kavanagh &
O'Hare (2016) on empirical directional reconstruction with folded data,
[arXiv:1609.08630](https://arxiv.org/abs/1609.08630); O'Hare, Kavanagh & Green (2017) on
time-integrated directional detection, [arXiv:1708.02959](https://arxiv.org/abs/1708.02959);
Bozorgnia, Gelmini & Gondolo (2012) on annual aberration,
[arXiv:1205.2333](https://arxiv.org/abs/1205.2333); Gelmini, Huh & Witte (2017) on
halo-independent inference, [arXiv:1707.07019](https://arxiv.org/abs/1707.07019).
