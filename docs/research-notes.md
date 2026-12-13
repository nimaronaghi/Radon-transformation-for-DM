# Research notes: what directional data can and cannot establish

Directional detectors are usually motivated by what they *can* do: point at the dark-matter
wind, reject isotropy with few events, separate dark matter from solar neutrinos. These
notes collect the complementary statements developed alongside this package in late 2026:
exact identities that limit what any analysis of recoil data can conclude, and what each
limitation costs in events.

Each entry carries one of two labels:

* **Verified here.** The statement is checked by a named test or computed by a study in this
  repository, and can be rerun with `python -m pytest` or `dm-radon reproduce`.
* **Exploratory.** The idea comes from earlier calculations that are not part of this
  package. It is described qualitatively; numbers that the repository cannot reproduce are
  deliberately not quoted.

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

**Derivation.** In the lab frame f*_lab(**v**) = f*(**v** + **V**_lab) = f(**V**_lab − **v**)
= f_lab(−**v**), and folded data are blind to **v** → −**v**.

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

**Derivation.** Write **V**_lab(t) = **V̄** + **w**(t). For a circular orbit
**w**(t + T/2) = −**w**(t), so the mirror f*(**u**) = f(2**V̄** − **u**) seen at time t is
f*(**v** + **V**_lab(t)) = f(**V**_lab(t + T/2) − **v**): the parity-reversed lab-frame
distribution of the original halo half a year later. Folding removes the parity, and a full
year covers t and t + T/2 alike.

**Status.** Verified here for a circular orbit
(`test_full_year_axial_data_keep_the_reflection_ambiguity_for_a_circular_orbit`). The real,
eccentric orbit leaves a small residual: per-event KL divergences of order 10⁻¹¹ (the annual
study finds 2.9 × 10⁻¹² for the SHM and 1.1 × 10⁻¹¹ for the flow with weekly sampling; finer
sampling raises them by about 50%). The folded maps then differ by about 10⁻⁵ of their
values, and of order 10¹² events would be needed to tell them apart.

## 3. Event times break the tie, but only weakly

**Result (verified here).** In the benchmark of the [results](results.md) (100 GeV, He:CF₄,
0.25–10 keV), the events needed to tell the wind's sense at 3σ (Asimov) are:

| Readout | SHM | Counter-rotating flow |
| --- | ---: | ---: |
| Signed recoils, one day (directions only) | 8 | 6 |
| Axial + time + energy, one year | 1,368 | 785 |
| Axial + time, one year | 1,948 | 992 |
| Energy + time, no directions | 10,946 | 7,299 |
| Axial, time-integrated | ≈ 1.5 × 10¹² | ≈ 4 × 10¹¹ |

Annual motion makes the measurement possible but expensive: about 130–240 times more events
than with head–tail recognition. The leverage is Earth's ±15 km/s projected velocity change
against a ≈ 155 km/s dispersion, the same small ratio that controls the known annual
directional aberration (Bozorgnia, Gelmini & Gondolo 2012). The one-day signed numbers are
Asimov estimates rounded up; an exact calibration of the single-event likelihood ratio gives
the same integers.

**What the mirror is, and is not.** The reflected halo is a mathematical construction chosen
because the identities above make it the natural foil for axial data. It is not a plausible
Milky Way halo: in the Galactic frame it moves at 465 km/s (SHM) or 540 km/s (flow), and 42%
or 60% of its particles exceed the 544 km/s escape speed. The table therefore measures what
head–tail information is worth in principle; whether *bound* halos can mimic each other in
axial data is a separate question that these numbers do not settle.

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
the exact split; neither is modelled here. More fundamentally, a two-hemisphere count cannot
distinguish dark matter from any isotropic background: the lemma is useful inside a full
energy–direction–time likelihood, not as a standalone discriminator (compare Grothaus,
Fairbairn & Monroe 2014; O'Hare et al. 2015).

## 7. Energy-integrated axial maps hide the anisotropy near one mass (new in this work)

**Result (verified here).** Without head–tail recognition the leading anisotropy is the
quadrupole ⟨P₂(q̂·ŵ)⟩ of the folded recoil distribution about the wind direction ŵ. Recoils
cluster along the wind axis (⟨P₂⟩ > 0) when v_min is large compared with the wind speed and
spread into a wide ring (⟨P₂⟩ < 0) when it is small. Within one energy window both happen:
at m_χ ≈ 23 GeV on He:CF₄, ⟨P₂⟩ runs from −0.14 at 0.25 keV to +0.14 at 10 keV, and the two
cancel in the energy-integrated map. An axial analysis of that map then needs
≈ 1.5 × 10⁴ events, against ≈ 370 at 100 GeV; the counter-rotating flow moves the feature
to ≈ 18.4 GeV and lowers it to ≈ 2.6 × 10³ events. The maximum lies close to, not exactly
at, the mass where the integrated ⟨P₂⟩ vanishes (22.5 and 17.9 GeV).

This is a property of energy-integrated analyses, not of axial detectors: keeping recoil
energies in two logarithmic bins already reduces the SHM requirement to ≈ 570 events, and
four bins to ≈ 320. Because the cancellation depends on where the window cuts the energy
spectrum, the mass at which it occurs moves with the analysis window. Signed readout has no
such gap because the dipole does not cancel. See Fig. 2(b) of the [results](results.md).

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
