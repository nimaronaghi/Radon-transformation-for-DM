# How a counter-rotating flow changes the recoil sky

A stronger directional pattern can require fewer events to recognize, even when
those events happen less often. In this example the total rate falls by 11%, yet
a detector that measures only the axis of each track needs about a third as many
events to distinguish the pattern from a uniform sky.

[Reynoso-Cordova, Bozorgnia & Piro (2026)](https://arxiv.org/abs/2606.12535)
studied a simulated Milky Way with a satellite like the Large Magellanic Cloud
(LMC). The local distribution of azimuthal velocities peaked near +75 km/s in
their convention, opposite to Galactic rotation. Here we use that peak as the
**mean** of a shifted Standard Halo Model (SHM), keeping the dispersion and
escape speed fixed. This isolates one feature of the simulation using two
analytic distributions.

The [study code](../src/dm_radon/studies.py) compares [maps](#1-recoil-maps),
[event counts](#2-events-to-reject-isotropy), [detector readout](#3-detector-readout)
and [annual motion](#4-annual-motion). After [installation](../README.md#run-the-study),
run `dm-radon reproduce --output results/full` to compare a new run with
[the saved numbers](../figures/results.json).

## Benchmark

| Setting | Value |
| --- | --- |
| Particle | 100 GeV, spin-independent scattering, proton cross section 10⁻⁴⁸ cm² |
| Local density | 0.3 GeV/cm³ |
| Target | He:CF₄ 60:40 by volume, with mass fractions He 0.064, C 0.128 and F 0.808 |
| Recoil energies | 0.25–10 keV, integrated unless otherwise stated |
| Site and date | Gran Sasso (42.45° N, 13.57° E), 2 June 2026 at 12:00 UTC |
| SHM | Most probable speed 220 km/s, one-dimensional dispersion 155.6 km/s, escape speed 544 km/s |
| Shifted halo | Bulk velocity (0, −75, 0) km/s in [Galactic Cartesian coordinates](physics.md#frames-and-units) |
| Sampling | 144 × 72 equal-area cells for Figure 1, 96 × 48 for event counts, 160 energy points for the integrated map |

## 1. Recoil maps

![The ring of high recoil rates widens with the flow. The strongest suppression occurs on the side facing the detector's motion.](../figures/lmc_flow_maps.png)

**Figure 1.** The left and middle columns show the SHM and the shifted halo
on a common scale within each row. The right column divides the shifted rate by
the SHM rate on a logarithmic scale. Blue denotes a decrease and red an increase.
The rows show the differential rates at 1 and 5 keV and the rate integrated over
0.25–10 keV. Galactic longitude increases to the left in this Mollweide projection.
The cross points opposite the laboratory velocity.

The shift raises the effective wind speed from 248 to 323 km/s. At 5 keV, the
shifted rate ranges from 0.24 to 1.07 times the SHM rate, depending on direction.
Across the full energy window, the share of recoils pointing into the hemisphere
facing the laboratory's motion falls from 26.5% to 23.6%. The ratio of the
highest to the lowest rate on the sky grows from 16 to 56, while the mean recoil
direction stays within 1.4° of the cross.

The [ring of high rates](https://arxiv.org/abs/1111.6361) is easiest to understand
for a single nucleus at fixed recoil energy. When the minimum speed is below the
wind speed, the maximum occurs where
$`v_{\min}+\hat{\mathbf q}\cdot(\mathbf V_{\mathrm{lab}}-\mathbf u_{\mathrm b})=0`$.
A faster wind moves that ring farther from its axis. The gas mixture combines
the contributions of helium, carbon and fluorine.

## 2. Events to reject isotropy

The [likelihood-ratio test](physics.md#rejecting-isotropy) compares the predicted
directions with a uniform sky. A **signed** track identifies which end came first.
An **axial** track leaves the two possible directions equally likely. The first
four rows assume perfect angular resolution.

| Readout and nominal significance | SHM events | Flow events | Event ratio | Exposure ratio |
| --- | ---: | ---: | ---: | ---: |
| Signed, 3σ | 26 | 18 | 1.45 | 1.29 |
| Signed, 5σ | 73 | 52 | 1.43 | 1.28 |
| Axial, 3σ | 368 | 116 | 3.18 | 2.84 |
| Axial, 5σ | 1,034 | 322 | 3.21 | 2.86 |
| Axial, 30° resolution, 3σ | 2,366 | 757 | 3.13 | 2.79 |

**Why the ratios differ.** Both ratios divide the SHM requirement by the flow
requirement. The event count depends only on the shape of the map. Exposure also
depends on the rate, which falls from 0.00254 to 0.00227 events per tonne-year
with the flow. For example, the signed SHM result at 3σ corresponds to about
10,050 tonne-years of ideal exposure at the stated cross section. Changing the
cross section changes that exposure while leaving the normalized map unchanged.

**How to read the estimates.** The first four rows use 4,000 Monte Carlo trials
per event count and seed 2026 (`isotropy.headline`). The last row uses 2,000
(`readout.mc_3sigma`). Ratios use the fitted crossings. Integer counts round up
before the code saves the crossings to three decimal places. Use the `events`
field for the first four rows. The [README example](../README.md#run-the-study)
reproduces the two 3σ rows with perfect angles.

The four nominal 3σ counts with perfect angles correspond to 2.92–3.06σ when
[calibrated against simulated uniform skies](validation.md#checking-the-isotropy-test).
The 5σ values use the nominal convention only.

![Event thresholds versus wind speed and particle mass. The large peak near 23 GeV for axial tracks nearly disappears when the analysis keeps four energy bins.](../figures/isotropy_events.png)

**Figure 2.** Panel (a) varies the azimuthal velocity of the halo. The top axis
shows the resulting wind speed. Panel (b) varies the particle mass for the SHM
(solid) and shifted halo (dashed). Lines use the Asimov approximation, which
estimates the count from the relative entropy between the signal and a uniform
sky. Circles show Monte Carlo fits with 2,000 trials per event count.

**Wind speed.** Across the scan from about 100 to 448 km/s, the signed estimate
falls from 118 to 12 events and the axial estimate from about 19,600 to 31.
A slow wind produces a first-order excess in one direction. Averaging opposite
directions removes this dipole, leaving a weaker pattern that depends more
strongly on speed.

**Energy window and mass.** At 100 GeV, raising the upper energy cut from 5 to
10 to 20 keV changes the axial SHM-to-flow count ratio from 2.7 to 3.2 to 8.9.
The signed ratio falls from 1.6 to 1.4 to 1.3. The effect can even reverse.
Near 15 GeV with the original window, the axial Asimov estimate is 1,169 events
with the flow and 1,012 without it.

### Why keep the recoil energy?

Near 22.8 GeV in the SHM, low-energy recoils favour a wide ring around the wind
axis, while higher-energy recoils tend to align with it. The leading measure
of this preference, the quadrupole, goes from −0.14 at 0.25 keV to +0.14 at
10 keV. The two patterns nearly cancel when all the tracks go into one axial map.

The blue curves in Figure 2(b) keep four logarithmically spaced energy bins.
The comparison sky has the same energy spectrum as the signal and uniform
directions within each bin. This isolates the information in the directions
at each energy.

| Axial 3σ Asimov estimate | 1 bin | 2 bins | 4 bins | 8 bins | 16 bins |
| --- | ---: | ---: | ---: | ---: | ---: |
| SHM at 22.8 GeV | 14,776 | 571 | 323 | 281 | 272 |
| Flow at 18.4 GeV | 2,637 | 246 | 145 | 128 | 124 |

Each row uses the mass where the single-map estimate peaks for that halo.
Signed tracks retain a preference for one end of the axis across the energy
window. See [research note 7](research-notes.md#7-why-energy-averaging-hides-a-directional-signal)
and `isotropy.axial_blind_spot` in the saved results.

## 3. Detector readout

![Event counts rise as a detector loses the ability to identify the start of a track. Angular uncertainty increases the cost further.](../figures/readout_requirements.png)

**Figure 3.** Head–tail efficiency is the probability of reconstructing the
correct sense of a track. Panel (a) compares perfect angles with a 30° angular
width. Panel (b) shows the SHM-to-flow count ratio for widths up to 45°.
The [readout model](physics.md#directional-readout) defines the width per
transverse coordinate. A 30° width gives a mean axis error of about 38°.

| Head–tail efficiency and angular width | SHM events | Flow events |
| --- | ---: | ---: |
| 100%, perfect angles | 26 | 18 |
| 75%, perfect angles | 93 | 52 |
| 50% (axial), perfect angles | 368 | 116 |
| 100%, 30° | 61 | 50 |
| 75%, 30° | 235 | 176 |
| 50% (axial), 30° | 2,366 | 757 |

These are fitted nominal 3σ thresholds with 2,000 trials per event count.
In the SHM, adding a 30° blur raises the signed count from 26 to 61 and the
axial count from 368 to 2,366. Angular precision matters most here when the
detector already struggles to identify the start of the track.

## 4. Annual motion

![The event count varies through 2026. A separate comparison shows how event times help distinguish a halo from its reflection.](../figures/annual_head_tail.png)

**Figure 4.** Both panels use the Asimov approximation. Panel (a) compares
52 snapshots over the year with the accumulated sky map (horizontal lines).
Panel (b) asks a different question. Can the detector distinguish a halo from
its reflection about the annual mean laboratory velocity?

**Seasonal variation.** The June benchmark is close to the maximum laboratory
speed. Combining a year of data in Galactic coordinates raises the SHM estimate
from 26.8 to 29.7 signed events and from 372 to 502 axial events. These increases
are 11% and 35%. For the shifted model the corresponding increases are 8% and 25%.

**Distinguishing opposite winds.** For the SHM and its reflection, the 3σ
comparison takes an estimated 8 signed events on the benchmark day. Over a year
it takes 1,948 axial events with times, or 1,368 with times and energies in eight
bins. Using times and energies alone raises the estimate to 10,946.

For uniform exposure on a circular orbit, the two time-integrated axial maps
are identical. The modeled orbit leaves a small difference, corresponding to
roughly 10¹² events for the SHM. The reflected halos are mathematical examples.
Between 42% and 60% of their particles exceed the Galactic escape speed.
[Research notes 1–3](research-notes.md) explain the symmetry and compare both halos.

## Scope

The shift preserves rotational symmetry about the wind axis. It leaves out the
simulation's preferred azimuths, anisotropic dispersion and high-speed debris.
Moving the truncation sphere also places about 0.5% of the shifted particles
above the Galactic escape speed. The example illustrates a mechanism whose size
depends on the assumed halo, mass, target and energy window.

The readout model uses energy-independent angular resolution and head–tail
efficiency. The signal-only estimates omit backgrounds, trigger response, energy
resolution and detection efficiency. A discovery forecast would need those inputs.
