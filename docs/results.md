# Results: directional signatures of a counter-rotating dark-matter flow

Reynoso-Cordova, Bozorgnia & Piro (2026, [arXiv:2606.12535](https://arxiv.org/abs/2606.12535))
simulated directional recoil signals in an Auriga Milky Way analogue hosting an LMC analogue.
They found that the LMC makes the recoil sky more anisotropic and traced the effect mainly to
a non-zero mean azimuthal velocity of local dark matter, whose distribution peaks at
u_φ ≈ +75 km/s (counter-rotating). Their calculation assumed perfect recoil directions, a single
date and one simulated halo.

The studies below isolate that mechanism with transparent, public models and ask what it
means for a real directional detector:

1. How does a counter-rotating bulk flow change the recoil sky?
2. How many events does it take to reject isotropy, and how does that scale with the flow
   speed and the particle mass?
3. Does the advantage survive imperfect head–tail recognition and finite angular resolution?
4. What changes over a year, and can Earth's motion substitute for head–tail recognition?

All numbers come from [`figures/results.json`](../figures/results.json), produced by
`dm-radon reproduce --output figures`.

## Benchmark

| Setting | Value |
| --- | --- |
| Particle | m_χ = 100 GeV, spin-independent, σ_p = 10⁻⁴⁸ cm², ρ = 0.3 GeV cm⁻³ |
| Target | He:CF₄ 60:40 by volume at 1 atm (CYGNO-like); mass fractions He 0.064, C 0.128, F 0.808 |
| Recoil energies | 0.25–10 keV, energy-integrated sky maps |
| Site and date | LNGS (42.45° N, 13.57° E), 2 June 2026 12:00 UTC; \|**V**_lab\| = 248.1 km/s |
| SHM | v₀ = 220 km/s (σ = 155.6 km/s), v_esc = 544 km/s |
| Counter-rotating flow | the same SHM moving with u_φ = +75 km/s, **u**_b = (0, −75, 0) km/s |
| Sky grid and statistics | 4,608 equal-area cells; 4,000 pseudo-experiments per Monte Carlo count (2,000 in scans) |

The flow raises the effective wind speed |**V**_lab − **u**_b| from 248 to 323 km/s. Its
normalization is irrelevant here: all event counts depend only on the *shape* of the recoil
distribution.

## 1. A counter-rotating flow sharpens the recoil sky

![Directional recoil maps](../figures/lmc_flow_maps.png)

**Figure 1.** Directional recoil rate $`\mathrm{d}^2R/\mathrm{d}E_R\,\mathrm{d}\Omega`$ in Galactic
coordinates (Mollweide projection, $`l=0^\circ`$ at the centre and increasing to the left,
graticule every $`30^\circ`$) for the SHM (left), the SHM with a counter-rotating bulk flow
$`u_\phi = 75\ \mathrm{km\,s^{-1}}`$ (centre) and their ratio (right), for $`m_\chi = 100`$ GeV on
He:CF$`_4`$ at LNGS on 2 June 2026. Rows: $`E_R = 1`$ keV, $`E_R = 5`$ keV and the rate integrated
over $`0.25`$–$`10`$ keV. Each row is normalized to its SHM maximum. The cross marks
$`-\hat{\mathbf V}_{\mathrm{lab}}`$; recoils avoid the opposite direction, from which the wind
arrives (the constellation Cygnus).

At low energies the recoils form the well-known ring around −**V**_lab (Bozorgnia, Gelmini &
Gondolo 2012): the maximum lies where v_min + q̂·**V**_lab = 0. The flow does not raise the
ring's peak, which is fixed by the dispersion, but it empties the forward hemisphere and
widens the ring. The energy-integrated contrast between the brightest and faintest directions
rises from 16 (SHM) to 56 (flow). The mean recoil direction stays within 1.4° of −**V**_lab.

## 2. Events to reject isotropy

| Readout | SHM | Counter-rotating flow | Reduction |
| --- | ---: | ---: | ---: |
| Signed recoils, 3σ | 26 | 18 | 1.4× |
| Signed recoils, 5σ | 73 | 52 | 1.4× |
| Axial recoils (no head–tail), 3σ | 371 | 115 | 3.2× |
| Axial recoils (no head–tail), 5σ | 1,036 | 322 | 3.2× |
| Axial recoils, 30° resolution, 3σ | 2,368 | 752 | 3.1× |

Monte Carlo medians; the Asimov approximation agrees to within 5% for every entry.

![Isotropy event counts](../figures/isotropy_events.png)

**Figure 2.** Number of signal events $`N_{3\sigma}`$ needed to reject isotropy at $`3\sigma`$
(median significance). (a) Against the mean azimuthal velocity $`u_\phi`$ of a bulk flow added
to the SHM (bottom axis; $`u_\phi>0`$ is counter-rotation) and the resulting effective wind speed
$`|\mathbf V_{\mathrm{lab}}-\mathbf u_{\mathrm b}|`$ (top axis), for signed (black) and axial
(vermilion) readout; dotted lines mark the SHM and the LMC-like flow. (b) Against $`m_\chi`$ for
the SHM (solid) and the flow (dashed). Lines: Asimov approximation; circles: Monte Carlo with
2,000 pseudo-experiments.

**The effective wind speed sets the cost of discovery.** Across the scan in Fig. 2(a), from
a strongly co-rotating flow (wind speed 100 km/s) to a strongly counter-rotating one
(450 km/s), the signed-readout requirement falls tenfold, from 118 to 12 events. Without
head–tail recognition it falls by a factor of 600, from about 20,000 to 31. An axial detector
can only see the even part of the recoil distribution, a quadrupole whose contrast grows
roughly like exp(V²/2σ²) at low energies. The dipole, which only signed readout can see,
grows much more slowly.

**An axial blind spot.** For axial readout, the requirement peaks at ≈ 14,800 events near
$`m_\chi \approx 22.8`$ GeV for the SHM, against ≈ 370 at 100 GeV. There the recoil ring sits
near the angle where the second Legendre moment of the folded distribution,
$`\langle P_2(\hat{\mathbf q}\cdot\hat{\mathbf w})\rangle`$, changes sign (at 22.5 GeV), and the
sky looks almost isotropic to a sense-blind detector. The flow moves the blind spot to
≈ 18.4 GeV and lowers it to ≈ 2,600 events. Signed readout has no gap. See [research note 7](research-notes.md#7-axial-detectors-have-a-mass-blind-spot-new-in-this-work).

## 3. The advantage grows as the readout gets worse

![Readout requirements](../figures/readout_requirements.png)

**Figure 3.** (a) $`N_{3\sigma}`$ against the head–tail efficiency $`\epsilon_{\mathrm{HT}}`$, the
fraction of recoils reconstructed with the correct sense ($`\epsilon_{\mathrm{HT}}=0.5`$ is an
axial detector), for perfect angular reconstruction (black) and a von Mises–Fisher resolution
$`\sigma_\theta = 30^\circ`$ (vermilion), for the SHM (solid) and the flow (dashed); circles:
Monte Carlo. (b) Ratio $`N_{3\sigma}^{\mathrm{SHM}}/N_{3\sigma}^{\mathrm{flow}}`$ for angular
resolutions $`\sigma_\theta`$ from $`0^\circ`$ to $`45^\circ`$.

| Head–tail efficiency, resolution | SHM | Flow |
| --- | ---: | ---: |
| 100%, perfect angles | 25 | 18 |
| 75%, perfect angles | 92 | 53 |
| 50% (axial), perfect angles | 370 | 115 |
| 100%, 30° | 61 | 51 |
| 75%, 30° | 235 | 174 |
| 50% (axial), 30° | 2,368 | 752 |

Monte Carlo, 2,000 pseudo-experiments each; counts can differ by one event from the
4,000-experiment values in Section 2.

Head–tail recognition is the single most valuable directional capability: losing it costs
about 14× more events for the SHM and 6× for the flow. Angular resolution matters less while
the sense is known (×2.4 at 30°) but compounds with axial readout (×6.4). The counter-rotating
flow helps most precisely where detectors are weakest: low-energy fluorine recoils, which
dominate this benchmark, are nearly sense-blind (the CYGNUS study reports ≈ 55% head–tail
recognition for fluorine at 20 keV_r). For such a detector the LMC-like flow cuts the required
exposure by about a factor of three; for an ideal one, by 1.4.

## 4. Seasons, and why Earth's motion cannot replace head–tail recognition

![Annual effects](../figures/annual_head_tail.png)

**Figure 4.** (a) $`N_{3\sigma}`$ for an observation centred on each day of 2026 (thick lines,
weekly sampling) and for one year of data accumulated in Galactic coordinates (thin horizontal
lines), for signed (black) and axial (vermilion) readout, SHM (solid) and flow (dashed); the
dotted line marks 2 June. (b) Expected significance $`Z=\sqrt{2N\,D_{\mathrm{KL}}}`$ with which
$`N`$ signal events distinguish the halo from its mirror image through the annual-mean lab
velocity (a wind of the same speed blowing from the opposite direction), using signed recoils
on a single day (black), axial recoils with event times and energies over one year
(vermilion), axial recoils with times only (orange), or energies and times without directions
(blue); SHM solid, flow dashed. Axial recoils without event times give $`Z = 0`$.

**Season.** The cost is lowest around 2 June, when the Earth moves fastest through the halo,
and highest in December. A year of data smears the pattern by Earth's ±15 km/s orbital motion
and costs 11% more events than a 2 June snapshot with signed readout (SHM: 29.7 versus 26.8)
and 35% more with axial readout (502 versus 372). Forecasts made for a single favourable
date are optimistic by that margin.

**Head–tail versus annual motion.** With signed recoils, 7 events reveal the wind's sense
(5 for the flow). Axial recoils cannot reveal it at all from time-integrated data: the halo
and its mirror image produce identical axis distributions over a year, exactly for a circular
orbit (verified in the tests) and to one part in 10¹¹ for the real one. Event times break the tie through Earth's orbit, but only weakly:
1,947 events with times (1,367 adding energies), and 10,946 from the annual modulation of
the energy spectrum alone, without directions. Annual motion is not a substitute for
head–tail recognition. [Research notes 1–3](research-notes.md) give the derivations and an
estimate for more flexible halo alternatives.

## Scope and limitations

* **The flow is a model, not a simulation.** The counter-rotating flow isolates one feature of
  the Auriga Milky Way–LMC halo: the peak of its azimuthal velocity distribution. Its other
  structure (anisotropy, the high-speed LMC debris tail) is absent, and the SHM dispersion is
  kept fixed. The results quantify the mechanism; they are not a prediction for the Milky Way.
* **Readout is idealized.** Head–tail efficiency and angular resolution are energy-independent;
  energy resolution, thresholds, efficiencies and backgrounds are not modelled. Event counts
  are signal-only median expectations, not experimental sensitivities.
* **One benchmark.** Different targets, energy windows or masses change the numbers; the
  package computes them directly (see the [tutorial](../examples/tutorial.ipynb)).
* **Statistics.** Counts are the smallest N whose median significance reaches the target, as
  in Reynoso-Cordova et al. (2026). They carry a Monte Carlo uncertainty of a few per cent.
