# Results: directional signatures of a counter-rotating dark-matter flow

Reynoso-Cordova, Bozorgnia & Piro (2026, [arXiv:2606.12535](https://arxiv.org/abs/2606.12535))
simulated directional recoil signals in an Auriga Milky Way analogue hosting an LMC analogue.
They found that the LMC makes the recoil sky more anisotropic and traced the effect mainly to
a non-zero mean azimuthal velocity of local dark matter, whose distribution peaks at
u_φ ≈ +75 km/s (counter-rotating). Their calculation assumed perfect recoil directions, a single
date and one simulated halo.

The studies below isolate that mechanism in a controlled model, the Standard Halo Model
(SHM) translated by a bulk flow, and ask what it means for a directional detector:

1. How does a counter-rotating bulk flow change the recoil sky?
2. How many events does it take to reject isotropy, and how does that scale with the flow
   speed and the particle mass?
3. Does the advantage survive imperfect head–tail recognition and finite angular resolution?
4. What changes over a year, and what can Earth's motion add to sense-blind data?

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
| Sky grid and statistics | 4,608 equal-area cells; Monte Carlo thresholds fitted to median significances from 4,000 pseudo-experiments per event count (2,000 in scans) |

The flow raises the effective wind speed |**V**_lab − **u**_b| from 248 to 323 km/s. Event
counts depend only on the *shape* of the recoil distribution. Exposures also depend on the
total rate, which the flow lowers by 11%: at σ_p = 10⁻⁴⁸ cm² the window collects 0.00254
(SHM) and 0.00227 (flow) events per tonne-year.

## 1. A counter-rotating flow sharpens the recoil sky

![Directional recoil maps](../figures/lmc_flow_maps.png)

**Figure 1.** Directional recoil rate in Galactic
coordinates (Mollweide projection, $`l=0^\circ`$ at the centre and increasing to the left,
graticule every $`30^\circ`$) for the SHM (left), the SHM with a counter-rotating bulk flow
$`u_\phi = 75\ \mathrm{km\,s^{-1}}`$ (centre) and their ratio on a logarithmic scale (right), for
$`m_\chi = 100`$ GeV on He:CF$`_4`$ at LNGS on 2 June 2026. Rows: the differential rate at
$`E_R = 1`$ keV and $`E_R = 5`$ keV, and the rate integrated over $`0.25`$–$`10`$ keV,
$`\mathrm{d}R/\mathrm{d}\Omega`$. Each row is normalized to its SHM maximum; panel (a) marks
three longitudes. The cross marks
$`-\hat{\mathbf V}_{\mathrm{lab}}`$; recoils avoid the opposite direction, from which the wind
arrives (the constellation Cygnus).

At low energies the recoils form the well-known ring around −**V**_lab (Bozorgnia, Gelmini &
Gondolo 2012): the maximum lies where v_min + q̂·**V**_lab = 0. The flow does not raise the
ring's peak, which is fixed by the dispersion, but it widens the ring and suppresses recoils
in the hemisphere facing the direction of motion: their share of the energy-integrated rate
falls from 26.5% to 23.6%, and at 5 keV the rate there drops by up to a factor of 4. Elsewhere
it rises by at most 7%. The energy-integrated contrast between the brightest and faintest
directions grows from 16 (SHM) to 56 (flow); the mean recoil direction stays within 1.4° of
−**V**_lab.

## 2. Events to reject isotropy

| Readout | SHM | Counter-rotating flow | Fewer events | Less exposure |
| --- | ---: | ---: | ---: | ---: |
| Signed recoils, 3σ | 26 | 18 | 1.45× | 1.29× |
| Signed recoils, 5σ | 73 | 52 | 1.43× | 1.28× |
| Axial recoils (no head–tail), 3σ | 368 | 116 | 3.18× | 2.84× |
| Axial recoils (no head–tail), 5σ | 1,034 | 322 | 3.21× | 2.86× |
| Axial recoils, 30° resolution, 3σ | 2,366 | 757 | 3.13× | 2.79× |

Smallest N at or above the fitted Monte Carlo crossing of the median nominal significance
(fit uncertainties ±0.1–0.2 events for signed and ±0.4–3 for axial readout; the 30° row
uses 2,000 pseudo-experiments, the others 4,000). Ratios use the fitted crossings; the
exposure ratio also includes the flow's 11% lower rate. The Asimov approximation exceeds the
signed counts by 2–6% and agrees with the axial ones to about 1%. Simulated isotropic experiments place the nominal 3σ counts at 2.92σ (SHM) and
2.93σ (flow) for signed readout and at 2.96σ and 3.06σ for axial readout. At
σ_p = 10⁻⁴⁸ cm² the SHM signed requirement corresponds to about 1.0 × 10⁴ tonne-years of
ideal, background-free He:CF₄ exposure; the counts themselves are independent of σ_p.

![Isotropy event counts](../figures/isotropy_events.png)

**Figure 2.** Number of signal events $`N_{3\sigma}`$ needed to reject isotropy at $`3\sigma`$
(median significance). (a) Against the mean azimuthal velocity $`u_\phi`$ of a bulk flow added
to the SHM (bottom axis; $`u_\phi>0`$ is counter-rotation) and the resulting effective wind speed
$`|\mathbf V_{\mathrm{lab}}-\mathbf u_{\mathrm b}|`$ (top axis), for signed (black) and axial
(vermilion) readout; dotted lines mark the SHM and the LMC-like flow. (b) Against $`m_\chi`$ for
the SHM (solid) and the flow (dashed); blue curves keep recoil energies in four logarithmic
bins for axial readout, with a null hypothesis that is isotropic but shares the signal's
energy spectrum. Lines: Asimov approximation; circles: fitted Monte Carlo thresholds from
2,000 pseudo-experiments per event count.

**The effective wind speed sets the cost of rejecting isotropy.** Across the scan in
Fig. 2(a), from a strongly co-rotating flow (wind speed 100 km/s) to a strongly
counter-rotating one (450 km/s), the signed-readout requirement falls tenfold, from 118 to 12
events. Without head–tail recognition it falls about 600-fold, from about 20,000 to 31. For a
slow wind the dipole seen by signed readout is first order in V/σ, while the even multipoles,
all that axial readout sees, are second order; the requirements therefore scale roughly as
V⁻² and V⁻⁴, and the axial one responds far more strongly to the wind speed.

**The gain depends on the benchmark.** At 100 GeV the flow's axial advantage grows with the
recoil-energy window, 2.7×, 3.2× and 8.9× for upper limits of 5, 10 and 20 keV, while the
signed advantage shrinks (1.6×, 1.4×, 1.3×). Between 14 and 17 GeV the flow makes axial
isotropy rejection *harder* (at 15 GeV, 1,169 instead of 1,012 events), because it moves the
feature described next to lower masses. The translated model also places 0.5% of its
particles above the Galactic escape speed.

**Energy-integrated axial maps hide the anisotropy near 23 GeV.** With energy-integrated
maps, the axial requirement peaks at ≈ 14,800 events near $`m_\chi \approx 22.8`$ GeV for the
SHM, against ≈ 370 at 100 GeV. The leading axial anisotropy is the second Legendre moment of
the folded distribution about the wind direction $`\hat{\mathbf w}`$,
$`\langle P_2(\hat{\mathbf q}\cdot\hat{\mathbf w})\rangle`$. At this mass it runs from −0.14 at
0.25 keV (a wide ring) through zero near 4 keV to +0.14 at 10 keV (recoils along the axis),
and the two halves of the window cancel in the integrated map, whose moment vanishes at
22.5 GeV. Keeping recoil energies removes the cancellation:

| Energy bins | 1 | 2 | 4 | 8 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: |
| SHM at 22.8 GeV | 14,776 | 571 | 323 | 281 | 272 |
| Flow at 18.4 GeV | 2,637 | 246 | 145 | 128 | 124 |

(Asimov, axial readout.) The flow moves the feature to 18.4 GeV and lowers it to ≈ 2,600
events. Signed readout has no such gap. See
[research note 7](research-notes.md#7-energy-integrated-axial-maps-hide-the-anisotropy-near-one-mass-new-in-this-work).

## 3. The advantage grows as the readout gets worse

![Readout requirements](../figures/readout_requirements.png)

**Figure 3.** (a) $`N_{3\sigma}`$ against the head–tail efficiency $`\epsilon_{\mathrm{HT}}`$, the
fraction of recoils reconstructed with the correct sense ($`\epsilon_{\mathrm{HT}}=0.5`$ is an
axial detector), for perfect angular reconstruction (black) and a von Mises–Fisher resolution
$`\sigma_\theta = 30^\circ`$ (vermilion), for the SHM (solid) and the flow (dashed); circles:
fitted Monte Carlo thresholds. (b) Asimov event-count ratio
$`N_{3\sigma}^{\mathrm{SHM}}/N_{3\sigma}^{\mathrm{flow}}`$ for angular resolutions $`\sigma_\theta`$ from
$`0^\circ`$ to $`45^\circ`$. $`\sigma_\theta`$ is the von Mises–Fisher width per transverse
coordinate; $`30^\circ`$ corresponds to a mean axis error of $`38^\circ`$ (conversions in
[physics](physics.md#directional-readout)).

| Head–tail efficiency, resolution | SHM | Flow |
| --- | ---: | ---: |
| 100%, perfect angles | 26 | 18 |
| 75%, perfect angles | 93 | 52 |
| 50% (axial), perfect angles | 368 | 116 |
| 100%, 30° | 61 | 50 |
| 75%, 30° | 235 | 176 |
| 50% (axial), 30° | 2,366 | 757 |

Fitted Monte Carlo thresholds, 2,000 pseudo-experiments per event count.

Head–tail recognition is the single most valuable directional capability here: losing it
costs about 14× more events for the SHM and 7× for the flow. Angular resolution matters less
while the sense is known (×2.3 at 30°) but compounds with axial readout (×6.4). The flow's
advantage is largest for the weakest readout: 3.2× fewer events (2.8× less exposure) for an
axial detector, against 1.4× (1.3×) for an ideal one. Fluorine recoils dominate this benchmark
(94% of the rate) and are expected to carry little sense information at these energies; the
CYGNUS study quotes ≈ 55% head–tail recognition for fluorine at 20 keV_r in He:SF₆. Both
readout effects are modelled as energy-independent constants.

## 4. Seasons, and why Earth's motion cannot replace head–tail recognition

![Annual effects](../figures/annual_head_tail.png)

**Figure 4.** (a) $`N_{3\sigma}`$ for an observation centred on each day of 2026 (thick lines,
weekly sampling) and for one year of data accumulated in Galactic coordinates (thin horizontal
lines), for signed (black) and axial (vermilion) readout, SHM (solid) and flow (dashed); the
dotted line marks 2 June. Asimov approximation. (b) Asimov separation
$`Z_{\mathrm A}=\sqrt{2N\,D_{\mathrm{KL}}}`$ with which $`N`$ signal events distinguish the halo
from its mirror image through the annual-mean lab velocity (a wind of the same speed blowing
from the opposite direction), using signed recoil directions on a single day (black), axial
recoils with event times and energies over one year (vermilion, squares), axial recoils with
times only (orange, triangles), or energies and times without directions (blue, circles); SHM
solid, flow dashed. Axial recoils without event times give $`Z_{\mathrm A}\approx 0`$ (off scale).

**Season.** The cost is lowest at the start of June, when the Earth moves fastest through
the halo (|**V**_lab| peaks on 1 June), and highest in December. A year of data smears the
pattern by Earth's ±15 km/s orbital motion and costs 11% more events than a 2 June snapshot
with signed readout (SHM: 29.7 versus 26.8) and 35% more with axial readout (502 versus 372);
for the flow, 8% and 25%. Forecasts made for a single favourable date are optimistic by that
margin.

**Head–tail versus annual motion.** With signed recoil directions, 8 events on a single
day reveal the wind's sense (6 for the flow; Asimov values 7.2 and 5.1 rounded up, which an
exact calibration of the likelihood ratio confirms). Time-integrated axial data are nearly
blind to it: for a circular orbit the halo and its mirror image produce identical axis
distributions over a year (an exact identity, tested), and the real orbit's eccentricity
leaves folded maps that differ by about 10⁻⁵, which would take of order 10¹² events to
detect. Event times break the tie through Earth's orbit, but only weakly: 1,948 events with
times (1,368 adding energies), and 10,946 from the annual modulation of the energy spectrum
alone, without directions. The mirror is a mathematical foil rather than a plausible halo
(42–60% of it exceeds the Galactic escape speed), so these numbers measure what head–tail
information is worth in principle. [Research notes 1–3](research-notes.md) give the
derivations.

## Scope and limitations

* **The flow is a model, not a simulation.** The counter-rotating flow isolates one feature of
  the Auriga Milky Way–LMC halo: the peak of its azimuthal velocity distribution, used here as
  the mean of a translated Maxwellian. Its other structure (anisotropy, the preferred-azimuth
  pattern of the simulated recoil maps, the high-speed LMC debris tail) is absent, the SHM
  dispersion is kept fixed, and the translated truncation sphere puts 0.5% of the particles
  above the Galactic escape speed. The results quantify the mechanism; they are not a
  prediction for the Milky Way.
* **Readout is idealized.** Head–tail efficiency and angular resolution are energy-independent;
  energy resolution, thresholds, efficiencies and backgrounds are not modelled. Event counts
  are signal-only median expectations, not experimental sensitivities.
* **One benchmark.** Different targets, energy windows or masses change the numbers; the
  package computes them directly (see the [tutorial](../examples/tutorial.ipynb)).
* **Statistics.** Counts are isotropy-rejection thresholds with the nominal significance
  convention of Reynoso-Cordova et al. (2026), taken from a smooth fit to Monte Carlo medians
  because the median of a discrete statistic is not monotonic in N. Calibrated on simulated
  isotropic experiments, the 3σ counts correspond to 2.9–3.1σ; 5σ values are not calibrated.
  They are not discovery thresholds, which would require backgrounds.
