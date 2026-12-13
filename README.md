# Directional dark matter detection with dm-radon

`dm-radon` is a Python package that predicts which way atomic nuclei would recoil
if struck by dark matter. It uses the Radon transform to calculate a sky map of
recoil rates from an analytic velocity distribution or a sample of simulated
particles.

Earth's motion through the Milky Way makes some recoil directions more likely
than others. In the Standard Halo Model benchmark below, a detector that measures
only the axis of each track would need an estimated 368 signal events to
distinguish this pattern from a uniform sky at nominal 3σ. If it can also tell
which end of the track came first (*head–tail recognition*), the estimate falls
to 26 events.

## A counter-rotating dark matter flow

The [case study](docs/results.md) compares the Standard Halo Model (SHM) with the
same distribution shifted by 75 km/s against Galactic rotation. The shift isolates
one feature seen in a [simulation of the Milky Way and the Large Magellanic Cloud](https://arxiv.org/abs/2606.12535).
Both models are analytic, so the study runs without the simulation data.

![Predicted recoil directions at 1 keV, 5 keV and across the full energy window. The dark region on the left of each sky map becomes more pronounced with the flow.](figures/lmc_flow_maps.png)

*Yellow marks directions with more recoils. The left column shows the SHM, the
middle adds the flow, and the right shows their ratio. Blue in the ratio maps
marks a decrease. In the bottom row the brightest direction has about 16 times
the rate of the faintest for the SHM and 56 times for the shifted halo.*

The table uses the same energy range as the bottom row (0.25–10 keV). The
benchmark assumes a 100 GeV dark matter particle, a 60:40 helium–CF₄ gas mixture
at Gran Sasso on 2 June 2026 and perfect angular resolution.

| Signal events to reject a uniform sky at nominal 3σ | SHM | SHM with flow |
| --- | ---: | ---: |
| Track direction and sense (signed) | 26 | 18 |
| Track axis only (axial) | 368 | 116 |

These are fitted median estimates from signal-only Monte Carlo experiments.
The flow makes the pattern easier to distinguish even though the total rate
falls by 11%. The [exposure estimates and statistical checks](docs/results.md#2-events-to-reject-isotropy)
explain what these numbers mean for an ideal detector. The calculation omits
backgrounds, energy resolution and detection efficiency.

The [mass scan](docs/results.md#why-keep-the-recoil-energy) shows why keeping
the recoil energy matters. Near 23 GeV in the SHM, low- and high-energy tracks
favour different angles. Combining them in one axial map nearly cancels the
pattern. Using the Asimov approximation, the estimate falls from about 14,800
events for a single map to 323 for four energy bins.

## How the calculation works

1. **Predict the recoil rate.** For a given energy, direction and nucleus, the
   [Radon transform](src/dm_radon/radon.py) integrates over the plane of particle
   velocities that can produce that recoil. [Halo models](src/dm_radon/halo.py)
   share an interface, so the [rate calculation](src/dm_radon/rates.py) works
   with analytic distributions and weighted simulation particles alike.
2. **Model what the detector records.** The [readout](src/dm_radon/sky.py)
   pairs opposite directions on an equal-area grid. Axial readout averages
   each pair. The angular smoothing kernel preserves total probability and keeps
   a uniform sky uniform.
3. **Estimate the event count.** A [likelihood-ratio test](src/dm_radon/statistics.py)
   compares simulated directions with a uniform sky. The median significance can
   dip as the event count increases, so the code fits a curve near the threshold.
   For parameter scans it also estimates the count from relative entropy.

One [validation check](docs/validation.md) integrates the directional rate over
the whole sky and compares it with an independent calculation of the energy
spectrum. Across three nuclei and 41 energies, the largest relative difference
was 9.1 × 10⁻⁸. The [physics notes](docs/physics.md) give the equations, units
and coordinate conventions.

## Run the study

Use Python 3.11 or newer in an active virtual environment. The quick run creates
a preview of each figure without changing the saved results.

```bash
git clone https://github.com/nimaronaghi/Radon-transformation-for-DM.git
cd Radon-transformation-for-DM
python -m pip install -e ".[dev,validation]"
dm-radon reproduce --quick --output results/quick
```

Open `results/quick/lmc_flow_maps.png` to inspect the maps. This preview uses
coarser grids and fewer trials. The following commands regenerate the five
figures in PNG and PDF at full resolution and run the tests.

```bash
dm-radon reproduce --output results/full
python -m pytest
```

See [how to compare a run](docs/validation.md#reproducing-the-checks) with the
[saved results](figures/results.json). To reproduce just the table above, run
this Python example with the [benchmark settings](src/dm_radon/studies.py).

```python
from dm_radon import Readout, events_to_reject_isotropy
from dm_radon.studies import Benchmark

study = Benchmark()
for name, halo in [("SHM", study.shm()), ("flow", study.flow_halo())]:
    sky = study.sky_probabilities(halo)
    for readout in [Readout(1.0), Readout(0.5)]:
        observed = readout.apply(sky, study.grid)
        count = events_to_reject_isotropy(
            observed, significance=3, n_realizations=study.n_realizations, seed=study.seed
        )
        print(name, readout.label, count)
```

```text
SHM signed 26
SHM axial 368
flow signed 18
flow axial 116
```

The [executed notebook](examples/tutorial.ipynb) builds the maps step by step
and estimates the thresholds with a smaller Monte Carlo sample. To test the
particle estimator, run
`dm-radon demo --output results/demo` on a synthetic halo or follow the
[velocity file guide](docs/data-format.md) for your own data.

## Research background

The project grew out of research at the University of Alberta on how the Large
Magellanic Cloud affects dark matter searches
([Smith-Orlik, Ronaghi, Bozorgnia et al., 2023](https://arxiv.org/abs/2302.04281)).
The [research notes](docs/research-notes.md) examine which properties of the
velocity distribution can be inferred from recoil tracks.

If you use the package, please cite [dm-radon by Nima Ronaghi](CITATION.cff),
[Gondolo (2002)](https://arxiv.org/abs/hep-ph/0209110) for the Radon transform
and [Reynoso-Cordova, Bozorgnia & Piro (2026)](https://arxiv.org/abs/2606.12535)
for the directional benchmark. Released under the [MIT License](LICENSE).
