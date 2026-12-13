# Making sky maps from velocity samples

`dm-radon analyze` projects a set of particle velocities onto the sky for a chosen
nucleus and recoil energies. The map values are velocity densities in s/km. For
rates in events per tonne-year per steradian, see [the Python example](#from-python).

## Try both reference frames

After [installing the package](../README.md#run-the-study), run this Python example
from the repository root. It saves the same 1,000 synthetic velocities twice, first
in the Galactic rest frame and then as seen by an observer moving through it.

```python
import json
from pathlib import Path

import numpy as np
from dm_radon import MaxwellianHalo

Path("data").mkdir(exist_ok=True)
galactic = MaxwellianHalo.standard().sample(1000, np.random.default_rng(2026))
observer = np.array([11.1, 232.24, 7.25])  # km/s in Galactic Cartesian coordinates

for frame, velocities in [("galactic", galactic), ("lab", galactic - observer)]:
    metadata = {
        "schema_version": 1,
        "velocity_unit": "km/s",
        "frame": frame,
        "axes": "galactic-cartesian",
        "kind": "synthetic",
        "source": "Standard Halo Model, seed 2026",
    }
    np.savez_compressed(
        f"data/example-{frame}.npz", velocities=velocities, metadata=json.dumps(metadata)
    )
```

Run both commands from the same directory. Supply the observer velocity **only for
Galactic-rest input**. The loader subtracts it once and rejects a second subtraction
for lab-frame input.

```bash
dm-radon analyze data/example-galactic.npz --lab-velocity 11.1 232.24 7.25 --output results/galactic
dm-radon analyze data/example-lab.npz --output results/lab
```

The two maps should agree. The reports record different input frames, file hashes
and applied velocities. The following Python check compares every map cell.

```python
import numpy as np

with np.load("results/galactic/sky_maps.npz") as a, np.load("results/lab/sky_maps.npz") as b:
    np.testing.assert_allclose(a["radon_s_per_km"], b["radon_s_per_km"])
    print(a["radon_s_per_km"].shape)  # (3, 72, 144)
```

The dimensions are energy, latitude and longitude. The defaults are a 100 GeV
particle, a 26.16 GeV nucleus and recoil energies of 5, 20 and 40 keV.
See `dm-radon analyze --help` for options.

## Using your own data

The [loader](../src/dm_radon/data.py) reads NPZ archives with `allow_pickle=False`.
Store `metadata` as a single Unicode string containing a JSON object. For simulation
particles, set `kind` to `"simulation"` and describe the snapshot, selection and
preprocessing in `source`. Check the original units, frame and column order first.
The loader trusts those declarations. It cannot infer them from an NPY array, rotate
axes or calculate an observer velocity from a date.

| Field | Format |
| --- | --- |
| `velocities` | Nonempty `(N, 3)` array of finite real velocity components in km/s |
| `weights` | Optional `(N,)` array of finite, nonnegative weights with a positive sum |
| `metadata.schema_version` | `1` |
| `metadata.velocity_unit` | `"km/s"` |
| `metadata.frame` | `"lab"` or `"galactic"` |
| `metadata.axes` | `"galactic-cartesian"` as defined in [Frames and units](physics.md#frames-and-units) |
| `metadata.kind` | `"synthetic"`, `"simulation"` or `"observational"` |
| `metadata.source` | Nonempty provenance description |

Without weights each particle contributes equally. For unequal-mass particles, choose
weights that represent the desired population. The loader normalizes them to sum to
one. The choice of tracers and weights determines which distribution the map represents.

## Output files

| File | Contents |
| --- | --- |
| `sky_maps.npz` | Radon densities, recoil energies, minimum speeds, grid centres and edges in radians, flattened unit directions and cell solid angles in steradians |
| `sky_maps.png`, `.pdf`, `.svg` | Mollweide sky maps with a common colour scale |
| `report.json` | Units, conventions, input provenance, parameters, software versions and hashes of package sources and generated files |

The [synthetic demo](validation.md#numerical-estimators-for-simulation-particles)
also saves the smoothed analytic reference, residual maps and error measures.
Its `validation.npz` contains the signed projection and histogram comparison.
The demo also exports the histogram errors as CSV and both plots in the same
formats as the sky maps.

Use a separate output directory for each run. For `demo` and `analyze`, `--overwrite`
replaces named products and leaves unrelated files alone. An analysis refuses a
directory containing old synthetic `validation.*` products, even with `--overwrite`.
Keep restricted inputs and derived outputs in the ignored `data/` and `results/`
directories.

## From Python

`ParticleHalo` expects Galactic-rest velocities. Continuing the first Python example,
this computes the rate for a mixture of helium and CF₄, integrated over 0.25–10 keV.
It uses the same observer velocity and a coarser grid.

```python
import dm_radon as dr

halo = dr.ParticleHalo(galactic, bandwidth=25.0)
rate = dr.energy_integrated_rate(
    (0.25, 10.0), dr.sky_grid(24, 12)["directions"],
    halo=halo, target=dr.HE_CF4, dark_matter=dr.DarkMatter(100.0),
    lab_velocity=observer,
)
print(rate.shape)  # (288,) per steradian, one value per direction
```

Here `bandwidth` sets the width of the Gaussian kernel in km/s. Vary it and the
sample size separately before interpreting small features. The [validation
examples](validation.md#numerical-estimators-for-simulation-particles) compare
estimates against an analytic model with the same smoothing.
