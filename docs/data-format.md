# Velocity input contract

The `analyze` command accepts an NPZ archive loaded with `allow_pickle=False`. Arrays must be real, finite numeric values. Metadata must be a scalar Unicode string containing a JSON object. This example packages **your existing, correctly identified** velocity array; it does not infer its units, origin, or columns:

```python
import json
import numpy as np

# velocities: shape (N, 3), km/s, already in the laboratory frame,
# with components along the Galactic Cartesian axes.
metadata = {
    "schema_version": 1,
    "velocity_unit": "km/s",
    "frame": "lab",
    "axes": "galactic-cartesian",
    "kind": "simulation",
    "source": "Describe simulation, snapshot, particle selection, and preprocessing",
}
np.savez_compressed("data/velocities.npz", velocities=velocities,
                    metadata=json.dumps(metadata))
```

| Field | Contract |
| --- | --- |
| `velocities` | Nonempty `(N, 3)` array; velocity components only, in km/s |
| `weights` | Optional `(N,)` array, finite and nonnegative, with positive sum; normalized internally |
| `metadata.schema_version` | `1` |
| `metadata.velocity_unit` | `"km/s"` |
| `metadata.frame` | `"lab"` or `"galactic"` |
| `metadata.axes` | `"galactic-cartesian"` |
| `metadata.kind` | `"synthetic"`, `"simulation"`, or `"observational"` |
| `metadata.source` | Nonempty provenance description |

Weights specify the desired velocity probability distribution. For unequal-mass simulation particles, choose weights consistent with the scientific population being represented; an arbitrary tracer selection need not represent the dark-matter density. The software checks mathematical validity, not the scientific appropriateness of that selection.

For Galactic-rest velocities, declare `"frame": "galactic"` and supply `--lab-velocity VX VY VZ`. All components must use the same axes and km/s units. The loader subtracts that vector once, records the input frame and applied vector, and hashes the source archive. A lab-frame file rejects `--lab-velocity`; existing metadata describing earlier preprocessing is preserved. The command does not derive the observer velocity from a date or rotate detector coordinates.

NPY files with unknown columns are deliberately not guessed. Inspect and document the upstream preprocessing before constructing this contract. Unit declarations are trusted assertions that still require scientific verification by the data owner.

## Products

- `sky_maps.npz`: `(energy, latitude, longitude)` Radon arrays, recoil energies, minimum speeds, longitude/latitude centers and edges in radians, flattened unit directions, and per-cell solid angles in sr. Demo runs additionally include the smoothed analytical reference. Values are densities in `(km/s)^-1`, not counts per pixel.
- `sky_maps.pdf`, `.svg`, `.png`: common-scale Mollweide panels; analytical residuals appear only in the demo.
- `validation.npz`, `.csv`, `.pdf`, `.svg`, `.png`: demo-only signed projections and histogram refinement.
- `report.json`: units, conventions, input provenance, parameters, software versions, package-source hashes and generated-file hashes, plus demo error measures.

Use a separate output directory for each analysis. `--overwrite` replaces named generated files but does not delete unrelated files. An analysis cannot overwrite a directory containing old synthetic `validation.*` products, which would otherwise mislabel unrelated results. Keep restricted data and derived outputs under the ignored `data/` and `results/` directories.

## From Python

The same particles can enter the rate and statistics machinery directly. Wrap
Galactic-rest-frame velocities in a `ParticleHalo` and pass it wherever a halo model is
expected:

```python
import dm_radon as dr

halo = dr.ParticleHalo(velocities_galactic_km_s, weights=None, bandwidth=25.0)
rate = dr.energy_integrated_rate((0.25, 10.0), dr.sky_grid(96, 48)["directions"], halo=halo,
                                 target=dr.HE_CF4, dark_matter=dr.DarkMatter(100.0),
                                 lab_velocity=dr.lab_velocity("2026-06-02T12:00"))
```

The kernel bandwidth regularizes the estimate; repeat the analysis for several bandwidths and
sample sizes before interpreting features (see [validation](validation.md)).
