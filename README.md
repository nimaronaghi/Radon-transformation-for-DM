# Directional dark-matter sky maps

[![Scientific validation](https://github.com/nimaronaghi/Radon-transformation-for-DM/actions/workflows/tests.yml/badge.svg)](https://github.com/nimaronaghi/Radon-transformation-for-DM/actions/workflows/tests.yml)

How does a feature in a three-dimensional dark-matter velocity distribution appear in nuclear recoil directions? This project evaluates the velocity-space **Radon transform**, maps its energy dependence on the sky, and checks numerical estimates against analytical solutions.

The public demonstration uses a seeded, synthetic Gaussian halo + stream mixture. It is a numerical methods example, not an observational result or a detector sensitivity forecast. The original University of Alberta project data remain subject to institutional restrictions and are not distributed here.

![Synthetic directional recoil maps and analytical residuals](examples/showcase/sky_maps.png)

**Figure 1.** Left: Gaussian-regularized Radon estimates from 16,000 synthetic velocities at recoil energies of 5, 20, and 40 keV. Right: residuals from the analytical mixture with the same smoothing, divided by its peak at each energy. The left panels share an absolute scale; the right panels share a symmetric scale. Galactic recoil longitude increases to the left. The stream produces a ring that narrows with increasing recoil energy. See [figure captions and parameters](docs/figures.md).

## Run locally

Python 3.11 or later; NumPy and Matplotlib are the runtime dependencies. No Colab, Drive mount, SciPy, or external data is needed for the demo.

```bash
git clone https://github.com/nimaronaghi/Radon-transformation-for-DM.git
cd Radon-transformation-for-DM
python -m venv .venv
```

Activate with `.venv\Scripts\Activate.ps1` in PowerShell, or `source .venv/bin/activate` on macOS/Linux. Then:

```bash
python -m pip install -e ".[dev]"
python -m pytest
dm-radon demo --output results/demo
```

Windows also supports running `.venv\Scripts\python.exe -m dm_radon demo --output results/demo` without activation. For the optional walkthrough, install `".[notebook]"`, launch Jupyter Lab, and open [rt.ipynb](rt.ipynb).

The command writes sky maps and numerical validation figures in **PDF, SVG, and 300 dpi PNG**, coordinate-bearing NPZ arrays, a histogram convergence CSV, and a JSON report with parameters, versions, source hashes, and output hashes. Existing nonempty output directories require `--overwrite`. Keep analysis and demo outputs in separate folders.

Reproduce the committed showcase:

```bash
dm-radon demo --seed 2026 --samples 16000 --nlon 144 --nlat 72 --output examples/showcase --overwrite
```

The [recorded report](examples/showcase/report.json) identifies the environment used. Numerical outputs should agree within floating-point tolerance across compatible environments; figure bytes can differ with fonts, library versions, and PDF timestamps.

## Physics and numerical scope

The code computes

$$\widehat f(w,\widehat{\mathbf q})=\int f(\mathbf v)\,\delta(\mathbf v\cdot\widehat{\mathbf q}-w)\,d^3\mathbf v,$$

with laboratory velocities in km/s, a unit **nuclear recoil** direction, and output in $(\mathrm{km\,s^{-1}})^{-1}$. Elastic recoil energy sets the plane offset through

$$v_{\min}=c\sqrt{\frac{m_N E_R\,10^{-6}}{2\mu^2}},\qquad \mu=\frac{m_\chi m_N}{m_\chi+m_N},$$

when energy is in keV and masses in GeV/$c^2$. The conventions follow [Gondolo (2002), Eqs. 18, 19, 23, and 34](https://arxiv.org/abs/hep-ph/0209110).

- **Particle estimator:** normalized weighted Gaussian kernels, with independent particle and direction chunks to bound temporary memory.
- **Histogram estimator:** probability masses at actual cell centers; a documented midpoint approximation tested as bins are refined.
- **Analytical reference:** anisotropic Gaussian projections, including the same kernel width when comparing against particles.
- **Coordinate contract:** explicit units, Galactic Cartesian axes, and observer velocity when converting from the Galactic rest frame. Already-lab-frame input cannot be boosted twice.

These are velocity projections. Cross sections, local density, nuclear form factors, detector response, annual modulation, and recoil backgrounds are not implemented. A kernel width is numerical regularization, not experimental angular resolution. The demo Gaussians are untruncated and use illustrative parameters, not a fitted Standard Halo Model. [Methods and limitations](docs/methods.md) explain the assumptions.

## Validation

The [scientific audit dated 7 October 2026](docs/scientific-audit.md) checks additional physical identities, connects the implementation to recent literature, and states the conditions required for real-data interpretation.

![Projection and histogram refinement checks](examples/showcase/validation.png)

The tests check physical identities and independent reference cases: elastic kinematics, normalization over signed offsets, inverse-speed units, boost sign, rotation invariance, weighted particles, nonuniform histogram volumes, refinement, and saved-map coordinate ordering. Integration tests cover the input schema, provenance, figure exports, and failure cases. CI is configured for Linux and Windows on Python 3.11-3.13.

For the committed synthetic example, the map RMS discrepancy is about **0.5-0.9% of the analytical peak**, including sampling noise. This is not a pointwise relative-error bound. Increasing histogram resolution from 8 to 64 bins per axis reduces its RMS difference from the particle estimator from about 7.4% to 0.15% of the particle peak. These measurements describe this fixed example, not universal error guarantees.

## Analyze your own velocities

Use a local NPZ containing `velocities` with shape `(N, 3)`, optional nonnegative `weights`, and scalar JSON `metadata`. See the complete [input contract](docs/data-format.md); units and frames are required, never inferred from a filename.

```bash
dm-radon analyze data/velocities.npz --output results/my-analysis
# For metadata declaring Galactic-rest velocities:
dm-radon analyze data/galactic.npz --lab-velocity 11 232 7 --output results/my-analysis
```

The second command's observer velocity is an example. Supply the vector appropriate to your data and epoch. `data/` and `results/` are ignored by Git; the checked-in showcase is synthetic only.

## Repository guide

| Location | Purpose |
| --- | --- |
| `src/dm_radon/core.py` | Kinematics, directions, analytical and numerical transforms |
| `src/dm_radon/data.py` | Input validation, frame conversion, seeded synthetic model |
| `src/dm_radon/pipeline.py` | Sky coordinates, products, numerical diagnostics, provenance |
| `src/dm_radon/plotting.py` | Paper-style sky maps and validation figures |
| `tests/` | Physics and end-to-end regression tests |
| `rt.ipynb` | Short local walkthrough using the tested package |
| `docs/` | Methods, input schema, figure captions, and original-notebook audit |

The figure layout takes inspiration from [O'Hare & Green (2014), Fig. 1](https://arxiv.org/abs/1410.2749). Our panels use different, explicitly synthetic parameters and fixed energies; they do not reproduce that paper's energy-integrated predictions.

Contributions: [CONTRIBUTING.md](CONTRIBUTING.md). License: [MIT](LICENSE).
