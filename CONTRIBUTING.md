# Contributing

Create a branch, install with `python -m pip install -e ".[dev,validation]"`, and run
`ruff check src tests` and `python -m pytest` before opening a pull request. CI runs the
same checks on Linux, Windows and macOS for Python 3.11–3.14, plus two end-to-end smoke
runs:

```bash
dm-radon demo --samples 500 --nlon 24 --nlat 12 --output results/smoke-demo
dm-radon reproduce --quick --output results/smoke-reproduce
```

## Scientific standards

- **State units and frames.** Velocities are km/s along Galactic Cartesian axes, masses
  GeV/c², energies keV. Say whether a velocity is Galactic-rest-frame or laboratory-frame.
- **Test against physics, not against previous output.** Every numerical change needs an
  independent check: an analytic limit, an exact identity (see `tests/test_identities.py`),
  a conservation law, or an external reference such as the JPL ephemeris.
- **Keep error sources separate.** Kernel smoothing bias, histogram discretization, sky
  pixelization and Monte Carlo noise answer different questions; report them separately.
- **Report numbers honestly.** Event counts from `dm_radon.statistics` are median
  expectations for a stated benchmark, not detector forecasts or discovery claims.

## Figures and results

Committed figures in `figures/` are produced only by `dm-radon reproduce --output figures`.
When a change affects them, regenerate the whole set and update `docs/results.md` from
`figures/results.json` in the same pull request. Figure tests reject overlapping or
clipped text; inspect the PDF and PNG exports as well.

## Data

Never commit restricted simulation particles or results derived from them without the
data owner's permission. Public examples and test fixtures must be synthetic or
explicitly redistributable. Keep local inputs under the ignored `data/` directory and
generated research outputs under `results/`.
