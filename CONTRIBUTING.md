# Contributing

Create a branch, install `python -m pip install -e ".[dev]"`, and run `python -m pytest` before submitting a pull request. CI runs on Linux and Windows. Use `dm-radon demo --samples 500 --nlon 24 --nlat 12 --output results/smoke` for a quick end-to-end check.

For numerical changes, explain units, frame conventions, and the relevant physical invariant or independent analytical comparison. Keep smoothing bias, histogram discretization, and particle sampling noise separate. Do not describe a Radon transform as a fully normalized detector event rate.

For figure changes, regenerate the showcase, inspect PDF and PNG exports, and update the captions and report together. Preserve common scales across comparable panels. Report example-specific accuracy honestly.

Never include restricted institutional particle data or its derived scientific results without permission from the data owner. Public examples and test fixtures must be synthetic or explicitly redistributable. Keep local data under the ignored `data/` directory and generated research outputs under `results/`.
