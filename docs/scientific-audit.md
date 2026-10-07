# Scientific audit: 7 October 2026

## Assessment

The implementation is consistent with its stated purpose: normalized, Gaussian-regularized velocity Radon transforms and elastic, nonrelativistic recoil kinematics. Independent checks support the units, normalization, frame sign, and recoil-direction convention. This is a scientific-software demonstration, not a dark-matter detection result or a complete detector model.

The audit combined source review, independent analytical expressions, recent primary literature, and visual inspection. It does not validate undocumented preprocessing or establish an astrophysical model.

## Independent checks

| Quantity | Result and meaning |
| --- | --- |
| Elastic threshold | Correct reduced mass, energy conversion, and square-root energy dependence; showcase thresholds are 116.9, 233.8, 330.7 km/s for the specified masses and energies. |
| Signed-offset normalization | Each projection integrates to one and has inverse-speed units. Its integral over the sky is generally **not** one. |
| Observer boost | Subtracting the observer velocity agrees with shifting the Galactic Radon offset by `+V_lab dot q`. |
| Recoil orientation | A cold stream with velocity u peaks on `u dot q = w`; the incoming sky direction is opposite to u. |
| Smoothing | Projected means are preserved and variance increases by h². The reference uses the same kernel as the particle estimator. |
| Angular identity | Independent sphere quadrature recovers `integral fhat_h(w,q) dOmega = 2*pi*eta_h(abs(w))`, including weighted particles and a zero-speed kernel center. |
| Non-Gaussian benchmark | Histogram refinement agrees with an independent erf solution for a uniform velocity distribution. |
| Saved maps | Tests verify cell ordering, beam orientation, and solid angles summing to 4*pi. |

The angular identity is Eq. A12 of [Gondolo (2002)](https://arxiv.org/pdf/hep-ph/0209110). Here eta_h belongs to the **three-dimensional Gaussian-smoothed velocity distribution**, not the unsmoothed empirical particle list. See [test_physical_identities.py](../tests/test_physical_identities.py).

The showcase RMS discrepancies are 0.86%, 0.51%, and 0.74% of each analytical map's peak; maximum cell discrepancies are approximately 3.57%, 2.44%, and 3.26%. These include sampling fluctuations and are not confidence intervals or pointwise relative-error bounds. [report.json](../examples/showcase/report.json) retains machine-readable precision.

## Recent research and scope

[Sassi et al. (2025)](https://arxiv.org/html/2504.19714v2) separate velocity transforms from interaction and detector-response factors and accelerate repeated calculations using Zernike expansions. Our direct particle estimator is a transparent reference method: its cost scales with particles times directions times offsets. Chunking bounds workspace, not arithmetic cost. Their performance claims do not benchmark this repository.

General interactions may require transverse transforms or additional velocity moments. [Herrera (2026)](https://arxiv.org/html/2601.05332v1) examines how interaction and threshold assumptions change velocity sensitivity. A standard Radon map alone cannot represent every interaction or determine experimental sensitivity.

Before scientific application, independently establish selection, weights, units, axes, and frame. Vary bandwidth, sample size, angular resolution, and histogram resolution separately. Gaussian smoothing adds tails beyond original support, including an escape-speed cutoff; numerical leakage is not a physical high-speed population. The convergence examples do not provide universal error bounds.

The untruncated Gaussian mixture is synthetic, with no equilibrium constraint or fitted astrophysical parameters. Interaction normalization, nuclear physics, exposure, response, backgrounds, and inference would be needed for an event rate or significance. The silicon-like mass is not a natural-isotope target mixture.

## Figures and reproduction

PDF, SVG, and PNG exports are checked for clipping, overlapping text, scales, and caption consistency, including short and long panel arrangements. Captions state fixed energies, sample size, smoothing, residual normalization, and synthetic provenance. Graphical quality alone does not validate an astrophysical interpretation.

```bash
python -m pytest -q -W error
dm-radon demo --seed 2026 --samples 16000 --nlon 144 --nlat 72 --output results/audit
```

Source/output hashes identify the calculation. The configured GitHub checks provide cross-platform verification alongside this scientific and visual review.
