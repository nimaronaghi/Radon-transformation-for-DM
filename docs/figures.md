# Figure captions and design

These figures borrow the compact, repeated Mollweide panel arrangement used in [O'Hare & Green (2014), Fig. 1](https://arxiv.org/abs/1410.2749). They use our own synthetic model and fixed recoil energies, rather than that paper's energy bins or its physical parameter set. Color maps use a sequential scale for a nonnegative density and a symmetric diverging scale for signed residuals. Axes, labels, and captions carry the scientific meaning without decorative banners.

## Figure 1: Directional Radon estimates

Reference-comparison canvases are 7.2 inches wide; single-column analysis canvases are 3.6 inches wide. Height is `1.8 * number_of_energies + 1.4` inches (6.8 inches for the showcase). Fixed physical header margins keep the provenance and column labels separated for all supported one-to-six-row layouts. PDF, SVG, and PNG use the same canvas rather than independent tight crops.

Display-only latitude subdivision follows the curved Mollweide boundary more closely. Each original cell's value is repeated exactly; no data smoothing or additional scientific sampling is introduced. Numerical arrays and their angular integrals are unchanged.

`examples/showcase/sky_maps.pdf` (also SVG and PNG).

**Caption.** Gaussian-regularized velocity Radon transform of a synthetic two-component distribution for a dark-matter mass of 100 GeV/c² and a silicon-like nuclear mass of 26.16 GeV/c². Rows show fixed recoil energies of 5, 20, and 40 keV, corresponding to minimum speeds of approximately 116.9, 233.8, and 330.7 km/s. Left panels use 16,000 equally weighted particles, seed 2026, kernel width h=25 km/s, and a 144-by-72 equal-solid-angle grid. Right panels show the particle-minus-analytical residual as a percentage of the analytical peak at each energy, with the analytical model smoothed by the same kernel. Longitude increases to the left; directions denote nuclear recoil momentum. Common scales are used within each column. The plotted transform is not a detector event rate.

The mixture has weights 0.85 and 0.15, one-dimensional dispersions 150 and 30 km/s, and Galactic-rest means `(0,0,0)` and `(200,80,-250)` km/s. Subtracting the illustrative observer velocity `(11,232,7)` km/s gives the lab-frame means stored in the report. Both components are untruncated Gaussians. Parameters are illustrative and have not been inferred from observations.

The ring is a kinematic feature: particles with stream mean velocity u contribute most strongly near `u·q = v_min`. For a narrow stream and `v_min < |u|`, this condition is a cone of recoil directions. As energy raises v_min toward |u|, its opening angle decreases. Finite dispersion and numerical smoothing broaden the ring. The residual panels mainly show finite-sample fluctuations, not evidence for a physical residual component.

## Figure 2: Projection and numerical refinement

The validation canvas is 7.2 by 2.8 inches. Export tests verify dimensions, text bounding boxes, and absence of overlap. PDF rendering is also inspected visually; automated bounds checks alone cannot establish visual quality.

`examples/showcase/validation.pdf` (also SVG and PNG).

**Caption.** (a) Radon projection along the laboratory-frame stream mean direction, evaluated over signed plane offsets. The unsmoothed analytical mixture is dotted gray; the same mixture convolved with the numerical kernel is solid black; the particle estimate is dashed orange. Their separation distinguishes regularization bias from sampling discrepancy. (b) Histogram midpoint estimates with 8, 16, 32, and 64 bins per velocity axis, compared with the direct estimator for identical particles and h=25 km/s. The RMS uses 48 equal-solid-angle directions and offsets 0, 150, and 300 km/s, normalized by the largest direct-estimator value in that comparison. This fixed realization demonstrates refinement; it does not establish a universal convergence rate.

PDF and SVG retain vector typography and axes; sky meshes are rasterized to keep files compact. PNGs are exported at 300 dpi. Text and equations use the bundled Matplotlib STIX fonts; no external LaTeX installation is needed. A target journal may require different dimensions, fonts, or export settings.
