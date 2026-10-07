# Methods and limitations

## Quantity and conventions

For a normalized three-dimensional velocity probability density, the Radon transform integrates that density over a plane with signed offset `w` and unit normal `q`. Its integral over all signed offsets is one for any fixed direction. The transform has inverse-speed units, even though the original velocity density has inverse-speed-cubed units.

For elastic, nonrelativistic WIMP-nucleus scattering, the relevant offset is `v_min`. We use the kinematics and transform conventions of [Gondolo (2002), Eqs. 18-19](https://arxiv.org/abs/hep-ph/0209110). The public API accepts recoil energy in keV, masses in GeV/c², and returns km/s. Zero energy is permitted; negative energies and nonpositive masses are rejected. The target mass is a nuclear mass, not an atomic mass number. The default 26.16 GeV/c² is a silicon-like approximation, not an isotopic mixture calculation.

Axes are Galactic Cartesian: +x toward `(l,b)=(0°,0°)`, +y toward `(90°,0°)`, and +z toward the north Galactic pole. Directions describe the momentum of the recoiling nucleus, not the sky direction from which a particle arrived. Velocities are laboratory-frame components in those axes, not detector-fixed axes. The nonrelativistic boost is `v_lab = v_gal - V_lab`; equivalently, the Galactic transform is evaluated at `w + V_lab·q` (Gondolo, Eq. 23). Applying both shifts would be incorrect.

## Particle estimator

Each velocity contributes a one-dimensional Gaussian centered on its dot product with the recoil direction. Nonnegative sample weights are normalized to unit sum. The kernel standard deviation `h` has units km/s. Consequently each projected kernel has integral one, and their weighted sum has the correct normalization automatically.

This procedure estimates the transform convolved with a Gaussian in signed offset. It does **not** evaluate the unsmoothed Dirac distribution of a finite particle list. At fixed sample count, reducing `h` trades smoothing bias for larger sampling fluctuations. An h=25 km/s calculation should be compared with an analytical model smoothed by that same h, not just with an unsmoothed curve.

The computation loops over independent blocks of particles and directions and over offsets. Its kernel workspace scales as `chunk_size * direction_chunk_size`, independent of the number of offsets. Inputs, normalized weights, and the final output still occupy memory. The NPZ loader loads the full particle input; this is not an out-of-core data pipeline.

## Histogram approximation

`histogram_radon` collects probability mass in 3D cells and places each mass at the actual midpoint of its edges before applying the Gaussian kernel. Using probability masses already accounts for cell volume. Nonuniform bins are supported. Specified edges must include every sample, including the upper boundary, to avoid silently discarding probability.

This is a midpoint approximation, not an exact plane/voxel intersection integral. Cell widths should be small compared with h; the convergence example varies bins while holding particles and h fixed. Histogram storage grows cubically when the same bin count is used for all axes. Rotation invariance is exact for the particle estimator, but a finite axis-aligned histogram introduces orientation-dependent discretization error.

## Analytical checks and error measures

The angular integral obeys `integral fhat_h(w,q) dOmega = 2*pi*eta_h(abs(w))`, rather than a unit sky normalization. Independent sphere quadrature checks this against an erf expression. With Gaussian kernels, eta_h belongs to the 3D smoothed velocity distribution; it is not the unsmoothed empirical inverse-speed sum. Smoothing also adds tails outside original finite velocity support, so kernel leakage near an escape-speed boundary requires a bandwidth study.

A Gaussian with mean `mu` and covariance `Sigma` projects to a one-dimensional Gaussian with mean `q·mu` and variance `qᵀ Sigma q` (Gondolo, Eq. 34). Gaussian regularization adds `h²` to that variance. Linearity gives the mixture reference.

The demo compares all sky cells with that smoothed reference. Cells have equal solid angle, so the reported cellwise RMS is an angular RMS quadrature estimate. Each energy's RMS is divided by the reference's largest sampled sky value. Near-zero map tails therefore cannot blow up the metric, but it must not be called a pointwise relative error. The residual map uses the same per-energy peak convention. The pipeline rejects analytical comparisons that entirely underflow to zero at a requested energy.

The histogram plot compares binned and direct estimates of the **same particles**, using 48 directions and signed offsets 0, 150, and 300 km/s. Its RMS is divided by one peak across that whole comparison array. It measures midpoint discretization, not sampling error or physical model fidelity. The projection integral uses a finite signed interval documented in the report; it is not a normalization over the recoil sky.

## Sky sampling and display

The grid is uniform in longitude and sine of latitude; each cell has solid angle `4*pi/(nlon*nlat)`. Values are evaluated at cell midpoints, rather than integrated over each angular cell. Saved NPZ products include centers, edges, directions, and solid angles.

The Mollweide abscissa uses `-l` so longitude increases to the left, with l=0 at the center. There is one array ordering from calculation through export and plotting. Matplotlib performs the sky projection; no inverse-projection pixel filtering discards coordinate relationships. PDFs rasterize the colored map meshes while retaining vector axes and searchable text.

## Scientific scope

The ordinary velocity Radon transform is not sufficient for every velocity-dependent interaction. Transverse transforms or other moments can be needed. The [2026 scientific audit](scientific-audit.md) relates this scope to recent methods and uncertainty studies.

The synthetic mixture has no escape-speed truncation. Its stream fraction, means, dispersions, and observer velocity are illustrative and stored in the report. It is not a fitted Galactic model, a claim of a detected stream, or a reproduction of an institutional analysis.

No absolute event rates are reported. Connecting the velocity transform to an experiment additionally requires interaction normalization, nuclear physics, detector response and exposure. The package does not model inelastic scattering, time-dependent boosts, detector-fixed rotations, or statistical inference. Those are future scientific extensions requiring separate validation.
