# Audit of the original notebook

The original notebook remains available in Git history at commit `650d930`. The current notebook calls the tested package and runs without institutional data.

| Original behavior | Consequence | Correction |
| --- | --- | --- |
| Ten `linspace` edges, but ten loop iterations per axis | Histogram has only nine bins; out-of-bounds access | Bin counts and centers derive from histogram edges |
| Widths computed independently from edge construction | Incorrect cell-center locations | Use actual adjacent edges |
| Histogram density summed without cell volumes | Incorrect normalization and dimensions | Integrate probability masses using normalized kernels |
| Recoil threshold proportional to energy to the 3/2 power | Incorrect elastic-scattering kinematics | Implement the square-root energy dependence, reduced mass, and keV-to-GeV conversion |
| 2D Radon equation used to explain a 3D velocity transform | Mismatched mathematical definition | Document the plane integral in 3D velocity space |
| Transform described as an event rate without interaction factors | Unsupported physical interpretation | Label outputs as inverse-speed velocity projections |
| Fixed Drive path and unavailable institutional input | No reproducible public execution | Seeded synthetic model, local CLI, explicit input schema |
| Flat values saved after inverse-Mollweide filtering | Coordinates and array structure lost | Save center/edge coordinates, directions, and shaped maps |
| No plotting cell | README promised an output that was not produced | Generate inspectable PDF, SVG, and PNG figures |
| Standard-library `math` listed as a pip dependency | Invalid installation requirement | Declare only runtime package dependencies |

The new validation suite checks physical invariants and analytical references, not agreement with the original incorrect outputs. It cannot certify the interpretation of the unavailable institutional data.
