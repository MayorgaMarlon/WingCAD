# Supplemental pressure reconstruction at common points

This diagnostic reconstructs saved Cp with a local affine fit in nondimensional
(x/c, 2y/b). It evaluates the unchanged 121 by 25 fixed interior points separately
on each right-half surface. It never changes solved strengths, velocities,
panel pressures, forces, GUI plots or the original convergence verdict.

Two initial stencil sizes (8 and 16 neighbors) quantify reconstruction sensitivity.
Coordinates are locally scaled and the weighted fit uses SVD least squares.
If nearest neighbors are collinear, the stencil expands geometrically up to 256
neighbors; rank must be three and condition below 1e6. Expansion counts, actual
maximum stencil sizes and condition numbers are reported. Every evaluation
point must remain inside the centroid convex hull: none was extrapolated.

The initial SciPy/Qhull hull call failed natively in this environment. Hull
membership now uses an independent monotone-chain convex polygon calculation;
no dependency installation or system configuration change was made.

Tests cover exact affine reproduction, decreasing quadratic-field error under
refinement, rejection of collinear data and expansion of a collinear nearest
row. Affine reproduction was also checked on all six actual meshes at all sample
points. Actual-mesh quadratic error and stencil diagnostics are retained in JSON.

## Results and limits

For `chord_resolved`, last-pair raw Cp RMS is 0.017638; reconstructed values are
0.014616 (initial 8 neighbors) and 0.012784 (initial 16). Their fine-mesh mutual
RMS difference is 0.004831. These are different field representations and must
not be called an aerodynamic accuracy improvement. In particular, local fitting
can attenuate cell-scale variation. The original raw test remains required.

For `uniform_span_arc`, reconstructed last-pair RMS is 0.018254 and 0.017332,
but the first pair is 0.023092 and 0.022098. Neighbor-count sensitivity in the
fine mesh remains 0.005720. Full convergence is not established in either family.

This supplements the earlier manufactured-field finding that common-point raw
Cp comparison includes representation effects. It does not prove how much of
actual pressure variation is solver error. The next priority remains integrated
force stability, which is unaffected by section plotting and this reconstruction.
No reference data are fitted or overlaid.

[Tables and diagnostics](results/reconstructed_refinement/report.html)

```text
python -m unittest analysis.flowpanel.sweptwing.test_reconstructed_sampling
python analysis/flowpanel/sweptwing/audit_reconstructed_refinement.py
```
