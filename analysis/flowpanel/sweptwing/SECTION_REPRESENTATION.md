# Section representation control

Exact manufactured scalars were sampled at the centroids of the saved 6,144
triangles and passed through the same section extraction. For the scalar
f=2y/b, the exact fixed-span section is constant, but assigning alternating
triangle-centroid values to section midpoints produces 94 direction reversals
in each displayed upper-surface section. Maximum differences from the exact
section are 0.006802 at eta 0.041 and 0.031772 at eta 0.163. For f=x/c there
are no direction reversals; maximum errors are 0.004275 and 0.008555.

These are manufactured scalar errors, not estimates of actual Cp error.
They demonstrate that zigzags alone do not identify a solver defect: constant
cell representation of span-varying fields also produces them. They do not
explain away the measured CL/CD sensitivity, nor establish how much of the
actual pressure oscillation is representation versus numerical solution error.

`plot_run.py` now draws each raw constant Cp over its actual cut interval.
It no longer invents linear ramps between segment midpoints. Discontinuities
and all Cp values are retained; no smoothing, clipping or interpolation is
applied. `pressure_cells.csv` records cell IDs, interval bounds, requested eta,
actual centroid eta and chord coordinate. Existing `pressure.csv` columns remain
compatible. The original plot was preserved in the diagnostic output directory.

The GUI validation run's plot artifacts were regenerated headlessly. Saved
VTK, coefficients, mesh, and integrated forces were unchanged. This is a
representation correction, not an aerodynamic convergence correction.

Six targeted tests passed, including preserving unequal adjacent Cp values
without connecting ramps; compilation and the plot generator's force and load
conservation checks also passed.

[Manufactured field plots](results/section_sampling/report.html)
