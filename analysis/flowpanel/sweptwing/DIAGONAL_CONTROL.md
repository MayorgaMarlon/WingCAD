# Re-solved diagonal control

This experiment starts from `uniform_span_arc`, with 3,072, 6,912 and 15,552
triangles. It is a separate mesh family from the GUI 6,144-panel case and is
not presented as a replacement of that saved result.

Each pair of triangles spans one planar CAD surface quadrilateral. The alternate
diagonal is used while keeping every node byte-for-byte identical. Preparation
rejects nonplanar patches, checks vector area and total area, and verifies full
left/right reflection symmetry. Thus it changes the discretization and control
point locations, not the underlying piecewise-planar surface.

The potential is solved again for each mesh. All cases retain the original
two-ring linear least-squares gradient, actual geometric wake pairing, paired
TE pressure averaging, connected root, open tips, uniform span intervals and
bounded arc-length contour distribution. Speed, AoA, density and CAD source
are unchanged. No experimental gradient or pressure smoothing is introduced.

Three preparation regression tests passed: diagonal reversal, rejection of a
warped quad, and winding preservation on a rotated plane. Solver no-flow and
sampled linear-system residual checks remain enabled. `compare_ordered.py`
checks force integration and the original fixed-domain refinement criteria.

Same-resolution comparisons distinguish sensitivity to triangulation from mesh
count sensitivity. A closer match to the tutorial is not an acceptance criterion.

## Completed result: alternative rejected

All three fresh flow solves and integrity checks completed successfully.
At identical nodes and surface, the alternate-diagonal CD differs from the
original by +6.2344%, +19.8255%, +29.2229% across the three resolutions. Fine CL
differs by +1.4967%. These are differences between discretizations, not known
errors against an exact aerodynamic solution.

The alternate family's last refinement changes CL by 2.4639%, CD by 18.6472%,
with Cp RMS 0.0265897 and p95 0.0499897. Neither pair passes all criteria.
The original family's last CD change was about 10.019%, so the alternative
is rejected, not enabled in the simulator. No averaging between triangulations
or fitting to the reference is justified by these results.

This identifies strong finite-resolution sensitivity to triangle division even
with geometry and pressure formula fixed. It does not isolate the influence
matrix from the gradient reconstruction: changing triangles changes collocation
points, solved strengths and gradient stencils together. The next discriminating
control must check the coupled formulation, rather than assert that a different
diagonal alone cures the problem.

[Tables and unsmoothed pressure curves](results/diagonal_control/report.html)

Reproduce in fresh output destinations:

```text
python analysis/flowpanel/sweptwing/prepare_diagonal_control.py
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_ordered.jl exports/flowpanel/weber/diagonal_control/coarse exports/flowpanel/weber/diagonal_control/medium exports/flowpanel/weber/diagonal_control/fine
python analysis/flowpanel/sweptwing/compare_ordered.py --study exports/flowpanel/weber/diagonal_control
python analysis/flowpanel/sweptwing/audit_diagonal_control.py
```
