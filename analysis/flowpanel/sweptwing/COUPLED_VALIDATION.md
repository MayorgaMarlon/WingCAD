# Joint velocity/pressure and artificial-seam validation

All runs are headless. No production numerical settings or GUI defaults change.
The previous aerodynamic tangent candidate remains rejected.

## Completed planar test

`test_tangent_gradient.jl` now completes all eight tests: affine derivative and
constant-offset invariance on three rotated planar meshes, plus decreasing
quadratic error. Quadratic RMS is .040685758, .017701850, .008134306 for 8, 16,
32 intervals. Two test-script syntax issues were fixed (dot syntax, and `3e1`
being parsed as scientific notation instead of vector multiplication). The
earlier usage-limit block no longer prevented execution. This is independent
derivative evidence, not wing convergence.

## Full-chain analytic sphere

`validate_coupled_sphere.jl` solves each sphere once (80, 320, 1280, 5120
triangles), then compares four gradient reconstructions with exactly the same
solved Gamma and principal velocity. Exact unit-sphere surface velocity is
1.5 (e_x - rhat_x rhat), evaluated at the radial direction of each centroid.
Cp=1-|U|². The existing sphere acceptance limit is retained: monotonically
decreasing Cp RMS and finest RMS below .05. Velocity vector RMS is additionally
reported without inventing an acceptance threshold after seeing results.

| Reconstruction | Finest velocity RMS | Finest Cp RMS |
|---|---:|---:|
| Native | .022272 | .041953 |
| Least squares | .012472 | .030732 |
| Constant corrected | .022272 | .041953 |
| Tangent corrected | .013970 | .032453 |

All four pass this smooth-sphere Cp check. The LS results reproduce the previous
sphere validation to relative tolerance 1e-7. The finest native constant-field
response is about 7.1e-15: the open-corner consistency problem is absent here.
This control does not validate open wing edges or prove which wing term is wrong.

## Isolated connectivity change

`validate_sphere_seam.jl` partitions the existing sphere triangles by centroid
y sign. Nodes are reindexed locally but coordinates, triangles, normals,
control points, solved Gamma and principal velocity are unchanged. Each panel
is assigned exactly once; normals and control points are checked to 1e-12.
Only neighbour availability for derivative reconstruction changes. No split
geometry flow solve is performed.

At 5120 panels, native Cp RMS rises from .041953 to .056073; in the fixed
|rhat_y|<.15 seam band, it rises from .030681 to .103846. LS global RMS changes
from .030732 to .030907. The native split cases also decrease in error under
refinement (global .172249, .099017, .056073), so this is not evidence of
divergence. It is evidence that an artificial loss of neighbours can degrade
finite-mesh pressure accuracy and invalidate the fine-mesh .05 check.

Completed wing-specific check: compare disconnected and welded root-neighbour
topologies while preserving the same saved wing triangles, strengths, principal
velocity, normals and TE correction groups. Establish a disconnected replay
identity first. The wing root is a crease, unlike the smooth sphere seam;
do not infer the correct wing boundary treatment from this sphere alone.

All six disconnected identities passed. Welding removes the extreme root Cp
spikes but does not pass wing pressure refinement criteria; see
[root control results](ROOT_CONNECTIVITY_CONTROL.md).

[Graphs, all mesh resolutions and seam tables](results/sphere_coupled_validation/report.html).

Reproduce using new output destinations:

```text
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/test_tangent_gradient.jl
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/validate_coupled_sphere.jl exports/flowpanel/weber/sphere_coupled_validation
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/validate_sphere_seam.jl exports/flowpanel/weber/sphere_seam_validation.toml
python analysis/flowpanel/sweptwing/report_coupled_sphere.py
```
