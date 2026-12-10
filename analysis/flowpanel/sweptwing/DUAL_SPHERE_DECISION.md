# Sphere mesh correction and decision — 2026-11-05

## What changed

Replaced the latitude mesh with flat polar caps by a closed circumscribed
dual of an icosphere. Every dual polygon lies in a unit-sphere tangent
plane and is divided into planar quadrilaterals, each split into two
triangles. Shared edge midpoints preserve manifold topology. There are no
special polar caps. The mesh generator checks planarity, outward winding,
opposite shared-edge orientation, two owners per edge and zero net area vector.

The assembly, constant-strength gauge, solve, linear-gradient and output
block in validate_dual_sphere.jl was copied unchanged from
validate_parent_sphere.jl and compared verbatim. Quadratic pressure is
replayed with the same reconstruct_parent_surface.py implementation. No
wing settings, kernel parameters, executable or production defaults changed.

## Results

| Triangles | Velocity RMS / U | Cp area RMS | Maximum Cp error |
|---|---:|---:|---:|
| 480 | 0.189354 | 0.0822355 | 0.175501 |
| 1920 | 0.0963118 | 0.0527497 | 0.120502 |
| 7680 | 0.0490428 | 0.0334407 | 0.118911 |

All three use the quadratic fit with zero linear fallbacks. An initial
120-triangle diagnostic triggered 60 fallbacks and is retained separately;
it is excluded from this like-order series, not deleted.

The original global criteria (Cp RMS decreasing, final Cp RMS <0.05,
velocity RMS <0.05 U) are met. The velocity margin is small. Local maximum
error decreases but nearly plateaus on the final pair: this is NOT evidence
of uniform/asymptotic convergence. Maximum normal residual is 1.14e-11.
The direct principal replay and independent pressure/force reconstruction pass.

For context, the old 9024-triangle latitude/cap sphere gave Cp RMS 0.0396397,
maximum Cp error 0.464683 and velocity RMS 0.0152651 U. The new mesh has
much smaller maximum Cp error and modestly smaller Cp RMS, but WORSE
velocity RMS. These are different geometry discretizations, not identical
meshes, and the new mesh is not superior in every metric.

## Decision

Retain the no-cap sphere mesh as an additional validation fixture. It
removes the growing polar-cap maximum observed in the old fixture and
meets the stated global gate without changing the solver. This is a useful
validated mesh improvement, NOT a correction of the wing CD discrepancy,
nor proof that the grouped method is accurate for lifting open surfaces
and wakes. Do not tune or replace the wing solver based on this result.
The nearly flat maximum-error trend remains a limitation.

## Reproduction and artifacts

```
python analysis/flowpanel/sweptwing/prepare_dual_sphere.py NEW_MESHES 1 2 3
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/validate_dual_sphere.jl NEW_MESHES NEW_SOLVED 1 2 3
python analysis/flowpanel/sweptwing/report_parent_sphere.py NEW_SOLVED NEW_REPORT
```

Completed report:
exports/flowpanel/weber/dual_sphere_final_report_20261105/report.html

Inputs are kept in dual_sphere_mesh_20261105 and
dual_sphere_fine_mesh_20261105; solved fields in dual_sphere_verified_20261105
and dual_sphere_fine_solved_20261105. The series directory contains copies
of levels 1–3 retaining original audited absolute input paths and hashes.
The first driver attempt had a malformed division character and produced
no valid solution; it is excluded.
