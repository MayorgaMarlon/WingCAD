# Fixed physical points and FLOWPanel comparison — 2026-10-21

Completed prescribed smooth and actual-strength evaluations on the same 2322
physical points for c36_s16, c36_s24, c36_s36. All target distances to containing
facet planes are below 1.8e-16 m. Original medium-mesh velocity is reproduced
within 1e-7 m/s. No aerodynamic re-solve or production change.

## Critical limitation discovered by the edge audit

1154 targets lie within 1e-8 m of fine-mesh panel edges (minimum zero), versus
zero targets in the coarse and medium meshes. Constant strengths cancel internal
edges, so the previous constant control did not reveal this obstruction.
Nonconstant strengths leave edge filaments; point evaluation there is singular
or regularization-dependent. Therefore the fine-pair raw Cp RMS 1.22907 must
NOT be treated as a reliable physical convergence metric or aerodynamic error.
The raw records are retained, not clipped or silently filtered.

A further fixed-surface test requires points verified to stay away from edges
on ALL meshes, chosen geometrically before examining velocities. Such a test
would still need to distinguish local field reconstruction from whole-wing
force convergence. The current fixed-point diagnostic is not validated for
the fine mesh and does not replace the original convergence criteria.

## Global comparison (original forces, unchanged)

| Case | Panels | CL | CD inviscid | CL difference vs reference | CD difference |
|---|---:|---:|---:|---:|---:|
| WingCAD c36_s16 | 4608 | 0.25394966 | 0.00506591 | -6.485% | -23.219% |
| WingCAD c36_s24 | 6912 | 0.25569713 | 0.00503278 | -5.842% | -23.722% |
| WingCAD c36_s36 | 10368 | 0.25405416 | 0.00332672 | -6.447% | -49.579% |
| FLOWPanel reproduced tutorial | 2880 | 0.27156078 | 0.00659790 | — | — |

The user-supplied tutorial rounds to CL 0.272, CD 0.0066. Reference is the
previously reproduced local case, not newly simulated today. Same nominal
geometry and flow parameters; reference uses its own geometry/mesh/native
pressure, WingCAD independent CAD and LS reconstruction. Neither comparison
is proof of an exact solution. No convergence established.

Artifacts: results/fixed_points_control/report.html, coefficients.png,
fixed_changes.png, audit.json, edge_audit.json. The fixed_changes figure is a
diagnostic with the above singular-edge limitation, not a validated result.
Source hashes, compilation and medium-point replay checks passed.
