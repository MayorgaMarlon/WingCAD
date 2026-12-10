# Curvature control — 2026-10-20

Frozen original meshes c36_s16, c36_s24 and c36_s36 compared with diagnostic
copies with z=0. Cells, vertex IDs, blocked trailing-edge edges and the original
two-ring weighted linear reconstruction are preserved. No aerodynamic solve,
production change or new convergence threshold.

Fields: affine `1+x-0.3y+0.7z` and quadratic `x*x+y*y+z*z`. Exact per-facet surface
gradient is the tangential projection of the analytic ambient derivative, with
the existing -0.5 convention. Upper/lower flat surfaces overlap; these are not
valid replacement aerodynamic geometries.

| Half-span intervals | Affine interior RMS curved | Affine interior RMS flat | Quadratic interior RMS curved | Quadratic interior RMS flat |
|---|---:|---:|---:|---:|
| 16 | 0.00238374 | 2.86e-15 | 0.00118089 | 0.00122032 |
| 24 | 0.00267081 | 2.97e-15 | 0.00104913 | 0.00107894 |
| 36 | 0.00299995 | 3.17e-15 | 0.00086775 | 0.00088243 |

All-panel errors are retained in the audit; none are excluded from an aerodynamic
force calculation, since this experiment calculates no aerodynamic forces.
Tangency and planar affine exactness checks pass. Frozen input hashes are
verified both before and after execution. Python compilation passes.

Interpretation: the planar control reproduces affine fields to roundoff despite
anisotropic triangles; the curved geometry introduces an error not present in
that control. The quadratic test improves with span refinement for both shapes,
so this does not demonstrate that every field or the whole operator diverges.
Chord resolution stays fixed. Flattening also changes geometric weights and
normal-based neighbor eligibility; it does not isolate normals alone. No error
here is directly a Cp or CD error, and no unique aerodynamic cause is proven.

Before any further candidate, require curved-field consistency as well as planar
exactness. Existing ambient-affine and unfolding experiments must be considered
when selecting a method; passing affine tests alone already proved insufficient
in earlier wing-pressure studies. Avoid repeating those changes under new names.

Artifacts: `results/curvature_control/report.html`, `audit.json`, `provenance.json`.
