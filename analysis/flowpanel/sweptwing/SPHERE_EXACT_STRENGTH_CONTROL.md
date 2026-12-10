# Exact-strength sphere control — 2026-11-04

Completed on all three existing meshes, without solving again or changing
geometry, targets, kernel settings or the saved quadratic pressure gradient.
The solved-strength principal replay agrees with the saved field within
1e-10. Analytic strengths are -1.5*rhat_x sampled at projected parent centers,
with zero area-weighted mean, repeated on each constituent triangle.

| Triangles | Principal RMS, solved | Principal RMS, analytic strengths | Cp RMS, solved | Cp RMS, analytic strengths |
|---|---:|---:|---:|---:|
| 224 | 0.0693452 | 0.0765514 | 0.148088 | 0.169846 |
| 960 | 0.0325622 | 0.0421481 | 0.0963682 | 0.106117 |
| 2208 | 0.0218626 | 0.0290921 | 0.0714040 | 0.0772797 |

Velocity errors are normalized by U=1; Cp uses the identical saved gradient.
Analytic-strength fields are diagnostic substitutions, not solutions of the
faceted-body boundary equations. Thus their normal residual need not vanish.

## Decision

Supplying exact sphere strength samples does NOT remove the principal-field
error. The larger residual component is in the representation/evaluation
path: faceted geometry, sample mapping, piecewise-constant strength and
surface evaluation. This is evidence against blaming the linear solve alone,
not proof of a kernel implementation error. Both measured field errors
decrease with refinement; these results do not establish nonconvergence.

At 2208 triangles, the representation residual RMS is 0.0290921 U and the
effect of replacing solved strengths is 0.0134434 U. Their vector sum is
the original error; the squared-error cross term is negative (-0.000549101),
so the solved strengths partly compensate the representation discrepancy.
Do not add these magnitudes or describe them as causal percentages.

Next corrective development should target the grouped constant-panel field
representation/evaluation, while keeping the pressure reconstruction fixed;
further adjustment of the linear solve or tuning wing CD is not supported
by this control. The particular representation mechanism remains unresolved.
No production defaults or executable were changed.

Reproduce:
```
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/evaluate_sphere_exact_strength.jl exports/flowpanel/weber/parent_sphere_verified_20261104 NEW_FIELDS
python analysis/flowpanel/sweptwing/report_sphere_exact_strength.py exports/flowpanel/weber/parent_sphere_verified_20261104 exports/flowpanel/weber/parent_sphere_report_20261104 NEW_FIELDS NEW_REPORT
```

Artifacts: exports/flowpanel/weber/sphere_exact_strength_report_20261104/report.html
and audit.json. Geometry hashes, analytic-strength samples, direct replay,
saved Cp replay and the exact vector/squared-error decomposition were checked.
