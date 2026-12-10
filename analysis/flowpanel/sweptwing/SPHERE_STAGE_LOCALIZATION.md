# Frozen sphere stage localization — 2026-11-04

No numerical solver or aerodynamic results were changed. The three existing
closed-sphere solutions were replayed. Input geometry hashes, independent
quadratic-gradient reproduction and total-velocity reproduction are asserted.

Analytic convention: unit sphere, freestream e_x, exterior velocity
1.5*(e_x-rhat_x*rhat), zero interior total velocity. The corresponding
kernel strength is -1.5*rhat_x (area-zero gauge), principal total velocity
is the mean of the two surface limits, and the exterior correction is
-0.5*grad_s(gamma). The analytic potential is the classical sphere solution:
https://web.mit.edu/fluids-modules/www/potential_flows/LecturesHTML/lec1011/node35.html

The exact algebraic error decomposition is:
1. Numerical principal minus analytic principal.
2. Projection of analytic gradient into facet tangent plane minus analytic gradient.
3. Actual quadratic fit of analytic sampled strengths minus that projected gradient.
4. Actual quadratic fit of solved strengths minus fit of analytic sampled strengths.

Their vectors sum to the total velocity error to 1e-12. These are not
independent causal percentages: errors can cancel. The principal term still
combines solved-strength, faceted-geometry and kernel-discretization effects.
Projection measures only one geometric effect; radial mapping also enters
the reference samples. Intermediate replaced fields are diagnostic, not
new solutions of the boundary equations.

At 2,208 triangles, baseline Cp RMS=0.0714040. Replacing only:
- principal with analytic principal: Cp RMS=0.0310192;
- normal-projection error: Cp RMS=0.0713166;
- analytic-sample reconstruction error: Cp RMS=0.0769342;
- solved-strength effect in gradient: Cp RMS=0.0492634.

Principal velocity error RMS=0.0218626 U; strength-effect gradient RMS=
0.0135075 U; analytic-sample reconstruction RMS=0.00220542 U. The principal
replacement is also the largest improvement at the two coarser levels.
The polar region |rhat_z|>0.9 contains 7.60% of area and 27.37% of squared
Cp error, so caps alone do not account for the full discrepancy.

Decision: prioritize the principal-field evaluation/strength pathway, not
further tuning of the quadratic pressure fit or normal projection. This
does not prove a kernel implementation bug or explain the wing CD gap.
Further discrimination would require evaluating analytic prescribed strengths
with the same kernel and surface targets (without solving), separating
strength-solution error from field-discretization error.

Reproduce:
```
python analysis/flowpanel/sweptwing/localize_parent_sphere.py exports/flowpanel/weber/parent_sphere_verified_20261104 exports/flowpanel/weber/parent_sphere_report_20261104 NEW_OUTPUT
```

Results: exports/flowpanel/weber/parent_sphere_localization_20261104/report.html
