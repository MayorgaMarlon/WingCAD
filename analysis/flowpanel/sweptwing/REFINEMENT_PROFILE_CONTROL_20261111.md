# Tutorial refinement and fixed-mesh profile substitution — completed 2026-11-11

Report: `exports/flowpanel/weber/refinement_profile_final_20261111/report.html`.
Machine-readable results and source hashes: `audit.json` in the same directory.

## Requested checks

1. Native tutorial 10×60 (14,400 triangles) and 18×60 (25,920 triangles) solved.
   10×60 is not finer in both directions than the existing 18×36 (15,552).
   18×60 retains the latter chord resolution and refines span only.
2. Continuous CAD B-spline and native FITPACK RAE101 contours compared at common
   x/c. FITPACK evaluation reproduced actual native interior mesh coordinates
   within 1.13e-12 mm. No airfoil data were fitted to aerodynamic coefficients.
3. The native contour was rediscretized at the existing CAD x/y stations, including
   the native shared upper-LE/lower-TE convention, and the grouped solve completed.
   Connectivity, x/y, conditions, panel count and solver source hash matched the
   baseline. z, normals and aerodynamic coefficients were allowed to change.

| Case | Triangles | CL pressure | CD pressure | CL wake | CD Trefftz |
|---|---:|---:|---:|---:|---:|
|Tutorial 18×36|15552|0.271427046|0.005928589|0.275839419|0.005391761|
|Tutorial 10×60|14400|0.285227062|0.007701006|0.285886432|0.005809879|
|Tutorial 18×60|25920|0.276614560|0.006495034|0.278552546|0.005527917|
|CAD grouped c122_s36 cosine|35136|0.256547458|0.003515454|0.262447501|0.004790644|
|Same grouped mesh, native contour|35136|0.256224463|0.003414361|0.262298711|0.004785449|

Pressure in both grouped rows uses the same linear reconstruction, NOT the
quadratic reconstruction reported in other studies. All primary comparisons
above use wake lift and the same raw midpoint Trefftz estimator.

Tutorial span refinement changes wake CL +0.98359%, Trefftz CD +2.52525%, and
raw circulation relative L2 1.51387%. It does not demonstrate convergence or
approach to 0.262. The contour substitution changes wake CL -0.05669%, Trefftz
CD -0.10846%, and raw circulation relative L2 0.05720%. Thus contour difference
does not explain the dominant inter-route gap in these tests. The residual
cause is not uniquely localized by this experiment.

## Continuous geometry

Maximum vertical separation at equal x/c: approximately 1.228149 mm at
x/c=0.001330873, found by 4001-point sampling and local extremum optimization.
This is not a Hausdorff distance or a rigorous global error bound.

Maximum thickness: CAD 59.771391 mm at x/c=0.3092101; native contour 59.742977 mm
at x/c=0.3066974. Both have TE x=497.84 mm. CAD TE z is effectively zero. The
independent native spline endpoints have upper z=-0.000138094 mm and lower
z=+0.000138094 mm; its periodic mesh uses the lower TE point as the shared node.

## Verification and limits

Headless only. No QApplication/VTK GUI launched. Existing results preserved.
In-place LU is the previously verified native-equation memory-saving solver.
Grouped kernel cancellation, reflected velocities, planar normals and boundary
residual assertions passed inside the solver. Source hashes and same-topology
checks passed in the report. No coefficient rescaling or pressure clipping.
No production solver, executable, commit or push changed by this study.

Scripts: `run_reference_refinement.jl`, `audit_contour_swap.py`,
`solve_parent_panels.jl`, `report_refinement_profile.py`.

Fresh-path reproduction:

```text
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/run_reference_refinement.jl NEW_NATIVE_10_60 10 60
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/run_reference_refinement.jl NEW_NATIVE_18_60 18 60
python analysis/flowpanel/sweptwing/audit_contour_swap.py NEW_CONTOUR
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_parent_panels.jl NEW_CONTOUR/tutorial_profile NEW_SWAPPED_SOLVE
```

The report script uses the explicit saved study directories; edit those paths
to summarize a newly reproduced run instead of the preserved runs.
