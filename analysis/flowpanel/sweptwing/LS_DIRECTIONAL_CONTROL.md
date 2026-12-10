# Connected least-squares directional refinement

Completed 2026-10-20. This diagnostic changes mesh resolution, not the production
pressure algorithm. No GUI or VTK runtime is initialized.

## Controlled inputs

Independent WingCAD RAE101 CAD; span 2.4892 m, chord 0.49784 m, sweep 45 degrees;
30 m/s, 4.2 degrees, density 1.225 kg/m3. Open tips, connected root,
mirrored-shortest triangular panels, bounded arc contour spacing, uniform span,
two-ring least-squares pressure reconstruction and the existing rigid wake.
Reference FLOWPanel nodes are not used.

Prepared cases in `exports/flowpanel/weber/uniform_span_cross` were solved without
overwriting existing outputs. Shared central case: `uniform_span_arc/medium`.
Here c denotes intervals per profile side; s denotes intervals per half-span.

| Case | Panels | CL | CD inviscid |
|---|---:|---:|---:|
| c24_s24 | 4608 | 0.249542185 | 0.003655771 |
| c36_s24 | 6912 | 0.255697131 | 0.005032776 |
| c54_s24 | 10368 | 0.259323063 | 0.005724695 |
| c36_s16 | 4608 | 0.253949657 | 0.005065906 |
| c36_s36 | 10368 | 0.254054159 | 0.003326717 |

## Last directional refinement

| Direction | Signed CL change | Signed CD change | Raw Cp RMS | Cp p95 |
|---|---:|---:|---:|---:|
| Chord 36 to 54, span 24 | +1.4181% | +13.7482% | 0.0191176 | 0.0416030 |
| Span 24 to 36, chord 36 | -0.6425% | -33.8990% | 0.0271513 | 0.0512776 |

All four refinement pairs fail the unchanged combined criteria. Even the first
span pair, whose CL and CD changes are below 1%, fails the local pressure checks.
No convergence is established. Refining both directions can partially cancel
their opposing effects; a small integrated change alone is insufficient.

The largest signed regional CD change in both final pairs is in the middle
chord/interior span (x/c and absolute eta both 0.05 to 0.95): +0.000694284
for chord refinement and -0.001734385 for span refinement. The respective total
CD changes are +0.000691918 and -0.001706059. Contributions are signed and can
cancel, so an individual region can exceed the net change. This evidence does
not support treating only wing tips or edge strips as the cause.

## Validation and interpretation

The report checks saved full-surface forces against CL/CD, exact conservative
polygon partition of forces, all common sampling points covered, CAD-distance
tolerance, wake segment counts, normal residuals, and common physical settings.
It verifies the exact midpoint Bernoulli decomposition into changes associated
with principal and gradient velocities. Contributions may cancel and are not
independent errors against an exact solution. Their final span-refinement RMS
values are 0.0695092 and 0.0672876; neither term can be dismissed.

Cp metrics retain original constant-panel values on the established common
grid. Heatmap colors alone saturate at +/-0.1, explicitly labeled; metrics do not.
Inputs are SHA256-recorded in `results/ls_directional_control/audit.json`.
Two conservative-partition unit tests, Python compilation and diff checks pass.

Reproduce the report:

```powershell
& 'C:/Users/PERSONAL/miniconda3/envs/wingcad/python.exe' analysis/flowpanel/sweptwing/audit_directional_control.py --method least_squares
```

Next targeted investigation: examine the two triangle orientations in the
middle-chord/interior-span region under span refinement, separating potential,
principal velocity and reconstructed gradient on identical evaluation locations.
Any proposed correction must pass manufactured-field checks and these same
directional sequences before becoming a production change. This study has not
yet proved a specific reconstruction defect or validated a remedy.
