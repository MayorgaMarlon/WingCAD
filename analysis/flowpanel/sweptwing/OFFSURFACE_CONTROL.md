# Exterior field and surface approach control

Completed 2026-10-24. Report: `results/offsurface_control/report.html`.

## Frozen experiment

Three independent WingCAD meshes: c36_s16, c36_s24 and c36_s36
(4,608, 6,912 and 10,368 triangular panels). Chord resolution is fixed;
only span resolution changes. The 1,168 common physical surface points
were selected using geometry only, away from edges on all three meshes.
Their outward facet normals agree. Exterior targets lie on these same
normal rays at d/c = 0.1, 0.03, 0.01, 0.003, 0.001, and 0.

Evaluate both prescribed smooth strengths and saved aerodynamic strengths.
There is no new aerodynamic solve, no added surface gradient in the air,
no smoothing, and no change to production pressure or force calculations.
Source mesh and strength hashes pass. All outputs are finite; all six
surface replays agree with the preceding fixed-point control within 1e-8 m/s.

## Measured inter-mesh differences

Vector velocity RMS differences in m/s, not errors against an exact field:

| Exterior distance | Smooth 16→24 | Smooth 24→36 | Actual 16→24 | Actual 24→36 |
|---|---:|---:|---:|---:|
| 49.784 mm | 0.210810 | 0.033888 | 0.188865 | 0.081680 |
| 14.9352 mm | 3.477521 | 1.291689 | 3.000238 | 1.257713 |
| 4.9784 mm | 9.335841 | 3.534933 | 6.308916 | 4.657826 |
| 1.49352 mm | 18.352289 | 6.643530 | 9.914031 | 10.452724 |
| 0.49784 mm | 21.736686 | 7.530178 | 12.647753 | 12.999135 |
| Surface, induced field only | 22.369006 | 7.700542 | 13.706057 | 13.836089 |

## Decision

At fixed exterior distance 0.1c, the successive difference decreases by
84% for prescribed strengths and 57% for actual strengths. Near the surface
(0.003c and closer), the actual-field difference instead increases slightly.
Thus the strong sensitivity is concentrated near the discretized surface;
it is not uniformly present throughout the exterior field. Even the smooth
prescribed strengths show large near-surface differences, so solving for
aerodynamic strengths is not required to produce this sensitivity.

This is useful localization, not a proof of a kernel defect or convergence.
Only span refinement was tested, and prescribed potential strengths do not
provide an analytic exact induced velocity. The surface endpoint excludes
the pressure reconstruction gradient and is not the saved solver Cp.
The exterior field at 0.001c also does not match surface-plus-gradient:
the actual-field RMS discrepancies are 8.73, 10.38 and 9.22 m/s.
These finite distances cannot establish the limiting jump relation.

## Next development gate

Validate exterior velocity and its one-sided surface limit against an
analytic field on a simple geometry using this same evaluation path.
Refine both surface directions at each fixed physical offset before
reducing the offset; separately evaluate the discrete fixed-mesh limit.
Check the strength convention and surface gradient/jump term against that
known solution. Only a correction that passes this control should be
transferred to the wing and its original Cp/CL/CD convergence criteria.
Do not select an arbitrary exterior distance as a production Cp fix.

## Reproduction

Preparation: `python analysis/flowpanel/sweptwing/offsurface_control.py prepare`
(requires a new output directory). Julia evaluation:

```text
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/evaluate_offsurface.jl exports/flowpanel/weber/shared_mode_span exports/flowpanel/weber/offsurface_control exports/flowpanel/weber/clear_fixed_points_control
```

Optional trailing case names evaluate only those cases. The interrupted
fine-case attempt is preserved as `c36_s36_interrupted`; it is excluded.
Report: `python analysis/flowpanel/sweptwing/offsurface_control.py report`
(requires a new report directory).
