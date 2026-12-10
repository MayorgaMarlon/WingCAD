# Frozen grouped velocity audit — 2026-11-07

Run with the WingCAD Python environment:

```powershell
python analysis/flowpanel/sweptwing/audit_grouped_frozen_velocity.py exports/flowpanel/weber/grouped_frozen_velocity_new
```

Verified output: `exports/flowpanel/weber/grouped_frozen_velocity_verified_20261107/report.html`.

This is postprocessing of four saved grouped solves, not a new aerodynamic solve.
It keeps each solution's strengths, targets, direct principal field, mesh, wake,
pressure averaging at the trailing edge and force normalization fixed. It compares
the saved linear and quadratic parent reconstructions, not native triangular
FLOWPanel. Source hashes are checked. Independent direct principal and gradient
exports reproduce the reconstruction files, velocities reproduce raw Bernoulli,
and trailing-edge averaging reproduces saved pressure. Regional and coordinate
contributions reproduce the total force difference to absolute tolerance 1e-12.

## Findings

| Triangles | Linear CD | Quadratic CD | RMS pressure difference |
|---:|---:|---:|---:|
|35136|0.003359050|0.003555952|0.0135011|
|52704|0.003601970|0.003685020|0.0106716|
|79056|0.003725696|0.003721174|0.00948743|
|118584|0.003710392|0.003690149|0.00971103|

First three cases refine span with fixed chord discretization; last refines
chord with fixed span. These are not a uniform refinement series.

At 118584 triangles the net change is -0.0000202433 (-0.546% relative to
linear CD). Absolute regional contributions sum to 0.000186100, 9.19 times
the net change. Tips contribute -0.000100972, root +0.0000598957, leading
edge +0.0000105182, trailing edge +0.0000125145, interior -0.00000219989.
Regions are disjoint, tip/root taking precedence. They are attribution bins,
not regions excluded from force integration.

Tip Cp difference RMS is 0.026766, 0.027039, 0.031647, 0.033183: agreement
of the two reconstructions is not improving there. This is a difference between
approximations, not an error relative to an exact solution. Principal normal
residual at the finest mesh is 2.23e-10 m/s; that only validates the enforced
boundary condition at its collocation points, not the tangential velocity.

## Decision

Do not claim a corrected aerodynamic CD or replace the executable's algorithm
based on this control. Global agreement between reconstructions masks regional
cancellation, and changing linear to quadratic cannot explain the much larger
tutorial gap. Keep all panels and unsmoothed pressures.

The next targeted validation must distinguish the one-sided tip derivative from
the solved tip-strength field using prescribed fields on these actual stencils,
including an edge-sensitive field, before changing stencil/solver behavior.
A proposed correction must improve that independent check and the regional
refinement trend, not merely move integrated CD toward the tutorial value.

Validation completed: py_compile and four headless numerical replays with the
assertions above. No GUI initialized, no production solver or executable changed.
