# Geometry and node-distribution isolation — 2026-11-10

Seven new headless solves were completed. No production solver, geometry builder,
GUI defaults or saved results were overwritten. This is diagnostic evidence,
not a correction promoted to production or a convergence claim.

## Why the reference route matches

The application reference route executes the installed original tutorial with
its native geometry and numerical method. It only disables previews and packages
results. The independent CAD route changes geometry sampling, topology and,
for the grouped studies, collocation/unknowns and pressure reconstruction.
Matching reference execution validates that route; it does not validate the
independent grouped solver. The previously saved stage-identity control passed.

## New geometry-only control

`prepare_profile_swap.py` reads the native saved tutorial mesh and retains x/y,
node order and panel count. It intersects the actual OpenCascade CAD with a
section plane and evaluates its upper/lower curves at each x, replacing only z.
Normals naturally change with the geometry. Both variants use `solve_ordered.jl`
with native triangular reconstruction, split root and the same rigid wake.
The native replays match saved CL/CD to less than 1e-10 in both resolutions.
Raw reference nodes are deliberately used ONLY for this diagnostic.

| Panels | Profile | CL pressure | CD pressure | CL wake | CD Trefftz |
|---:|---|---:|---:|---:|---:|
|2880|Tutorial|0.271560783|0.006597903|0.281395318|0.005473129|
|2880|Actual CAD|0.271689130|0.006300343|0.281452129|0.005473960|
|6912|Tutorial|0.271943040|0.006320018|0.278345595|0.005449261|
|6912|Actual CAD|0.272225057|0.005855662|0.278448200|0.005452694|

At 6912 panels the geometry substitution changes wake CL by +0.03686% and
Trefftz CD by +0.06300%, but pressure CD by -7.3474%. This does not support
attributing the previously observed ~5.25% wake-CL difference mainly to the
profile in these tested discretizations. It is not proof that geometry has
negligible influence at all resolutions or with another solver.

Reports: `exports/flowpanel/weber/profile_swap_20261110/report.html` and
`exports/flowpanel/weber/profile_swap_medium_20261110/report.html`.
Input hashes and original coordinates are retained. No fitted scale is applied.

## Separate chord/span redistribution

With actual CAD profile, 2880 triangles and the same native solver, relative to
CAD evaluated at tutorial stations:

| Only change | CL wake change | Trefftz CD change | Pressure CD change |
|---|---:|---:|---:|
|Uniform span| -0.33145% | -2.41899% | +4.85970% |
|Bounded arc chord| -0.03350% | -0.21176% | -11.15803% |
|Both| -0.38618% | -2.56675% | -7.87520% |

This isolates pressure-drag sensitivity to node placement, but is a single
resolution, not mesh convergence. It does not isolate root connectivity,
diagonal choice, grouping or parent collocation. Their contribution to the
remaining gap is not established by this test.

Report: `exports/flowpanel/weber/station_control_20261110/report.html`.

## Practical decision

Retain wake CL / Trefftz CD as the primary comparison; report pressure drag
separately. Do not modify the airfoil or angle to force agreement. Keep the
native CAD diagnostic as a baseline for the next same-node topology/collocation
control. Production changes require that controlled test and refinement; these
results alone do not justify replacing the independent mesh with tutorial nodes
or declaring the grouped method repaired.

Reproduce in NEW output folders:

```text
python analysis/flowpanel/sweptwing/prepare_profile_swap.py NEW --level coarse
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_ordered.jl NEW/native NEW/cad_profile
python analysis/flowpanel/sweptwing/report_profile_swap.py NEW
python analysis/flowpanel/sweptwing/prepare_station_control.py NEW/cad_profile STATIONS
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_ordered.jl STATIONS/span_uniform STATIONS/chord_bounded_arc STATIONS/both
python analysis/flowpanel/sweptwing/report_station_control.py NEW STATIONS
```
