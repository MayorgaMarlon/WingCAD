# Parent-panel aerodynamic solve (experimental)

This changes the discrete aerodynamic unknowns, not just the pressure plot.
Every original planar CAD quadrilateral has one constant vortex-ring strength.
Its two triangles share this unknown during the solve. Collocation is at the
quadrilateral center, not at either triangle centroid. The influence column
is the sum of its two triangular columns, including the same trailing-edge
wake. Internal diagonal circulation cancels. Both triangles remain available
for geometry and force integration; the number of unknowns is half their count.

Pressure uses principal velocity at parent centers plus the usual minus-half
surface gradient, estimated on parent adjacency with the same two-ring,
distance-weighted linear least-squares approach. Stencils cannot cross the
wake. Paired trailing-edge parent pressures are equalized. All panels remain
in the force integral. No original solved strengths are averaged or smoothed.
This differs from the previously rejected parent-gradient-only experiment.

`solve_parent_panels.jl` checks planar parents, linear residual and physical
normal-velocity residual. Its standalone kernel check compares both diagonal
choices to a square contour and the analytic center velocity sqrt(2)/pi.
Larger matrices are assembled in target blocks to avoid storing the unreduced
triangle matrix. This changes memory use, not the discretization.

`report_parent_panels.py` independently integrates triangle forces and samples
the unchanged projected pressure grid: 121 chord positions in [.01,.99],
25 span positions in [.05,.95], both surfaces. Parent pressures are simply
assigned to their two triangles for this sampling. Criteria remain CL 1%,
CD 5%, Cp RMS .02 and p95 .05, with two consecutive passing pairs.

Initial cross-refinement: all four pairs pass CL and Cp limits, none pass CD.
The last chord pair changes CD by 13.56%; the last span pair by 9.05%.
This is an improvement in pressure sensitivity, not validated full convergence.
Extended results and source hashes are in `results/parent_panel_control/audit.json`.
Experimental code is not enabled in the WingCAD GUI or production solver.

## Extended checks, 2026-10-25

Both directional sequences now pass their last two refinement pairs. The
last chord pair (122 to 183 at fixed span 24) changes CL by 0.26145%, CD by
0.18313%, Cp RMS by 0.0043722 and p95 by 0.0087841. The last span pair
(81 to 122 at fixed chord 36) changes CL by 0.23064%, CD by 0.19354%, Cp RMS
by 0.0033292 and p95 by 0.0063351. These are different fixed-direction limits,
not two estimates of a single fully refined result.

The joint sequence is a separate gate. At c54_s36 to c81_s54, CL changes
1.07353%, exceeding the unchanged 1% limit despite CD and Cp passing.
Do not round this down to a pass. Consult the generated report for later runs.

The implementation now uses exact span symmetry at zero sideslip to reduce
the linear system. Geometry and normals are checked under reflection; 64
reflected velocities are also checked by direct kernel evaluation. Only the
closed-surface winding warning is skipped; manifold-edge, open-tip boundary,
planarity, outward-normal and physical normal-residual checks remain.
`validate_parent_replay.jl` compares this implementation against the original
full-system c36_s16 run at tolerance 1e-8 for Gamma, velocity and Cp.
It also solves the symmetric wing at zero incidence, requiring |CL|<1e-6.
Both checks passed. Zero-incidence CL is -4.14e-11; CD is 0.00088917 on the
medium mesh. The latter is a measured numerical drag, not a fitted correction
and not subtracted from the 4.2-degree result. Symmetry success is not a proof
of drag accuracy. Details: `exports/flowpanel/weber/parent_panel_validation`.

The preceding analytic exterior sphere test is documented by
`results/exterior_sphere_control/report.html`. It shows why near-panel exterior
sampling alone must not be interpreted as proof of a defective pressure solver:
even the known sphere has large very-near-field errors at these resolutions.
