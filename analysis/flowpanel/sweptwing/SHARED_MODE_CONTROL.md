# Fixed-mesh shared-potential control

The source is the frozen `uniform_span_arc/medium` (6912 panels) solution.
Upper/lower cells are paired bijectively by x,y centroid position, with maximum
pairing discrepancy below 1e-8 m. Shared Gamma is the pair mean assigned to both
cells; difference Gamma is the remainder. Their sum is exactly the source.

Each strength component receives the same original LS reconstruction and the
same FLOWPanel induced-velocity evaluation, including original TE shedding,
kernel offset/cutoff, rigid wake direction, and control points. Reconstruction
linearity is checked against saved Ugradmu before evaluation. The full original
principal velocity and induced-velocity superposition must agree within 1e-7
m/s. No independent solve is performed for either component.

Targets are 576 unique panel IDs selected from section intersections at eta
0.041, 0.163, 0.51 and 0.9, both upper/lower surfaces. RMS values describe these
targets, not whole-wing area-weighted integrals. Mode pressures/forces must not
be superposed: Bernoulli pressure is nonlinear.

An initial diagnostic run stopped before saving results because `_solvedflag`
clears fields added earlier. The script now sets that flag before adding the
Da/Db wake fields, following the previously validated kernel-control sequence.
This was a diagnostic initialization error, not a change to the production
solver or its stored solutions.

Scripts: prepare_shared_mode.py, evaluate_shared_mode.jl, report_shared_mode.py.
Raw output: exports/flowpanel/weber/shared_mode_control. Source checksum is
checked by the reporter. No GUI, commit or push.

## Completed result

Original principal velocity reproduced to 4.83e-12 m/s; linear superposition
error 9.49e-12 m/s. On the selected targets the shared component has induced
velocity RMS 12.4527 m/s, reconstructed-gradient RMS 11.1592 m/s, and combined
RMS 8.76387 m/s. The difference component's combined RMS is 5.91774 m/s.
RMS values do not add. These are contributions to the solution, not error norms.

The common upper/lower mode is not a harmless constant reference shift: it has
a nonzero coupled velocity response on this open-wing mesh. Subtracting it to
make the potentials look closer between meshes would change the represented
flow. This does not establish that its magnitude is wrong or identify a unique
source of convergence failure. Production remains unchanged. A cross-mesh
comparison of these coupled modes, rather than their isolated potentials, is
needed to localize the changing contribution.
