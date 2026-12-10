# Common surface targets away from all panel edges — completed 2026-10-22

Selection completed before velocity evaluation, using only geometry. From 2322
candidate physical positions retain 1168 (584 per surface) satisfying minimum
barycentric coordinate >=0.05 and physical edge distance >=1e-5 m on all three
meshes. Actual minimum distance is 0.000209495 m. Every recorded span band has
retained samples; coverage is plotted and all exclusions retained in the audit.
This is a restricted sampling domain, not a change to force integration or the
original convergence criteria. No aerodynamic panels are removed.

All points lie on each containing facet within 1.4e-16 m. Medium-mesh original
velocity replay passes 1e-7 m/s. New induced fields reproduce the same retained
points from the prior run to 1e-9 m/s for actual and prescribed strengths on all
three meshes. Input hashes are verified. Python compilation and geometric
clearance checks (interior, edge, outside) pass.

| Span pair | Actual raw Cp change RMS | Cp p95 | Induced Cp contribution RMS | Gradient Cp contribution RMS |
|---|---:|---:|---:|---:|
| 16 -> 24 | 0.3375625 | 0.7849685 | 0.3895942 | 0.0861790 |
| 24 -> 36 | 0.2391740 | 0.4389131 | 0.1805682 | 0.0670941 |

For the prescribed smooth field, velocity changes with the exact gradient are
22.3690 and 7.70054 m/s, versus 22.5211 and 7.72038 with reconstructed gradients.
The unchanged potential formula has no transfer error. It is not an exact
solution of the full aerodynamic boundary-value problem.

The midpoint Bernoulli decomposition closes numerically. RMS contributions
are not additive or independent physical error estimates. Larger induced-field
contributions persist without exact edge coincidences. This excludes exact edge
hits as the sole explanation, but does not prove kernel inconsistency: discrete
nonconstant vortex-ring fields on the surface are strongly dependent on position
within panels. These common-point diagnostics do not replace the solver's
collocation-point pressure evaluation or establish whole-wing convergence.

## Unchanged global comparison

Reference previously reproduced FLOWPanel tutorial: CL 0.271560783, CD 0.006597903.
WingCAD 4608 / 6912 / 10368 panels: CL 0.253949657 / 0.255697131 / 0.254054159;
CD 0.005065906 / 0.005032776 / 0.003326717. No new force integration, production
modification, commit, push or GUI launch in this control.

Next discriminating validation should assess nonconstant induced fields at
fixed off-surface points at declared distances, where no surface principal-value
interpretation is required. Only then compare approach to the surface, keeping
potential, wake and evaluation convention controlled. Do not smooth Cp or tune
mesh/cutoff values to the tutorial coefficients.

Report: results/clear_fixed_points_control/report.html. Raw metrics audit.json;
geometric coverage selection.json/coverage.png; repeat evaluation replay_check.json.
