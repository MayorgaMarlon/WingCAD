# Tangent consistency: analytically improved, aerodynamically rejected

The constant-response correction was evaluated against the exact surface
derivatives of ambient x, y and z on both sides of all six saved meshes.
For the fine CAD right-half corner cells, the x-derivative RMS remains
0.576815 after constant-response correction, versus 36.547534 natively.
It is therefore not an adequate linear-consistency correction.

A geometry-only candidate normalizes the native operator's two-dimensional
tangent response to coordinate fields. It subtracts the constant response
first, inverts a local 2x2 response matrix, and falls back to the existing
two-ring LS reconstruction for singular matrices or condition >100. This
threshold is fixed, not selected to fit Cp or reference coefficients.

The linear test improves the fine CAD corner x RMS to 1.5693e-5. Because
linear fields construct the normalization, that test is a consistency check,
not independent validation. An additional field Gamma=|r|^2/(2b), not used in
constructing the operator, gives whole-right-half CAD derivative RMS:

| Mesh | Native | Constant corrected | Tangent corrected |
|---|---:|---:|---:|
| coarse | .170871 | .147004 | .012762 |
| medium | .138088 | .102583 | .008209 |
| fine | .117894 | .070847 | .005368 |

All six-mesh linear and quadratic audits completed. The additional rotated
planar patch test was initially interrupted by a syntax error and an automatic
approval usage limit. After execution became available, a second test-only
expression was corrected: Julia had interpreted `3e1` as scientific notation,
not multiplication by the vector `e1`. The completed test passes all eight
checks. Its quadratic RMS decreases from .0406858 to .0177018 to .00813431
on the 8, 16 and 32 interval planar grids. The 24 existing Python tests and
py_compile checks also pass. This does not reverse the aerodynamic rejection.

## Actual aerodynamic replay

Using the exact saved potential, principal velocity, geometry, and original
Cp/force corrections, the tangent candidate gives CAD fine CL=.275506890,
CD=.004981640 and Cp minimum=-1.959486. Final refinement changes CL by .6787%
and CD by 4.3896%, but interior Cp RMS is .085570 and p95 .161311. The original
RMS was .028958. The official geometry candidate also fails (Cp RMS .086257).
**The candidate is rejected for production despite its analytic improvement.**

The independent interior localization shows that 41.97% of the CAD squared
pressure difference is in x/c=.8–.99, 29.88% in .2–.8, 16.71% in .01–.05 and
11.43% in .05–.2. These are contributions on the unchanged acceptance domain,
not excluded regions. The heat map clips only displayed colors to +/- .1;
all metrics retain the original values.

## Coupled velocity sensitivity

For each fixed evaluation point, U=P+G is split into principal and gradient
velocity. The exact raw Bernoulli pressure difference is

    delta Cp = -(U_fine + U_medium) dot (delta P + delta G) / V^2.

The Python audit checks this identity to 1e-12. The CAD pressure-change RMS
contributions are .076083 from P and .081225 from G, while their sum has RMS
.028958. The corresponding official values are .073102, .075866 and .031425.
The contributions partially cancel; their RMS values are not additive. These
are inter-mesh differences, not errors against an exact aerodynamic solution.
This demonstrates why changing only G cannot be assumed to improve Cp. It
does not prove which discretization term is inaccurate.

Next numerical work should test principal velocity and the reconstructed
gradient together, using controlled mesh refinement and a known full-flow
solution, before adopting another derivative variant. No GUI or production
defaults, acceptance criteria, geometry parameters or flight conditions changed.

Reports:
- [Manufactured fields](results/structured_affine_validation/report.html)
- [Fixed-solution aerodynamic replay](results/structured_gradient_replay/report.html)
- [Interior error localization](results/interior_pressure_diagnostic/report.html)
- [Exact velocity decomposition](results/interior_pressure_diagnostic/velocity_audit.json)

Reproduce the added diagnostics with the installed environments:

```text
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/validate_structured_affine.jl exports/flowpanel/weber/structured_gradient_replay exports/flowpanel/weber/structured_tangent_validation
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/validate_structured_affine.jl exports/flowpanel/weber/structured_gradient_replay exports/flowpanel/weber/structured_quadratic_validation quadratic
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/replay_structured_gradient.jl exports/flowpanel/weber/structured_gradient_replay tangent_consistent
python analysis/flowpanel/sweptwing/report_structured_affine.py
python analysis/flowpanel/sweptwing/audit_structured_replay.py
python analysis/flowpanel/sweptwing/localize_pressure_error.py
python analysis/flowpanel/sweptwing/audit_velocity_refinement.py
```

Julia output directories must be fresh; existing results are protected.
