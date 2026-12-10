# Parent reconstruction: directional and crossed validation

Completed and independently verified 2026-11-02. Numerical production defaults and the executable are unchanged.

## Frozen method

Independent WingCAD CAD, RAE101 Weber geometry, 30 m/s, 4.2 degrees,
1.225 kg/m3. Connected root, open tips, bounded arc contour spacing, uniform
span spacing, mirrored-shortest triangle subdivision. Each planar triangle
pair has one **solved** strength at its parent center. This is a different
discretization from the tutorial's independent triangle strengths.

The linear and quadratic two-ring gradient reconstructions use the same
solved strengths and principal velocity, the same paired trailing-edge Cp
correction and full-surface force integral. No pressure clipping, curve
smoothing or tuning to the tutorial coefficients is used.

## Checks

Sixteen parent solutions were computed across the directional and crossed
studies. Direct principal and gradient fields exported by Julia reproduce the
independent Python reconstruction within 1e-8 m/s. Source mesh hashes and
common CAD/flow settings are checked. Solver assertions check collocation
normal residual, direct reflection velocities and equal-strength cancellation
of the internal triangle diagonal. Manufactured tangent-polynomial slopes,
gradient tangency and an independent smooth sinusoidal field are checked.

The smooth-field vector RMS at 118,584 triangles improves from 0.00457490 to
0.00205023 with the quadratic reconstruction. This is a derivative test,
not validation of the complete aerodynamic boundary-value problem.

## Outcome

The extended coarse cross (span fixed at 24, or chord fixed at 36 intervals)
passes two final successive pairs in both directions for the quadratic method.
That does not establish a common fine-mesh limit, so a finer cross was solved.

The cross shares c122_s81 (79,056 triangles); chord refinement additionally
reaches c183_s81: 118,584 triangles, 59,292 parent strengths and 29,646
independent unknowns after exact span symmetry reduction.
Finest quadratic results: CL = 0.254921272348; CD inviscid = 0.00369014890726;
Cp minimum = -0.698371962; maximum = 0.595042643.

| Quadratic pair | Delta CL % | Delta CD % | RMS Delta Cp | p95 | Pass |
|---|---:|---:|---:|---:|---|
| c54_s81 to c81_s81 | 0.64230 | 7.56839 | 0.010014 | 0.020658 | No |
| c81_s81 to c122_s81 | 0.51118 | 2.83129 | 0.007736 | 0.015887 | Yes |
| c122_s81 to c183_s81 | 0.37208 | 0.83376 | 0.005236 | 0.010325 | Yes |
| c122_s36 to c122_s54 | 0.33210 | 3.62963 | 0.007002 | 0.017504 | Yes |
| c122_s54 to c122_s81 | 0.30186 | 0.98111 | 0.006668 | 0.016678 | Yes |

Limits remain 1%, 5%, 0.02 and 0.05, with two final successive passing pairs.
**The quadratic method now passes the two-pair gate in both tested directions.**
The linear control passes the chord gate but not the two-pair span gate.
The chord sequence fixes span=81; the span sequence fixes chord=122. These
are engineering sensitivity criteria, not proof of a unique joint continuum
limit along every refinement path or physical accuracy.

Cp comparisons use 6,050 identical projected x/c and eta positions, not
necessarily identical three-dimensional heights. Both right-half surfaces
are sampled. Coefficients integrate the complete wing with no omitted panels.

## Decision and remaining work

Retain the quadratic parent method as a candidate with verified stabilization
under the stated criteria. The c183_s81 solve completed and the independent
force/velocity/Bernoulli replay passed; no further run of that case is needed.
Do not equate this with complete physical validation or silently replace the
production default. The remaining scientific task is to validate aerodynamic
accuracy and explain the difference from the native tutorial using consistent
methods, rather than tune CD to its tabulated value.

Agreement with the official native-triangle tutorial is a separate question.
Differences cannot be attributed solely to the CAD geometry when the parent
method changes the unknowns, collocation and pressure reconstruction.

Artifacts:
- `exports/flowpanel/weber/parent_directional_extended_20261031/report.html`
- `exports/flowpanel/weber/parent_cross_report_20261101/report.html`
- `exports/flowpanel/weber/parent_cross_final_20261101/report.html`
- `exports/flowpanel/weber/validated_parent_20261102/report.html` (independent final checks)

Reproduction uses `run_parent_directional.jl` and
`report_parent_directional.py --center c122_s81` with the five fine-cross
case names. Both solution and report output directories must be new.
