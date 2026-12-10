# Fixed projected tip positions — 2026-11-07

Script: `audit_fixed_tip_strength.py`.
Report: `exports/flowpanel/weber/fixed_tip_strength_20261107/report.html`.

Saved grouped solutions are sampled at x/c = 0.25, 0.5, 0.75 and distances
24.892, 37.338, 62.230, 93.345, 124.460 mm from the right tip. Two-stage linear
interpolation uses actual parent centers, without extrapolation. An affine
manufactured field verifies the sampler to 1e-10. Source hashes are verified.
Upper-minus-lower strength divided by U*c removes a common potential gauge.

| Refinement | Relative RMS strength-jump change | RMS Cp change | Max Cp change |
|---|---:|---:|---:|
|s36 to s54, c122|1.2914%|0.00697659|0.0130461|
|s54 to s81, c122|0.6713%|0.00480106|0.0128141|
|c122 to c183, s81|0.0426%|0.00286304|0.00682660|

Fixed x,y positions have identical interpolated z to roundoff in the span
sequence. Chord refinement changes interpolated z by at most 6.25 micrometers.
Thus the final comparison is fixed projected coordinates on each surface, not
strictly identical three-dimensional points. Metrics are unweighted over the
fixed samples, not whole-surface area norms. Interpolation of discontinuous
cell fields has its own error and is not a direct solver evaluation.

The strength jump and pressure show improving agreement at these samples.
This is distinct from comparing the increasingly edge-adjacent final panel row.
The test does not cover the last 24.892 mm, all chord positions, or prove global
convergence/physical accuracy of CD. It uses the right half of a symmetric solve.

Local logarithmic slopes of strength magnitude versus tip distance range about
0.18 to 0.33 on the finest mesh, varying with chord and distance. The data do
not justify imposing an exponent of 0.5. They also do not rule out a different
asymptotic law closer to the edge, which these samples do not resolve.

Next useful scope: resolve the excluded tip strip and evaluate pressure/force
contributions on fixed physical bands, retaining the independently constructed
CAD geometry and unchanged aerodynamic conditions. Do not tune to tutorial CD.

No solver/executable modifications or new aerodynamic solves. Headless analysis,
analytic interpolation check, provenance checks and py_compile passed.
