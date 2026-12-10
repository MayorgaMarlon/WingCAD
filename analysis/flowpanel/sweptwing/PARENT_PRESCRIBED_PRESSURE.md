# Prescribed parent pressure control — 2026-11-04

This is a reconstruction-stage verification, not full aerodynamic validation.
No production solver, executable, mesh, or flow defaults were changed.

The existing parent reconstruction fits the independent scalar
`gamma = Uinf*c*sin(x/c)*cos(y/b)` with its actual linear and quadratic
two-ring operators. The reference correction is its analytic tangent gradient
times -0.5. A prescribed tangential freestream background is added to both
numerical and analytic corrections. Raw Bernoulli and full discrete force
integration use identical facet centers, normals and quadrature. No TE
pressure averaging is applied in this prescribed-field test.

Five meshes: 3,072; 6,912; 15,552; 34,992; 79,056 triangles.
Quadratic area-weighted Cp RMS decreases monotonically from 0.00227083 to
0.000209858; absolute discrete CD error decreases from 0.000235997 to
0.0000120632. Both errors are smaller than the linear reconstruction at
every tested resolution. These are errors of the prescribed field, not
uncertainty estimates for aerodynamic CL/CD.

The maximum local Cp error does NOT decrease monotonically:
0.01846, 0.02073, 0.02170, 0.02001, 0.01772.
All quadratic worst points occur in the first span row near the root and
leading edge. On the finest mesh eta=0.00617284, x/c=0.01067493.
Thus an area-averaged improvement must not be called uniform local
convergence. A root-sided stencil control is justified, but no change is
yet established as an aerodynamic correction. The influence of solved
strengths, principal velocity and the wake remains unvalidated by this test.

Reproduce (new output directory required):

```powershell
python analysis/flowpanel/sweptwing/validate_parent_prescribed_pressure.py exports/flowpanel/weber/parent_panel_control NEW_OUTPUT c24_s16 c36_s24 c54_s36 c81_s54 c122_s81
```

Results: `exports/flowpanel/weber/parent_prescribed_pressure_located_20261104/report.html`
and `errors.csv`. Each case retains input hash verification via the original
reconstruction audit, the analytic-field description and full numerical
aerodynamic replay outputs. Python compilation and all five replay runs passed.
