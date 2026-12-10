# Frozen-wing pressure quadrature control — 2026-11-05

Tested whether a point Cp per planar parent explains the persistent pressure
versus rigid-wake drag discrepancy. Saved strengths, center velocities,
geometry and wake are unchanged. A two-ring affine tangential velocity fit
is integrated using the three-point triangle rule (exact for its quadratic
Bernoulli pressure). Paired trailing-edge pressure averaging is unchanged.

The triangle rule passes independent analytic affine-velocity moment checks.
Each actual mesh stencil reproduces a prescribed affine field within 1.4e-15;
quadrature velocity variations remain tangent to roundoff. Geometry hashes,
saved Bernoulli values and the expected nonpositive raw pressure correction
on area-centered wing panels are checked. These establish implementation
consistency, not accuracy of the reconstructed aerodynamic field.

The initial cross-root velocity fit caused large local changes near the
root/trailing edge (finest max |delta Cp|=0.655846). Restricting neighbors to
the same semiala reduces the finest max change to 0.00492148. This was an
artifact of the NEW experimental velocity reconstruction, not evidence
that saved baseline Cp contained this added error.

| Case | Baseline CD | Same-half integrated CD |
|---|---:|---:|
| c122_s36 | 0.0035559524 | 0.0035509585 |
| c122_s54 | 0.0036850203 | 0.0036778212 |
| c122_s81 | 0.0037211745 | 0.0037122847 |
| c183_s81 | 0.0036901489 | 0.0036850235 |

On the finest mesh the change is -0.00000512545, about -0.139%. This is
small versus the pressure/wake diagnostic gap of about 0.00115055, and
moves pressure drag farther from that diagnostic. The same-half Cp RMS
change is 0.000189095. Do not adopt this as a drag correction or replace
baseline results. This specific higher-order postprocessing does not explain
the discrepancy; it does not rule out every possible quadrature/reconstruction.

Decision: retain the audit and reject this as the sought CD solution. Keep
the original production force integration. The investigation remains in
the surface-field/pressure consistency with the solved circulation, not
in merely adding integration points. No GUI/executable/default changed.

Artifacts:
- exports/flowpanel/weber/pressure_quadrature_20261105/report.html
- exports/flowpanel/weber/pressure_quadrature_same_half_20261105/report.html

Reproduce:
```
python analysis/flowpanel/sweptwing/audit_pressure_quadrature.py NEW_OUTPUT --same-half
```
