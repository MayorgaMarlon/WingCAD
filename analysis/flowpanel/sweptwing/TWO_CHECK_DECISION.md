# Decision after two bounded checks — 2026-11-04

## 1. Same-half root neighbors: retain as experimental correction

Identical solved wing strengths and baseline principal velocity were used.
Only the two-ring neighbor selection was restricted to the same semispan.
The maximum prescribed-field Cp error decreases monotonically across five
meshes from 0.00948666 to 0.000595292, versus 0.0177204 on the finest baseline.
Area-weighted Cp RMS also improves at every resolution (finest 0.000209858
to 0.0000985360). The finest aerodynamic CD changes from 0.00372117448 to
0.00372897184, about +0.21%. This is not the explanation of the tutorial gap.
The principal field is held identical by an array equality check; it is
the previous baseline reconstruction, not a new direct Julia replay.

## 2. Closed-sphere grouped solve: acceptance NOT met at tested resolutions

The test uses the same FLOWPanel triangle vortex kernel, equal strength per
planar triangle pair, parent-center equations, and the actual Python parent
reconstruction. A separate generic closed-body assembly replaces the wing
adapter's symmetry reduction and wake. The closed-layer constant gauge is
fixed by area-mean-zero strength. Latitude quads and shrinking planar polar
caps approximate a sphere. The analytic sphere reference is evaluated at
radial projections of facet centers, so errors include geometry discretization.

| Triangles | Quadratic velocity RMS / U | Cp area RMS |
|---|---:|---:|
| 224 | 0.0972230 | 0.148088 |
| 960 | 0.0419013 | 0.0963682 |
| 2208 | 0.0285773 | 0.0714040 |

Criteria set before the run: decreasing Cp RMS, finest Cp RMS <0.05 and
velocity RMS <0.05 U. Cp misses the threshold. Linear reconstruction is
slightly better here (finest Cp RMS 0.0690450), unlike the prescribed wing
test. Direct principal replay agrees within 1e-9; the normal equation
residual is below 1.3e-13. Integrated drag is essentially zero by symmetry,
which is NOT sufficient evidence of pressure accuracy. The Cp maximum
error does not improve monotonically.

## Decision

Retain the root-sided option for further development, disabled by default.
Do not promote the grouped method as physically validated or claim its CD
matches FLOWPanel. Stop wing refinement aimed only at matching tutorial CD.
The closed-sphere acceptance failure is limited to these resolutions and
this geometry; it does NOT prove nonconvergence or uniquely identify an
algorithm defect. The next corrective work, if pursued, belongs in the
closed-body validation (geometry/solved field/reconstruction decomposition),
not in tuning the wing pressure. No further validation run is pending in
this two-check task. No executable or production defaults were changed.

Artifacts:
- `exports/flowpanel/weber/root_sided_verified_20261104/report.html`
- `exports/flowpanel/weber/parent_sphere_report_20261104/report.html`
- Both reports retain machine-readable metrics.

The first sphere attempt failed while serializing Julia's irrational pi as
TOML. It is preserved as incomplete and excluded; the verified run uses Float64.
The initial root attempt lacked a direct principal export and is also excluded.
