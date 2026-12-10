# Known-field tip validation, 2026-11-07

Script: `validate_grouped_tip_fields.py`.
Output: `exports/flowpanel/weber/grouped_tip_fields_20261107/report.html`.

The two-ring linear/quadratic reconstruction is reproduced on actual saved
parent stencils in the outer 5% of each half-span. Source hashes, paired normals
and reconstruction of the saved solved-gamma gradients are checked. Replay
error was zero in all four cases; there were no quadratic fallbacks.

Two prescribed scalar fields use signed eta = 2y/b:

* `exp(-20*(1-eta^2))`: smooth layer of fixed physical width.
* `sqrt(1-eta^2)`: derivative singular at the exact edge.

The reference is minus one-half the analytic derivative projected onto each
actual facet. No wake, pressure averaging, force integration or aerodynamic
solve is involved. These are diagnostic fields, not assumed wing solutions.

| Case | Smooth quadratic relative RMS | Square-root quadratic absolute RMS |
|---|---:|---:|
|c122_s36|20.295%|0.27258|
|c122_s54|11.504%|0.27397|
|c122_s81|5.913%|0.29015|
|c183_s81|5.945%|0.29042|

For the smooth field, span refinement reduces error; chord refinement at fixed
span does not. The linear fit is worse (42.54%, 30.33%, 20.16%, 20.27%).
This is evidence that the actual tip stencils can recover a smooth derivative
under directional refinement, not proof of adequate accuracy on the solved wing.

For the singular field, the relative error slightly decreases but the absolute
RMS does not and the maximum grows. Sample centers approach a singular boundary;
the reference derivative itself grows, and no uniform convergence can be claimed.
The sampled outer-5% band includes a changing number of rows, so these metrics
must not be treated as exact continuous-domain norms or convergence orders.

Decision: do not change the production algorithm or impose square-root behavior
on the wing from this test. Determine whether the solved intensity near the tip
exhibits a reproducible edge law and assess errors at fixed physical distances
from the tip. More chord panels alone do not address this directional limitation.

Validation: source/replay assertions passed on all four meshes, script compiled,
headless PNG/HTML/JSON generated. No GUI launched or executable changed.
