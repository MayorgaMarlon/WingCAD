# Return to Weber: independent wake/pressure diagnostic — 2026-11-05

No new solves, pressure modifications or fitted coefficients. The existing
rigid-wake midpoint Trefftz diagnostic was checked against an elliptic
circulation with exact CL=pi and CD=pi/4 (b=2, U=1, S=1). Drag error decreases
through 64,128,256,512 intervals; finest error is approximately 0.158%.
This checks sign and normalization, not Weber-wake accuracy.

On the identical connected 6912-triangle mesh:

| Method | CL pressure | CL wake | CD pressure | CD wake diagnostic |
|---|---:|---:|---:|---:|
| Native triangles | 0.249787 | 0.262313 | 0.00315883 | 0.00475965 |
| Quadratic parents | 0.248433 | 0.262966 | 0.00433092 | 0.00479265 |

The wake CD differs by about 0.69%, while pressure CD differs by about 37.1%.
The same broad pattern occurs on the coarser identical mesh. These cases
use our common connected mesh, NOT the published tutorial mesh.

For fine parent solutions:

| Case | CD pressure | CD wake diagnostic |
|---|---:|---:|
| c122_s36 | 0.00355595 | 0.00481296 |
| c122_s54 | 0.00368502 | 0.00482897 |
| c122_s81 | 0.00372117 | 0.00484129 |
| c183_s81 | 0.00369015 | 0.00484070 |

The diagnostic gap persists under tested refinement. On the finest mesh,
CD pressure is the sum of -0.01494948 (axial projection) and +0.01863963
(vertical projection): substantial cancellation makes small surface-force
changes important to drag. No components are omitted or rescaled.

## Decision and limitation

This strengthens the priority of the surface velocity/Cp/force pathway over
an inter-application data-transfer explanation. It does not uniquely prove
an implementation error: wake forces use a prescribed rigid wake and
low-order quadrature, not a relaxed-wake solution or an exact drag reference.
Similar integrated wake quantities do not establish identical local fields.
Do NOT replace pressure CD with the wake diagnostic or call either the true
answer. The published tutorial CD remains a different comparison.

The next useful correction must demonstrate consistency of surface force
integration with the solved circulation under controlled refinement, while
retaining both estimates and the unsmoothed pressure fields.

Source: https://mit-lae.github.io/TASOPT.jl/dev/aero/drag/
Report: exports/flowpanel/weber/parent_wake_drag_verified_20261105/report.html

Reproduce:
```
python analysis/flowpanel/sweptwing/audit_parent_wake_drag.py NEW_OUTPUT
```
