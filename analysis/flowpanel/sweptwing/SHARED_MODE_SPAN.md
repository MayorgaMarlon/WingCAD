# Coupled shared-mode span refinement — 2026-10-20

Extends the fixed-mesh decomposition to c36_s16, c36_s24, c36_s36 without new
solves. Same original common grid: x/c 0.01–0.99 (121), eta 0.05–0.95 (25),
both right-half surfaces. Each point maps to its original containing triangle;
the induced fields are evaluated at that triangle's original control point.
Thus these are common projected sample positions with raw constant panel fields,
not exact coincident physical evaluation points or a smoothing interpolation.

FLOWPanel evaluates original, shared and difference strengths on 1838, 2322,
2496 unique selected panels respectively. Original wake, kernel and LS gradient
are retained. Principal replay and linear superposition errors are below
4e-12 m/s. The sum plus freestream reproduces stored U at all sample positions.

For velocity modes S and D, the pressure change contributions use the exact
midpoint identity `-(U_new+U_old) dot delta_mode / V^2`. This avoids the invalid
addition of independently computed mode pressures. Saved Cp differences agree
with the summed raw Bernoulli differences on this interior sample domain.

| Span pair | Shared velocity change RMS m/s | Difference velocity change RMS m/s | Shared Cp contribution RMS | Difference Cp contribution RMS | Total Cp change RMS |
|---|---:|---:|---:|---:|---:|
| 16 → 24 | 0.830232 | 0.180865 | 0.0325480 | 0.00805690 | 0.0334780 |
| 24 → 36 | 0.824319 | 0.187657 | 0.0276015 | 0.00746378 | 0.0271513 |

The shared component has the larger inter-mesh contribution. Its velocity
change barely decreases across these two pairs. RMS values do not add, and
their ratios must not be presented as percentages of physical error. This is
localization of changes, not proof of an incorrect shared mode or of the cause
of whole-wing drag variation. Original convergence criteria still fail.

Next discriminating test: separate changes in the shared strength distribution
from changes in its discrete induced-velocity operator, with a controlled
transfer between meshes and transfer-error checks. Simply deleting or damping
the shared mode would alter the flow and is not justified by this diagnostic.

No production change. Source VTK checksums verified by the report; output
checksums and raw records in `results/shared_mode_span/audit.json`.
Report and full-range contribution maps: `results/shared_mode_span/report.html`.
Python compilation and all runtime algebraic checks pass. No GUI, commit or push.
