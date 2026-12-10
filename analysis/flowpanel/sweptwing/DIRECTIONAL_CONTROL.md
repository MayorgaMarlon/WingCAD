# Directional mesh sensitivity with a fixed pressure method

This control holds the CAD geometry, physical conditions, topology convention,
native FLOWPanel gradient, trailing-edge averaging, arc-length profile spacing
and uniform span spacing fixed. It varies interval counts in one direction at
a time. It does not use the experimental tangent correction or root welding.

The common mesh is the existing `cad_official_method/medium` solution, with
36 intervals per profile side and 24 per half-span. Four independently generated
CAD meshes complete two sequences:

* Chord: 24, 36, 54 intervals per profile side, half-span fixed at 24.
* Span: 16, 24, 36 intervals per half-span, profile side fixed at 36.

This is deliberately separate from `uniform_span_cross`, which uses a different
LS reconstruction, connected root and mirrored-shortest triangulation. Mixing
those results would not isolate directional resolution sensitivity.

Checks: source CAD hash and physical conditions identical; sampled CAD node
distance below 0.001 mm; normal-velocity residual below 1e-8 of freestream;
saved force integral reproduces CL/CD to 1e-10. Evaluation uses the unchanged
fixed interior grid (121 chord by 25 span positions on both surfaces) and raw
piecewise-constant saved Cp. No force panels are excluded.

The velocity decomposition additionally verifies the exact midpoint identity
for raw Bernoulli Cp differences. Principal and gradient contribution RMS
values cannot be added because these contributions can cancel. They are
differences between meshes, not independently known errors.

One passing directional sequence cannot demonstrate full mesh convergence.
Even small changes along simultaneous refinement can conceal opposite changes
from chord and span refinement. The original integral and pressure limits and
two successive passing pairs remain in force.

[Numerical results and pressure change maps](results/native_directional_control/report.html)

## Completed results

All four new solves and the independent audit passed the numerical integrity
checks. None of the directional refinement pairs passed convergence criteria.

| Latest directional pair | CL change | CD change | Cp RMS | Cp p95 |
|---|---:|---:|---:|---:|
| Chord 36 to 54, span fixed at 24 | -1.6393% | -9.4765% | 0.022771 | 0.053935 |
| Span 24 to 36, chord fixed at 36 | +1.6882% | +9.9323% | 0.026331 | 0.067152 |

The signs are opposite. The previous simultaneous medium-to-fine native CAD
study changed CL by only -0.16159% and CD by +0.80705%. This small diagonal
change does not establish insensitivity to independent directional resolution.
The two directional changes are not assumed additive: a mixed interaction
also exists, and these finite differences do not provide continuum error bounds.

The practical implication is to retain separate directional checks when
assessing the next reconstruction or mesh family. Do not tune aspect ratio
until CL/CD match the tutorial; that could merely select a cancellation.
Pressure changes remain non-negligible in both directions. The simulator's
production pressure implementation has not been altered by this diagnostic.

Reproduction (use a fresh output directory for preparation/solve):

```text
python analysis/flowpanel/sweptwing/prepare_ordered.py --pressure-mode legacy_flowpanel --spacing bounded --span-spacing uniform --contour-metric arc --output exports/flowpanel/weber/native_directional_control --resolutions c24_s24:24:24 c54_s24:54:24 c36_s16:36:16 c36_s36:36:36
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_ordered.jl exports/flowpanel/weber/native_directional_control/c24_s24 exports/flowpanel/weber/native_directional_control/c54_s24 exports/flowpanel/weber/native_directional_control/c36_s16 exports/flowpanel/weber/native_directional_control/c36_s36
python analysis/flowpanel/sweptwing/audit_directional_control.py
```
