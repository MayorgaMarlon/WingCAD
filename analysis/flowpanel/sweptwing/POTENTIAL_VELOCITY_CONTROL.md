# Frozen potential and velocity comparison — 2026-10-20

Five existing directional solutions, same original 121 x 25 common points on
both right-half surfaces. No solve, geometry change, pressure modification or
new acceptance criterion. Frozen input hashes verified before and after.

Potential Gamma is normalized by Vc; velocities by V. Raw panel sampling is
retained. Diagnostic local affine interpolation with 8 and 16 neighbors is
reported separately; affine manufactured-field reproduction and sample-hull
coverage pass. These interpolants can attenuate oscillations and do not replace
convergence criteria. Four sampling unit tests and compilation pass.

## Last directional pair

| Quantity | Chord 36 to 54 | Span 24 to 36 |
|---|---:|---:|
| Raw Gamma change RMS / Vc | 0.0210849 | 0.1495998 |
| Gamma change after removing one common mean / Vc | 0.0162452 | 0.0831426 |
| Upper-minus-lower Gamma change RMS / Vc | 0.00127418 | 0.00233587 |
| Saved Cp change RMS | 0.0191176 | 0.0271513 |
| Correlation of principal/gradient Cp contributions | -0.63646 | -0.85621 |

These are dimensionless differences, NOT percentages relative to Gamma and NOT
errors against an exact solution. Removing a single common mean is a reporting
diagnostic, not a change to the open-wing solve or an assertion of gauge freedom.

The large spanwise Gamma difference remains with affine interpolation (RMS
0.149301 and 0.149249; centered RMS 0.081211 and 0.081255). It is therefore not
explained solely by constant-panel sampling. However the upper-minus-lower
difference changes much less: a substantial component is shared between the
surfaces. One must not infer an equally large error in lift-producing circulation
or claim a faulty solver just from the total Gamma difference.

At the last span pair, principal and gradient contributions to raw Bernoulli
Cp change have RMS 0.0695092 and 0.0672876, but their sum has RMS 0.0271513.
The exact midpoint identity is verified numerically. RMS values do not add;
negative correlation indicates cancellation. Both pieces depend on the same
potential and are not independent error sources.

Decision: pressure reconstruction alone is not isolated as the cause. The next
targeted control should examine the shared-surface potential mode and its
coupled principal/gradient velocity response, retaining TE/wake consistency.
Do not independently shift or subtract that mode in production: cancellation
may be physically/numerically required. Neither this comparison nor small
linear-system residuals establish aerodynamic convergence.

Artifacts: `results/potential_velocity_control/report.html`, `audit.json`,
`jump.json`, `contributions.png`, `provenance.json`.
