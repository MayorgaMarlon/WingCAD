# Fixed physical band force audit — 2026-11-07

Script: `audit_fixed_tip_bands.py`.
Report: `exports/flowpanel/weber/fixed_tip_bands_20261107/report.html`.

Integrates saved quadratic Cp, constant per parent, on both half-wings. Each
triangle is geometrically clipped at fixed spanwise distances from the tip:
0, 5, 10, 24.892, 62.230, 124.460 mm and the centerline. Forces retain signed
oriented area vectors. No center-selection approximation, pressure smoothing,
new solution, or inferred sub-panel Cp variation is used.

Checks passed: source hashes; analytic split of a unit right triangle into
areas 3/8 and 1/8; reconstruction of every triangle's area vector by the band
partition; summed CL/CD equal the full force calculation within 1e-12;
py_compile. No GUI was initialized.

| Case | Total CD | Outer 24.892 mm CD | Outer 124.460 mm CD | Remaining interior CD |
|---|---:|---:|---:|---:|
|c122_s36|0.003555952|-0.000107776|-0.000610363|0.004166315|
|c122_s54|0.003685020|-0.000172667|-0.000796552|0.004481572|
|c122_s81|0.003721174|-0.000286229|-0.000977332|0.004698507|
|c183_s81|0.003690149|-0.000329464|-0.001071647|0.004761796|

Last chord refinement: outer 124.46 mm contributes a change of -0.000094315,
interior +0.000063289, net -0.000031026. The outer 24.892 mm alone changes
by -0.000043235 (15.1% of its previous contribution magnitude). Thus a small
global CD change does not imply stabilized local contributions.

Negative regional CD means a force component opposite the positive drag axis;
it is not by itself evidence of a bug or negative total aircraft drag.

The first two 5 mm bands have identical pressure statistics and force per unit
span because they cut the same outer panel row, even at the finest saved mesh.
Geometric clipping makes force bookkeeping exact for the existing constant
field; it does not resolve pressure inside a panel. The absolute changes of
the outer 24.892 mm increase over the first three span refinements, so the
current data do not establish convergence in this strip.

Conclusion: localize subsequent refinement to spanwise resolution near the tip,
holding chord resolution, geometry and numerical treatment fixed. Check these
same band-integrated forces along with fixed-distance samples. Do not alter
the executable or fit the tutorial CD based only on this diagnostic.
