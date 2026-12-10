# Trefftz-primary study and cosine tip refinement — 2026-11-10

## Scope and completed work

CD_trefftz is the primary resistance metric **in this study**. Existing saved
CD_inviscid/pressure fields and the executable are not relabeled or overwritten.
Pressure drag remains a separate diagnostic. The same raw midpoint Trefftz
estimator is applied to the official tutorial's three saved refinements, four
uniform CAD cases, and three newly solved cosine CAD cases. No CL rescaling,
Cp clipping, fitted coefficients or smoothing is applied.

Main report: `exports/flowpanel/weber/trefftz_primary_verified_20261110/report.html`.
Regional report: `exports/flowpanel/weber/tip_cosine_bands_20261110/report.html`.

## Completed new simulations

Independent CAD geometry, c122 fixed, s36/s54/s81, bounded arc contour unchanged,
mirrored-shortest triangles, connected root, open tips, parent-center collocation,
30 m/s, 4.2 degrees, 1.225 kg/m3. Cosine span distribution clusters at **both root
and tip**, so this is not a tip-only adaptive remesh. All three solve assertions
passed: normal residual, reflected velocities, planar parent normals and
internal-diagonal cancellation. Direct principal/gradient fields were exported.
Linear and quadratic reconstructions were replayed; legacy Cp and coefficients
reproduced. No new GUI process was launched.

| Case | Triangles | Minimum span width mm | CD Trefftz | CL wake | e (wake CL) |
|---|---:|---:|---:|---:|---:|
|c122_s36 cosine|35136|2.36804|0.00479064446|0.262447501|0.915316|
|c122_s54 cosine|52704|1.05283|0.00481290726|0.261774578|0.906416|
|c122_s81 cosine|79056|0.46800|0.00483023261|0.261347498|0.900220|

Wake CD changes 0.4647% and 0.3600%; wake CL changes 0.2564% and 0.1631%.
Both successive pairs satisfy the report's 1% engineering sensitivity criterion.
This is stabilization evidence, not an error bound or proof of physical accuracy.
The minimum uniform s81 span cell was 15.3654 mm. Both 0–5 and 5–10 mm bands
now have independent rows; geometric sampling verified the unchanged tip contour.

## Uniform-series wake convergence

| Case | CD Trefftz | e (wake CL) |
|---|---:|---:|
|c122_s36|0.00481296146|0.909225|
|c122_s54|0.00482896527|0.902398|
|c122_s81|0.00484128575|0.897615|
|c183_s81|0.00484070219|0.897690|

Changes are 0.3325%, 0.2551%, 0.01205%. The last is chord refinement, not
another span refinement. Similar wake CD is not equivalent to identical local Cp.

## Official tutorial under the same estimator

| Triangles | CD Trefftz | CL wake | e (wake CL) |
|---:|---:|---:|---:|
|2880|0.00547312937|0.281395318|0.921039|
|6912|0.00544926129|0.278345595|0.905130|
|15552|0.00539176137|0.275839419|0.898384|

These use saved native tutorial solutions, not a new solve or reconstructed CAD
geometry. The official right-half mesh has inward ring winding and negative
CPoffset, explicitly documented by its source. Normalizing that winding requires
reversing gamma sign as well. Otherwise left/right circulation cancels spuriously.
The conversion is determined geometrically, not by matching CL. Saved Uinf fields
match the configured flow. The initial unnormalized report is explicitly marked
INVALID and must not be used. The verified report rejects near-zero/opposite wake
lift. Tutorial wake changes do not pass both paired 1% CL/CD criteria; do not call
the last tutorial value its continuum limit.

## Elliptic reference and interpretation of e

AR=b²/S=5. Each row reports CL_wake²/(pi AR), and e is that number divided by
raw CD_trefftz. A second e using pressure CL is kept separately. Mixing pressure
CL and wake CL silently would hide their difference. e is below 1 in all actual
cases. This is a consistency indicator, not a sufficiency test for convergence.

The classical minimum assumes a planar lifting system. Our prescribed rigid wake
projected normal to freestream is not exactly flat because the swept TE has
different x coordinates. The reference is reported transparently, not enforced.

An analytic elliptic-loading check for uniform and cosine grids (64–512 segments)
shows decreasing CD error. At 512 segments it is 0.158% and 0.240%, respectively.
That exact e=1 case produces discrete e>1 approaching 1: a hard rejection at 1
would incorrectly reject a converging discretization. Translation, circulation
sign reversal, and speed/strength scaling checks passed. At fewer segments the
estimator error can exceed the observed inter-mesh change. Neither e<1 nor small
successive change proves that estimator error is negligible.

## Trailing edge and wake review

Both official source and parent assembly use wake rays along Vinf/|Vinf|:
(0.9973144772, 0, 0.0732381971). They are not aligned with the wing chord axis.
They are semi-infinite rigid wake rays, so there is no finite downstream length
parameter in these solves. This study refines spanwise wake segmentation; it
does not test wake relaxation.

Trefftz uses the oriented upper/lower **strength jump**, not Cp. Therefore a Cp
averaging rule cannot be applied to Trefftz in the same way as pressure forces.
The parent pressure averages the two TE parent values, covering four triangles.
The official structured implementation averages its corresponding four TE
triangles and repeats the correction during force calculation. Parent topology
pairing is explicitly checked against saved raw/final Cp, and its CD correction
is recorded separately in the JSON. The averaging does not change gamma or wake
drag. Raw Cp is retained. Common physical intent does not imply identical raw
velocity or triangle ordering. No sole cause is assigned to the pressure/wake gap.

Source: `solve_parent_panels.jl`, installed FLOWPanel `examples/sweptwing.jl` and
`src/FLOWPanel_postprocess.jl` (calcfield_Cp!, calcfield_F!).
Trefftz method reference: https://mit-lae.github.io/TASOPT.jl/dev/aero/drag/
Our implementation does NOT apply the lift-rescaling convention described there.

## Regional pressure diagnostic: not stabilized (not the primary acceptance gate)

Quadratic pressure CD becomes 0.00319773, 0.00280138, 0.00227938. Cp minima
become -4.0164, -12.7826, -37.6962 near the outer tip. These values are not hidden.
The first 5 mm band contributes -0.000208415, -0.000757994, -0.001406609 to CD.
The outer 24.892 mm contributes -0.000499633, -0.001064060, -0.001720090.
Their successive absolute changes grow: regional pressure does not converge
in this series even though wake CD stabilizes. Exact clipped-band integration
conserves total saved forces within 1e-12. These are signed pressure contributions,
not Trefftz energy assigned to those same physical bands.

Accordingly the requested conditional step is respected: we do not yet interpret
or explain away the remaining difference from the tutorial. The defensible result
is **stable estimated induced drag for the tested rigid-wake discretizations**,
with unresolved local pressure behavior and finite estimator error, not a fully
validated aircraft drag prediction. Do not publish the cosine pressure method
as a production correction solely because e is acceptable.

## Follow-up: circulation and profile isolation

The acceptance study now uses spanwise circulation Gamma(y), CL_wake and
CD_trefftz. Cp minima are diagnostics only, not rejection or convergence gates.
The explicit circulation criterion is relative span-weighted L2 change <= 1%,
with CL_wake/CD_trefftz changes <= 1%, for two successive pairs. These are
engineering thresholds, not error bounds. The complete piecewise-constant
circulation is compared on union intervals, including tips; no smoothing or
coefficient normalization is applied.

Reports:
- `exports/flowpanel/weber/circulation_profile_verified_20261110/report.html`
- `exports/flowpanel/weber/circulation_gate_20261110/report.html`

On the identical fine CAD mesh, native triangular and grouped wake CL differ
by +0.1972%; the best scale factor is 0.999059. The circulation shape residual
is nevertheless 4.651% in the span-weighted L2 norm. Only 4.12% of its squared
residual lies in the outer 10% of span. Thus this same-mesh method difference
is not merely a scale change or exclusively a tip effect.

Between independent tutorial-fine and cosine-c122_s81 meshes, the scale is
0.947005, wake CL differs -5.2538%, and shape residual after the diagnostic
scale fit is 1.3762%. Outer 10% accounts for 34.69% of squared shape residual.
This is predominantly an amplitude difference with a smaller nonuniform
component. It does not uniquely identify airfoil or effective angle as cause:
discretization and collocation can also alter amplitude. The fitted scale is
never applied to the reported aerodynamic coefficients.

The source RAE101 coordinate arrays are exactly identical. Actual mesh section
coordinates are not: PCHIP diagnostics estimate maximum thickness 0.120061c
(WingCAD) versus 0.119940c (tutorial), at x/c ~0.310 versus ~0.297. Both are
nearly symmetric, and their TE nodes are closed; tutorial TE z/c has a small
offset ~2.77e-7. Coordinate and three-point discrete-curvature overlays are
provided. These are sampled-section comparisons, not an exact comparison of
the underlying spline curvature. They include interpolation/mesh differences,
especially near the leading edge; they do not establish the aerodynamic effect.

Defensible wording: "For the tested rigid-wake discretizations, estimated
induced CD (Trefftz) is about 0.0048 and span efficiency about 0.90. The last
cosine-mesh CD change is 0.360%; the full three-point cosine range is about
0.82% relative to its finest value. These are mesh changes, not a +/-0.3%
uncertainty bound. Wake CL differs by -5.25% from the finest saved tutorial
case; the cause and continuum limit remain unestablished. Local tip Cp is
reported separately and remains sensitive."

## Reproduction

Use fresh output directories (existing results are preserved):

```text
python prepare_ordered.py --output NEW_MESHES --connected --pressure-mode least_squares --triangulation mirrored_shortest --spacing bounded --span-spacing cosine --contour-metric arc --resolutions c122_s36:122:36 c122_s54:122:54 c122_s81:122:81
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/run_parent_directional.jl NEW_MESHES NEW_SOLUTIONS c122_s36 c122_s54 c122_s81
```

Python script paths are under `analysis/flowpanel/sweptwing`. Reports use the
named study directories in `report_trefftz_primary.py`; reconstruction is through
`reconstruct_parent_surface.reconstruct`. `check_trefftz_consistency.py` writes
the analytic checks. No commits, pushes, or executable changes made in this study.
