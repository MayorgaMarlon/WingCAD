# Pressure correction verification

Four candidate reconstructions were evaluated on the same saved circulation
solutions at 6144, 13824 and 31104 panels. No solver calibration, pressure
clipping, reference-node matching, or replacement of pressure forces by wake
forces was used. These are postprocessing experiments, not new flow solves.

- Free affine intercept: rejected; Cp spikes and drag sensitivity increase.
- Recovered nodal potential: rejected; drag refinement fails.
- Parent quadrilateral differentiation: rejected; drag refinement fails.
- Unfolded neighbour triangles: fixes projection error for an intrinsically
  affine potential on a developable curved surface. This is a partial geometric
  consistency correction, not a verified cure for tip pressure.

The unfolded method reduces the last simultaneous CD change from 5.6125% to
4.3433%, but CL changes 1.0260%, exceeding the unchanged 1% criterion. The
first pair also fails Cp RMS (0.020405 versus 0.02). Five additional saved
cross-refinement solutions were reprocessed with unfolding, including the
held-out span extension c72_s36 -> c72_s54. Tip Cp minima remain about -3.83
and -7.53. No candidate was enabled in Julia or the GUI.

Nine manufactured/invariance tests pass. The existing default Python gradient
continues to match the native Julia baseline: maximum component difference
1.8e-11 on the 6144-panel mesh. The curved-surface test demonstrates why
unfolding is mathematically preferable to planar projection there; it does not
validate singular sharp-edge flow. A diverging pointwise edge peak alone does
not establish numerical failure or its cause. Full forces and interior Cp
stability remain the acceptance checks.

Commands (headless):

```powershell
python -m unittest analysis.flowpanel.sweptwing.test_pressure
python analysis/flowpanel/sweptwing/reconstruct_pressure.py exports/flowpanel/weber/chord_resolved exports/flowpanel/weber/unfolded_gradient --unfold
python analysis/flowpanel/sweptwing/reconstruct_pressure.py exports/flowpanel/weber/stability_cross exports/flowpanel/weber/unfolded_cross --unfold
python analysis/flowpanel/sweptwing/assess_pressure_corrections.py
```

All output directories for reconstruction must be fresh. Use --free-intercept,
--recovered, or --quad separately in place of --unfold for the other experiments,
and their matching output paths listed in assess_pressure_corrections.py.
No combinations are allowed. The report generator expects all completed cases.

[Report, original values and failed checks](results/pressure_corrections/report.html).
The correction requested for the wing is **not complete**. A validated solver
change cannot be inferred from these results.

## Open-tip one-sided quadratic experiment

`validate_tip_gradient.py` tests a narrower change: only triangles incident to
an open boundary receive a three-ring quadratic reconstruction. Interior cells
retain the original two-ring linear reconstruction, and wake edges remain cut.
This is an opt-in Python postprocessing experiment; Julia and GUI defaults are
unchanged. It does not prescribe a new boundary value for circulation.

The manufactured quadratic-potential test verifies the boundary derivative to
1e-11, unchanged interior results, constant-potential gauge invariance and cell
permutation invariance. This corrects polynomial truncation in the test; it
does not establish that quadratic fitting is appropriate for the solved wing.

Nine saved wing solutions were evaluated. The medium-to-fine simultaneous pair
passes the existing criteria (CL 0.953%, CD 4.459%, Cp RMS 0.017638), but the
preceding pair fails Cp RMS (0.020403). Held-out span pairs at chord=36 and 54
fail CD with changes 33.116% and 13.441%. The chord=72 pair still fails Cp RMS.
The simultaneous meshes develop Cp minima from -112.637 to -62.296 and scaled
fit condition numbers around 1097 to 1738. Thus improved polynomial exactness
does not provide a robust aerodynamic correction. The candidate is rejected
for production; there is no validated fix for tip convergence yet.

Reproduce without opening a GUI:

```powershell
python -m unittest analysis.flowpanel.sweptwing.test_pressure
python analysis/flowpanel/sweptwing/validate_tip_gradient.py
```

[Boundary validation report](results/tip_boundary_validation/report.html)
contains all nine cases, unchanged thresholds and input hashes. No pressure
clipping, reference fitting or force-panel removal was used. Further work
must address stencil conditioning and the solved open-edge potential, not
accept a method based solely on one passing refinement pair.

## Ambient affine curvature experiment

The next candidate fits an affine potential in three-dimensional physical
space over the same two-ring wake-cut stencil, then projects its derivative
onto the target triangle. It removes projection bias for an ambient affine
field on curved manufactured meshes. Tests also cover rotation, cell order,
gauge invariance and rank-two planar stencils separated by a wake jump.

This is not the earlier intrinsic unfolding experiment: it infers an ambient
normal derivative from neighbouring triangle centers. That derivative is
poorly identifiable when those centers are almost coplanar. On the wing,
maximum fit condition numbers are 1.87e6, 2.46e6 and 1.48e7 for the three
simultaneous refinements. Cp minima become -993.75, -899.87 and -1408.30;
CD changes by 16.29% and 14.10%. Both successive pairs fail. All nine cases
are retained, and no production method was changed. The candidate is rejected.

```powershell
python -m unittest analysis.flowpanel.sweptwing.test_pressure
python analysis/flowpanel/sweptwing/validate_tip_gradient.py --method ambient_affine
```

[Ambient-fit report](results/tip_ambient_validation/report.html).
The failure demonstrates that smooth-field consistency alone is insufficient:
conditioning must also be validated on the actual meshes and solved potential.
It does not prove that the existing linear reconstruction has the same
conditioning defect, and does not establish mesh convergence.

## Sensitivity control and native-gradient replay

An opt-in `conditioned_ambient` method truncates relative singular values below
1/K. K=10, 100 and 1000 were evaluated separately on all nine saved solutions.
The truncation bounds the retained condition number; it introduces bias and
does not bound absolute error as mesh lengths shrink. The geometry-only filter
preserves linearity in potential and never clips Cp or fits reference forces.
Tests cover nearly planar noisy fields, rotations, permutations, gauge and
planar wake discontinuities. With no flags, the original method is unchanged.

For the same deterministic 1e-6 Vc RMS potential perturbation on 6144 panels,
the unconditioned ambient method yields RMS velocity response 1.5046e-4 V;
K=100 yields 8.4758e-5 V, versus the baseline's 8.1947e-5 V. Stabilization
therefore removes the extra ambient sensitivity but does not outperform the
baseline in this test. Baseline and ambient condition numbers use different
column scalings and should not be directly compared.

All three nine-case validation studies fail complete convergence. The final
simultaneous CD changes are 5.101%, 6.329% and 10.426%, respectively. The
near-threshold K=10 result also fails CL at 1.010%; thresholds were not relaxed.

As an independent check, the native FLOWPanel hybrid gradient was replayed on
the exact same saved mesh and circulation. Existing `topology_gradient!`
selects trailing-edge cells by connectivity, avoiding invalid index-neighbour
assumptions. Reconstructed baseline gradients match stored results within
8.5e-12 m/s across all nine cases. Native replay still fails: the last pair
changes CL 0.284%, CD 5.095%, with Cp RMS 0.022144 and p95 0.050697. This is
a derivative comparison, not a fresh solve or the official reference geometry.

No candidate was enabled in the simulator. The sensitivity control is verified
as an experimental numerical operation, not as an aerodynamic convergence fix.
Further investigation must include the open-tip potential and discretization;
the present evidence does not prove the boundary-value problem is incorrect.

```powershell
python analysis/flowpanel/sweptwing/validate_tip_gradient.py --method conditioned_ambient --condition-limit 10
python analysis/flowpanel/sweptwing/validate_tip_gradient.py --method conditioned_ambient --condition-limit 100
python analysis/flowpanel/sweptwing/validate_tip_gradient.py --method conditioned_ambient --condition-limit 1000
python analysis/flowpanel/sweptwing/check_gradient_sensitivity.py
# Fresh replay directory required; do not overwrite prior inputs/results.
python analysis/flowpanel/sweptwing/prepare_native_gradient.py
$cases = Get-ChildItem exports/flowpanel/weber/native_gradient_replay -Directory | ForEach-Object { $_.FullName }
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/replay_native_gradient.jl @cases
python analysis/flowpanel/sweptwing/validate_tip_gradient.py --method native_topology
python analysis/flowpanel/sweptwing/summarize_gradient_sensitivity.py
```

[Sensitivity and native-gradient report](results/gradient_sensitivity/report.html).
# Controlled span-spacing study

The `uniform_span_arc` study changes only span placement relative to
`arc_resolved`: uniform half-span intervals instead of bounded clustering.
Both keep the actual WingCAD BRep contour sampled by bounded arc length,
mirrored shortest-diagonal triangles, open tips, connected root, linear
least-squares pressure, the same flight conditions and the same panel counts.
The contour coordinates and physical settings were checked at all three levels;
`results/uniform_span_arc/control_audit.json` records mesh-quality diagnostics.
Changing span placement also changes triangle aspect ratios and may change the
chosen shortest diagonal; this is a mesh-distribution study, not an isolated
change to the potential or pressure formula.

| Panels | CL | Inviscid CD | Minimum raw Cp |
|---:|---:|---:|---:|
| 3072 | 0.2500799910 | 0.0049091999 | -0.701841 |
| 6912 | 0.2556971315 | 0.0050327762 | -0.696508 |
| 15552 | 0.2602530778 | 0.0055370093 | -0.800340 |

Final refinement changes CL by 1.7818% and CD by 10.0190%; interior Cp RMS
difference is 0.022932 and p95 is 0.046122. Neither pair passes all unchanged
criteria. **Convergence is not established.** Smaller negative pressure extrema
do not imply stable integrated drag. No pressure clipping or reference fitting
was applied. This variant is not made the GUI default.

Reproduce in a fresh output directory, with the WingCAD Python environment:

```text
python analysis/flowpanel/sweptwing/prepare_ordered.py --connected --triangulation mirrored_shortest --spacing bounded --span-spacing uniform --contour-metric arc --output exports/flowpanel/weber/uniform_span_arc --resolutions coarse:24:16 medium:36:24 fine:54:36
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_ordered.jl exports/flowpanel/weber/uniform_span_arc/coarse exports/flowpanel/weber/uniform_span_arc/medium exports/flowpanel/weber/uniform_span_arc/fine
python analysis/flowpanel/sweptwing/compare_ordered.py --study exports/flowpanel/weber/uniform_span_arc
```

Portable graphs and raw pressure cuts: [report](results/uniform_span_arc/report.html).
Next diagnostic: hold the chord mesh fixed while refining uniform span intervals,
and conversely hold span fixed while refining the contour, to identify which
direction dominates the remaining drag sensitivity.
