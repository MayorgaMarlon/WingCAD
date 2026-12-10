# Equal-panel-count aspect redistribution

The parent `uniform_span_arc` uses (profile intervals per side, half-span
intervals) of (24,16), (36,24), (54,36). This control uses (12,32), (18,48),
(27,72). Both have 3,072, 6,912 and 15,552 triangles, with constant 1.5 interval
count refinement ratios in each direction within each family.

Both sample the actual WingCAD BRep with bounded profile arc spacing, uniform
span spacing, connected mirrored shortest-diagonal triangles, open tips and
the same two-ring LS pressure reconstruction and rigid wake. Physical conditions
and all acceptance limits are unchanged. No reference nodes are introduced.

This is a redistribution control, not the same-node experiment: coarser chord
sampling changes profile faceting while finer span sampling reduces anisotropy.
Leading-edge maximum aspect measures are 9.9924, 11.3852, 12.2192 instead of
48.1074, 50.2274, 51.2604. It must not be accepted simply because elements look
better. Solver, Cp and full-force refinement checks decide the outcome.

## Completed outcome: rejected as a convergence correction

| Panels | CL | Inviscid CD |
|---:|---:|---:|
| 3072 | 0.2411504532 | 0.0073275322 |
| 6912 | 0.2466567863 | 0.0041464981 |
| 15552 | 0.2508114998 | 0.0029583189 |

Both pairs fail unchanged criteria. Last changes: CL 1.68441%, CD 28.65501%,
raw Cp RMS 0.0268501, p95 0.0542038. First CD change is 43.4121%.
No-flow and force integration checks passed; these do not establish mesh
convergence. The direction of CD drift reverses relative to the original family.

Conservative regional integration reproduces the final total delta CD of
-0.001188179. Middle-chord/interior-span contributes -0.000435736 and
trailing-edge/interior-span -0.000389936, while leading-edge/interior-span
contributes -0.000090020. All surface panels remain integrated.

Less elongated triangles do not solve the coupled discretization problem.
Because chord resolution was reduced at fixed total count, this does not prove
that element aspect is unimportant. It rejects this redistribution as a fix.
No new geometry or pressure defaults were enabled in the GUI.

[Full comparison and regional tables](results/aspect_redistribution_control/report.html)

```text
python analysis/flowpanel/sweptwing/prepare_ordered.py --connected --triangulation mirrored_shortest --spacing bounded --span-spacing uniform --contour-metric arc --output exports/flowpanel/weber/aspect_redistribution_control --resolutions coarse:12:32 medium:18:48 fine:27:72
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_ordered.jl exports/flowpanel/weber/aspect_redistribution_control/coarse exports/flowpanel/weber/aspect_redistribution_control/medium exports/flowpanel/weber/aspect_redistribution_control/fine
python analysis/flowpanel/sweptwing/compare_ordered.py --study exports/flowpanel/weber/aspect_redistribution_control
python analysis/flowpanel/sweptwing/regional_force_control.py --studies aspect_redistribution_control --output analysis/flowpanel/sweptwing/results/aspect_redistribution_regions
python analysis/flowpanel/sweptwing/report_aspect_control.py
```
