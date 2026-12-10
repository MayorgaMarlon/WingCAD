# Local leading-edge insertion control

This fresh solve family starts from `uniform_span_arc`. It retains every original
CAD sample node and every span station. Each original normalized profile arc
interval whose midpoint is below 0.05 receives one additional CAD sample at its
midpoint. This is a fixed geometric rule, not a fit to pressure or reference data.
The added points come from the actual OpenCascade BRep curve, not interpolation
between the old mesh vertices.

Original 3,072 / 6,912 / 15,552 panels become 3,584 / 8,064 / 18,432 panels.
Four, six and ten profile points are inserted per side at each span station.
The insertion count is determined by the fixed arc threshold; refinement ratios
are therefore not exactly constant. No Richardson extrapolation is claimed.

Controls: source CAD is unchanged; every old node is retained within 1e-9 m;
sampled node-to-CAD distance is below 0.001 mm; the connected mirrored grid,
open tips, two-ring LS gradient, geometrically paired wake and flight conditions
remain unchanged. Existing results are preserved in their original folders.

Local faceting near the leading edge changes as the CAD is sampled more finely;
this is deliberately a geometry-discretization test, unlike the diagonal control
which preserved the old planar patches. Integrated forces include the entire
surface, including both tips. Original raw Cp criteria remain unchanged.

## Completed evaluation: rejected

Both refinement pairs fail. The last pair changes CL by 1.81591%, CD by
16.01052%, with raw Cp RMS 0.0277897 and p95 0.0531635. The original family's
last CD change was 10.0190% and Cp RMS 0.0229320: this intervention worsens both.

Conservative regional integration reproduces all saved total coefficients.
The leading-edge/interior-span contribution to the final delta CD rises from
0.000539482 to 0.000864326. Thus the global result does not conceal a successful
stabilization of that region. All tips and trailing-edge panels remain included.

The fine leading-edge maximum aspect measure (longest edge squared divided by
twice area) rises from 51.2604 to 102.6662; minimum triangle quality falls from
0.0338169 to 0.0168844. The intervention refines the CAD contour but simultaneously
increases element anisotropy. This is evidence against calling more nodes alone
a correction, not proof that aspect ratio is the sole cause of the error.

The variant is not enabled in the GUI. A next mesh intervention should control
local spanwise size and chordwise size together; it must be tested with conserved
forces and the same pressure criteria. No convergence is claimed.

[Decision, comparison and regional tables](results/leading_edge_insert_control/report.html)

```text
python analysis/flowpanel/sweptwing/prepare_le_control.py
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_ordered.jl exports/flowpanel/weber/leading_edge_insert_control/coarse exports/flowpanel/weber/leading_edge_insert_control/medium exports/flowpanel/weber/leading_edge_insert_control/fine
python analysis/flowpanel/sweptwing/compare_ordered.py --study exports/flowpanel/weber/leading_edge_insert_control
python analysis/flowpanel/sweptwing/regional_force_control.py --studies leading_edge_insert_control --output analysis/flowpanel/sweptwing/results/leading_edge_insert_regions
```
