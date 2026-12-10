# Saved 6,144-panel pressure spikes

The GUI validation run and `chord_resolved/coarse` have identical VTK SHA256
72d2e9b1b633e407316048ccb159a70e8afb91f686d72f26ab7d3b520ec9d1a5.
`audit_section_spikes.py` traces the two displayed sections to cell IDs,
reproduces the saved Julia LS gradient independently in Python (maximum
difference 1.78453e-11 m/s), checks paired trailing-edge pressure averaging,
and checks force construction. No saved solution is altered.

For the upper section eta=0.041, the last adjacent-cell Cp jump is -0.244399:

| Exact difference contribution | Value |
|---|---:|
| Principal velocity | -0.097156 |
| Surface gradient velocity | -0.151302 |
| Trailing-edge Cp averaging | +0.004059 |

The triangles share an edge and their normal angle is zero. The corresponding
lower-surface jump is -0.262961. Both eta=0.163 sections show the same pattern.
This rules out a reversed normal and pressure averaging as dominant explanations
for these four final jumps, but does not establish which velocity discretization
is correct. The midpoint Bernoulli difference decomposition is algebraically
exact; its terms are not independent physical error estimates.

The extraction helper now deduplicates intersections through a vertex and uses
half-open ownership at shared span rows. Three regression tests cover vertex
cuts, shared rows and surface separation. This correction must not be presented
as a fix for the stored pressure oscillations. Raw pressure values are retained.

## Rejected three-ring reconstruction

As a controlled intervention, `reconstruct_pressure.py --rings 3` was applied
to all three `chord_resolved` solutions, preserving solved strengths, principal
velocities, geometry and actual wake pairs. Outputs are separate in
`exports/flowpanel/weber/linear_three_ring_control` and explicitly marked
experimental. No GUI/default solver change was made.

Latest refinement: CL change 1.40183%, CD change 9.24675%, Cp RMS 0.0231525,
Cp p95 0.0416701. Both refinement pairs fail the original acceptance criteria.
Increasing the stencil alone is rejected. It also worsens fine minimum Cp to
-2.75161. The previous two-ring last-pair Cp RMS was about 0.01764.

27 headless regression tests passed, including pressure, wake, workflow,
tables and section extraction. Remaining work is a coupled velocity/gradient
discretization correction; neither pressure smoothing nor an enlarged stencil
is established as a valid solution.

[Cell-level pressure plot](results/section_spikes/cell_pressure.png)

[Traceable section values](results/section_spikes/cells.csv)

[Raw diagnostics](results/section_spikes/audit.json)
