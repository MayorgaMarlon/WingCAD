# Fixed-solution root connectivity control

Six saved cases completed: independent WingCAD CAD and official geometry,
each at coarse, medium and fine resolution. This is a pressure reconstruction
experiment, not a new flow solve or a production solver change.

`prepare_root_control.py` preserves every triangle's coordinates and cell order.
Right-half winding and Gamma are both reversed to use a common outward-normal
convention. The disconnected and welded variants then have identical normals,
strengths and principal velocities. Only duplicate root vertex IDs are merged;
maximum coordinate displacement is checked below 1e-10 m. Actual trailing-edge
pairs and original four-panel pressure correction groups are retained.

`replay_root_control.jl` checks the disconnected gradient against the saved
native gradient below 1e-7 m/s and Cp/force below 1e-8 before accepting a welded
result. All six cases passed. Surface integrals were independently checked in
`audit_root_control.py`. This validates the orientation conversion rather than
assuming that reversing cell winding alone is sufficient.

## Findings

WingCAD fine (15,552 triangles):

| Quantity | Separate root IDs | Shared root IDs |
|---|---:|---:|
| CL | 0.2732902514 | 0.2726263136 |
| CD inviscid | 0.0059664847 | 0.0055414034 |
| Minimum Cp | -29.919213 | -0.795364 |
| Medium-to-fine interior Cp RMS | 0.0289580 | 0.0289580 |
| Medium-to-fine interior Cp p95 | 0.0690210 | 0.0690210 |

The root connectivity accounts for the extreme local pressure spike in this
saved solution. It does not account for the remaining interior refinement
variation. Shared-root CAD CL changes 0.00927% then 0.16177%; CD changes
0.52082% then 0.89026%. These pass the integral criteria, but both pressure
pairs fail the unchanged RMS <=0.02 and p95 <=0.05 requirements.

The official fine case also loses its extreme root spike (Cp minimum -12.0754
to -1.72955), but its shared-root CD changes 7.8776% on the last refinement;
its interior pressure check also fails. Root welding alone is not an accepted
convergence fix, and a root crease is not a smooth surface.

No panels are removed from force integration. No pressure clipping or smoothing
is applied. Fixed interior sampling uses x/c 0.01–0.99 and eta 0.05–0.95 on
both right-half surfaces, as in earlier checks. Two successive passing pairs
remain required. The GUI/production solver is unchanged.

Next work should isolate chordwise versus spanwise refinement and the interior
velocity/gradient cancellation, holding the selected reconstruction fixed.
Increasing both mesh counts while simultaneously changing the pressure method
would obscure this remaining error. This experiment does not establish a
continuum solution or agreement with the tabulated tutorial coefficients.

[All cases, checks and changed regions](results/root_connectivity_control/report.html)

Reproduction (preparation and Julia reject existing output directories):

```text
python analysis/flowpanel/sweptwing/prepare_root_control.py
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/replay_root_control.jl exports/flowpanel/weber/root_connectivity_control
python analysis/flowpanel/sweptwing/audit_root_control.py
```
