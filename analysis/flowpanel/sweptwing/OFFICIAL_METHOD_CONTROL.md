# Official-method identity and independent CAD refinement

## Verified identity

`verify_official_adapter.jl` executes the numerical portion of the installed
official swept-wing example, exports its nodes without changing their order,
and calls the existing `run_ordered` adapter with `legacy_flowpanel`.
Spline previews are disabled; no GUI or VTK runtime is launched.

The successful run is `exports/flowpanel/weber/official_adapter_identity_run2`.
The initial attempt stopped on an incorrect node-access API before running the
adapter; it is preserved separately. The node access now uses `gt.get_node`.

For 2880 panels, both paths give CL=0.2715607829840911 and
CD=0.006597903105963465. Maximum differences in normals, U, Ugradmu, Cp and F
were zero, as were the integrated coefficient differences. Acceptance limits
were 1e-8 for Cp and F, 1e-12 for normals, and 1e-10 for CL/CD. This verifies
the structured adapter with official processing, not the alternative LS method.

## Two separately assessed refinement sequences

| Geometry | Panels | CL | CD |
|---|---:|---:|---:|
| WingCAD | 3072 | 0.273618664 | 0.005909646 |
| WingCAD | 6912 | 0.273732572 | 0.005918718 |
| WingCAD | 15552 | 0.273290251 | 0.005966485 |
| Official | 2880 | 0.271560783 | 0.006597903 |
| Official | 6912 | 0.271943040 | 0.006320018 |
| Official | 15552 | 0.271427046 | 0.005928589 |

WingCAD uses its own CAD contour, bounded arc-length stations, uniform span
stations, and the official structured two-half topology and processing. The
official series retains its geometry and station-distribution laws, changing
only resolution. Both use 30 m/s, 4.2 degrees and density 1.225 kg/m^3.
The in-place linear solver is validated against the official solve by identity.

On the last CAD refinement, CL changes 0.16159% and CD 0.80705%, but Cp RMS
is 0.028958 and p95 0.069021. Both pairs satisfy the integrated coefficient
limits, but neither passes the pressure limits. The official sequence also
fails: final CD change 6.19348%, Cp RMS 0.031425 and p95 0.076155.
**Neither sequence establishes complete engineering convergence.** Limits
remain CL 1%, CD 5%, Cp RMS .02, p95 .05, on two successive pairs.

The fine-grid Cp minimum occurs near the root/trailing-edge junction in both
series: WingCAD -29.919 at x/c=.99873, |eta|=.01852; official -12.075 at
x/c=.99830, |eta|=.03367. These extrema are not clipped. All panel forces are
retained. They are outside the pre-existing interior Cp comparison domain;
failure inside that domain remains an additional unresolved issue.

The audit verifies the four-panel TE correction groups using actual edge
connectivity, including adjacency of the index-offset triangles. Their Cp
spreads are below 1e-10 for every case. This rules out incorrect TE group
selection in these structured cases; it does not validate the local velocity
reconstruction. Raw Cp before TE averaging and maximum gradient speeds are
also retained in the audit.

The improvement relative to the earlier LS runs cannot be attributed solely
to pressure reconstruction: topology, root indexing and triangle diagonals
also changed to restore the official organization. No production GUI defaults
were changed. The reference's published coarse CD is not a continuum target:
its value changes under its own refinement.

## Reproduce (fresh output directories required)

```text
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/verify_official_adapter.jl exports/flowpanel/weber/official_adapter_identity_run2
python analysis/flowpanel/sweptwing/prepare_ordered.py --pressure-mode legacy_flowpanel --spacing bounded --span-spacing uniform --contour-metric arc --output exports/flowpanel/weber/cad_official_method --resolutions coarse:24:16 medium:36:24 fine:54:36
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/solve_ordered.jl exports/flowpanel/weber/cad_official_method/coarse exports/flowpanel/weber/cad_official_method/medium exports/flowpanel/weber/cad_official_method/fine
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/refine_official.jl exports/flowpanel/weber/official_refinement
python analysis/flowpanel/sweptwing/audit_official_control.py
```

[Portable report, separate graphs, CSV and input hashes](results/official_method_control/report.html).
The original directional cross meshes remain prepared but unsolved; they were
not substituted for this prioritized official-method control.
