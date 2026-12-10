# Fixed-solution structured gradient diagnostic

The six saved solutions from `OFFICIAL_METHOD_CONTROL.md` are reused without
changing Gamma, nodes, connectivity, principal velocity, flow conditions or
official Cp/force corrections. No influence-system solve is repeated. Input
VTK hashes are preserved. Native gradient replay is checked below 1e-7 m/s;
native Cp and integrated coefficients also reproduce the saved results within
1e-8 and 1e-10 respectively.

Thirty field reconstructions cover five methods on both geometries at three
resolutions. The incomplete first export is preserved as
`cad_coarse/native_replay_incomplete`; it is not included in any assessment.
Surface-only VTK export is used because these replay bodies do not recreate
the wake velocity fields required for saving wake geometry.

## Findings

- Disabling forced cell-centered TE gradients severely worsens pressure and
  drag. The fine CAD CD rises to .143410, with Cp minimum -420.800.
- `sharpTE=true` leaves the final fields unchanged in these cases, with the
  existing forced-cell TE treatment retained.
- Using cell-centered gradients everywhere produces negative integrated drag
  and is rejected as a candidate for this configuration.
- The native hybrid gradient responds to a constant potential on boundary
  triangles. An experimental operator `H(g) - g H(1)` removes this response.
  Adding one to all potentials verifies its local derivative invariance to
  below 1e-7 m/s. This does not imply that adding a constant sheet strength
  preserves the physical boundary-value problem for an open vortex sheet.

For the last correction, only two triangles per half-wing change by more than
1e-7 m/s: one at the root/TE corner, the other at the tip/TE corner. The audit
checks that each has an edge with no neighbour. The corresponding maximum
gradient change on the CAD fine right half is 332.013 m/s. The native
Green-Gauss cell implementation omits missing-neighbour edges, while the
hybrid scheme forces that cell reconstruction on TE cells. These observations
identify a boundary consistency issue; affine consistency and the appropriate
physical boundary closure remain unvalidated.

| CAD panels | Corrected CL | Corrected CD | Corrected minimum Cp |
|---:|---:|---:|---:|
| 3072 | .2736209874 | .0058780049 | -.710926 |
| 6912 | .2737437769 | .0057661292 | -.726305 |
| 15552 | .2733160211 | .0056155684 | -.795364 |

The fine CAD minimum improves from -29.919 to -.795 without clipping. However,
the final CD change increases from .807% to 2.611%; eliminating a local spike
does not automatically improve integral convergence. Final CL change is .156%.
The interior Cp RMS remains .028958 and p95 .069021, unchanged to roundoff.
Those exceed .02 and .05. None of the five methods passes all unchanged
criteria on two consecutive refinements. The official-geometry corrected
series also fails, including final CD change 9.095%.

**No production or GUI numerical default is changed.** The constant-response
correction is an isolated diagnostic, not a validated replacement. Next work
must distinguish interior pressure discretization error from boundary
closure, and validate the latter against a known nonconstant potential.

## Reproduce

Use a fresh replay directory for preparation; existing method outputs are
protected against overwrite. Run in the installed WingCAD Python/Julia
environments:

```text
python analysis/flowpanel/sweptwing/prepare_structured_replay.py
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/replay_structured_gradient.jl exports/flowpanel/weber/structured_gradient_replay
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/replay_structured_gradient.jl exports/flowpanel/weber/structured_gradient_replay constant_consistent
python analysis/flowpanel/sweptwing/audit_structured_replay.py
```

[Graphs, all coefficients, criteria and input hashes](results/structured_gradient_replay/report.html).
