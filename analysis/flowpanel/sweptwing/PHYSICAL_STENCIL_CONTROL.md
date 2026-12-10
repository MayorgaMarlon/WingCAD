# Distance-selected neighbor control — rejected

The completed experiment uses the five frozen directional meshes, saved Gamma,
principal velocity, two-sided TE pressure averaging and unchanged convergence
criteria. No new flow solve, mesh generation, clipping or reference fitting.

The sole candidate selects up to 12 nearest connected centroids within four
topological rings, retaining the original weighted linear tangent fit. TE edges
are blocked; neighbors must have normal dot product above 0.5 relative to the
target. Boundary cells have 8–12 neighbors. Parameters are fixed, not searched
against reference coefficients.

Constant, planar affine, tangency and blocked-edge potential-jump controls pass.
However, the manufactured 1+z interior-gradient RMS increases on all five wing
meshes relative to the original operator. For c36_s24 it rises from 0.00372576
to 0.00540213. Thus this is not an accepted reconstruction improvement.

Frozen aerodynamic replay also fails every directional acceptance pair. Last
chord refinement: CL 1.90091%, CD 19.4380%, Cp RMS 0.0249926. Last span
refinement: CL 0.625578%, CD 6.40294%, Cp RMS 0.0182986. The improvement in span
CD stability (baseline 33.899%) is insufficient: chord CD stability worsens
(baseline 13.7482%), and known-field accuracy deteriorates.

All original frozen hashes and the candidate source hash were verified after
completion. `physical_stencil_control.py` refuses to overwrite its results.
`report_physical_stencil.py` creates a separate comparison without changing raw
outputs. No production code was changed, no convergence claimed.

This rules out this specific distance/neighbor-count policy as a remedy. It does
not rule out all alternative stencils or identify a unique cause of drag error.
Do not tune neighbor counts to the tutorial coefficients. Any further proposal
must be justified by known-field consistency, including curvature and boundary
behavior, before adoption.
