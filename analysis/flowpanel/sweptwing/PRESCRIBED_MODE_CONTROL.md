# Analytically prescribed shared potential — 2026-10-20

Same three frozen span meshes, no transfer and no linear-system solve.
Prescribed Gamma is evaluated directly at every centroid:

- Constant: Vc, exact gradient zero.
- Smooth: Vc sin²(pi xi) sin²(pi eta), xi=(x-|y|)/c, eta=2|y|/b.

The smooth field vanishes continuously with zero first derivative at parameter
boundaries. Its analytic ambient derivative is projected onto each facet and
multiplied by -0.5. Both exact and reconstructed gradients are added to exactly
the same induced field. This known derivative is not a known full aerodynamic
solution. Existing wake and kernel settings remain unchanged.

| Span pair | Smooth induced change RMS m/s | Total with exact gradient | Total with reconstructed gradient |
|---|---:|---:|---:|
| 16 → 24 | 10.62473 | 10.65773 | 10.73779 |
| 24 → 36 | 6.91241 | 6.96805 | 7.14527 |

The constant control has zero gradient error and induced changes 5.87201 and
2.18040 m/s RMS. These controls show that a known exact gradient does not remove
the inter-mesh changes in this sampling setup. They do not establish a kernel
defect: each common projected point selects its containing panel's centroid,
so physical evaluation positions still change. Near-boundary velocity gradients
and open-tip effects may matter even for a constant doublet strength.

Critical next distinction: constant-strength rings should cancel on internal
edges, leaving open boundaries. Evaluate that constant control at identical
physical positions on every mesh and compare boundary-only versus full-panel
summation. This can distinguish movement of evaluation points from operator
inconsistency without unknown aerodynamic Gamma or gradient reconstruction.
Do not label the present numbers as exact-solution errors or convergence of the
actual wing, and do not infer that production needs pressure smoothing.

Baseline shared-mode replay errors were zero at reported precision on all
three meshes. Constant-gradient and tangency checks passed; source hashes and
Python compilation passed. No original data or production settings changed.
Results: results/prescribed_mode_control/report.html and audit.json.
