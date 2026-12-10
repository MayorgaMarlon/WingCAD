# Frozen configuration and controlled stage checks — 2026-10-20

No production algorithm, mesh, flow condition, or acceptance threshold changed.
Five existing directional meshes and results, the reconstruction/solver/sampling
sources, and the existing sphere audit were SHA256-frozen before evaluation and
checked again afterward. `results/frozen_stage_control/frozen_inputs.json` records
the exact input versions. The script refuses to overwrite a completed audit.

## Known-solution controls

The existing coupled sphere validation is reused explicitly, not relabeled as a
new solve: least-squares Cp error decreases with refinement and reaches RMS
0.0307321 at 5120 panels (pre-existing limit 0.05). This validates the combined
pipeline on a smooth closed sphere; it does not separately clear the wing's
circulation solve or open-edge/wake treatment.

Seventeen headless tests of manufactured gradients and independent affine
sampling passed. Python compilation passed. The actual wing checks below
exercise the same two-ring reconstruction, with no candidate correction.

## Transfer to actual wing meshes

1. Reconstruct saved Gamma with the independent Python implementation, retaining
   the saved principal velocity. The Julia gradient is reproduced with maximum
   component difference below 1.85e-11 m/s; saved Cp, including paired trailing
   edge averaging, is reproduced within 1.10e-12. This rules out a mismatch
   between these two implementations for these data, not a shared method error.
2. Replace Gamma by known fields 1, 1+x, 1+y, 1+z. For an ambient affine vector a,
   the exact local planar surface contribution is
   `-0.5 * (a - n*(n dot a))`. No aerodynamic solve is involved. Constant fields
   yield zero exactly. All-panel and interior-only errors are both retained.
3. Independently test the existing raw panel sampler with constant, normalized
   chord and span coordinate fields. Constants reproduce exactly. Nonconstant
   fields expose the expected piecewise-constant sampling error. These errors
   cannot be subtracted from actual aerodynamic Cp errors.

## Observed reconstruction sensitivity

Interior means x/c and absolute 2y/b both in (0.05, 0.95). Unweighted per-cell
RMS of the manufactured 1+z gradient contribution:

| Sequence | Coarse | Middle | Fine |
|---|---:|---:|---:|
| Chord 24,36,54 at span 24 | 0.00601791 | 0.00372576 | 0.00218989 |
| Span 16,24,36 at chord 36 | 0.00331933 | 0.00372576 | 0.00418395 |

This establishes reconstruction sensitivity without an aerodynamic solve or
inter-mesh pressure sampling. It does NOT establish divergent simultaneous
refinement: chordwise curvature remains unresolved when only span is refined.
The error is against a tangent projection on each planar facet, not an exact
smooth-CAD aerodynamic solution. It cannot be equated to CD error.

The sampling control behaves directionally as expected: normalized span field
RMS falls 0.0151231 -> 0.0102607 -> 0.00657978 with span refinement, while the
normalized chord field remains around 0.010. Therefore the increasing affine
gradient error above is not produced by the report's pressure sampling.

## Decision

Do not deploy a correction or claim wing convergence. The next *isolated*
algorithm experiment should hold these inputs fixed and test stencil dependence
on chordwise curvature and triangle orientation against the affine fields,
before replaying saved wing Gamma. A candidate must improve the known-field
checks without losing constant reproduction, tangency, or trailing-edge
separation, then pass the unchanged wing directional criteria. The aerodynamic
solve is not exonerated by the sphere or by replay agreement; full attribution
of the observed drag variation remains unresolved.

Artifacts: `results/frozen_stage_control/report.html`, `audit.json`, and
`frozen_inputs.json`. No GUI launch, commit or push.
