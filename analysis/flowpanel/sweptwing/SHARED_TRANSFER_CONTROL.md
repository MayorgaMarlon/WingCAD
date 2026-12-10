# Shared-strength cross-mesh transfer — attribution inconclusive

Transfers the c36_s24 shared strength onto c36_s36 using the existing local
affine sampler with fixed 8 and 16 neighbors. Each half-span is treated
separately; upper-source data define the shared field on both target faces.
The original fine-mesh induced-velocity and gradient operators, wake and
sampling map are held fixed. No flow solve or production modification.

Affine reproduction passes to 5.8e-15, but 148 target centroids per half-wing
lie outside the source centroid hull (count includes both surfaces). They are
extrapolated, not discarded. Roundtrip strength RMS/(Vc) is 0.005867 for 8
neighbors and 0.007043 for 16. These are transfer checks, not exact error bounds.

The baseline fine shared velocity is reproduced exactly in this execution.
The algebraic split is verified: [fine field - transferred field on fine] +
[transferred field on fine - coarse field] = original inter-mesh change.
The second term includes operator, transfer and original sampling changes.

| Neighbors | Potential-on-fine velocity change RMS m/s | Operator+transfer RMS m/s | Original shared change RMS m/s |
|---|---:|---:|---:|
| 8 | 8.51004 | 8.52315 | 0.824319 |
| 16 | 7.97898 | 7.98554 | 0.824319 |

The two transferred velocity results differ by **6.22770 m/s RMS**, much larger
than the signal being decomposed. Large individual contributions cancel; their
size cannot be interpreted as independent errors. This diagnostic does NOT
establish whether the potential solution or velocity operator dominates.

Decision: reject this transfer-based attribution. Do not tune interpolation
until a desired aerodynamic answer appears. A subsequent operator test should
use a prescribed smooth shared potential sampled analytically on every mesh,
eliminating transfer error; that can assess consistency but cannot itself prove
the solved wing potential is correct. Production remains untouched.

Artifacts: results/shared_transfer_control/report.html and audit.json.
Input hashes verified, affine controls and algebraic closure passed; Python
compilation passed. No GUI, commit or push.
