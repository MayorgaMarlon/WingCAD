# Curved-field exactness versus stability — 2026-10-20

This reuses the existing `ambient_affine=True` reconstruction on the five new
frozen directional meshes. It is not a new algorithm or a repetition of the
older nine-mesh study: it directly tests whether removing the affine-field
error identified in the current frozen control fixes this family's pressure.
Same nodes, solved potential, principal velocity, TE averaging and criteria.

All three ambient coordinate fields are reproduced to roundoff (global RMS
below 4.6e-14). Constants and tangency pass. Nevertheless all four directional
comparisons fail. Last chord pair: CD changes 50.1001%, Cp RMS 0.0439277.
Last span pair: CD changes 34.9245%, Cp RMS 0.0286319. Minimum Cp ranges from
-135 to -637; none of these values were clipped. The variant is rejected.

The maximum ambient fit condition ranges from about 200,000 to 849,000. These
condition numbers use different matrix scaling from the baseline and must not
be directly compared to baseline condition numbers.

An independent perturbation check on c36_s24 uses zero-mean Gaussian vectors
with seeds 17,29,43, each normalized to RMS 1e-6 Vc = 1.49352e-5. Both operators
receive exactly the same vector. Because the operators are linear, applying
the perturbation alone measures their velocity response without subtractive
cancellation. Ambient velocity RMS response is 2.06–2.21 times baseline.
This is sensitivity, not a measurement of the actual potential error, and
does not alone explain the extreme Cp values quantitatively.

Decision: affine consistency on curved geometry is insufficient to select a
production correction. Do not promote the candidate or continue refining it
solely to match FLOWPanel. Earlier conditioned-ambient studies also failed
the complete convergence criteria, so repeating arbitrary cutoff sweeps is
not justified. A future change needs both controlled accuracy and perturbation
stability, followed by unchanged aerodynamic checks. The solved potential and
its coupling to induced velocity remain possible contributors, not exonerated.

Frozen input hashes were checked before and after the five-case replay. The
13 pressure unit tests and Python compilation pass. No GUI, commit or push.
Raw results: `results/ambient_frozen_control/audit.json`, `noise.json`, report.html.
