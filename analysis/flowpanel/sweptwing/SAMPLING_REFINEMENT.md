# Fixed-grid pressure representation control

`audit_sampling_refinement.py` runs exact constant, chord-linear, span-linear
and quadratic scalar fields through the existing raw-cell sampler on all three
meshes of `chord_resolved` and `uniform_span_arc`. It preserves the original
121 by 25 fixed interior positions and both surfaces. Input hashes are recorded.

The constant field reproduces exactly in every mesh. On `chord_resolved`, the
span-linear unit-gradient field has intermesh RMS differences 0.0257339 then
0.0159668, although its centroid values are exact. The chord-linear field gives
0.0080711 then 0.0052335. The existing actual Cp RMS values, independently
reproduced by this script, are 0.0204031 then 0.0176379.

These manufactured scalar values are not actual Cp error estimates: physical
pressure gradients vary in position and direction. Similar numerical magnitudes
do not establish how much of actual Cp variation is representation error.
Subtracting RMS values, changing tolerances, or declaring pressure converged
would be unjustified. The coordinate-error cross moment is also retained because
directional contributions are not statistically independent.

The uniform-span family exhibits representation variation too: its last-pair
unit chord and span gradient RMS values are 0.0114246 and 0.0112879, versus actual
Cp RMS 0.0229320. Changing span distribution does not remove the representation
issue.

No field or production solver was modified. Original convergence verdicts remain
unchanged. In particular the latest `chord_resolved` CL and CD changes are 1.006%
and 5.6125%; these integral checks are independent of the section plotting issue.

This control establishes that raw piecewise-constant intermesh pressure metrics
include both discretization and representation changes. A future reconstructed
comparison must first reproduce manufactured fields and must remain supplemental
to the unchanged raw and force checks, rather than be used to hide their failure.

[Tables](results/sampling_refinement/report.html)

[Inputs and complete diagnostics](results/sampling_refinement/audit.json)
