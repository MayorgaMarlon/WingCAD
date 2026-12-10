# Frozen-solution velocity kernel control

The control evaluates all 384 distinct cells intersected by the two displayed
sections (eta 0.041 and 0.163, both surfaces) of the saved 6,144-panel solution.
It reconstructs the actual triangle mesh, solved strengths and geometrically
paired wake. Control points, freestream, gradient and cutoff are held fixed.
No new linear system is solved and no pressure or geometry is smoothed.

The default kernel must reproduce the saved principal velocity before any
sensitivity result is accepted. This gate passed: maximum component difference
1.87939e-12 m/s, raw Cp difference 1.26343e-13.

| Kernel offset parameter | Maximum velocity difference, m/s | Maximum raw Cp difference |
|---|---:|---:|
| 1e-8 (saved default) | 1.87939e-12 | 1.26343e-13 |
| 1e-10 | 7.56213e-5 | 5.98482e-6 |
| 1e-6 | 0.0166689 | 0.00106987 |

The final adjacent-cell Cp jumps previously measured are approximately 0.24–0.26.
Reducing the default regularization by 100 changes Cp by less than 0.000006 at
all sampled targets. This rules out a substantial contribution from the default
evaluation regularization to those jumps in this saved solution. It does not
test the sensitivity of newly solved strengths, other meshes, or the separate
kernel cutoff parameter. No production parameter was changed.

Do not interpret the offset as a simple physical vortex-core radius: the installed
FLOWPanel source uses it in both distance and cross-product denominator terms.
This test uses the existing implementation unchanged.

The pressure problem remains unresolved. Evidence now separates extraction
degeneracies, normal direction, TE pressure averaging, cross-language gradient
reproduction, stencil expansion and evaluation regularization from the remaining
coupled discretization problem. A correction must be validated with the original
directional and simultaneous mesh checks, not merely remove visible spikes.

Reproduction (new preparation directory required):

```text
python analysis/flowpanel/sweptwing/prepare_velocity_kernel.py
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/check_velocity_kernel.jl exports/flowpanel/weber/velocity_kernel_control
```

Raw provenance and numerical audit are stored in
`exports/flowpanel/weber/velocity_kernel_control/input.json` and `audit.toml`.
