# Frozen-solution surface/wake velocity separation

`decompose_wake_velocity.jl` independently sums the installed FLOWPanel vortex
rings and both oriented wake horseshoes for every actual shedding pair. It uses
the saved strengths, 384 section target cells and original kernel parameters.
The centroid evaluation reproduces saved principal velocities to 3.654e-10 m/s,
passing the mandatory 1e-7 check before output is accepted.

`audit_wake_jumps.py` verifies the input VTK hash and the exact midpoint identity
for every adjacent sample in both surfaces at eta 0.041 and 0.163. Raw Bernoulli
terms plus the saved trailing-edge averaging correction reproduce each Cp jump.

For eta 0.041, upper surface, the final jump is -0.244399:

| Contribution | Cp difference |
|---|---:|
| Surface-induced velocity | -0.103392 |
| Wake-induced velocity | +0.006236 |
| Surface-gradient velocity | -0.151302 |
| Pressure averaging | +0.004059 |

Across the four final jumps, the direct wake contribution has absolute value
0.00109–0.00624, against total jumps of 0.23673–0.26296. Surface and gradient
terms dominate. This is a frozen-strength decomposition, not a claim that the
wake has no influence on the solved potential or that it is correct in every
respect. Contributions are not independently measured physical errors.

No simulation field, production wake, pressure method or GUI default changed.
The remaining correction must address the coupled surface velocity and gradient
discretization. Modifying wake orientation or length to remove these spikes is
not supported by this control. Convergence remains unproven.

[All four final jumps and cell-by-cell data](results/wake_jumps/report.html)

Reproduce after `prepare_velocity_kernel.py` has created the frozen inputs:

```text
julia --startup-file=no --project=analysis/flowpanel analysis/flowpanel/sweptwing/decompose_wake_velocity.jl exports/flowpanel/weber/velocity_kernel_control
python analysis/flowpanel/sweptwing/audit_wake_jumps.py
```

The Julia runner refuses to replace existing `wake_decomposition` outputs.
