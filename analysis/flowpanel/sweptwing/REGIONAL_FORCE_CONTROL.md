# Conservative force-change localization

Six saved solutions were partitioned into fixed chord intervals 0–0.05,
0.05–0.95, 0.95–1 and fixed absolute half-span intervals with the same bounds.
Both half-wings and both surfaces are included. Each triangle is clipped against
the region boundaries; fractions use polygon area in (x/c, |2y/b|), proportional
to physical area on each planar triangle. No centroid-based panel selection is
used. All fractions sum to one, regional forces sum to saved total forces, and
regional CL/CD sum to saved coefficients to 1e-10. No panels are discarded.

Two geometry tests passed: an analytically partitioned triangle and winding
invariance. Input hashes and all signed contributions are in the audit JSON.

## Results

For `chord_resolved`, medium to fine (13,824 to 31,104 panels):

* Total delta CD: +0.000267772.
* Leading-edge strip, excluding root and tip bands: +0.000472982.
* Entire tip band: -0.000407340 (opposes the leading-edge change).
* Entire trailing-edge strip: -0.000006965 (small net contribution).
* Total delta CL: +0.002644231; middle chord/interior span contributes
  +0.002539345, approximately 96% of the signed total.

For `uniform_span_arc`, the final total delta CD is +0.000504233; its
leading-edge/interior-span region contributes +0.000539482. The leading-edge
contribution thus appears in both mesh families. Its trailing-edge/interior-span
region contributes -0.000147206, showing the regional cancellations differ.

These signed changes are not absolute physical errors and their percentages
need not lie between 0 and 100. Some regions compensate others. This does not
justify excluding tip forces or changing the physical boundary condition.

The global instability cannot be attributed solely to the visually conspicuous
TE spikes. The next controlled correction should prioritize leading-edge
surface representation/velocity/gradient consistency while retaining the full
surface integration and monitoring interior lift. Results remain unconverged.

[All tables](results/regional_force_control/report.html)

```text
python -m unittest analysis.flowpanel.sweptwing.test_regional_force_control
python analysis/flowpanel/sweptwing/regional_force_control.py
```
