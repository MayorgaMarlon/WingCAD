# Run the original FLOWPanel reference inside WingCAD

In **Analysis / FLOWPanel → Simulation setup → Execution route**, choose:

- **WingCAD model / selected case**: existing CAD/adaptor workflow.
- **FLOWPanel original reference (fixed conditions)**: original installed Weber
  example, its own geometry and 2,880 triangles, 30 m/s, 4.2°, 1.225 kg/m³.

Press **Run FLOWPanel reference**. A CAD document or prepared WingCAD mesh is
not required. Geometry/resolution/flow editors are disabled for this route;
the installed tutorial defines these conditions. The installed Julia path is
still selectable. Logs, task status and cancellation use the existing QProcess
workflow. Every run goes to a new `exports/flowpanel/reference_app/<uuid>`.

The app first runs `sweptwing/run_reference_app.jl`, then
`package_reference.py`, then `plot_run.py`. These are separate direct workers,
so cancelling kills the active worker and prevents subsequent stages. No
historical result is overwritten. Native output is retained under `native/`;
the app-readable result is under `case/`. Incomplete packaging has no case.toml.

The reference runner executes the original tutorial through its native
postprocessing, suppressing only optional spline-preview plots and excluding
its visualization/comparison-plot block. It does not substitute WingCAD geometry,
mesh, grouped strengths or pressure reconstruction. The original source hash
and overrides are recorded. No ParaView/GUI is started by the worker.

Packaging normalizes the tutorial right-half inward winding and associated
Gamma sign for the common mesh/rigid-wake calculation. Original Cp and force
vectors are preserved and their integrated CL/CD checked. Tables show pressure
CL/CD separately from CL wake/CD Trefftz. Plots identify the reference explicitly
and show that run alone, without experimental/VSPAERO overlays.

The completed run opens in the existing Analysis 3D and Plots tabs. Use View
results to return to 3D. Open case accepts its case/case.toml. Re-running uses
the reference route again; saved reference meshes are rejected by the WingCAD
configure_run function to prevent accidental method changes.

## Verification (2026-11-10)

Executed the actual new Julia command headlessly, packaged the resulting native
fields, and generated all three app plot pages. Output:
`exports/flowpanel/reference_app_validation_20261110/case`.
Original solve: CL 0.27156078, pressure CD 0.00659790; common rigid-wake
postprocessing: CL wake 0.28139532, CD Trefftz 0.00547313.
The pressure coefficients reproduce the saved original tutorial within 1e-9.
Python syntax, pure workflow/table imports, read_case and result-only routing
were checked. No QApplication or VTK was created during verification.

The GUI click-through/rendering itself remains a manual check because of the
previous native VTK crash. This verifies the exact worker chain used by the
button, not an automated interactive GUI test. Existing launchers read current
Python files, so rebuilding their binaries is unnecessary for this UI change.
