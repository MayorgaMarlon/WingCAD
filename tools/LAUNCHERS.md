# Open WingCAD with a double click

The project root contains two locally compiled Windows launchers:

- `WingCAD.exe`: opens the modelling and analysis interface.
- `WingCAD Simulation.exe`: opens the Weber project and the saved c183_s81
  quadratic parent-panel simulation (118,584 triangles, 59,292 parent panels).
  Updated 2026-11-10. Case: `exports/flowpanel/weber/parent_cross_20261101/c183_s81/wingcad_view`.
  It displays existing results without recomputing: CL 0.2549212723,
  inviscid CD 0.0036901489, 30 m/s, 4.2 degrees. This experimental case is
  loaded from saved results. Since 2026-12-09, Run simulation can rerun this
  mesh with the grouped-panel solver and the same quadratic reconstruction.
  Speed, angle of attack and density use the current Simulation setup values.
  A fresh `runs/<id>` directory preserves the original results. Large meshes
  require substantial memory and runtime; the task log shows solve and pressure
  reconstruction as separate stages. Geometry edits still require a new mesh.

The packaged Cp/forces and plots use the quadratic reconstruction in
`parent_cross_final_20261101/c183_s81`, not the linear coefficients in the
raw solve audit. Mesh hashes, direct principal velocity, Bernoulli and the
exported force coefficients are checked by `export_parent_view.py`. Recent
tip audits do not constitute new solutions and do not replace this saved case.
Global stabilization under tested criteria does not establish local tip
convergence or physical validation.

Keep both executables in the project folder. Create Windows shortcuts if you
want to launch them from elsewhere. In Analysis, use **Open case** to select
another saved simulation, **View results** for 3D, and **View plots** for plots.

These are launchers for this installation, not standalone portable bundles.
They require `%USERPROFILE%\miniconda3\envs\wingcad\pythonw.exe` and the
project files. Each launch saves a log in `exports/launcher/`.

Build with `tools/build_launchers.ps1` where PowerShell script execution is
allowed. Alternatively, run these commands from the project root in PowerShell
without changing the machine's execution policy:

```powershell
& "$env:WINDIR\Microsoft.NET\Framework64\v4.0.30319\csc.exe" /nologo /target:winexe /reference:System.Windows.Forms.dll /out:WingCAD.exe tools\WingCADLauncher.cs
Copy-Item -LiteralPath .\WingCAD.exe -Destination '.\WingCAD Simulation.exe'
```

Both executables accept `--check` to validate required paths without starting
Python or the GUI (exit code 0 means success). Compilation, Python syntax,
CLI help and path checks are verified; a new graphical runtime test was not
performed because of the earlier native VTK crash.
