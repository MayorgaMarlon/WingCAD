# WingCAD interface

The interface uses a shared light theme, blue primary actions, readable disabled
states and keyboard focus outlines. The 3D views retain their dark backgrounds;
scientific plot typography is unchanged (serif, size 11).

## Design

- **Project**: open/save projects, add components and select them in the tree.
- **Properties**: edit the selected component and its position; apply edits before
  meshing or analysis.
- **Export & data**: export CAD/mesh files and inspect component properties.
- Drag the divider between the tools and 3D view to adjust their width.
- Ctrl+O opens a project; Ctrl+S saves it while the Design controls are available.

## Surface panels

Choose a resolution and generate a surface mesh. This is a mesh inspection
workflow; it does not calculate pressure or make unsupported aircraft solver-ready.

## Aerodynamics / FLOWPanel

The action bar is arranged in two rows to preserve space on narrower screens.
Tooltips explain each action. Configure the route and conditions in Simulation
setup, inspect progress in Task log, and use Results overview / Analysis 3D /
Plots to inspect the selected saved run. Saved results are not updated by editing
the settings; a new simulation is required.

Restart the existing WingCAD launcher to load the changes. No solver settings or
saved numerical results were changed by this interface update. Validation was
limited to compilation, safe imports and source review; the GUI was not launched
automatically because of the previously reported native VTK failure.
