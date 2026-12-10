# Ordered surface panels

Open a project, apply its component edits, and select **Surface panels**.
Choose **coarse**, **medium**, or **fine**, then **Generate surface panels**.
The viewer supports rotation, zoom, Fit view and mesh edges. The worker runs
outside the GUI process and can be cancelled. Each generation preserves a
project snapshot under `exports/panel_meshes/<id>`; editing or opening a project
does not update an already displayed snapshot. Generate again to update it.

The existing WingCAD.exe launcher reads the current project source; close and
reopen WingCAD to obtain this tab. No executable rebuild is required.

## Geometry and files

Nonplanar rectangular CAD face parameter domains receive cosine-distributed
UV grids (24×12, 48×24 or 72×36 intervals per face). Each grid cell is split
into two triangles. These are parameter-space directions, not necessarily
physical chordwise/spanwise arc-length directions. This generic method does
not replace the dedicated Weber mesher.

Planar and trimmed closures use OpenCascade triangulation. Collapsed pole
triangles with zero area are discarded. Face orientation is respected;
positions are obtained from the placed CAD surfaces. Output coordinates are
meters. `panels.vtk` contains triangles, normals and component IDs;
`panels.npz` additionally contains areas and an ordered/fallback mask.
`mesh.json` lists every face and the method used for it.

## Scope

This is a component-wise surface panel mesh for inspection, not an aerodynamic
case: seams are not welded, overlapping component surfaces are not trimmed,
trailing-edge Kutta pairs and wakes are not generated. No Cp, CL or CD is
computed. Accordingly this tab does not enable the FLOWPanel Run button for
unsupported aircraft. Full-aircraft simulation requires those additional
topology and wake steps. Panel colors in the preview are uniform, not pressure.

## Headless reproduction

```text
python tools/prepare_panel_mesh.py examples/02_manta_uav.wingcad exports/my_panels --resolution medium
python tools/check_example_panels.py
```

The second command generates all nine examples and PNG figures, checks finite
coordinates, nonzero areas, unit normals, connectivity bounds, increased ordered
panel count with resolution and a physical translation test. It uses neither
QApplication nor VTK. It does not establish aerodynamic suitability or mesh
convergence. Images are in `reports/ordered_panel_figures`.
