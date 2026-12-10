"""Ordered CAD-face surface panels, independent of the aerodynamic adapters.

Rectangular untrimmed parameter domains are sampled in UV; trimmed/planar
closures retain OCC triangles. Component intersections are NOT fused or removed.
"""
import json
from pathlib import Path
import numpy as np
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepTools import BRepTools
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRep import BRep_Tool
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED, TopAbs_IN, TopAbs_ON
from OCP.TopoDS import TopoDS
from OCP.TopLoc import TopLoc_Location
from OCP.GeomAbs import GeomAbs_Plane
from OCP.gp import gp_Pnt2d

RESOLUTIONS = {'coarse': (24, 12), 'medium': (48, 24), 'fine': (72, 36)}


def build(document, resolution='coarse'):
    nu, nv = RESOLUTIONS[resolution]
    vertices, cells, components, ordered = [], [], [], []
    face_records = []
    def append(points, indices, component, structured, reverse):
        points = np.asarray(points, dtype=float) / 1000.0
        offset = len(vertices)
        vertices.extend(points.tolist())
        for indices3 in indices:
            t = list(indices3)
            if reverse:
                t[1], t[2] = t[2], t[1]
            xyz = points[t]
            if np.linalg.norm(np.cross(xyz[1]-xyz[0], xyz[2]-xyz[0])) <= 1e-16:
                continue  # collapsed pole, not a finite-area panel
            cells.append([offset+i for i in t])
            components.append(component)
            ordered.append(int(structured))

    for ci, obj in enumerate(document.objetos):
        if not obj.visible:
            continue
        if obj.shape is None or obj.shape.IsNull():
            raise ValueError(f'Apply geometry edits first: {obj.nombre}')
        mesher = BRepMesh_IncrementalMesh(obj.shape, 1., False, .25, False)
        if not mesher.IsDone():
            raise ValueError(f'Unable to mesh {obj.nombre}')
        faces = TopExp_Explorer(obj.shape, TopAbs_FACE)
        while faces.More():
            face = TopoDS.Face_s(faces.Current())
            surface = BRepAdaptor_Surface(face, True)
            u0, u1, v0, v1 = BRepTools.UVBounds_s(face)
            rectangular = surface.GetType() != GeomAbs_Plane
            # Reject domains with trimmed holes/boundaries rather than bridge them.
            if rectangular:
                for u in np.linspace(u0, u1, nu+1):
                    for v in np.linspace(v0, v1, nv+1):
                        state = BRepClass_FaceClassifier(face, gp_Pnt2d(float(u), float(v)), 1e-7).State()
                        if state not in (TopAbs_IN, TopAbs_ON):
                            rectangular = False
                            break
                    if not rectangular:
                        break
            before = len(cells)
            if rectangular:
                # Cosine grading resolves both ends of each CAD parameter direction.
                s = .5*(1-np.cos(np.linspace(0, np.pi, nu+1)))
                t = .5*(1-np.cos(np.linspace(0, np.pi, nv+1)))
                points = []
                for u in u0+(u1-u0)*s:
                    for v in v0+(v1-v0)*t:
                        p = surface.Value(float(u), float(v))
                        points.append([p.X(), p.Y(), p.Z()])
                ids = []
                for i in range(nu):
                    for j in range(nv):
                        a = i*(nv+1)+j
                        b, c, d = a+nv+1, a+nv+2, a+1
                        ids.extend([(a,b,c), (a,c,d)])
                append(points, ids, ci, True, face.Orientation() == TopAbs_REVERSED)
            else:
                loc = TopLoc_Location()
                mesh = BRep_Tool.Triangulation_s(face, loc)
                if mesh is None:
                    raise ValueError(f'Missing closure mesh: {obj.nombre}')
                points = []
                for k in range(1, mesh.NbNodes()+1):
                    p = mesh.Node(k).Transformed(loc.Transformation())
                    points.append([p.X(), p.Y(), p.Z()])
                ids = [[i-1 for i in mesh.Triangle(k).Get()] for k in range(1,mesh.NbTriangles()+1)]
                append(points, ids, ci, False,
                       (face.Orientation() == TopAbs_REVERSED) != loc.Transformation().IsNegative())
            face_records.append({'component': obj.nombre, 'ordered': rectangular, 'triangles': len(cells)-before})
            faces.Next()
    nodes = np.asarray(vertices)
    triangles = np.asarray(cells, dtype=int)
    if not len(triangles):
        raise ValueError('No visible surfaces to mesh.')
    xyz = nodes[triangles]
    cross = np.cross(xyz[:,1]-xyz[:,0], xyz[:,2]-xyz[:,0])
    double_area = np.linalg.norm(cross, axis=1)
    assert np.isfinite(nodes).all() and np.all(double_area > 0)
    return dict(nodes=nodes, triangles=triangles, normals=cross/double_area[:,None],
                areas=double_area/2, component=np.asarray(components), ordered=np.asarray(ordered),
                faces=face_records, resolution=resolution)


def save(mesh, folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(folder/'panels.npz', **{k:v for k,v in mesh.items() if isinstance(v,np.ndarray)})
    nodes, cells = mesh['nodes'], mesh['triangles']
    with (folder/'panels.vtk').open('w', encoding='ascii') as f:
        f.write('# vtk DataFile Version 3.0\nWingCAD ordered CAD panels, meters\nASCII\nDATASET UNSTRUCTURED_GRID\n')
        f.write(f'POINTS {len(nodes)} double\n')
        np.savetxt(f, nodes, fmt='%.12g')
        f.write(f'CELLS {len(cells)} {4*len(cells)}\n')
        np.savetxt(f, np.column_stack((np.full(len(cells),3),cells)), fmt='%d')
        f.write(f'CELL_TYPES {len(cells)}\n'+'5\n'*len(cells))
        f.write(f'CELL_DATA {len(cells)}\nNORMALS normals double\n')
        np.savetxt(f, mesh['normals'], fmt='%.12g')
        for key in ('component','ordered'):
            f.write(f'SCALARS {key} int 1\nLOOKUP_TABLE default\n')
            np.savetxt(f, mesh[key], fmt='%d')
    report = dict(resolution=mesh['resolution'], triangles=len(cells),
                  ordered_triangles=int(mesh['ordered'].sum()), faces=mesh['faces'],
                  units='m', solver_ready=False,
                  limitations='Independent CAD faces/components; seams not welded, intersections not trimmed; no wake or Kutta pairing. Planar/trimmed closures use OCC triangles. No Cp computed.')
    (folder/'mesh.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    return folder/'panels.vtk'
