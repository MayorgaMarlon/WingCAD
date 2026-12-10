"""Headless CAD tessellation figures; these are not solver-ready meshes."""
from pathlib import Path
import sys
import json
import hashlib
import zipfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRep import BRep_Tool
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
from OCP.TopoDS import TopoDS
from OCP.TopLoc import TopLoc_Location

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from app.application import AeroApplication

OUT = ROOT / 'reports/example_panel_figures'
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family': 'serif', 'font.size': 11,
                     'axes.titlesize': 11, 'figure.titlesize': 11})
names = ['Conventional aircraft', 'Manta UAV', 'Sierra glider',
         'Kestrel twin-boom UAV', 'Orbit box-wing', 'Atlas cargo aircraft',
         'Aurora airliner']
records = []
for index, title in enumerate(names, 1):
    path = next((ROOT / 'examples').glob(f'{index:02d}_*.wingcad'))
    doc = AeroApplication().abrir_proyecto(path)
    triangles = []
    for obj in doc.objetos:
        if not obj.visible:
            continue
        shape = obj.shape
        mesher = BRepMesh_IncrementalMesh(shape, 3.0, False, .3, False)
        assert mesher.IsDone()
        faces = TopExp_Explorer(shape, TopAbs_FACE)
        while faces.More():
            face = TopoDS.Face_s(faces.Current())
            loc = TopLoc_Location()
            mesh = BRep_Tool.Triangulation_s(face, loc)
            assert mesh is not None and mesh.NbTriangles() > 0
            points = []
            for k in range(1, mesh.NbNodes()+1):
                p = mesh.Node(k).Transformed(loc.Transformation())
                points.append((p.X(), p.Y(), p.Z()))
            points = np.asarray(points) / 1000
            for k in range(1, mesh.NbTriangles()+1):
                ids = np.asarray(mesh.Triangle(k).Get()) - 1
                if face.Orientation() == TopAbs_REVERSED:
                    ids = ids[[0, 2, 1]]
                triangles.append(points[ids])
            faces.Next()
    tri = np.asarray(triangles)
    assert np.isfinite(tri).all() and len(tri) > 0
    np.savez_compressed(OUT / f'{path.stem}_mesh.npz', triangles_m=tri)
    low, high = tri.min(axis=(0, 1)), tri.max(axis=(0, 1))
    extent = high-low
    fig = plt.figure(figsize=(10, 5.5))
    for position, (elev, azim, label) in enumerate([(27, -145, 'Perspective'), (90, -90, 'Top view')], 1):
        ax = fig.add_subplot(1, 2, position, projection='3d', proj_type='ortho')
        ax.add_collection3d(Poly3DCollection(tri, facecolors='#d8e6ee',
                           edgecolors='#28465a', linewidths=.18, antialiased=True))
        for setter, a, b in zip([ax.set_xlim, ax.set_ylim, ax.set_zlim], low, high):
            pad = max((b-a)*.04, .01)
            setter(a-pad, b+pad)
        ax.set_box_aspect(np.maximum(extent, extent.max()*.04))
        ax.view_init(elev=elev, azim=azim)
        ax.set_axis_off()
        ax.set_title(label)
    fig.suptitle(f'{title} | {len(tri):,} surface triangles', y=.97)
    fig.text(.5, .04, 'CAD surface tessellation — independent component surfaces', ha='center')
    fig.subplots_adjust(left=0, right=1, bottom=.09, top=.86, wspace=0)
    fig.savefig(OUT / f'{path.stem}.png', dpi=300, facecolor='white')
    fig.savefig(OUT / f'{path.stem}.pdf', facecolor='white')
    plt.close(fig)
    records.append({'project': str(path.relative_to(ROOT)), 'title': title,
                    'triangles': len(tri), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
    print(f'{path.stem}: {len(tri)} triangles', flush=True)
(OUT / 'manifest.json').write_text(json.dumps(records, indent=2), encoding='utf-8')
(OUT / 'README.txt').write_text(
    'Imágenes de los siete ejemplos CAD de WingCAD. PNG a 300 dpi y PDF.\n'
    'Tipografía serif, tamaño 11. Dos vistas por figura.\n'
    'Mallas reales trianguladas con OpenCascade: deflexión 3 mm, ángulo 0.3 rad.\n'
    'Son teselaciones de superficies CAD por componente, no mallas aerodinámicas validadas.\n'
    'No se eliminaron intersecciones internas ni se definieron estelas o condiciones de Kutta.\n'
    'No representan nuevos resultados de FLOWPanel. NPZ contiene los triángulos en metros.\n'
    'Leyenda sugerida: Configuración paramétrica de [nombre] y teselación triangular de sus superficies CAD.\n', encoding='utf-8')
with zipfile.ZipFile(OUT.with_suffix('.zip'), 'w', zipfile.ZIP_DEFLATED) as package:
    for path in OUT.iterdir():
        package.write(path, path.name)
print('Finished:', OUT, flush=True)
