"""Generate and audit all example panel meshes without Qt/VTK."""
import sys
import json
import zipfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from app.application import AeroApplication
from core.panel_mesh import build, save

out = ROOT/'exports/panel_meshes/examples'
figures = ROOT/'reports/ordered_panel_figures'
figures.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'serif','font.size':11,'axes.titlesize':11})
rows=[]
for path in sorted((ROOT/'examples').glob('*.wingcad')):
    app=AeroApplication()
    app.abrir_proyecto(path)
    mesh=build(app.documento)
    assert mesh['ordered'].sum()>0
    assert np.allclose(np.linalg.norm(mesh['normals'],axis=1),1)
    assert mesh['triangles'].min()>=0 and mesh['triangles'].max()<len(mesh['nodes'])
    assert np.all(mesh['areas']>0)
    save(mesh,out/path.stem)
    tri=mesh['nodes'][mesh['triangles']]
    fig=plt.figure(figsize=(8,5),facecolor='#202733')
    ax=fig.add_subplot(111,projection='3d',proj_type='ortho',facecolor='#202733')
    ax.add_collection3d(Poly3DCollection(tri,facecolors='#a7c85b',edgecolors='#253139',linewidths=.3))
    low,high=tri.min(axis=(0,1)),tri.max(axis=(0,1))
    ext=high-low
    for setter,a,b in zip([ax.set_xlim,ax.set_ylim,ax.set_zlim],low,high):
        setter(a-max((b-a)*.02,.01),b+max((b-a)*.02,.01))
    ax.set_box_aspect(np.maximum(ext,ext.max()*.03))
    ax.view_init(30,-145)
    ax.set_axis_off()
    ax.set_title(f"{path.stem.replace('_',' ')} | {len(tri):,} triangles",color='white')
    fig.text(.5,.035,'Ordered CAD surface panels | No pressure field',ha='center',color='white')
    fig.subplots_adjust(left=0,right=1,bottom=.06,top=.92)
    fig.savefig(figures/f'{path.stem}.png',dpi=300,facecolor=fig.get_facecolor())
    plt.close(fig)
    row={'example':path.name,'triangles':len(tri),'ordered_triangles':int(mesh['ordered'].sum())}
    rows.append(row)
    print(row,flush=True)
    if path.stem.startswith('08_'):
        finer=build(app.documento,'medium')
        assert finer['ordered'].sum()>mesh['ordered'].sum()*3
        # Mesh must follow physical placement, not remain at the origin.
        obj=app.documento.objetos[0]
        obj.placement.x_mm+=1000
        obj._placement_modificado=True
        obj.modificado=True
        obj.recalcular()
        moved=build(app.documento)
        assert np.array_equal(moved['triangles'],mesh['triangles'])
        assert np.allclose(moved['nodes']-mesh['nodes'],[1,0,0],atol=1e-9)
        assert np.allclose(moved['normals'],mesh['normals'],atol=1e-8)
(figures/'checks.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
with zipfile.ZipFile(figures.with_suffix('.zip'),'w',zipfile.ZIP_DEFLATED) as z:
    for p in figures.iterdir():
        z.write(p,p.name)
assert not any(k.startswith(('vtk','PySide6')) for k in sys.modules)
print('All example, resolution and placement checks passed; no Qt/VTK initialized.',flush=True)
