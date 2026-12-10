"""Illustrate the actual section construction of the Weber CAD wing."""
from pathlib import Path
import sys
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from app.application import AeroApplication
from core.wing import WingBuilder
app=AeroApplication()
app.abrir_proyecto(ROOT/'examples/08_weber_swept_wing.wingcad')
p=app.documento.objetos[0].parametros
builder=WingBuilder(p)
plt.rcParams.update({'font.family':'serif','font.size':11,'axes.titlesize':11})
fig=plt.figure(figsize=(10,3.3))
ax=fig.add_subplot(131)
for side in builder._obtener_perfil_interpolado(p.cuerda_raiz_mm,0):
    ax.plot([q.X()/p.cuerda_raiz_mm for q in side],[q.Z()/p.cuerda_raiz_mm for q in side],color='#2168a6')
ax.set_title('(a) Perfil RAE101')
ax.set_xlabel('x/c');ax.set_ylabel('z/c');ax.set_aspect('equal');ax.grid(alpha=.2)
ax=fig.add_subplot(132,projection='3d')
for factor in np.linspace(0,1,p.numero_secciones):
    chord=(1-factor)*p.cuerda_raiz_mm+factor*p.cuerda_punta_mm
    y=factor*p.semi_span_mm
    for side in builder._obtener_perfil_interpolado(chord,factor):
        points=[builder._transformar_punto(q,chord,y,y*math.tan(math.radians(p.flecha_grados)),
                y*math.tan(math.radians(p.diedro_grados)),factor*p.torsion_punta_grados) for q in side]
        ax.plot([q.X()/1000 for q in points],[q.Y()/1000 for q in points],[q.Z()/1000 for q in points],color='#2168a6',linewidth=.8)
ax.set_title('(b) Secciones posicionadas');ax.set_axis_off();ax.view_init(40,-120);ax.set_box_aspect((1.7,1.25,.12))
ax=fig.add_subplot(133,projection='3d')
data=np.load(ROOT/'exports/panel_meshes/examples/08_weber_swept_wing/panels.npz')
tri=data['nodes'][data['triangles']]
ax.add_collection3d(Poly3DCollection(tri,facecolor='#a9c9df',edgecolor='none'))
lo,hi=tri.min(axis=(0,1)),tri.max(axis=(0,1))
ax.set_xlim(lo[0],hi[0]);ax.set_ylim(lo[1],hi[1]);ax.set_zlim(lo[2],hi[2])
ax.set_box_aspect(np.maximum(hi-lo,.08));ax.view_init(45,-120);ax.set_axis_off()
ax.set_title('(c) Ala completa')
fig.tight_layout()
out=ROOT/'reports/illustrated_guide'
out.mkdir(exist_ok=True)
fig.savefig(out/'geometry_steps.png',dpi=300,facecolor='white')
