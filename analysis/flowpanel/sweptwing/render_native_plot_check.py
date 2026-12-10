"""Render values exported by FLOWPanel slicefield, without reference overlays."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

folder=Path(sys.argv[1])
data=np.loadtxt(folder/'native_pressure.csv',delimiter=',')
fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True,sharey=True)
for ax,eta in zip(axes.flat,[.041,.163,.245,.51]):
    p=data[np.isclose(data[:,0],eta)]
    ax.plot(p[:,1],p[:,2],color='#1676b8')
    ax.set(title=f'Requested 2y/b = {eta:g}; row = {p[:,3].mean():.5f}',
           xlabel='x/c (tutorial convention)',ylabel='Cp',xlim=(-.1,1.1),ylim=(1,-.7))
    ax.spines[['top','right']].set_visible(False)
fig.suptitle('Original FLOWPanel result — native slicefield extraction\n2,880 triangles, 30 m/s, 4.2 degrees')
fig.tight_layout(rect=(0,0,1,.93))
fig.savefig(folder/'native_pressure.png',dpi=160)
plt.close(fig)
data=np.loadtxt(folder/'native_delta_pressure.csv',delimiter=',')
fig,axes=plt.subplots(3,3,figsize=(12,10),sharex=True,sharey=True)
for ax,eta in zip(axes.flat,[0,.04,.08,.16,.24,.51,.65,.9,.95]):
    p=data[np.isclose(data[:,0],eta)]
    ax.plot(p[:,1],p[:,2],color='#1676b8')
    ax.set(title=f'2y/b = {eta:g}',xlabel='x/c',ylabel='Delta Cp',xlim=(-.1,1.1),ylim=(0,-1))
fig.suptitle('Original FLOWPanel — pressure difference, native extraction')
fig.tight_layout(rect=(0,0,1,.95));fig.savefig(folder/'native_delta_pressure.png',dpi=160);plt.close(fig)
data=np.loadtxt(folder/'native_loading.csv',delimiter=',')
fig,axes=plt.subplots(1,2,figsize=(11,4))
for ax,col,label,limits in zip(axes,[1,2],['Sectional lift cl','Sectional pressure drag cd'],[(0,.4),(-.02,.06)]):
    for sign in (-1,1):
        p=data[data[:,0]*sign>0];p=p[np.argsort(p[:,0])]
        ax.plot(p[:,0],p[:,col],'.-',color='#1676b8')
    ax.set(xlabel='Span position 2y/b',ylabel=label,xlim=(-1,1),ylim=limits)
fig.suptitle('Original FLOWPanel — native sectional-force extraction')
fig.tight_layout();fig.savefig(folder/'native_loading.png',dpi=160);plt.close(fig)

# Surface Cp from the saved native triangles, no averaging across vertices.
from reconstruct_pressure import load_fields
from matplotlib.collections import PolyCollection
fig,axes=plt.subplots(1,2,figsize=(12,5))
for ax,sign,label in zip(axes,[1,-1],['Top surface','Bottom surface']):
    for side in ('L','R'):
        n,c,f=load_fields(folder/f'wing_{side}.vtk');tri=n[c]
        mask=tri[:,:,2].mean(1)*sign>=0
        coll=PolyCollection(tri[mask][:,:,[1,0]],array=f['Cp'][mask],cmap='coolwarm',clim=(-.5,.5),edgecolors='none')
        ax.add_collection(coll)
    ax.autoscale_view();ax.set_aspect('equal');ax.invert_yaxis();ax.set(title=label,xlabel='y (m)',ylabel='x (m)')
    fig.colorbar(coll,ax=ax,label='Cp (colors limited to -0.5 / 0.5)')
fig.suptitle('Original FLOWPanel — saved panel Cp, top and bottom')
fig.tight_layout();fig.savefig(folder/'native_surfaces.png',dpi=160);plt.close(fig)

images=[('Surface Cp','native_surfaces.png'),('Chordwise Cp','native_pressure.png'),
        ('Pressure difference','native_delta_pressure.png'),('Spanwise loading','native_loading.png')]
html='<!doctype html><meta charset="utf-8"><style>body{font:17px Arial;max-width:1250px;margin:35px auto;color:#16304a}img{width:100%}</style><h1>Verificación de todas las gráficas — FLOWPanel original</h1><p>Resultados locales: 2880 triángulos, 30 m/s, 4,2 grados. Solo curvas calculadas; sin datos experimentales ni VSPAERO superpuestos. Las curvas usan slicefield y calcfield_sectionalforce originales. El Cp superficial mantiene los valores por triángulo.</p>'
for label,file in images:html+=f'<h2>{label}</h2><a href="{file}"><img src="{file}"></a>'
html+='<h2>Verificación con la publicación actual</h2><p>La imagen de Cp descargada de la web oficial el 10 de noviembre de 2026 muestra aproximadamente -0,42 en la primera sección, coherente con el mínimo local -0,4210095. La lectura anterior de -0,6 provenía de la captura aportada y no debe atribuirse al PNG actual. Cp, Delta Cp y cargas muestran concordancia visual con la publicación actual al usar la extracción nativa. No se dispone aquí de los datos numéricos originales de los PNG para afirmar igualdad punto por punto.</p><p>El código publicado usa n_rfl=8 y n_span=15, coincidentes con esta ejecución. La procedencia exacta de la captura anterior sigue sin establecerse. Las filas reales seleccionadas aparecen en las gráficas de Cp. Las posiciones 0, 0,04 y 0,08 seleccionan la misma fila en esta malla. Las cargas locales son de presión, no de Trefftz.</p>'
html+='<p><a href="https://flow.byu.edu/FLOWPanel.jl/stable/examples/sweptwing-4p2aoa/">Página oficial consultada</a></p><details><summary>Imágenes oficiales descargadas, separadas de nuestros resultados</summary><p>Estas imágenes originales incluyen sus propias referencias experimentales y VSPAERO. No se superponen a las curvas locales.</p>'
for name in ('chordpressure','deltapressure','loading'):
    if (folder/f'published_{name}.png').exists():html+=f'<img src="published_{name}.png">'
html+='</details>'
(folder/'report.html').write_text(html,encoding='utf-8')
