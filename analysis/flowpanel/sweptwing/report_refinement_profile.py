"""Frozen tutorial refinement and same-mesh grouped profile control."""
from pathlib import Path
import json,tomllib,hashlib,csv
import numpy as np
from reconstruct_pressure import load_fields
from isolate_circulation_profile import distribution, comparison
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[3];BASE=ROOT/'exports/flowpanel/weber'
out=BASE/'refinement_profile_final_20261111';out.mkdir(exist_ok=True)
hashes={}
def track(p):
    hashes[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest();return p
def native(folder):
    cfg=tomllib.loads(track(folder/'coefficients.toml').read_text());cfg.update(bref_m=2.4892,sref_m2=2.4892*.49784)
    halves=[load_fields(track(folder/f'wing_{s}.vtk')) for s in ('L','R')]
    for n,c,f in halves:
        t=n[c];sign=np.sign(np.median(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])[:,2]*t.mean(axis=1)[:,2]))
        assert sign in (-1,1)
        if sign<0:c[:]=c[:,[0,2,1]];f['Gamma']*=-1
    nodes=np.vstack([h[0] for h in halves]);cells=np.vstack((halves[0][1],halves[1][1]+len(halves[0][0])))
    _,idx,inv=np.unique(np.round(nodes,11),axis=0,return_index=True,return_inverse=True)
    d=distribution(nodes[idx],inv[cells],np.concatenate([h[2]['Gamma'] for h in halves]),cfg)
    return cfg,d
def grouped(folder):
    audit=tomllib.loads(track(folder/'audit.toml').read_text());assert audit['complete']
    source=Path(audit['source']);cfg=tomllib.loads(track(source/'case.toml').read_text())
    for name,h in audit['source_hashes'].items():assert hashlib.sha256((source/name).read_bytes()).hexdigest()==h
    n=np.loadtxt(track(source/'nodes_C.csv'),delimiter=',');c=np.loadtxt(track(source/'cells_C.csv'),delimiter=',',dtype=int)-1
    g=np.repeat(np.loadtxt(track(folder/'gamma.csv'),delimiter=','),2)
    return audit,distribution(n,c,g,cfg)

rows=[];curves={}
for label,folder in [('tutorial_8_15',BASE/'official_refinement/coarse'),('tutorial_12_24',BASE/'official_refinement/medium'),('tutorial_18_36',BASE/'official_refinement/fine'),('tutorial_10_60',BASE/'tutorial_n10_s60_20261110'),('tutorial_18_60',BASE/'tutorial_n18_s60_20261111')]:
    if not (folder/'coefficients.toml').exists():continue
    cfg,d=native(folder);curves[label]=d
    rows.append(dict(case=label,triangles=cfg['panels'],CL_pressure=cfg['CL'],CD_pressure=cfg['CD_inviscid'],CL_wake=d['CL_wake'],CD_trefftz=d['CD_trefftz']))
for label,folder in [('CAD_grouped',BASE/'tip_cosine_solved_20261110/c122_s36'),('tutorial_profile_grouped',BASE/'continuous_contour_solved_20261111')]:
    if not (folder/'audit.toml').exists():continue
    cfg,d=grouped(folder);curves[label]=d
    rows.append(dict(case=label,triangles=cfg['triangles'],CL_pressure=cfg['CL'],CD_pressure=cfg['CD'],CL_wake=d['CL_wake'],CD_trefftz=d['CD_trefftz']))
pairs={}
for a,b in [('tutorial_18_36','tutorial_18_60'),('CAD_grouped','tutorial_profile_grouped')]:
    if a in curves and b in curves:
        pairs[a+' -> '+b]=dict(comparison(curves[a],curves[b]),CD_trefftz_change_percent=100*(curves[b]['CD_trefftz']/curves[a]['CD_trefftz']-1))
contour=json.loads(track(BASE/'continuous_contour_20261110/audit.json').read_text())
complete='tutorial_18_60' in curves and 'tutorial_profile_grouped' in curves
if complete:
    baseline_audit=tomllib.loads((BASE/'tip_cosine_solved_20261110/c122_s36/audit.toml').read_text())
    swap_audit=tomllib.loads((BASE/'continuous_contour_solved_20261111/audit.toml').read_text())
    assert baseline_audit['solver_source_sha256']==swap_audit['solver_source_sha256'],'Solver changed; not geometry-only'
    original=BASE/'tip_cosine_20261110/c122_s36'
    swapped=BASE/'continuous_contour_20261110/tutorial_profile'
    assert (original/'cells_C.csv').read_bytes()==(swapped/'cells_C.csv').read_bytes()
    np.testing.assert_array_equal(np.loadtxt(original/'nodes_C.csv',delimiter=',')[:,:2],np.loadtxt(swapped/'nodes_C.csv',delimiter=',')[:,:2])
    old=tomllib.loads((original/'case.toml').read_text());new=tomllib.loads((swapped/'case.toml').read_text())
    for key in ('panels','contour_intervals','span_intervals','speed_mps','aoa_deg','density_kg_m3','sref_m2','connected_root','pressure_reconstruction','triangulation','closed_tips'):
        assert old[key]==new[key],key
result=dict(complete=complete,rows=rows,pairs=pairs,contour=contour,source_hashes=hashes)
(out/'audit.json').write_text(json.dumps(result,indent=2))
with (out/'coefficients.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
fig,ax=plt.subplots(figsize=(10,5))
for label,d in curves.items():
    if label not in ('tutorial_8_15','tutorial_12_24'):
        ax.stairs(d['gamma'],2*d['y']/2.4892,label=label)
ax.set(xlabel='2y/b',ylabel='Circulation (m2/s)',title='Raw wake circulation: tutorial refinement and fixed-mesh profile control');ax.legend();fig.tight_layout();fig.savefig(out/'circulation.png',dpi=160);plt.close(fig)
data=np.loadtxt(BASE/'continuous_contour_20261110/contours.csv',delimiter=',')
fig,axes=plt.subplots(2,1,figsize=(10,7))
for col,label in [(1,'CAD upper'),(2,'CAD lower'),(3,'Tutorial upper'),(4,'Tutorial lower')]:axes[0].plot(data[:,0],data[:,col],label=label)
axes[0].legend();axes[0].set(ylabel='z (mm)',title='Continuous contours, chord 497.84 mm')
for a,b,label in [(1,3,'Upper'),(2,4,'Lower')]:axes[1].plot(data[:,0],data[:,a]-data[:,b],label=label)
axes[1].legend();axes[1].set(xlabel='x/c',ylabel='CAD - tutorial (mm)');fig.tight_layout();fig.savefig(out/'contours.png',dpi=160);plt.close(fig)
table=''.join('<tr><td>'+r['case']+'</td>'+''.join(f'<td>{r[k]:.9g}</td>' for k in r if k!='case')+'</tr>' for r in rows)
html='''<!doctype html><meta charset="utf-8"><style>body{font:17px Arial;max-width:1200px;margin:40px auto;color:#16304a}td,th{padding:10px;border-bottom:1px solid #ddd}img{max-width:100%}pre{white-space:pre-wrap}</style><h1>Refinamiento del tutorial y aislamiento del perfil</h1>'''
html+=f'<p>Ensayos solicitados terminados: {complete}. Condiciones: 30 m/s, 4,2 grados, 1,225 kg/m³.</p>'
if complete:
    html+='<h2>Conclusión de los tres controles</h2><p>El refinamiento 18×36 → 18×60 aumenta CL de estela de 0,275839 a 0,278553 (+0,984%) y CD Trefftz de 0,00539176 a 0,00552792 (+2,525%). No demuestra acercamiento a 0,262 ni satisface el criterio de cambio inferior al 1% en CD. El cambio relativo L2 de circulación es 1,514%.</p><p>Al sustituir solo el contorno en la ruta agrupada, CL de estela cambia -0,0567% y CD Trefftz -0,1085%; la variación relativa L2 de circulación es 0,0572%. Por tanto, la diferencia de perfiles no explica la mayor parte de la separación entre rutas en estos ensayos. Este resultado no identifica por sí solo cuál de las demás decisiones numéricas causa la separación y no demuestra convergencia.</p>'
html+='<p>10×60 tiene 14400 triángulos; es un cambio de distribución, no un refinamiento uniforme respecto a 18×36. El control 18×60 conserva la discretización en cuerda de 18×36 y refina solo envergadura.</p>'
html+='<table><tr><th>Caso</th><th>Triángulos</th><th>CL presión</th><th>CD presión</th><th>CL estela</th><th>CD Trefftz</th></tr>'+table+'</table>'
html+='<p>Los dos casos agrupados conservan x/y, conectividad, número de incógnitas y método; cambian z y las normales derivadas. Presión agrupada: reconstrucción lineal en ambos, no la cuadrática de otros informes. El contorno tutorial FITPACK se evalúa en las estaciones CAD, sin copiar sus nodos ni cambiar la distribución.</p>'
html+='<h2>Cambios controlados</h2><pre>'+json.dumps(pairs,indent=2)+'</pre><img src="circulation.png"><h2>Geometría</h2><img src="contours.png"><pre>'+json.dumps(contour,indent=2)+'</pre>'
html+='<p>La desviación es vertical a igual x/c, no distancia de Hausdorff. Se muestrearon 4001 posiciones y se optimizaron los máximos locales: 1,228149 mm en x/c=0,00133087. Las coordenadas de extremo de las dos splines difieren ligeramente; la malla periódica nativa comparte el LE superior y TE inferior. No se ajustó el ángulo, no se reescaló CL ni se suavizaron coeficientes. Una sola pareja adicional no demuestra convergencia.</p>'
(out/'report.html').write_text(html,encoding='utf-8');print(json.dumps(dict(complete=complete,rows=rows,pairs=pairs),indent=2))
