"""Separate principal-field representation error from solved-strength effect."""
from pathlib import Path
import json,sys,tomllib,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

base,replay,fields,out=map(Path,sys.argv[1:5]);out.mkdir(exist_ok=False)
rows=[]
for m in (8,16,24):
    folder=base/f'm{m}'/'solved';saved=replay/f'm{m}';data=fields/f'm{m}'
    audit=tomllib.loads((folder/'audit.toml').read_text());source=Path(audit['source'])
    assert tomllib.loads((data/'audit.toml').read_text())['complete']
    for f,digest in audit['source_hashes'].items():assert hashlib.sha256((source/f).read_bytes()).hexdigest()==digest
    nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
    tri=nodes[cells];area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1).reshape(-1,2).sum(axis=1)/2
    centers=np.loadtxt(folder/'centers.csv',delimiter=',');normals=np.loadtxt(folder/'normals.csv',delimiter=',')
    radial=centers/np.linalg.norm(centers,axis=1)[:,None]
    reference=.75*(np.array([1.,0.,0.])-radial*radial[:,0,None])
    exactcp=1-np.sum((2*reference)**2,axis=1)
    solved=np.loadtxt(data/'solved_principal.csv',delimiter=',');analytic=np.loadtxt(data/'analytic_principal.csv',delimiter=',')
    np.testing.assert_allclose(solved,np.loadtxt(folder/'principal_direct.csv',delimiter=','),atol=1e-10,rtol=0)
    gamma=-1.5*radial[:,0];gamma-=np.average(gamma,weights=area)
    np.testing.assert_allclose(gamma,np.loadtxt(data/'analytic_gamma.csv',delimiter=','),atol=1e-12,rtol=0)
    gradient=np.loadtxt(saved/'quadratic_gradient.csv',delimiter=',')
    rms=lambda v:float(np.sqrt(np.average(np.sum(v*v,axis=1),weights=area)))
    stages={}
    for name,u in [('solved',solved),('analytic_strength',analytic),('analytic_principal',reference)]:
        full=u+gradient;cp=1-np.sum(full**2,axis=1)
        if name=='solved':np.testing.assert_allclose(cp,np.loadtxt(saved/'quadratic_candidate_cp_raw.csv',delimiter=','),atol=1e-10,rtol=0)
        error=u-reference;normal=np.sum(error*normals,axis=1)[:,None]*normals
        stages[name]=dict(principal_RMS=rms(error),principal_tangent_RMS=rms(error-normal),principal_normal_error_RMS=rms(normal),
            Cp_RMS_fixed_gradient=float(np.sqrt(np.average((cp-exactcp)**2,weights=area))))
    representation=analytic-reference;strength=solved-analytic
    np.testing.assert_allclose(representation+strength,solved-reference,atol=1e-13,rtol=0)
    cross=float(2*np.average(np.sum(representation*strength,axis=1),weights=area))
    row=dict(m=m,triangles=len(cells),stages=stages,strength_effect_velocity_RMS=rms(strength),
        representation_velocity_RMS=rms(representation),squared_error_cross_term=cross)
    np.testing.assert_allclose(rms(solved-reference)**2,rms(strength)**2+rms(representation)**2+cross,atol=1e-12,rtol=0)
    rows.append(row)
scope='Same meshes, constant paired strengths, parent-center targets and saved pressure gradient. Analytic sphere strength is sampled at radial projections. Residual representation error includes faceted geometry, sample mapping, piecewise-constant approximation and on-surface evaluation; it does NOT by itself prove a kernel bug. Replaced fields are diagnostic, not new boundary-condition solutions. Vector errors interact and are not additive percentages.'
(out/'audit.json').write_text(json.dumps(dict(cases=rows,scope=scope),indent=2))
fig,axes=plt.subplots(1,2,figsize=(11,4))
for name in ('solved','analytic_strength'):
    axes[0].plot([r['triangles'] for r in rows],[r['stages'][name]['principal_RMS'] for r in rows],'o-',label=name)
    axes[1].plot([r['triangles'] for r in rows],[r['stages'][name]['Cp_RMS_fixed_gradient'] for r in rows],'o-',label=name)
for ax,label in zip(axes,('Principal velocity RMS / U','Cp RMS with fixed gradient')):ax.set(xlabel='Triangles',ylabel=label);ax.grid(alpha=.3);ax.legend()
fig.tight_layout();fig.savefig(out/'comparison.png',dpi=160);plt.close(fig)
table=''.join(f"<tr><td>{r['triangles']}</td><td>{n}</td><td>{s['principal_RMS']:.7f}</td><td>{s['Cp_RMS_fixed_gradient']:.7f}</td></tr>" for r in rows for n,s in r['stages'].items())
(out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td,th{padding:10px}img{max-width:100%}</style><h1>Intensidades exactas: misma malla y mismos puntos</h1><p>'+scope+'</p><img src="comparison.png"><table><tr><th>Triángulos</th><th>Campo</th><th>Error velocidad principal</th><th>Error Cp, gradiente fijo</th></tr>'+table+'</table>',encoding='utf-8')
print(json.dumps(rows,indent=2))
