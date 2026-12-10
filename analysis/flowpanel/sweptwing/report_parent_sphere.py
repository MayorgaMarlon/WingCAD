"""Analytic sphere audit of the grouped solve and unchanged Python reconstruction."""
from pathlib import Path
import json
import sys
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reconstruct_parent_surface import reconstruct

root, out = map(Path, sys.argv[1:3])
levels=sorted(int(p.name[1:]) for p in root.glob('m*') if (p/'solved'/'audit.toml').exists())
out.mkdir(exist_ok=False)
rows=[]
fig,axes=plt.subplots(1,2,figsize=(11,4))
for m in levels:
    folder=root/f'm{m}'/'solved';dest=out/f'm{m}';dest.mkdir()
    reconstruct(folder,dest)
    audit=tomllib.loads((folder/'audit.toml').read_text())
    source=Path(audit['source'])
    cfg=tomllib.loads((source/'case.toml').read_text())
    reconstruction=json.loads((dest/'audit.json').read_text())
    nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',')
    cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
    tri=nodes[cells];av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
    area=np.linalg.norm(av,axis=1).reshape(-1,2).sum(axis=1)
    centers=np.loadtxt(folder/'centers.csv',delimiter=',')
    radial=centers/np.linalg.norm(centers,axis=1)[:,None]
    exact=1.5*(np.array([1.,0.,0.])-radial*radial[:,0,None])
    exact_cp=1-np.sum(exact**2,axis=1)
    np.testing.assert_allclose(np.loadtxt(dest/'principal.csv',delimiter=','),np.loadtxt(folder/'principal_direct.csv',delimiter=','),atol=1e-9,rtol=0)
    for method in ('legacy','quadratic_candidate'):
        u=np.loadtxt(dest/f'{method}_velocity.csv',delimiter=',')
        cp=np.loadtxt(dest/f'{method}_cp_raw.csv',delimiter=',')
        worst=int(np.argmax(abs(cp-exact_cp)))
        normals=np.loadtxt(folder/'normals.csv',delimiter=',')
        cap=abs(normals[:,2])>1-1e-12 if cfg['contour_intervals'] else np.zeros(len(normals),dtype=bool)
        force=-(cp[:,None]*(av[::2]+av[1::2])).sum(axis=0)/np.pi
        rows.append(dict(m=m,triangles=len(cells),method=method,quadratic_fallbacks=reconstruction['quadratic_fallbacks'],
            velocity_RMS=float(np.sqrt(np.average(np.sum((u-exact)**2,axis=1),weights=area))),
            Cp_RMS=float(np.sqrt(np.average((cp-exact_cp)**2,weights=area))),
            Cp_max_error=float(np.max(abs(cp-exact_cp))),worst_on_planar_cap=bool(cap[worst]),
            cap_area_fraction=float(area[cap].sum()/area.sum()),
            cap_squared_Cp_error_fraction=float(np.sum(area[cap]*(cp[cap]-exact_cp[cap])**2)/np.sum(area*(cp-exact_cp)**2)),
            CD=float(force[0]),CL=float(force[2]),
            normal_residual=audit['normal_residual']))
        if m==levels[-1]:
            axes[0].scatter(radial[:,0],cp,s=3,label=method)
q=[r for r in rows if r['method']=='quadratic_candidate']
passed=len(q)>=3 and all(q[i+1]['Cp_RMS']<q[i]['Cp_RMS'] for i in range(len(q)-1)) and q[-1]['Cp_RMS']<.05 and q[-1]['velocity_RMS']<.05
result=dict(passed=passed,criteria='Cp RMS decreasing, final Cp RMS <0.05 and velocity RMS <0.05 Uinf',cases=rows,
    local_maximum_decreases=all(q[i+1]['Cp_max_error']<q[i]['Cp_max_error'] for i in range(len(q)-1)),
    scope='Closed sphere, grouped planar triangle pairs, center collocation, constant gauge fixed by zero area mean. Analytic values at radial projection of facet centers. Includes geometry error. No wake or open-edge validation. Zero integrated drag alone is insufficient because symmetry cancels errors.')
(out/'audit.json').write_text(json.dumps(result,indent=2))
x=np.linspace(-1,1,200);axes[0].plot(x,1-2.25*(1-x*x),'k--',label='Analytic sphere')
axes[0].set(xlabel='radial x',ylabel='Cp')
for method in ('legacy','quadratic_candidate'):
    selected=[r for r in rows if r['method']==method]
    axes[1].loglog([r['triangles'] for r in selected],[r['Cp_RMS'] for r in selected],'o-',label=method)
axes[1].set(xlabel='Triangles',ylabel='Area-weighted Cp RMS error')
for ax in axes:ax.legend();ax.grid(alpha=.3)
fig.tight_layout();fig.savefig(out/'sphere.png',dpi=160);plt.close(fig)
table=''.join(f"<tr><td>{r['triangles']}</td><td>{r['method']}</td><td>{r['velocity_RMS']:.6g}</td><td>{r['Cp_RMS']:.6g}</td><td>{r['CD']:.6g}</td></tr>" for r in rows)
(out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td,th{padding:10px}img{max-width:100%}</style><h1>Esfera: método agrupado completo</h1><p>'+result['scope']+'</p><p>Criterio global RMS aprobado: '+str(passed)+'</p><p>El error máximo local disminuye en todos los pasos: '+str(result['local_maximum_decreases'])+'. El criterio global no valida uniformemente la superficie.</p><img src="sphere.png"><table><tr><th>Triángulos</th><th>Método</th><th>Error velocidad RMS</th><th>Error Cp RMS</th><th>CD</th></tr>'+table+'</table>',encoding='utf-8')
print(json.dumps(result,indent=2))
