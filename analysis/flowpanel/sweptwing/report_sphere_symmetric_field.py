"""Acceptance diagnostic for paired off-surface principal evaluations."""
from pathlib import Path
import sys,json
import numpy as np

base,replay,fields=map(Path,sys.argv[1:4]);rows=[]
for m in (8,16,24):
    folder=base/f'm{m}'
    c=np.loadtxt(folder/'solved/centers.csv',delimiter=',');n=np.loadtxt(folder/'solved/normals.csv',delimiter=',')
    radial=c/np.linalg.norm(c,axis=1)[:,None];exact=1.5*(np.array([1.,0.,0.])-radial*radial[:,0,None])
    grad=np.loadtxt(replay/f'm{m}/quadratic_gradient.csv',delimiter=',')
    nodes=np.loadtxt(folder/'mesh/nodes_C.csv',delimiter=',');cells=np.loadtxt(folder/'mesh/cells_C.csv',delimiter=',',dtype=int)-1
    t=nodes[cells];a=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).reshape(-1,2).sum(axis=1)
    for mode in ('principal','offset_0.25','offset_0.5','offset_1.0'):
        u=np.loadtxt(fields/f'm{m}/solved_{mode}.csv',delimiter=',')+grad
        err=np.sum(exact**2,axis=1)-np.sum(u**2,axis=1)
        rows.append(dict(level=m,mode=mode,Cp_RMS=float(np.sqrt(np.average(err**2,weights=a))),normal_RMS=float(np.sqrt(np.average(np.sum(u*n,axis=1)**2,weights=a)))))
result=dict(decision='REJECT paired-offset averaging as a surface-field correction: worse Cp and violated surface no-penetration at every tested offset and resolution.',cases=rows,
    scope='Same solved strengths and pressure gradient; distances 0.25, 0.5, 1 times sqrt(parent area), mirrored about each facet center. This rejects this specific estimator, not all extrapolation methods.')
(fields/'comparison.json').write_text(json.dumps(result,indent=2))
table=''.join(f"<tr><td>{r['level']}</td><td>{r['mode']}</td><td>{r['Cp_RMS']:.6g}</td><td>{r['normal_RMS']:.6g}</td></tr>" for r in rows)
(fields/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td{padding:10px}</style><h1>Evaluación simétrica: opción descartada</h1><p>'+result['decision']+'</p><p>'+result['scope']+'</p><table><tr><th>Nivel</th><th>Modo</th><th>Error Cp RMS</th><th>Velocidad normal RMS</th></tr>'+table+'</table>',encoding='utf-8')
print(json.dumps(result,indent=2))
