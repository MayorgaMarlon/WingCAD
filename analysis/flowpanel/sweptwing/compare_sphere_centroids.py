"""Audit an isolated collocation-point change and its applicability to Weber."""
from pathlib import Path
import sys,json,tomllib
import numpy as np

old,new,old_report,new_report,wing,out=map(Path,sys.argv[1:7]);out.mkdir(exist_ok=False)
def mesh(folder):
    audit=tomllib.loads((folder/'audit.toml').read_text());source=Path(audit['source'])
    return np.loadtxt(source/'nodes_C.csv',delimiter=','),np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
def centroids(nodes,cells):
    t=nodes[cells];area=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/2
    tc=t.mean(axis=1)
    return (tc[::2]*area[::2,None]+tc[1::2]*area[1::2,None])/(area[::2]+area[1::2])[:,None]
before=json.loads((old_report/'audit.json').read_text());after=json.loads((new_report/'audit.json').read_text());rows=[]
for level in (1,2,3):
    a=old/f'm{level}'/'solved';b=new/f'm{level}'/'solved'
    an,ac=mesh(a);bn,bc=mesh(b)
    np.testing.assert_array_equal(an,bn);np.testing.assert_array_equal(ac,bc)
    expected=centroids(bn,bc);saved=np.loadtxt(b/'centers.csv',delimiter=',')
    np.testing.assert_allclose(expected,saved,atol=1e-12,rtol=0)
    # Reverse the internal diagonal: area centroid must be unchanged.
    alt=[]
    for i in range(0,len(bc),2):
        p,q,r=bc[i];s=next(v for v in bc[i+1] if v not in bc[i]);alt.extend(((p,q,s),(q,r,s)))
    np.testing.assert_allclose(centroids(bn,np.array(alt)),expected,atol=1e-12,rtol=0)
    pick=lambda audit:next(r for r in audit['cases'] if r['m']==level and r['method']=='quadratic_candidate')
    rows.append(dict(level=level,before=pick(before),after=pick(after)))
wn,wc=mesh(wing);shift=float(np.max(np.linalg.norm(centroids(wn,wc)-np.loadtxt(wing/'centers.csv',delimiter=','),axis=1)))
result=dict(cases=rows,wing_max_centroid_shift_m=shift,
    decision='Retain area centroid as an experimental collocation option for non-parallelogram planar parents. Fine sphere maximum and velocity errors improve, but Cp RMS worsens slightly. No improvement expected for the tested Weber mesh: centers coincide to roundoff. Do not claim a wing CD correction.',
    scope='Same geometry/connectivity/solver/reconstruction; collocation and pressure sampling centers change together. Analytic sphere evaluated at radial projection of each respective center. This is not a same-physical-target velocity comparison.')
(out/'audit.json').write_text(json.dumps(result,indent=2))
table=''.join(f"<tr><td>{r['after']['triangles']}</td><td>{r['before']['Cp_RMS']:.6f}</td><td>{r['after']['Cp_RMS']:.6f}</td><td>{r['before']['Cp_max_error']:.6f}</td><td>{r['after']['Cp_max_error']:.6f}</td></tr>" for r in rows)
(out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td,th{padding:10px}</style><h1>Centroide de área: comparación controlada</h1><p>'+result['decision']+'</p><p>'+result['scope']+'</p><table><tr><th>Triángulos</th><th>Cp RMS antes</th><th>Después</th><th>Máximo antes</th><th>Después</th></tr>'+table+'</table><p>Desplazamiento máximo en el ala Weber: '+str(shift)+' m.</p>',encoding='utf-8')
print(json.dumps(dict(wing_max_centroid_shift_m=shift,decision=result['decision']),indent=2))
