"""Same solved triangle strengths/targets/principal and common TE force treatment."""
from pathlib import Path
import sys,json,tomllib,hashlib
import numpy as np

old,fine,out=map(Path,sys.argv[1:4]);out.mkdir(exist_ok=False)
rows=[]
for level,base in [('coarse',old),('medium',old),('fine',fine)]:
    folder=base/level;info=tomllib.loads((folder/'stages.toml').read_text())
    assert info['complete'] and info['same_nodes_cells_normals_oriented_wake']
    source=Path(info['source']);cfg=info['conditions']
    for name,digest in info['source_hashes'].items():assert hashlib.sha256((source/name).read_bytes()).hexdigest()==digest
    nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
    tri=nodes[cells];av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2;area=np.linalg.norm(av,axis=1);normal=av/area[:,None]
    alpha=np.deg2rad(cfg['aoa_deg']);d=np.array([np.cos(alpha),0,np.sin(alpha)]);l=np.array([-np.sin(alpha),0,np.cos(alpha)])
    q=.5*cfg['density_kg_m3']*cfg['speed_mps']**2
    baseline=None;methods={}
    edges={}
    for i,cell in enumerate(cells):
        for a,b in zip(cell,np.roll(cell,-1)):
            if max(abs(nodes[[a,b],0]-abs(nodes[[a,b],1])-.49784))<1e-9:edges.setdefault(tuple(sorted((a,b))),[]).append(i)
    for stage,name in [('B_common_TE_force','native_gradient'),('C_triangle_LS','triangle_LS_gradient')]:
        p=folder/stage
        principal=np.loadtxt(p/'principal.csv',delimiter=',');grad=np.loadtxt(p/'gradient.csv',delimiter=',')
        cp=np.loadtxt(p/'cp.csv',delimiter=',');force=np.loadtxt(p/'force.csv',delimiter=',')
        if baseline is None:baseline=principal
        else:np.testing.assert_array_equal(principal,baseline)
        raw=1-np.sum((principal+grad)**2,axis=1)/cfg['speed_mps']**2;expected=raw.copy()
        for pair in edges.values():assert len(pair)==2;expected[pair]=raw[pair].mean()
        np.testing.assert_allclose(cp,expected,atol=1e-10,rtol=0)
        np.testing.assert_allclose(force,-q*cp[:,None]*av,atol=1e-10,rtol=0)
        cf=force.sum(axis=0)/(q*cfg['sref_m2'])
        methods[name]=dict(CL=float(cf@l),CD=float(cf@d),Cp_min=float(cp.min()),Cp_max=float(cp.max()),
            gradient_normal_RMS=float(np.sqrt(np.average(np.sum(grad*normal,axis=1)**2,weights=area))))
        saved=next(r for r in info['stages'] if r['stage']==stage)
        np.testing.assert_allclose([cf@l,cf@d],[saved['CL'],saved['CD']],atol=1e-10,rtol=0)
    delta=methods['triangle_LS_gradient']['CD']-methods['native_gradient']['CD']
    rows.append(dict(level=level,triangles=len(cells),methods=methods,CD_difference=delta,
        relative_CD_difference_percent=100*delta/methods['native_gradient']['CD']))
scope='Only gradient reconstruction differs. Same native triangular solved strengths, same targets/principal, Bernoulli, paired TE pressure and force normalization. The LS method is the triangular WingCAD path, NOT the current grouped-parent quadratic method. No claim of agreement with the original tutorial mesh or of asymptotic nonconvergence from only three meshes.'
result=dict(cases=rows,scope=scope,decision='The tested reconstructions do not approach each other over these three resolutions. Do not adopt triangular LS as a validated replacement for the native gradient or extrapolate this finding directly to grouped quadratic parents.')
(out/'audit.json').write_text(json.dumps(result,indent=2))
table=''.join(f"<tr><td>{r['triangles']}</td><td>{r['methods']['native_gradient']['CD']:.8f}</td><td>{r['methods']['triangle_LS_gradient']['CD']:.8f}</td><td>{r['CD_difference']:.8f}</td></tr>" for r in rows)
(out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td,th{padding:10px}</style><h1>Reconstrucción con solución congelada</h1><p>'+scope+'</p><table><tr><th>Triángulos</th><th>Gradiente nativo: CD</th><th>Gradiente LS triangular: CD</th><th>Diferencia</th></tr>'+table+'</table><p>'+result['decision']+'</p>',encoding='utf-8')
print(json.dumps(result,indent=2))
