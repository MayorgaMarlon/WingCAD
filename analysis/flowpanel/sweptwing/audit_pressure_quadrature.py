"""Frozen wing solutions: point pressure versus integrated affine-velocity pressure.

Experimental postprocessing only. Reconstructed velocity variations are tangent
to each planar parent; center velocities and solved strengths are unchanged.
"""
from pathlib import Path
import sys,json,tomllib,hashlib
import numpy as np

ROOT=Path(__file__).resolve().parents[3]
bary=np.full((3,3),1/6);np.fill_diagonal(bary,2/3)


def check_rule():
    v=np.random.default_rng(541).normal(size=(100,3,3))
    sampled=np.einsum('ki,nij->nkj',bary,v)
    measured=np.mean(np.sum(sampled**2,axis=2),axis=1)
    exact=(np.sum(v**2,axis=(1,2))+np.sum(v.sum(axis=1)**2,axis=1))/12
    np.testing.assert_allclose(measured,exact,atol=1e-13,rtol=0)
    return float(np.max(abs(measured-exact)))


def run(name,out,same_half=False):
    folder=ROOT/'exports/flowpanel/weber/parent_cross_20261101'/name
    reconstruction=ROOT/'exports/flowpanel/weber/parent_cross_final_20261101'/name
    audit=tomllib.loads((folder/'audit.toml').read_text());source=Path(audit['source'])
    for f,h in audit['source_hashes'].items():assert hashlib.sha256((source/f).read_bytes()).hexdigest()==h
    cfg=tomllib.loads((source/'case.toml').read_text())
    nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
    centers=np.loadtxt(folder/'centers.csv',delimiter=',');u=np.loadtxt(reconstruction/'quadratic_candidate_velocity.csv',delimiter=',')
    cp=np.loadtxt(reconstruction/'quadratic_candidate_cp.csv',delimiter=',');raw=np.loadtxt(reconstruction/'quadratic_candidate_cp_raw.csv',delimiter=',')
    speed=cfg['speed_mps'];np.testing.assert_allclose(raw,1-np.sum(u*u,axis=1)/speed**2,atol=1e-12,rtol=0)
    tri=nodes[cells];av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2;area=np.linalg.norm(av,axis=1)
    normals=av[::2]/area[::2,None];np.testing.assert_allclose(normals,av[1::2]/area[1::2,None],atol=1e-8,rtol=0)
    owners={};nc=cfg['contour_intervals'];adj=[set() for _ in u];te=[]
    for i,c in enumerate(cells):
        for a,b in zip(c,np.roll(c,-1)):owners.setdefault(tuple(sorted((a,b))),[]).append(i//2)
    for edge,pair in owners.items():
        assert len(pair)<=2
        if len(pair)!=2:continue
        a,b=pair
        if all(v%nc==0 for v in edge):te.append((a,b));continue
        if a!=b:adj[a].add(b);adj[b].add(a)
    integrated=np.zeros(len(u));maxcondition=0.;manufactured=0.;normal_variation=0.
    for i in range(len(u)):
        seen={i};front={i}
        for _ in range(2):
            nxt={j for k in front for j in adj[k] if j not in seen and normals[j]@normals[i]>.5
                 and (not same_half or centers[j,1]*centers[i,1]>0)}
            seen.update(nxt);front=nxt
        ids=np.array(sorted(seen-{i}),int)
        tangent=nodes[cells[2*i,1]]-nodes[cells[2*i,0]];tangent/=np.linalg.norm(tangent)
        basis=np.column_stack((tangent,np.cross(normals[i],tangent)))
        delta=centers[ids]-centers[i];d=delta@basis;scale=np.sqrt(np.mean(d*d,axis=0));w=1/np.linalg.norm(delta,axis=1)
        A=d/scale*w[:,None];sv=np.linalg.svd(A,compute_uv=False);assert sv[-1]>sv[0]*1e-12
        maxcondition=max(maxcondition,float(sv[0]/sv[-1]))
        rhs=(u[ids]-u[i])@basis
        slope=np.linalg.lstsq(A,rhs*w[:,None],rcond=1e-12)[0]/scale[:,None]
        # Check exact affine reproduction through this actual stencil.
        prescribed=d@np.array([[.7,-.2],[.3,.8]])
        fit=np.linalg.lstsq(A,prescribed*w[:,None],rcond=1e-12)[0]/scale[:,None]
        manufactured=max(manufactured,float(np.max(abs(fit-[[.7,-.2],[.3,.8]]))))
        points=np.einsum('ki,tij->tkj',bary,tri[2*i:2*i+2])
        variation=(((points-centers[i])@basis)@slope)@basis.T
        normal_variation=max(normal_variation,float(np.max(abs(variation@normals[i]))))
        values=1-np.sum((u[i]+variation)**2,axis=2)/speed**2
        integrated[i]=np.dot(values.mean(axis=1),area[2*i:2*i+2])/sum(area[2*i:2*i+2])
    assert manufactured<1e-8 and normal_variation<1e-8
    raw_integrated=integrated.copy()
    for a,b in te:integrated[a]=integrated[b]=(raw_integrated[a]+raw_integrated[b])/2
    alpha=np.deg2rad(cfg['aoa_deg']);direction=np.array([np.cos(alpha),0,np.sin(alpha)]);lift=np.array([-np.sin(alpha),0,np.cos(alpha)])
    def coefficients(values):
        cf=-(values[:,None]*(av[::2]+av[1::2])).sum(axis=0)/cfg['sref_m2']
        return dict(CL=float(cf@lift),CD=float(cf@direction))
    base=coefficients(cp);new=coefficients(integrated)
    # These wing parents have centers equal to their area centroids. Jensen check.
    assert np.max(raw_integrated-raw)<1e-10
    parent_area=area[::2]+area[1::2]
    worst=int(np.argmax(abs(integrated-cp)))
    row=dict(case=name,triangles=len(cells),same_half=same_half,point_pressure=base,integrated_pressure=new,
        worst_eta=float(2*abs(centers[worst,1])/cfg['bref_m']),worst_xc=float((centers[worst,0]-abs(centers[worst,1]))/.49784),
        delta_CD=new['CD']-base['CD'],max_abs_Cp_change=float(np.max(abs(integrated-cp))),
        area_RMS_Cp_change=float(np.sqrt(np.average((integrated-cp)**2,weights=parent_area))),
        affine_stencil_error=manufactured,quadrature_normal_variation=normal_variation,max_stencil_condition=maxcondition)
    dest=out/name;dest.mkdir();np.savetxt(dest/'integrated_cp.csv',integrated,delimiter=',')
    (dest/'audit.json').write_text(json.dumps(row,indent=2));print(json.dumps(row),flush=True)
    return row


if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=False)
    check=check_rule();rows=[run(n,out,'--same-half' in sys.argv[2:]) for n in ('c122_s36','c122_s54','c122_s81','c183_s81')]
    scope='Frozen solved strengths and center velocities. Tangential affine velocity reconstruction, exact quadratic Bernoulli triangle quadrature, unchanged paired TE averaging. A diagnostic, not a validated replacement solver; reconstruction and quadrature effects are combined.'
    (out/'audit.json').write_text(json.dumps(dict(quadrature_exactness_error=check,cases=rows,scope=scope),indent=2))
    table=''.join(f"<tr><td>{r['case']}</td><td>{r['triangles']}</td><td>{r['point_pressure']['CD']:.8f}</td><td>{r['integrated_pressure']['CD']:.8f}</td><td>{r['delta_CD']:.8f}</td></tr>" for r in rows)
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td,th{padding:10px}</style><h1>Integración de presión: misma solución del ala</h1><p>'+scope+'</p><table><tr><th>Caso</th><th>Triángulos</th><th>CD puntual</th><th>CD integrado</th><th>Cambio</th></tr>'+table+'</table>',encoding='utf-8')
