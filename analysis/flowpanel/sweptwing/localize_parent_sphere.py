"""Frozen-solution sphere error decomposition; no new solves or tuned constants."""
from pathlib import Path
import sys, json, hashlib, tomllib
import numpy as np

root, replay, out=map(Path,sys.argv[1:4]);out.mkdir(exist_ok=False)
results=[]
for m in sorted(int(p.name[1:]) for p in root.glob('m*') if (p/'solved'/'audit.toml').exists()):
    folder=root/f'm{m}'/'solved'; saved=replay/f'm{m}'
    audit=tomllib.loads((folder/'audit.toml').read_text());source=Path(audit['source'])
    for name,digest in audit['source_hashes'].items():
        assert hashlib.sha256((source/name).read_bytes()).hexdigest()==digest
    nodes=np.loadtxt(source/'nodes_C.csv',delimiter=',');cells=np.loadtxt(source/'cells_C.csv',delimiter=',',dtype=int)-1
    centers=np.loadtxt(folder/'centers.csv',delimiter=',');normals=np.loadtxt(folder/'normals.csv',delimiter=',')
    gamma=np.loadtxt(folder/'gamma.csv',delimiter=',');principal=np.loadtxt(folder/'principal_direct.csv',delimiter=',')
    tri=nodes[cells];av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
    area=np.linalg.norm(av,axis=1).reshape(-1,2).sum(axis=1)
    radius=np.linalg.norm(centers,axis=1);radial=centers/radius[:,None]
    tangent=np.array([1.,0.,0.])-radial*radial[:,0,None]
    exact=1.5*tangent;exactcp=1-np.sum(exact**2,axis=1)
    # In this kernel convention gamma = -1.5*x on the unit sphere.
    # Interior total velocity is zero; principal is the mean of the limits.
    analytic_gamma=-1.5*radial[:,0]
    analytic_gamma-=np.average(analytic_gamma,weights=area)
    owners={}
    for i,cell in enumerate(cells):
        for a,b in zip(cell,np.roll(cell,-1)):owners.setdefault(tuple(sorted((a,b))),[]).append(i//2)
    adjacent=[set() for _ in gamma]
    for a,b in owners.values():
        if a!=b:adjacent[a].add(b);adjacent[b].add(a)
    reconstructed=np.zeros((len(gamma),3,2))
    for i in range(len(gamma)):
        seen={i};front={i}
        for _ in range(2):
            nxt={j for k in front for j in adjacent[k] if j not in seen and normals[j]@normals[i]>.5}
            seen.update(nxt);front=nxt
        ids=np.array(sorted(seen-{i}),dtype=int)
        t=nodes[cells[2*i,1]]-nodes[cells[2*i,0]];t/=np.linalg.norm(t)
        basis=np.column_stack((t,np.cross(normals[i],t)))
        delta=centers[ids]-centers[i];design=delta@basis
        scale=np.sqrt(np.mean(design**2,axis=0));z=design/scale;w=1/np.linalg.norm(delta,axis=1)
        Q=np.column_stack((z,z[:,0]**2,z[:,0]*z[:,1],z[:,1]**2));W=Q*w[:,None]
        fields=np.column_stack((gamma,analytic_gamma));rhs=(fields[ids]-fields[i])*w[:,None]
        sv=np.linalg.svd(W,compute_uv=False)
        if len(sv)<5 or sv[-1]<=sv[0]*1e-10:
            slope=np.linalg.lstsq(z*w[:,None],rhs,rcond=1e-12)[0]
        else:slope=np.linalg.lstsq(W,rhs,rcond=1e-10)[0][:2]
        reconstructed[i]=-.5*basis@(slope/scale[:,None])
    grad=reconstructed[:,:,0];fit_exact=reconstructed[:,:,1]
    np.testing.assert_allclose(grad,np.loadtxt(saved/'quadratic_gradient.csv',delimiter=','),atol=1e-10,rtol=0)
    full=principal+grad
    np.testing.assert_allclose(full,np.loadtxt(saved/'quadratic_candidate_velocity.csv',delimiter=','),atol=1e-9,rtol=0)
    # Exact algebraic split. Geometry here means facet tangent projection ONLY.
    exact_grad=.75*tangent
    facet_grad=exact_grad-normals*np.sum(exact_grad*normals,axis=1)[:,None]
    components=dict(principal=principal-.75*tangent,
        normal_projection=facet_grad-exact_grad,
        analytic_sample_reconstruction=fit_exact-facet_grad,
        solved_strength_effect=grad-fit_exact)
    np.testing.assert_allclose(sum(components.values()),full-exact,atol=1e-12,rtol=0)
    rms=lambda v:float(np.sqrt(np.average(np.sum(v*v,axis=1),weights=area)))
    cprms=lambda v:float(np.sqrt(np.average((1-np.sum(v*v,axis=1)-exactcp)**2,weights=area)))
    cp_error=1-np.sum(full*full,axis=1)-exactcp
    worst=int(np.argmax(abs(cp_error)))
    # Individual replacements retain all other numerical contributions.
    interventions={k:dict(velocity_RMS=rms(full-v-exact),Cp_RMS=cprms(full-v),
        Cp_max=float(np.max(abs(1-np.sum((full-v)**2,axis=1)-exactcp))),
        Cp_error_at_original_worst=float(1-np.sum((full[worst]-v[worst])**2)-exactcp[worst])) for k,v in components.items()}
    regional={}
    for name,mask in [('polar',abs(radial[:,2])>.9),('remaining',abs(radial[:,2])<=.9)]:
        err=1-np.sum(full*full,axis=1)-exactcp
        regional[name]=dict(area_fraction=float(area[mask].sum()/area.sum()),
            Cp_squared_error_fraction=float(np.sum(area[mask]*err[mask]**2)/np.sum(area*err**2)))
    row=dict(m=m,triangles=len(cells),velocity_RMS=rms(full-exact),Cp_RMS=cprms(full),
        Cp_max=float(abs(cp_error[worst])),worst_parent=worst,worst_radial_position=radial[worst].tolist(),
        worst_normal=normals[worst].tolist(),
        gamma_RMS=float(np.sqrt(np.average((gamma-analytic_gamma)**2,weights=area))),
        normal_angle_RMS_deg=float(np.sqrt(np.average(np.rad2deg(np.arccos(np.clip(np.sum(normals*radial,axis=1),-1,1)))**2,weights=area))),
        component_velocity_RMS={k:rms(v) for k,v in components.items()},
        replacing_one_component_with_exact=interventions,regions=regional)
    results.append(row)
scope='Exact algebraic diagnostic, not independent causal percentages. Contributions can cancel. Principal includes geometry, constant-panel kernel and solved-strength errors; its internal causes are NOT separated. Normal projection is only one geometric effect. Analytic strengths sampled at radial projections include surface mapping error.'
(out/'audit.json').write_text(json.dumps(dict(cases=results,scope=scope),indent=2))
table=''.join(f"<tr><td>{r['triangles']}</td><td>{r['Cp_RMS']:.6f}</td>"+''.join(f"<td>{r['replacing_one_component_with_exact'][k]['Cp_RMS']:.6f}</td>" for k in components)+'</tr>' for r in results)
(out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;margin:40px}td,th{padding:10px}</style><h1>Localización del error: esfera agrupada</h1><p>'+scope+'</p><p>Error RMS Cp antes y después de reemplazar UNA contribución por su referencia analítica:</p><table><tr><th>Triángulos</th><th>Original</th><th>Principal</th><th>Proyección normal</th><th>Ajuste de muestras exactas</th><th>Efecto de intensidades resueltas</th></tr>'+table+'</table><p>Referencia: potencial exterior de esfera; convención gamma=-1.5*x, corrección=-0.5 grad gamma, principal=media entre velocidad exterior e interior nula.</p><a href="https://web.mit.edu/fluids-modules/www/potential_flows/LecturesHTML/lec1011/node35.html">Solución potencial de esfera (MIT)</a>',encoding='utf-8')
print(json.dumps(results,indent=2))
