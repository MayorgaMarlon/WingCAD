"""Independent parent-gradient reconstruction and an explicitly experimental quadratic fit.

The principal field is recovered from the saved velocity and legacy gradient;
it must be independently replayed before interpreting candidate results.
"""
from pathlib import Path
import sys
import json
import tomllib
import hashlib
import numpy as np


def reconstruct(folder, output, *, root_sided=False, principal_override=None):
    audit = tomllib.loads((folder/'audit.toml').read_text())
    source = Path(audit['source'])
    for file, digest in audit.get('source_hashes', {}).items():
        assert hashlib.sha256((source/file).read_bytes()).hexdigest() == digest
    cfg = tomllib.loads((source/'case.toml').read_text())
    nodes = np.loadtxt(source/'nodes_C.csv', delimiter=',')
    cells = np.loadtxt(source/'cells_C.csv', delimiter=',', dtype=int)-1
    centers = np.loadtxt(folder/'centers.csv', delimiter=',')
    gamma = np.loadtxt(folder/'gamma.csv', delimiter=',')
    saved_u = np.loadtxt(folder/'velocity.csv', delimiter=',')
    raw_saved = np.loadtxt(folder/'cp_raw.csv', delimiter=',')
    tri = nodes[cells]
    av = np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0])/2
    areas = np.linalg.norm(av, axis=1)
    normals = av[::2]/areas[::2,None]
    np.testing.assert_allclose(normals, av[1::2]/areas[1::2,None], atol=1e-8, rtol=0)
    nc = cfg['contour_intervals']; owners = {}
    for i, cell in enumerate(cells):
        for a,b in zip(cell, np.roll(cell,-1)):
            owners.setdefault(tuple(sorted((int(a),int(b)))), []).append(i//2)
    adjacent = [set() for _ in gamma]; te = []
    for edge,pair in owners.items():
        assert len(pair) <= 2
        if len(pair) != 2: continue
        a,b = pair
        if cfg.get('validation_surface') != 'sphere' and all(v % nc == 0 for v in edge): te.append((a,b)); continue
        if a != b: adjacent[a].add(b);adjacent[b].add(a)
    # Smooth manufactured scalar and its exact ambient derivative.
    c=.49784; b=2.4892
    x=centers[:,0]/c; y=centers[:,1]/b
    smooth=np.sin(x)*np.cos(y)
    exact=np.column_stack((np.cos(x)*np.cos(y)/c, -np.sin(x)*np.sin(y)/b, np.zeros(len(gamma))))
    exact=-.5*(exact-normals*np.sum(exact*normals,axis=1)[:,None])
    legacy=np.zeros_like(centers); quadratic=np.zeros_like(centers)
    smooth_linear=np.zeros_like(centers); smooth_quad=np.zeros_like(centers)
    fallback=0; max_condition=0.; max_manufactured=0.
    for i in range(len(gamma)):
        seen={i};front={i}
        for _ in range(2):
            nxt={j for k in front for j in adjacent[k] if j not in seen and normals[j]@normals[i]>.5
                 and (not root_sided or centers[j,1]*centers[i,1]>0)}
            seen.update(nxt);front=nxt
        neighbors=np.array(sorted(seen-{i}), dtype=int)
        tangent=nodes[cells[2*i,1]]-nodes[cells[2*i,0]];tangent/=np.linalg.norm(tangent)
        basis=np.column_stack((tangent,np.cross(normals[i],tangent)))
        delta=centers[neighbors]-centers[i]; design=delta@basis
        scale=np.sqrt(np.mean(design**2,axis=0));weights=1/np.linalg.norm(delta,axis=1)
        normalized=design/scale
        A=normalized*weights[:,None]
        rhs=np.column_stack((gamma[neighbors]-gamma[i],smooth[neighbors]-smooth[i]))*weights[:,None]
        solution=np.linalg.lstsq(A,rhs,rcond=1e-12)[0]/scale[:,None]
        legacy[i],smooth_linear[i]=(-.5*basis@solution).T
        # Tangent-plane linear/quadratic manufactured data: recover known slope.
        Q=np.column_stack((normalized,normalized[:,0]**2,normalized[:,0]*normalized[:,1],normalized[:,1]**2))
        W=Q*weights[:,None];sv=np.linalg.svd(W,compute_uv=False)
        if len(sv)<5 or sv[-1] <= sv[0]*1e-10:
            quadratic[i]=legacy[i];smooth_quad[i]=smooth_linear[i];fallback+=1
            continue
        max_condition=max(max_condition,float(sv[0]/sv[-1]))
        manufactured=Q@np.array([.7,-.4,.2,.1,-.3])
        fit=np.linalg.lstsq(W,np.column_stack((rhs,manufactured*weights)),rcond=1e-10)[0]
        max_manufactured=max(max_manufactured,float(np.max(np.abs(fit[:2,2]-[.7,-.4]))))
        quadratic[i],smooth_quad[i]=(-.5*basis@(fit[:2,:2]/scale[:,None])).T
    assert max_manufactured<1e-8
    principal=np.loadtxt(principal_override,delimiter=',') if root_sided else saved_u-legacy
    alpha=np.deg2rad(cfg['aoa_deg']);direction=np.array([np.cos(alpha),0.,np.sin(alpha)])
    lift=np.cross(direction,[0.,1.,0.]);speed=cfg['speed_mps']
    # Independent prescribed-field control through the SAME fitted gradients.
    # This isolates reconstruction and Bernoulli, not the aerodynamic solve.
    amplitude=speed*c
    background=speed*(direction-normals*(normals@direction)[:,None])
    exact_velocity=background+amplitude*exact
    exact_cp=1-np.sum(exact_velocity**2,axis=1)/speed**2
    area_vector=av[::2]+av[1::2]
    parent_area=areas[::2]+areas[1::2]
    prescribed=[]
    for method,gradient in [('linear',smooth_linear),('quadratic',smooth_quad)]:
        velocity=background+amplitude*gradient
        pressure=1-np.sum(velocity**2,axis=1)/speed**2
        delta=pressure-exact_cp
        worst=int(np.argmax(abs(delta)))
        force_error=np.sum(-delta[:,None]*area_vector,axis=0)/cfg['sref_m2']
        prescribed.append(dict(method=method,
            velocity_relative_area_RMS=float(np.sqrt(np.average(np.sum((velocity-exact_velocity)**2,axis=1),weights=parent_area))/speed),
            Cp_area_RMS=float(np.sqrt(np.average(delta**2,weights=parent_area))),
            Cp_max_error=float(np.max(abs(delta))),
            Cp_worst_eta=float(2*abs(centers[worst,1])/b),
            Cp_worst_xc=float((centers[worst,0]-abs(centers[worst,1]))/c),
            CL_error=float(force_error@lift),CD_error=float(force_error@direction)))
    (output/'prescribed_field.json').write_text(json.dumps(dict(
        scope='Prescribed smooth scalar on actual wing mesh; reconstruction/Bernoulli/integration only. No solved aerodynamic boundary condition or wake validation.',
        gamma='Uinf*c*sin(x/c)*cos(y/b)',
        principal='Tangential projection of freestream onto each parent facet',
        exact_correction='-0.5 times analytic tangential gradient of prescribed gamma',
        pressure='Raw Bernoulli, no trailing-edge averaging on either field',
        reference='Analytic field at the same facet centers/normals; same discrete force quadrature',
        triangles=len(cells),records=prescribed),indent=2))
    records=[]
    for name,grad in [('legacy',legacy),('quadratic_candidate',quadratic)]:
        u=principal+grad
        assert np.max(np.abs(np.sum(grad*normals,axis=1)))<1e-8
        raw=1-np.sum(u*u,axis=1)/speed**2;cp=raw.copy()
        for a,b in te: cp[a]=cp[b]=(raw[a]+raw[b])/2
        cf=np.sum(-cp[:,None]*(av[::2]+av[1::2]),axis=0)/cfg['sref_m2']
        if name=='legacy' and not root_sided:
            np.testing.assert_allclose(raw,raw_saved,atol=1e-12,rtol=0)
            np.testing.assert_allclose([cf@lift,cf@direction],[audit['CL'],audit['CD']],atol=1e-10,rtol=0)
        records.append(dict(method=name,CL=float(cf@lift),CD=float(cf@direction),Cp_min=float(cp.min()),Cp_max=float(cp.max())))
        np.savetxt(output/f'{name}_velocity.csv',u,delimiter=',')
        np.savetxt(output/f'{name}_cp_raw.csv',raw,delimiter=',')
        np.savetxt(output/f'{name}_cp.csv',cp,delimiter=',')
    np.savetxt(output/'principal.csv',principal,delimiter=',')
    np.savetxt(output/'legacy_gradient.csv',legacy,delimiter=',')
    np.savetxt(output/'quadratic_gradient.csv',quadratic,delimiter=',')
    result=dict(case=folder.name,triangles=len(cells),records=records,
        smooth_linear_vector_rms=float(np.sqrt(np.mean(np.sum((smooth_linear-exact)**2,axis=1)))),
        smooth_quadratic_vector_rms=float(np.sqrt(np.mean(np.sum((smooth_quad-exact)**2,axis=1)))),
        manufactured_slope_max_error=max_manufactured,quadratic_fallbacks=fallback,max_scaled_condition=max_condition,
        root_sided=root_sided,
        principal_origin=str(principal_override) if root_sided else 'Saved velocity minus independently reconstructed legacy gradient; requires direct induced-field replay.',
        production_changed=False)
    (output/'audit.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    root=Path(sys.argv[1]).resolve();root.mkdir(exist_ok=False)
    base=root.parent/'parent_panel_control'
    for name in ['c24_s16','c36_s24','c54_s36','c81_s54','c122_s81']:
        dest=root/name;dest.mkdir();reconstruct(base/name,dest)
