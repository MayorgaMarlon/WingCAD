"""Isolated, one-sided corner derivative experiment; never a production default."""
from pathlib import Path
import sys, json, csv, hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.compare import B,C,Q,L,D
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def corner_gradient(nodes,cells,gamma,grad,groups,route,level):
    """Same two-ring, one-sided corner operator used by both audits."""
    tri=nodes[cells];centers=tri.mean(axis=1)
    av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
    normals=av/np.linalg.norm(av,axis=1)[:,None]
    audits=[]
    edges={};adj=[set() for _ in cells];boundary=set();wake=set()
    for i,cell in enumerate(cells):
        for a,b in zip(cell,np.roll(cell,-1)):
            edges.setdefault(tuple(sorted((a,b))),[]).append(i)
    for (a,b),ids in edges.items():
        assert len(ids)<=2
        if np.max(abs(nodes[[a,b],0]-abs(nodes[[a,b],1])-C))<1e-9:
            wake.update(ids)
        elif len(ids)==2:
            i,j=ids;adj[i].add(j);adj[j].add(i)
        if len(ids)==1:boundary.update(ids)
    # Exact TE triangles have their cell gradient cancelled by native code.
    # Only the adjacent TE-group triangle with a missing edge is replaced.
    selected=sorted((boundary & set(groups.ravel()))-wake)
    assert len(selected)==4
    corrected=grad.copy()
    for i in selected:
        seen={i};front={i}
        for _ in range(2):
            front={j for k in front for j in adj[k] if j not in seen and normals[j]@normals[i]>.5}
            seen.update(front)
        ids=sorted(seen-{i});delta=centers[ids]-centers[i]
        tangent=tri[i,1]-tri[i,0];tangent/=np.linalg.norm(tangent)
        basis=np.column_stack((tangent,np.cross(normals[i],tangent)))
        uv=delta@basis;weight=1/np.linalg.norm(delta,axis=1)
        scale=np.sqrt(np.mean(uv**2,axis=0));matrix=uv/scale*weight[:,None]
        assert np.linalg.matrix_rank(matrix)==2
        def fit(values):
            slope=np.linalg.lstsq(matrix,values*weight,rcond=1e-12)[0]/scale
            return -.5*basis@slope
        constant_error=np.linalg.norm(fit(np.zeros(len(ids))))
        direction=np.array([.7,-.4])
        affine_error=np.linalg.norm(fit(uv@direction)+.5*basis@direction)
        assert constant_error<1e-12 and affine_error<1e-10
        # Nonlinear analytic ambient field, not used to construct the operator.
        phase=centers[:,0]/C+.37*centers[:,1]/B
        smooth=np.sin(phase)
        exact=-.5*np.cos(phase[i])*(np.eye(3)-np.outer(normals[i],normals[i]))@np.array([1/C,.37/B,0.])
        smooth_error=np.linalg.norm(fit(smooth[ids]-smooth[i])-exact)
        corrected[i]=fit(gamma[ids]-gamma[i])
        audits.append(dict(route=route,level=level,cell=int(i),eta=float(2*abs(centers[i,1])/B),
            neighbors=ids,condition=float(np.linalg.cond(matrix)),constant_error=float(constant_error),
            affine_error=float(affine_error),smooth_error=float(smooth_error),
            native_gradient_speed=float(np.linalg.norm(grad[i])),candidate_gradient_speed=float(np.linalg.norm(corrected[i])),
            normal_component=float(corrected[i]@normals[i])))
    return corrected,audits,selected


def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=False)
    base=ROOT/'exports/flowpanel/weber/root_connectivity_control'
    criteria=json.loads((ROOT/'exports/flowpanel/weber/cad_official_method/criteria.json').read_text())
    audits=[];results=[];pairs=[];hashes={}
    x,e=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    for route in ('cad','official'):
        previous=None
        for level in ('coarse','medium','fine'):
            folder=base/f'{route}_{level}'
            def read(name):
                p=folder/name;hashes[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
                return np.loadtxt(p,delimiter=',')
            nodes=read('nodes_disconnected.csv');cells=read('cells_disconnected.csv').astype(int)-1
            gamma=read('gamma.csv');principal=read('principal.csv');grad=read('gradient.csv')
            groups=read('groups.csv').astype(int)-1
            source=folder/'disconnected/wing.vtk'
            hashes[str(source.relative_to(ROOT))]=hashlib.sha256(source.read_bytes()).hexdigest()
            _,_,fields=load_fields(source)
            tri=nodes[cells];centers=tri.mean(axis=1)
            av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
            areas=np.linalg.norm(av,axis=1);normals=av/areas[:,None]
            corrected,local_audits,selected=corner_gradient(nodes,cells,gamma,grad,groups,route,level)
            audits.extend(local_audits)
            def pressure(g):
                cp=1-np.sum((principal+g)**2,axis=1)/900
                for group in groups:cp[group]=cp[group].mean()
                return cp
            original=pressure(grad);np.testing.assert_allclose(original,fields['Cp'],atol=1e-8,rtol=0)
            cp=pressure(corrected);forces=-Q*cp[:,None]*av
            changed=set(np.flatnonzero(abs(cp-original)>1e-10))
            allowed=set(j for group in groups if any(i in selected for i in group) for j in group)
            assert changed<=allowed
            values=np.array([sample_panels(tri[m],cp[m],x,e) for upper in (True,False)
                for m in [(centers[:,1]>0)&((centers[:,2]>0)==upper)]])
            original_values=np.array([sample_panels(tri[m],original[m],x,e) for upper in (True,False)
                for m in [(centers[:,1]>0)&((centers[:,2]>0)==upper)]])
            r=dict(route=route,level=level,triangles=len(cells),CL=float(forces.sum(axis=0)@L/(Q*B*C)),
                CD=float(forces.sum(axis=0)@D/(Q*B*C)),Cp_min=float(cp.min()),
                changed_pressure_panels=len(changed),sample_change_max=float(np.max(abs(values-original_values))))
            results.append(r)
            if previous:
                old,v=previous;diff=values-v
                metrics=dict(CL_relative_percent=100*abs(r['CL']/old['CL']-1),CD_relative_percent=100*abs(r['CD']/old['CD']-1),
                    Cp_rms=float(np.sqrt(np.mean(diff**2))),Cp_p95=float(np.quantile(abs(diff),.95)))
                pairs.append(dict(route=route,old=old['level'],new=level,**metrics,passed=all(metrics[k]<=criteria[k] for k in metrics)))
            previous=r,values
    for name,data in [('coefficients.csv',results),('refinement.csv',pairs),('stencils.csv',audits)]:
        with (out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    (out/'audit.json').write_text(json.dumps(dict(inputs_sha256=hashes,criteria=criteria,stencils=audits,results=results,pairs=pairs,
        limitation='Fixed aerodynamic solution; corner-only derivative experiment. Tangent affine consistency does not establish the physical crease limit. Smooth-field errors must also be examined.'),indent=2))
    table=''.join(f"<tr><td>{r['route']} {r['level']}</td><td>{r['CL']:.8f}</td><td>{r['CD']:.8f}</td><td>{r['Cp_min']:.5f}</td><td>{r['sample_change_max']:.3g}</td></tr>" for r in results)
    (out/'report.html').write_text('''<!doctype html><meta charset="utf-8"><title>Corner stencil validation</title>
    <style>body{font:18px system-ui;max-width:1150px;margin:40px auto}td,th{padding:10px;border-bottom:1px solid #ccc}</style>
    <h1>Reconstrucción unilateral en cuatro esquinas</h1><p>Campo constante y afín tangencial verificados en 24 vecindades.
    Campo sinusoidal independiente evaluado en las tres resoluciones. No se cruzan la estela ni la raíz; dos anillos de vecinos,
    normales con producto escalar mayor que 0,5. Sin ajuste a Cp ni recorte de presión.</p>
    <table><tr><th>Caso</th><th>CL</th><th>CD</th><th>Cp mínimo</th><th>Cambio Cp en muestras interiores</th></tr>'''+table+'''</table>
    <p>Solo cambia el gradiente de cuatro triángulos y la presión de sus grupos de borde de salida.
    No es una nueva solución aerodinámica ni una corrección habilitada en WingCAD. La consistencia local no prueba la condición física en la arista.</p>
    <a href="stencils.csv">Vecinos y errores analíticos</a> · <a href="refinement.csv">Criterios de convergencia</a> · <a href="audit.json">Auditoría completa</a>''',encoding='utf-8')
    print(json.dumps(dict(results=results,pairs=pairs,smooth_errors=[(r,l,max(a['smooth_error'] for a in audits if a['route']==r and a['level']==l)) for r in ('cad','official') for l in ('coarse','medium','fine')]),indent=2))

if __name__=='__main__':main()
