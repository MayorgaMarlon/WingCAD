"""Experimental distance-selected stencils; frozen meshes and solved fields."""
from pathlib import Path
import sys
import json
import hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields,gradient
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
import tomllib


def reconstruct(nodes,cells,values,te):
    """Nearest 12 connected neighbors within four rings; same weighted linear fit.

    No crossing TE or normals exceeding 60 degrees relative to target. Uses
    Euclidean distances, not aerodynamic data, to select a fixed-size stencil.
    """
    tri=nodes[cells];centers=tri.mean(axis=1)
    normal=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
    normal/=np.linalg.norm(normal,axis=1)[:,None]
    edges={};adj=[set() for _ in cells]
    for i,cell in enumerate(cells):
        for a,b in zip(cell,np.roll(cell,-1)):edges.setdefault(tuple(sorted((a,b))),[]).append(i)
    for (a,b),ids in edges.items():
        if len(ids)==2 and not(a in te and b in te):
            i,j=ids;adj[i].add(j);adj[j].add(i)
    result=np.zeros((len(cells),3));counts=[]
    for i in range(len(cells)):
        seen={i};front={i}
        for _ in range(4):
            front={j for k in front for j in adj[k] if j not in seen and normal[j]@normal[i]>.5}
            seen.update(front)
        ids=sorted(seen-{i},key=lambda j:(np.linalg.norm(centers[j]-centers[i]),j))[:12]
        counts.append(len(ids))
        t=tri[i,1]-tri[i,0];t/=np.linalg.norm(t);b=np.cross(normal[i],t)
        delta=centers[ids]-centers[i];weight=1/np.linalg.norm(delta,axis=1)
        matrix=np.column_stack((delta@t,delta@b));scale=np.sqrt(np.mean(matrix**2,axis=0))
        fit,_,rank,_=np.linalg.lstsq(matrix/scale*weight[:,None],(values[ids]-values[i])*weight,rcond=1e-12)
        assert rank==2
        fit/=scale;result[i]=-.5*(fit[0]*t+fit[1]*b)
    return result,normal,counts


def main():
    out=Path(__file__).parent/'results/physical_stencil_control'
    if out.exists():raise FileExistsError('Preserve previous experiment')
    out.mkdir(parents=True)
    frozen=json.loads((Path(__file__).parent/'results/frozen_stage_control/frozen_inputs.json').read_text())
    def verify():
        for p,h in frozen.items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    verify()
    source=Path(__file__);(out/'provenance.json').write_text(json.dumps(dict(frozen_inputs=frozen,experiment_sha256=hashlib.sha256(source.read_bytes()).hexdigest()),indent=2))
    base=ROOT/'exports/flowpanel/weber';rows={};samples={}
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    cases=('c24_s24','c36_s24','c54_s24','c36_s16','c36_s36')
    for name in cases:
        folder=base/('uniform_span_arc/medium' if name=='c36_s24' else 'uniform_span_cross/'+name)/'results'
        cfg=tomllib.loads((folder/'coefficients.toml').read_text());nodes,cells,f=load_fields(folder/'wing_C.vtk')
        tri=nodes[cells];center=tri.mean(axis=1);c=cfg['sref_m2']/cfg['bref_m'];b=cfg['bref_m']
        te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-c)<1e-9))
        interior=(abs(2*center[:,1]/b)>.05)&(abs(2*center[:,1]/b)<.95)&((center[:,0]-abs(center[:,1]))/c>.05)&((center[:,0]-abs(center[:,1]))/c<.95)
        known={}
        for label,v in [('constant',np.zeros(3)),('x',np.eye(3)[0]),('y',np.eye(3)[1]),('z',np.eye(3)[2])]:
            actual,n,counts=reconstruct(nodes,cells,1+center@v,te)
            exact=-.5*(v-n*(n@v)[:,None]);err=np.linalg.norm(actual-exact,axis=1)
            if label=='constant':np.testing.assert_allclose(actual,0,atol=1e-12)
            np.testing.assert_allclose(np.sum(actual*n,axis=1),0,atol=1e-12)
            known[label]=dict(all_RMS=float(np.sqrt(np.mean(err**2))),interior_RMS=float(np.sqrt(np.mean(err[interior]**2))))
        actual,n,counts=reconstruct(nodes,cells,f['Gamma'],te)
        _,_,areas,wake,_=gradient(nodes,cells,f['Gamma'],te)
        velocity=f['U']-f['Ugradmu']+actual
        cp=1-np.sum(velocity**2,axis=1)/cfg['speed_mps']**2
        for i,j in wake:cp[i]=cp[j]=(cp[i]+cp[j])/2
        forces=-cp[:,None]*areas[:,None]*n/cfg['sref_m2']
        alpha=np.deg2rad(cfg['aoa_deg']);d=np.array([np.cos(alpha),0,np.sin(alpha)]);l=np.cross(d,[0,1,0])
        rows[name]=dict(known=known,CL=float(forces.sum(axis=0)@l),CD=float(forces.sum(axis=0)@d),baseline_CL=cfg['CL'],baseline_CD=cfg['CD_inviscid'],Cp_min=float(cp.min()),neighbors_min=min(counts),neighbors_max=max(counts))
        samples[name]=np.array([sample_panels(tri[m],cp[m],x,eta) for m in [(center[:,1]>0)&(center[:,2]>=0),(center[:,1]>0)&(center[:,2]<0)]])
        assert np.isfinite(samples[name]).all()
        print(name,json.dumps(rows[name]),flush=True)
    pairs=[]
    for direction,names in [('chord',cases[:3]),('span',('c36_s16','c36_s24','c36_s36'))]:
        for old,new in zip(names,names[1:]):
            delta=samples[new]-samples[old];a,z=rows[old],rows[new]
            metrics=dict(CL_percent=100*abs(z['CL']/a['CL']-1),CD_percent=100*abs(z['CD']/a['CD']-1),Cp_RMS=float(np.sqrt(np.mean(delta**2))),Cp_p95=float(np.quantile(abs(delta),.95)))
            pairs.append(dict(direction=direction,old=old,new=new,**metrics,passed=all(v<=limit for v,limit in zip(metrics.values(),(1,5,.02,.05)))))
    verify();result=dict(cases=rows,pairs=pairs,production_changed=False)
    (out/'audit.json').write_text(json.dumps(result,indent=2))
    table='<table><tr><th>Direction</th><th>Pair</th><th>CL %</th><th>CD %</th><th>Cp RMS</th><th>Cp p95</th><th>Pass</th></tr>'
    for p in pairs:table+='<tr>'+''.join('<td>'+str(p[k])+'</td>' for k in ('direction','old','CL_percent','CD_percent','Cp_RMS','Cp_p95','passed'))+'</tr>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:17px system-ui;margin:35px}td,th{padding:10px;border-bottom:1px solid #ccc}</style><h1>Physical-distance stencil experiment</h1><p>Nearest 12 connected neighbors within four rings. Same frozen meshes, Gamma, principal velocity and TE averaging. Experimental only.</p>'+table+'</table><p>Unchanged acceptance criteria; no clipping or reference fitting. Full manufactured-field tests and coefficients:</p><a href="audit.json">Numerical audit</a>',encoding='utf-8')
    print(json.dumps(pairs),flush=True)


if __name__=='__main__':main()
