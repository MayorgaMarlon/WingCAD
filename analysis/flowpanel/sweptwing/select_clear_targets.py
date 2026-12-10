"""Geometry-only intersection of safe sample domains on three fixed meshes."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels

def clearance(points,tri):
    a=tri[:,1]-tri[:,0];b=tri[:,2]-tri[:,0];q=points-tri[:,0]
    aa=np.sum(a*a,axis=1);ab=np.sum(a*b,axis=1);bb=np.sum(b*b,axis=1)
    aq=np.sum(a*q,axis=1);bq=np.sum(b*q,axis=1);det=aa*bb-ab*ab
    u=(aq*bb-bq*ab)/det;v=(bq*aa-aq*ab)/det
    bary=np.minimum(np.minimum(u,v),1-u-v)
    distances=[]
    for k in range(3):
        edge=tri[:,(k+1)%3]-tri[:,k];rel=points-tri[:,k]
        fraction=np.clip(np.sum(rel*edge,axis=1)/np.sum(edge*edge,axis=1),0,1)
        distances.append(np.linalg.norm(rel-fraction[:,None]*edge,axis=1))
    return bary,np.min(distances,axis=0)

def main():
    base=ROOT/'exports/flowpanel/weber';out=base/'clear_target_selection';out.mkdir()
    source=base/'constant_boundary_control_run2/fixed_targets.csv'
    p=np.loadtxt(source,delimiter=',');x=(p[:,0]-p[:,1])/.49784;eta=2*p[:,1]/2.4892
    keep=np.ones(len(p),bool);rows=[];inputs={}
    for name in ('c36_s16','c36_s24','c36_s36'):
        folder=base/'shared_mode_span'/name
        nodes=np.loadtxt(folder/'nodes.csv',delimiter=',');cells=np.loadtxt(folder/'cells.csv',delimiter=',',dtype=int)-1
        triangles=nodes[cells];center=triangles.mean(axis=1);selected=np.zeros(len(p),int)
        for upper in (True,False):
            tm=(p[:,2]>=0)==upper;m=(center[:,1]>0)&((center[:,2]>=0)==upper)
            ids=sample_panels(triangles[m],np.arange(len(cells))[m],x[tm],eta[tm]);assert np.isfinite(ids).all();selected[tm]=ids.astype(int)
        bary,dist=clearance(p,triangles[selected]);valid=(bary>=.05)&(dist>=1e-5)
        keep &= valid;rows.append((name,bary,dist))
        for f in ('nodes.csv','cells.csv'):inputs[str((folder/f).relative_to(ROOT))]=hashlib.sha256((folder/f).read_bytes()).hexdigest()
    assert keep.sum()>100
    np.savetxt(out/'targets.csv',p[keep],delimiter=',');np.save(out/'retained_ids.npy',np.flatnonzero(keep))
    coverage=[]
    for lo,hi in zip(np.linspace(.05,.95,10)[:-1],np.linspace(.05,.95,10)[1:]):
        band=(eta>=lo-1e-12)&(eta<hi+1e-12)
        coverage.append(dict(eta_min=float(lo),eta_max=float(hi),candidates=int(band.sum()),retained=int((band&keep).sum())))
    audit=dict(candidates=len(p),retained=int(keep.sum()),excluded=int((~keep).sum()),barycentric_minimum=.05,edge_distance_minimum_m=1e-5,
        upper_retained=int(((p[:,2]>0)&keep).sum()),lower_retained=int(((p[:,2]<0)&keep).sum()),coverage=coverage,
        meshes=[dict(case=n,min_barycentric=float(b[keep].min()),min_edge_distance_m=float(d[keep].min())) for n,b,d in rows],inputs=inputs,
        note='Selection uses only geometry before evaluating velocity. Restricted sample domain; not whole-wing convergence. No force panels removed.')
    (out/'selection.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
