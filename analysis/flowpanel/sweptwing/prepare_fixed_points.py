"""Identical physical points for nonconstant and solved wing fields."""
from pathlib import Path
import sys,json,hashlib,argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields,gradient
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels

def main():
    base=ROOT/'exports/flowpanel/weber'
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=base/'fixed_points_control')
    parser.add_argument('--targets',type=Path,default=base/'constant_boundary_control_run2/fixed_targets.csv')
    args=parser.parse_args();out=args.output;out.mkdir();targetfile=args.targets
    targets=np.loadtxt(targetfile,delimiter=',');np.savetxt(out/'targets.csv',targets,delimiter=',')
    c=.49784;b=2.4892;V=30.;x=(targets[:,0]-abs(targets[:,1]))/c;e=2*abs(targets[:,1])/b
    records=[]
    for name in ('c36_s16','c36_s24','c36_s36'):
        source=base/('uniform_span_arc/medium' if name=='c36_s24' else 'uniform_span_cross/'+name)/'results/wing_C.vtk'
        nodes,cells,f=load_fields(source);tri=nodes[cells];center=tri.mean(axis=1);folder=out/name;folder.mkdir()
        selected=np.full(len(targets),-1,dtype=int)
        for upper in (True,False):
            tm=(targets[:,2]>=0)==upper;mask=(center[:,1]>0)&((center[:,2]>=0)==upper)
            ids=sample_panels(tri[mask],np.arange(len(cells))[mask],x[tm],e[tm]);assert np.isfinite(ids).all();selected[tm]=ids.astype(int)
        te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-c)<1e-9))
        sx=(center[:,0]-abs(center[:,1]))/c;se=2*abs(center[:,1])/b
        gamma=V*c*np.sin(np.pi*sx)**2*np.sin(np.pi*se)**2
        approx,n,_,_,_=gradient(nodes,cells,gamma,te)
        distance=abs(np.sum((targets-tri[selected,0])*n[selected],axis=1))
        assert distance.max()<1e-8, 'Targets not on the same faceted surface'
        dx=V*c*np.pi*np.sin(2*np.pi*x)*np.sin(np.pi*e)**2;de=V*c*np.sin(np.pi*x)**2*np.pi*np.sin(2*np.pi*e)
        derivative=np.column_stack((dx/c,-dx/c+2*de/b,np.zeros(len(targets))))
        exact=-.5*(derivative-n[selected]*np.sum(n[selected]*derivative,axis=1)[:,None])
        for label,value in [('smooth_gamma',gamma),('actual_gamma',f['Gamma']),('smooth_approx',approx[selected]),('smooth_exact',exact),('actual_gradient',f['Ugradmu'][selected]),('selected',selected)]:np.savetxt(folder/(label+'.csv'),value,delimiter=',')
        records.append(dict(case=name,source=str(source.relative_to(ROOT)),sha256=hashlib.sha256(source.read_bytes()).hexdigest(),max_target_plane_distance_m=float(distance.max())))
    (out/'preparation.json').write_text(json.dumps(dict(cases=records,targets=len(targets),target_sha256=hashlib.sha256(targetfile.read_bytes()).hexdigest()),indent=2))
    print(json.dumps(records,indent=2))
if __name__=='__main__':main()
