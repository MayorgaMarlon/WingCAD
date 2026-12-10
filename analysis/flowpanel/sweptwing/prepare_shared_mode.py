"""Exact upper/lower paired-strength decomposition on a frozen mesh."""
from pathlib import Path
import sys,json,hashlib,argparse
import numpy as np
from scipy.spatial import cKDTree
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields,gradient
from analysis.flowpanel.sweptwing.compare import section_samples,C
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=ROOT/'exports/flowpanel/weber/uniform_span_arc/medium/results/wing_C.vtk')
    parser.add_argument('--output',type=Path,default=ROOT/'exports/flowpanel/weber/shared_mode_control')
    parser.add_argument('--common-grid',action='store_true')
    args=parser.parse_args();source=args.source.resolve();out=args.output.resolve();out.mkdir(parents=True)
    nodes,cells,f=load_fields(source);center=nodes[cells].mean(axis=1)
    upper=np.flatnonzero(center[:,2]>0);lower=np.flatnonzero(center[:,2]<0)
    distance,match=cKDTree(center[lower,:2]).query(center[upper,:2]);partner=lower[match]
    assert len(set(partner))==len(lower)==len(upper) and distance.max()<1e-8
    shared=np.zeros(len(cells));shared[upper]=shared[partner]=(f['Gamma'][upper]+f['Gamma'][partner])/2
    difference=f['Gamma']-shared
    te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-C)<1e-9))
    gs=gradient(nodes,cells,shared,te)[0];gd=gradient(nodes,cells,difference,te)[0]
    np.testing.assert_allclose(gs+gd,f['Ugradmu'],atol=1e-8)
    ids=np.unique(np.concatenate([s[:,2].astype(int) for eta in (.041,.163,.51,.9) for s in section_samples(nodes[cells],f['Cp'],eta)]))
    if args.common_grid:
        x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
        mapping=[]
        for top in (True,False):
            mask=(center[:,1]>0)&((center[:,2]>=0)==top)
            selected=sample_panels(nodes[cells][mask],np.arange(len(cells))[mask],x,eta)
            assert np.isfinite(selected).all()
            mapping.append(selected.astype(int))
        mapping=np.array(mapping);ids=np.unique(mapping)
        np.save(out/'sample_rows.npy',np.searchsorted(ids,mapping))
    edges={}
    for i,cell in enumerate(cells):
        for ia in range(3):
            ib=(ia+1)%3;a,b=cell[[ia,ib]]
            if a in te and b in te:edges.setdefault(tuple(sorted((a,b))),[]).append((i,ia,ib))
    shedding=[]
    for pair in edges.values():
        assert len(pair)==2
        u,l=sorted(pair,key=lambda p:-center[p[0],2]);shedding.append([u[0],u[2],u[1],l[0],l[2],l[1]])
    for name,array in [('nodes',nodes),('cells',cells+1),('ids',ids+1),('shedding',np.array(shedding)+1),('gamma',f['Gamma']),('shared',shared),('difference',difference),('grad_shared',gs[ids]),('grad_difference',gd[ids]),('expected',f['U'][ids]-f['Ugradmu'][ids])]:
        np.savetxt(out/(name+'.csv'),array,delimiter=',',fmt='%.17g')
    (out/'provenance.json').write_text(json.dumps(dict(source=str(source.relative_to(ROOT)),sha256=hashlib.sha256(source.read_bytes()).hexdigest(),targets=len(ids),common_grid=args.common_grid,pairing_max_distance_m=float(distance.max())),indent=2))
    print(out,len(ids))
if __name__=='__main__':main()
