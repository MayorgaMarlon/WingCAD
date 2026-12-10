"""Prescribed smooth shared strengths, sampled analytically without transfer."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import gradient

def main():
    base=ROOT/'exports/flowpanel/weber/shared_mode_span'
    dest=ROOT/'exports/flowpanel/weber/prescribed_mode_control';dest.mkdir()
    rows=[];inputs={}
    for name in ('c36_s16','c36_s24','c36_s36'):
        source=base/name;out=dest/name;out.mkdir()
        nodes=np.loadtxt(source/'nodes.csv',delimiter=',');cells=np.loadtxt(source/'cells.csv',delimiter=',',dtype=int)-1
        ids=np.loadtxt(source/'ids.csv',delimiter=',',dtype=int)-1
        p=nodes[cells].mean(axis=1);c=.49784;b=2.4892;V=30.
        x=(p[:,0]-abs(p[:,1]))/c;e=2*abs(p[:,1])/b;s=np.sign(p[:,1])
        te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-c)<1e-9))
        for mode in ('constant','smooth'):
            if mode=='constant':gamma=np.full(len(cells),V*c);derivative=np.zeros_like(p)
            else:
                gamma=V*c*np.sin(np.pi*x)**2*np.sin(np.pi*e)**2
                dx=V*c*np.pi*np.sin(2*np.pi*x)*np.sin(np.pi*e)**2
                de=V*c*np.sin(np.pi*x)**2*np.pi*np.sin(2*np.pi*e)
                derivative=np.column_stack((dx/c,-s*dx/c+s*2*de/b,np.zeros(len(cells))))
            approx,n,_,_,_=gradient(nodes,cells,gamma,te)
            exact=-.5*(derivative-n*np.sum(n*derivative,axis=1)[:,None])
            if mode=='constant':np.testing.assert_allclose(approx,0,atol=1e-12)
            np.testing.assert_allclose(np.sum(exact*n,axis=1),0,atol=1e-12)
            for label,a in [('gamma',gamma),('approx',approx[ids]),('exact',exact[ids])]:
                np.savetxt(out/f'{mode}_{label}.csv',a,delimiter=',')
            rows.append(dict(case=name,mode=mode,gradient_error_RMS_over_V=float(np.sqrt(np.mean(np.sum((approx-exact)**2,axis=1)))/V)))
        for filename in ('nodes.csv','cells.csv','ids.csv','shedding.csv','sample_rows.npy'):
            p=source/filename;inputs[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
    (dest/'preparation.json').write_text(json.dumps(dict(cases=rows,inputs=inputs,formula='Gamma=Vc sin(pi xi)^2 sin(pi eta)^2; xi=(x-|y|)/c, eta=2|y|/b. Constant control Gamma=Vc.',note='Known derivative, not an exact solved aerodynamic velocity. No transfer between meshes.'),indent=2))
    print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
