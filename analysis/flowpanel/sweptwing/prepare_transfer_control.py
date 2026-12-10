"""Transfer the shared mode onto one fixed target mesh, with diagnostic controls."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstructed_sampling import reconstruct
from analysis.flowpanel.sweptwing.reconstruct_pressure import gradient

def main():
    base=ROOT/'exports/flowpanel/weber/shared_mode_span'
    out=ROOT/'exports/flowpanel/weber/shared_transfer_control';out.mkdir()
    data={}
    for name in ('c36_s24','c36_s36'):
        folder=base/name
        nodes=np.loadtxt(folder/'nodes.csv',delimiter=',');cells=np.loadtxt(folder/'cells.csv',delimiter=',',dtype=int)-1
        centers=nodes[cells].mean(axis=1);values=np.loadtxt(folder/'shared.csv',delimiter=',')
        data[name]=(nodes,cells,centers,values)
    sn,sc,sp,sv=data['c36_s24'];tn,tc,tp,tv=data['c36_s36']
    te=set(np.flatnonzero(abs(tn[:,0]-abs(tn[:,1])-.49784)<1e-9))
    ids=np.loadtxt(base/'c36_s36/ids.csv',delimiter=',',dtype=int)-1
    records=[]
    for count in (8,16):
        transfer=np.zeros(len(tc))
        for sign in (-1,1):
            # Upper and lower target nodes receive the same shared field.
            sm=(sp[:,2]>0)&(sp[:,1]*sign>0);tm=tp[:,1]*sign>0
            points=np.column_stack(((sp[sm,0]-abs(sp[sm,1]))/.49784,2*abs(sp[sm,1])/2.4892))
            targets=np.column_stack(((tp[tm,0]-abs(tp[tm,1]))/.49784,2*abs(tp[tm,1])/2.4892))
            values,diag=reconstruct(points,sv[sm],targets,neighbors=count)
            manufactured=1+2*points[:,0]-3*points[:,1]
            check,_=reconstruct(points,manufactured,targets,neighbors=count)
            affine_error=float(abs(check-(1+2*targets[:,0]-3*targets[:,1])).max())
            assert affine_error<1e-10
            # Round trip measures transfer sensitivity, not exact field error.
            unique=np.flatnonzero(tm & (tp[:,2]>0));pos=np.searchsorted(np.flatnonzero(tm),unique)
            back,_=reconstruct(targets[pos],values[pos],points,neighbors=count)
            records.append(dict(neighbors=count,half=sign,affine_max_error=affine_error,roundtrip_RMS_over_Vc=float(np.sqrt(np.mean((back-sv[sm])**2))/(30*.49784)),**diag))
            transfer[tm]=values
        grad=gradient(tn,tc,transfer,te)[0]
        np.savetxt(out/f'gamma_{count}.csv',transfer,delimiter=',')
        np.savetxt(out/f'gradient_{count}.csv',grad[ids],delimiter=',')
    inputs={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [base/n/f for n in data for f in ('nodes.csv','cells.csv','shared.csv')]}
    (out/'transfer.json').write_text(json.dumps(dict(checks=records,inputs=inputs,note='Extrapolation near boundaries is retained and counted; roundtrip is not proof of exact transfer. No new aerodynamic solve.'),indent=2))
    print(json.dumps(records,indent=2))
if __name__=='__main__':main()
