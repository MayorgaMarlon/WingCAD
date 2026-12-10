"""Separate principal and gradient velocity changes on the unchanged Cp domain."""
from pathlib import Path
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def main():
    root=ROOT/'exports/flowpanel/weber'
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25));output={}
    for label,study,sub in [('WingCAD','cad_official_method','results'),('Official','official_refinement','')]:
        samples={}
        for level in ('medium','fine'):
            nodes,cells,fields=load_fields(root/study/level/sub/'wing_R.vtk')
            tri=nodes[cells];centers=tri.mean(axis=1);samples[level]={}
            for name,value in [('principal',fields['U']-fields['Ugradmu']),('gradient',fields['Ugradmu'])]:
                sides=[]
                for sign in (1,-1):
                    mask=centers[:,2]*sign>0
                    sides.append(np.stack([sample_panels(tri[mask],value[mask,i],x,eta) for i in range(3)],axis=-1))
                samples[level][name]=np.array(sides)
        old,new=samples['medium'],samples['fine']
        u0=old['principal']+old['gradient'];u1=new['principal']+new['gradient']
        contributions={}
        for name in ('principal','gradient'):
            du=new[name]-old[name]
            contributions[name]=-np.sum((u0+u1)*du,axis=-1)/30**2
        total=(np.sum(u0*u0,axis=-1)-np.sum(u1*u1,axis=-1))/30**2
        np.testing.assert_allclose(sum(contributions.values()),total,atol=1e-12,rtol=0)
        output[label]=dict(raw_Cp_change_RMS=float(np.sqrt(np.mean(total**2))),
            contribution_RMS={k:float(np.sqrt(np.mean(v*v))) for k,v in contributions.items()},
            correlation=float(np.corrcoef(contributions['principal'].ravel(),contributions['gradient'].ravel())[0,1]),
            note='Exact midpoint decomposition of raw Bernoulli Cp, before TE averaging. Contributions can cancel; RMS values are not additive. These are inter-mesh differences, not errors against an exact solution.')
    dest=Path(__file__).parent/'results/interior_pressure_diagnostic/velocity_audit.json'
    dest.write_text(json.dumps(output,indent=2));print(json.dumps(output,indent=2))


if __name__=='__main__':main()
