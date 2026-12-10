"""Separate fixed-grid sampling error from flow using exact manufactured fields."""
from pathlib import Path
import sys
import json
import hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk,B,C
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def main():
    base=ROOT/'exports/flowpanel/weber';out=Path(__file__).parent/'results/sampling_refinement'
    out.mkdir(exist_ok=True,parents=True)
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    exact={'x':x,'eta':eta,'quadratic':x*x+eta*eta,'constant':np.ones_like(x)}
    rows=[];pairs=[];inputs=[]
    for study in ('chord_resolved','uniform_span_arc'):
        samples={}
        for level in ('coarse','medium','fine'):
            path=base/study/level/'results/wing_C.vtk';tri,cp,_=read_vtk(path)
            inputs.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            center=tri.mean(axis=1);xc=(center[:,0]-abs(center[:,1]))/C;ec=2*center[:,1]/B
            values={'x':xc,'eta':ec,'quadratic':xc*xc+ec*ec,'constant':np.ones(len(cp)),'Cp':cp}
            for name,value in values.items():
                surfaces=[]
                for upper in (True,False):
                    mask=(center[:,1]>0)&((center[:,2]>=0)==upper)
                    surfaces.append(sample_panels(tri[mask],value[mask],x,eta))
                sampled=np.array(surfaces);assert np.isfinite(sampled).all()
                samples[level,name]=sampled
                if name=='constant':np.testing.assert_array_equal(sampled,1)
                if name!='Cp':
                    error=sampled-exact[name]
                    rows.append(dict(study=study,level=level,field=name,
                        RMS=float(np.sqrt(np.mean(error**2))),p95=float(np.quantile(abs(error),.95))))
        for old,new in (('coarse','medium'),('medium','fine')):
            changes={name:float(np.sqrt(np.mean((samples[new,name]-samples[old,name])**2))) for name in values}
            a=samples[new,'x']-samples[old,'x'];b=samples[new,'eta']-samples[old,'eta']
            pairs.append(dict(study=study,pair=f'{old} to {new}',RMS=changes,
                coordinate_error_cross_moment=float(np.mean(a*b))))
    report=dict(manufactured_errors=rows,refinement_changes=pairs,inputs=inputs,
        note='Unit-gradient scalar fields are not actual Cp error estimates. Do not subtract these RMS values from Cp RMS. Constant fields must reproduce exactly. Existing convergence criteria remain unchanged.')
    (out/'audit.json').write_text(json.dumps(report,indent=2))
    table='<table><tr><th>Study</th><th>Pair</th><th>Actual Cp RMS</th><th>Unit x gradient RMS</th><th>Unit eta gradient RMS</th></tr>'
    for p in pairs:
        table+=f'<tr><td>{p["study"]}</td><td>{p["pair"]}</td>'+''.join(f'<td>{p["RMS"][k]:.7f}</td>' for k in ('Cp','x','eta'))+'</tr>'
    table+='</table>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Sampling refinement control</title>'
        '<style>body{font:17px system-ui;margin:35px}td,th{padding:12px;border-bottom:1px solid #ccc}</style>'
        '<h1>Fixed-grid sampling: manufactured-field control</h1><p>Same 121 by 25 interior sample positions and both surfaces as the convergence checks.</p>'+table+'<p>'+report['note']+'</p>',encoding='utf-8')
    print(json.dumps(pairs,indent=2))


if __name__=='__main__':main()
