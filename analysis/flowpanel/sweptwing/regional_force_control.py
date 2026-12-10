"""Conservative geometric partition of saved constant-panel force fields."""
from pathlib import Path
import sys
import json
import tomllib
import hashlib
import argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk,B,C,Q,L,D


def area(poly):
    if len(poly)<3:return 0.
    p=np.asarray(poly);p=p-p[0]
    return abs(float(np.sum(p[:,0]*np.roll(p[:,1],-1)-p[:,1]*np.roll(p[:,0],-1))))/2


def clip(poly,axis,bound,sign):
    out=[]
    for a,b in zip(poly,poly[1:]+poly[:1]):
        ina=sign*(a[axis]-bound)>=0;inb=sign*(b[axis]-bound)>=0
        if ina:out.append(a)
        if ina!=inb:out.append(a+(b-a)*(bound-a[axis])/(b[axis]-a[axis]))
    return out


def fractions(triangle,edges):
    total=area(triangle)
    if total<=0:raise ValueError('Zero projected area')
    weights=np.zeros((len(edges)-1,len(edges)-1))
    for i,(x0,x1) in enumerate(zip(edges,edges[1:])):
        if triangle[:,0].max()<x0 or triangle[:,0].min()>x1:continue
        strip=clip(clip(list(triangle),0,x0,1),0,x1,-1)
        for j,(y0,y1) in enumerate(zip(edges,edges[1:])):
            if triangle[:,1].max()<y0 or triangle[:,1].min()>y1:continue
            weights[i,j]=area(clip(clip(strip,1,y0,1),1,y1,-1))/total
    np.testing.assert_allclose(weights.sum(),1,atol=1e-9,rtol=0)
    return weights


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--studies',nargs='+',default=['chord_resolved','uniform_span_arc'])
    parser.add_argument('--output',type=Path,default=Path(__file__).parent/'results/regional_force_control')
    args=parser.parse_args()
    edges=[-1e-9,.05,.95,1+1e-9]
    base=ROOT/'exports/flowpanel/weber';out=args.output
    out.mkdir(parents=True,exist_ok=True)
    cases=[];changes=[];inputs=[]
    for study in args.studies:
        previous=None
        for level in ('coarse','medium','fine'):
            folder=base/study/level/'results';source=folder/'wing_C.vtk'
            cfg=tomllib.loads((folder/'coefficients.toml').read_text())
            assert cfg['speed_mps']==30 and cfg['aoa_deg']==4.2 and cfg['density_kg_m3']==1.225
            tri,_,force=read_vtk(source)
            coords=np.stack(((tri[:,:,0]-abs(tri[:,:,1]))/C,2*abs(tri[:,:,1])/B),axis=-1)
            regional=np.zeros((3,3,3))
            for t,f in zip(coords,force):regional+=fractions(t,edges)[:,:,None]*f
            np.testing.assert_allclose(regional.sum(axis=(0,1)),force.sum(axis=0),atol=1e-8,rtol=1e-9)
            cl=regional@L/(Q*B*C);cd=regional@D/(Q*B*C)
            np.testing.assert_allclose([cl.sum(),cd.sum()],[cfg['CL'],cfg['CD_inviscid']],atol=1e-10,rtol=0)
            cases.append(dict(study=study,level=level,CL=cl.tolist(),CD=cd.tolist()))
            inputs.append(dict(path=str(source.relative_to(ROOT)),sha256=hashlib.sha256(source.read_bytes()).hexdigest()))
            if previous is not None:
                pcl,pcd,old=previous
                changes.append(dict(study=study,pair=f'{old} to {level}',delta_CL=(cl-pcl).tolist(),
                    delta_CD=(cd-pcd).tolist(),total_delta_CL=float((cl-pcl).sum()),total_delta_CD=float((cd-pcd).sum())))
            previous=cl,cd,level
    result=dict(cases=cases,changes=changes,inputs=inputs,
        x_regions=['LE: x/c 0–0.05','middle: 0.05–0.95','TE: 0.95–1'],
        span_regions=['root: eta 0–0.05','interior: 0.05–0.95','tip: 0.95–1'],
        note='Rows are chord regions, columns span regions. Both half-wings and both surfaces included. Panels crossing boundaries are split by projected polygon area, proportional to physical area on each planar triangle. All signed contributions sum to saved forces. No panels removed.')
    (out/'audit.json').write_text(json.dumps(result,indent=2))
    html='<h1>Conservative regional force changes</h1><p>'+result['note']+'</p>'
    for change in changes:
        html+=f'<h2>{change["study"]}: {change["pair"]}</h2><p>Total delta CD: {change["total_delta_CD"]:.9f}</p><table><tr><th>Delta CD</th>'+''.join(f'<th>{s}</th>' for s in result['span_regions'])+'</tr>'
        for name,row in zip(result['x_regions'],change['delta_CD']):html+='<tr><th>'+name+'</th>'+''.join(f'<td>{v:+.9f}</td>' for v in row)+'</tr>'
        html+='</table>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Regional force control</title><style>body{font:17px system-ui;margin:35px}td,th{padding:12px;border-bottom:1px solid #ccc}</style>'+html,encoding='utf-8')
    print(json.dumps(changes,indent=2))


if __name__=='__main__':main()
