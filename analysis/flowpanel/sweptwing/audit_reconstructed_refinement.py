"""Supplemental common-point diagnostic; raw convergence verdict stays unchanged."""
from pathlib import Path
import sys
import json
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk,B,C
from analysis.flowpanel.sweptwing.reconstructed_sampling import reconstruct


def main():
    base=ROOT/'exports/flowpanel/weber';out=Path(__file__).parent/'results/reconstructed_refinement'
    out.mkdir(parents=True,exist_ok=True)
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    targets=np.column_stack((x.ravel(),eta.ravel()))
    exact=np.column_stack((np.ones(len(targets)),targets,np.sum(targets**2,axis=1)))
    pairs=[];validations=[];sensitivity=[]
    for study in ('chord_resolved','uniform_span_arc'):
        samples={}
        for level in ('coarse','medium','fine'):
            tri,cp,_=read_vtk(base/study/level/'results/wing_C.vtk');center=tri.mean(axis=1)
            coords=np.column_stack(((center[:,0]-abs(center[:,1]))/C,2*center[:,1]/B))
            values=np.column_stack((np.ones(len(cp)),coords,np.sum(coords**2,axis=1),cp))
            for neighbors in (8,16):
                surfaces=[]
                for upper in (True,False):
                    mask=(center[:,1]>0)&((center[:,2]>=0)==upper)
                    result,stats=reconstruct(coords[mask],values[mask],targets,neighbors)
                    np.testing.assert_allclose(result[:,:3],exact[:,:3],atol=1e-10,rtol=0)
                    assert stats['outside_centroid_hull']==0, 'Extrapolation is not accepted in this comparison'
                    validations.append(dict(study=study,level=level,neighbors=neighbors,upper=upper,
                        quadratic_RMS=float(np.sqrt(np.mean((result[:,3]-exact[:,3])**2))),**stats))
                    surfaces.append(result[:,4])
                samples[level,neighbors]=np.array(surfaces)
            sensitivity.append(dict(study=study,level=level,
                Cp_RMS_8_vs_16=float(np.sqrt(np.mean((samples[level,8]-samples[level,16])**2)))))
        for neighbors in (8,16):
            for old,new in (('coarse','medium'),('medium','fine')):
                delta=samples[new,neighbors]-samples[old,neighbors]
                pairs.append(dict(study=study,neighbors=neighbors,pair=f'{old} to {new}',
                    Cp_RMS=float(np.sqrt(np.mean(delta**2))),Cp_p95=float(np.quantile(abs(delta),.95))))
    summary=dict(validation=validations,pairs=pairs,neighbor_sensitivity=sensitivity,
        note='Supplemental affine reconstruction of saved Cp only. No solver or force changes. No new convergence acceptance and no subtraction from raw errors. Different neighbor counts expose reconstruction sensitivity.')
    (out/'audit.json').write_text(json.dumps(summary,indent=2))
    def table(rows):
        keys=list(rows[0]);return '<table><tr>'+''.join(f'<th>{k}</th>' for k in keys)+'</tr>'+''.join('<tr>'+''.join(
            f'<td>{r[k]:.7g}</td>' if isinstance(r[k],float) else f'<td>{r[k]}</td>' for k in keys)+'</tr>' for r in rows)+'</table>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Supplemental pressure comparison</title>'
        '<style>body{font:17px system-ui;margin:35px}td,th{padding:10px;border-bottom:1px solid #ccc}</style>'
        '<h1>Reconstructed pressure at common points</h1><p>'+summary['note']+'</p>'+table(pairs)+
        '<h2>Neighbor-count sensitivity</h2>'+table(sensitivity),encoding='utf-8')
    print(json.dumps(dict(pairs=pairs,sensitivity=sensitivity),indent=2))


if __name__=='__main__':main()
