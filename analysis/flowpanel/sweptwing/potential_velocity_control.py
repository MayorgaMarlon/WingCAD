"""Frozen directional potential/velocity comparison; no aerodynamic mutation."""
from pathlib import Path
import sys
import json
import hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels
from analysis.flowpanel.sweptwing.reconstructed_sampling import reconstruct


def rms(a):return float(np.sqrt(np.mean(np.asarray(a)**2)))


def main():
    out=Path(__file__).parent/'results/potential_velocity_control'
    if out.exists():raise FileExistsError('Previous experiment preserved')
    frozen=json.loads((Path(__file__).parent/'results/frozen_stage_control/frozen_inputs.json').read_text())
    def verify():
        for p,h in frozen.items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    verify();out.mkdir(parents=True)
    (out/'provenance.json').write_text(json.dumps(dict(frozen=frozen,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2))
    c=.49784;b=2.4892;v=30.
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    target=np.column_stack((x.ravel(),eta.ravel()));samples={};checks=[]
    for name in ('c24_s24','c36_s24','c54_s24','c36_s16','c36_s36'):
        folder=ROOT/'exports/flowpanel/weber'/('uniform_span_arc/medium' if name=='c36_s24' else 'uniform_span_cross/'+name)/'results'
        nodes,cells,f=load_fields(folder/'wing_C.vtk');tri=nodes[cells];center=tri.mean(axis=1)
        values=np.column_stack((f['Gamma']/(v*c),(f['U']-f['Ugradmu'])/v,f['Ugradmu']/v,f['Cp']))
        samples[name]={}
        for method in ('raw','affine8','affine16'):
            sides=[]
            for upper in (True,False):
                mask=(center[:,1]>0)&((center[:,2]>=0)==upper)
                if method=='raw':
                    result=np.stack([sample_panels(tri[mask],values[mask,j],x,eta) for j in range(8)],axis=-1)
                else:
                    points=np.column_stack(((center[mask,0]-center[mask,1])/c,2*center[mask,1]/b))
                    result,diag=reconstruct(points,values[mask],target,neighbors=int(method[6:]))
                    assert diag['outside_centroid_hull']==0
                    check,_=reconstruct(points,1+2*points[:,0]-3*points[:,1],target,neighbors=int(method[6:]))
                    np.testing.assert_allclose(check,1+2*target[:,0]-3*target[:,1],atol=1e-10)
                    checks.append(dict(case=name,method=method,upper=upper,**diag))
                    result=result.reshape((*x.shape,8))
                sides.append(result)
            samples[name][method]=np.array(sides)
            assert np.isfinite(samples[name][method]).all()
        print(name,'sampled',flush=True)
    rows=[]
    for direction,names in [('chord',('c24_s24','c36_s24','c54_s24')),('span',('c36_s16','c36_s24','c36_s36'))]:
        for old,new in zip(names,names[1:]):
            for method in ('raw','affine8','affine16'):
                a=samples[old][method];z=samples[new][method]
                dg=z[...,0]-a[...,0];dp=z[...,1:4]-a[...,1:4];dh=z[...,4:7]-a[...,4:7]
                u0=a[...,1:4]+a[...,4:7];u1=z[...,1:4]+z[...,4:7]
                p=-np.sum((u0+u1)*dp,axis=-1);h=-np.sum((u0+u1)*dh,axis=-1)
                raw=np.sum(u0*u0-u1*u1,axis=-1)
                np.testing.assert_allclose(p+h,raw,atol=1e-12)
                rows.append(dict(direction=direction,old=old,new=new,method=method,
                    Gamma_RMS_over_Vc=rms(dg),Gamma_centered_RMS_over_Vc=rms(dg-dg.mean()),
                    Gamma_mean_change=float(dg.mean()),
                    principal_vector_RMS_over_V=float(np.sqrt(np.mean(np.sum(dp*dp,axis=-1)))),
                    gradient_vector_RMS_over_V=float(np.sqrt(np.mean(np.sum(dh*dh,axis=-1)))),
                    total_vector_RMS_over_V=float(np.sqrt(np.mean(np.sum((dp+dh)**2,axis=-1)))),
                    principal_Cp_contribution_RMS=rms(p),gradient_Cp_contribution_RMS=rms(h),
                    contribution_correlation=float(np.corrcoef(p.ravel(),h.ravel())[0,1]),
                    sampled_saved_Cp_RMS=rms(z[...,7]-a[...,7]),Bernoulli_from_sampled_velocity_RMS=rms(raw)))
    verify()
    note=('Raw results retain original convergence sampling. Affine8/16 are diagnostic interpolation and can attenuate oscillations; they do not replace acceptance metrics. Centered Gamma removes one common mean difference across both surfaces for comparison only, not a solver gauge change. Small potential change does not imply small derivative change. Contributions are inter-mesh differences, not independent physical errors. Interpolated Cp differs from Bernoulli of interpolated velocity.')
    (out/'audit.json').write_text(json.dumps(dict(pairs=rows,sampling_checks=checks,note=note),indent=2))
    fig,axes=plt.subplots(1,2,figsize=(12,4))
    for direction,ax in zip(('chord','span'),axes):
        selected=[r for r in rows if r['direction']==direction and r['method']=='raw']
        for key,label in [('principal_Cp_contribution_RMS','Principal'),('gradient_Cp_contribution_RMS','Gradient'),('sampled_saved_Cp_RMS','Saved Cp')]:
            ax.plot([1,2],[r[key] for r in selected],'o-',label=label)
        ax.set(title=direction,xlabel='Refinement pair',ylabel='RMS inter-mesh change',xticks=[1,2]);ax.legend();ax.grid(alpha=.3)
    fig.tight_layout();fig.savefig(out/'contributions.png',dpi=150);plt.close(fig)
    keys=('direction','old','new','method','Gamma_RMS_over_Vc','gradient_vector_RMS_over_V','contribution_correlation','sampled_saved_Cp_RMS')
    table='<table><tr>'+''.join('<th>'+k+'</th>' for k in keys)+'</tr>'
    for r in rows:table+='<tr>'+''.join('<td>'+(f'{r[k]:.6g}' if isinstance(r[k],float) else r[k])+'</td>' for k in keys)+'</tr>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:16px system-ui;margin:30px}td,th{padding:8px;border-bottom:1px solid #ccc}img{max-width:100%}</style><h1>Frozen potential and velocity control</h1><img src="contributions.png">'+table+'</table><p>'+note+'</p><a href="audit.json">Full audit</a>',encoding='utf-8')
    print(json.dumps([r for r in rows if r['method']=='raw'],indent=2))


if __name__=='__main__':main()
