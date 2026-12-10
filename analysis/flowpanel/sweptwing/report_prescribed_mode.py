"""Separate known-gradient and discrete induced-field changes without transfer."""
from pathlib import Path
import json,tomllib,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def rms(v):return float(np.sqrt(np.mean(np.sum(v*v,axis=-1))))

def main():
    root=Path(__file__).resolve().parents[3];base=root/'exports/flowpanel/weber'
    source=base/'prescribed_mode_control'
    prep=json.loads((source/'preparation.json').read_text())
    for path,sha in prep['inputs'].items():assert hashlib.sha256((root/path).read_bytes()).hexdigest()==sha
    names=('c36_s16','c36_s24','c36_s36');samples={};errors=[]
    for name in names:
        folder=source/name;check=tomllib.loads((folder/'audit.toml').read_text());assert check['replay_max_mps']<1e-7
        mapping=np.load(base/'shared_mode_span'/name/'sample_rows.npy')
        for mode in ('constant','smooth'):
            fields={label:np.loadtxt(folder/f'{mode}_{label}.csv',delimiter=',')[mapping] for label in ('induced','approx','exact')}
            samples[name,mode]=fields
            errors.append(dict(case=name,mode=mode,common_grid_gradient_error_RMS_mps=rms(fields['approx']-fields['exact'])))
    pairs=[]
    for mode in ('constant','smooth'):
        for old,new in zip(names,names[1:]):
            a=samples[old,mode];b=samples[new,mode]
            di=b['induced']-a['induced'];da=b['approx']-a['approx'];de=b['exact']-a['exact']
            pairs.append(dict(mode=mode,old=old,new=new,induced_change_RMS_mps=rms(di),exact_gradient_change_RMS_mps=rms(de),reconstructed_gradient_change_RMS_mps=rms(da),total_with_exact_gradient_change_RMS_mps=rms(di+de),total_with_reconstructed_gradient_change_RMS_mps=rms(di+da),gradient_error_change_RMS_mps=rms(da-de)))
    out=Path(__file__).parent/'results/prescribed_mode_control';out.mkdir(parents=True,exist_ok=False)
    note='Prescribed strengths are not a solved wing flow. Exact refers only to the tangent derivative of the prescribed potential, not to induced velocity. Fixed chord resolution and original containing-panel sampling remain. No pressure convergence or production correction is asserted.'
    (out/'audit.json').write_text(json.dumps(dict(pairs=pairs,gradient_errors=errors,preparation=prep,note=note),indent=2))
    fig,ax=plt.subplots(figsize=(9,5))
    smooth=[p for p in pairs if p['mode']=='smooth']
    for key,label in [('total_with_exact_gradient_change_RMS_mps','Induced + exact gradient'),('total_with_reconstructed_gradient_change_RMS_mps','Induced + reconstructed gradient'),('gradient_error_change_RMS_mps','Change of gradient error')]:
        ax.plot([1,2],[p[key] for p in smooth],'o-',label=label)
    ax.set(xlabel='Span-refinement pair',ylabel='RMS velocity change (m/s)',xticks=[1,2]);ax.grid(alpha=.3);ax.legend();fig.tight_layout();fig.savefig(out/'changes.png',dpi=150);plt.close(fig)
    keys=('mode','old','new','induced_change_RMS_mps','total_with_exact_gradient_change_RMS_mps','total_with_reconstructed_gradient_change_RMS_mps')
    table='<table><tr>'+''.join('<th>'+k+'</th>' for k in keys)+'</tr>'
    for r in pairs:table+='<tr>'+''.join('<td>'+(f'{r[k]:.7g}' if isinstance(r[k],float) else r[k])+'</td>' for k in keys)+'</tr>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:16px system-ui;max-width:1250px;margin:35px auto}td,th{padding:10px;border-bottom:1px solid #ccc}img{max-width:100%}</style><h1>Prescribed shared potential: no inter-mesh transfer</h1><p>'+prep['formula']+'</p><p>Same formulas evaluated directly at each centroid. Constant and smooth controls, unchanged wake and velocity kernels.</p><img src="changes.png">'+table+'</table><p>'+note+'</p><a href="audit.json">Full audit</a>',encoding='utf-8')
    print(json.dumps(dict(pairs=pairs,errors=errors),indent=2))
if __name__=='__main__':main()
