"""Common-point coupled-mode changes on the original raw panel sampling grid."""
from pathlib import Path
import sys,json,tomllib,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields

def rms(x):return float(np.sqrt(np.mean(x*x)))

def main():
    base=ROOT/'exports/flowpanel/weber/shared_mode_span';samples={};inputs=[]
    names=('c36_s16','c36_s24','c36_s36')
    freestream=30*np.array([np.cos(np.deg2rad(4.2)),0,np.sin(np.deg2rad(4.2))])
    for name in names:
        folder=base/name;meta=json.loads((folder/'provenance.json').read_text())
        assert meta['common_grid']
        assert hashlib.sha256((ROOT/meta['source']).read_bytes()).hexdigest()==meta['sha256']
        checks=tomllib.loads((folder/'audit.toml').read_text())
        assert checks['principal_replay_max_mps']<1e-7 and checks['linearity_max_mps']<1e-7
        mapping=np.load(folder/'sample_rows.npy');ids=np.loadtxt(folder/'ids.csv',delimiter=',',dtype=int)-1
        s=np.loadtxt(folder/'shared_total_velocity.csv',delimiter=',')[mapping]
        d=np.loadtxt(folder/'difference_total_velocity.csv',delimiter=',')[mapping]
        _,_,f=load_fields(ROOT/meta['source'])
        np.testing.assert_allclose(s+d+freestream,f['U'][ids[mapping]],atol=1e-7,rtol=0)
        samples[name]=dict(shared=s,difference=d,U=s+d+freestream,Cp=f['Cp'][ids[mapping]])
        for path in [folder/'audit.toml',folder/'provenance.json',folder/'sample_rows.npy',folder/'shared_total_velocity.csv',folder/'difference_total_velocity.csv']:
            inputs.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    rows=[];contributions=[]
    for old,new in zip(names,names[1:]):
        a=samples[old];b=samples[new];s=b['shared']-a['shared'];d=b['difference']-a['difference']
        terms={key:-np.sum((a['U']+b['U'])*delta,axis=-1)/900 for key,delta in [('shared',s),('difference',d)]}
        cp=(np.sum(a['U']**2,axis=-1)-np.sum(b['U']**2,axis=-1))/900
        np.testing.assert_allclose(terms['shared']+terms['difference'],cp,atol=1e-12,rtol=0)
        rows.append(dict(old=old,new=new,shared_velocity_change_RMS_mps=float(np.sqrt(np.mean(np.sum(s*s,axis=-1)))),difference_velocity_change_RMS_mps=float(np.sqrt(np.mean(np.sum(d*d,axis=-1)))),shared_Cp_contribution_RMS=rms(terms['shared']),difference_Cp_contribution_RMS=rms(terms['difference']),total_raw_Cp_change_RMS=rms(cp),saved_Cp_change_RMS=rms(b['Cp']-a['Cp']),contribution_correlation=float(np.corrcoef(terms['shared'].ravel(),terms['difference'].ravel())[0,1])))
        contributions.append(terms)
    out=Path(__file__).parent/'results/shared_mode_span'
    if out.exists():raise FileExistsError('Previous report preserved')
    out.mkdir(parents=True)
    (out/'audit.json').write_text(json.dumps(dict(pairs=rows,inputs=inputs),indent=2))
    fig,axes=plt.subplots(2,2,figsize=(12,7),sharex=True,sharey=True)
    x=np.linspace(.01,.99,121);eta=np.linspace(.05,.95,25)
    limit=max(abs(v).max() for v in contributions[-1].values())
    for col,key in enumerate(('shared','difference')):
        for side in range(2):
            ax=axes[side,col];im=ax.pcolormesh(x,eta,contributions[-1][key][side],shading='nearest',cmap='coolwarm',vmin=-limit,vmax=limit)
            ax.set(title=key+' '+('upper' if side==0 else 'lower'),xlabel='x/c',ylabel='2y/b');fig.colorbar(im,ax=ax)
    fig.tight_layout();fig.savefig(out/'changes.png',dpi=150);plt.close(fig)
    table='<table><tr><th>Pair</th><th>Shared contribution RMS</th><th>Difference contribution RMS</th><th>Total Cp RMS</th></tr>'
    for r in rows:table+=f'<tr><td>{r["old"]} → {r["new"]}</td><td>{r["shared_Cp_contribution_RMS"]:.7f}</td><td>{r["difference_Cp_contribution_RMS"]:.7f}</td><td>{r["saved_Cp_change_RMS"]:.7f}</td></tr>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:17px system-ui;max-width:1200px;margin:35px auto}td,th{padding:12px;border-bottom:1px solid #ccc}img{max-width:100%}</style><h1>Coupled potential modes across span refinement</h1><p>Original 121 × 25 sampling grid, both right-half surfaces. Same frozen solutions; no interpolation or pressure smoothing.</p>'+table+'</table><img src="changes.png"><p>Exact midpoint decomposition of the raw Bernoulli pressure change. This is not superposition of independently calculated mode pressures. Contributions can cancel and their RMS values do not add. These are inter-mesh differences, not physical errors against an exact solution.</p><p>The decomposition localizes changing contributions but does not prove why they change or validate a correction. Whole-wing forces and convergence criteria remain unchanged. Colors use the full range of the displayed contributions.</p><a href="audit.json">Full audit</a>',encoding='utf-8')
    print(json.dumps(rows,indent=2))

if __name__=='__main__':main()
