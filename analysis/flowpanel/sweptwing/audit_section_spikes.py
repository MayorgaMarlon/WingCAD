"""Trace plotted spikes to saved cells; never smooth or modify the solution."""
from pathlib import Path
import sys
import csv
import json
import hashlib
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import section_samples, B, C
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields, gradient


def main():
    source=ROOT/'exports/flowpanel/gui_weber_validation/coarse/runs/fd358acda60c4b1799e9f3f8248b3843/results/wing_C.vtk'
    nodes,cells,fields=load_fields(source);tri=nodes[cells]
    cfg=tomllib.loads(source.with_name('coefficients.toml').read_text())
    speed=cfg['speed_mps']
    te=set(np.flatnonzero(abs(nodes[:,0]-abs(nodes[:,1])-C)<1e-9))
    rebuilt,normals,areas,wake,_=gradient(nodes,cells,fields['Gamma'],te)
    np.testing.assert_allclose(rebuilt,fields['Ugradmu'],atol=1e-8,rtol=1e-8)
    principal=fields['U']-fields['Ugradmu']
    raw_all=1-np.sum(fields['U']**2,axis=1)/speed**2
    expected=raw_all.copy()
    for i,j in wake:expected[i]=expected[j]=(raw_all[i]+raw_all[j])/2
    np.testing.assert_allclose(expected,fields['Cp'],atol=2e-10,rtol=0)
    np.testing.assert_allclose(-.5*cfg['density_kg_m3']*speed**2*areas[:,None]*normals*expected[:,None],fields['F'],atol=2e-10)
    out=Path(__file__).parent/'results/section_spikes';out.mkdir(exist_ok=True,parents=True)
    rows=[];summary=[];jumps=[]
    fig,axes=plt.subplots(2,2,figsize=(12,7))
    for col,eta in enumerate((.041,.163)):
        for side,points in enumerate(section_samples(tri,fields['Cp'],eta)):
            ids=points[:,2].astype(int);cp=points[:,1]
            raw=raw_all[ids]
            differences=np.diff(cp);interior=(points[:,0]>.03)&(points[:,0]<.95)
            turns=(differences[:-1]*differences[1:]<0)&interior[1:-1]
            summary.append(dict(eta=eta,surface=side,panels=len(ids),interior_turns=int(turns.sum()),
                max_saved_vs_Bernoulli_Cp=float(np.max(abs(cp-raw))),
                Cp_last_panels=cp[-6:].tolist(),last_cell_ids=ids[-6:].tolist()))
            for k in range(1,len(ids)):
                a,b=ids[k-1:k+1]
                total=fields['U'][a]+fields['U'][b]
                dp=-total@(principal[b]-principal[a])/speed**2
                dg=-total@(fields['Ugradmu'][b]-fields['Ugradmu'][a])/speed**2
                correction=(cp[k]-raw[k])-(cp[k-1]-raw[k-1])
                np.testing.assert_allclose(dp+dg+correction,cp[k]-cp[k-1],atol=1e-12,rtol=0)
                if k==len(ids)-1:
                    jumps.append(dict(eta=eta,surface=side,from_cell=int(a),to_cell=int(b),
                        delta_Cp=float(cp[k]-cp[k-1]),principal_contribution=float(dp),
                        gradient_contribution=float(dg),Kutta_contribution=float(correction),
                        normal_angle_deg=float(np.rad2deg(np.arccos(np.clip(normals[a]@normals[b],-1,1)))),
                        share_edge=len(set(cells[a])&set(cells[b]))==2))
            axes[0,col].plot(points[:,0],cp,'.-',ms=3,label=('Upper','Lower')[side])
            axes[1,col].plot(points[:,0],cp-raw,'.-',ms=3,label=('Upper','Lower')[side])
            for p,i,r in zip(points,ids,raw):
                rows.append([eta,side,int(i),p[0],p[3],p[4],p[1],r,*fields['U'][i],*fields['Ugradmu'][i]])
        axes[0,col].invert_yaxis();axes[0,col].set(title=f'2y/b={eta}',ylabel='Saved Cp',xlabel='x/c')
        axes[1,col].set(ylabel='Saved Cp minus raw Bernoulli Cp',xlabel='x/c')
        for ax in axes[:,col]:ax.grid(alpha=.25);ax.legend()
    fig.suptitle('Saved 6,144-panel run: actual cell values, no smoothing')
    fig.tight_layout();fig.savefig(out/'cell_pressure.png',dpi=160);plt.close(fig)
    with (out/'cells.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['eta','surface','cell_zero_based','x_c','segment_start','segment_end','Cp','raw_Cp','Ux','Uy','Uz','grad_x','grad_y','grad_z']);w.writerows(rows)
    audit=dict(source=str(source.relative_to(ROOT)),sha256=hashlib.sha256(source.read_bytes()).hexdigest(),sections=summary,
        last_panel_jumps=jumps,gradient_reproduction_max=float(np.max(abs(rebuilt-fields['Ugradmu']))),
        note='Exact adjacent-cell Bernoulli difference decomposition. Contributions are not independent physical errors. No field has been altered.')
    (out/'audit.json').write_text(json.dumps(audit,indent=2))
    print(json.dumps(audit,indent=2))


if __name__=='__main__':main()
