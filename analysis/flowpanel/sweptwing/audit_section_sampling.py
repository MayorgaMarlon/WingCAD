"""Manufactured smooth fields isolate section representation from flow errors."""
from pathlib import Path
import sys
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk,section_samples,B,C


def main():
    folder=ROOT/'exports/flowpanel/weber/chord_resolved/coarse/results'
    tri,cp,_=read_vtk(folder/'wing_C.vtk');center=tri.mean(axis=1)
    xc=(center[:,0]-abs(center[:,1]))/C;eta_c=2*center[:,1]/B
    out=Path(__file__).parent/'results/section_sampling';out.mkdir(parents=True,exist_ok=True)
    rows=[];fig,axes=plt.subplots(2,2,figsize=(12,7))
    for col,eta in enumerate((.041,.163)):
        for row,(name,values,exact) in enumerate((
                ('Chord-linear field',xc,lambda x:x),
                ('Span-linear field',eta_c,lambda x:np.full_like(x,eta)))):
            points=section_samples(tri,values,eta)[0]
            x=points[:,0];v=points[:,1];truth=exact(x)
            delta=v-truth;turns=np.diff(v)[:-1]*np.diff(v)[1:]<0
            rows.append(dict(field=name,eta=eta,RMS=float(np.sqrt(np.mean(delta**2))),
                maximum_error=float(np.max(abs(delta))),direction_reversals=int(turns.sum())))
            axes[row,col].plot(x,v,'.-',lw=.8,ms=3,label='Exact cell-center values, displayed at cut')
            axes[row,col].plot(x,truth,'--',lw=1,label='Exact continuous section')
            axes[row,col].set(title=f'{name}, eta={eta}',xlabel='x/c',ylabel='Manufactured scalar')
            axes[row,col].grid(alpha=.2);axes[row,col].legend(fontsize=8)
    fig.tight_layout();fig.savefig(out/'manufactured.png',dpi=160);plt.close(fig)
    (out/'audit.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Section sampling control</title>'
        '<style>body{font:17px system-ui;margin:30px}img{max-width:100%}</style>'
        '<h1>Section sampling: exact linear fields on the saved mesh</h1>'
        '<p>No flow solve or pressure reconstruction is involved. Exact scalar values at cell centroids are assigned to section intersections, matching the existing piecewise-constant representation.</p>'
        '<img src="manufactured.png"><p>This measures representation error only. It cannot establish that actual aerodynamic pressure oscillations are harmless or that CL/CD have converged.</p>',encoding='utf-8')


if __name__=='__main__':main()
