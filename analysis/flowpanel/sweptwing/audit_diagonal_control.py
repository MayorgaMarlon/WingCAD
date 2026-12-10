"""Compare re-solved triangulations of identical planar CAD surface patches."""
from pathlib import Path
import sys
import json
import tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk,section
from analysis.flowpanel.sweptwing.compare_ordered import sample_panels


def main():
    base=ROOT/'exports/flowpanel/weber'
    out=Path(__file__).parent/'results/diagonal_control';out.mkdir(exist_ok=True,parents=True)
    x,eta=np.meshgrid(np.linspace(.01,.99,121),np.linspace(.05,.95,25))
    rows=[];data={}
    for level in ('coarse','medium','fine'):
        configs={};values={}
        for variant,study in [('original','uniform_span_arc'),('flipped','diagonal_control')]:
            folder=base/study/level
            cfg=tomllib.loads((folder/'results/coefficients.toml').read_text());configs[variant]=cfg
            tri,cp,_=read_vtk(folder/'results/wing_C.vtk');data[level,variant]=(tri,cp)
            centers=tri.mean(axis=1);sides=[]
            for upper in (True,False):
                mask=(centers[:,1]>0)&((centers[:,2]>=0)==upper)
                sides.append(sample_panels(tri[mask],cp[mask],x,eta))
            values[variant]=np.array(sides);assert np.isfinite(values[variant]).all()
        assert (base/'uniform_span_arc'/level/'nodes_C.csv').read_bytes()==(base/'diagonal_control'/level/'nodes_C.csv').read_bytes()
        a,b=configs['original'],configs['flipped']
        for key in ('source_sha256','speed_mps','aoa_deg','density_kg_m3','pressure_reconstruction','panels'):
            assert a[key]==b[key]
        delta=values['flipped']-values['original']
        rows.append(dict(level=level,panels=a['panels'],CL_original=a['CL'],CL_flipped=b['CL'],
            CD_original=a['CD_inviscid'],CD_flipped=b['CD_inviscid'],
            CL_signed_percent=100*(b['CL']/a['CL']-1),CD_signed_percent=100*(b['CD_inviscid']/a['CD_inviscid']-1),
            Cp_difference_RMS=float(np.sqrt(np.mean(delta**2))),Cp_difference_p95=float(np.quantile(abs(delta),.95))))
    convergence=json.loads((base/'diagonal_control/comparison/convergence.json').read_text())
    summary=dict(same_resolution_comparisons=rows,flipped_refinement=convergence['pairs'],
        convergence_passed=convergence['engineering_convergence_passed'],
        note='Re-solved strengths; identical nodes and planar surface. Both raw cell pressures retained. No smoothing.')
    (out/'audit.json').write_text(json.dumps(summary,indent=2))
    fig,axes=plt.subplots(2,2,figsize=(12,8),sharex=True)
    for row,level in enumerate(('coarse','fine')):
        for col,e in enumerate((.041,.163)):
            ax=axes[row,col]
            for variant in ('original','flipped'):
                for side,points in enumerate(section(*data[level,variant],e)):
                    ax.plot(points[:,0],points[:,1],lw=.8,label=f'{variant} '+('upper' if side==0 else 'lower'))
            ax.set(title=f'{level}, eta={e}',xlabel='x/c',ylabel='Cp');ax.invert_yaxis();ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(out/'pressure.png',dpi=160);plt.close(fig)
    def table(records):
        keys=list(records[0]);return '<table><tr>'+''.join(f'<th>{k}</th>' for k in keys)+'</tr>'+''.join('<tr>'+''.join(
            f'<td>{r[k]:.6g}</td>' if isinstance(r[k],float) else f'<td>{r[k]}</td>' for k in keys)+'</tr>' for r in records)+'</table>'
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Diagonal control</title>'
        '<style>body{font:16px system-ui;margin:30px}td,th{padding:8px;border-bottom:1px solid #ccc}img{max-width:100%}</style>'
        '<h1>Same CAD nodes: opposite diagonals</h1><p>'+summary['note']+'</p>'+table(rows)+
        '<h2>Flipped mesh refinement</h2>'+table([dict(pair=p['old']+' to '+p['new'],**p['metrics'],passed=p['passed']) for p in convergence['pairs']])+
        '<img src="pressure.png">',encoding='utf-8')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
