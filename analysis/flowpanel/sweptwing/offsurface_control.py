"""Prepare/report fixed exterior normal rays; no surface gradient added in air."""
from pathlib import Path
import sys,json,hashlib,argparse,tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[3]
BASE=ROOT/'exports/flowpanel/weber'
OUT=BASE/'offsurface_control'
NAMES=('c36_s16','c36_s24','c36_s36')
DISTANCES=(.1,.03,.01,.003,.001,0.)

def vrms(a):return float(np.sqrt(np.mean(np.sum(a*a,axis=-1))))

def prepare():
    OUT.mkdir()
    points=np.loadtxt(BASE/'clear_fixed_points_control/targets.csv',delimiter=',')
    folder=BASE/'shared_mode_span/c36_s24'
    nodes=np.loadtxt(folder/'nodes.csv',delimiter=',');cells=np.loadtxt(folder/'cells.csv',delimiter=',',dtype=int)-1
    ids=np.loadtxt(BASE/'clear_fixed_points_control/c36_s24/selected.csv',delimiter=',').astype(int)
    tri=nodes[cells[ids]];normals=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]);normals/=np.linalg.norm(normals,axis=1)[:,None]
    assert np.all(normals[:,2]*points[:,2]>0)
    inputs={}
    for name in NAMES:
        mesh=BASE/'shared_mode_span'/name
        nn=np.loadtxt(mesh/'nodes.csv',delimiter=',');cc=np.loadtxt(mesh/'cells.csv',delimiter=',',dtype=int)-1
        selected=np.loadtxt(BASE/'clear_fixed_points_control'/name/'selected.csv',delimiter=',').astype(int)
        tt=nn[cc[selected]];normal=np.cross(tt[:,1]-tt[:,0],tt[:,2]-tt[:,0]);normal/=np.linalg.norm(normal,axis=1)[:,None]
        np.testing.assert_allclose(normal,normals,atol=1e-9)
        for p in [mesh/f for f in ('nodes.csv','cells.csv','shedding.csv')]+[BASE/'clear_fixed_points_control'/name/f for f in ('smooth_gamma.csv','actual_gamma.csv')]:inputs[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
    for i,d in enumerate(DISTANCES):np.savetxt(OUT/f'targets_{i}.csv',points+d*.49784*normals,delimiter=',')
    (OUT/'setup.json').write_text(json.dumps(dict(distances_over_chord=DISTANCES,targets=len(points),inputs=inputs,note='Identical physical exterior normal rays on all meshes; same facet normals verified. No gradient correction is added outside.'),indent=2))
    print('Prepared',len(points),'rays at',DISTANCES)

def report():
    setup=json.loads((OUT/'setup.json').read_text())
    for p,h in setup['inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h
    data={};rows=[];approach=[]
    for name in NAMES:
        completed=tomllib.loads((OUT/name/'audit.toml').read_text())
        assert completed['complete'] and completed['distances']==len(DISTANCES)
        for mode in ('smooth','actual'):
            for i,d in enumerate(DISTANCES):
                data[name,mode,i]=np.loadtxt(OUT/name/f'{mode}_{i}.csv',delimiter=',')
                assert np.isfinite(data[name,mode,i]).all()
            original=np.loadtxt(BASE/'clear_fixed_points_control'/name/f'{mode}_induced.csv',delimiter=',')
            np.testing.assert_allclose(data[name,mode,5],original,atol=1e-8,rtol=0)
            gradient=np.loadtxt(BASE/'clear_fixed_points_control'/name/('smooth_exact.csv' if mode=='smooth' else 'actual_gradient.csv'),delimiter=',')
            for i in range(5):
                approach.append(dict(case=name,mode=mode,distance_over_chord=DISTANCES[i],difference_from_surface_induced_RMS_mps=vrms(data[name,mode,i]-data[name,mode,5]),difference_from_surface_plus_gradient_RMS_mps=vrms(data[name,mode,i]-data[name,mode,5]-gradient)))
    for mode in ('smooth','actual'):
        for old,new in zip(NAMES,NAMES[1:]):
            for i,d in enumerate(DISTANCES):rows.append(dict(mode=mode,old=old,new=new,distance_over_chord=d,velocity_change_RMS_mps=vrms(data[new,mode,i]-data[old,mode,i])))
    dest=Path(__file__).parent/'results/offsurface_control';dest.mkdir(parents=True,exist_ok=False)
    note='Known potential does not supply an exact induced velocity. Differences are inter-mesh diagnostics, not errors. No new solve, pressure/force integration or convergence criteria. At distance zero the gradient correction is not included in the plotted induced-field differences. Approaching a fixed discrete panel surface need not equal the smooth-surface limit.'
    (dest/'audit.json').write_text(json.dumps(dict(setup=setup,pairs=rows,approach=approach,note=note),indent=2))
    fig,axes=plt.subplots(1,2,figsize=(12,4))
    for ax,mode in zip(axes,('smooth','actual')):
        for old,new in zip(NAMES,NAMES[1:]):
            rs=[r for r in rows if r['mode']==mode and r['old']==old and r['distance_over_chord']>0]
            ax.loglog([r['distance_over_chord'] for r in rs],[r['velocity_change_RMS_mps'] for r in rs],'o-',label=old+' → '+new)
        ax.set(title=mode,xlabel='Exterior distance / chord',ylabel='RMS induced velocity change (m/s)');ax.grid(alpha=.3);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(dest/'distance_changes.png',dpi=160);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(12,4))
    for ax,mode in zip(axes,('smooth','actual')):
        for name in NAMES:
            selected=[r for r in approach if r['case']==name and r['mode']==mode]
            ax.loglog([r['distance_over_chord'] for r in selected],[r['difference_from_surface_plus_gradient_RMS_mps'] for r in selected],'o-',label=name)
        ax.set(title=mode,xlabel='Exterior distance / chord',ylabel='Difference from surface + gradient (m/s)');ax.grid(alpha=.3);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(dest/'surface_approach.png',dpi=160);plt.close(fig)
    table='<table><tr><th>Field</th><th>Pair</th><th>Distance/c</th><th>RMS m/s</th></tr>'
    for r in rows:table+=f'<tr><td>{r["mode"]}</td><td>{r["old"]} → {r["new"]}</td><td>{r["distance_over_chord"]}</td><td>{r["velocity_change_RMS_mps"]:.7g}</td></tr>'
    (dest/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:17px system-ui;max-width:1200px;margin:35px auto}td,th{padding:10px;border-bottom:1px solid #ccc}img{max-width:100%}</style><h1>Exterior field and approach to the surface</h1><p>1,168 identical exterior normal rays, three frozen meshes, prescribed smooth and saved wing strengths. Distances fixed before evaluation. Surface endpoints stay away from panel edges.</p><img src="distance_changes.png">'+table+'</table><p>'+note+'</p><a href="audit.json">Complete data including approach to the surface</a>',encoding='utf-8')
    page=dest/'report.html'
    page.write_text(page.read_text(encoding='utf-8')+'<h2>Approach versus surface reconstruction</h2><img src="surface_approach.png"><p>The exterior field has no added gradient correction. Curves compare it to the surface value plus the prescribed analytic gradient (smooth field) or saved LS gradient (actual field). Finite-panel limits and smooth-surface limits need not commute; this plot alone does not establish the correct physical surface pressure.</p>',encoding='utf-8')
    print(json.dumps(rows,indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=('prepare','report'));args=parser.parse_args()
    prepare() if args.action=='prepare' else report()
