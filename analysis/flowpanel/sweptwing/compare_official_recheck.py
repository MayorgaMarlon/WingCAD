"""Compare a fresh installed tutorial run with the saved independent CAD result."""
from pathlib import Path
import sys
import json
import tomllib
import csv
import hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.compare import read_vtk, section_samples, section_plot_segments, L, D, Q

official=ROOT/'exports/flowpanel/weber/official_recheck_20261026'
wing=ROOT/'exports/flowpanel/weber/parent_panel_control/c122_s81/wingcad_view/results'
ref=tomllib.loads((official/'coefficients.toml').read_text())
cad=tomllib.loads((wing/'coefficients.toml').read_text())
old=tomllib.loads((ROOT/'exports/flowpanel/weber/reference/coefficients.toml').read_text())
for key in ('speed_mps','aoa_deg','density_kg_m3'):
    assert ref[key]==cad[key]==old[key],key
assert ref['flowpanel_version']==old['flowpanel_version']=='2.0.0'
np.testing.assert_allclose([ref['span_m'],ref['aspect_ratio'],ref['span_m']**2/ref['aspect_ratio']],
                           [cad['bref_m'],5.,cad['sref_m2']],atol=1e-12)
left=read_vtk(official/'wing_L.vtk');right=read_vtk(official/'wing_R.vtk')
datasets={'FLOWPanel official':tuple(np.concatenate([left[k],right[k]]) for k in range(3)),
          'WingCAD parent panels':read_vtk(wing/'wing_C.vtk')}
for name,metadata in zip(datasets,(ref,cad)):
    tri,cp,forces=datasets[name]
    assert len(tri)==metadata['panels']
    np.testing.assert_allclose([forces.sum(axis=0)@L/(Q*cad['sref_m2']),forces.sum(axis=0)@D/(Q*cad['sref_m2'])],
                               [metadata['CL'],metadata['CD_inviscid']],atol=1e-10)
changes={key:100*(cad[key]/ref[key]-1) for key in ('CL','CD_inviscid')}
repeat={key:ref[key]-old[key] for key in ('CL','CD_inviscid')}
dest=Path(__file__).parent/'results/official_recheck_20261026';dest.mkdir(exist_ok=False)
provenance={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (official/'coefficients.toml',official/'wing_L.vtk',official/'wing_R.vtk',wing/'coefficients.toml',wing/'wing_C.vtk')}
(dest/'comparison.json').write_text(json.dumps(dict(official=ref,wingcad=cad,
    wingcad_minus_official_percent=changes,fresh_minus_previous_official=repeat,inputs=provenance),indent=2))
with (dest/'coefficients.csv').open('w',newline='',encoding='utf-8') as stream:
    writer=csv.writer(stream);writer.writerow(('case','triangles','CL','CD_inviscid'))
    for name,data in (('Official fresh',ref),('WingCAD latest',cad),('Official previous',old)):
        writer.writerow((name,data['panels'],data['CL'],data['CD_inviscid']))
fig,axes=plt.subplots(4,2,figsize=(12,12),sharex=True,sharey=True)
records=[]
for col,(name,(tri,cp,_)) in enumerate(datasets.items()):
    for row,eta in enumerate((.041,.163,.245,.51)):
        ax=axes[row,col]
        for label,cut in zip(('Upper','Lower'),section_samples(tri,cp,eta)):
            p=section_plot_segments(cut);ax.plot(p[:,0],p[:,1],label=label)
            records.extend((name,eta,label,*v) for v in cut)
        ax.set(title=f'{name}; 2y/b={eta}',xlabel='x/c',ylabel='Cp');ax.grid(alpha=.25);ax.legend()
axes[0,0].invert_yaxis()
fig.suptitle('Same nominal wing and flow conditions — raw constant cell Cp, separate plots')
fig.tight_layout();fig.savefig(dest/'pressure_separate.png',dpi=150);plt.close(fig)
with (dest/'pressure_sections.csv').open('w',newline='',encoding='utf-8') as stream:
    writer=csv.writer(stream);writer.writerow(('case','eta','surface','x_mid','Cp','cell','x_start','x_end'));writer.writerows(records)
table='<table><tr><th>Case</th><th>Triangles</th><th>CL</th><th>CD inviscid</th></tr>'
for name,data in (('FLOWPanel official (fresh)',ref),('WingCAD latest',cad)):
    table+=f'<tr><td>{name}</td><td>{data["panels"]:,}</td><td>{data["CL"]:.9f}</td><td>{data["CD_inviscid"]:.9f}</td></tr>'
(dest/'report.html').write_text('<!doctype html><meta charset="utf-8"><style>body{font:18px system-ui;max-width:1200px;margin:35px auto}td,th{padding:12px;border-bottom:1px solid #ccc}img{max-width:100%}</style><h1>Fresh official FLOWPanel run / WingCAD</h1><p>RAE101, span 2.4892 m, chord 0.49784 m, sweep 45 degrees; 30 m/s, 4.2 degrees, density 1.225 kg/m3.</p>'+table+'</table>'+f'<p>WingCAD minus official: CL {changes["CL"]:+.3f}%; CD {changes["CD_inviscid"]:+.3f}%.</p><p>Fresh minus previous official: CL {repeat["CL"]:.3g}; CD {repeat["CD_inviscid"]:.3g}.</p>'+'<p>The official tutorial solves two half-wing meshes as a coupled MultiBody with its original triangular discretization and native pressure reconstruction. WingCAD uses connected independent CAD geometry, one strength per planar parent, parent-center collocation and a least-squares gradient; span symmetry reduces its system. Both include the complete wing. The meshes and numerical discretizations are not identical. This comparison does not isolate geometry error or establish convergence. The WingCAD joint refinement currently has only one successive passing pair.</p><p>Plots below use identical section positions and display raw constant cell Cp in separate panels, with no reference overlay or smoothing. They are not the tutorial plotting interpolation.</p><img src="pressure_separate.png"><p><a href="coefficients.csv">Coefficient CSV</a> · <a href="comparison.json">Conditions, provenance and exact differences</a></p>',encoding='utf-8')
print(json.dumps(dict(official_CL=ref['CL'],official_CD=ref['CD_inviscid'],wingcad_minus_official_percent=changes,fresh_minus_previous_official=repeat),indent=2))
